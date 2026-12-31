#!/usr/bin/env python3
"""Executed and static regression tests for the 2026-12-31 eager audit P3.

Covers:
1. Static consistency between the ported `[config]` table, README tables and
   the pinned nf-core/eager 2.5.3 `nextflow.config` parameter manifest
   (`test/upstream_eager_2.5.3_params.json`, 205 unique params, embedded for
   network-free CI). Every upstream parameter must be either an implemented
   `[config]` key (with matching default) or explicitly listed in README's
   "Unported upstream parameters" table with its upstream default and
   behaviour. Port-only keys are allowed only from a pinned set, and every
   wired key must actually be referenced outside comments (documented
   no-ops limited to `out_dir`/`save_reference`). Mutation self-tests prove
   the validator catches phantom upstream params, missing unported rows,
   default drift, undocumented port keys and documented-but-unwired port
   params.
2. `scripts/filter_bam_fragment_length.py` provenance/checksum/executable
   checks plus direct helper execution with deterministic fake-pysam reads.
3. Executed branch tests for all eight newly ported P3 parameters:
   `snpcapture_bed`, `clip_adapters_list`, `bam_filter_minreadlength`,
   `gatk_dbsnp`, `gatk_ug_keep_realign_bam`, `vcf2genome_outfile`,
   `vcf2genome_header`, `additional_vcf_files` -- on/off branches, missing/
   invalid inputs, rendered-argument positions, numeric/consistency output
   assertions, stale clearing, scratch cleanup, failure injection and
   mutation self-tests.
4. Engine warning for unported upstream overrides (explicit, not silent),
   metadata rule-count/scope and shell `bash -n` syntax checks.
"""
import argparse
import copy
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_branches as tb  # noqa: E402

REPO = tb.REPO
ok = tb.ok
WORKFLOW_FILES = ("main.oxoflow", "rules/branches.oxoflow")

MANIFEST_PATH = REPO / "test" / "upstream_eager_2.5.3_params.json"
HELPER_REL = "scripts/filter_bam_fragment_length.py"
HELPER_SHA256 = "b79f3b69c81a4096920b28d66f64f4bfef280a59c1a5de0ae4ec2bfa9ae2dd91"
EXPECTED_MANIFEST_SOURCE = {
    "repo": "nf-core/eager",
    "tag": "2.5.3",
    "sha": "3f9d64ced5e287391bcd5517a0c40153a01268e5",
    "file": "nextflow.config",
}
EXPECTED_METADATA_SOURCE = {
    "repo": "nf-core/eager",
    "tag": "2.5.3",
    "sha": "3f9d64ced5e287391bcd5517a0c40153a01268e5",
}
P3_UPSTREAM_DEFAULTS = {
    "additional_vcf_files": None,
    "bam_filter_minreadlength": 0,
    "clip_adapters_list": None,
    "gatk_dbsnp": None,
    "gatk_ug_keep_realign_bam": False,
    "snpcapture_bed": None,
    "vcf2genome_outfile": "",
    "vcf2genome_header": "",
}
# Explicit, documented null->port default normalizations (upstream -> port).
NULL_DEFAULT_DEVIATIONS = {
    "fasta": "test/fixtures/reference/genome.fa",
    "pmdtools_reference_mask": False,
}
# Port-only keys (not upstream nextflow.config params).
PORT_ONLY_KEYS = {
    "bam_input", "bcftools_stats_source", "input_bam", "kraken2_db", "lane",
    "malt_db", "multivcf_samples", "out_dir", "pmdtools_mask_bed",
    "raw_reads_dir", "run_lanemerge", "seqtype", "unzip_reference",
}
ALLOWED_UNWIRED = {"out_dir", "save_reference"}
EXPECTED_RULES = 93
EXPECTED_CONFIG_KEYS = 181
EXPECTED_MANIFEST_PARAMS = 205
EXPECTED_UNPORTED = 37
EXPECTED_PORT_ONLY = 13
NEW_TWIN_RULES = {
    "genotyping_ug_keep_realign",
    "genotyping_ug_rg_keep_realign",
    "vcf2genome_named_outfile",
}
# Config-gated twin pairs: a consumer depending on the base must also depend on
# the twin (same-output genotyping twins; vcf2genome's named-output twin).
TWIN_PAIRS = {
    "genotyping_ug": "genotyping_ug_keep_realign",
    "genotyping_ug_rg": "genotyping_ug_rg_keep_realign",
    "vcf2genome": "vcf2genome_named_outfile",
}
INPUT_START_RULES = {
    "input_reads_raw", "input_reads_lanemerge", "input_reads_convert",
    "lanemerge", "lanemerge_r2", "convert_bam", "indexinputbam",
}
ALIAS_GUARD_MESSAGES = (
    "upstream 'bam' flag is not supported",
    "upstream 'input' is not supported",
)
UNPORTED_DISPOSITIONS = (
    "not applicable", "mapped to the port keys", "unsupported",
    "not ported", "ignored with engine warning",
)


def parse_main_config(main_text):
    import tomllib
    return tomllib.loads(main_text)["config"]


def parse_readme_config_rows(readme_text):
    conf_sec = readme_text.split("## Configuration", 1)[1].split("## Fidelity", 1)[0]
    rows = {}
    duplicates = []
    for line in conf_sec.splitlines():
        m = re.match(r"^\| `([^`]+)` \| (.*?) \| (.*) \|\s*$", line)
        if not m:
            continue
        key, default, notes = m.group(1), m.group(2).strip(), m.group(3).strip()
        if key in rows:
            duplicates.append(key)
        rows[key] = (default, notes)
    return rows, duplicates


def parse_unported_rows(readme_text):
    if "## Unported upstream parameters" not in readme_text:
        return [], ["missing '## Unported upstream parameters' section"]
    sec = readme_text.split("## Unported upstream parameters", 1)[1]
    if "## Test" in sec:
        sec = sec.split("## Test", 1)[0]
    rows = []
    errors = []
    for line in sec.splitlines():
        if not line.startswith("|"):
            continue
        if line.startswith("|---") or line.startswith("| upstream parameter"):
            continue
        m = re.match(r"^\| `([^`]+)` \| (.*?) \| (.*?) \| (.*?) \|\s*$", line)
        if not m:
            # Markdown data rows with 4 cells that fail the strict pattern are
            # malformed (e.g. missing a column); report instead of skipping.
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) >= 2 and cells[0].startswith("`"):
                errors.append(f"malformed unported table row: {line}")
            continue
        key, default, up_beh, port_beh = (x.strip() for x in m.groups())
        rows.append((key, default, up_beh, port_beh))
    return rows, errors


def render_manifest_default(value):
    if value is None:
        return "null"
    if value is True:
        return "true"
    if value is False:
        return "false"
    if isinstance(value, str):
        return json.dumps(value)
    return str(value)


def noncomment_workflow_text(main_text, rules_text):
    chunks = []
    for text in (main_text, rules_text):
        chunks.append("\n".join(
            line for line in text.splitlines()
            if not line.lstrip().startswith("#")
        ))
    return "\n".join(chunks)


def key_referenced(text, key):
    return bool(re.search(
        r"(?:\{config\.|config\.)" + re.escape(key) + r"(?![A-Za-z0-9_])", text))


def validate_docs(main_text, rules_text, readme_text, manifest, metadata,
                  notice_text, helper_bytes):
    """Return a list of static consistency errors (empty == consistent)."""
    errors = []
    params = manifest.get("params", {})
    source = manifest.get("source", {})
    if source != EXPECTED_MANIFEST_SOURCE:
        errors.append(f"manifest source metadata drift: {source!r}")
    if len(params) != EXPECTED_MANIFEST_PARAMS:
        errors.append(
            f"manifest has {len(params)} parameters, expected {EXPECTED_MANIFEST_PARAMS}")
    for key, default in P3_UPSTREAM_DEFAULTS.items():
        if key not in params:
            errors.append(f"manifest missing required P3 upstream parameter {key}")
        elif params[key] != default or type(params[key]) is not type(default):
            errors.append(
                f"manifest upstream default for {key} is {params[key]!r}, expected {default!r}")

    meta_source = metadata.get("source", {})
    for field, expected in EXPECTED_METADATA_SOURCE.items():
        if meta_source.get(field) != expected:
            errors.append(
                f"metadata source.{field}={meta_source.get(field)!r}, expected {expected!r}")
    rule_count = metadata.get("rule_count")
    scope = metadata.get("scope", [])
    if rule_count != EXPECTED_RULES:
        errors.append(f"metadata rule_count={rule_count!r}, expected {EXPECTED_RULES}")
    if len(scope) != rule_count:
        errors.append(f"metadata scope length {len(scope)} != rule_count {rule_count}")
    for rule in sorted(NEW_TWIN_RULES):
        if rule not in scope:
            errors.append(f"metadata scope missing new rule {rule}")
    parsed_rule_blocks = sum(
        len(re.findall(r"^\[\[rules\]\]", text, flags=re.M))
        for text in (main_text, rules_text)
    )
    if parsed_rule_blocks != EXPECTED_RULES:
        errors.append(
            f"workflow declares {parsed_rule_blocks} [[rules]], expected {EXPECTED_RULES}")
    if len(set(scope)) != len(scope):
        errors.append("metadata scope has duplicate rule names")

    try:
        config = parse_main_config(main_text)
    except Exception as exc:  # noqa: BLE001
        errors.append(f"cannot parse main.oxoflow [config]: {exc}")
        config = {}
    if len(config) != EXPECTED_CONFIG_KEYS:
        errors.append(
            f"main [config] has {len(config)} keys, expected {EXPECTED_CONFIG_KEYS}")
    rows, dup_rows = parse_readme_config_rows(readme_text)
    for dup in dup_rows:
        errors.append(f"duplicate README config row for {dup}")
    if len(rows) != EXPECTED_CONFIG_KEYS:
        errors.append(
            f"README config table has {len(rows)} rows, expected {EXPECTED_CONFIG_KEYS}")
    if set(rows) != set(config):
        errors.append(
            "README config table keys differ from [config]: "
            f"missing={sorted(set(config) - set(rows))}, "
            f"extra={sorted(set(rows) - set(config))}")
    for key in sorted(set(rows) & set(config)):
        default_cell, notes = rows[key]
        if tb.readme_default_value(default_cell) != config[key]:
            errors.append(
                f"README default for {key}={default_cell!r} != [config] {config[key]!r}")
        if not notes:
            errors.append(f"README config row {key} has empty notes")
        if "..." in notes:
            errors.append(f"README config row {key} contains ellipsis placeholder")

    if "All 181 `[config]` keys" not in readme_text:
        errors.append("README intro must state 'All 181 `[config]` keys'")
    if "remaining 37 upstream `nextflow.config` keys" not in readme_text:
        errors.append("README intro must state 'remaining 37 upstream `nextflow.config` keys'")
    if "Numbered upstream-parameter deviations (P3 audit):" not in readme_text:
        errors.append("README missing numbered P3 upstream-parameter deviations section")
    if "## Unported upstream parameters" not in readme_text:
        errors.append("README missing '## Unported upstream parameters' section")
    dev_text = ""
    if "Documented limitations and deviations:" in readme_text:
        dev_text = readme_text.split("Documented limitations and deviations:", 1)[1]
        if "## Test" in dev_text:
            dev_text = dev_text.split("## Test", 1)[0]
    else:
        errors.append("README missing 'Documented limitations and deviations:' section")
    for key in P3_UPSTREAM_DEFAULTS:
        if not re.search(r"(?<![A-Za-z0-9_])" + re.escape(key) + r"(?![A-Za-z0-9_])",
                         dev_text):
            errors.append(f"README numbered deviations do not mention {key}")

    port_only = set(config) - set(params)
    if port_only != PORT_ONLY_KEYS:
        errors.append(
            f"port-only config keys {sorted(port_only)} != expected {sorted(PORT_ONLY_KEYS)}")
    if set(params) & PORT_ONLY_KEYS:
        errors.append("PORT_ONLY_KEYS unexpectedly overlap upstream manifest")

    # Upstream `bam` / `input` are declared only as fail-fast guards (the
    # engine's substring warning misses them because they prefix port keys).
    for alias in ("bam", "input"):
        if alias not in config:
            errors.append(f"unsupported upstream alias {alias} must be declared as a fail-fast guard")
            continue
        notes = rows.get(alias, ("", ""))[1]
        if "NOT supported" not in notes or "fail-fast" not in notes:
            errors.append(f"README config row {alias} must document the fail-fast unsupported alias")
        needle = f"upstream '{alias}'"
        if needle not in main_text and needle not in rules_text:
            errors.append(f"workflow lacks explicit fail-fast guard message for alias {alias}")

    # Shared upstream parameter defaults.
    for key in sorted(set(config) & set(params)):
        upstream = params[key]
        actual = config[key]
        if upstream is None:
            expected = NULL_DEFAULT_DEVIATIONS.get(key, "")
            if actual != expected:
                errors.append(
                    f"default mismatch for {key}: upstream null -> expected port "
                    f"{expected!r} (documented deviation), got {actual!r}")
        elif actual != upstream:
            errors.append(
                f"default mismatch for {key}: upstream {upstream!r}, port {actual!r}")

    unported_rows, unported_errors = parse_unported_rows(readme_text)
    errors.extend(unported_errors)
    unported_keys = [r[0] for r in unported_rows]
    if len(unported_keys) != len(set(unported_keys)):
        errors.append("duplicate README unported upstream parameter rows")
    unported_set = set(unported_keys)
    if len(unported_rows) != EXPECTED_UNPORTED:
        errors.append(
            f"README unported table has {len(unported_rows)} rows, expected "
            f"{EXPECTED_UNPORTED}")
    for key in sorted(set(config) & unported_set):
        errors.append(
            f"{key} is documented as both an implemented [config] key and unported")
    expected_unported = set(params) - set(config)
    for key in sorted(expected_unported - unported_set):
        errors.append(f"undocumented upstream parameter not in README unported table: {key}")
    for key in sorted(unported_set - set(params)):
        errors.append(f"README unported table lists unknown upstream parameter: {key}")
    for key, default_cell, up_beh, port_beh in unported_rows:
        if key in params:
            expected_cell = render_manifest_default(params[key])
            if default_cell != expected_cell:
                errors.append(
                    f"unported row {key} default {default_cell!r} != manifest "
                    f"{expected_cell!r}")
        if not up_beh or "..." in up_beh:
            errors.append(f"unported row {key} lacks explicit upstream behaviour")
        if not port_beh or "..." in port_beh:
            errors.append(f"unported row {key} lacks explicit port behaviour")
        lower = port_beh.lower()
        if not any(disp in lower for disp in UNPORTED_DISPOSITIONS):
            errors.append(
                f"unported row {key} port behaviour lacks an explicit disposition")

    for key in sorted(unported_set & set(params)):
        # Engine 0.38.1's unknown-override warning matches `config.<key>` by
        # substring, so an unported key such as `bam` is silently accepted when
        # a longer key (`config.bam_input`) exists.  Every unported key must
        # stay warning-visible (README claim).
        if f"config.{key}" in main_text or f"config.{key}" in rules_text:
            errors.append(
                f"unported upstream parameter {key} is shadowed by workflow "
                f"reference config.{key} (override would be silently accepted)")

    # Documented-but-ignored port parameter detection (non-comment wiring).
    wf_text = noncomment_workflow_text(main_text, rules_text)
    unwired = {key for key in config if not key_referenced(wf_text, key)}
    if unwired != ALLOWED_UNWIRED:
        errors.append(
            f"unwired [config] keys {sorted(unwired)} != documented no-ops "
            f"{sorted(ALLOWED_UNWIRED)} (documented-but-ignored port parameter)")
    for key in sorted(config):
        notes = rows.get(key, ("", ""))[1].lower()
        is_noop_doc = "no-op" in notes
        if key in ALLOWED_UNWIRED and not is_noop_doc:
            errors.append(f"unwired config key {key} must be documented as a no-op")
        if key not in ALLOWED_UNWIRED and is_noop_doc:
            errors.append(f"wired config key {key} must not be documented as a no-op")
        if key in P3_UPSTREAM_DEFAULTS and not key_referenced(wf_text, key):
            errors.append(f"P3 parameter {key} is documented but not wired in workflow")

    # Twin-pair and genotyping-VCF consumer dependency guards.
    try:
        import tomllib
        parsed_rules = []
        for label, text in (("main.oxoflow", main_text),
                            ("rules/branches.oxoflow", rules_text)):
            try:
                parsed_rules.extend(tomllib.loads(text).get("rules", []))
            except Exception as exc:  # pragma: no cover - parser failure
                errors.append(f"{label} is not valid TOML for rule parsing: {exc}")
    except ImportError:  # pragma: no cover - Python >= 3.11 required
        parsed_rules = None
    if parsed_rules is not None:
        rules_by_name = {}
        for rule in parsed_rules:
            name = rule.get("name", "")
            if name in rules_by_name:
                errors.append(f"duplicate workflow rule name: {name}")
            rules_by_name[name] = rule
        for base, twin in sorted(TWIN_PAIRS.items()):
            missing = [n for n in (base, twin) if n not in rules_by_name]
            if missing:
                errors.append(f"twin pair {base}->{twin} missing rule(s): {missing}")
        gvcf_re = re.compile(r"results/genotyping/[^\n\"']*\.vcf(?:\.gz)?")
        genotyping_vcf_producers = {
            name for name, rule in rules_by_name.items()
            if any(gvcf_re.search(str(out)) for out in rule.get("output", []) or [])
        }
        for name in sorted(rules_by_name):
            rule = rules_by_name[name]
            deps = set(rule.get("depends_on", []) or [])
            for base, twin in sorted(TWIN_PAIRS.items()):
                if base in deps and twin not in deps:
                    errors.append(
                        f"rule {name} depends_on twin-pair base {base} but lacks "
                        f"twin {twin}")
            if name in genotyping_vcf_producers:
                continue
            read_inputs = [str(x) for x in (rule.get("input", []) or [])]
            read_inputs += [str(e.get("pattern", ""))
                            for e in (rule.get("expand_inputs", []) or [])]
            shell = rule.get("shell", "") or ""
            read_inputs += [line for line in shell.splitlines()
                            if not line.lstrip().startswith("#")]
            if not any(gvcf_re.search(x) for x in read_inputs):
                continue
            missing = sorted(genotyping_vcf_producers - deps)
            if missing:
                errors.append(
                    f"genotyping VCF consumer {name} lacks depends_on "
                    f"producer(s): {missing}")

        # Every raw-input-start rule must carry both bam/input fail-fast aliases.
        guarded = {
            name for name, rule in rules_by_name.items()
            if all(msg in (rule.get("shell", "") or "")
                   for msg in ALIAS_GUARD_MESSAGES)
        }
        candidates = {
            name for name, rule in rules_by_name.items()
            if rule.get("input_groups") or name.startswith("input_reads")
            or name in {"convert_bam", "indexinputbam"}
        }
        if candidates != INPUT_START_RULES:
            errors.append(
                f"input-start rule set {sorted(candidates)} != expected "
                f"{sorted(INPUT_START_RULES)}")
        for name in sorted(candidates - guarded):
            errors.append(
                f"input-start rule {name} lacks bam/input alias fail-fast guard")
        for name in sorted(guarded - candidates):
            errors.append(
                f"guarded alias rule {name} is not an input-start rule")
        for name, rule in sorted(rules_by_name.items()):
            shell = rule.get("shell", "") or ""
            has = [msg in shell for msg in ALIAS_GUARD_MESSAGES]
            if any(has) and not all(has):
                errors.append(
                    f"rule {name} has an incomplete bam/input alias guard pair")

    # Bundled helper provenance / checksum / invocation.
    sha = hashlib.sha256(helper_bytes).hexdigest()
    if sha != HELPER_SHA256:
        errors.append(f"bundled helper sha256 {sha} != {HELPER_SHA256}")
    helper_text = helper_bytes.decode("utf-8", "replace")
    if "MIT license" not in helper_text or "Maxime Borry" not in helper_text:
        errors.append("bundled helper lost its MIT/Maxime Borry provenance header")
    if "filter_bam_fragment_length.py" not in notice_text or \
            "Maxime Borry" not in notice_text:
        errors.append("NOTICE.md missing filter_bam_fragment_length.py attribution")
    if HELPER_REL not in rules_text:
        errors.append("workflow rules do not reference the bundled helper")
    if "python3 \"$HELPER\" -a -l \"$MINLEN\"" not in rules_text:
        errors.append("samtools_filter does not invoke the helper with -a -l MINLEN")
    if HELPER_REL not in readme_text:
        errors.append("README does not document the bundled helper path")
    return errors


# ---------------------------------------------------------------------------
# Static manifest/README consistency + mutation self-tests
# ---------------------------------------------------------------------------

def static_tests():
    print("== static manifest/README consistency and shell syntax ==")
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    metadata = json.loads((REPO / "metadata.json").read_text(encoding="utf-8"))
    main_text = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    rules_text = (REPO / "rules" / "branches.oxoflow").read_text(encoding="utf-8")
    readme_text = (REPO / "README.md").read_text(encoding="utf-8")
    notice_text = (REPO / "NOTICE.md").read_text(encoding="utf-8")
    helper_bytes = (REPO / HELPER_REL).read_bytes()

    errors = validate_docs(main_text, rules_text, readme_text, manifest,
                           metadata, notice_text, helper_bytes)
    ok(not errors, "static manifest/README consistency errors:\n  " + "\n  ".join(errors))
    ok(len(manifest["params"]) == EXPECTED_MANIFEST_PARAMS,
       f"manifest should contain 205 upstream params, got {len(manifest['params'])}")
    for key, default in P3_UPSTREAM_DEFAULTS.items():
        ok(manifest["params"].get(key) == default,
           f"manifest P3 default {key} != {default!r}")

    # Metadata/scope and helper filesystem checks.
    ok(metadata["rule_count"] == EXPECTED_RULES and len(metadata["scope"]) == EXPECTED_RULES,
       "metadata rule_count/scope must be 93")
    ok(NEW_TWIN_RULES <= set(metadata["scope"]),
       "metadata scope must include the three new twin rules")
    helper_path = REPO / HELPER_REL
    ok(helper_path.is_file() and os.access(helper_path, os.X_OK),
       "bundled filter_bam_fragment_length.py must be present and executable")
    ok(hashlib.sha256(helper_path.read_bytes()).hexdigest() == HELPER_SHA256,
       "bundled helper checksum drift")

    # bash -n syntax check over every rule shell (placeholders neutralized).
    shells = 0
    bad = []
    with tempfile.TemporaryDirectory(prefix="eager-p3-bashn-") as tmp:
        for text in (main_text, rules_text):
            for part in text.split("[[rules]]")[1:]:
                name_m = re.search(r'^name\s*=\s*"([^"]+)"', part, re.M)
                shell_m = re.search(r"shell\s*=\s*'''(.*?)'''", part, re.S)
                if not shell_m:
                    continue
                shells += 1
                shell = re.sub(r"\{[^{}\n]+\}", "X", shell_m.group(1))
                sh = Path(tmp) / f"rule_{shells}.sh"
                sh.write_text(shell, encoding="utf-8")
                proc = subprocess.run(["bash", "-n", str(sh)], capture_output=True,
                                      text=True)
                if proc.returncode != 0:
                    bad.append(f"{name_m.group(1) if name_m else '?'}: {proc.stderr.strip()}")
    ok(shells == EXPECTED_RULES, f"expected {EXPECTED_RULES} rule shells, found {shells}")
    ok(not bad, f"bash -n failed for rule shells: {bad}")

    # --- mutation self-tests: every mutation must be caught by validate_docs.
    base_args = (main_text, rules_text, readme_text, manifest, metadata,
                 notice_text, helper_bytes)

    def mutate_and_expect(mut_name, expect_substr, **changes):
        args = list(base_args)
        local_manifest = copy.deepcopy(manifest)
        local_metadata = copy.deepcopy(metadata)
        m = changes.get("main", main_text)
        r = changes.get("rules", rules_text)
        rd = changes.get("readme", readme_text)
        nt = changes.get("notice", notice_text)
        hb = changes.get("helper", helper_bytes)
        if "manifest" in changes:
            changes["manifest"](local_manifest)
        if "metadata" in changes:
            changes["metadata"](local_metadata)
        got = validate_docs(m, r, rd, local_manifest, local_metadata, nt, hb)
        ok(any(expect_substr in e for e in got),
           f"mutation self-test {mut_name} not caught (expected substring "
           f"{expect_substr!r}); errors={got}")

    mutate_and_expect(
        "phantom unknown upstream param", "brand_new_upstream_param",
        manifest=lambda x: x["params"].__setitem__("brand_new_upstream_param", True))
    mutant_manifest = copy.deepcopy(manifest)
    mutant_manifest["params"]["brand_new_upstream_param"] = True
    got = validate_docs(main_text, rules_text, readme_text, mutant_manifest,
                        metadata, notice_text, helper_bytes)
    ok(any("undocumented upstream parameter not in README unported table: "
           "brand_new_upstream_param" in e for e in got),
       "mutation phantom upstream param must be flagged as undocumented upstream parameter")
    ok(not validate_docs(main_text, rules_text, readme_text, manifest, metadata,
                         notice_text, helper_bytes),
       "baseline validate_docs must stay clean before mutations")

    aws_line = next(l for l in readme_text.splitlines() if l.startswith("| `awscli` |"))
    mutate_and_expect(
        "missing unported row", "awscli",
        readme=readme_text.replace(aws_line, ""))
    overlap_line = ("| `snpcapture_bed` | null | duplicate row | "
                    "not applicable — ignored with engine warning |")
    mutate_and_expect(
        "implemented key duplicated as unported", "both an implemented [config] key and unported",
        readme=readme_text.replace(
            "| upstream parameter | upstream default | upstream behaviour | port behaviour |\n|---|---|---|---|",
            "| upstream parameter | upstream default | upstream behaviour | port behaviour |\n|---|---|---|---|\n" + overlap_line))
    mutate_and_expect(
        "README config default drift", "README default for bam_filter_minreadlength",
        readme=readme_text.replace(
            "| `bam_filter_minreadlength` | 0 |",
            "| `bam_filter_minreadlength` | 1 |"))
    mutate_and_expect(
        "unported default drift", "unported row awsregion default",
        readme=readme_text.replace(
            '| `awsregion` | "eu-west-1" |',
            '| `awsregion` | "us-east-1" |'))
    mutate_and_expect(
        "manifest upstream default drift", "default mismatch for snpcapture_bed",
        manifest=lambda x: x["params"].__setitem__("snpcapture_bed", "unexpected"))
    mutate_and_expect(
        "undocumented port config key", "README config table keys differ",
        main=main_text.replace("snpcapture_bed = \"\"",
                               "snpcapture_bed = \"\"\nmystery_param = \"x\""))
    mutate_and_expect(
        "documented-but-ignored port parameter", "documented-but-ignored port parameter",
        main=main_text.replace("config.snpcapture_bed", "config.snpcapture_bed_DISABLED"),
        rules=rules_text.replace("config.snpcapture_bed", "config.snpcapture_bed_DISABLED"))
    # Documented but ignored newly-added key: add both config and README row,
    # leave it unreferenced by any rule.
    new_cfg_main = main_text.replace(
        "snpcapture_bed = \"\"", "snpcapture_bed = \"\"\nmystery_param = \"x\"")
    new_cfg_readme = readme_text.replace(
        "| `snpcapture_bed` | (empty) |",
        "| `mystery_param` | \"x\" | bool; invented |\n| `snpcapture_bed` | (empty) |")
    got = validate_docs(new_cfg_main, rules_text, new_cfg_readme, manifest,
                        metadata, notice_text, helper_bytes)
    ok(any("mystery_param" in e and "unwired" in e for e in got),
       f"mutation documented-but-unwired new port key not caught: {got}")
    mutate_and_expect(
        "removed P3 implementation key", "snpcapture_bed",
        main=main_text.replace("snpcapture_bed = \"\"\n", ""))
    mutate_and_expect(
        "unported key shadowed by config prefix",
        "unported upstream parameter awsregion is shadowed",
        main=main_text + "\n# config.awsregion\n")
    mutate_and_expect(
        "unported row lacks port behaviour", "lacks explicit port behaviour",
        readme=re.sub(r"(\| `awsqueue` \| null \| AWS Batch queue name \| )[^|]+ \|",
                      r"\1  |", readme_text))
    mutate_and_expect(
        "unported row vague disposition", "lacks an explicit disposition",
        readme=re.sub(r"(\| `awsqueue` \| null \| AWS Batch queue name \| )[^|]+ \|",
                      r"\1 handled somehow |", readme_text))
    mutate_and_expect(
        "stale manifest source SHA", "manifest source metadata drift",
        manifest=lambda x: x["source"].__setitem__("sha", "0" * 40))
    mutate_and_expect(
        "stale metadata source SHA", "metadata source.sha",
        metadata=lambda x: x["source"].__setitem__("sha", "0" * 40))
    mutate_and_expect(
        "stale metadata rule count", "metadata rule_count",
        metadata=lambda x: x.__setitem__("rule_count", 92))
    mutate_and_expect(
        "stale README key count", "All 181",
        readme=readme_text.replace("All 181 `[config]` keys", "All 170 `[config]` keys"))
    mutate_and_expect(
        "stale README unported count", "remaining 37 upstream",
        readme=readme_text.replace("remaining 37 upstream", "remaining 0 upstream"))
    mutate_and_expect(
        "helper checksum drift", "bundled helper sha256",
        helper=helper_bytes + b"# drift\n")
    mutate_and_expect(
        "helper provenance removed", "MIT/Maxime Borry provenance",
        helper=helper_bytes.replace(b"MIT license", b"unknown license"))
    mutate_and_expect(
        "NOTICE helper attribution removed", "NOTICE.md missing filter_bam_fragment_length.py",
        notice=notice_text.replace("filter_bam_fragment_length.py", "helper.py"))
    mutate_and_expect(
        "P3 key removed from deviations", "numbered deviations do not mention snpcapture_bed",
        readme=readme_text.replace("snpcapture_bed", "snpcapture_bed_renamed"))
    # Port-only set drift: adding an unknown manifest param already covered; an
    # extra port-only key is covered by mystery_param, and here remove a
    # documented no-op marker so the no-op docs disagree with wiring.
    mutate_and_expect(
        "no-op key documented as wired", "must be documented as a no-op",
        readme=readme_text.replace(
            "| `out_dir` | \"results\" | directory; accepted no-op (not ported)",
            "| `out_dir` | \"results\" | directory; wired"))
    # Consumer missing the keep_realign twin producer dependency.
    mutate_and_expect(
        "genotyping VCF consumer missing twin dependency",
        "genotyping VCF consumer bcftools_stats lacks depends_on",
        rules=rules_text.replace(
            'depends_on = [\n    "genotyping_ug", "genotyping_ug_keep_realign",\n',
            'depends_on = [\n', 1))
    # depends_on twin-pair base without its twin.
    mutate_and_expect(
        "depends_on twin-pair base without twin",
        "depends_on twin-pair base vcf2genome but lacks twin",
        rules=rules_text.replace(
            'name = "genotyping_hc"\n',
            'name = "genotyping_hc"\ndepends_on = ["vcf2genome"]\n', 1))
    # Missing alias fail-fast guard on lanemerge_r2.
    lanemerge_r2_idx = main_text.index('name = "lanemerge_r2"')
    lr2_head, lr2_tail = main_text[:lanemerge_r2_idx], main_text[lanemerge_r2_idx:]
    lr2_tail = lr2_tail.replace(
        "upstream 'bam' flag is not supported", "bam is unsupported", 1)
    lr2_tail = lr2_tail.replace(
        "upstream 'input' is not supported", "input is unsupported", 1)
    mutate_and_expect(
        "input-start rule missing bam/input alias guards",
        "input-start rule lanemerge_r2 lacks bam/input alias fail-fast guard",
        main=lr2_head + lr2_tail)


# ---------------------------------------------------------------------------
# Executed helper tests
# ---------------------------------------------------------------------------

def helper_direct_tests():
    print("== executed filter_bam_fragment_length.py helper tests ==")
    helper = REPO / HELPER_REL
    with tempfile.TemporaryDirectory(prefix="eager-p3-helper-") as tmp:
        tmp = Path(tmp)
        inp = tmp / "input.bam"
        inp.write_text("FAKE_BAM\n", encoding="utf-8")
        env_base = os.environ.copy()
        env_base["PYTHONPATH"] = str(tb.FAKE_PYDEPS)
        env_base["EAGER_FAKE_PYSAM_READS"] = (
            "long=0:60,eq=0:35,short=0:34,unmapped=4:80")

        def run_helper(args, env_extra=None):
            env = env_base.copy()
            if env_extra:
                env.update(env_extra)
            return subprocess.run([sys.executable, str(helper)] + args,
                                  cwd=tmp, env=env, capture_output=True, text=True)

        def read_names(path):
            lines = path.read_text(encoding="utf-8").splitlines()
            if not lines or lines[0] != "BAMWRITE":
                raise AssertionError(f"unexpected fake BAM content: {lines!r}")
            out = []
            for line in lines[1:]:
                name, flag, length = line.split("\t")
                out.append((name, int(flag), int(length)))
            return out

        out_a = str(tmp / "all")
        res = run_helper(["-a", "-l", "35", "-o", out_a, str(inp)])
        ok(res.returncode == 0, f"helper -a run failed: {res.stderr}")
        if res.returncode == 0:
            recs = read_names(Path(out_a + ".filtered.bam"))
            names = [r[0] for r in recs]
            ok(names == ["long", "eq", "unmapped"],
               f"helper -a -l 35 must keep >=35bp mapped + unmapped: {recs}")
            ok(all(r[2] >= 35 for r in recs),
               f"helper numeric length assertion failed: {recs}")
            ok("short" not in names, "helper kept a 34bp read at -l 35")

        out_m = str(tmp / "mapped")
        res = run_helper(["-l", "35", "-o", out_m, str(inp)])
        ok(res.returncode == 0, f"helper mapped-only run failed: {res.stderr}")
        if res.returncode == 0:
            recs = read_names(Path(out_m + ".filtered.bam"))
            names = [r[0] for r in recs]
            ok(names == ["long", "eq"],
               f"helper without -a must exclude unmapped reads: {recs}")
            ok(all((r[1] & 4) == 0 for r in recs),
               "helper without -a kept an unmapped flag")
            ok(all(r[2] >= 35 for r in recs),
               "helper mapped-only length assertion failed")

        out_hi = str(tmp / "hi")
        res = run_helper(["-a", "-l", "80", "-o", out_hi, str(inp)])
        ok(res.returncode == 0, f"helper boundary run failed: {res.stderr}")
        if res.returncode == 0:
            recs = read_names(Path(out_hi + ".filtered.bam"))
            ok([r[0] for r in recs] == ["unmapped"],
               f"helper -a -l 80 must keep only the 80bp unmapped read: {recs}")

        out_none = str(tmp / "none")
        res = run_helper(["-a", "-l", "81", "-o", out_none, str(inp)])
        ok(res.returncode == 0, f"helper -l 81 run failed: {res.stderr}")
        if res.returncode == 0:
            lines = Path(out_none + ".filtered.bam").read_text(encoding="utf-8").splitlines()
            ok(lines == ["BAMWRITE"],
               f"helper -a -l 81 should write no reads, got {lines!r}")

        out_fail = str(tmp / "fail")
        res = run_helper(["-a", "-l", "35", "-o", out_fail, str(inp)],
                         {"EAGER_FAKE_PYSAM_FAIL": "1"})
        ok(res.returncode != 0, "helper must fail when pysam read fails")
        ok(not Path(out_fail + ".filtered.bam").exists(),
           "failing helper must not leave a filtered BAM")

        out_missing = str(tmp / "missing")
        res = run_helper(["-a", "-l", "35", "-o", out_missing, str(tmp / "missing.bam")])
        ok(res.returncode != 0, "helper must fail on missing input BAM")
        ok(not Path(out_missing + ".filtered.bam").exists(),
           "helper with missing input must not write output")


# ---------------------------------------------------------------------------
# Test helpers for executed sandbox tests
# ---------------------------------------------------------------------------

def immediate_value(args, flag):
    if flag not in args:
        return None
    i = args.index(flag)
    if i + 1 >= len(args):
        return None
    return args[i + 1]


def find_call(calls, tool, needle):
    for c in tb.calls_of(calls, tool):
        joined = " ".join(map(str, c.get("args", [])))
        if needle in joined:
            return c
    return None


def save_workflow_files(sb):
    return {rel: sb.path(rel).read_text(encoding="utf-8") for rel in WORKFLOW_FILES}


def restore_workflow_files(sb, saved):
    for rel, text in saved.items():
        sb.path(rel).write_text(text, encoding="utf-8")


def mutate_file(sb, rel, old, new, expected_count=None):
    path = sb.path(rel)
    text = path.read_text(encoding="utf-8")
    count = text.count(old)
    if expected_count is not None and count != expected_count:
        raise AssertionError(
            f"mutation anchor {old!r} in {rel} occurred {count} times, expected {expected_count}")
    if count == 0:
        raise AssertionError(f"mutation anchor not found in {rel}: {old!r}")
    path.write_text(text.replace(old, new), encoding="utf-8")


def clear_ext(sb):
    shutil.rmtree(sb.path("ext"), ignore_errors=True)


def write_gz_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(text)


def file_lines(path):
    return tb.read_text_any(path).splitlines()


# ---------------------------------------------------------------------------
# 1. snpcapture_bed
# ---------------------------------------------------------------------------

def snpcapture_tests(sb):
    print("== executed snpcapture_bed branch tests ==")
    clear_ext(sb)
    bed = sb.path("ext/snp_capture.bed")
    bed.parent.mkdir(parents=True, exist_ok=True)
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")

    def check_gff(calls, expected_path, label):
        ql = tb.calls_of(calls, "qualimap")
        if len(ql) != 1:
            return False
        args = ql[0]["args"]
        if expected_path is None:
            return "-gff" not in args
        i = args.index("-gff") if "-gff" in args else -1
        return (i >= 0 and i + 1 < len(args)
                and args[i + 1] == str(Path(expected_path).resolve()))

    sb.clean()
    res, calls = sb.run(target="qualimap_cohort_S1", label="snpcapture default off")
    if res.returncode == 0:
        ok(check_gff(calls, None, "default"),
           "snpcapture_bed empty must omit -gff from qualimap bamqc")
        ok(sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
           "qualimap report missing in default snpcapture off run")

    sb.clean()
    res, calls = sb.run("snpcapture_bed=ext/snp_capture.bed",
                        target="qualimap_cohort_S1", label="snpcapture on")
    if res.returncode == 0:
        ok(check_gff(calls, bed, "on"),
           f"snpcapture_bed must pass -gff <abs bed> to qualimap: {tb.flattened(calls)}")
        ok("-bam" in tb.calls_of(calls, "qualimap")[0]["args"],
           "qualimap -bam missing with snpcapture_bed")
        ok(tb.read_text_any(sb.path(
            "results/qualimap/S1_rmdup_bamqc/qualimapReport.html")).startswith("QUALIMAP|"),
           "qualimap report content wrong with snpcapture_bed")

    sb.clean()
    res, calls = sb.run("run_trim_bam=true", "snpcapture_bed=ext/snp_capture.bed",
                        target="qualimap_trimmed_cohort_S1",
                        label="snpcapture on qualimap_trimmed")
    if res.returncode == 0:
        ok(check_gff(calls, bed, "trimmed on"),
           "qualimap_trimmed must pass -gff when snpcapture_bed is set")
        ql = tb.calls_of(calls, "qualimap")
        ok(ql and "trimmed.bam" in " ".join(ql[0]["args"]),
           "qualimap_trimmed must still consume the trimmed BAM")

    for label, override, make_empty in (
            ("missing", "snpcapture_bed=ext/missing.bed", False),
            ("empty", "snpcapture_bed=ext/empty.bed", True)):
        if make_empty:
            (sb.path("ext/empty.bed")).write_text("", encoding="utf-8")
        sb.clean()
        report = sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html")
        report.parent.mkdir(parents=True, exist_ok=True)
        report.write_text("STALE\n", encoding="utf-8")
        res, calls = sb.run(override, target="qualimap_cohort_S1", expect=1,
                            label=f"snpcapture {label}")
        ok("snpcapture_bed missing/empty" in res.stdout,
           f"snpcapture_bed {label} must fail with explicit message")
        ok(not report.exists(),
           f"snpcapture_bed {label} must clear stale qualimap output")
        ok(not tb.calls_of(calls, "qualimap"),
           f"snpcapture_bed {label} must fail before invoking qualimap")

    # Mutation: drop the -gff argument; the assertion above must detect it.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "main.oxoflow", 'BED_ARGS=(-gff "$BED")',
                    'BED_ARGS=()', expected_count=2)
        sb.clean()
        res, calls = sb.run("snpcapture_bed=ext/snp_capture.bed",
                            target="qualimap_cohort_S1",
                            label="snpcapture mutation drop -gff")
        ok(res.returncode == 0,
           "snpcapture mutation sanity: workflow should still run after dropping -gff")
        if res.returncode == 0:
            ok(not check_gff(calls, bed, "mutation"),
               "mutation dropping qualimap -gff was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 2. clip_adapters_list
# ---------------------------------------------------------------------------

def clip_adapters_list_tests(sb):
    print("== executed clip_adapters_list branch tests ==")
    clear_ext(sb)
    adapters = sb.path("ext/adapters.txt")
    adapters.parent.mkdir(parents=True, exist_ok=True)
    adapters.write_text("AGATCGGAAGAGC\nAGATCGGAAGAGC\n", encoding="utf-8")

    def check_default(args):
        return ("--adapter1" in args and "--adapter2" in args
                and "--adapter-list" not in args and "--trimns" in args)

    def check_list(args):
        return (find_value(args, "--adapter-list") == str(adapters.resolve())
                and "--adapter1" not in args and "--adapter2" not in args
                and "--trimns" in args and "--trimqualities" in args)

    def find_value(args, flag):
        i = args.index(flag) if flag in args else -1
        return args[i + 1] if 0 <= i < len(args) - 1 else None

    sb.clean()
    res, calls = sb.run(target="adapter_removal_cohort_S1",
                        label="clip_adapters_list default")
    if res.returncode == 0:
        ar = tb.calls_of(calls, "AdapterRemoval")
        ok(len(ar) == 1 and check_default(ar[0]["args"]),
           f"default adapter_removal must use --adapter1/--adapter2: {tb.flattened(calls)}")
        ok(find_value(ar[0]["args"], "--adapter1")
           == "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
           "default forward adapter value changed")
        ok(find_value(ar[0]["args"], "--adapter2")
           == "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA",
           "default reverse adapter value changed")

    sb.clean()
    res, calls = sb.run("clip_adapters_list=ext/adapters.txt",
                        target="adapter_removal_cohort_S1",
                        label="clip_adapters_list on")
    if res.returncode == 0:
        ar = tb.calls_of(calls, "AdapterRemoval")
        ok(len(ar) == 1 and check_list(ar[0]["args"]),
           f"clip_adapters_list must pass --adapter-list and omit adapter1/2: "
           f"{tb.flattened(calls)}")
        ok("--minlength" in ar[0]["args"] and "--minquality" in ar[0]["args"],
           "clip_adapters_list trim branch dropped minlength/minquality")
        settings = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.settings")
        ok(settings.exists() and str(adapters) in settings.read_text(encoding="utf-8"),
           "adapter settings output must record the adapter-list argument")

    sb.clean()
    res, calls = sb.run("complexity_filter_poly_g=true", "colour_chemistry=2",
                        "clip_adapters_list=ext/adapters.txt",
                        target="adapter_removal_fastp_cohort_S1",
                        label="clip_adapters_list fastp on")
    if res.returncode == 0:
        ar = tb.calls_of(calls, "AdapterRemoval")
        ok(len(ar) == 1 and check_list(ar[0]["args"]),
           f"adapter_removal_fastp must honor --adapter-list: {tb.flattened(calls)}")

    sb.clean()
    res, calls = sb.run("skip_trim=true", "clip_adapters_list=ext/adapters.txt",
                        target="adapter_removal_cohort_S1",
                        label="clip_adapters_list skip_trim")
    if res.returncode == 0:
        ar = tb.calls_of(calls, "AdapterRemoval")
        args = ar[0]["args"] if ar else []
        ok(len(ar) == 1 and "--adapter-list" not in args
           and find_value(args, "--adapter1") == ""
           and find_value(args, "--adapter2") == "" and "--trimns" not in args,
           f"skip_trim=true must ignore adapter-list and pass empty adapters: {args}")

    for label, override, make_empty in (
            ("missing", "clip_adapters_list=ext/missing_adapters.txt", False),
            ("empty", "clip_adapters_list=ext/empty_adapters.txt", True)):
        if make_empty:
            (sb.path("ext/empty_adapters.txt")).write_text("", encoding="utf-8")
        sb.clean()
        stale = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE\n", encoding="utf-8")
        res, calls = sb.run(override, target="adapter_removal_cohort_S1",
                            expect=1, label=f"clip_adapters_list {label}")
        ok("clip_adapters_list missing/empty" in res.stdout,
           f"clip_adapters_list {label} must fail with explicit message")
        ok(not stale.exists(),
           f"clip_adapters_list {label} must clear stale adapter output")
        ok(not tb.calls_of(calls, "AdapterRemoval"),
           f"clip_adapters_list {label} must fail before AdapterRemoval")

    # Mutation: ignore the list in the trim branch and fall back to adapters.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "main.oxoflow",
                    '--adapter-list "$ADAPTER_LIST"',
                    '--adapter1 {config.clip_forward_adaptor} --adapter2 {config.clip_reverse_adaptor}',
                    expected_count=2)
        sb.clean()
        res, calls = sb.run("clip_adapters_list=ext/adapters.txt",
                            target="adapter_removal_cohort_S1",
                            label="clip_adapters_list mutation ignore list")
        ok(res.returncode == 0,
           "clip_adapters_list mutation sanity: workflow should still run")
        if res.returncode == 0:
            ar = tb.calls_of(calls, "AdapterRemoval")
            ok(not (ar and check_list(ar[0]["args"])),
               "mutation ignoring clip_adapters_list was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 3. bam_filter_minreadlength + bundled helper rule integration
# ---------------------------------------------------------------------------

def minreadlength_tests(sb):
    print("== executed bam_filter_minreadlength branch tests ==")
    helper_name = sb.path(HELPER_REL)
    helper_saved = helper_name.read_bytes() if helper_name.exists() else None
    saved = save_workflow_files(sb)

    def filtered_records():
        path = sb.path("results/samtools/filter/S1.filtered.bam")
        return file_lines(path) if path.exists() else []

    def minlen_predicate():
        recs = filtered_records()
        return (recs and recs[0] == "BAMWRITE"
                and any(line.startswith("long\t0\t60") for line in recs[1:])
                and not any(line.startswith("short\t") for line in recs[1:]))

    # minlen=0 default discard path remains the direct samtools view branch.
    sb.clean()
    res, calls = sb.run("run_bam_filtering=true",
                        target="samtools_filter_cohort_S1",
                        label="minreadlength default 0 discard")
    if res.returncode == 0:
        recs = filtered_records()
        ok(recs and recs[0].startswith("VIEW_FILTERED|"),
           "minreadlength=0 discard must use direct samtools view output")
        ok(tb.has_call(calls, "samtools", "view", "-F4"),
           "minreadlength=0 discard must run samtools view with -F4")
        ok(not sb.path("results/samtools/filter/tmp_mapped.bam").exists(),
           "minreadlength=0 must not leave tmp_mapped.bam")
        ok(sb.path("results/samtools/filter/S1.unmapped.fastq.gz").exists()
           and sb.path("results/samtools/filter/S1.unmapped.fastq.gz").stat().st_size == 0,
           "discard branch must keep its empty unmapped FASTQ placeholder")

    # minlen>0 discard: helper executes real bundled script with fake reads.
    for label, unmapped_type in (("discard", "discard"), ("fastq", "fastq")):
        sb.clean()
        scratch_root = sb.path("scratch-root")
        shutil.rmtree(scratch_root, ignore_errors=True)
        scratch_root.mkdir()
        res, calls = sb.run(
            "run_bam_filtering=true",
            f"bam_unmapped_type={unmapped_type}",
            "bam_filter_minreadlength=35",
            target="samtools_filter_cohort_S1",
            env_extra={
                "TMPDIR": str(scratch_root),
                "EAGER_FAKE_PYSAM_READS": "long=0:60,short=0:10",
            },
            label=f"minreadlength 35 {label}",
        )
        if res.returncode == 0:
            recs = filtered_records()
            ok(bool(recs and recs[0] == "BAMWRITE"
                    and any(l.startswith("long\t0\t60") for l in recs[1:])
                    and not any(l.startswith("short\t") for l in recs[1:])),
               f"minreadlength={35} {label} must keep 60bp and drop 10bp reads: {recs}")
            ok(sb.path("results/samtools/filter/S1.filtered.bam.bai").exists(),
               f"minreadlength {label} must index the filtered BAM")
            ok(not sb.path("results/samtools/filter/tmp_mapped.bam").exists()
               and not sb.path("results/samtools/filter/S1.unmapped.bam").exists(),
               f"minreadlength {label} must not leave scratch/tmp BAMs in results")
            ok(list(scratch_root.iterdir()) == [],
               f"minreadlength {label} must clean its per-rule scratch dir: "
               f"{list(scratch_root.iterdir())}")
            if unmapped_type == "fastq":
                ok("FASTQ_UNMAPPED" in tb.read_text_any(
                    sb.path("results/samtools/filter/S1.unmapped.fastq.gz")),
                   "minreadlength fastq branch must emit unmapped FASTQ")
                ok(tb.has_call(calls, "samtools", "view", "-f4"),
                   "minreadlength fastq branch must run samtools view -f4")
            else:
                ok(tb.has_call(calls, "samtools", "view", "-F4"),
                   "minreadlength discard branch must run samtools view -F4")

    # Numeric predicate must be true on the real branch; mutation bypassing the
    # helper (forcing the direct-view minlen=0 branch) must make it false.
    sb.clean()
    scratch_root = sb.path("scratch-root")
    shutil.rmtree(scratch_root, ignore_errors=True)
    scratch_root.mkdir()
    res, _ = sb.run(
        "run_bam_filtering=true", "bam_unmapped_type=discard",
        "bam_filter_minreadlength=35", target="samtools_filter_cohort_S1",
        env_extra={"TMPDIR": str(scratch_root),
                   "EAGER_FAKE_PYSAM_READS": "long=0:60,short=0:10"},
        label="minreadlength predicate baseline")
    ok(res.returncode == 0 and minlen_predicate(),
       "minreadlength baseline predicate must pass on executed branch")
    try:
        mutate_file(sb, "rules/branches.oxoflow",
                    'if [ "$MINLEN" -eq 0 ]; then\n      samtools view -h "$BAM" -@ {threads} -F4',
                    'if true; then\n      samtools view -h "$BAM" -@ {threads} -F4',
                    expected_count=1)
        sb.clean()
        res, _ = sb.run(
            "run_bam_filtering=true", "bam_unmapped_type=discard",
            "bam_filter_minreadlength=35", target="samtools_filter_cohort_S1",
            env_extra={"TMPDIR": str(scratch_root),
                       "EAGER_FAKE_PYSAM_READS": "long=0:60,short=0:10"},
            label="minreadlength mutation ignore filter")
        ok(res.returncode == 0,
           "minreadlength mutation sanity: direct-view workflow should still run")
        if res.returncode == 0:
            ok(not minlen_predicate(),
               "mutation ignoring bam_filter_minreadlength was not detected")
    finally:
        restore_workflow_files(sb, saved)

    # Invalid values fail fast and clear stale outputs.
    for value in ("-1", "abc"):
        sb.clean()
        stale = sb.path("results/samtools/filter/S1.filtered.bam")
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text("STALE\n", encoding="utf-8")
        stale_bai = sb.path("results/samtools/filter/S1.filtered.bam.bai")
        stale_bai.write_text("STALE\n", encoding="utf-8")
        res, _ = sb.run(
            "run_bam_filtering=true", "bam_unmapped_type=discard",
            f"bam_filter_minreadlength={value}", target="samtools_filter_cohort_S1",
            expect=1, label=f"minreadlength invalid {value}")
        ok("bam_filter_minreadlength" in res.stdout,
           f"invalid bam_filter_minreadlength={value} must fail with explicit message")
        ok(not stale.exists() and not stale_bai.exists(),
           f"invalid bam_filter_minreadlength={value} must clear stale outputs")

    # Helper missing fails closed before samtools view / outputs.
    sb.clean()
    helper_name.rename(str(helper_name) + ".bak")
    try:
        res, calls = sb.run(
            "run_bam_filtering=true", "bam_unmapped_type=discard",
            "bam_filter_minreadlength=35", target="samtools_filter_cohort_S1",
            expect=1, label="minreadlength missing helper")
        ok("bundled helper missing/empty" in res.stdout,
           "missing bundled helper must fail with explicit message")
        ok(not sb.path("results/samtools/filter/S1.filtered.bam").exists(),
           "missing helper must not leave a filtered BAM")
        ok(not sb.path("results/samtools/filter/S1.filtered.bam.bai").exists(),
           "missing helper must not leave a BAI")
    finally:
        if helper_saved is not None:
            helper_name.write_bytes(helper_saved)

    # Helper failure injection: scratch cleaned and stale/partial outputs removed.
    sb.clean()
    scratch_root = sb.path("scratch-root")
    shutil.rmtree(scratch_root, ignore_errors=True)
    scratch_root.mkdir()
    stale = sb.path("results/samtools/filter/S1.filtered.bam")
    stale.parent.mkdir(parents=True, exist_ok=True)
    stale.write_text("STALE\n", encoding="utf-8")
    sb.path("results/samtools/filter/S1.filtered.bam.bai").write_text(
        "STALE\n", encoding="utf-8")
    sb.path("results/samtools/filter/S1.unmapped.fastq.gz").write_text(
        "STALE\n", encoding="utf-8")
    res, _ = sb.run(
        "run_bam_filtering=true", "bam_unmapped_type=discard",
        "bam_filter_minreadlength=35", target="samtools_filter_cohort_S1",
        expect=1,
        env_extra={"TMPDIR": str(scratch_root),
                   "EAGER_FAKE_PYSAM_FAIL": "1"},
        label="minreadlength helper failure injection")
    ok(not stale.exists()
       and not sb.path("results/samtools/filter/S1.filtered.bam.bai").exists()
       and not sb.path("results/samtools/filter/S1.unmapped.fastq.gz").exists(),
       "failed helper must clear stale/partial rule outputs")
    ok(list(scratch_root.iterdir()) == [],
       f"failed helper must clean scratch: {list(scratch_root.iterdir())}")


# ---------------------------------------------------------------------------
# 4. gatk_dbsnp
# ---------------------------------------------------------------------------

def gatk_dbsnp_tests(sb):
    print("== executed gatk_dbsnp branch tests ==")
    clear_ext(sb)
    db = sb.path("ext/dbsnp.vcf")
    db.parent.mkdir(parents=True, exist_ok=True)
    db.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")

    def ug_args(calls):
        c = find_call(calls, "gatk3", "UnifiedGenotyper")
        return c["args"] if c else []

    def dbsnp_ok(args, expected_abs, after_flag):
        if "--dbsnp" not in args:
            return False
        i = args.index("--dbsnp")
        return (i + 1 < len(args)
                and args[i + 1] == str(Path(expected_abs).resolve())
                and after_flag in args and i > args.index(after_flag))

    # Default UG: no --dbsnp anywhere in gatk3 calls.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        target="genotyping_ug_cohort_S1",
                        label="gatk_dbsnp default off")
    if res.returncode == 0:
        g3 = tb.calls_of(calls, "gatk3")
        ok(len(g3) == 3, f"default UG must run 3 gatk3 steps, got {len(g3)}")
        ok(all("--dbsnp" not in c["args"] for c in g3),
           "gatk_dbsnp empty must omit --dbsnp from all gatk3 steps")
        ok(sb.path("results/genotyping/S1.unifiedgenotyper.vcf.gz").exists(),
           "default UG VCF missing")

    # UG with dbSNP: --dbsnp after -nt, before --genotype_likelihoods_model.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "gatk_dbsnp=ext/dbsnp.vcf",
                        target="genotyping_ug_cohort_S1",
                        label="gatk_dbsnp UG on")
    if res.returncode == 0:
        args = ug_args(calls)
        ok(dbsnp_ok(args, db, "-nt") and
           (args.index("--dbsnp") < args.index("--genotype_likelihoods_model")),
           f"UG --dbsnp must follow -nt and precede genotype model: {args}")
        ok(all("--dbsnp" not in c["args"]
               for c in tb.calls_of(calls, "gatk3")
               if "RealignerTargetCreator" in c["args"]
               or "IndelRealigner" in c["args"]),
           "gatk_dbsnp must be passed only to UnifiedGenotyper, not realignment steps")

    # HC with dbSNP: --dbsnp after -O.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=hc",
                        "gatk_dbsnp=ext/dbsnp.vcf",
                        target="genotyping_hc_cohort_S1",
                        label="gatk_dbsnp HC on")
    if res.returncode == 0:
        hc = find_call(calls, "gatk", "HaplotypeCaller")
        args = hc["args"] if hc else []
        ok(dbsnp_ok(args, db, "-O") and "--dbsnp" in args,
           f"HaplotypeCaller --dbsnp must follow -O with abs path: {args}")
        ok(args.index("--dbsnp") < args.index("-stand-call-conf"),
           "HaplotypeCaller --dbsnp should precede -stand-call-conf")
        ok(sb.path("results/genotyping/S1.haplotypecaller.vcf.gz").exists(),
           "HC VCF missing with gatk_dbsnp")

    # Default HC without dbSNP.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=hc",
                        target="genotyping_hc_cohort_S1",
                        label="gatk_dbsnp HC default off")
    if res.returncode == 0:
        hc = find_call(calls, "gatk", "HaplotypeCaller")
        args = hc["args"] if hc else []
        ok(args and "--dbsnp" not in args,
           "HC default must omit --dbsnp when gatk_dbsnp empty")

    # UG RG path with dbSNP.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_multivcfanalyzer=true",
                        "gatk_dbsnp=ext/dbsnp.vcf",
                        target="genotyping_ug_rg_cohort_S1",
                        label="gatk_dbsnp UG RG on")
    if res.returncode == 0:
        args = ug_args(calls)
        ok(dbsnp_ok(args, db, "-nt"),
           f"UG RG path must pass --dbsnp after -nt: {args}")

    # Missing and empty dbSNP fail closed, clear stale VCF, no genotyper call.
    empty_db = sb.path("ext/empty.vcf")
    empty_db.write_text("", encoding="utf-8")
    for label, override in (
            ("missing", "gatk_dbsnp=ext/missing.vcf"),
            ("empty", "gatk_dbsnp=ext/empty.vcf")):
        for tool_name, target, stale_rel in (
                ("ug", "genotyping_ug_cohort_S1",
                 "results/genotyping/S1.unifiedgenotyper.vcf.gz"),
                ("hc", "genotyping_hc_cohort_S1",
                 "results/genotyping/S1.haplotypecaller.vcf.gz")):
            sb.clean()
            stale = sb.path(stale_rel)
            stale.parent.mkdir(parents=True, exist_ok=True)
            stale.write_text("STALE\n", encoding="utf-8")
            res, calls = sb.run("run_genotyping=true",
                                f"genotyping_tool={tool_name}", override,
                                target=target, expect=1,
                                label=f"gatk_dbsnp {label} {tool_name}")
            ok("gatk_dbsnp missing/empty" in res.stdout,
               f"gatk_dbsnp {label} ({tool_name}) must fail with explicit message")
            ok(not stale.exists(),
               f"gatk_dbsnp {label} ({tool_name}) must clear stale VCF")
            ok(not find_call(calls, "gatk3", "UnifiedGenotyper")
               and not find_call(calls, "gatk", "HaplotypeCaller"),
               f"gatk_dbsnp {label} ({tool_name}) must fail before genotyping")

    # Mutation: ignore gatk_dbsnp in UG/HC; predicate above must detect it.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "rules/branches.oxoflow",
                    'DBSNP_ARGS=(--dbsnp "$DBSNP")', 'DBSNP_ARGS=()',
                    expected_count=5)
        sb.clean()
        res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                            "gatk_dbsnp=ext/dbsnp.vcf",
                            target="genotyping_ug_cohort_S1",
                            label="gatk_dbsnp mutation ignore UG")
        ok(res.returncode == 0,
           "gatk_dbsnp mutation sanity: workflow should still run")
        if res.returncode == 0:
            args = ug_args(calls)
            ok(not dbsnp_ok(args, db, "-nt"),
               "mutation ignoring gatk_dbsnp was not detected")
        sb.clean()
        res, calls = sb.run("run_genotyping=true", "genotyping_tool=hc",
                            "gatk_dbsnp=ext/dbsnp.vcf",
                            target="genotyping_hc_cohort_S1",
                            label="gatk_dbsnp mutation ignore HC")
        if res.returncode == 0:
            hc = find_call(calls, "gatk", "HaplotypeCaller")
            args = hc["args"] if hc else []
            ok(not dbsnp_ok(args, db, "-O"),
               "mutation ignoring gatk_dbsnp in HC was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 5. gatk_ug_keep_realign_bam
# ---------------------------------------------------------------------------

def keep_realign_tests(sb):
    print("== executed gatk_ug_keep_realign_bam branch tests ==")

    def realign_ok(calls, sample="S1"):
        bam = sb.path(f"results/genotyping/{sample}.realign.bam")
        bai = sb.path(f"results/genotyping/{sample}.realign.bam.bai")
        vcf = sb.path(f"results/genotyping/{sample}.unifiedgenotyper.vcf.gz")
        if not (bam.exists() and bai.exists() and vcf.exists()):
            return False
        if not tb.read_text_any(bam).startswith("REALIGNED_BAM|"):
            return False
        if f"{sample}.realign.bam" not in tb.read_text_any(bai):
            return False
        idx = [c for c in tb.calls_of(calls, "samtools")
               if c["args"] and c["args"][0] == "index"
               and any(a.endswith(f"{sample}.realign.bam") for a in c["args"])]
        return bool(idx)

    def realign_absent(sample="S1"):
        base = sb.path(f"results/genotyping/{sample}.realign")
        return (not sb.path(f"results/genotyping/{sample}.realign.bam").exists()
                and not sb.path(f"results/genotyping/{sample}.realign.bam.bai").exists()
                and not sb.path(f"results/genotyping/{sample}.realign.bai").exists())

    # Default UG removes realign files (and stale ones from before).
    sb.clean()
    stale_bam = sb.path("results/genotyping/S1.realign.bam")
    stale_bam.parent.mkdir(parents=True, exist_ok=True)
    stale_bam.write_text("STALE\n", encoding="utf-8")
    sb.path("results/genotyping/S1.realign.bam.bai").write_text(
        "STALE\n", encoding="utf-8")
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        target="genotyping_ug_cohort_S1",
                        label="keep_realign default false")
    if res.returncode == 0:
        ok(realign_absent(),
           "default genotyping_ug must remove realign BAM/BAI (including stale)")
        ok(not any(c["args"] and c["args"][0] == "index"
                   and any("realign.bam" in a for a in c["args"])
                   for c in tb.calls_of(calls, "samtools")),
           "default genotyping_ug must not index realign.bam")
        ok(sb.path("results/genotyping/S1.unifiedgenotyper.vcf.gz").exists(),
           "default genotyping_ug VCF missing")

    # Keep true UG: VCF + realign BAM + .realign.bam.bai.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "gatk_ug_keep_realign_bam=true",
                        target="genotyping_ug_keep_realign_cohort_S1",
                        label="keep_realign UG true")
    if res.returncode == 0:
        ok(realign_ok(calls),
           "gatk_ug_keep_realign_bam=true must keep and index S1.realign.bam")
        bam = sb.path("results/genotyping/S1.realign.bam")
        ok(f"S1.realign.bam" in tb.read_text_any(bam),
           "kept realign BAM content must reference the input")
        ok(not sb.path("results/genotyping/S1.realign.bai").exists(),
           "keep true must publish .realign.bam.bai, not stale .realign.bai")

    # Keep true UG RG path.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_multivcfanalyzer=true",
                        "gatk_ug_keep_realign_bam=true",
                        target="genotyping_ug_rg_keep_realign_cohort_S1",
                        label="keep_realign UG RG true")
    if res.returncode == 0:
        ok(realign_ok(calls),
           "keep true UG RG path must keep/index S1.realign.bam")
        ok(sb.path("results/genotyping/S1_rg.bam").exists(),
           "keep true UG RG path must still stage the RG BAM")

    # Default UG RG path removes realign files.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_multivcfanalyzer=true",
                        target="genotyping_ug_rg_cohort_S1",
                        label="keep_realign UG RG default false")
    if res.returncode == 0:
        ok(realign_absent(),
           "default genotyping_ug_rg must remove realign BAM/BAI")

    # Toggle true -> false with --rerun removes previously kept realign files.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "gatk_ug_keep_realign_bam=true",
                    target="genotyping_ug_keep_realign_cohort_S1",
                    label="keep_realign toggle keep first")
    ok(res.returncode == 0 and sb.path("results/genotyping/S1.realign.bam").exists(),
       "keep_realign toggle setup must produce realign.bam")
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "gatk_ug_keep_realign_bam=false",
                    target="genotyping_ug_cohort_S1", rerun=True,
                    label="keep_realign toggle default rerun")
    if res.returncode == 0:
        ok(realign_absent(),
           "rerunning with gatk_ug_keep_realign_bam=false must remove kept realign files")

    # Failure injection after realign creation: trap clears partial realign/VCF.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "gatk_ug_keep_realign_bam=true",
                    target="genotyping_ug_keep_realign_cohort_S1",
                    expect=1,
                    env_extra={"STUB_FAIL": "samtools",
                               "STUB_FAIL_ARGS": "realign.bam"},
                    label="keep_realign index failure injection")
    ok(not sb.path("results/genotyping/S1.realign.bam").exists()
       and not sb.path("results/genotyping/S1.realign.bam.bai").exists()
       and not sb.path("results/genotyping/S1.unifiedgenotyper.vcf.gz").exists(),
       "failed keep_realign twin must remove partial realign/VCF outputs")

    # Mutation: drop samtools index + BAI check; predicate must detect.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "rules/branches.oxoflow",
                    'samtools index {sample}.realign.bam\ntest -s {sample}.realign.bam.bai',
                    'true',
                    expected_count=2)
        sb.clean()
        res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                            "gatk_ug_keep_realign_bam=true",
                            target="genotyping_ug_keep_realign_cohort_S1",
                            expect=1,
                            label="keep_realign mutation drop index")
        ok(not realign_ok(calls),
           "mutation dropping realign samtools index was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 6. vcf2genome_outfile + vcf2genome_header
# ---------------------------------------------------------------------------

def vcf2genome_tests(sb):
    print("== executed vcf2genome_outfile / vcf2genome_header branch tests ==")
    base_out = sb.path("results/consensus_sequence")

    def default_outputs_ok():
        files = [base_out / "S1.fasta.gz",
                 base_out / "S1.fasta_refmod.fasta.gz",
                 base_out / "S1.fasta_uncertainty.fasta.gz"]
        return all(f.exists() and f.stat().st_size > 0 for f in files)

    def header_ok(header):
        fasta = tb.read_text_any(base_out / "S1.fasta.gz").splitlines()
        refmod = tb.read_text_any(base_out / "S1.fasta_refmod.fasta.gz").splitlines()
        unc = tb.read_text_any(base_out / "S1.fasta_uncertainty.fasta.gz").splitlines()
        return (fasta and fasta[0] == f">{header}"
                and refmod and refmod[0] == f">{header}_refmod"
                and unc and unc[0] == f">{header}_uncertainty"
                and any(l.startswith("CONSENSUS|") for l in fasta)
                and any(l.startswith("REFMOD|") for l in refmod)
                and any(l.startswith("UNCERTAIN|") for l in unc))

    # Default vcf2genome: sample-name header and default output names.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true", target="vcf2genome_cohort_S1",
                        label="vcf2genome default")
    if res.returncode == 0:
        ok(default_outputs_ok(), "default vcf2genome outputs missing")
        ok(header_ok("S1"),
           "default vcf2genome must use sample name as -draftname and FASTA header")
        vg = find_call(calls, "vcf2genome", "-draft")
        args = vg["args"] if vg else []
        ok(immediate_value(args, "-draft") == "S1.fasta"
           and immediate_value(args, "-draftname") == "S1",
           f"default vcf2genome args wrong: {args}")
        ok(not (base_out / "S1_custom.fasta.gz").exists(),
           "default vcf2genome must not emit a suffixed output")

    # Header override with default output name.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true", "vcf2genome_header=my_consensus",
                        target="vcf2genome_cohort_S1",
                        label="vcf2genome header override")
    if res.returncode == 0:
        ok(default_outputs_ok(), "header override must keep default output filenames")
        ok(header_ok("my_consensus"),
           "vcf2genome_header must set -draftname and all three FASTA headers")
        vg = find_call(calls, "vcf2genome", "-draft")
        args = vg["args"] if vg else []
        ok(immediate_value(args, "-draftname") == "my_consensus",
           f"vcf2genome_header must be passed as -draftname: {args}")

    # Named outfile + header override.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true", "vcf2genome_outfile=run42",
                        "vcf2genome_header=run42_header",
                        target="vcf2genome_named_outfile_cohort_S1",
                        label="vcf2genome named outfile + header")
    if res.returncode == 0:
        names = ["S1_run42.fasta.gz",
                 "S1_run42.fasta_refmod.fasta.gz",
                 "S1_run42.fasta_uncertainty.fasta.gz"]
        ok(all((base_out / n).exists() and (base_out / n).stat().st_size > 0
               for n in names),
           f"vcf2genome_outfile must emit upstream {names}")
        ok(not default_outputs_ok(),
           "named outfile must not also emit default S1.fasta*.gz outputs")
        ok(tb.read_text_any(base_out / names[0]).startswith(">run42_header\n"),
           "named outfile must honor vcf2genome_header")
        ok("CONSENSUS|" in tb.read_text_any(base_out / names[0])
           and "REFMOD|" in tb.read_text_any(base_out / names[1])
           and "UNCERTAIN|" in tb.read_text_any(base_out / names[2]),
           "named outfile content markers missing")
        vg = find_call(calls, "vcf2genome", "-draft")
        args = vg["args"] if vg else []
        ok(immediate_value(args, "-draft") == "S1_run42.fasta"
           and immediate_value(args, "-refMod") == "S1_run42.fasta_refmod.fasta"
           and immediate_value(args, "-uncertain") == "S1_run42.fasta_uncertainty.fasta"
           and immediate_value(args, "-draftname") == "run42_header",
           f"named vcf2genome args wrong: {args}")
        ok(not (base_out / "S1.unifiedgenotyper.vcf").exists()
           and not (base_out / "S1.unifiedgenotyper.vcf.gz").exists(),
           "named vcf2genome must clean its local staged VCF copies")

    # Named outfile stale overwrite + failure injection.
    sb.clean()
    stale = base_out / "S1_run42.fasta.gz"
    stale.parent.mkdir(parents=True, exist_ok=True)
    stale.write_text("STALE\n", encoding="utf-8")
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_vcf2genome=true", "vcf2genome_outfile=run42",
                    target="vcf2genome_named_outfile_cohort_S1",
                    label="vcf2genome named stale overwrite")
    if res.returncode == 0:
        ok("STALE" not in tb.read_text_any(stale),
           "named vcf2genome rerun must overwrite stale output")
    sb.clean()
    for n in ("S1_run42.fasta.gz", "S1_run42.fasta_refmod.fasta.gz",
              "S1_run42.fasta_uncertainty.fasta.gz"):
        p = base_out / n
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE\n", encoding="utf-8")
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_vcf2genome=true", "vcf2genome_outfile=run42",
                    target="vcf2genome_named_outfile_cohort_S1", expect=1,
                    env_extra={"STUB_FAIL": "vcf2genome"},
                    label="vcf2genome named failure injection")
    ok(all(not (base_out / n).exists() for n in (
        "S1_run42.fasta.gz", "S1_run42.fasta_refmod.fasta.gz",
        "S1_run42.fasta_uncertainty.fasta.gz")),
       "failed named vcf2genome must clear stale/partial outputs")

    # Invalid outfile characters fail fast in the shell.
    for value in ("bad@name", "bad name"):
        sb.clean()
        res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                            "run_vcf2genome=true",
                            f"vcf2genome_outfile={value}",
                            target="vcf2genome_named_outfile_cohort_S1",
                            expect=1,
                            label=f"vcf2genome invalid outfile {value!r}")
        ok("vcf2genome_outfile must be a single safe filename component" in res.stdout,
           f"invalid vcf2genome_outfile={value!r} must fail with explicit message")
        ok(not find_call(calls, "vcf2genome", "-draft"),
           f"invalid vcf2genome_outfile={value!r} must fail before vcf2genome")

    # Mutation: ignore vcf2genome_header in both twins.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "rules/branches.oxoflow",
                    'if [ -n "{config.vcf2genome_header}" ]; then',
                    'if false; then', expected_count=2)
        sb.clean()
        res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true", "vcf2genome_header=my_consensus",
                        target="vcf2genome_cohort_S1",
                        label="vcf2genome mutation ignore header")
        ok(res.returncode == 0,
           "vcf2genome header mutation sanity: workflow should still run")
        if res.returncode == 0:
            ok(not header_ok("my_consensus"),
               "mutation ignoring vcf2genome_header was not detected")

        restore_workflow_files(sb, saved)
        mutate_file(sb, "rules/branches.oxoflow",
                    'BASE="{sample}_{config.vcf2genome_outfile}.fasta"',
                    'BASE="{sample}.fasta"', expected_count=1)
        sb.clean()
        res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true", "vcf2genome_outfile=run42",
                        target="vcf2genome_named_outfile_cohort_S1",
                        expect=1,
                        label="vcf2genome mutation ignore outfile name")
        named = [base_out / "S1_run42.fasta.gz",
                 base_out / "S1_run42.fasta_refmod.fasta.gz",
                 base_out / "S1_run42.fasta_uncertainty.fasta.gz"]
        ok(res.returncode != 0 or not all(p.exists() for p in named),
           "mutation ignoring vcf2genome_outfile name was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 7. additional_vcf_files
# ---------------------------------------------------------------------------

def additional_vcf_tests(sb):
    print("== executed additional_vcf_files branch tests ==")
    clear_ext(sb)

    def run_mva(*overrides, **kwargs):
        kwargs.setdefault("samples", "first:2")
        return sb.run(*overrides, **kwargs)
    extras = sb.path("ext/extras")
    extras.mkdir(parents=True, exist_ok=True)
    extra1 = extras / "extra1.vcf.gz"
    write_gz_text(extra1, "EXTRA1_HEADER\n")
    extra2 = extras / "extra2.vcf"
    extra2.write_text("EXTRA2_HEADER\n", encoding="utf-8")

    def snp_text():
        p = sb.path("results/multivcfanalyzer/snpTable.tsv.gz")
        return tb.read_text_any(p) if p.exists() else ""

    def workdir_vcfs():
        d = sb.path("results/multivcfanalyzer")
        if not d.exists():
            return []
        return sorted(list(d.glob("*.vcf")) + list(d.glob("*.vcf.gz")))

    base_overrides = ("run_genotyping=true", "genotyping_tool=ug",
                      "run_multivcfanalyzer=true")

    # Default: only sample VCFs, no extra files.
    sb.clean()
    res, calls = run_mva(*base_overrides, target="multivcfanalyzer",
                        label="additional_vcf_files default off")
    if res.returncode == 0:
        txt = snp_text()
        ok("S1.unifiedgenotyper.vcf=" in txt
           and "S2.unifiedgenotyper.vcf=" in txt,
           "default multivcfanalyzer must consume S1/S2 sample VCFs")
        ok("extra1.vcf" not in txt and "extra2.vcf" not in txt,
           "default multivcfanalyzer must not consume extra VCFs")
        mva = tb.calls_of(calls, "multivcfanalyzer")
        vcfs = [a for a in (mva[0]["args"] if mva else []) if a.endswith(".vcf")]
        ok(len(vcfs) == 2,
           f"default multivcfanalyzer should receive 2 sample VCFs, got {vcfs}")
        ok(not workdir_vcfs(),
           f"multivcfanalyzer must clean staged VCFs: {workdir_vcfs()}")

    # Glob with .vcf.gz and plain .vcf extras.
    sb.clean()
    res, calls = run_mva(*base_overrides,
                        "additional_vcf_files=ext/extras/*.vcf*",
                        target="multivcfanalyzer",
                        label="additional_vcf_files glob")
    if res.returncode == 0:
        txt = snp_text()
        ok("extra1.vcf=EXTRA1_HEADER" in txt,
           f"additional_vcf_files .vcf.gz extra not staged/decompressed: {txt[:600]}")
        ok("extra2.vcf=EXTRA2_HEADER" in txt,
           f"additional_vcf_files plain .vcf extra not staged: {txt[:600]}")
        ok("S1.unifiedgenotyper.vcf=" in txt and "S2.unifiedgenotyper.vcf=" in txt,
           "additional_vcf_files must keep sample VCFs in MultiVCFAnalyzer")
        mva = tb.calls_of(calls, "multivcfanalyzer")
        vcfs = [a for a in (mva[0]["args"] if mva else []) if a.endswith(".vcf")]
        ok(len(vcfs) == 4 and "extra1.vcf" in vcfs and "extra2.vcf" in vcfs,
           f"multivcfanalyzer must receive 4 VCFs incl extras, got {vcfs}")
        ok(not workdir_vcfs(),
           f"extra VCF copies must be removed after run: {workdir_vcfs()}")
        ok(extra1.exists() and gzip.decompress(extra1.read_bytes()).decode().startswith(
            "EXTRA1_HEADER"),
           "source additional .vcf.gz must remain untouched")
        ok(extra2.read_text(encoding="utf-8").startswith("EXTRA2_HEADER"),
           "source additional .vcf must remain untouched")

    # Single path without wildcard.
    sb.clean()
    res, calls = run_mva(*base_overrides,
                        "additional_vcf_files=ext/extras/extra2.vcf",
                        target="multivcfanalyzer",
                        label="additional_vcf_files single path")
    if res.returncode == 0:
        txt = snp_text()
        ok("extra2.vcf=EXTRA2_HEADER" in txt and "extra1.vcf" not in txt,
           "single additional_vcf_files path must stage only that file")

    # No match fails closed and leaves no staged VCFs.
    sb.clean()
    res, calls = run_mva(*base_overrides,
                        "additional_vcf_files=ext/extras/missing*.vcf.gz",
                        target="multivcfanalyzer", expect=1,
                        label="additional_vcf_files no match")
    ok("additional_vcf_files matched no files" in res.stdout,
       "additional_vcf_files no match must fail with explicit message")
    ok(not sb.path("results/multivcfanalyzer/snpTable.tsv.gz").exists(),
       "additional_vcf_files no match must not publish snpTable")
    ok(not workdir_vcfs(),
       f"additional_vcf_files no match must clean staged VCFs: {workdir_vcfs()}")
    ok(not tb.calls_of(calls, "multivcfanalyzer"),
       "additional_vcf_files no match must fail before multivcfanalyzer")

    # Non-regular file (directory) fails closed.
    sb.clean()
    res, calls = run_mva(*base_overrides,
                        "additional_vcf_files=ext/extras",
                        target="multivcfanalyzer", expect=1,
                        label="additional_vcf_files directory")
    ok("not a regular file" in res.stdout,
       "additional_vcf_files directory must fail with non-regular-file message")
    ok(not workdir_vcfs(),
       f"additional_vcf_files directory failure must clean staged VCFs: {workdir_vcfs()}")

    # Unsupported suffix fails closed.
    bad = extras / "bad.txt"
    bad.write_text("NOT_A_VCF\n", encoding="utf-8")
    sb.clean()
    res, _ = run_mva(*base_overrides,
                    "additional_vcf_files=ext/extras/bad.txt",
                    target="multivcfanalyzer", expect=1,
                    label="additional_vcf_files bad suffix")
    ok("must end in .vcf.gz or .vcf" in res.stdout,
       "additional_vcf_files bad suffix must fail with explicit message")
    ok(not workdir_vcfs(),
       f"additional_vcf_files bad suffix must clean staged VCFs: {workdir_vcfs()}")
    bad.unlink()

    # Basename collision with a sample VCF fails closed.
    collide_dir = sb.path("ext/collide")
    collide_dir.mkdir(parents=True, exist_ok=True)
    collide = collide_dir / "S1.unifiedgenotyper.vcf.gz"
    write_gz_text(collide, "COLLIDE\n")
    sb.clean()
    res, _ = run_mva(*base_overrides,
                    "additional_vcf_files=ext/collide/S1.unifiedgenotyper.vcf.gz",
                    target="multivcfanalyzer", expect=1,
                    label="additional_vcf_files collision")
    ok("collides with an existing workdir VCF" in res.stdout,
       "additional_vcf_files basename collision must fail with explicit message")
    ok(not sb.path("results/multivcfanalyzer/snpTable.tsv.gz").exists(),
       "additional_vcf_files collision must not publish snpTable")
    ok(not workdir_vcfs(),
       f"additional_vcf_files collision must clean staged VCFs: {workdir_vcfs()}")

    # Failure injection: cleanup trap removes staged VCFs and stale outputs.
    sb.clean()
    stale = sb.path("results/multivcfanalyzer/snpTable.tsv.gz")
    stale.parent.mkdir(parents=True, exist_ok=True)
    stale.write_text("STALE\n", encoding="utf-8")
    res, _ = run_mva(*base_overrides,
                    "additional_vcf_files=ext/extras/*.vcf*",
                    target="multivcfanalyzer", expect=1,
                    env_extra={"STUB_FAIL": "multivcfanalyzer"},
                    label="additional_vcf_files tool failure injection")
    ok(not stale.exists(),
       "failed multivcfanalyzer must clear stale output")
    ok(not workdir_vcfs(),
       f"failed multivcfanalyzer must clean staged VCFs via trap: {workdir_vcfs()}")
    ok(extra1.exists() and extra2.exists(),
       "failed multivcfanalyzer must not delete source additional VCFs")

    # Mutation: ignore additional_vcf_files; extra markers must disappear.
    saved = save_workflow_files(sb)
    try:
        mutate_file(sb, "rules/branches.oxoflow",
                    'if [ -n "{config.additional_vcf_files}" ]; then',
                    'if false; then', expected_count=1)
        sb.clean()
        res, calls = run_mva(*base_overrides,
                            "additional_vcf_files=ext/extras/*.vcf*",
                            target="multivcfanalyzer",
                            label="additional_vcf_files mutation ignore")
        ok(res.returncode == 0,
           "additional_vcf_files mutation sanity: workflow should still run")
        if res.returncode == 0:
            txt = snp_text()
            ok("extra1.vcf" not in txt and "extra2.vcf" not in txt,
               "mutation ignoring additional_vcf_files was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# 7b. Full-workflow parallel (-j 4) regression tests for new branches
# ---------------------------------------------------------------------------

def full_workflow_parallel_tests(sb):
    print("== executed full-workflow -j 4 tests (bcftools_stats, twins, named output, extras) ==")
    clear_ext(sb)
    extras = sb.path("ext/extras")
    extras.mkdir(parents=True, exist_ok=True)
    write_gz_text(extras / "extra1.vcf.gz", "EXTRA1_HEADER\n")
    (extras / "extra2.vcf").write_text("EXTRA2_HEADER\n", encoding="utf-8")

    def stats_ok(sample):
        p = sb.path(f"results/bcftools/stats/{sample}.vcf.stats")
        if not p.exists() or p.stat().st_size == 0:
            return False
        txt = tb.read_text_any(p)
        return "BCFTOOLS|" in txt and f"{sample}.unifiedgenotyper.vcf.gz" in txt

    def realign_ok(sample):
        bam = sb.path(f"results/genotyping/{sample}.realign.bam")
        bai = sb.path(f"results/genotyping/{sample}.realign.bam.bai")
        vcf = sb.path(f"results/genotyping/{sample}.unifiedgenotyper.vcf.gz")
        return (bam.exists() and bai.exists() and vcf.exists()
                and tb.read_text_any(bam).startswith("REALIGNED_BAM|")
                and f"{sample}.realign.bam" in tb.read_text_any(bai))

    # 1) Default UG + keep_realign at -j 4 with default-on bcftools_stats.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "gatk_ug_keep_realign_bam=true", jobs=4,
                    label="full -j4 UG keep_realign")
    if res.returncode == 0:
        ok(realign_ok("S1"),
           "full -j4 UG keep_realign must produce realign BAM/BAI + VCF")
        ok(stats_ok("S1"),
           "full -j4 UG keep_realign must run default-on bcftools_stats after the twin")

    # 2) UG + run_multivcfanalyzer (RG twin) at -j 4, two samples.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_multivcfanalyzer=true",
                    "gatk_ug_keep_realign_bam=true", samples="first:2", jobs=4,
                    label="full -j4 UG RG keep_realign MVA")
    if res.returncode == 0:
        ok(realign_ok("S1") and realign_ok("S2"),
           "full -j4 MVA keep_realign must keep realign BAM/BAI for both samples")
        for s in ("S1", "S2"):
            ok(stats_ok(s),
               f"full -j4 MVA keep_realign bcftools_stats missing for {s}")
        snp = sb.path("results/multivcfanalyzer/snpTable.tsv.gz")
        txt = tb.read_text_any(snp) if snp.exists() else ""
        ok("S1.unifiedgenotyper.vcf=" in txt and "S2.unifiedgenotyper.vcf=" in txt,
           f"full -j4 MVA keep_realign snpTable missing sample VCFs: {txt[:600]}")

    # 3) UG + run_vcf2genome (default output names) at -j 4.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_vcf2genome=true", "gatk_ug_keep_realign_bam=true",
                    jobs=4, label="full -j4 UG keep_realign vcf2genome")
    if res.returncode == 0:
        out = sb.path("results/consensus_sequence")
        for name in ("S1.fasta.gz", "S1.fasta_refmod.fasta.gz",
                     "S1.fasta_uncertainty.fasta.gz"):
            p = out / name
            ok(p.exists() and p.stat().st_size > 0,
               f"full -j4 keep_realign vcf2genome missing {name}")
        first = tb.read_text_any(out / "S1.fasta.gz").splitlines()
        ok(first and first[0] == ">S1",
           f"full -j4 keep_realign vcf2genome header wrong: {first[:2]}")
        ok(stats_ok("S1"),
           "full -j4 keep_realign vcf2genome must still run bcftools_stats")

    # 4) Full workflow -j 4 for vcf2genome_outfile (named twin).
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_vcf2genome=true", "vcf2genome_outfile=myout",
                    jobs=4, label="full -j4 vcf2genome_named_outfile")
    if res.returncode == 0:
        out = sb.path("results/consensus_sequence")
        for name in ("S1_myout.fasta.gz", "S1_myout.fasta_refmod.fasta.gz",
                     "S1_myout.fasta_uncertainty.fasta.gz"):
            p = out / name
            ok(p.exists() and p.stat().st_size > 0,
               f"full -j4 named vcf2genome missing {name}")
        first = tb.read_text_any(out / "S1_myout.fasta.gz").splitlines()
        ok(first and first[0] == ">S1",
           f"full -j4 named vcf2genome header wrong: {first[:2]}")
        ok(not (out / "S1.fasta.gz").exists(),
           "full -j4 named vcf2genome must not publish default output names")

    # 5) Full workflow -j 4 for additional_vcf_files + multivcfanalyzer.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "run_multivcfanalyzer=true",
                    "additional_vcf_files=ext/extras/*.vcf*",
                    samples="first:2", jobs=4,
                    label="full -j4 additional_vcf_files MVA")
    if res.returncode == 0:
        snp = sb.path("results/multivcfanalyzer/snpTable.tsv.gz")
        txt = tb.read_text_any(snp) if snp.exists() else ""
        ok("extra1.vcf=EXTRA1_HEADER" in txt
           and "extra2.vcf=EXTRA2_HEADER" in txt,
           f"full -j4 additional_vcf_files extras missing: {txt[:600]}")
        ok("S1.unifiedgenotyper.vcf=" in txt and "S2.unifiedgenotyper.vcf=" in txt,
           "full -j4 additional_vcf_files lost sample VCFs")
        ok(stats_ok("S1") and stats_ok("S2"),
           "full -j4 additional_vcf_files must still run bcftools_stats")

    # Mutation: drop the keep_realign twins from bcftools_stats depends_on;
    # the -j 4 full workflow must fail on the missing VCF race.
    print("== executed full-workflow mutation check (bcftools_stats twin deps) ==")
    saved = save_workflow_files(sb)
    try:
        rules_path = sb.path("rules/branches.oxoflow")
        text = rules_path.read_text(encoding="utf-8")
        idx = text.index('name = "bcftools_stats"')
        head, tail = text[:idx], text[idx:]
        old_dep = ('depends_on = [\n'
                   '    "genotyping_ug", "genotyping_ug_keep_realign",\n'
                   '    "genotyping_ug_rg", "genotyping_ug_rg_keep_realign",\n'
                   '    "genotyping_hc", "genotyping_freebayes",\n'
                   ']')
        if old_dep not in tail:
            raise AssertionError("bcftools_stats depends_on anchor not found")
        tail = tail.replace(
            old_dep,
            'depends_on = ["genotyping_ug", "genotyping_ug_rg", '
            '"genotyping_hc", "genotyping_freebayes"]', 1)
        rules_path.write_text(head + tail, encoding="utf-8")
        sb.clean()
        res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "gatk_ug_keep_realign_bam=true", jobs=4, expect=1,
                        label="mutation -j4 bcftools_stats missing twins")
        ok("genotyping VCF missing/empty for bcftools_stats" in res.stdout,
           "mutation removing bcftools_stats twin deps was not caught by -j4 run")
    finally:
        restore_workflow_files(sb, saved)

    # Reversion: restoring the deps makes the same -j 4 workflow pass again.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=ug",
                    "gatk_ug_keep_realign_bam=true", jobs=4,
                    label="reversion -j4 bcftools_stats twins restored")
    if res.returncode == 0:
        ok(realign_ok("S1") and stats_ok("S1"),
           "restored twin deps must make -j4 workflow produce realign + stats")


# ---------------------------------------------------------------------------
# 8. Unported upstream overrides warn explicitly; planning gates
# ---------------------------------------------------------------------------

def unported_and_plan_tests(sb):
    print("== executed unported-override warning and plan gate tests ==")
    for key, value in (("multiqc_config", "custom.yaml"),
                       ("bwa_index", "prebuilt/index"),
                       ("email", "user@example.org"),
                       ("outdir", "alt_results")):
        rc, out = sb.dry_run(f"{key}={value}")
        ok(rc == 0, f"dry-run with unported {key} override failed:\n{out[-800:]}")
        ok(f"override '{key}' is not a declared [config] key" in out
           and "It changes nothing" in out,
           f"unported override {key} must emit explicit unknown-override warning:\n{out[-800:]}")

    # `bam`/`input` prefix declared keys so the engine's substring-based
    # unknown-key warning misses them; the declared aliases must fail fast
    # explicitly instead of being silently accepted.
    input_start_cases = [
        ("input_reads_raw", "input_reads_raw_cohort_S1", []),
        ("input_reads_lanemerge", "input_reads_lanemerge_cohort_S1",
         ["run_lanemerge=true"]),
        ("input_reads_convert", "input_reads_convert_cohort_S1",
         ["bam_input=true", "run_convertinputbam=true",
          "input_bam=test/fixtures/bam/S1.bam"]),
        ("lanemerge", "lanemerge_S1", ["run_lanemerge=true"]),
        ("lanemerge_r2", "lanemerge_r2_S1", ["run_lanemerge=true"]),
        ("convert_bam", "convert_bam_cohort_S1",
         ["bam_input=true", "run_convertinputbam=true",
          "input_bam=test/fixtures/bam/S1.bam"]),
        ("indexinputbam", "indexinputbam_cohort_S1",
         ["bam_input=true", "input_bam=test/fixtures/bam/S1.bam"]),
    ]
    alias_specs = [
        ("bam=true", "upstream 'bam' flag is not supported"),
        ("input=legacy.tsv", "upstream 'input' is not supported"),
    ]
    for rule_name, target, base_overrides in input_start_cases:
        for alias_override, message in alias_specs:
            sb.clean()
            label = f"alias guard {rule_name} {alias_override}"
            res, _ = sb.run(*base_overrides, alias_override, target=target,
                            expect=1, label=label)
            ok(message in res.stdout,
               f"{label} must fail fast with {message!r}")

    sb.clean()
    res, _ = sb.run("bwa_index=prebuilt/index", target="input_reads_raw_cohort_S1",
                    label="unported override executed warning")
    ok(res.returncode == 0, f"unported override run failed:\n{res.stdout[-800:]}")
    ok("override 'bwa_index' is not a declared [config] key" in res.stdout
       and "It changes nothing" in res.stdout,
       "executed run with unported override must warn explicitly")
    ok(sb.path("results/read_input/S1_R1.fastq.gz").exists(),
       "unported override must not break the normal input path")

    # Plan gates for the new twin rules.
    plan_cases = [
        ("keep_realign ug",
         ["run_genotyping=true", "genotyping_tool=ug",
          "gatk_ug_keep_realign_bam=true"],
         ["genotyping_ug_keep_realign"], ["genotyping_ug"]),
        ("keep_realign ug rg",
         ["run_genotyping=true", "genotyping_tool=ug",
          "run_multivcfanalyzer=true", "gatk_ug_keep_realign_bam=true"],
         ["genotyping_ug_rg_keep_realign"], ["genotyping_ug_rg", "genotyping_ug_keep_realign"]),
        ("keep_realign default off",
         ["run_genotyping=true", "genotyping_tool=ug"],
         ["genotyping_ug"], ["genotyping_ug_keep_realign",
                             "genotyping_ug_rg_keep_realign"]),
        ("vcf2genome named outfile",
         ["run_genotyping=true", "genotyping_tool=ug", "run_vcf2genome=true",
          "vcf2genome_outfile=run42"],
         ["vcf2genome_named_outfile"], ["vcf2genome"]),
        ("vcf2genome default outfile",
         ["run_genotyping=true", "genotyping_tool=ug", "run_vcf2genome=true"],
         ["vcf2genome"], ["vcf2genome_named_outfile"]),
    ]
    for name, overrides, expected, absent in plan_cases:
        rc, out = sb.dry_run(*overrides)
        ok(rc == 0, f"plan {name}: dry-run rc={rc}\n{out[-1000:]}")
        if rc != 0:
            continue
        got = tb.planned_rules(out)
        missing = [r for r in expected if r not in got]
        bad = [r for r in absent if r in got]
        ok(not missing, f"plan {name}: missing scheduled rules {missing}; got={sorted(got)}")
        ok(not bad, f"plan {name}: unexpected scheduled rules {bad}; got={sorted(got)}")
        ok("is unreachable" not in out,
           f"plan {name}: unreachable rule reported")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    ap.add_argument("--static-only", action="store_true")
    args = ap.parse_args()
    static_tests()
    helper_direct_tests()
    if args.static_only:
        print(f"== {tb.PASSED} checks passed, {len(tb.FAILURES)} failed ==")
        for f in tb.FAILURES:
            print("FAIL:", f)
        return 1 if tb.FAILURES else 0
    engine = args.engine
    if not Path(engine).exists() and shutil.which(engine) is None:
        print(f"oxo-flow engine not found: {engine}", file=sys.stderr)
        return 2
    stubbin = Path(tempfile.mkdtemp(prefix="eager-audit1231p3-stubbin-"))
    for name in tb.STUB_NAMES:
        os.symlink(tb.STUB_TOOLS, stubbin / name)
    sb = tb.Sandbox(engine, stubbin)
    try:
        snpcapture_tests(sb)
        clip_adapters_list_tests(sb)
        minreadlength_tests(sb)
        gatk_dbsnp_tests(sb)
        keep_realign_tests(sb)
        vcf2genome_tests(sb)
        additional_vcf_tests(sb)
        full_workflow_parallel_tests(sb)
        unported_and_plan_tests(sb)
    finally:
        sb.close()
        shutil.rmtree(stubbin, ignore_errors=True)
    print(f"== {tb.PASSED} checks passed, {len(tb.FAILURES)} failed ==")
    if tb.FAILURES:
        for f in tb.FAILURES:
            print("FAIL:", f)
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
