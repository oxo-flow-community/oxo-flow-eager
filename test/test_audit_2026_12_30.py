#!/usr/bin/env python3
"""Executed regression tests for the 2026-12-30 eager upstream-alignment audit.

Covers:
1. Vendored upstream helpers (scripts/endorS.py, scripts/extract_map_reads.py):
   checksums, executable bits, attribution, real helper execution with
   numeric/read-level assertions, failure injection and fail-closed checks.
2. endorSpy is unconditional like upstream nf-core/eager 2.5.3, consumes the
   pre-filter flagstat by default and joins the post-filter flagstat when
   run_bam_filtering=true; bad input fails closed (no stale output); scratch
   cleanup on success and failure; MultiQC always stages its JSON.
3. run_trim_bam routing (upstream ch_output_from_bamutils): Qualimap,
   sexdeterrmine_prep and all genotyping consumers use the trimmed BAM only
   for udg_type none/half with run_trim_bam=true; udg_type=full stays on the
   deduplicated BAM.
4. genotyping_source routing: raw/trimmed/pmd/rescaled execute through the
   single canonical results/genotyping_input/{sample}.bam producer with
   hardlink/copy fallback, including upstream md5-free routing and fail-fast
   guards for missing producers or invalid source values.
5. Mutation checks: dropping the post-filter flagstat input or the non-empty
   endorSpy output guard makes the corresponding assertions fail.
"""
import argparse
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
FAKE_PYDEPS = REPO / "test" / "fake_pydeps"
ok = tb.ok

HELPER_SHA256 = {
    "scripts/endorS.py": "c35a4eb8c5177fe9a2a51c95e6231da936940083596d0dfcd6a2e66bf47a703d",
    "scripts/extract_map_reads.py": "000276b60971357634f5568b984e953897aca8828c0d86be9f33424a6ed8452c",
    "scripts/filter_bam_fragment_length.py": "b79f3b69c81a4096920b28d66f64f4bfef280a59c1a5de0ae4ec2bfa9ae2dd91",
}


def helper_env(extra=None):
    env = os.environ.copy()
    old = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{FAKE_PYDEPS}:{old}" if old else str(FAKE_PYDEPS)
    if extra:
        env.update({k: str(v) for k, v in extra.items()})
    return env


def rule_block(text, name):
    for block in text.split("[[rules]]"):
        if re.search(r'^\s*name\s*=\s*"%s"\s*$' % re.escape(name), block, re.M):
            return block
    raise AssertionError(f"rule block not found: {name}")


def rule_shell(text, name):
    block = rule_block(text, name)
    m = re.search(r"shell\s*=\s*'''(.*?)'''", block, re.S)
    if not m:
        raise AssertionError(f"shell not found for rule {name}")
    return m.group(1)


def fastq_records(path):
    text = gzip.decompress(Path(path).read_bytes()).decode("utf-8", "replace")
    lines = text.splitlines()
    out = []
    for i in range(0, len(lines), 4):
        rec = lines[i:i + 4]
        if len(rec) != 4:
            raise AssertionError(f"truncated FASTQ record in {path}: {rec}")
        out.append({"header": rec[0], "name": rec[0][1:].split()[0],
                    "seq": rec[1], "qual": rec[3]})
    return out


# ---------------------------------------------------------------------------
# Static checks
# ---------------------------------------------------------------------------
def static_tests():
    print("== static checks: bundled helpers, rule wiring, docs/metadata ==")
    main = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    rules = (REPO / "rules" / "branches.oxoflow").read_text(encoding="utf-8")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    notice = (REPO / "NOTICE.md").read_text(encoding="utf-8")
    meta = json.loads((REPO / "metadata.json").read_text(encoding="utf-8"))

    for rel, want in HELPER_SHA256.items():
        p = REPO / rel
        ok(p.exists(), f"bundled helper missing: {rel}")
        if p.exists():
            got = hashlib.sha256(p.read_bytes()).hexdigest()
            ok(got == want, f"{rel} sha256 mismatch: {got} != {want}")
            ok(bool(p.stat().st_mode & 0o111), f"{rel} must be executable")
    ok("Aida Andrades Valtueña" in notice and "Maxime Borry" in notice
       and "Thiseas C. Lamnidis" in notice
       and "filter_bam_fragment_length.py" in notice,
       "NOTICE must retain MIT attribution for all bundled helper scripts")

    ok("run_endor_spy" not in main and "run_endor_spy" not in rules,
       "run_endor_spy must be removed (upstream endorSpy is unconditional)")
    ok("run_endor_spy" not in readme,
       "README must not document the removed run_endor_spy config key")
    ok('HELPER="$ROOT/scripts/endorS.py"' in rules
       and 'HELPER="$ROOT/scripts/extract_map_reads.py"' in rules
       and 'python3 "$HELPER"' in rules,
       "endorSpy/hostremoval must invoke bundled helpers via python3")
    ok(not re.search(r"^\s*endorS\.py\s", main + rules, re.M)
       and not re.search(r"^\s*extract_map_reads\.py\s", main + rules, re.M),
       "rules must not rely on PATH helper executables")
    ok("bundled endorS.py helper missing" in rules
       and "bundled extract_map_reads.py helper missing" in rules,
       "helper-missing fail-closed guards missing")

    for name in ("endor_spy", "endor_spy_filtered"):
        shell = rule_shell(rules, name)
        ok('rm -f -- "$OUT"' in shell and 'if [ ! -s "$GENERATED" ]' in shell
           and 'test -s "$OUT"' in shell and 'mktemp -d' in shell,
           f"{name}: must clear stale output, use per-sample scratch, and fail closed")
    ok('for f in {input}; do' in rule_shell(rules, "endor_spy_filtered")
       and 'results/samtools/filtered_stats/{sample}_postfilterflagstat.stats'
       in rule_block(rules, "endor_spy_filtered"),
       "endor_spy_filtered must pass pre and post flagstats through {input}")
    for name in ("endor_spy", "endor_spy_filtered"):
        shell = rule_shell(rules, name)
        ok('endogenous_dna_post' in shell and 'sys.argv[2]' in shell
           and 'json.load' in shell,
           f"{name}: must validate endorS JSON contains endogenous_dna_post for filtered inputs")
    ok('results/endorspy/${s}_endogenous_dna_mqc.json' in main
       and 'run_endor_spy' not in main
       and 'for s in $SAMPLES; do\n  stage_file endorspy' in main,
       "MultiQC must stage endorspy JSON unconditionally")
    hshell = rule_shell(rules, "hostremoval_input_fastq")
    ok('mktemp -d' in hshell and 'trap cleanup EXIT' in hshell
       and 'TMP_FWD' in hshell and 'TMP_REV' in hshell
       and 'if [ ! -s "$TMP_FWD" ] || [ ! -s "$TMP_REV" ]' in hshell
       and 'test -s "$OUT_FWD"' in hshell and 'test -s "$OUT_REV"' in hshell
       and 'if [ "$rc" -ne 0 ]; then rm -f -- "$OUT_FWD" "$OUT_REV"; fi' in hshell,
       "hostremoval must stage in per-sample scratch, validate, and fail closed")

    # Trim consumers use trimmed BAM only for none/half with run_trim_bam.
    for name, path in [
        ("qualimap_trimmed", "results/trimmed_bam/{sample}_udg{config.udg_type}.trimmed.bam"),
        ("sexdeterrmine_prep_trimmed", "results/trimmed_bam/{sample}_udg{config.udg_type}.trimmed.bam"),
        ("genotyping_input_trimmed", "results/trimmed_bam/{sample}_udg{config.udg_type}.trimmed.bam"),
    ]:
        text = main if name in main else rules
        block = rule_block(text, name)
        ok(path in block and "config.run_trim_bam" in block
           and "config.udg_type != 'full'" in block,
           f"{name}: must consume trimmed BAM only when trim active and udg != full")
    for name in ("qualimap", "sexdeterrmine_prep", "genotyping_input_rmdup"):
        text = main if name in main else rules
        block = rule_block(text, name)
        ok("(!config.run_trim_bam || config.udg_type == 'full')" in block,
           f"{name}: untrimmed producer must be gated to no-trim or udg_type=full")
    ok("genotyping_source == 'raw' || (config.genotyping_source == 'trimmed' && config.run_trim_bam)"
       in rule_block(main, "genotyping_input_rmdup"),
       "raw with trim active must route to the trimmed input, not rmdup")
    ok("genotyping_source == 'pmd' && config.run_pmdtools"
       in rule_block(main, "genotyping_input_pmd")
       and "genotyping_source == 'rescaled' && config.run_mapdamage_rescaling"
       in rule_block(main, "genotyping_input_rescaled"),
       "pmd/rescaled producers must require their upstream producer flags")
    inv = rule_shell(main, "genotyping_input_invalid")
    for msg in ("Cannot run genotyping with 'trimmed' source without running BAM trimming",
                "Cannot run genotyping with 'pmd' source without running pmdtools",
                "Cannot run genotyping with 'rescaled' source without running damage rescaling",
                "unsupported genotyping_source"):
        ok(msg in inv, f"invalid-source guard message missing: {msg}")

    # Every genotyping tool consumes the canonical genotyping_input BAM and
    # its staged index; producers stage both and have an index fallback.
    canon = "results/genotyping_input/{sample}.bam"
    canon_bai = "results/genotyping_input/{sample}.bam.bai"
    inv_block = rule_block(main, "genotyping_input_invalid")
    ok(canon in inv_block and canon_bai in inv_block,
       "genotyping_input_invalid must declare the canonical BAM/BAI pair so "
       "consumer planning resolves the failing producer in invalid configs")
    for name in ("genotyping_input_rmdup", "genotyping_input_trimmed",
                 "genotyping_input_pmd", "genotyping_input_rescaled"):
        block = rule_block(main, name)
        ok(canon in block and canon_bai in block
           and "SRC_BAI" in block and "samtools index" in block
           and 'config.large_ref' in block and 'test -s "$OUT.bai"' in block,
           f"{name}: must declare and stage the canonical BAI with large_ref fallback")
    for name in ("genotyping_pileupcaller", "genotyping_pileupcaller_single",
                 "picard_addorreplacereadgroups", "genotyping_ug",
                 "genotyping_hc", "genotyping_freebayes", "genotyping_angsd"):
        text = main if name in main else rules
        block = rule_block(text, name)
        ok(canon in block, f"{name}: must consume canonical {canon}")
        ok(canon_bai in block, f"{name}: must consume canonical {canon_bai}")
        ok("deduplication/{sample}/{sample}_rmdup.bam" not in block,
           f"{name}: must not consume rmdup BAM directly")
    ug_rg = rule_block(rules, "genotyping_ug_rg")
    ok("results/genotyping/{sample}_rg.bam" in ug_rg
       and "results/genotyping/{sample}_rg.bam.bai" in ug_rg,
       "genotyping_ug_rg must consume picard RG BAM and its index")

    total_rules = len(re.findall(r"^\[\[rules\]\]", main + "\n" + rules, re.M))
    ok(meta.get("rule_count") == total_rules == 93,
       f"metadata rule_count ({meta.get('rule_count')}) != parsed rules ({total_rules})")
    parsed_rule_names = []
    for text in (main, rules):
        for block in text.split("[[rules]]")[1:]:
            m = re.search(r'^name\s*=\s*"([^"]+)"', block, re.M)
            if m:
                parsed_rule_names.append(m.group(1))
    scope = meta.get("scope", [])
    ok(len(parsed_rule_names) == total_rules and len(scope) == total_rules
       and set(scope) == set(parsed_rule_names)
       and len(set(scope)) == len(scope),
       f"metadata scope differs from parsed rule names: "
       f"missing={sorted(set(parsed_rule_names) - set(scope))}, "
       f"extra={sorted(set(scope) - set(parsed_rule_names))}")
    ok("endogenous dna" in meta.get("description", "").lower()
       and "endorSpy" in meta.get("description", ""),
       "metadata description must mention unconditional endorSpy")
    workflow_desc = main.split("[workflow]", 1)[1].split("[config]", 1)[0]
    ok("unconditional endorSpy" in workflow_desc,
       "workflow description must mention unconditional endorSpy")
    ok("All 181 `[config]` keys" in readme,
       "README must document the 181-key config table")
    ok("Transactional" not in notice and "MIT" in notice,
       "NOTICE license header intact")


# ---------------------------------------------------------------------------
# Direct helper script execution
# ---------------------------------------------------------------------------
def direct_helper_tests():
    print("== direct helper scripts: endorS.py + extract_map_reads.py ==")

    def flagstat(total, mapped):
        return (
            f"{total} + 0 in total (QC-passed reads + QC-failed reads)\n"
            "0 + 0 secondary\n0 + 0 supplementary\n0 + 0 duplicates\n"
            f"{mapped} + 0 mapped ({mapped / total * 100:.2f}% : N/A)\n"
            f"{total - mapped} + 0 unmapped\n"
        )

    tmp = Path(tempfile.mkdtemp(prefix="eager-direct-helpers-"))
    try:
        # endorS.py: numeric pre/post calculations and upstream bad-input quirk.
        pre = tmp / "S1_pre.stats"
        post = tmp / "S1_post.stats"
        pre.write_text(flagstat(1000, 250))
        post.write_text(flagstat(500, 125))
        run = subprocess.run(
            [sys.executable, str(REPO / "scripts/endorS.py"), "-o", "json",
             "-n", "S1", str(pre)],
            cwd=str(tmp), env=helper_env(), stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True, timeout=60)
        out = tmp / "S1_endogenous_dna_mqc.json"
        data = json.loads(out.read_text()) if out.exists() else {}
        ok(run.returncode == 0 and data.get("id") == "endorSpy"
           and data.get("data", {}).get("S1", {}).get("endogenous_dna") == 25.0
           and "endogenous_dna_post" not in data.get("data", {}).get("S1", {}),
           f"endorS.py one-file numeric result wrong: rc={run.returncode} data={data}")

        out.unlink()
        run = subprocess.run(
            [sys.executable, str(REPO / "scripts/endorS.py"), "-o", "json",
             "-n", "S1", str(pre), str(post)],
            cwd=str(tmp), env=helper_env(), stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True, timeout=60)
        data = json.loads(out.read_text()) if out.exists() else {}
        ok(run.returncode == 0
           and data.get("data", {}).get("S1", {}).get("endogenous_dna") == 25.0
           and data.get("data", {}).get("S1", {}).get("endogenous_dna_post") == 12.5
           and "endogenous_dna_post" in data.get("pconfig", {}),
           f"endorS.py two-file numeric result wrong: rc={run.returncode} data={data}")

        # Upstream endorS.py prints an error and sys.exit() (rc 0, no JSON) on
        # bad input: the rule must therefore check the generated file exists.
        bad = tmp / "bad.stats"
        bad.write_text("not a samtools flagstat report\n")
        out.unlink()
        run = subprocess.run(
            [sys.executable, str(REPO / "scripts/endorS.py"), "-o", "json",
             "-n", "S1", str(bad)],
            cwd=str(tmp), env=helper_env(), stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True, timeout=60)
        ok(run.returncode == 0 and not out.exists()
           and "Incorrect input" in run.stdout,
           "endorS.py bad-input quirk changed: expected rc0 with no JSON")

        # extract_map_reads.py direct behavior with fake pysam/xopen.
        def write_fq(path, reads):
            buf = []
            for name, seq in reads:
                buf.append(f"@{name} comment/1\n{seq}\n+\n{'I' * len(seq)}\n")
            path.write_bytes(gzip.compress("".join(buf).encode()))

        def read_names(path):
            return [r["name"] for r in fastq_records(path)]

        bam = tmp / "fake.bam"
        bam.write_text("FAKE_BAM\n")
        fwd = tmp / "in_R1.fastq.gz"
        rev = tmp / "in_R2.fastq.gz"
        write_fq(fwd, [("r0", "AAAA"), ("r1", "CCCC"), ("r2", "GGGG")])
        write_fq(rev, [("r0", "TTTT"), ("r1", "ACGT"), ("r2", "TGCA")])
        ofwd = tmp / "out_R1.fq.gz"
        orev = tmp / "out_R2.fq.gz"

        def run_extract(mapped, extra_args, mode_env=None):
            for p in (ofwd, orev):
                if p.exists():
                    p.unlink()
            args = [sys.executable, str(REPO / "scripts/extract_map_reads.py"),
                    str(bam), str(fwd), "-rev", str(rev),
                    "-of", str(ofwd), "-or", str(orev)] + extra_args
            env = helper_env({"EAGER_FAKE_MAPPED_READS": mapped})
            if mode_env:
                env.update(mode_env)
            return subprocess.run(args, cwd=str(tmp), env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  universal_newlines=True, timeout=60)

        # remove mode with -merged prefix stripping; unmapped flag=4 is kept.
        r = run_extract("M_r0=0,MT_r2=4", ["-m", "remove", "-merged"])
        ok(r.returncode == 0, f"extract_map_reads remove failed: {r.stdout}")
        if r.returncode == 0:
            ok(read_names(ofwd) == ["r1", "r2"] and read_names(orev) == ["r1", "r2"],
               f"extract_map_reads remove/-merged wrong records: "
               f"{read_names(ofwd)} / {read_names(orev)}")

        # replace mode masks sequence with N while keeping the record.
        r = run_extract("r1", ["-m", "replace"])
        ok(r.returncode == 0, f"extract_map_reads replace failed: {r.stdout}")
        if r.returncode == 0:
            recs = {x["name"]: x for x in fastq_records(ofwd)}
            ok(set(recs) == {"r0", "r1", "r2"}
               and recs["r1"]["seq"] == "NNNN"
               and recs["r0"]["seq"] == "AAAA"
               and recs["r1"]["qual"] == "IIII",
               f"extract_map_reads replace mode wrong: {recs}")
            rrecs = {x["name"]: x for x in fastq_records(orev)}
            ok(rrecs["r1"]["seq"] == "NNNN" and rrecs["r0"]["seq"] == "TTTT",
               f"extract_map_reads replace reverse wrong: {rrecs}")

        # non-merged mode must not strip the M_ prefix (record stays).
        r = run_extract("M_r0", ["-m", "remove"])
        ok(r.returncode == 0 and "r0" in read_names(ofwd),
           "extract_map_reads without -merged must not strip M_ prefixes")

        # missing BAM fails nonzero.
        r = subprocess.run(
            [sys.executable, str(REPO / "scripts/extract_map_reads.py"),
             str(tmp / "missing.bam"), str(fwd), "-of", str(ofwd)],
            cwd=str(tmp), env=helper_env({"EAGER_FAKE_MAPPED_READS": "r0"}),
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            universal_newlines=True, timeout=60)
        ok(r.returncode != 0, "extract_map_reads must fail nonzero when BAM is missing")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------------------
# endorSpy integration + fail-closed + mutation
# ---------------------------------------------------------------------------
def endor_spy_tests(sb):
    print("== executed endorSpy: unconditional, pre/post, fail-closed, mutation ==")

    # Default plan executes endor_spy; filtered plan executes endor_spy_filtered.
    rc, out = sb.dry_run()
    ok("endor_spy" in tb.planned_rules(out) and "endor_spy_filtered" not in tb.planned_rules(out),
       "default dry-run must schedule unconditional endor_spy only")
    rc, out = sb.dry_run("run_bam_filtering=true")
    ok("endor_spy_filtered" in tb.planned_rules(out)
       and "endor_spy" not in tb.planned_rules(out),
       "run_bam_filtering=true must select endor_spy_filtered only")

    sb.clean()
    endor_tmp = sb.path("tmp-endor")
    endor_tmp.mkdir(parents=True, exist_ok=True)
    res, _ = sb.run("run_bam_filtering=true", target="endor_spy_filtered_cohort_S1",
                    env_extra={"TMPDIR": str(endor_tmp)},
                    label="endor_spy_filtered executed")
    if res.returncode == 0:
        out = sb.path("results/endorspy/S1_endogenous_dna_mqc.json")
        data = json.loads(out.read_text()) if out.exists() else {}
        sample = data.get("data", {}).get("S1", {})
        ok(data.get("id") == "endorSpy"
           and sample.get("endogenous_dna") == 60.0
           and sample.get("endogenous_dna_post") == 30.0,
           f"endor_spy_filtered numeric pre/post wrong: {data}")
        ok(data.get("pconfig", {}).get("endogenous_dna_post", {}).get("title")
           == "Endogenous DNA Post (%)",
           f"endor_spy_filtered post pconfig missing/wrong: {data.get('pconfig')}")
        ok(not list(endor_tmp.glob("eager-endorspy-S1.*")),
           "endor_spy_filtered must clean its per-sample scratch directory")

    # MultiQC must stage the filtered endorSpy JSON and post statistic.
    sb.clean()
    res, _ = sb.run("run_bam_filtering=true", target="multiqc",
                    label="multiqc filtered endorspy")
    if res.returncode == 0:
        staged = sb.path("results/multiqc/endorspy/S1_endogenous_dna_mqc.json")
        ok(staged.exists(),
           "filtered MultiQC must stage endorspy JSON")
        if staged.exists():
            sdata = json.loads(staged.read_text())
            ok(sdata.get("data", {}).get("S1", {}).get("endogenous_dna_post") == 30.0,
               f"filtered MultiQC staged endorspy post statistic wrong: {sdata}")

    # Missing bundled helper fails closed with a clear error and no output
    # for both default and filtered endorSpy rules.
    sb.clean()
    helper = sb.path("scripts/endorS.py")
    bak = helper.with_name("endorS.py.bak")
    helper.rename(bak)
    try:
        res, _ = sb.run(target="endor_spy_cohort_S1", expect=1,
                        label="endor_spy missing helper")
        ok("bundled endorS.py helper missing" in res.stdout,
           "endor_spy must fail with a clear message when bundled helper is missing")
        ok(not sb.path("results/endorspy/S1_endogenous_dna_mqc.json").exists(),
           "endor_spy missing helper must not publish a declared output")
        res, _ = sb.run("run_bam_filtering=true",
                        target="endor_spy_filtered_cohort_S1", expect=1,
                        label="endor_spy_filtered missing helper")
        ok("bundled endorS.py helper missing" in res.stdout,
           "endor_spy_filtered must fail with a clear message when helper is missing")
        ok(not sb.path("results/endorspy/S1_endogenous_dna_mqc.json").exists(),
           "endor_spy_filtered missing helper must not publish a declared output")
    finally:
        bak.rename(helper)

    # Direct shell mutation test: dropping the post input or output guard must
    # be caught by the same assertions the executed tests make.
    rules = (REPO / "rules" / "branches.oxoflow").read_text(encoding="utf-8")
    shell = rule_shell(rules, "endor_spy_filtered")
    pre = "results/samtools/stats/S1_flagstat.stats"
    post = "results/samtools/filtered_stats/S1_postfilterflagstat.stats"

    def render(tpl, inputs):
        return tpl.replace("{sample}", "S1").replace("{input}", inputs)

    root = Path(tempfile.mkdtemp(prefix="eager-endor-shell-"))
    try:
        (root / "scripts").mkdir()
        shutil.copy2(REPO / "scripts" / "endorS.py", root / "scripts" / "endorS.py")
        for rel, body in [
            (pre, "100 + 0 in total\n0 + 0 secondary\n0 + 0 supplementary\n"
                  "0 + 0 duplicates\n60 + 0 mapped (60.00% : N/A)\n40 + 0 unmapped\n"),
            (post, "50 + 0 in total\n0 + 0 secondary\n0 + 0 supplementary\n"
                   "0 + 0 duplicates\n30 + 0 mapped (60.00% : N/A)\n20 + 0 unmapped\n"),
        ]:
            p = root / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(body)

        env = helper_env({"TMPDIR": str(root / "tmp")})
        (root / "tmp").mkdir()

        def run_bash(tpl):
            proc = subprocess.run(
                ["bash", "-c", render(tpl, f"{pre} {post}")],
                cwd=str(root), env=env, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT, universal_newlines=True, timeout=120)
            outp = root / "results/endorspy/S1_endogenous_dna_mqc.json"
            data = json.loads(outp.read_text()) if outp.exists() and outp.stat().st_size else {}
            return proc.returncode, proc.stdout, outp, data

        rc, out, outp, data = run_bash(shell)
        sample = data.get("data", {}).get("S1", {})
        ok(rc == 0 and sample.get("endogenous_dna") == 60.0
           and sample.get("endogenous_dna_post") == 30.0,
           f"direct endor_spy_filtered shell positive control failed: rc={rc} out={out[-800:]}")
        ok(not list((root / "tmp").glob("eager-endorspy-S1.*")),
           "direct endor_spy_filtered positive run must clean scratch")

        # Malformed post-filter flagstat: vendored endorS.py falls back to a
        # single-file rc0 JSON; the filtered rule must reject it and clean
        # any stale declared output and scratch.
        (root / post).write_text("garbage post flagstat\n")
        stale = root / "results/endorspy/S1_endogenous_dna_mqc.json"
        stale.write_text('{"STALE": true}\n')
        rc_bad_post, out_bad_post, outp_bad_post, _ = run_bash(shell)
        ok(rc_bad_post != 0 and not outp_bad_post.exists()
           and not list((root / "tmp").glob("eager-endorspy-S1.*")),
           f"endor_spy_filtered must fail closed on malformed post flagstat: "
           f"rc={rc_bad_post} out={out_bad_post[-500:]}")
        (root / post).write_text(
            "50 + 0 in total\n0 + 0 secondary\n0 + 0 supplementary\n"
            "0 + 0 duplicates\n30 + 0 mapped (60.00% : N/A)\n20 + 0 unmapped\n")

        # Mutation 1: omit the post-filter flagstat from the input loop.
        # Strip the post path from the input list by bypassing {input}.
        mutant_post = shell.replace("for f in {input}; do", "for f in {input}; do :; done\nfor f in " + pre + "; do")
        rc, out, outp, data = run_bash(mutant_post)
        sample = data.get("data", {}).get("S1", {})
        ok(not (sample.get("endogenous_dna") == 60.0
                and sample.get("endogenous_dna_post") == 30.0),
           "mutation dropping post flagstat input was not detected by numeric assertions")

        # Mutation 2: bad input with relaxed fail-closed checks returns green
        # with no JSON, which the rule assertion (rc != 0 or non-empty output)
        # must reject; the real shell fails closed.
        (root / pre).write_text("garbage flagstat\n")
        stale = root / "results/endorspy/S1_endogenous_dna_mqc.json"
        stale.write_text('{"STALE": true}\n')
        rc_real, out_real, outp_real, _ = run_bash(shell)
        ok(rc_real != 0 and not outp_real.exists(),
           f"real endor_spy shell must fail closed on bad flagstat: rc={rc_real}")

        mutant = shell.replace("set -euo pipefail", "set +e", 1)
        mutant = re.sub(r'if \[ ! -s "\$GENERATED" \]; then', "if false; then", mutant)
        mutant = mutant.replace('if [ "${#FILES[@]}" -gt 1 ]; then', "if false; then")
        mutant = mutant.replace('test -s "$OUT"', "true")
        rc_mut, _, outp_mut, _ = run_bash(mutant)
        guard_accepts = (rc_mut == 0 and outp_mut.exists() and outp_mut.stat().st_size > 0)
        ok(not guard_accepts,
           "mutation removing endor_spy fail-closed guards was not detected")
        ok((rc_mut == 0 and not outp_mut.exists()),
           f"expected mutated shell to return rc0 without output (mutation sanity): rc={rc_mut}")
    finally:
        shutil.rmtree(root, ignore_errors=True)


# ---------------------------------------------------------------------------
# hostremoval extract_map_reads integration
# ---------------------------------------------------------------------------
def hostremoval_tests(sb):
    print("== executed hostremoval with real bundled extract_map_reads.py ==")

    # -merged prefix handling end-to-end (M_/MT_ mapped names -> read dropped).
    sb.clean()
    res, _ = sb.run("hostremoval_input_fastq=true",
                    target="hostremoval_input_fastq_cohort_S1",
                    env_extra={"EAGER_FAKE_MAPPED_READS": "M_FIXTURE:read0,MT_FIXTURE:read1"},
                    label="hostremoval merged prefixes")
    if res.returncode == 0:
        fwd = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.fwd.fq.gz")
        rev = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.rev.fq.gz")
        names = [r["name"] for r in fastq_records(fwd)]
        rnames = [r["name"] for r in fastq_records(rev)]
        ok("FIXTURE:read0" not in names and "FIXTURE:read1" not in names
           and "FIXTURE:read2" in names,
           "hostremoval -merged must drop M_/MT_ prefixed mapped reads and keep others")
        ok(rnames == names, "hostremoval paired outputs must keep identical read sets")

    # replace mode masks sequences of mapped reads in both mates.
    sb.clean()
    res, _ = sb.run("hostremoval_input_fastq=true", "hostremoval_mode=replace",
                    target="hostremoval_input_fastq_cohort_S1",
                    env_extra={"EAGER_FAKE_MAPPED_READS": "FIXTURE:read1"},
                    label="hostremoval replace")
    if res.returncode == 0:
        fwd = fastq_records(sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.fwd.fq.gz"))
        rev = fastq_records(sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.rev.fq.gz"))
        f1 = [r for r in fwd if r["name"] == "FIXTURE:read1"]
        r1 = [r for r in rev if r["name"] == "FIXTURE:read1"]
        f0 = [r for r in fwd if r["name"] == "FIXTURE:read0"]
        ok(f1 and all(set(r["seq"]) == {"N"} and len(r["seq"]) == 100
                      and r["qual"] == "?" * 100 for r in f1),
           "hostremoval replace mode must mask forward mapped read1 sequence with Ns")
        ok(r1 and all(set(r["seq"]) == {"N"} for r in r1),
           "hostremoval replace mode must mask reverse mapped read1 sequence with Ns")
        ok(f0 and all(set(r["seq"]) != {"N"} for r in f0),
           "hostremoval replace mode must not mask unmapped read0")

    # Missing bundled helper fails closed and removes stale outputs.
    sb.clean()
    fwd = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.fwd.fq.gz")
    rev = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.rev.fq.gz")
    fwd.parent.mkdir(parents=True, exist_ok=True)
    fwd.write_text("STALE")
    rev.write_text("STALE")
    helper = sb.path("scripts/extract_map_reads.py")
    bak = helper.with_name("extract_map_reads.py.bak")
    helper.rename(bak)
    try:
        res, _ = sb.run("hostremoval_input_fastq=true",
                        target="hostremoval_input_fastq_cohort_S1", expect=1,
                        label="hostremoval missing helper")
        ok("bundled extract_map_reads.py helper missing" in res.stdout,
               "hostremoval must fail with a clear message when helper is missing")
        ok(not fwd.exists() and not rev.exists(),
           "hostremoval missing helper must clear stale declared outputs")
    finally:
        bak.rename(helper)

    # Injected pysam failure fails closed and clears stale outputs.
    sb.clean()
    fwd.parent.mkdir(parents=True, exist_ok=True)
    fwd.write_text("STALE")
    rev.write_text("STALE")
    res, _ = sb.run("hostremoval_input_fastq=true",
                    target="hostremoval_input_fastq_cohort_S1", expect=1,
                    env_extra={"EAGER_FAKE_PYSAM_FAIL": "1"},
                    label="hostremoval pysam failure")
    ok(not fwd.exists() and not rev.exists(),
       "hostremoval helper failure must fail closed without stale declared outputs")

    # Post-write helper failure: forward FASTQ is already written in scratch
    # before the reverse FastxFile open fails. Scratch staging + cleanup trap
    # must remove stale/partial declared outputs.
    sb.clean()
    fwd.parent.mkdir(parents=True, exist_ok=True)
    fwd.write_text("STALE")
    rev.write_text("STALE")
    res, _ = sb.run("hostremoval_input_fastq=true",
                    target="hostremoval_input_fastq_cohort_S1", expect=1,
                    env_extra={"EAGER_FAKE_FASTX_FAIL_SECOND": "1"},
                    label="hostremoval post-write helper failure")
    ok(not fwd.exists() and not rev.exists(),
       "hostremoval post-write helper failure must clean stale/partial outputs")


# ---------------------------------------------------------------------------
# run_trim_bam routing
# ---------------------------------------------------------------------------
def trim_routing_tests(sb):
    print("== executed run_trim_bam routing: qualimap/sexdet/genotyping ==")

    # qualimap_trimmed uses trimmed BAM with configured clip values.
    sb.clean()
    res, calls = sb.run(
        "run_trim_bam=true",
        "bamutils_clip_double_stranded_none_udg_left=7",
        "bamutils_clip_double_stranded_none_udg_right=5",
        target="qualimap_trimmed_cohort_S1", label="qualimap_trimmed none",
    )
    if res.returncode == 0:
        trimmed = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
        ok(trimmed.exists() and "BAMTRIM" in tb.read_text_any(trimmed),
           "bam_trim output missing/wrong for udg none")
        bams = tb.calls_of(calls, "bam")
        bargs = bams[0]["args"] if bams else []
        ok(len(bams) == 1 and "-L" in bargs and "-R" in bargs
           and bargs[bargs.index("-L") + 1] == "7"
           and bargs[bargs.index("-R") + 1] == "5",
           f"bam trimBam must receive configured clip values: {bargs}")
        ql = tb.calls_of(calls, "qualimap")
        joined = " ".join(ql[0]["args"]) if ql else ""
        ok(len(ql) == 1 and "results/trimmed_bam/S1_udgnone.trimmed.bam" in joined
           and "rmdup.bam" not in joined,
           f"qualimap_trimmed must consume trimmed BAM only: {joined}")
        ok(sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
           "qualimap_trimmed report missing")

    # half-UDG uses half-UDG clips and results/trimmed_bam/{sample}_udghalf...
    sb.clean()
    res, calls = sb.run(
        "run_trim_bam=true", "udg_type=half",
        "bamutils_clip_double_stranded_half_udg_left=11",
        "bamutils_clip_double_stranded_half_udg_right=13",
        target="qualimap_trimmed_cohort_S1", label="qualimap_trimmed half",
    )
    if res.returncode == 0:
        trimmed = sb.path("results/trimmed_bam/S1_udghalf.trimmed.bam")
        ok(trimmed.exists(), "bam_trim udghalf output missing")
        bams = tb.calls_of(calls, "bam")
        bargs = bams[0]["args"] if bams else []
        ok(len(bams) == 1 and bargs[bargs.index("-L") + 1] == "11"
           and bargs[bargs.index("-R") + 1] == "13",
           f"udg_type=half clip values not passed to trimBam: {bargs}")
        ql = tb.calls_of(calls, "qualimap")
        ok(ql and "results/trimmed_bam/S1_udghalf.trimmed.bam" in " ".join(ql[0]["args"]),
           f"qualimap_trimmed udghalf must consume udghalf trimmed BAM: {tb.flattened(ql)}")

    # udg_type=full never trims; qualimap stays on rmdup.
    sb.clean()
    res, calls = sb.run("run_trim_bam=true", "udg_type=full",
                        target="qualimap_cohort_S1", label="qualimap full udg")
    if res.returncode == 0:
        ok(not tb.calls_of(calls, "bam"), "udg_type=full must not run bam trimBam")
        ql = tb.calls_of(calls, "qualimap")
        ok(ql and "results/deduplication/S1/S1_rmdup.bam" in " ".join(ql[0]["args"]),
           f"qualimap with udg_type=full must consume rmdup BAM: {tb.flattened(ql)}")

    # sexdeterrmine_prep trimmed vs full paths.
    sb.clean()
    res, calls = sb.run("run_trim_bam=true", "run_sexdeterrmine=true",
                        target="sexdeterrmine_prep_trimmed_cohort_S1",
                        label="sexdeterrmine_prep_trimmed")
    if res.returncode == 0:
        trimmed = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
        prep = sb.path("results/sexdeterrmine_prep/S1.bam")
        ok(trimmed.exists() and prep.exists()
           and prep.read_bytes() == trimmed.read_bytes(),
           "sexdeterrmine_prep_trimmed must stage the trimmed BAM byte-for-byte")
        sd = tb.calls_of(calls, "sexdeterrmine")
        ok(not sd, "targeted sexdeterrmine_prep_trimmed must not schedule sexdeterrmine")

    sb.clean()
    res, calls = sb.run("run_trim_bam=true", "udg_type=full", "run_sexdeterrmine=true",
                        target="sexdeterrmine_prep_cohort_S1",
                        label="sexdeterrmine_prep full udg")
    if res.returncode == 0:
        rmdup = sb.path("results/deduplication/S1/S1_rmdup.bam")
        prep = sb.path("results/sexdeterrmine_prep/S1.bam")
        ok(not tb.calls_of(calls, "bam"), "udg_type=full sexdet prep must not trim")
        ok(rmdup.exists() and prep.exists()
           and prep.read_bytes() == rmdup.read_bytes()
           and "MARKDUP" in tb.read_text_any(prep),
           "sexdeterrmine_prep with udg_type=full must stage the rmdup BAM")

    # bam_trim failure injection clears stale trimmed output.
    sb.clean()
    trimmed = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
    trimmed.parent.mkdir(parents=True, exist_ok=True)
    trimmed.write_text("STALE_TRIMMED\n")
    sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam.bai").write_text("STALE_BAI\n")
    sb.run("run_trim_bam=true", target="qualimap_trimmed_cohort_S1", expect=1,
           env_extra={"STUB_FAIL": "bam"}, label="bam_trim failure injection")
    ok(not trimmed.exists()
       and not sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam.bai").exists(),
       "bam_trim failure must clear stale trimmed output and .bai")

    # qualimap_trimmed failure injection clears stale report directory.
    sb.clean()
    report = sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html")
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("STALE_REPORT\n")
    sb.run("run_trim_bam=true", target="qualimap_trimmed_cohort_S1", expect=1,
           env_extra={"STUB_FAIL": "qualimap"}, label="qualimap_trimmed failure injection")
    ok(not report.exists(),
       "qualimap_trimmed failure must clear stale report output")


# ---------------------------------------------------------------------------
# genotyping_source routing
# ---------------------------------------------------------------------------
def genotyping_source_tests(sb):
    print("== executed genotyping_source routing: raw/trimmed/pmd/rescaled ==")
    base = ["run_genotyping=true", "genotyping_tool=freebayes"]

    def run_geno(overrides, label):
        sb.clean()
        return sb.run(*(base + list(overrides)),
                      target="genotyping_freebayes_cohort_S1", label=label)

    def check_bai(src_rel, label):
        gi_bai = sb.path("results/genotyping_input/S1.bam.bai")
        src_bai = sb.path(src_rel)
        ok(gi_bai.exists() and gi_bai.stat().st_size > 0
           and src_bai.exists()
           and gi_bai.read_bytes() == src_bai.read_bytes(),
           f"{label}: canonical genotyping_input BAI missing/not staged from {src_rel}")

    # raw + no trim -> rmdup BAM (hardlinked/copied canonical path).
    res, calls = run_geno([], "genotype raw default")
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        rmdup = sb.path("results/deduplication/S1/S1_rmdup.bam")
        ok(gi.exists() and rmdup.exists() and gi.read_bytes() == rmdup.read_bytes()
           and "MARKDUP" in tb.read_text_any(gi),
           "genotyping_source=raw without trim must stage the rmdup BAM")
        check_bai("results/deduplication/S1/S1_rmdup.bam.bai", "genotyping_source=raw")
        fb = tb.calls_of(calls, "freebayes")
        ok(fb and "results/genotyping_input/S1.bam" in " ".join(fb[0]["args"]),
           f"freebayes must consume canonical genotyping_input BAM: {tb.flattened(fb)}")
        ok(sb.path("results/genotyping/S1.freebayes.vcf.gz").exists(),
           "raw genotyping freebayes VCF missing")

    # raw + run_trim_bam=true (udg none) -> upstream bamutils channel = trimmed.
    res, calls = run_geno(["run_trim_bam=true"], "genotype raw + trim")
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        trimmed = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
        ok(trimmed.exists() and gi.exists()
           and gi.read_bytes() == trimmed.read_bytes()
           and "BAMTRIM" in tb.read_text_any(gi),
           "genotyping_source=raw with run_trim_bam=true must stage the trimmed BAM")
        check_bai("results/trimmed_bam/S1_udgnone.trimmed.bam.bai",
                  "genotyping_source=raw+trim")
        ok(tb.calls_of(calls, "bam"), "genotyping raw+trim must execute bam_trim")
        fb = tb.calls_of(calls, "freebayes")
        ok(fb and "results/genotyping_input/S1.bam" in " ".join(fb[0]["args"]),
           f"freebayes raw+trim must consume canonical genotyping_input BAM: {tb.flattened(fb)}")

    # raw + run_trim_bam=true + udg_type=full -> upstream never trims; rmdup.
    res, calls = run_geno(["run_trim_bam=true", "udg_type=full"],
                          "genotype raw + trim + full udg")
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        rmdup = sb.path("results/deduplication/S1/S1_rmdup.bam")
        ok(gi.exists() and rmdup.exists() and gi.read_bytes() == rmdup.read_bytes()
           and not tb.calls_of(calls, "bam"),
           "genotyping raw+trim+udg_type=full must stage rmdup BAM without trimming")
        check_bai("results/deduplication/S1/S1_rmdup.bam.bai",
                  "genotyping_source=raw+trim+full")

    # explicit genotyping_source=trimmed + run_trim_bam=true -> trimmed.
    res, calls = run_geno(["genotyping_source=trimmed", "run_trim_bam=true"],
                          "genotype source trimmed")
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        trimmed = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
        ok(trimmed.exists() and gi.exists()
           and gi.read_bytes() == trimmed.read_bytes()
           and "BAMTRIM" in tb.read_text_any(gi),
           "genotyping_source=trimmed must stage the trimmed BAM")
        check_bai("results/trimmed_bam/S1_udgnone.trimmed.bam.bai",
                  "genotyping_source=trimmed")

    # explicit genotyping_source=trimmed + run_trim_bam=true + udg_type=full:
    # upstream never trims full-UDG libraries, so the deduplicated BAM is
    # selected even though the requested source is trimmed.
    res, calls = run_geno(
        ["genotyping_source=trimmed", "run_trim_bam=true", "udg_type=full"],
        "genotype source trimmed + full udg",
    )
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        rmdup = sb.path("results/deduplication/S1/S1_rmdup.bam")
        ok(gi.exists() and rmdup.exists() and gi.read_bytes() == rmdup.read_bytes()
           and not tb.calls_of(calls, "bam"),
           "genotyping_source=trimmed+trim+udg_type=full must stage rmdup BAM")
        check_bai("results/deduplication/S1/S1_rmdup.bam.bai",
                  "genotyping_source=trimmed+trim+full")

    # pmd source with pmdtools producer.
    res, calls = run_geno(
        ["genotyping_source=pmd", "run_pmdtools=true",
         "pmdtools_reference_mask=true", "pmdtools_mask_bed=pileup.bed"],
        "genotype source pmd",
    )
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        pmd = sb.path("results/pmdtools/S1.pmd.bam")
        ok(pmd.exists() and gi.exists() and gi.read_bytes() == pmd.read_bytes()
           and "PMDTOOLS" in tb.read_text_any(gi),
           "genotyping_source=pmd must stage the pmdtools BAM")
        check_bai("results/pmdtools/S1.pmd.bam.bai", "genotyping_source=pmd")
        ok(tb.calls_of(calls, "pmdtools"), "genotyping pmd must execute pmdtools")
        fb = tb.calls_of(calls, "freebayes")
        ok(fb and "results/genotyping_input/S1.bam" in " ".join(fb[0]["args"]),
           f"freebayes pmd must consume canonical genotyping_input BAM: {tb.flattened(fb)}")

    # pmd without run_pmdtools fails fast before genotyping.
    sb.clean()
    res, calls = sb.run(*(base + ["genotyping_source=pmd", "run_pmdtools=false"]),
                        target="genotyping_freebayes_cohort_S1", expect=1,
                        label="genotype pmd missing producer")
    ok("Cannot run genotyping with 'pmd' source without running pmdtools" in res.stdout,
       "pmd source without run_pmdtools must fail with upstream message")
    ok(not tb.calls_of(calls, "freebayes"),
       "pmd missing-producer guard must prevent freebayes from running")

    # rescaled source with mapDamage rescaling producer.
    res, calls = run_geno(
        ["genotyping_source=rescaled", "run_mapdamage_rescaling=true"],
        "genotype source rescaled",
    )
    if res.returncode == 0:
        gi = sb.path("results/genotyping_input/S1.bam")
        resc = sb.path("results/damage_rescaling/S1_rmdup_rescaled.bam")
        ok(resc.exists() and gi.exists() and gi.read_bytes() == resc.read_bytes()
           and "MAPDAMAGE_RESCALED" in tb.read_text_any(gi),
           "genotyping_source=rescaled must stage the mapDamage rescaled BAM")
        check_bai("results/damage_rescaling/S1_rmdup_rescaled.bam.bai",
                  "genotyping_source=rescaled")
        ok(tb.calls_of(calls, "mapDamage"), "genotyping rescaled must execute mapDamage")
        fb = tb.calls_of(calls, "freebayes")
        ok(fb and "results/genotyping_input/S1.bam" in " ".join(fb[0]["args"]),
           f"freebayes rescaled must consume canonical genotyping_input BAM: {tb.flattened(fb)}")

    # rescaled without run_mapdamage_rescaling fails fast.
    sb.clean()
    res, calls = sb.run(*(base + ["genotyping_source=rescaled",
                                  "run_mapdamage_rescaling=false"]),
                        target="genotyping_freebayes_cohort_S1", expect=1,
                        label="genotype rescaled missing producer")
    ok("Cannot run genotyping with 'rescaled' source without running damage rescaling"
       in res.stdout,
       "rescaled source without run_mapdamage_rescaling must fail with upstream message")
    ok(not tb.calls_of(calls, "freebayes"),
       "rescaled missing-producer guard must prevent freebayes from running")

    # invalid genotyping_source value fails with exact message, no tool runs.
    sb.clean()
    res, calls = sb.run(*(base + ["genotyping_source=bogus"]),
                        target="genotyping_freebayes_cohort_S1", expect=1,
                        label="genotype bogus source")
    ok("unsupported genotyping_source 'bogus'" in res.stdout,
       "invalid genotyping_source must fail with the explicit supported-values message")
    ok(not tb.calls_of(calls, "freebayes"),
       "invalid genotyping_source must prevent genotyping tools from running")


# ---------------------------------------------------------------------------
# Canonical genotyping BAI consumers and staging fallback
# ---------------------------------------------------------------------------
def genotyping_bai_consumer_tests(sb):
    print("== executed canonical genotyping BAI: HC/ANGSD/freebayes/pileupcaller/picard ==")
    cases = [
        ("genotyping_hc",
         ["run_genotyping=true", "genotyping_tool=hc"],
         "genotyping_hc_cohort_S1", "gatk"),
        ("genotyping_angsd",
         ["run_genotyping=true", "genotyping_tool=angsd"],
         "genotyping_angsd_cohort_S1", "angsd"),
        ("genotyping_freebayes",
         ["run_genotyping=true", "genotyping_tool=freebayes"],
         "genotyping_freebayes_cohort_S1", "freebayes"),
        ("picard_addorreplacereadgroups",
         ["run_genotyping=true", "genotyping_tool=ug",
          "run_multivcfanalyzer=true"],
         "picard_addorreplacereadgroups_cohort_S1", "picard"),
        ("genotyping_pileupcaller",
         ["run_genotyping=true", "genotyping_tool=pileupcaller",
          "pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp"],
         "genotyping_pileupcaller", "samtools"),
    ]
    for name, opts, target, tool in cases:
        sb.clean()
        res, calls = sb.run(*opts, target=target, label=f"BAI consumer {name}")
        if res.returncode == 0:
            gi_bai = sb.path("results/genotyping_input/S1.bam.bai")
            src_bai = sb.path("results/deduplication/S1/S1_rmdup.bam.bai")
            ok(gi_bai.exists() and gi_bai.stat().st_size > 0
               and src_bai.exists()
               and gi_bai.read_bytes() == src_bai.read_bytes(),
               f"{name}: canonical genotyping_input BAI missing/not staged")
            if name == "genotyping_pileupcaller":
                used = any(c.get("args", [])[:1] == ["mpileup"]
                           for c in tb.calls_of(calls, "samtools"))
            elif name == "picard_addorreplacereadgroups":
                used = any("AddOrReplaceReadGroups" in c.get("args", [])
                           for c in tb.calls_of(calls, "picard"))
            else:
                used = bool(tb.calls_of(calls, tool))
            ok(used, f"{name}: expected {tool} to execute against indexed canonical BAM")


def bai_fallback_tests(sb):
    print("== executed canonical genotyping BAI fallback: samtools index / large_ref ==")
    main = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    shell = rule_shell(main, "genotyping_input_rmdup")
    root = Path(tempfile.mkdtemp(prefix="eager-bai-fallback-"))
    try:
        src = root / "results/deduplication/S1/S1_rmdup.bam"
        src.parent.mkdir(parents=True, exist_ok=True)
        src.write_text("BAM\n")
        for large in ("false", "true"):
            out = root / "results/genotyping_input/S1.bam"
            bai = root / "results/genotyping_input/S1.bam.bai"
            bai.parent.mkdir(parents=True, exist_ok=True)
            for p in (out, bai):
                if p.exists():
                    p.unlink()
            out.write_text("STALE")
            bai.write_text("STALE")
            # Recreate the source after unlinking the previous iteration's
            # hardlink so out.write_text() above cannot mutate src.
            src.write_text("BAM\n")
            log = root / f"stub-{large}.jsonl"
            env = sb.env(None)
            env["STUB_LOG"] = str(log)
            tpl = (shell.replace("{sample}", "S1")
                        .replace("{input[0]}", "results/deduplication/S1/S1_rmdup.bam")
                        .replace("{input}", "results/deduplication/S1/S1_rmdup.bam")
                        .replace("{config.large_ref}", large))
            proc = subprocess.run(
                ["bash", "-c", tpl], cwd=str(root), env=env,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                universal_newlines=True, timeout=120)
            calls = []
            if log.exists():
                calls = [json.loads(line) for line in
                         log.read_text(encoding="utf-8").splitlines() if line.strip()]
            idx = [c for c in calls if c.get("tool") == "samtools"
                   and c.get("args", [])[:1] == ["index"]]
            ok(proc.returncode == 0 and out.exists()
               and out.read_text() == "BAM\n"
               and bai.exists() and bai.stat().st_size > 0
               and len(idx) == 1
               and (("-c" in idx[0]["args"]) == (large == "true")),
               f"genotyping_input BAI fallback large_ref={large} wrong: "
               f"rc={proc.returncode} calls={calls} out={proc.stdout[-500:]}")
    finally:
        shutil.rmtree(root, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    args = ap.parse_args()
    static_tests()
    direct_helper_tests()
    stubbin = Path(tempfile.mkdtemp(prefix="eager-audit1230-stubbin-"))
    for name in tb.STUB_NAMES:
        os.symlink(tb.STUB_TOOLS, stubbin / name)
    sb = tb.Sandbox(args.engine, stubbin)
    try:
        endor_spy_tests(sb)
        hostremoval_tests(sb)
        trim_routing_tests(sb)
        genotyping_source_tests(sb)
        genotyping_bai_consumer_tests(sb)
        bai_fallback_tests(sb)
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
