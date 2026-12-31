#!/usr/bin/env python3
"""Executed branch and contract tests for oxo-flow-eager.

Runs against the real oxo-flow engine in a temporary workdir with the
`[defaults] environment` line stripped and deterministic boundary stubs
(test/stub_tools.py) on PATH. This executes every default-off/gated branch
touched by the contract fixes (mappers, skip flags, input modes, AdapterRemoval
flag matrix, preseq modes, dedup/pileupcaller knobs, guards) and asserts real
outputs, exit codes, stale-file cleanup and failure injection.

The stubs do not implement bioinformatics algorithms; they assert command-line
contracts and write deterministic marker outputs. Static checks below cover
rule-shell strictness, config-key wiring and env pinning. Real-tool evidence
comes from the bench-host engine run recorded in the PR.
"""
import argparse
import ast
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
STUB_TOOLS = Path(__file__).resolve().parent / "stub_tools.py"
FAKE_PYDEPS = Path(__file__).resolve().parent / "fake_pydeps"
STUB_NAMES = [
    "rename", "fastqc", "samtools", "picard", "bwa", "bowtie2-build",
    "bowtie2", "circulargenerator", "realignsamfile", "AdapterRemoval",
    "AdapterRemovalFixPrefix", "pigz", "fastp", "preseq", "dedup",
    "damageprofiler", "qualimap", "multiqc",
    "pileupCaller", "eigenstrat_snp_coverage", "bgzip", "gatk3", "gatk",
    "freebayes", "angsd", "vcf2genome", "multivcfanalyzer", "bcftools",
    "mtnucratio", "contamination", "bam", "bedtools",
    "bbduk.sh", "kraken2", "malt-run", "MaltExtract",
    "postprocessing.AMPS.r", "mapDamage", "pmdtools",
    "sexdeterrmine",
]

FAILURES = []
PASSED = 0


def ok(cond, msg):
    global PASSED
    if not cond:
        FAILURES.append(msg)
        print(f"  FAIL: {msg}")
    else:
        PASSED += 1


def base_rule_name(inst):
    for suf in ("_cohort_S1", "_cohort_S2", "_S1", "_S2"):
        if inst.endswith(suf):
            return inst[: -len(suf)]
    return inst


def planned_rules(text):
    return {
        base_rule_name(m.group(1))
        for m in re.finditer(r"^\s*\d+\.\s+(\S+)\s+\[run", text, re.M)
    }


def gz_first_line(path):
    with gzip.open(path, "rt", errors="replace") as fh:
        return fh.readline().strip()


def read_text_any(path):
    data = Path(path).read_bytes()
    if str(path).endswith(".gz"):
        if not data:
            return ""
        # Strict: .gz outputs from the stubs must be real gzip streams.
        return gzip.decompress(data).decode("utf-8", "replace")
    return data.decode("utf-8", "replace")


def read_lines(path):
    return read_text_any(path).splitlines()


def mpileup_positional(args):
    rest = args[1:] if args and args[0] == "mpileup" else args
    out = []
    skip = False
    for a in rest:
        if skip:
            skip = False
            continue
        if a in ("-q", "-Q", "-l", "-f", "-d", "-r", "-D", "-t", "-T"):
            skip = True
            continue
        if a.startswith("-"):
            continue
        out.append(a)
    return out


class Sandbox:
    def __init__(self, engine, stubbin, keep=False):
        self.engine = str(engine)
        self.stubbin = Path(stubbin)
        self.wd = Path(tempfile.mkdtemp(prefix="eager-branch-"))
        self.keep = keep
        self._populate()

    def _populate(self):
        shutil.copy2(REPO / "main.oxoflow", self.wd / "main.oxoflow")
        for d in ("rules", "assets", "scripts"):
            shutil.copytree(REPO / d, self.wd / d)
        # The engine launches rule shells with a sanitized PYTHONPATH, so the
        # real upstream helpers execute against the lightweight pysam/xopen
        # test doubles copied next to them (Python puts the script directory
        # on sys.path). Production does not ship these doubles.
        for dep in FAKE_PYDEPS.glob("*.py"):
            shutil.copy2(dep, self.wd / "scripts" / dep.name)
        shutil.copytree(REPO / "test" / "fixtures", self.wd / "test" / "fixtures")
        wf = (self.wd / "main.oxoflow").read_text(encoding="utf-8")
        wf = re.sub(r"^environment\s*=.*$", "# environment stripped for stub test", wf, flags=re.M)
        (self.wd / "main.oxoflow").write_text(wf, encoding="utf-8")
        # Extra tiny fixtures for pileupCaller guard/branch tests.
        (self.wd / "pileup.bed").write_text("chr1\t0\t10\n", encoding="utf-8")
        (self.wd / "pileup.snp").write_text("chr1\t5\tA\tG\n", encoding="utf-8")

    def clean(self):
        for name in ("results", ".oxo-flow", "logs"):
            shutil.rmtree(self.wd / name, ignore_errors=True)

    def env(self, stublog, extra=None):
        env = os.environ.copy()
        env["PATH"] = f"{self.stubbin}:{env.get('PATH', '')}"
        old_py = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{FAKE_PYDEPS}:{old_py}" if old_py else str(FAKE_PYDEPS)
        if "EAGER_FAKE_MAPPED_READS" not in env:
            env["EAGER_FAKE_MAPPED_READS"] = "FIXTURE:read0"
        if stublog is not None:
            env["STUB_LOG"] = str(stublog)
        if extra:
            env.update({k: str(v) for k, v in extra.items()})
        return env

    def dry_run(self, *overrides):
        self.clean()
        cmd = [self.engine, "dry-run", "main.oxoflow", "--samples", "first:1", *overrides]
        res = subprocess.run(cmd, cwd=self.wd, env=self.env(None), universal_newlines=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        return res.returncode, res.stdout

    def run(self, *overrides, expect=0, samples="first:1", rerun=False, target=None,
            env_extra=None, extra_args=(), label="", jobs=1):
        log = self.wd.parent / f"stublog-{self.wd.name}-{int(time.time()*1e9)}.jsonl"
        (self.wd / ".eager_stub_log").write_text(str(log), encoding="utf-8")
        (self.stubbin / ".eager_stub_log").write_text(str(log), encoding="utf-8")
        stub_env = {"STUB_LOG": str(log),
                    "EAGER_FAKE_MAPPED_READS": "FIXTURE:read0"}
        if env_extra:
            stub_env.update({k: str(v) for k, v in env_extra.items()})
        payload = json.dumps(stub_env)
        (self.wd / ".eager_stub_env.json").write_text(payload, encoding="utf-8")
        (self.stubbin / ".eager_stub_env.json").write_text(payload, encoding="utf-8")
        flags = ["--samples", samples, "-j", str(jobs)]
        if rerun:
            flags.append("--rerun")
        if target:
            for tgt in ([target] if isinstance(target, str) else target):
                flags += ["-t", tgt]
        cmd = [self.engine, "run", "main.oxoflow"] + flags + list(overrides) + list(extra_args)
        res = subprocess.run(cmd, cwd=self.wd, env=self.env(log, env_extra), universal_newlines=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
        calls = []
        if log.exists():
            for line in log.read_text(encoding="utf-8").splitlines():
                try:
                    calls.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
        ok((res.returncode == 0) == (expect == 0),
           f"[{label}] exit {res.returncode} (expected {expect}); tail:\n{res.stdout[-1500:]}")
        return res, calls

    def path(self, rel):
        return self.wd / rel

    def close(self):
        if not self.keep:
            shutil.rmtree(self.wd, ignore_errors=True)


def calls_of(calls, tool):
    return [c for c in calls if c.get("tool") == tool and not c.get("failed")]


def flattened(calls):
    return [" ".join(map(str, c.get("args", []))) for c in calls]


def has_call(calls, tool, *needles):
    for c in calls_of(calls, tool):
        joined = " ".join(map(str, c.get("args", [])))
        if all(n in joined for n in needles):
            return True
    return False


# ---------------------------------------------------------------------------
# Static checks (no engine needed)
# ---------------------------------------------------------------------------

def readme_default_value(cell):
    if cell == "(empty)":
        return ""
    if cell == "true":
        return True
    if cell == "false":
        return False
    try:
        return ast.literal_eval(cell)
    except (ValueError, SyntaxError):
        return cell


def readme_doc_checks(text, main, config, keys, allowed_unwired):
    print("== README config/documentation accuracy guards ==")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    conf_sec = readme.split("## Configuration", 1)[1].split("## Fidelity", 1)[0]
    rows = {}
    for line in conf_sec.splitlines():
        m = re.match(r"^\| `([^`]+)` \| (.*?) \| (.*) \|\s*$", line)
        if not m:
            continue
        key, default, notes = m.group(1), m.group(2).strip(), m.group(3).strip()
        ok(key not in rows, f"duplicate README config row for {key}")
        rows[key] = (default, notes)
    main_keys = set(keys)
    ok(len(keys) == 181, f"expected 181 [config] keys, parsed {len(keys)}")
    ok(len(rows) == 181, f"expected 181 README config rows, parsed {len(rows)}")
    ok(set(rows) == main_keys,
       f"README config table keys differ from main.oxoflow: "
       f"missing={sorted(main_keys - set(rows))}, extra={sorted(set(rows) - main_keys)}")
    for k in sorted(main_keys & set(rows)):
        default, notes = rows[k]
        ok(readme_default_value(default) == config[k],
           f"README default for {k} is {default!r}, main.oxoflow has {config[k]!r}")
        ok("..." not in notes,
           f"README row {k} contains ellipsis instead of explicit allowed values/notes")
    # No-op documentation must match the actually unwired config keys.
    noop_rows = {k for k, (_, notes) in rows.items() if "no-op" in notes.lower()}
    ok(noop_rows == allowed_unwired,
       f"README no-op rows {sorted(noop_rows)} must match unwired config keys {sorted(allowed_unwired)}")
    ok(all("no-op" in rows[k][1].lower() for k in allowed_unwired if k in rows),
       "every unwired config key must be documented as a no-op in the README table")
    main_lines = main.splitlines()
    outdir_comments = []
    for i, line in enumerate(main_lines):
        if re.match(r"^out_dir\s*=", line):
            outdir_comments = main_lines[max(0, i - 4):i + 1]
            break
    ok(any("no-op" in line for line in outdir_comments)
       and any("results/" in line for line in outdir_comments),
       "main.oxoflow out_dir config comment must document no-op and results/ behavior")
    # Outputs section must not claim out_dir is the output root.
    outputs_sec = readme.split("## Outputs and QC", 1)[1].split("## Configuration", 1)[0]
    outputs_lead = outputs_sec.strip().split("\n\n", 1)[0]
    ok("under `out_dir`" not in readme,
       "README must not claim deliverables are under out_dir")
    ok("under `results/`" in outputs_lead and "out_dir" in outputs_lead
       and "no-op" in outputs_lead,
       "README Outputs lead must document deliverables under results/ and out_dir as a no-op")
    dev_sec = readme.split("Documented limitations and deviations:", 1)[1].split("## Test", 1)[0]
    ok("out_dir" in dev_sec and "no-op" in dev_sec and "relocate" in dev_sec,
       "README deviations must document out_dir as a non-relocating no-op")
    # udg_type: valid upstream enum only, no invalid 'minus'.
    udg_notes = rows.get("udg_type", ("", ""))[1]
    ok("minus" not in udg_notes.lower().replace("--udgminus", ""),
       "README udg_type row must not document invalid value 'minus'")
    ok("--UDGminus" in udg_notes,
       "README udg_type row should note none maps to PMDTools --UDGminus")
    # bwaalnk vs bwaalnl semantics.
    bwa_k = rows.get("bwaalnk", ("", ""))[1].lower()
    bwa_l = rows.get("bwaalnl", ("", ""))[1].lower()
    ok("maximum edit distance" in bwa_k or "max edit distance" in bwa_k,
       "README bwaalnk must describe -k as max edit distance in a seed")
    ok("seed length" not in bwa_k,
       "README bwaalnk must not describe -k as seed length")
    ok("seed length" in bwa_l,
       "README bwaalnl must describe -l as seed length")
    # single_stranded _singlestrand is scratch naming only, not a declared output suffix.
    ss_notes = rows.get("single_stranded", ("", ""))[1]
    ok("scratch" in ss_notes and "SexDet.txt" in ss_notes
       and "not a declared BAM output" in ss_notes,
       "README single_stranded must scope _singlestrand to sexdeterrmine scratch/SexDet.txt naming")
    out_blocks = re.findall(r"^output\s*=\s*\[(.*?)\]", text, re.S | re.M)
    ok(not any("singlestrand" in b for b in out_blocks),
       "no rule may declare a _singlestrand BAM output suffix")
    # Enum-like rows must be complete and explicit (no ellipsis/vague placeholders).
    documented_enums = {
        "udg_type": ("none", "half", "full"),
        "bt2_sensitivity": ("no-preset", "very-fast", "fast", "sensitive", "very-sensitive"),
        "genotyping_source": ("raw", "pmd", "trimmed", "rescaled"),
        "gatk_ug_genotype_model": ("SNP", "INDEL", "BOTH", "GENERALPLOIDYSNP", "GENERALPLOIDYINDEL"),
        "gatk_ug_out_mode": ("EMIT_VARIANTS_ONLY", "EMIT_ALL_SITES", "EMIT_ALL_CONFIDENT_SITES"),
        "gatk_hc_out_mode": ("EMIT_VARIANTS_ONLY", "EMIT_ALL_ACTIVE_SITES", "EMIT_ALL_CONFIDENT_SITES"),
        "gatk_hc_emitrefconf": ("GVCF", "NONE", "BP_RESOLUTION"),
        "angsd_glmodel": ("samtools", "gatk", "soapsnp", "syk"),
        "angsd_glformat": ("binary", "text", "binary_three", "beagle"),
        "angsd_fastamethod": ("random", "common"),
        "hostremoval_mode": ("strip", "replace", "remove"),
        "bam_unmapped_type": ("discard", "keep", "bam", "fastq", "both"),
        "malt_mode": ("BlastN", "BlastP", "BlastX"),
        "malt_alignment_mode": ("Local", "SemiGlobal"),
        "malt_memory_mode": ("load", "page", "map"),
        "maltextract_filter": ("def_anc", "default", "ancient", "scan", "crawl", "srna"),
    }
    for k, values in documented_enums.items():
        notes = rows.get(k, ("", ""))[1]
        missing = [v for v in values if f"`{v}`" not in notes]
        ok(not missing, f"README row {k} omits explicit allowed values {missing}")
        ok("upstream mode value" not in notes,
           f"README row {k} uses vague 'upstream mode value' placeholder")
    ok("sneaky" not in readme,
       "README must not document non-upstream angsd_fastamethod value 'sneaky'")


def static_checks():
    print("== static checks (shell strictness, config wiring, env pins) ==")
    text = (REPO / "main.oxoflow").read_text(encoding="utf-8") + "\n" + \
           (REPO / "rules" / "branches.oxoflow").read_text(encoding="utf-8")
    blocks = re.split(r"^\[\[rules\]\]", text, flags=re.M)[1:]
    shells = 0
    for b in blocks:
        name_m = re.search(r'^name\s*=\s*"([^"]+)"', b, re.M)
        shell_m = re.search(r"shell\s*=\s*'''(.*?)'''", b, re.S)
        if shell_m:
            shells += 1
            ok("set -euo pipefail" in shell_m.group(1),
               f"rule {name_m.group(1) if name_m else '?'} shell lacks set -euo pipefail")
    ok(shells >= 60, f"expected >=60 rule shells, parsed {shells}")
    ok("rm -rf {" not in text, "unquoted rm -rf path placeholder found")

    main = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    cfg = re.search(r"\[config\]\n(.*?)\n\[defaults\]", main, re.S).group(1)
    keys = re.findall(r"^([A-Za-z0-9_]+)\s*=", cfg, re.M)
    allowed_unwired = {"out_dir", "save_reference"}  # documented no-ops only
    actual_unwired = []
    for k in keys:
        if not re.search(r"(?:\{config\.|config\.)" + re.escape(k) + r"(?![A-Za-z0-9_])", text):
            actual_unwired.append(k)
    ok(set(actual_unwired) == allowed_unwired,
       f"unwired config keys {sorted(actual_unwired)} must equal documented no-ops {sorted(allowed_unwired)}")
    ok(not re.search(r"config\.out_dir(?![A-Za-z0-9_])", text),
       "out_dir must remain unwired (documented no-op)")

    env = (REPO / "envs" / "eager.yaml").read_text(encoding="utf-8")
    dep_block = env.split("dependencies:", 1)[1] if "dependencies:" in env else ""
    deps = re.findall(r"^\s+-\s+([^#\n]+)", dep_block, re.M)
    unpinned = []
    for d in deps:
        d = d.strip()
        if d.startswith("pip:") or d.startswith("-"):
            continue
        if not re.search(r"=[A-Za-z0-9._+-]+", d):
            unpinned.append(d)
    ok(not unpinned, f"envs/eager.yaml has unpinned dependencies: {unpinned}")
    ok(len(deps) >= 40, f"expected >=40 env pins, found {len(deps)}")

    ok("/opt/conda/" not in text, "hardcoded /opt/conda path remains in workflow rules")
    ok("$ROOT/{input" not in text and "$ROOT/{config" not in text,
       "unguarded $ROOT/prefix path template remains in workflow rules")
    for b in blocks:
        rule_m = re.search(r'^name\s*=\s*"([^"]+)"', b, re.M)
        shell_m = re.search(r"shell\s*=\s*'''(.*?)'''", b, re.S)
        if shell_m and "rootpath" in shell_m.group(1):
            ok("rootpath()" in shell_m.group(1),
               f"rule {rule_m.group(1) if rule_m else '?'} uses rootpath without helper definition")

    # Defaults alignment against nf-core/eager 2.5.3 nextflow.config.
    try:
        import tomllib
        config = tomllib.loads(main)["config"]
    except ModuleNotFoundError:
        config = {}
        block = re.search(r"\[config\]\n(.*?)\n\[defaults\]", main, re.S).group(1)
        for line in block.splitlines():
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, raw = line.split("=", 1)
            raw = re.sub(r"\btrue\b", "True", raw.strip())
            raw = re.sub(r"\bfalse\b", "False", raw)
            try:
                val = ast.literal_eval(raw.split("#", 1)[0].strip())
            except (ValueError, SyntaxError):
                val = raw.strip().strip('"')
            config[key.strip()] = val
    upstream_defaults = {
        "single_end": False,
        "bam": False,
        "udg_type": "none",
        "single_stranded": False,
        "colour_chemistry": 4,
        "skip_fastqc": False,
        "skip_adapterremoval": False,
        "skip_preseq": False,
        "skip_deduplication": False,
        "skip_damage_calculation": False,
        "skip_qualimap": False,
        "complexity_filter_poly_g": False,
        "complexity_filter_poly_g_min": 10,
        "clip_forward_adaptor": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
        "clip_reverse_adaptor": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA",
        "clip_readlength": 30,
        "clip_min_read_quality": 20,
        "min_adap_overlap": 1,
        "skip_collapse": False,
        "skip_trim": False,
        "preserve5p": False,
        "mergedonly": False,
        "qualitymax": 41,
        "run_post_ar_trimming": False,
        "post_ar_trim_front": 7,
        "post_ar_trim_tail": 7,
        "post_ar_trim_front2": 7,
        "post_ar_trim_tail2": 7,
        "mapper": "bwaaln",
        "bwaalnn": 0.01,
        "bwaalnk": 2,
        "bwaalnl": 1024,
        "bwaalno": 2,
        "circularextension": 500,
        "circulartarget": "MT",
        "circularfilter": False,
        "bt2_alignmode": "local",
        "bt2_sensitivity": "sensitive",
        "bt2n": 0,
        "bt2l": 0,
        "bt2_trim5": 0,
        "bt2_trim3": 0,
        "bt2_maxins": 500,
        "hostremoval_input_fastq": False,
        "hostremoval_mode": "remove",
        "run_bam_filtering": False,
        "bam_mapping_quality_threshold": 0,
        "bam_filter_minreadlength": 0,
        "bam_unmapped_type": "discard",
        "dedupper": "markduplicates",
        "dedup_all_merged": False,
        "preseq_step_size": 1000,
        "preseq_mode": "c_curve",
        "preseq_bootstrap": 100,
        "preseq_maxextrap": 10000000000,
        "preseq_cval": 0.95,
        "preseq_terms": 100,
        "damage_calculation_tool": "damageprofiler",
        "damageprofiler_length": 100,
        "damageprofiler_threshold": 15,
        "damageprofiler_yaxis": 0.30,
        "mapdamage_downsample": 0,
        "mapdamage_yaxis": 0.30,
        "run_pmdtools": False,
        "pmdtools_range": 10,
        "pmdtools_threshold": 3,
        "pmdtools_max_reads": 10000,
        "pmdtools_platypus": False,
        "run_mapdamage_rescaling": False,
        "rescale_length_5p": 0,
        "rescale_length_3p": 0,
        "rescale_seqlength": 12,
        "run_bedtools_coverage": False,
        "anno_file_is_unsorted": False,
        "run_trim_bam": False,
        "bamutils_clip_double_stranded_none_udg_left": 0,
        "bamutils_clip_double_stranded_none_udg_right": 0,
        "bamutils_clip_double_stranded_half_udg_left": 0,
        "bamutils_clip_double_stranded_half_udg_right": 0,
        "bamutils_clip_single_stranded_none_udg_left": 0,
        "bamutils_clip_single_stranded_none_udg_right": 0,
        "bamutils_clip_single_stranded_half_udg_left": 0,
        "bamutils_clip_single_stranded_half_udg_right": 0,
        "bamutils_softclip": False,
        "run_genotyping": False,
        "genotyping_source": "raw",
        "gatk_call_conf": 30,
        "gatk_ploidy": 2,
        "gatk_downsample": 250,
        "gatk_hc_out_mode": "EMIT_VARIANTS_ONLY",
        "gatk_hc_emitrefconf": "GVCF",
        "gatk_ug_genotype_model": "SNP",
        "gatk_ug_out_mode": "EMIT_VARIANTS_ONLY",
        "gatk_ug_defaultbasequalities": "",
        "gatk_ug_keep_realign_bam": False,
        "freebayes_C": 1,
        "freebayes_g": 0,
        "freebayes_p": 2,
        "pileupcaller_method": "randomHaploid",
        "pileupcaller_transitions_mode": "AllSites",
        "pileupcaller_min_map_quality": 30,
        "pileupcaller_min_base_quality": 30,
        "angsd_glmodel": "samtools",
        "angsd_glformat": "binary",
        "angsd_createfasta": False,
        "angsd_fastamethod": "random",
        "run_bcftools_stats": True,
        "run_vcf2genome": False,
        "vcf2genome_outfile": "",
        "vcf2genome_header": "",
        "vcf2genome_minc": 5,
        "vcf2genome_minq": 30,
        "vcf2genome_minfreq": 0.8,
        "run_multivcfanalyzer": False,
        "write_allele_frequencies": False,
        "min_genotype_quality": 30,
        "min_base_coverage": 5,
        "min_allele_freq_hom": 0.9,
        "min_allele_freq_het": 0.9,
        "snp_eff_results": "NA",
        "reference_gff_annotations": "NA",
        "reference_gff_exclude": "NA",
        "run_mtnucratio": False,
        "mtnucratio_header": "MT",
        "run_sexdeterrmine": False,
        "run_nuclear_contamination": False,
        "contamination_chrom_name": "X",
        "run_metagenomic_screening": False,
        "metagenomic_complexity_filter": False,
        "metagenomic_complexity_entropy": 0.3,
        "metagenomic_min_support_reads": 1,
        "percent_identity": 85,
        "malt_mode": "BlastN",
        "malt_alignment_mode": "SemiGlobal",
        "malt_top_percent": 1,
        "malt_min_support_mode": "percent",
        "malt_min_support_percent": 0.01,
        "malt_max_queries": 100,
        "malt_memory_mode": "load",
        "malt_sam_output": False,
        "run_maltextract": False,
        "maltextract_filter": "def_anc",
        "maltextract_toppercent": 0.01,
        "maltextract_destackingoff": False,
        "maltextract_downsamplingoff": False,
        "maltextract_duplicateremovaloff": False,
        "maltextract_matches": False,
        "maltextract_megansummary": False,
        "maltextract_percentidentity": 85.0,
        "maltextract_topalignment": False,
    }
    for key, expected in upstream_defaults.items():
        ok(key in config, f"config missing upstream default key {key}")
        if key in config:
            actual = config[key]
            ok(actual == expected,
               f"config default {key}={actual!r} diverges from upstream nf-core/eager 2.5.3 default {expected!r}")
    # Explicit, documented deviations from upstream (fixture/model/port knobs).
    documented_deviations = {
        "fasta": "test/fixtures/reference/genome.fa",
        "raw_reads_dir": "test/fixtures/raw",
        "seqtype": "PE",
        "lane": 0,
        "out_dir": "results",  # accepted no-op; outputs stay under results/
        "run_lanemerge": False,  # explicit gate for port directory input
        "multivcf_samples": ["S1", "S2"],  # fixture cohort selection
        "bam_input": False,  # upstream `bam=false` / null
        "input_bam": "",
        "input": "",  # upstream null; unsupported alias with fail-fast guard
        "bcftools_stats_source": "auto",  # port auto-source selector
        "kraken2_db": "",
        "malt_db": "",  # upstream single `database`
        "sexdeterrmine_bedfile": "",  # upstream null
        "pmdtools_reference_mask": False,  # upstream null (off)
        "snpcapture_bed": "",  # upstream null
        "clip_adapters_list": "",  # upstream null
        "gatk_dbsnp": "",  # upstream null
        "additional_vcf_files": "",  # upstream null
    }
    for key, expected in documented_deviations.items():
        ok(key in config and config[key] == expected,
           f"documented deviation {key} must stay {expected!r}, got {config.get(key)!r}")
    ok("run_endor_spy" not in config,
       "run_endor_spy was removed: upstream endorSpy is unconditional and gated only by bam filtering")
    # All previously unexposed P3 upstream params are now declared config keys.
    for key in ("bam_filter_minreadlength", "vcf2genome_outfile",
                "vcf2genome_header", "clip_adapters_list", "snpcapture_bed",
                "gatk_dbsnp", "gatk_ug_keep_realign_bam", "additional_vcf_files"):
        ok(key in config, f"P3 upstream parameter {key} must be a declared [config] key")
    readme_doc_checks(text, main, config, keys, allowed_unwired)


def out_dir_behavior(sb):
    print("== out_dir no-op behavior (README accuracy, engine dry-run + run) ==")
    rc, out = sb.dry_run("out_dir=alt_results")
    ok(rc == 0, f"dry-run with out_dir=alt_results failed:\n{out[-800:]}")
    ok('outputs: ["results/' in out,
       "dry-run with out_dir=alt_results must still declare outputs under results/")
    ok('outputs: ["alt_results' not in out,
       "dry-run with out_dir=alt_results must not relocate declared outputs")
    sb.clean()
    res, _ = sb.run(
        "out_dir=alt_results",
        target="input_reads_raw_cohort_S1",
        label="out_dir=alt_results executed no-op",
    )
    if res.returncode == 0:
        ok(sb.path("results/read_input/S1_R1.fastq.gz").exists()
           and sb.path("results/read_input/S1_R2.fastq.gz").exists(),
           "out_dir=alt_results must still write staged reads under results/read_input/")
        ok(not sb.path("alt_results").exists(),
           "out_dir=alt_results must not create an alt_results/ directory")


# ---------------------------------------------------------------------------
# Plan matrix: every branch/config combination must produce a reachable DAG
# ---------------------------------------------------------------------------

def plan_matrix(sb):
    print("== plan matrix (engine dry-run) ==")
    cases = [
        ("default", [], ["input_reads_raw", "pre_ar_reads_input", "fastqc",
                         "adapter_removal", "mapping_reads_ar", "fastqc_after_clipping",
                         "bwa_aln", "samtools_flagstat", "markduplicates", "preseq",
                         "damageprofiler", "qualimap", "endor_spy", "multiqc"],
         ["bwa_aln_noar", "bwamem", "bowtie2", "circularmapper",
          "fastp", "dedup_passthrough", "input_reads_lanemerge", "input_reads_convert",
          "indexinputbam", "mapping_reads_prear", "mapping_reads_postar",
          "mapping_reads_postar_noar", "endor_spy_filtered", "qualimap_trimmed",
          "adapter_removal_fastp", "mapping_reads_ar_fastp",
          "fastqc_after_clipping_fastp", "post_ar_fastq_trimming_fastp",
          "fastqc_after_clipping_postar"]),
        ("mapper=bwamem", ["mapper=bwamem"],
         ["bwamem", "adapter_removal", "mapping_reads_ar", "samtools_flagstat",
          "markduplicates", "preseq", "damageprofiler", "qualimap"],
         ["bwa_aln", "bwa_aln_noar", "bwamem_noar"]),
        ("mapper=bowtie2", ["mapper=bowtie2"],
         ["make_bt2_index", "bowtie2", "adapter_removal", "mapping_reads_ar",
          "samtools_flagstat", "markduplicates", "preseq", "damageprofiler", "qualimap"],
         ["bwa_aln", "bowtie2_noar"]),
        ("mapper=circularmapper", ["mapper=circularmapper"],
         ["circulargenerator", "circularmapper", "adapter_removal", "mapping_reads_ar",
          "samtools_flagstat", "markduplicates", "preseq", "damageprofiler", "qualimap"],
         ["bwa_aln", "circularmapper_noar"]),
        ("skip_adapterremoval", ["skip_adapterremoval=true"],
         ["pre_ar_reads_input", "mapping_reads_prear", "bwa_aln", "samtools_flagstat",
          "markduplicates", "preseq", "damageprofiler", "qualimap"],
         ["adapter_removal", "fastqc_after_clipping", "bwa_aln_noar",
          "mapping_reads_ar"]),
        ("skip_deduplication", ["skip_deduplication=true"],
         ["mapping_reads_ar", "dedup_passthrough", "samtools_flagstat", "preseq",
          "damageprofiler", "qualimap"],
         ["markduplicates", "dedup"]),
        ("skip_both", ["skip_adapterremoval=true", "skip_deduplication=true"],
         ["mapping_reads_prear", "bwa_aln", "dedup_passthrough", "damageprofiler",
          "qualimap", "preseq"],
         ["adapter_removal", "markduplicates", "bwa_aln_noar"]),
        ("bwamem+skip_ar", ["mapper=bwamem", "skip_adapterremoval=true"],
         ["mapping_reads_prear", "bwamem", "samtools_flagstat", "markduplicates",
          "damageprofiler"],
         ["bwamem_noar", "adapter_removal"]),
        ("bowtie2+skip_ar", ["mapper=bowtie2", "skip_adapterremoval=true"],
         ["make_bt2_index", "mapping_reads_prear", "bowtie2", "markduplicates",
          "damageprofiler"],
         ["bowtie2_noar", "adapter_removal"]),
        ("circularmapper+skip_ar", ["mapper=circularmapper", "skip_adapterremoval=true"],
         ["circulargenerator", "mapping_reads_prear", "circularmapper",
          "markduplicates", "damageprofiler"],
         ["circularmapper_noar", "adapter_removal"]),
        ("fastp", ["complexity_filter_poly_g=true", "colour_chemistry=2"],
         ["fastp", "pre_ar_reads_fastp", "adapter_removal_fastp",
          "mapping_reads_ar_fastp", "fastqc_after_clipping_fastp", "bwa_aln"],
         ["pre_ar_reads_input", "adapter_removal", "mapping_reads_ar",
          "fastqc_after_clipping"]),
        ("lanemerge", ["run_lanemerge=true"],
         ["lanemerge", "lanemerge_r2", "input_reads_lanemerge", "adapter_removal"],
         ["input_reads_raw"]),
        ("bam_passthrough", ["bam_input=true", "input_bam=test/fixtures/bam/S1.bam"],
         ["indexinputbam", "samtools_flagstat", "markduplicates", "preseq",
          "damageprofiler", "qualimap", "multiqc"],
         ["input_reads_raw", "adapter_removal", "bwa_aln", "fastqc"]),
        ("bam_convert", ["bam_input=true", "run_convertinputbam=true",
                         "input_bam=test/fixtures/bam/S1.bam"],
         ["convert_bam", "input_reads_convert", "fastqc", "adapter_removal", "bwa_aln"],
         ["input_reads_raw", "indexinputbam"]),
        ("dedupper=dedup", ["dedupper=dedup"],
         ["dedup", "preseq_dedup", "damageprofiler", "qualimap"],
         ["markduplicates", "preseq"]),
        ("deduper=dedup+skip_dedup", ["dedupper=dedup", "skip_deduplication=true"],
         ["dedup_passthrough", "preseq", "damageprofiler", "qualimap"],
         ["dedup", "preseq_dedup"]),
        ("filter", ["run_bam_filtering=true"],
         ["samtools_filter", "samtools_flagstat_after_filter",
          "markduplicates_filtered", "preseq_filtered", "endor_spy_filtered"],
         ["samtools_filter_bwaaln", "markduplicates", "preseq", "endor_spy"]),
        ("filter+skip_dedup", ["run_bam_filtering=true", "skip_deduplication=true"],
         ["samtools_filter", "dedup_passthrough_filtered", "preseq_filtered",
          "damageprofiler"],
         ["markduplicates", "dedup_passthrough", "preseq"]),
        ("filter+dedup", ["run_bam_filtering=true", "dedupper=dedup"],
         ["samtools_filter", "dedup_filtered", "preseq_dedup"],
         ["dedup", "preseq_filtered"]),
        ("hostremoval", ["hostremoval_input_fastq=true"],
         ["hostremoval_input_fastq"], ["hostremoval_input_fastq_bwamem"]),
        ("hostremoval+bwamem", ["hostremoval_input_fastq=true", "mapper=bwamem"],
         ["bwamem", "hostremoval_input_fastq"], []),
        ("post_ar", ["run_post_ar_trimming=true"],
         ["post_ar_fastq_trimming", "mapping_reads_postar",
          "fastqc_after_clipping_postar", "bwa_aln"],
         ["post_ar_fastq_trimming_noar", "post_ar_fastq_trimming_fastp",
          "mapping_reads_ar", "fastqc_after_clipping"]),
        ("post_ar+skip_ar", ["run_post_ar_trimming=true", "skip_adapterremoval=true"],
         ["post_ar_fastq_trimming_noar", "mapping_reads_postar_noar", "bwa_aln"],
         ["post_ar_fastq_trimming", "post_ar_fastq_trimming_fastp",
          "mapping_reads_prear", "fastqc_after_clipping",
          "fastqc_after_clipping_postar"]),
        ("fastp+post_ar", ["complexity_filter_poly_g=true", "colour_chemistry=2",
                           "run_post_ar_trimming=true"],
         ["fastp", "pre_ar_reads_fastp", "adapter_removal_fastp",
          "post_ar_fastq_trimming_fastp", "mapping_reads_postar",
          "fastqc_after_clipping_postar", "bwa_aln"],
         ["adapter_removal", "post_ar_fastq_trimming", "mapping_reads_ar_fastp",
          "fastqc_after_clipping_fastp"]),
        ("pileupcaller", ["run_genotyping=true", "genotyping_tool=pileupcaller"],
         ["genotyping_pileupcaller", "eigenstrat_snp_coverage"], []),
        ("pileupcaller+skip_dedup",
         ["run_genotyping=true", "genotyping_tool=pileupcaller", "skip_deduplication=true"],
         ["genotyping_pileupcaller", "dedup_passthrough", "eigenstrat_snp_coverage"], []),
        ("pileupcaller_single",
         ["run_genotyping=true", "genotyping_tool=pileupcaller", "single_stranded=true"],
         ["genotyping_pileupcaller_single", "eigenstrat_snp_coverage_single"],
         ["genotyping_pileupcaller", "eigenstrat_snp_coverage"]),
        ("ug+multivcfanalyzer",
         ["run_genotyping=true", "genotyping_tool=ug", "run_multivcfanalyzer=true"],
         ["genotyping_ug_rg", "picard_addorreplacereadgroups", "multivcfanalyzer"],
         ["genotyping_ug"]),
        ("ug+multivcf_ploidy1",
         ["run_genotyping=true", "genotyping_tool=ug", "run_multivcfanalyzer=true",
          "gatk_ploidy=1"],
         ["genotyping_ug_rg", "picard_addorreplacereadgroups"],
         ["multivcfanalyzer"]),
        ("freebayes", ["run_genotyping=true", "genotyping_tool=freebayes"],
         ["genotyping_freebayes"], []),
        ("hc", ["run_genotyping=true", "genotyping_tool=hc"],
         ["genotyping_hc"], []),
        ("angsd", ["run_genotyping=true", "genotyping_tool=angsd"],
         ["genotyping_angsd"], []),
        ("mapdamage", ["damage_calculation_tool=mapdamage"],
         ["mapdamage_calculation"], ["damageprofiler"]),
        ("bam_filter_fastq_chain",
         ["run_bam_filtering=true", "bam_unmapped_type=fastq",
          "run_metagenomic_screening=true", "metagenomic_tool=kraken"],
         ["samtools_filter", "kraken", "kraken_parse", "kraken_merge"], []),
        ("unzip_reference", ["unzip_reference=true"],
         ["unzip_reference", "make_seq_dict", "make_bwa_index", "bwa_aln"], ["make_fasta_index"]),
        ("bedtools_coverage", ["run_bedtools_coverage=true", "anno_file=pileup.bed"],
         ["bedtools_coverage", "markduplicates", "endor_spy"], []),
        ("bam_trim", ["run_trim_bam=true"],
         ["bam_trim", "qualimap_trimmed"], ["qualimap"]),
        ("bam_trim+udg_full", ["run_trim_bam=true", "udg_type=full"],
         ["qualimap"], ["bam_trim", "qualimap_trimmed"]),
        ("bam_trim+sexdet", ["run_trim_bam=true", "run_sexdeterrmine=true"],
         ["bam_trim", "qualimap_trimmed", "sexdeterrmine_prep_trimmed", "sexdeterrmine"],
         ["qualimap", "sexdeterrmine_prep"]),
        ("sexdet+udg_full+trim", ["run_trim_bam=true", "udg_type=full",
                                  "run_sexdeterrmine=true"],
         ["qualimap", "sexdeterrmine_prep", "sexdeterrmine"],
         ["bam_trim", "qualimap_trimmed", "sexdeterrmine_prep_trimmed"]),
        ("geno_raw", ["run_genotyping=true", "genotyping_tool=freebayes"],
         ["genotyping_input_rmdup", "genotyping_freebayes"],
         ["genotyping_input_trimmed", "genotyping_input_pmd",
          "genotyping_input_rescaled", "genotyping_input_invalid"]),
        ("geno_raw+trim", ["run_genotyping=true", "genotyping_tool=freebayes",
                           "run_trim_bam=true"],
         ["bam_trim", "genotyping_input_trimmed", "genotyping_freebayes"],
         ["genotyping_input_rmdup", "qualimap"]),
        ("geno_raw+trim+udg_full", ["run_genotyping=true", "genotyping_tool=freebayes",
                                    "run_trim_bam=true", "udg_type=full"],
         ["genotyping_input_rmdup", "genotyping_freebayes"],
         ["bam_trim", "genotyping_input_trimmed"]),
        ("geno_source_trimmed", ["run_genotyping=true", "genotyping_tool=freebayes",
                                 "genotyping_source=trimmed", "run_trim_bam=true"],
         ["genotyping_input_trimmed", "genotyping_freebayes"],
         ["genotyping_input_rmdup"]),
        ("geno_source_pmd", ["run_genotyping=true", "genotyping_tool=freebayes",
                             "genotyping_source=pmd", "run_pmdtools=true",
                             "pmdtools_reference_mask=true", "pmdtools_mask_bed=pileup.bed"],
         ["mask_reference_for_pmdtools", "pmdtools_masked", "genotyping_input_pmd"],
         ["genotyping_input_rmdup", "genotyping_input_trimmed"]),
        ("geno_source_rescaled", ["run_genotyping=true", "genotyping_tool=freebayes",
                                  "genotyping_source=rescaled",
                                  "run_mapdamage_rescaling=true"],
         ["mapdamage_rescaling", "genotyping_input_rescaled"],
         ["genotyping_input_rmdup", "genotyping_input_trimmed"]),
        ("mapdamage_rescaling", ["run_mapdamage_rescaling=true"],
         ["mapdamage_rescaling"], []),
        ("pmdtools", ["run_pmdtools=true", "pmdtools_reference_mask=true",
                      "pmdtools_mask_bed=pileup.bed"],
         ["mask_reference_for_pmdtools", "pmdtools_masked"], ["pmdtools"]),
        ("sexdeterrmine", ["run_sexdeterrmine=true"],
         ["sexdeterrmine_prep", "sexdeterrmine"], []),
        ("mtnucratio", ["run_mtnucratio=true"], ["mtnucratio"], []),
        ("nuclear_contamination", ["run_nuclear_contamination=true"],
         ["nuclear_contamination", "print_nuclear_contamination"], []),
        ("vcf2genome", ["run_genotyping=true", "genotyping_tool=ug",
                        "run_vcf2genome=true"],
         ["genotyping_ug", "vcf2genome"], []),
        ("bcftools_stats", ["run_genotyping=true", "genotyping_tool=hc",
                            "run_bcftools_stats=true", "bcftools_stats_source=haplotypecaller"],
         ["genotyping_hc", "bcftools_stats"], []),
        ("malt_chain", ["run_bam_filtering=true", "bam_unmapped_type=fastq",
                        "run_metagenomic_screening=true", "metagenomic_tool=malt",
                        "run_maltextract=true", "metagenomic_complexity_filter=true"],
         ["samtools_filter", "metagenomic_complexity_filter", "malt", "maltextract"], []),
    ]
    for name, overrides, expected, absent in cases:
        rc, out = sb.dry_run(*overrides)
        ok(rc == 0, f"plan {name}: dry-run rc={rc}\n{out[-1200:]}")
        if rc != 0:
            continue
        ok("is unreachable" not in out, f"plan {name}: unreachable rule reported:\n"
           + "\n".join(l for l in out.splitlines() if "unreachable" in l))
        got = planned_rules(out)
        missing = [r for r in expected if r not in got]
        bad = [r for r in absent if r in got and r not in expected]
        ok(not missing, f"plan {name}: expected scheduled missing: {missing}; got={sorted(got)}")
        ok(not bad, f"plan {name}: unexpected scheduled: {bad}; got={sorted(got)}")


# ---------------------------------------------------------------------------
# Executed tests
# ---------------------------------------------------------------------------

def default_chain(sb):
    print("== executed default chain ==")
    sb.clean()
    res, calls = sb.run(label="default")
    if res.returncode != 0:
        return
    raw1 = sb.path("test/fixtures/raw/S1_R1.fastq.gz")
    ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes() == raw1.read_bytes(),
       "read_input R1 must be byte-identical to the raw fixture")
    ok(sb.path("results/pre_ar_reads/S1_R1.fastq.gz").read_bytes() == raw1.read_bytes(),
       "pre_ar_reads R1 must be byte-identical to read_input when fastp is off")
    ok(sb.path("results/mapping_reads/S1_R1.fastq.gz").read_bytes()
       == sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz").read_bytes(),
       "mapping_reads R1 must copy the AdapterRemoval combined read")
    ok(sb.path("results/mapping_reads/S1_R2.fastq.gz").stat().st_size == 0,
       "collapsed mapping_reads R2 placeholder must be empty")
    ar = calls_of(calls, "AdapterRemoval")
    ok(len(ar) == 1 and "results/pre_ar_reads/S1_R1.fastq.gz" in " ".join(ar[0]["args"]),
       f"AdapterRemoval must consume pre_ar_reads, got {flattened(ar)}")
    combined_path = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
    try:
        gzip.decompress(combined_path.read_bytes())
        ok(True, "AdapterRemoval combined output must be valid gzip")
    except Exception as exc:
        ok(False, f"AdapterRemoval combined output is not valid gzip: {exc}")
    combined = read_lines(combined_path)
    expected_parts = ["collapsed.gz", "collapsed.truncated.gz", "singleton.truncated.gz",
                      "pair1.truncated.gz", "pair2.truncated.gz"]
    ok([l.split("|", 1)[0] for l in combined] == expected_parts,
       f"AdapterRemoval combined part order/content wrong: {[l.split('|',1)[0] for l in combined]}")
    ok(all(l.split("|")[2] == gz_first_line(raw1) for l in combined),
       "AdapterRemoval combined must carry the raw R1 read marker (input provenance)")
    ok(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.settings").exists(),
       "adapter settings output missing")
    ok(has_call(calls, "rename", "S1_R1_raw_fastqc"), "fastqc raw rename not invoked")
    ok(sb.path("results/fastqc/input_fastq/zips/S1_R1_raw_fastqc.zip").exists(),
       "raw fastqc zip missing")
    bwa_aln = calls_of(calls, "bwa")
    ok(any(" aln " in " " + " ".join(c["args"]) + " " for c in bwa_aln),
       "bwa aln call missing")
    ok(any(c["args"][0] == "samse" for c in bwa_aln), "bwa samse call missing")
    mapped = sb.path("results/mapping/bwa/S1_PE.mapped.bam")
    ok(mapped.exists() and read_lines(mapped)[0].startswith("SAMSE|"),
       "canonical mapped BAM missing or wrong content")
    ok(sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists(), "mapped .bai missing")
    md = calls_of(calls, "picard")
    ok(any("MarkDuplicates" in c["args"] and "S1_PE.mapped.bam" in " ".join(c["args"])
           for c in md), "MarkDuplicates must consume canonical mapped BAM")
    ok(read_lines(sb.path("results/deduplication/S1/S1_rmdup.bam"))[0].startswith("MARKDUP|"),
       "markduplicates rmdup output missing/wrong")
    pr = calls_of(calls, "preseq")
    ok(len(pr) == 1 and pr[0]["args"][0] == "c_curve" and "-B" in pr[0]["args"],
       f"preseq default c_curve -B missing: {pr}")
    ok("results/mapping/bwa/S1_PE.mapped.bam" in " ".join(pr[0]["args"]),
       "preseq must consume canonical mapped BAM")
    dp = sb.path("results/damageprofiler/S1_rmdup/dmgprof.json")
    ok(dp.exists(), "damageprofiler output missing")
    ok(sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
       "qualimap report missing")
    endorspy = sb.path("results/endorspy/S1_endogenous_dna_mqc.json")
    if endorspy.exists():
        j = json.loads(endorspy.read_text())
        ok(j.get("id") == "endorSpy"
           and j.get("data", {}).get("S1", {}).get("endogenous_dna") == 60.0,
           f"default chain must publish unconditional endorSpy numeric JSON: {j}")
    else:
        ok(False, "default chain must produce results/endorspy/S1_endogenous_dna_mqc.json")
    ok(sb.path("results/multiqc/endorspy/S1_endogenous_dna_mqc.json").exists(),
       "default MultiQC must stage unconditional endorspy JSON")
    ok(sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip").exists()
       and sb.path("results/fastqc/after_clipping/S1_R1.fastq_L0.pe.combined_fastqc.html").exists(),
       "fastqc_after_clipping outputs missing")
    ok(sb.path("results/multiqc/multiqc_report.html").exists(), "multiqc report missing")
    ok(sb.path("results/multiqc/multiqc_data").is_dir()
       and sb.path("results/multiqc/multiqc_plots").is_dir(), "multiqc dirs missing")
    ok(sb.path("results/reference_genome/fasta_index/reference.fa.fai").exists(),
       "reference .fai missing")


def mapper_matrix(sb):
    print("== executed mapper matrix (bwaaln, bwamem, bowtie2, circularmapper) ==")
    for mapper in ("bwaaln", "bwamem", "bowtie2", "circularmapper"):
        sb.clean()
        overrides = [f"mapper={mapper}"]
        if mapper == "circularmapper":
            overrides.append("circulartarget=chr1")  # fixture has chr1/chr2, no MT
        res, calls = sb.run(*overrides, label=f"mapper={mapper}")
        if res.returncode != 0:
            continue
        mapped = sb.path("results/mapping/bwa/S1_PE.mapped.bam")
        ok(mapped.exists() and sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists(),
           f"{mapper}: canonical mapped BAM/.bai missing")
        if not mapped.exists():
            continue
        content = read_lines(mapped)[0]
        ok(sb.path("results/mapping_reads/S1_R1.fastq.gz").exists(),
           f"{mapper}: mapping_reads R1 missing")
        if mapper == "bwaaln":
            ok(content.startswith("SAMSE|"), f"{mapper}: expected SAMSE mapped content, got {content}")
            ok(not calls_of(calls, "bowtie2") and
               any(c["args"][0] == "aln" and "results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"])
                   for c in calls_of(calls, "bwa")),
               "bwaaln mapper must consume mapping_reads R1")
        elif mapper == "bwamem":
            mems = [c for c in calls_of(calls, "bwa") if c["args"][0] == "mem"]
            ok(len(mems) == 1, f"bwamem: expected one bwa mem call, got {len(mems)}")
            joined = " ".join(mems[0]["args"]) if mems else ""
            ok("results/mapping_reads/S1_R1.fastq.gz" in joined,
               f"bwamem: must map mapping_reads R1, got {joined}")
            ok("results/mapping_reads/S1_R2.fastq.gz" not in joined,
               f"bwamem collapsed branch must not pass R2: {joined}")
            ok("test/fixtures/raw" not in joined and "results/pre_ar_reads" not in joined,
               "bwamem collapsed branch should use staged mapping reads")
            ok("-R @RG" in joined and "SM:S1" in joined and "LB:S1" in joined,
               f"bwamem: RG string missing: {joined}")
            ok(content.startswith("MEM|"), f"bwamem: mapped content {content}")
        elif mapper == "bowtie2":
            builds = calls_of(calls, "bowtie2-build")
            ok(len(builds) == 1, "bowtie2: bowtie2-build not called")
            bt = calls_of(calls, "bowtie2")
            ok(len(bt) == 1, f"bowtie2: expected one bowtie2 call, got {len(bt)}")
            args = bt[0]["args"] if bt else []
            ok("-U" in args, f"bowtie2 collapsed branch must use -U, args={args}")
            ok("-1" not in args and "-2" not in args, "bowtie2 collapsed branch must not pass -1/-2")
            ok("--rg-id" in args and any(a.startswith("SM:S1") for a in args),
               f"bowtie2: read group metadata missing, args={args}")
            ok("--sensitive-local" in args and "--maxins" not in args,
               f"bowtie2 collapsed defaults must use --sensitive-local without --maxins: {args}")
            ok("results/mapping_reads/S1_R1.fastq.gz" in " ".join(args)
               and "results/mapping_reads/S1_R2.fastq.gz" not in " ".join(args),
               "bowtie2: collapsed branch must map mapping_reads R1 only")
            ok(content.startswith("BT2_ALIGN|"), f"bowtie2 mapped content {content}")
            ok(sb.path("results/mapping/bt2/S1_bt2.log").exists(), "bowtie2 log missing")
        elif mapper == "circularmapper":
            cg = calls_of(calls, "circulargenerator")
            ok(len(cg) == 1, "circulargenerator not called")
            cdir = sb.path("results/reference_genome/circularmapper_index")
            elong_fa = cdir / "reference_500.fa"
            marker = cdir / "reference.fa_500_elongated"
            ref_copy = cdir / "reference.fa"
            ok(elong_fa.exists() and elong_fa.read_text().startswith(">"),
               "circulargenerator must produce the elongated FASTA reference_500.fa (upstream default extension)")
            ok(marker.exists() and marker.stat().st_size > 0
               and "chr1" in marker.read_text(),
               "circulargenerator must keep the changed-sequence marker for realignsamfile")
            ok(ref_copy.exists() and ref_copy.read_bytes()
               == sb.path("test/fixtures/reference/genome.fa").read_bytes(),
               "circulargenerator must keep the unmodified reference.fa beside the marker for -r")
            ok(any(c["args"][0] == "index" and "reference_500.fa" in " ".join(c["args"])
                   for c in calls_of(calls, "bwa")), "bwa index on elongated FASTA missing")
            rg = calls_of(calls, "realignsamfile")
            ok(len(rg) == 1 and "tmp.out" in rg[0]["args"], "realignsamfile not called")
            if rg:
                rargs = rg[0]["args"]
                ref_arg = rargs[rargs.index("-r") + 1] if "-r" in rargs else ""
                ok(ref_arg.endswith("circularmapper_index/reference.fa"),
                   f"realignsamfile -r must point at reference.fa beside the marker: {ref_arg}")
                ok("eager-circularmapper-" in rg[0]["cwd"],
                   f"realignsamfile must run in per-sample scratch: {rg[0]['cwd']}")
            mems = [c for c in calls_of(calls, "bwa") if c["args"][0] == "mem"]
            ok(not mems, "circularmapper must not call bwa mem")
            ok(content.startswith("REALIGNED|") and "changed=chr1" in content,
               f"circularmapper mapped content must reflect realign through marker: {content}")
            flat = " ".join(flattened(calls))
            ok("_elongated" not in flat,
               "circularmapper must never pass the marker list to bwa/realign")
            ok("reference_500.fa" in flat
               and any(c["args"][0] == "aln"
                       and "results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"])
                       and "reference_500.fa" in " ".join(c["args"])
                       for c in calls_of(calls, "bwa")),
               "circularmapper must map mapping_reads against the elongated FASTA")
            scratch_left = [p.name for p in sb.path("results/mapping/bwa").iterdir()
                            if p.name.startswith("tmp") or p.name.endswith(".sai")]
            ok(not scratch_left,
               f"circularmapper must not leave shared scratch in mapping/bwa: {scratch_left}")
        # Downstream contract for every mapper.
        ok(has_call(calls, "samtools", "flagstat", "results/mapping/bwa/S1_PE.mapped.bam"),
           f"{mapper}: flagstat must consume canonical mapped BAM")
        md = [c for c in calls_of(calls, "picard") if "MarkDuplicates" in c["args"]]
        ok(md and "results/mapping/bwa/S1_PE.mapped.bam" in " ".join(md[0]["args"]),
           f"{mapper}: MarkDuplicates must consume canonical mapped BAM")
        pr = calls_of(calls, "preseq")
        ok(pr and "results/mapping/bwa/S1_PE.mapped.bam" in " ".join(pr[0]["args"]),
           f"{mapper}: preseq must consume canonical mapped BAM")
        dp = [c for c in calls_of(calls, "damageprofiler")]
        ok(dp and "results/deduplication/S1/S1_rmdup.bam" in " ".join(dp[0]["args"]),
           f"{mapper}: damageprofiler must consume rmdup BAM")
        ql = calls_of(calls, "qualimap")
        ok(ql and "results/deduplication/S1/S1_rmdup.bam" in " ".join(ql[0]["args"]),
           f"{mapper}: qualimap must consume rmdup BAM")
        ok("is unreachable" not in res.stdout and "unreachable" not in res.stdout,
           f"{mapper}: engine reported unreachable rules")


    # Verify the stub itself mirrors the real 1.93.5 missing-target behavior:
    # exit 0 + unmodified reference_100.fa + 0-byte marker.
    sb.clean()
    cg_dir = sb.path("stub-cg-missing")
    cg_dir.mkdir(parents=True, exist_ok=True)
    (cg_dir / "reference.fa").write_bytes(
        sb.path("test/fixtures/reference/genome.fa").read_bytes())
    stub_run = subprocess.run(
        [str(sb.stubbin / "circulargenerator"), "-e", "100", "-i", "reference.fa", "-s", "chrMT"],
        cwd=cg_dir, env=sb.env(None), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    ok(stub_run.returncode == 0, "stub circulargenerator missing target must exit 0 like real tool")
    ok((cg_dir / "reference_100.fa").read_bytes() == (cg_dir / "reference.fa").read_bytes(),
       "stub circulargenerator missing target must write unmodified elongated FASTA copy")
    ok((cg_dir / "reference.fa_100_elongated").exists()
       and (cg_dir / "reference.fa_100_elongated").stat().st_size == 0,
       "stub circulargenerator missing target must write empty changed-sequence marker")

    # Real CircularGenerator.java matches -s with String.contains (substring,
    # not exact ID): chr1 matches chr10, and all matching sequences are
    # elongated and listed in the marker.
    clean_env = sb.env(None, {"STUB_FAIL": "", "STUB_FAIL_ARGS": ""})
    cg10 = sb.path("stub-cg-chr10")
    cg10.mkdir(parents=True, exist_ok=True)
    chr10_seq = "ACGT" * 75
    (cg10 / "reference.fa").write_text(">chr10 synthetic\n" + chr10_seq + "\n")
    r10 = subprocess.run(
        [str(sb.stubbin / "circulargenerator"), "-e", "100", "-i", "reference.fa", "-s", "chr1"],
        cwd=cg10, env=clean_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    cg10_out = cg10 / "reference_100.fa"
    cg10_marker = cg10 / "reference.fa_100_elongated"
    ok(r10.returncode == 0
       and cg10_marker.exists()
       and cg10_marker.read_text().splitlines() == ["chr10"]
       and cg10_out.exists() and cg10_out.read_bytes() != (cg10 / "reference.fa").read_bytes()
       and len(cg10_out.read_text().splitlines()[1]) == 400,
       f"stub circulargenerator must mirror substring matching chr1 -> chr10 (rc={r10.returncode}, marker={cg10_marker.read_text() if cg10_marker.exists() else 'missing'})")

    # Ambiguous substring target: all matching sequences are elongated and
    # listed in file order (real tool does not reject multi-match).
    cg_multi = sb.path("stub-cg-multi")
    cg_multi.mkdir(parents=True, exist_ok=True)
    (cg_multi / "reference.fa").write_text(
        ">chr10 first\n" + "A" * 300 + "\n"
        + ">chr1 exact\n" + "C" * 300 + "\n"
        + ">chr11 third\n" + "G" * 300 + "\n")
    rmulti = subprocess.run(
        [str(sb.stubbin / "circulargenerator"), "-e", "100", "-i", "reference.fa", "-s", "chr1"],
        cwd=cg_multi, env=clean_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    multi_out = cg_multi / "reference_100.fa"
    multi_marker = cg_multi / "reference.fa_100_elongated"
    ok(rmulti.returncode == 0
       and multi_marker.exists()
       and multi_marker.read_text().splitlines() == ["chr10", "chr1", "chr11"],
       f"stub circulargenerator multi-match marker must list all matches in order (rc={rmulti.returncode})")
    mtxt = multi_out.read_text() if multi_out.exists() else ""
    mlens = [len(line) for line in mtxt.splitlines() if line and not line.startswith(">")]
    ok(all(h in mtxt for h in (">chr10 first", ">chr1 exact", ">chr11 third"))
       and mlens == [400, 400, 400],
       f"stub circulargenerator multi-match must elongate all matching records: lens={mlens}")

    # Matched sequence shorter than -e: real Java tool aborts; stub mirrors.
    cg_short = sb.path("stub-cg-short")
    cg_short.mkdir(parents=True, exist_ok=True)
    (cg_short / "reference.fa").write_text(">chr10 short\nACGTACGT\n")
    rshort = subprocess.run(
        [str(sb.stubbin / "circulargenerator"), "-e", "100", "-i", "reference.fa", "-s", "chr1"],
        cwd=cg_short, env=clean_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    ok(rshort.returncode != 0
       and "longer than your actual sequence" in rshort.stderr,
       f"stub circulargenerator must fail when matched sequence is shorter than -e: rc={rshort.returncode} stderr={rshort.stderr}")

    sb.clean()
    res, _ = sb.run("mapper=circularmapper", target="circulargenerator",
                    expect=1, label="circulargenerator missing target fail-fast")
    ok("did not elongate target" in res.stdout and "changed-sequence marker" in res.stdout,
       "circulargenerator must fail fast when marker is empty/FASTA unchanged")

    # Workflow preserves real upstream substring matching for an ambiguous
    # multi-match target: all substring matches are elongated and listed.
    custom_ref = sb.wd / "custom_circular_multi.fa"
    custom_ref.write_text(
        ">chr10 first\n" + "A" * 300 + "\n"
        + ">chr1 exact\n" + "C" * 300 + "\n"
        + ">chr11 third\n" + "G" * 300 + "\n")
    sb.clean()
    res, _ = sb.run("mapper=circularmapper", "circulartarget=chr1",
                    "circularextension=100",
                    "fasta=custom_circular_multi.fa",
                    target="circulargenerator",
                    label="circulargenerator substring multi-match")
    cmarker = sb.path("results/reference_genome/circularmapper_index/reference.fa_100_elongated")
    ok(cmarker.exists()
       and cmarker.read_text().splitlines() == ["chr10", "chr1", "chr11"],
       "workflow circulargenerator marker must list all substring matches in FASTA order")

    # Multi-sample concurrency: per-sample scratch and marker contract.
    sb.clean()
    res, calls = sb.run("mapper=circularmapper", "circulartarget=chr1",
                        samples="first:2", jobs=2, label="circularmapper multisample")
    if res.returncode == 0:
        for s in ("S1", "S2"):
            mb = sb.path(f"results/mapping/bwa/{s}_PE.mapped.bam")
            ok(mb.exists() and sb.path(f"results/mapping/bwa/{s}_PE.mapped.bam.bai").exists(),
               f"circularmapper multisample {s}: mapped BAM/.bai missing")
            if mb.exists():
                txt = read_text_any(mb)
                ok(txt.startswith("REALIGNED|") and "changed=chr1" in txt,
                   f"circularmapper multisample {s}: not realigned via marker: {txt[:120]}")
        rg = calls_of(calls, "realignsamfile")
        ok(len(rg) == 2 and len({c["cwd"] for c in rg}) == 2
           and all("eager-circularmapper-" in c["cwd"] for c in rg),
           f"circularmapper multisample must use distinct scratch dirs: {[c['cwd'] for c in rg]}")
        left = [p.name for p in sb.path("results/mapping/bwa").iterdir()
                if p.name.startswith("tmp") or p.name.endswith(".sai")]
        ok(not left, f"circularmapper multisample left shared scratch: {left}")


def mapper_skipar_matrix(sb):
    print("== executed mapper + skip_adapterremoval matrix ==")
    for mapper in ("bwaaln", "bwamem", "bowtie2", "circularmapper"):
        sb.clean()
        overrides = [f"mapper={mapper}", "skip_adapterremoval=true"]
        if mapper == "circularmapper":
            overrides.append("circulartarget=chr1")
        res, calls = sb.run(*overrides, label=f"{mapper}+skip_ar")
        if res.returncode != 0:
            continue
        ok(not calls_of(calls, "AdapterRemoval"),
           f"{mapper}+skip_ar: AdapterRemoval must not run")
        ok(not sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz").exists(),
           f"{mapper}+skip_ar: adapter_removal output must not exist")
        ok(sb.path("results/mapping_reads/S1_R1.fastq.gz").read_bytes()
           == sb.path("results/pre_ar_reads/S1_R1.fastq.gz").read_bytes()
           and sb.path("results/mapping_reads/S1_R2.fastq.gz").read_bytes()
           == sb.path("results/pre_ar_reads/S1_R2.fastq.gz").read_bytes(),
           f"{mapper}+skip_ar: mapping_reads must copy the pre-AR pair")
        mapped = sb.path("results/mapping/bwa/S1_PE.mapped.bam")
        ok(mapped.exists() and sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists(),
           f"{mapper}+skip_ar: canonical mapped BAM/.bai missing")
        if not mapped.exists():
            continue
        if mapper == "bwaaln":
            alns = [c for c in calls_of(calls, "bwa") if c["args"][0] == "aln"]
            ok(len(alns) == 2, f"bwaaln_noar: expected 2 bwa aln calls, got {len(alns)}")
            ok(any(c["args"][0] == "sampe" for c in calls_of(calls, "bwa")),
               "bwaaln_noar: bwa sampe call missing")
            ok(any("results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"]) for c in alns)
               and any("results/mapping_reads/S1_R2.fastq.gz" in " ".join(c["args"]) for c in alns),
               "bwaaln_noar: must map mapping_reads R1 and R2")
            ok(read_lines(mapped)[0].startswith("SAMPE|"), "bwaaln_noar: mapped content wrong")
        elif mapper == "bwamem":
            mems = [c for c in calls_of(calls, "bwa") if c["args"][0] == "mem"]
            joined = " ".join(mems[0]["args"]) if mems else ""
            ok("results/mapping_reads/S1_R1.fastq.gz" in joined
               and "results/mapping_reads/S1_R2.fastq.gz" in joined,
               f"bwamem_noar: must map mapping_reads R1 and R2, got {joined}")
            ok("test/fixtures/raw" not in joined and "results/pre_ar_reads" not in joined,
               "bwamem_noar: must use staged mapping reads")
        elif mapper == "bowtie2":
            bt = calls_of(calls, "bowtie2")
            args = bt[0]["args"] if bt else []
            ok("-1" in args and "-2" in args and "-U" not in args,
               f"bowtie2_noar: paired branch must use -1/-2, args={args}")
            ok("--sensitive-local" in args and "--maxins" in args
               and args[args.index("--maxins") + 1] == "500",
               f"bowtie2_noar upstream defaults must use --sensitive-local --maxins 500: {args}")
            ok("results/mapping_reads/S1_R1.fastq.gz" in " ".join(args)
               and "results/mapping_reads/S1_R2.fastq.gz" in " ".join(args),
               "bowtie2_noar: wrong mapping_reads inputs")
        elif mapper == "circularmapper":
            alns = [c for c in calls_of(calls, "bwa") if c["args"][0] == "aln"]
            ok(len(alns) == 2, f"circularmapper_noar: expected 2 bwa aln calls, got {len(alns)}")
            ok(any(c["args"][0] == "sampe" for c in calls_of(calls, "bwa")),
               "circularmapper_noar: bwa sampe missing")
            ok(any("results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"]) for c in alns)
               and any("results/mapping_reads/S1_R2.fastq.gz" in " ".join(c["args"]) for c in alns)
               and all("reference_500.fa" in " ".join(c["args"]) for c in alns),
               "circularmapper_noar: must map mapping_reads R1/R2 against elongated FASTA")
            ok(read_lines(mapped)[0].startswith("REALIGNED|"), "circularmapper_noar: mapped content wrong")
        ok(has_call(calls, "samtools", "flagstat", "results/mapping/bwa/S1_PE.mapped.bam"),
           f"{mapper}+skip_ar: flagstat canonical input missing")
        ok("unreachable" not in res.stdout, f"{mapper}+skip_ar: unreachable rules reported")


def skip_dedup_matrix(sb):
    print("== executed skip_adapterremoval x skip_deduplication matrix ==")
    for skip_ar in (False, True):
        for skip_dedup in (False, True):
            sb.clean()
            overrides = []
            if skip_ar:
                overrides.append("skip_adapterremoval=true")
            if skip_dedup:
                overrides.append("skip_deduplication=true")
            label = f"skip_ar={skip_ar},skip_dedup={skip_dedup}"
            res, calls = sb.run(*overrides, label=label)
            if res.returncode != 0:
                continue
            mapped = sb.path("results/mapping/bwa/S1_PE.mapped.bam")
            rmdup = sb.path("results/deduplication/S1/S1_rmdup.bam")
            ok(mapped.exists() and rmdup.exists(), f"{label}: mapped/rmdup outputs missing")
            if skip_ar:
                ok(not calls_of(calls, "AdapterRemoval"), f"{label}: AR ran despite skip")
                ok(any(c["args"][0] == "sampe" for c in calls_of(calls, "bwa")),
                   f"{label}: expected paired sampe mapping")
            else:
                ok(bool(calls_of(calls, "AdapterRemoval")), f"{label}: AR did not run")
                ok(any(c["args"][0] == "samse" for c in calls_of(calls, "bwa")),
                   f"{label}: expected collapsed samse mapping")
            if skip_dedup:
                ok(not calls_of(calls, "picard") or not any(
                    "MarkDuplicates" in c["args"] for c in calls_of(calls, "picard")),
                   f"{label}: MarkDuplicates ran despite skip_deduplication")
                ok(rmdup.exists() and mapped.exists()
                   and rmdup.read_bytes() == mapped.read_bytes(),
                   f"{label}: dedup_passthrough must copy mapped BAM byte-for-byte")
                ok(sb.path("results/deduplication/S1/S1_rmdup.bam.bai").exists(),
                   f"{label}: passthrough .bai missing")
            else:
                ok(any("MarkDuplicates" in c["args"] for c in calls_of(calls, "picard")),
                   f"{label}: MarkDuplicates did not run")
                ok(rmdup.exists() and read_lines(rmdup)[0].startswith("MARKDUP|"),
                   f"{label}: rmdup content wrong")
            pr = calls_of(calls, "preseq")
            ok(len(pr) == 1 and "-B" in pr[0]["args"]
               and "results/mapping/bwa/S1_PE.mapped.bam" in " ".join(pr[0]["args"]),
               f"{label}: preseq must use mapped BAM with -B")
            dp = calls_of(calls, "damageprofiler")
            ql = calls_of(calls, "qualimap")
            ok(dp and "results/deduplication/S1/S1_rmdup.bam" in " ".join(dp[0]["args"]),
               f"{label}: damageprofiler must consume rmdup")
            ok(ql and "results/deduplication/S1/S1_rmdup.bam" in " ".join(ql[0]["args"]),
               f"{label}: qualimap must consume rmdup")
            ok(sb.path("results/damageprofiler/S1_rmdup/dmgprof.json").exists()
               and sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
               f"{label}: downstream QC outputs missing")
            ok("unreachable" not in res.stdout, f"{label}: unreachable rules reported")


def ar_flag_matrix(sb):
    print("== executed AdapterRemoval skip_trim x preserve5p x mergedonly matrix ==")
    for skip_trim in (False, True):
        for preserve5p in (False, True):
            for mergedonly in (False, True):
                sb.clean()
                overrides = [
                    f"skip_trim={'true' if skip_trim else 'false'}",
                    f"preserve5p={'true' if preserve5p else 'false'}",
                    f"mergedonly={'true' if mergedonly else 'false'}",
                ]
                label = f"trim={not skip_trim},p5={preserve5p},mergedonly={mergedonly}"
                res, calls = sb.run(*overrides, target="adapter_removal_cohort_S1", label=label)
                if res.returncode != 0:
                    continue
                ar = calls_of(calls, "AdapterRemoval")
                ok(len(ar) == 1, f"{label}: expected one AdapterRemoval call")
                if not ar:
                    continue
                args = ar[0]["args"]
                ok("--collapse" in args, f"{label}: --collapse missing")
                ok(("--preserve5p" in args) == preserve5p,
                   f"{label}: preserve5p flag wrong: {args}")
                ok(("--trimns" in args) == (not skip_trim),
                   f"{label}: trimns flag wrong: {args}")
                ok(("--trimqualities" in args) == (not skip_trim),
                   f"{label}: trimqualities flag wrong: {args}")
                a1 = args[args.index("--adapter1") + 1] if "--adapter1" in args else None
                ok((a1 == "") == skip_trim, f"{label}: adapter1 arg wrong: {a1!r}")
                if not skip_trim:
                    ok("--minlength" in args and args[args.index("--minlength") + 1] == "30",
                       f"{label}: minlength missing/wrong")
                # Expected upstream cat list.
                if skip_trim:
                    expected = ["collapsed.gz"] if mergedonly else [
                        "collapsed.gz", "pair1.truncated.gz", "pair2.truncated.gz"]
                elif mergedonly:
                    expected = ["collapsed.gz"] if preserve5p else [
                        "collapsed.gz", "collapsed.truncated.gz"]
                elif preserve5p:
                    expected = ["collapsed.gz", "singleton.truncated.gz",
                                "pair1.truncated.gz", "pair2.truncated.gz"]
                else:
                    expected = ["collapsed.gz", "collapsed.truncated.gz",
                                "singleton.truncated.gz", "pair1.truncated.gz",
                                "pair2.truncated.gz"]
                combined = read_lines(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"))
                got = [l.split("|", 1)[0] for l in combined]
                ok(got == expected, f"{label}: combined parts {got} != expected {expected}")
                ok(len(combined) == len(expected), f"{label}: numeric part count mismatch")
                ok(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.settings").exists(),
                   f"{label}: settings output missing")
                pg = calls_of(calls, "pigz")
                ok(any("-p" in c["args"] and c["args"][c["args"].index("-p") + 1] == "1"
                       for c in pg), f"{label}: pigz -p should be >=1 (got {flattened(pg)})")

    # skip_collapse guard + stale/failure injection + missing part fail-closed.
    sb.clean()
    res, _ = sb.run("skip_collapse=true", target="adapter_removal_cohort_S1",
                    expect=1, label="skip_collapse guard")
    ok("skip_collapse=true is not supported" in res.stdout,
       "skip_collapse guard must fail fast with explicit message")

    sb.clean()
    stale_base = sb.path("results/adapterremoval")
    (stale_base / "output").mkdir(parents=True, exist_ok=True)
    for part in ("collapsed.gz", "collapsed.truncated.gz", "singleton.truncated.gz",
                 "pair1.truncated.gz", "pair2.truncated.gz", "settings"):
        (stale_base / f"S1_R1.fastq_L0.pe.{part}").write_text("STALE\n")
    stale_combined = stale_base / "output/S1_R1.fastq_L0.pe.combined.fq.gz"
    stale_combined.write_text("STALE_OUTPUT\n")
    res, _ = sb.run(target="adapter_removal_cohort_S1",
                    expect=1, env_extra={"STUB_FAIL": "AdapterRemoval"},
                    label="AR failure injection")
    ok(not stale_combined.exists(), "stale declared AdapterRemoval output must be removed before run")
    ok(not (stale_base / "S1_R1.fastq_L0.pe.collapsed.gz").exists(),
       "stale AdapterRemoval part files must be removed before run")
    res, calls = sb.run(target="adapter_removal_cohort_S1", rerun=True,
                        label="AR recovery rerun")
    if res.returncode == 0:
        ok("STALE" not in read_text_any(stale_combined), "recovered AR output still stale")
        ok(read_lines(stale_combined), "recovered AR output empty")

    sb.clean()
    res, _ = sb.run(target="adapter_removal_cohort_S1", expect=1,
                    env_extra={"STUB_AR_SKIP_PART": "collapsed.gz"},
                    label="AR missing part fail-closed")
    ok(res.returncode != 0, "missing AdapterRemoval part must fail the cat step")
    ok(not sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz").exists(),
       "failed AR must not leave a declared combined output")


def input_precedence_stale(sb):
    print("== executed input precedence / stale-file / input-mode tests ==")
    # Stale inactive intermediate files must not override raw config.
    sb.clean()
    stale_paths = [
        "results/convert_bam/S1_R1.fastq.gz", "results/convert_bam/S1_R2.fastq.gz",
        "results/lanemerging/S1_R1_lanemerged.fq.gz", "results/lanemerging/S1_R2_lanemerged.fq.gz",
        "results/FastP/S1_R1.fastq.pG.fq.gz", "results/FastP/S1_R2.fastq.pG.fq.gz",
    ]
    for rel in stale_paths:
        p = sb.path(rel)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_INPUT\n")
    res, calls = sb.run(rerun=True, label="raw with stale intermediates")
    if res.returncode == 0:
        raw1 = gz_first_line(sb.path("test/fixtures/raw/S1_R1.fastq.gz"))
        ar = calls_of(calls, "AdapterRemoval")
        ok(ar and "results/pre_ar_reads/S1_R1.fastq.gz" in " ".join(ar[0]["args"]),
           "raw run must feed pre_ar_reads to AdapterRemoval despite stale intermediates")
        combined = read_text_any(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"))
        ok("STALE" not in combined and raw1 in combined,
           "stale convert/lanemerge/FastP files leaked into raw adapter removal")
        ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes()
           == sb.path("test/fixtures/raw/S1_R1.fastq.gz").read_bytes(),
           "raw run read_input must come from configured raw_reads_dir")

    # Toggle: run convert mode, then raw mode in the same workdir with --rerun.
    sb.clean()
    res, calls = sb.run("bam_input=true", "run_convertinputbam=true",
                        "input_bam=test/fixtures/bam/S1.bam", label="convert first")
    if res.returncode == 0:
        ok(sb.path("results/convert_bam/S1_R1.fastq.gz").exists(), "convert output missing")
        ok("FASTQ_CONVERT" in read_text_any(sb.path("results/read_input/S1_R1.fastq.gz")),
           "convert mode read_input must carry converted reads")
    res, calls = sb.run(rerun=True, label="toggle back to raw")
    if res.returncode == 0:
        raw1 = gz_first_line(sb.path("test/fixtures/raw/S1_R1.fastq.gz"))
        ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes()
           == sb.path("test/fixtures/raw/S1_R1.fastq.gz").read_bytes(),
           "toggling back to raw must overwrite read_input despite old convert outputs")
        combined = read_text_any(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"))
        ok(raw1 in combined and "FASTQ_CONVERT" not in combined,
           "stale converted reads leaked into raw run after toggle")

    # Custom raw_reads_dir must be honoured without editing rules.
    sb.clean()
    custom = sb.path("custom_reads")
    custom.mkdir(parents=True, exist_ok=True)
    shutil.copy2(sb.path("test/fixtures/raw/S1_R1.fastq.gz"), custom / "S1_R1.fastq.gz")
    shutil.copy2(sb.path("test/fixtures/raw/S1_R2.fastq.gz"), custom / "S1_R2.fastq.gz")
    res, calls = sb.run("raw_reads_dir=custom_reads", target="adapter_removal_cohort_S1",
                        label="custom raw_reads_dir")
    if res.returncode == 0:
        ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes()
           == (custom / "S1_R1.fastq.gz").read_bytes(),
           "raw_reads_dir config not used for input staging")

    # Fastp mode with stale convert/lane intermediates.
    sb.clean()
    for rel in stale_paths[:4]:
        p = sb.path(rel)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_INPUT\n")
    res, calls = sb.run("complexity_filter_poly_g=true", "colour_chemistry=2",
                        label="fastp with stale intermediates")
    if res.returncode == 0:
        fp = calls_of(calls, "fastp")
        ok(len(fp) == 1 and "results/read_input/S1_R1.fastq.gz" in " ".join(fp[0]["args"]),
           f"fastp must consume canonical read_input, got {flattened(fp)}")
        ar = calls_of(calls, "AdapterRemoval")
        ok(ar and "results/pre_ar_reads/S1_R1.fastq.gz" in " ".join(ar[0]["args"]),
           "AdapterRemoval must consume pre_ar_reads staged from fastp")
        combined = read_text_any(sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz"))
        ok("FASTP" in combined and "STALE" not in combined,
           "fastp output must reach AdapterRemoval and stale inputs must not leak")
        ok(read_text_any(sb.path("results/pre_ar_reads/S1_R1.fastq.gz")).startswith("FASTP"),
           "pre_ar_reads_fastp content wrong")
        ok(not sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz").exists(),
           "fastp mode must not write the fastp-off AdapterRemoval output")

    # run_lanemerge executed: merged bytes = concatenated lanes; staged on.
    sb.clean()
    res, calls = sb.run("run_lanemerge=true", label="lanemerge executed")
    if res.returncode == 0:
        l1 = sb.path("test/fixtures/raw/S1_L1_R1.fastq.gz")
        l2 = sb.path("test/fixtures/raw/S1_L2_R1.fastq.gz")
        merged = sb.path("results/lanemerging/S1_R1_lanemerged.fq.gz")
        ok(merged.exists() and merged.read_bytes() == l1.read_bytes() + l2.read_bytes(),
           "lanemerge R1 must concatenate lane1+lane2 bytes")
        ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes() == merged.read_bytes(),
           "read_input must be staged from lanemerged pair")
        ar = calls_of(calls, "AdapterRemoval")
        ok(ar and "results/pre_ar_reads/S1_R1.fastq.gz" in " ".join(ar[0]["args"]),
           "lanemerge mode must feed pre_ar_reads to AdapterRemoval")
        ok(not any("S1_L1_R1" in " ".join(c["args"]) for c in calls_of(calls, "AdapterRemoval")),
           "AdapterRemoval must not read per-lane files directly")

    # BAM pass-through executed.
    sb.clean()
    res, calls = sb.run("bam_input=true", "input_bam=test/fixtures/bam/S1.bam",
                        label="bam pass-through executed")
    if res.returncode == 0:
        ok(sb.path("results/mapping/bwa/S1_PE.mapped.bam").read_bytes()
           == sb.path("test/fixtures/bam/S1.bam").read_bytes(),
           "indexinputbam must copy the input BAM to canonical path")
        ok(not calls_of(calls, "AdapterRemoval") and not calls_of(calls, "fastqc"),
           "pure BAM input must skip FASTQ preprocessing")
        ok(any("MarkDuplicates" in c["args"] and "S1_PE.mapped.bam" in " ".join(c["args"])
               for c in calls_of(calls, "picard")),
           "BAM pass-through must feed canonical mapped BAM to MarkDuplicates")
        ok(sb.path("results/damageprofiler/S1_rmdup/dmgprof.json").exists()
           and sb.path("results/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
           "BAM pass-through downstream QC outputs missing")

    # BAM convert executed.
    sb.clean()
    res, calls = sb.run("bam_input=true", "run_convertinputbam=true",
                        "input_bam=test/fixtures/bam/S1.bam", label="bam convert executed")
    if res.returncode == 0:
        ok(bool(calls_of(calls, "fastqc")), "convert mode must run fastqc on read_input")
        ok(bool(calls_of(calls, "AdapterRemoval")), "convert mode must run AdapterRemoval")
        ok(sb.path("results/read_input/S1_R1.fastq.gz").exists()
           and "FASTQ_CONVERT" in read_text_any(sb.path("results/read_input/S1_R1.fastq.gz")),
           "read_input must be staged from convert_bam")
        combined = read_text_any(sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"))
        ok("FASTQ_CONVERT" in combined, "converted reads must reach AdapterRemoval")
        ar = calls_of(calls, "AdapterRemoval")
        ok(ar and "test/fixtures/raw" not in " ".join(ar[0]["args"]),
           f"convert mode must not read raw fixtures: {flattened(ar)}")


def dedup_preseq_modes(sb):
    print("== executed dedupper / preseq / dedup_all_merged tests ==")
    # dedupper=dedup, dedup_all_merged=false
    sb.clean()
    res, calls = sb.run("dedupper=dedup", label="dedupper=dedup")
    if res.returncode == 0:
        dd = calls_of(calls, "dedup")
        ok(len(dd) == 1 and "-m" not in dd[0]["args"],
           f"dedup must omit -m when dedup_all_merged=false: {flattened(dd)}")
        ok(not any("MarkDuplicates" in c["args"] for c in calls_of(calls, "picard")),
           "dedupper=dedup must not call MarkDuplicates")
        pr = calls_of(calls, "preseq")
        ok(len(pr) == 1 and pr[0]["args"][0] == "c_curve"
           and "-H" in pr[0]["args"] and "-B" not in pr[0]["args"],
           f"preseq_dedup must use -H in c_curve mode: {flattened(pr)}")
        ok("results/deduplication/S1/S1.hist" in " ".join(pr[0]["args"]),
           "preseq_dedup must consume the DeDup .hist input")
        ok(sb.path("results/preseq/S1_PE.mapped.preseq").exists(), "preseq output missing")

    # dedup_all_merged=true passes -m
    sb.clean()
    res, calls = sb.run("dedupper=dedup", "dedup_all_merged=true",
                        target="preseq_dedup_cohort_S1", label="dedup_all_merged")
    if res.returncode == 0:
        dd = calls_of(calls, "dedup")
        ok(len(dd) == 1 and "-m" in dd[0]["args"],
           f"dedup must pass -m when dedup_all_merged=true: {flattened(dd)}")

    # preseq lc_extrap parameters (markduplicates -B)
    sb.clean()
    res, calls = sb.run("preseq_mode=lc_extrap", label="preseq lc_extrap")
    if res.returncode == 0:
        pr = calls_of(calls, "preseq")
        ok(len(pr) == 1 and pr[0]["args"][0] == "lc_extrap", f"preseq mode wrong: {flattened(pr)}")
        args = pr[0]["args"] if pr else []

        def val(flag):
            return args[args.index(flag) + 1] if flag in args else None

        ok(val("-s") == "1000", f"preseq -s wrong: {val('-s')}")
        ok(val("-n") == "100", f"preseq -n wrong: {val('-n')}")
        ok(val("-e") == "10000000000", f"preseq -e wrong: {val('-e')}")
        ok(val("-cval") == "0.95", f"preseq -cval wrong: {val('-cval')}")
        ok(val("-x") == "100", f"preseq -x wrong: {val('-x')}")
        ok("-B" in args and "-H" not in args, "preseq markduplicates must use -B")
        ok("results/mapping/bwa/S1_PE.mapped.bam" in " ".join(args), "preseq input wrong")

    # preseq lc_extrap + dedupper=dedup uses -H
    sb.clean()
    res, calls = sb.run("preseq_mode=lc_extrap", "dedupper=dedup",
                        target="preseq_dedup_cohort_S1", label="preseq lc_extrap dedup")
    if res.returncode == 0:
        pr = calls_of(calls, "preseq")
        ok(len(pr) == 1 and pr[0]["args"][0] == "lc_extrap"
           and "-H" in pr[0]["args"] and "-B" not in pr[0]["args"],
           f"preseq lc_extrap dedup flags wrong: {flattened(pr)}")
        ok("results/deduplication/S1/S1.hist" in " ".join(pr[0]["args"]),
           "preseq lc_extrap dedup input wrong")

    # invalid preseq_mode fails fast
    sb.clean()
    res, _ = sb.run("preseq_mode=bogus", expect=1, target="preseq_cohort_S1",
                    label="invalid preseq_mode")
    ok("unsupported preseq_mode 'bogus'" in res.stdout,
       "invalid preseq_mode must fail fast with explicit message")


def guards_and_filter(sb):
    print("== executed config guards + samtools_filter branch ==")
    sb.clean()
    res, _ = sb.run("single_end=true", expect=1, label="single_end guard")
    ok("single_end=true is not supported" in res.stdout,
       "single_end guard must fail fast")

    for route, ov in (
        ("bam pass-through", ["bam_input=true", "input_bam=test/fixtures/bam/S1.bam"]),
        ("bam convert", ["bam_input=true", "run_convertinputbam=true",
                         "input_bam=test/fixtures/bam/S1.bam"]),
    ):
        sb.clean()
        res, _ = sb.run("single_end=true", *ov, expect=1,
                        label=f"single_end guard {route}")
        ok("single_end=true is not supported" in res.stdout,
           f"single_end guard missing on {route} route")

    sb.clean()
    res, calls = sb.run("large_ref=true", label="large_ref indexing")
    if res.returncode == 0:
        idx = [c for c in calls_of(calls, "samtools")
               if c["args"] and c["args"][0] == "index"]
        ok(any("-c" in c["args"] and "S1_PE.mapped.bam" in " ".join(c["args"])
               for c in idx),
           f"large_ref=true must pass samtools index -c for mapped BAM: {flattened(idx)}")
        ok(any("-c" in c["args"] and "S1_rmdup.bam" in " ".join(c["args"])
               for c in idx),
           f"large_ref=true must pass samtools index -c for rmdup BAM: {flattened(idx)}")
        ok(sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists()
           and sb.path("results/deduplication/S1/S1_rmdup.bam.bai").exists(),
           "large_ref indexed .bai outputs missing")

    sb.clean()
    res, calls = sb.run("run_bam_filtering=true", "bam_unmapped_type=fastq",
                        target="samtools_filter_cohort_S1", label="filter fastq")
    if res.returncode == 0:
        ok(sb.path("results/samtools/filter/S1.filtered.bam").exists()
           and sb.path("results/samtools/filter/S1.unmapped.fastq.gz").exists(),
           "filter fastq outputs missing")
        ok(has_call(calls, "samtools", "view", "-f4", "S1_PE.mapped.bam"),
           "fastq branch must extract unmapped reads with -f4")
        ok(has_call(calls, "samtools", "view", "-F4", "S1_PE.mapped.bam"),
           "fastq branch must write filtered bam with -F4")
        ok(has_call(calls, "samtools", "fastq", "-tN"), "fastq branch must call samtools fastq -tN")
        ok(bool(calls_of(calls, "pigz")), "fastq branch must pigz unmapped reads")
        ok(not sb.path("results/samtools/filter/S1.unmapped.bam").exists(),
           "temporary unmapped bam must be removed")

    sb.clean()
    res, calls = sb.run("run_bam_filtering=true", "bam_unmapped_type=discard",
                        target="samtools_filter_cohort_S1", label="filter discard")
    if res.returncode == 0:
        ok(sb.path("results/samtools/filter/S1.filtered.bam").exists(),
           "filter discard filtered bam missing")
        unm = sb.path("results/samtools/filter/S1.unmapped.fastq.gz")
        ok(unm.exists() and unm.stat().st_size == 0,
           "discard branch must write an empty unmapped placeholder")
        root_pigz = [c for c in calls_of(calls, "pigz") if c.get("cwd") == str(sb.wd)]
        ok(not root_pigz, f"discard branch must not call pigz: {root_pigz}")

    sb.clean()
    for rel in ("results/samtools/filter/S1.filtered.bam",
                "results/samtools/filter/S1.filtered.bam.bai",
                "results/samtools/filter/S1.unmapped.fastq.gz"):
        p = sb.path(rel)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_FILTER\n")
    res, _ = sb.run("run_bam_filtering=true", "bam_unmapped_type=bogus",
                    target="samtools_filter_cohort_S1", expect=1,
                    label="filter invalid type")
    ok("unsupported bam_unmapped_type 'bogus'" in res.stdout,
       "invalid bam_unmapped_type must fail fast")
    ok(not sb.path("results/samtools/filter/S1.filtered.bam").exists(),
       "stale filtered bam must be removed before filtering")


def config_value_guards(sb):
    print("== executed genotyping_source + pileupcaller knob guards ==")
    for tool, rule, extra in [
        ("pileupcaller", "genotyping_pileupcaller",
         ["pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp"]),
        ("ug", "genotyping_ug_cohort_S1", []),
        ("hc", "genotyping_hc_cohort_S1", []),
        ("freebayes", "genotyping_freebayes_cohort_S1", []),
        ("angsd", "genotyping_angsd_cohort_S1", []),
        ("ug", "picard_addorreplacereadgroups_cohort_S1",
         ["run_multivcfanalyzer=true"]),
    ]:
        sb.clean()
        res, _ = sb.run("run_genotyping=true", f"genotyping_tool={tool}",
                        "genotyping_source=trimmed", *extra, expect=1,
                        target=rule, label=f"genotyping_source guard {tool}")
        ok("Cannot run genotyping with 'trimmed' source without running BAM trimming" in res.stdout
           and "--run_trim_bam" in res.stdout,
           f"{tool}: trimmed-source-without-run_trim_bam upstream guard message missing")
    # Invalid source values fail fast (upstream invalid-parameter guard).
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=freebayes",
                    "genotyping_source=bogus", expect=1,
                    target="genotyping_input_invalid_cohort_S1",
                    label="genotyping_source invalid value")
    ok("unsupported genotyping_source 'bogus'" in res.stdout,
       "invalid genotyping_source must fail with the explicit supported-values message")
    # Each dependent source without its producer fails fast.
    for source, need, tool_args in [
        ("pmd", "without running pmdtools", ["run_pmdtools=false"]),
        ("rescaled", "without running damage rescaling",
         ["run_mapdamage_rescaling=false"]),
    ]:
        sb.clean()
        res, _ = sb.run("run_genotyping=true", "genotyping_tool=freebayes",
                        f"genotyping_source={source}", *tool_args, expect=1,
                        target="genotyping_input_invalid_cohort_S1",
                        label=f"genotyping_source {source} missing producer")
        ok(need in res.stdout,
           f"{source}: missing-producer guard message missing: {res.stdout[-500:]}")

    # pileupcaller happy path + method/transition flags.
    for method, trans, expect_flags in [
        ("randomHaploid", "AllSites", ["--randomHaploid"]),
        ("randomDiploid", "SkipTransitions", ["--randomDiploid", "--skipTransitions"]),
        ("majorityCall", "TransitionsMissing", ["--majorityCall", "--transitionsMissing"]),
    ]:
        sb.clean()
        res, calls = sb.run("run_genotyping=true", "genotyping_tool=pileupcaller",
                            "pileupcaller_bedfile=pileup.bed",
                            "pileupcaller_snpfile=pileup.snp",
                            f"pileupcaller_method={method}",
                            f"pileupcaller_transitions_mode={trans}",
                            label=f"pileupcaller {method}/{trans}")
        if res.returncode != 0:
            continue
        pc = calls_of(calls, "pileupCaller")
        ok(len(pc) == 1, f"pileupcaller {method}/{trans}: call count {len(pc)}")
        args = pc[0]["args"] if pc else []
        for flag in expect_flags:
            ok(flag in args, f"pileupcaller {method}/{trans}: missing {flag}: {args}")
        if trans == "AllSites":
            ok("--skipTransitions" not in args and "--transitionsMissing" not in args,
               f"AllSites must not pass transition flags: {args}")
        for ext in ("snp", "geno", "ind"):
            ok(sb.path(f"results/genotyping/pileupcaller.double.{ext}").exists(),
               f"pileupcaller output {ext} missing")
        ok(has_call(calls, "samtools", "mpileup", "-l", "pileup.bed", "-f"),
           "pileupcaller mpileup must pass bed and fasta")
        ok(any("-f" in pc[0]["args"] and "pileup.snp" in " ".join(pc[0]["args"])
               for _ in [0]) if pc else False,
           "pileupCaller must receive the SNP file with -f")
        mp = [c for c in calls_of(calls, "samtools")
              if c["args"] and c["args"][0] == "mpileup"]
        pos = mpileup_positional(mp[0]["args"]) if mp else []
        ok(len(mp) == 1
           and pos == [str(sb.path("results/genotyping_input/S1.bam").resolve())],
           f"pileupcaller mpileup positional args must be exactly the BAM: {pos}")
        ok(not any("reference.fa" in a for a in pos),
           f"pileupcaller must never pass reference.fa/.fai as BAM positionals: {pos}")
        ok(has_call(calls, "samtools", "quickcheck", "genotyping_input/S1.bam"),
           "pileupcaller must quickcheck BAM inputs before mpileup")
        ok(sb.path("results/genotyping_input/S1.bam.bai").exists(),
           "pileupcaller must have canonical genotyping_input BAM index staged")
        ok(sb.path("results/genotyping/double_eigenstrat_coverage_mqc.json").exists(),
           "parse_snp_cov.py output missing")

    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=pileupcaller",
                    "pileupcaller_bedfile=pileup.bed",
                    "pileupcaller_snpfile=pileup.snp",
                    "pileupcaller_method=bogus", expect=1,
                    label="pileupcaller invalid method")
    ok("unsupported pileupcaller_method 'bogus'" in res.stdout,
       "invalid pileupcaller_method must fail fast")

    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=pileupcaller",
                    "pileupcaller_bedfile=pileup.bed",
                    "pileupcaller_snpfile=pileup.snp",
                    "pileupcaller_transitions_mode=bogus", expect=1,
                    label="pileupcaller invalid transitions")
    ok("unsupported pileupcaller_transitions_mode 'bogus'" in res.stdout,
       "invalid pileupcaller_transitions_mode must fail fast")

    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=pileupcaller", expect=1,
                    label="pileupcaller missing files guard")
    ok("must supply a bed file and a snp file" in res.stdout.lower(),
       "pileupcaller missing bed/snp guard message missing")

    # ANGSD format guard: doGlF 2 writes .beagle.gz, not the declared .glf.gz.
    sb.clean()
    res, _ = sb.run("run_genotyping=true", "genotyping_tool=angsd",
                    "angsd_glformat=2", target="genotyping_angsd_cohort_S1",
                    expect=1, label="angsd unsupported glformat=2")
    ok("unsupported angsd_glformat '2'" in res.stdout
       and ".beagle.gz" in res.stdout
       and "binary/text (1 or 4)" in res.stdout,
       f"angsd_glformat=2 must fail fast with a clear beagle/glf error: {res.stdout[-800:]}")

    # Fail-closed BAM validation: when samtools quickcheck rejects the BAM,
    # the rule must exit 1 and never call mpileup/pileupCaller.
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=pileupcaller",
                        "pileupcaller_bedfile=pileup.bed",
                        "pileupcaller_snpfile=pileup.snp",
                        target="genotyping_pileupcaller", expect=1,
                        env_extra={"STUB_FAIL": "samtools",
                                   "STUB_FAIL_ARGS": "quickcheck"},
                        label="pileupcaller quickcheck failure")
    ok("samtools quickcheck failed" in res.stdout,
       "pileupcaller must fail closed with a clear error when quickcheck rejects a BAM")
    ok(not any(c["tool"] == "samtools" and c["args"] and c["args"][0] == "mpileup"
               for c in calls)
       and not calls_of(calls, "pileupCaller"),
       "pileupcaller must not run mpileup/pileupCaller after quickcheck failure")

    # Direct quickcheck stub contract: valid BAM passes; missing, empty and
    # non-BAM paths fail (mirrors real samtools quickcheck).
    qc_dir = sb.path("stub-quickcheck")
    qc_dir.mkdir(parents=True, exist_ok=True)
    (qc_dir / "good.bam").write_text("FAKE_BAM\n")
    (qc_dir / "empty.bam").write_text("")
    (qc_dir / "notbam.txt").write_text("text\n")
    for fname, want_zero in [("good.bam", True), ("missing.bam", False),
                             ("empty.bam", False), ("notbam.txt", False)]:
        r = subprocess.run(
            [str(sb.stubbin / "samtools"), "quickcheck", "-v", fname],
            cwd=qc_dir, env=sb.env(None, {"STUB_FAIL": "", "STUB_FAIL_ARGS": ""}),
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        ok((r.returncode == 0) == want_zero,
           f"stub samtools quickcheck {fname}: rc={r.returncode} stderr={r.stderr}")


def hostremoval_and_failure(sb):
    print("== executed hostremoval + mapper failure/rerun tests ==")
    sb.clean()
    res, calls = sb.run("hostremoval_input_fastq=true",
                        target="hostremoval_input_fastq_cohort_S1",
                        label="hostremoval")
    if res.returncode == 0:
        fwd = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.fwd.fq.gz")
        rev = sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.rev.fq.gz")
        ok(fwd.exists() and rev.exists()
           and fwd.stat().st_size > 0 and rev.stat().st_size > 0,
           "hostremoval outputs missing/empty")
        fwd_lines = read_lines(fwd)
        rev_lines = read_lines(rev)
        ok(len(fwd_lines) % 4 == 0 and len(fwd_lines) > 0
           and len(rev_lines) == len(fwd_lines),
           "hostremoval outputs must be complete paired FASTQ records")
        ok(not any(l.startswith("@FIXTURE:read0 ") for l in fwd_lines[::4])
           and not any(l.startswith("@FIXTURE:read0 ") for l in rev_lines[::4]),
           "hostremoval default -merged remove mode must drop mapped read0 from both mates")
        ok(any(l.startswith("@FIXTURE:read1 ") for l in fwd_lines[::4])
           and any(l.startswith("@FIXTURE:read1 ") for l in rev_lines[::4]),
           "hostremoval must retain unmapped read1 in both mates")
        ok(fwd.read_bytes() != sb.path("results/read_input/S1_R1.fastq.gz").read_bytes(),
           "hostremoval remove mode must change the output relative to input")

    # mapper failure injection: stale canonical output removed; recovery fresh.
    sb.clean()
    mapped = sb.path("results/mapping/bwa/S1_PE.mapped.bam")
    mapped.parent.mkdir(parents=True, exist_ok=True)
    mapped.write_text("STALE_MAPPED\n")
    sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").write_text("STALE_BAI\n")
    res, _ = sb.run(rerun=True, env_extra={"STUB_FAIL": "bwa", "STUB_FAIL_ARGS": "aln"},
                    expect=1, label="mapper failure")
    ok(not mapped.exists(), "stale canonical mapped BAM must be removed before mapping")
    ok(not sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists(),
       "stale mapped .bai must be removed before mapping")
    res, calls = sb.run(rerun=True, label="mapper recovery")
    if res.returncode == 0:
        ok(mapped.exists() and read_lines(mapped)[0].startswith("SAMSE|"),
           "recovered mapped BAM missing/wrong")
        ok(sb.path("results/mapping/bwa/S1_PE.mapped.bam.bai").exists(),
           "recovered mapped .bai missing")
        ok(sb.path("results/damageprofiler/S1_rmdup/dmgprof.json").exists(),
           "recovered run did not complete downstream damageprofiler")



def genotyping_branches_executed(sb):
    print("== executed genotyping branch paths (UG/MultiVCF/VCF2Genome/ANGSD/HC/FreeBayes/BCFtools) ==")
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=ug",
                        "run_multivcfanalyzer=true", "run_vcf2genome=true",
                        "run_bcftools_stats=true",
                        "bcftools_stats_source=unifiedgenotyper",
                        samples="first:2",
                        label="ug+multivcf+vcf2genome+bcftools")
    if res.returncode == 0:
        for s in ("S1", "S2"):
            vcf = sb.path(f"results/genotyping/{s}.unifiedgenotyper.vcf.gz")
            ok(vcf.exists() and read_text_any(vcf).startswith("VCF|UG"),
               f"UG VCF {s} missing or wrong: {vcf}")
            ok(sb.path(f"results/genotyping/{s}_rg.bam").exists(),
               f"AddOrReplaceReadGroups BAM {s} missing")
            cons = sb.path(f"results/consensus_sequence/{s}.fasta.gz")
            refmod = sb.path(f"results/consensus_sequence/{s}.fasta_refmod.fasta.gz")
            unc = sb.path(f"results/consensus_sequence/{s}.fasta_uncertainty.fasta.gz")
            ok(cons.exists() and "CONSENSUS|VCF|UG" in read_text_any(cons),
               f"vcf2genome consensus {s} missing/wrong")
            ok(refmod.exists() and "REFMOD|VCF|UG" in read_text_any(refmod),
               f"vcf2genome refMod {s} missing/wrong")
            ok(unc.exists() and "UNCERTAIN|VCF|UG" in read_text_any(unc),
               f"vcf2genome uncertainty {s} missing/wrong")
            stats = sb.path(f"results/bcftools/stats/{s}.vcf.stats")
            ok(stats.exists() and stats.read_text().startswith("BCFTOOLS|"),
               f"bcftools stats {s} missing/wrong")
        mv = calls_of(calls, "multivcfanalyzer")
        ok(len(mv) == 1 and mv[0]["cwd"].endswith("results/multivcfanalyzer"),
           f"multivcfanalyzer must run in results/multivcfanalyzer: {mv}")
        margs = mv[0]["args"] if mv else []
        ok(
            all(x in margs for x in ("NA", "F", "30", "5", "0.9"))
            and margs.count("NA") >= 3 and "0.9" in margs,
            f"multivcfanalyzer upstream defaults must pass NA placeholders/F/30/5/0.9: {margs}",
        )
        mtab = sb.path("results/multivcfanalyzer/snpTable.tsv.gz")
        ok(mtab.exists(), "multivcfanalyzer snpTable.tsv.gz missing")
        if mtab.exists():
            txt = read_text_any(mtab)
            ok("S1.unifiedgenotyper.vcf=VCF|UG" in txt
               and "S2.unifiedgenotyper.vcf=VCF|UG" in txt,
               "multivcfanalyzer must consume both decompressed VCFs in its workdir")
        ok(not list(sb.path("results/multivcfanalyzer").glob("*.vcf")),
           "multivcfanalyzer temp *.vcf copies must be cleaned")
        v2g = calls_of(calls, "vcf2genome")
        ok(len(v2g) == 2
           and all(c["cwd"].endswith("results/consensus_sequence") for c in v2g),
           f"vcf2genome must run per sample in consensus_sequence: {v2g}")
        ok(
            v2g and "-minfreq" in v2g[0]["args"]
            and v2g[0]["args"][v2g[0]["args"].index("-minfreq") + 1] == "0.8"
            and "-minc" in v2g[0]["args"]
            and v2g[0]["args"][v2g[0]["args"].index("-minc") + 1] == "5"
            and "-minq" in v2g[0]["args"]
            and v2g[0]["args"][v2g[0]["args"].index("-minq") + 1] == "30",
            f"vcf2genome upstream defaults minc/minq/minfreq wrong: {v2g[0]['args'] if v2g else []}",
        )
        pf = [c for c in calls_of(calls, "picard")
              if "AddOrReplaceReadGroups" in c["args"]]
        ok(len(pf) == 2, f"picard AddOrReplaceReadGroups call count {len(pf)}")
        for s in ("S1", "S2"):
            ok(sb.path(f"results/genotyping_input/{s}.bam.bai").exists(),
               f"picard AddOrReplaceReadGroups {s}: canonical genotyping BAI missing")
        g3 = calls_of(calls, "gatk3")
        for s in ("S1", "S2"):
            ok(any(f"{s}_rg.bam" in " ".join(c["args"]) for c in g3),
               f"genotyping_ug_rg must feed {s}_rg.bam into gatk3")
            ok(not any(f"{s}_rmdup.bam" in " ".join(c["args"]) for c in g3),
               f"genotyping_ug_rg must never pass {s}_rmdup.bam to any gatk3 pass")

    # genotyping_angsd output path (declared parent vs workdir)
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=angsd",
                        target="genotyping_angsd_cohort_S1", label="angsd branch")
    if res.returncode == 0:
        arg = sb.path("results/genotyping/S1.angsd.arg")
        atxt = arg.read_text() if arg.exists() else ""
        ok(arg.exists() and "ANGSD_ARG" in atxt
           and "filelist=" in atxt and "eager-angsd-S1." in atxt
           and "S1.bam.filelist" in atxt and "genotyping_input/S1.bam" in atxt,
           "angsd declared output results/genotyping/S1.angsd.arg missing/wrong")
        ok(not sb.path("results/genotyping/angsd/S1.angsd.arg").exists(),
           "angsd output must not land in results/genotyping/angsd/")
        glf = sb.path("results/genotyping/S1.angsd.glf.gz")
        ok(glf.exists() and "ANGSD_GLF|S1.angsd" in read_text_any(glf),
           "angsd declared output results/genotyping/S1.angsd.glf.gz missing/wrong")
        ok(not sb.path("results/genotyping/S1.bam.filelist").exists()
           and not sb.path("results/genotyping/bam.filelist").exists(),
           "angsd must not leave an undeclared/shared filelist in results/genotyping")
        ok(sb.path("results/genotyping_input/S1.bam.bai").exists(),
           "angsd branching must use canonical genotyping_input BAM index")
        ak = calls_of(calls, "angsd")
        bamarg = ak[0]["args"][ak[0]["args"].index("-bam") + 1] if ak and "-bam" in ak[0]["args"] else ""
        ok(len(ak) == 1 and ak[0]["cwd"].endswith("results/genotyping")
           and "eager-angsd-S1." in bamarg and bamarg.endswith("S1.bam.filelist"),
           f"angsd must run in results/genotyping with per-sample scratch filelist: {ak}")
        aargs = ak[0]["args"] if ak else []
        ok(
            "-GL" in aargs and aargs[aargs.index("-GL") + 1] == "1"
            and "-doGlF" in aargs and aargs[aargs.index("-doGlF") + 1] == "1",
            f"angsd defaults must translate samtools/binary to -GL 1 -doGlF 1: {aargs}",
        )

    # multi-sample ANGSD: per-sample filelists isolated under parallel execution
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=angsd",
                        samples="first:2", jobs=2, label="angsd multisample")
    if res.returncode == 0:
        for s in ("S1", "S2"):
            arg = sb.path(f"results/genotyping/{s}.angsd.arg")
            atxt = arg.read_text() if arg.exists() else ""
            ok(arg.exists() and f"eager-angsd-{s}." in atxt
               and f"{s}.bam.filelist" in atxt and f"genotyping_input/{s}.bam" in atxt,
               f"angsd multisample {s}: arg missing/wrong")
            glf = sb.path(f"results/genotyping/{s}.angsd.glf.gz")
            ok(glf.exists() and f"ANGSD_GLF|{s}.angsd" in read_text_any(glf),
               f"angsd multisample {s}: glf output missing/wrong")
        ok(not list(sb.path("results/genotyping").glob("*.bam.filelist"))
           and not sb.path("results/genotyping/bam.filelist").exists(),
           "angsd multisample must not leave undeclared/shared filelists")
        ak = calls_of(calls, "angsd")
        bamargs = {a["args"][a["args"].index("-bam") + 1] for a in ak
                   if "-bam" in a["args"]}
        ok(len(ak) == 2 and len(bamargs) == 2
           and all(any(f"eager-angsd-{s}." in b and b.endswith(f"{s}.bam.filelist")
                       for b in bamargs) for s in ("S1", "S2")),
           f"angsd multisample must pass distinct per-sample scratch -bam filelists: {flattened(ak)}")

    # genotyping_hc output path/content
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=hc",
                        target="genotyping_hc_cohort_S1", label="hc branch")
    if res.returncode == 0:
        vcf = sb.path("results/genotyping/S1.haplotypecaller.vcf.gz")
        ok(vcf.exists() and read_text_any(vcf).startswith("VCF|HC"),
           "genotyping_hc VCF missing/wrong")
        ok(any("HaplotypeCaller" in c["args"] for c in calls_of(calls, "gatk")),
           "gatk HaplotypeCaller not invoked")
        hc_args = next((c["args"] for c in calls_of(calls, "gatk")
                        if "HaplotypeCaller" in c["args"]), [])
        ok(
            "--emit-ref-confidence" in hc_args
            and hc_args[hc_args.index("--emit-ref-confidence") + 1] == "GVCF",
            f"genotyping_hc upstream default must pass --emit-ref-confidence GVCF: {hc_args}",
        )
        ok(bool(calls_of(calls, "bgzip")), "bgzip not invoked by genotyping_hc")
        ok(sb.path("results/genotyping_input/S1.bam.bai").exists(),
           "genotyping_hc must use canonical genotyping_input BAM index")

    # genotyping_freebayes output path/content
    sb.clean()
    res, calls = sb.run("run_genotyping=true", "genotyping_tool=freebayes",
                        target="genotyping_freebayes_cohort_S1", label="freebayes branch")
    if res.returncode == 0:
        vcf = sb.path("results/genotyping/S1.freebayes.vcf.gz")
        ok(vcf.exists() and read_text_any(vcf).startswith("VCF|FREEBAYES"),
           "genotyping_freebayes VCF missing/wrong")
        ok(len(calls_of(calls, "freebayes")) == 1, "freebayes call count wrong")
        fb_args = calls_of(calls, "freebayes")[0]["args"] if calls_of(calls, "freebayes") else []
        ok(
            "-p" in fb_args and fb_args[fb_args.index("-p") + 1] == "2"
            and "-C" in fb_args and fb_args[fb_args.index("-C") + 1] == "1"
            and "-g" not in fb_args,
            f"genotyping_freebayes upstream defaults must be p=2 C=1 g=0: {fb_args}",
        )
        ok(sb.path("results/genotyping_input/S1.bam.bai").exists(),
           "genotyping_freebayes must use canonical genotyping_input BAM index")


def post_ar_and_filter_executed(sb):
    print("== executed post-AR trimming, unzip reference, filter flagstat tests ==")
    # post_ar collapsed branch
    sb.clean()
    res, calls = sb.run("run_post_ar_trimming=true",
                        target="post_ar_fastq_trimming_cohort_S1",
                        label="post_ar collapsed")
    if res.returncode == 0:
        fp = calls_of(calls, "fastp")
        ok(len(fp) == 1, "post_ar collapsed: fastp call count wrong")
        args = fp[0]["args"] if fp else []
        ok("--in1" in args and "--in2" not in args,
           f"post_ar collapsed: expected single --in1, args={args}")
        ok("--trim_front1" in args and args[args.index("--trim_front1") + 1] == "7"
           and "--trim_tail1" in args and args[args.index("--trim_tail1") + 1] == "7",
           f"post_ar collapsed defaults must trim 7/7: {args}")
        ok(args[args.index("--in1") + 1].endswith("pe.combined.fq.gz"),
           "post_ar collapsed: wrong input")
        ok(sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz").exists(),
           "post_ar collapsed output missing")

    # post_ar PE branch when skip_adapterremoval
    sb.clean()
    res, calls = sb.run("run_post_ar_trimming=true", "skip_adapterremoval=true",
                        "post_ar_trim_front=2", "post_ar_trim_tail=3",
                        "post_ar_trim_front2=4", "post_ar_trim_tail2=5",
                        target="post_ar_fastq_trimming_noar_cohort_S1",
                        label="post_ar noar")
    if res.returncode == 0:
        fp = calls_of(calls, "fastp")
        ok(len(fp) == 1, "post_ar noar: fastp call count wrong")
        args = fp[0]["args"] if fp else []
        ok("--in1" in args and "--in2" in args,
           f"post_ar noar: expected paired inputs, args={args}")
        for flag, val in (("--trim_front1", "2"), ("--trim_tail1", "3"),
                          ("--trim_front2", "4"), ("--trim_tail2", "5")):
            ok(flag in args and args[args.index(flag) + 1] == val,
               f"post_ar noar: {flag} wrong: {args}")
        ok(args[args.index("--in1") + 1].endswith("pre_ar_reads/S1_R1.fastq.gz"),
           f"post_ar noar: wrong in1 {args}")
        ok(sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz").exists()
           and sb.path("results/post_ar_fastq_trimmed/S1_L0_R2_postartrimmed.fq.gz").exists(),
           "post_ar noar outputs missing")
        ok(not calls_of(calls, "AdapterRemoval"),
           "post_ar noar: AdapterRemoval must not run")

    # full collapsed post-AR wiring: post_ar -> mapping_reads_postar -> bwa/fastqc
    sb.clean()
    res, calls = sb.run("run_post_ar_trimming=true", label="post_ar collapsed wiring")
    if res.returncode == 0:
        fp = calls_of(calls, "fastp")
        ok(len(fp) == 1, f"post_ar collapsed wiring: fastp call count {len(fp)}")
        pargs = fp[0]["args"] if fp else []
        ok("--in1" in pargs and "--in2" not in pargs
           and "results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"
               in pargs[pargs.index("--in1") + 1],
           f"post_ar collapsed wiring: wrong fastp input {pargs}")
        po = sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz")
        ok(po.exists() and read_text_any(po).startswith("FASTP"),
           "post_ar collapsed output missing/not gzip FASTP")
        ok(sb.path("results/mapping_reads/S1_R1.fastq.gz").read_bytes() == po.read_bytes(),
           "post_ar collapsed output must feed mapping_reads R1")
        ok(sb.path("results/mapping_reads/S1_R2.fastq.gz").stat().st_size == 0,
           "post_ar collapsed mapping_reads R2 placeholder must be empty")
        alns = [c for c in calls_of(calls, "bwa") if c["args"][0] in ("aln", "samse")]
        ok(any(c["args"][0] == "aln"
               and "results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"])
               for c in alns),
           f"post_ar collapsed mapping must consume mapping_reads: {flattened(alns)}")
        ok(any(c["args"][0] == "samse" for c in alns),
           "post_ar collapsed mapping should use collapsed samse branch")
        fqcs = calls_of(calls, "fastqc")
        ok(any("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz"
               in " ".join(c["args"]) for c in fqcs),
           f"fastqc_after_clipping must consume post-AR output: {flattened(fqcs)}")
        ok(sb.path("results/fastqc/after_clipping/zips/S1_L0_R1_postartrimmed_fastqc.zip").exists()
           and sb.path("results/fastqc/after_clipping/S1_L0_R1_postartrimmed_fastqc.html").exists(),
           "fastqc_after_clipping post-AR output missing")
        ok(not sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip").exists(),
           "post-AR mode must not write the pre-postAR FastQC output")

    # full noar post-AR wiring: post_ar_noar -> mapping_reads_postar_noar -> paired bwa
    sb.clean()
    res, calls = sb.run("run_post_ar_trimming=true", "skip_adapterremoval=true",
                        label="post_ar noar wiring")
    if res.returncode == 0:
        fp = calls_of(calls, "fastp")
        ok(len(fp) == 1, f"post_ar noar wiring: fastp call count {len(fp)}")
        pargs = fp[0]["args"] if fp else []
        ok("--in1" in pargs and "--in2" in pargs,
           f"post_ar noar wiring: expected paired fastp inputs {pargs}")
        ok("results/pre_ar_reads/S1_R1.fastq.gz" in " ".join(pargs)
           and "results/pre_ar_reads/S1_R2.fastq.gz" in " ".join(pargs),
           f"post_ar noar wiring: wrong fastp inputs {pargs}")
        p1 = sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz")
        p2 = sb.path("results/post_ar_fastq_trimmed/S1_L0_R2_postartrimmed.fq.gz")
        ok(p1.exists() and read_text_any(p1).startswith("FASTP")
           and p2.exists() and read_text_any(p2).startswith("FASTP"),
           "post_ar noar R1/R2 outputs missing/not gzip FASTP")
        ok(sb.path("results/mapping_reads/S1_R1.fastq.gz").read_bytes() == p1.read_bytes()
           and sb.path("results/mapping_reads/S1_R2.fastq.gz").read_bytes() == p2.read_bytes(),
           "post_ar noar outputs must feed mapping_reads R1/R2")
        ok(not calls_of(calls, "AdapterRemoval"),
           "post_ar noar wiring: AdapterRemoval must not run")
        bwa_calls = calls_of(calls, "bwa")
        ok(any(c["args"][0] == "sampe"
               and "results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"])
               and "results/mapping_reads/S1_R2.fastq.gz" in " ".join(c["args"])
               for c in bwa_calls),
           "post_ar noar mapping must use paired mapping_reads via bwa sampe")
        ok(not any("results/mapping_reads/S1_R1.fastq.gz" in " ".join(c["args"])
                   for c in calls_of(calls, "fastqc")),
           "fastqc_after_clipping must stay off when skip_adapterremoval=true")
        ok(not sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip").exists()
           and not sb.path("results/fastqc/after_clipping/zips/S1_L0_R1_postartrimmed_fastqc.zip").exists(),
           "fastqc_after_clipping output must not exist in skip_adapterremoval post-AR mode")

    # unzip_reference executed with a real gzip-compressed reference
    sb.clean()
    plain = sb.path("test/fixtures/reference/genome.fa").read_bytes()
    gzpath = sb.path("test/fixtures/reference/genome.fa.gz")
    gzpath.write_bytes(gzip.compress(plain))
    res, calls = sb.run("unzip_reference=true", "fasta=test/fixtures/reference/genome.fa.gz",
                        target="damageprofiler_cohort_S1", label="unzip_reference")
    if res.returncode == 0:
        ref = sb.path("results/reference_genome/fasta_index/reference.fa")
        ok(ref.exists() and ref.read_bytes() == plain,
           "unzip_reference must write the decompressed canonical reference")
        ok(sb.path("results/reference_genome/fasta_index/reference.fa.fai").exists(),
           "unzip_reference .fai missing")
        ok(has_call(calls, "bwa", "index", "reference.fa"),
           "make_bwa_index must consume canonical reference.fa")
        ok(sb.path("results/damageprofiler/S1_rmdup/dmgprof.json").exists(),
           "unzip_reference downstream damageprofiler missing")

    # samtools_filter + flagstat_after_filter executed
    # BAM pass-through + targeted genotyping must schedule the reference
    sb.clean()
    res, calls = sb.run("bam_input=true", "input_bam=test/fixtures/bam/S1.bam",
                        "run_genotyping=true", "genotyping_tool=freebayes",
                        target="genotyping_freebayes_cohort_S1",
                        label="freebayes reference dependency in bam mode")
    if res.returncode == 0:
        ok(has_call(calls, "samtools", "faidx", "reference.fa"),
           "freebayes in BAM pass-through mode must schedule make_fasta_index")
        fb = calls_of(calls, "freebayes")
        ok(len(fb) == 1 and "-f" in fb[0]["args"]
           and "reference.fa" in " ".join(fb[0]["args"]),
           f"freebayes must pass/reference the FASTA: {flattened(fb)}")
        ok(sb.path("results/genotyping/S1.freebayes.vcf.gz").exists(),
           "freebayes VCF output missing in BAM mode")

    sb.clean()
    res, calls = sb.run("bam_input=true", "input_bam=test/fixtures/bam/S1.bam",
                        "run_genotyping=true", "genotyping_tool=pileupcaller",
                        "pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp",
                        target="genotyping_pileupcaller",
                        label="pileupcaller reference dependency in bam mode")
    if res.returncode == 0:
        ok(has_call(calls, "samtools", "faidx", "reference.fa"),
           "pileupcaller in BAM pass-through mode must schedule make_fasta_index")
        mp = [c for c in calls_of(calls, "samtools")
              if c["args"] and c["args"][0] == "mpileup"]
        pos = mpileup_positional(mp[0]["args"]) if mp else []
        ok(mp and "reference.fa" in " ".join(mp[0]["args"]),
           f"pileupcaller mpileup must use the reference: {flattened(mp)}")
        ok(pos == [str(sb.path("results/genotyping_input/S1.bam").resolve())],
           f"pileupcaller BAM-mode positionals must be exactly the BAM: {pos}")
        ok(not any("reference.fa" in a for a in pos),
           f"pileupcaller BAM mode must never pass reference files as BAMs: {pos}")
        ok(has_call(calls, "samtools", "quickcheck", "genotyping_input/S1.bam"),
           "pileupcaller BAM mode must quickcheck the BAM")
        ok(bool(calls_of(calls, "pileupCaller")), "pileupCaller not called in BAM mode")

    # Stub-level samtools mpileup contract: reference positionals rejected,
    # BAM-only positionals accepted (mirrors real samtools 1.12).
    mp_dir = sb.path("stub-mpileup-check")
    mp_dir.mkdir(parents=True, exist_ok=True)
    (mp_dir / "reference.fa").write_text(">chr1\nACGT\n")
    (mp_dir / "reference.fa.fai").write_text("chr1\t4\t6\t4\t5\n")
    (mp_dir / "S1.bam").write_text("FAKE_BAM\n")
    bad_mp = subprocess.run(
        [str(sb.stubbin / "samtools"), "mpileup", "-B", "--ignore-RG", "-q", "30", "-Q", "30",
         "-f", "reference.fa", "reference.fa", "reference.fa.fai", "S1.bam"],
        cwd=mp_dir, env=sb.env(None), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    ok(bad_mp.returncode != 0,
       "samtools mpileup stub must reject reference.fa/.fai as positional inputs")
    (mp_dir / "S1.bam.bai").write_text("FAKE_BAI\n")
    good_mp = subprocess.run(
        [str(sb.stubbin / "samtools"), "mpileup", "-B", "--ignore-RG", "-q", "30", "-Q", "30",
         "-f", "reference.fa", "S1.bam"],
        cwd=mp_dir, env=sb.env(None), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    ok(good_mp.returncode == 0 and "bams=S1.bam" in good_mp.stdout,
       f"samtools mpileup stub must accept indexed BAM positional input: {good_mp.stdout} {good_mp.stderr}")
    (mp_dir / "S1.bam.bai").unlink()
    no_bai_mp = subprocess.run(
        [str(sb.stubbin / "samtools"), "mpileup", "-B", "--ignore-RG", "-q", "30", "-Q", "30",
         "-f", "reference.fa", "S1.bam"],
        cwd=mp_dir, env=sb.env(None), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    ok(no_bai_mp.returncode != 0,
       "samtools mpileup stub must reject an unindexed BAM")

    # lanemerge route also fails fast on single_end=true
    sb.clean()
    res, _ = sb.run("run_lanemerge=true", "single_end=true", expect=1,
                    label="lanemerge single_end guard")
    ok("single_end=true is not supported" in res.stdout,
       "single_end guard missing on lanemerge route")

    sb.clean()
    res, calls = sb.run("run_bam_filtering=true", "bam_unmapped_type=discard",
                        target="samtools_flagstat_after_filter_cohort_S1",
                        label="filter flagstat after")
    if res.returncode == 0:
        ok(has_call(calls, "samtools", "flagstat",
                    "results/samtools/filter/S1.filtered.bam"),
           "flagstat_after_filter must consume filtered BAM")
        ok(sb.path("results/samtools/filtered_stats/S1_postfilterflagstat.stats").exists(),
           "postfilter flagstat output missing")

    # run_bam_filtering=true routes filtered BAM into MarkDuplicates and preseq
    sb.clean()
    res, calls = sb.run("run_bam_filtering=true", "bam_unmapped_type=discard",
                        label="filter downstream routing")
    if res.returncode == 0:
        md = [c for c in calls_of(calls, "picard") if "MarkDuplicates" in c["args"]]
        ok(md and "results/samtools/filter/S1.filtered.bam" in " ".join(md[0]["args"]),
           f"filtered BAM must feed MarkDuplicates: {flattened(md)}")
        pr = calls_of(calls, "preseq")
        ok(len(pr) == 1 and "results/samtools/filter/S1.filtered.bam" in " ".join(pr[0]["args"]),
           f"filtered BAM must feed preseq: {flattened(pr)}")
        ok(not any("results/mapping/bwa/S1_PE.mapped.bam" in " ".join(c["args"])
                   for c in md + pr),
           "run_bam_filtering=true must not feed unfiltered mapped BAM downstream")
        ok(sb.path("results/deduplication/S1/S1_rmdup.bam").exists()
           and sb.path("results/damageprofiler/S1_rmdup/dmgprof.json").exists(),
           "filtered downstream outputs missing")

    # run_bam_filtering + skip_deduplication passes the filtered BAM through
    sb.clean()
    res, calls = sb.run("run_bam_filtering=true", "bam_unmapped_type=fastq",
                        "skip_deduplication=true",
                        label="filter+skip_dedup routing")
    if res.returncode == 0:
        fb = sb.path("results/samtools/filter/S1.filtered.bam")
        rb = sb.path("results/deduplication/S1/S1_rmdup.bam")
        ok(fb.exists() and rb.exists() and fb.read_bytes() == rb.read_bytes(),
           "filtered+skip_dedup passthrough must copy the filtered BAM")
        pr = calls_of(calls, "preseq")
        ok(len(pr) == 1 and "results/samtools/filter/S1.filtered.bam" in " ".join(pr[0]["args"]),
           f"preseq in filter+skip_dedup must consume filtered BAM: {flattened(pr)}")

    # hostremoval with lanemerge uses the staged merged read pair
    sb.clean()
    res, calls = sb.run("run_lanemerge=true", "hostremoval_input_fastq=true",
                        target="hostremoval_input_fastq_cohort_S1",
                        label="hostremoval lanemerge")
    if res.returncode == 0:
        ok(sb.path("results/read_input/S1_R1.fastq.gz").read_bytes()
           == sb.path("results/lanemerging/S1_R1_lanemerged.fq.gz").read_bytes(),
           "hostremoval lanemerge: read_input not lanemerged")
        fwd_lines = read_lines(sb.path("results/hostremoved_fastq/S1.mapped.hostremoved.fwd.fq.gz"))
        ok(len(fwd_lines) > 0 and len(fwd_lines) % 4 == 0
           and not any(l.startswith("@FIXTURE:read0 ") for l in fwd_lines[::4])
           and any(l.startswith("@FIXTURE:read1 ") for l in fwd_lines[::4]),
           "hostremoval lanemerge must consume staged lanemerged pair and remove mapped reads")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    ap.add_argument("--static-only", action="store_true")
    ap.add_argument("--keep", action="store_true")
    args = ap.parse_args()

    static_checks()
    if args.static_only:
        return finish()

    engine = args.engine
    if not Path(engine).exists() and shutil.which(engine) is None:
        print(f"oxo-flow engine not found: {engine}", file=sys.stderr)
        return 2
    stubbin = Path(tempfile.mkdtemp(prefix="eager-stubbin-"))
    for name in STUB_NAMES:
        os.symlink(STUB_TOOLS, stubbin / name)
    sb = Sandbox(engine, stubbin, keep=args.keep)
    try:
        out_dir_behavior(sb)
        plan_matrix(sb)
        default_chain(sb)
        mapper_matrix(sb)
        mapper_skipar_matrix(sb)
        skip_dedup_matrix(sb)
        ar_flag_matrix(sb)
        input_precedence_stale(sb)
        dedup_preseq_modes(sb)
        guards_and_filter(sb)
        config_value_guards(sb)
        genotyping_branches_executed(sb)
        post_ar_and_filter_executed(sb)
        hostremoval_and_failure(sb)
    finally:
        sb.close()
        shutil.rmtree(stubbin, ignore_errors=True)
    return finish()


def finish():
    print(f"== {PASSED} checks passed, {len(FAILURES)} failed ==")
    if FAILURES:
        for f in FAILURES:
            print("FAIL:", f)
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
