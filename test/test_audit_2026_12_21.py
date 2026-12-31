#!/usr/bin/env python3
"""Executed regression tests for the 2026-12-21 audit fixes in oxo-flow-eager.

Covers:
1. single_stranded=true genotyping:
   - double/single twin rules are mutually exclusive in the plan;
   - --singleStrandMode is passed, transition filtering is suppressed for
     all configured transitions modes, outputs are pileupcaller.single.*,
     and eigenstrat_snp_coverage consumes pileupcaller.single and writes
     single_eigenstrat_coverage.txt/_mqc.json with numeric coverage JSON;
   - stale cross-mode outputs are cleared, and tool failure fails closed.
2. MultiQC staging:
   - every upstream module input is staged with the upstream directory and
     file names for the default path and for each gated branch (genotyping,
     mapdamage, sexdeterrmine, mutnucratio, endorspy, nuclear_contamination,
     multivcfanalyzer, bcftools_stats, mapping/bt2, flagstat_filtered,
     fastp, dedup, fastp_lowcomplexityfilter, malt, kraken, hops);
   - staging is fail-closed when an active module input is missing (direct
     executed shell tests, where the pre-fix `cp ... || true` would return 0),
     while inactive branches and the upstream-optional hops json stay optional.
"""
import argparse
import ast
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_branches as tb  # noqa: E402

REPO = tb.REPO
ok = tb.ok


def read_bytes(path):
    return Path(path).read_bytes()


def assert_staged(sb, target_rel, source_rel, label=""):
    tgt = sb.path(target_rel)
    src = sb.path(source_rel)
    tb.ok(src.exists(), f"{label}: source missing {source_rel}")
    tb.ok(tgt.exists(), f"{label}: staged file missing {target_rel}")
    if src.exists() and tgt.exists():
        tb.ok(tgt.read_bytes() == src.read_bytes(),
              f"{label}: staged content differs {target_rel} vs {source_rel}")


def dir_files(sb, rel):
    d = sb.path(rel)
    if not d.is_dir():
        return []
    return sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())


def single_stranded_tests(sb):
    print("== single_stranded genotyping/eigenstrat twin rules ==")
    bed_snp = ["pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp"]

    # Plan isolation: exactly one twin of each pair is scheduled per mode.
    rc, out = sb.dry_run(
        "run_genotyping=true", "genotyping_tool=pileupcaller", *bed_snp)
    got = tb.planned_rules(out)
    ok(rc == 0 and "genotyping_pileupcaller" in got
       and "eigenstrat_snp_coverage" in got
       and "genotyping_pileupcaller_single" not in got
       and "eigenstrat_snp_coverage_single" not in got,
       f"double mode must schedule only the double twins; got {sorted(got)}")

    rc, out = sb.dry_run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "single_stranded=true", *bed_snp)
    got = tb.planned_rules(out)
    ok(rc == 0 and "genotyping_pileupcaller_single" in got
       and "eigenstrat_snp_coverage_single" in got
       and "genotyping_pileupcaller" not in got
       and "eigenstrat_snp_coverage" not in got,
       f"single mode must schedule only the single twins; got {sorted(got)}")

    # Double mode default contract (unchanged): transition flag honored,
    # no --singleStrandMode, double outputs.
    sb.clean()
    res, calls = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "pileupcaller_transitions_mode=SkipTransitions", *bed_snp,
        target=["genotyping_pileupcaller", "eigenstrat_snp_coverage"],
        label="pileupcaller double default",
    )
    if res.returncode == 0:
        pc = tb.calls_of(calls, "pileupCaller")
        args = pc[0]["args"] if pc else []
        ok(len(pc) == 1
           and "--randomHaploid" in args
           and "--singleStrandMode" not in args
           and "--skipTransitions" in args
           and "-e" in args and args[args.index("-e") + 1] == "pileupcaller.double",
           f"double pileupCaller flags wrong: {args}")
        for ext in ("snp", "geno", "ind"):
            ok(sb.path(f"results/genotyping/pileupcaller.double.{ext}").exists(),
               f"double output {ext} missing")
            ok(not sb.path(f"results/genotyping/pileupcaller.single.{ext}").exists(),
               f"double run must not write single output {ext}")
        ev = tb.calls_of(calls, "eigenstrat_snp_coverage")
        ok(ev and ev[0]["args"] == ["-i", "pileupcaller.double"],
           f"eigenstrat double must consume pileupcaller.double: {tb.flattened(ev)}")
        for rel in ("double_eigenstrat_coverage.txt",
                    "double_eigenstrat_coverage_mqc.json"):
            ok(sb.path("results/genotyping/" + rel).exists(),
               f"double eigenstrat output missing: {rel}")
        js = sb.path("results/genotyping/double_eigenstrat_coverage_mqc.json")
        if js.exists():
            data = json.loads(js.read_text()).get("data", {})
            ok(data.get("S1", {}).get("Covered_Snps") == "10"
               and data.get("S1", {}).get("Total_Snps") == "20",
               f"double eigenstrat JSON numeric data wrong: {data}")

    # Single mode across every configured transitions mode: always
    # --singleStrandMode, never a transition filter, single outputs only.
    for trans in ("AllSites", "SkipTransitions", "TransitionsMissing"):
        sb.clean()
        stale_double = [
            "results/genotyping/pileupcaller.double.snp",
            "results/genotyping/pileupcaller.double.geno",
            "results/genotyping/pileupcaller.double.ind",
            "results/genotyping/double_eigenstrat_coverage.txt",
            "results/genotyping/double_eigenstrat_coverage_mqc.json",
        ]
        if trans == "SkipTransitions":
            for rel in stale_double:
                p = sb.path(rel)
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE_DOUBLE\n")
        res, calls = sb.run(
            "run_genotyping=true", "genotyping_tool=pileupcaller",
            "single_stranded=true",
            f"pileupcaller_transitions_mode={trans}", *bed_snp,
            target=["genotyping_pileupcaller_single",
                    "eigenstrat_snp_coverage_single"],
            label=f"pileupcaller single {trans}",
        )
        if res.returncode != 0:
            continue
        pc = tb.calls_of(calls, "pileupCaller")
        args = pc[0]["args"] if pc else []
        ok(len(pc) == 1
           and "--randomHaploid" in args
           and "--singleStrandMode" in args
           and "--skipTransitions" not in args
           and "--transitionsMissing" not in args
           and "-e" in args and args[args.index("-e") + 1] == "pileupcaller.single",
           f"single pileupCaller ({trans}) flags wrong: {args}")
        for ext in ("snp", "geno", "ind"):
            ok(sb.path(f"results/genotyping/pileupcaller.single.{ext}").exists(),
               f"single ({trans}) output {ext} missing")
            ok(not sb.path(f"results/genotyping/pileupcaller.double.{ext}").exists(),
               f"single ({trans}) run must not leave double output {ext}")
        ev = tb.calls_of(calls, "eigenstrat_snp_coverage")
        ok(ev and ev[0]["args"] == ["-i", "pileupcaller.single"],
           f"eigenstrat single ({trans}) must consume pileupcaller.single: "
           f"{tb.flattened(ev)}")
        for rel in ("single_eigenstrat_coverage.txt",
                    "single_eigenstrat_coverage_mqc.json"):
            ok(sb.path("results/genotyping/" + rel).exists(),
               f"single ({trans}) eigenstrat output missing: {rel}")
        for rel in ("double_eigenstrat_coverage.txt",
                    "double_eigenstrat_coverage_mqc.json"):
            ok(not sb.path("results/genotyping/" + rel).exists(),
               f"single ({trans}) must not leave double eigenstrat output: {rel}")
        js = sb.path("results/genotyping/single_eigenstrat_coverage_mqc.json")
        if js.exists():
            data = json.loads(js.read_text()).get("data", {})
            ok(data.get("S1", {}).get("Covered_Snps") == "10"
               and data.get("S1", {}).get("Total_Snps") == "20"
               and data.get("S2", {}).get("Covered_Snps") == "12",
               f"single ({trans}) eigenstrat JSON numeric data wrong: {data}")

    # Single-mode guards: invalid method still fails fast.
    sb.clean()
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "single_stranded=true", "pileupcaller_method=bogus", *bed_snp,
        target="genotyping_pileupcaller_single", expect=1,
        label="single pileupcaller invalid method",
    )
    ok("unsupported pileupcaller_method 'bogus'" in res.stdout,
       "single twin must keep pileupcaller_method guard")

    # Failure injection: stale single outputs are removed, no fake green.
    sb.clean()
    single_outs = [
        "results/genotyping/pileupcaller.single.snp",
        "results/genotyping/pileupcaller.single.geno",
        "results/genotyping/pileupcaller.single.ind",
    ]
    for rel in single_outs:
        p = sb.path(rel)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_SINGLE\n")
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "single_stranded=true", *bed_snp, rerun=True,
        target="genotyping_pileupcaller_single", expect=1,
        env_extra={"STUB_FAIL": "pileupCaller"},
        label="single pileupcaller failure injection",
    )
    ok(all(not sb.path(rel).exists() for rel in single_outs),
       "single pileupCaller failure must clear stale single outputs")

    # Eigenstrat single failure injection clears stale coverage outputs.
    sb.clean()
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "single_stranded=true", *bed_snp,
        target=["genotyping_pileupcaller_single",
                "eigenstrat_snp_coverage_single"],
        label="single eigenstrat setup",
    )
    for rel in ("single_eigenstrat_coverage.txt",
                "single_eigenstrat_coverage_mqc.json"):
        sb.path("results/genotyping/" + rel).write_text("STALE_COV\n")
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "single_stranded=true", *bed_snp, rerun=True,
        target="eigenstrat_snp_coverage_single", expect=1,
        env_extra={"STUB_FAIL": "eigenstrat_snp_coverage"},
        label="single eigenstrat failure injection",
    )
    for rel in ("single_eigenstrat_coverage.txt",
                "single_eigenstrat_coverage_mqc.json"):
        ok(not sb.path("results/genotyping/" + rel).exists(),
           f"eigenstrat single failure must clear stale {rel}")


def multiqc_branch_staging_tests(sb):
    print("== MultiQC staging per gated branch (engine target multiqc) ==")

    # 1. Branch combo: single-stranded pileupcaller + sexdeterrmine +
    # mtnucratio + nuclear contamination + endor_spy + mapDamage.
    sb.clean()
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp",
        "single_stranded=true",
        "run_sexdeterrmine=true", "run_mtnucratio=true",
        "run_nuclear_contamination=true",
        "damage_calculation_tool=mapdamage",
        samples="first:2", jobs=2,
        target="multiqc", env_extra={"STUB_BAM_HAS_MT": "1"},
        label="multiqc branch combo",
    )
    if res.returncode == 0:
        assert_staged(sb, "results/multiqc/genotyping/single_eigenstrat_coverage_mqc.json",
                      "results/genotyping/single_eigenstrat_coverage_mqc.json",
                      "branch combo")
        ok(not sb.path("results/multiqc/genotyping/double_eigenstrat_coverage_mqc.json").exists(),
           "single mode must not stage double eigenstrat coverage")
        assert_staged(sb, "results/multiqc/sexdeterrmine/sexdeterrmine.json",
                      "results/sex_determination/sexdeterrmine.json", "branch combo")
        for s in ("S1", "S2"):
            assert_staged(sb, f"results/multiqc/mutnucratio/{s}_rmdup.bam.mtnucratiomtnuc.json",
                          f"results/mtnucratio/{s}_rmdup.bam.mtnucratiomtnuc.json",
                          "branch combo")
            assert_staged(sb, f"results/multiqc/endorspy/{s}_endogenous_dna_mqc.json",
                          f"results/endorspy/{s}_endogenous_dna_mqc.json",
                          "branch combo")
            assert_staged(sb, f"results/multiqc/mapdamage/results_{s}_rmdup/Fragmisincorporation_plot.pdf",
                          f"results/mapdamage/results_{s}_rmdup/Fragmisincorporation_plot.pdf",
                          "branch combo")
        assert_staged(sb, "results/multiqc/nuclear_contamination/nuclear_contamination_mqc.json",
                      "results/nuclear_contamination/nuclear_contamination_mqc.json",
                      "branch combo")
        ok(not sb.path("results/multiqc/damageprofiler").exists(),
           "mapDamage mode must not stage damageprofiler inputs")

    # 2. QC combo: bowtie2 + filter + fastp + DeDup.
    sb.clean()
    res, _ = sb.run(
        "mapper=bowtie2", "run_bam_filtering=true", "bam_unmapped_type=discard",
        "complexity_filter_poly_g=true", "colour_chemistry=2", "dedupper=dedup",
        target="multiqc", label="multiqc QC combo",
    )
    if res.returncode == 0:
        assert_staged(sb, "results/multiqc/mapping/bt2/S1_bt2.log",
                      "results/mapping/bt2/S1_bt2.log", "QC combo")
        assert_staged(sb, "results/multiqc/flagstat_filtered/S1_postfilterflagstat.stats",
                      "results/samtools/filtered_stats/S1_postfilterflagstat.stats",
                      "QC combo")
        assert_staged(sb, "results/multiqc/fastp/S1_L0_polyg_fastp.json",
                      "results/FastP/S1_L0_polyg_fastp.json", "QC combo")
        assert_staged(sb, "results/multiqc/dedup/S1.dedup.json",
                      "results/deduplication/S1/S1.dedup.json", "QC combo")
        ok(not sb.path("results/multiqc/markdup").exists(),
           "DeDup mode must not stage picard markdup metrics")

    # 3. UG + MultiVCFAnalyzer + bcftools stats combo.
    sb.clean()
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=ug",
        "run_multivcfanalyzer=true", "run_bcftools_stats=true",
        "bcftools_stats_source=unifiedgenotyper",
        samples="first:2", jobs=2, target="multiqc",
        label="multiqc UG combo",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            assert_staged(sb, f"results/multiqc/bcftools_stats/{s}.vcf.stats",
                          f"results/bcftools/stats/{s}.vcf.stats", "UG combo")
        assert_staged(sb, "results/multiqc/multivcfanalyzer/MultiVCFAnalyzer.json",
                      "results/multivcfanalyzer/MultiVCFAnalyzer.json",
                      "UG combo")
        ok(not sb.path("results/multiqc/genotyping").exists(),
           "UG genotyping must not stage pileupcaller eigenstrat coverage")

    # 4. Double-stranded pileupcaller staging suffix.
    sb.clean()
    res, _ = sb.run(
        "run_genotyping=true", "genotyping_tool=pileupcaller",
        "pileupcaller_bedfile=pileup.bed", "pileupcaller_snpfile=pileup.snp",
        target="multiqc", label="multiqc double pileupcaller",
    )
    if res.returncode == 0:
        assert_staged(sb, "results/multiqc/genotyping/double_eigenstrat_coverage_mqc.json",
                      "results/genotyping/double_eigenstrat_coverage_mqc.json",
                      "double genotyping")
        ok(not sb.path("results/multiqc/genotyping/single_eigenstrat_coverage_mqc.json").exists(),
           "double mode must not stage single eigenstrat coverage")

    # 5. Metagenomic kraken + complexity filter combo.
    sb.clean()
    tar_abs = sb.path("external-kraken-audit.tar.gz").resolve()
    with tarfile.open(tar_abs, "w:gz") as tf:
        for name in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            data = b"k2d\n"
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    res, _ = sb.run(
        "run_metagenomic_screening=true", "run_bam_filtering=true",
        "bam_unmapped_type=fastq", "metagenomic_complexity_filter=true",
        "metagenomic_tool=kraken", f"kraken2_db={tar_abs}",
        samples="first:2", jobs=2, target="multiqc",
        label="multiqc kraken combo",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            assert_staged(
                sb,
                f"results/multiqc/kraken/{s}.unmapped.fastq.kraken2_report",
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.kraken2_report",
                "kraken combo")
            assert_staged(
                sb,
                f"results/multiqc/fastp_lowcomplexityfilter/{s}.unmapped.fastq.gz_bbduk.stats",
                f"results/metagenomic_complexity_filter/{s}.unmapped.fastq.gz_bbduk.stats",
                "kraken combo")
        ok(not sb.path("results/multiqc/malt").exists(),
           "kraken mode must not stage malt.log")

    # 6. Metagenomic MALT + MaltExtract combo (hops json is optional).
    sb.clean()
    malt_db = sb.path("external-malt-audit").resolve()
    malt_db.mkdir(parents=True, exist_ok=True)
    taxon = sb.path("external-maltextract-audit-taxon.txt").resolve()
    taxon.write_text("123\tRoot\n")
    ncbi_dir = sb.path("external-maltextract-audit-ncbi").resolve()
    ncbi_dir.mkdir(parents=True, exist_ok=True)
    ncbi1 = ncbi_dir / "nodes.dmp"
    ncbi2 = ncbi_dir / "names.dmp"
    ncbi1.write_text("1\t|\troot\t|\n")
    ncbi2.write_text("1\t|\troot\t|\n")
    res, _ = sb.run(
        "run_metagenomic_screening=true", "run_bam_filtering=true",
        "bam_unmapped_type=fastq", "metagenomic_complexity_filter=true",
        "metagenomic_tool=malt", "run_maltextract=true",
        f"malt_db={malt_db}", f"maltextract_taxon_list={taxon}",
        f"maltextract_ncbifiles={ncbi1},{ncbi2}",
        target="multiqc", label="multiqc malt combo",
    )
    if res.returncode == 0:
        assert_staged(sb, "results/multiqc/malt/malt.log",
                      "results/metagenomic_classification/malt/malt.log",
                      "malt combo")
        assert_staged(
            sb,
            "results/multiqc/fastp_lowcomplexityfilter/S1.unmapped.fastq.gz_bbduk.stats",
            "results/metagenomic_complexity_filter/S1.unmapped.fastq.gz_bbduk.stats",
            "malt combo")
        ok(sb.path("results/multiqc/hops").is_dir(),
           "maltExtract active must create the hops staging dir (optional json)")


def parse_config_defaults(main_text):
    try:
        import tomllib
        return tomllib.loads(main_text)["config"]
    except ModuleNotFoundError:
        out = {}
        block = re.search(r"\[config\]\n(.*?)\n\[defaults\]",
                          main_text, re.S).group(1)
        for line in block.splitlines():
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, raw = line.split("=", 1)
            raw = re.sub(r"\btrue\b", "True", raw.split("#", 1)[0].strip())
            raw = re.sub(r"\bfalse\b", "False", raw)
            try:
                val = ast.literal_eval(raw.strip())
            except (ValueError, SyntaxError):
                val = raw.strip().strip('"')
            out[key.strip()] = val
        return out


def render_config_value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def multiqc_shell_fail_closed_tests(sb):
    print("== MultiQC fail-closed staging (executed shell, mutation check) ==")
    main_text = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    defaults = parse_config_defaults(main_text)
    block = main_text.split('name = "multiqc"', 1)[1]
    shell_m = re.search(r"shell\s*=\s*'''(.*?)'''", block, re.S)
    ok(shell_m is not None, "could not extract multiqc shell")
    if shell_m is None:
        return
    shell_template = shell_m.group(1)
    ok("|| true" not in shell_template,
       "multiqc staging must not mask failures with '|| true'")

    def expand(overrides):
        cfg = dict(defaults)
        cfg["samples_list"] = "S1"
        cfg.update(overrides)

        def repl(m):
            key = m.group(1)
            if key not in cfg:
                raise AssertionError(f"unknown config placeholder {key}")
            return render_config_value(cfg[key])
        return re.sub(r"\{config\.([A-Za-z0-9_]+)\}", repl, shell_template)

    def prepare_tree(root):
        root = Path(root)
        (root / "assets").mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / "assets" / "multiqc_config.yaml",
                     root / "assets" / "multiqc_config.yaml")
        shutil.copy2(REPO / "assets" / "nf-core_eager_logo_outline_drop.png",
                     root / "assets" / "nf-core_eager_logo_outline_drop.png")
        files = [
            "results/fastqc/input_fastq/zips/S1_R1_raw_fastqc.zip",
            "results/fastqc/input_fastq/zips/S1_R2_raw_fastqc.zip",
            "results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip",
            "results/adapterremoval/output/S1_R1.fastq_L0.pe.settings",
            "results/samtools/stats/S1_flagstat.stats",
            "results/preseq/S1_PE.mapped.preseq",
            "results/qualimap/S1_rmdup_bamqc/qualimapReport.html",
            "results/deduplication/S1/S1_rmdup.metrics",
            "results/endorspy/S1_endogenous_dna_mqc.json",
        ]
        for rel in files:
            p = root / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(f"FIXTURE|{rel}\n")
        for rel in ["results/damageprofiler/S1_rmdup/dmgprof.json",
                    "results/damageprofiler/S1_rmdup/lgdistribution.txt"]:
            p = root / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(f"FIXTURE|{rel}\n")

    def run_shell(root, overrides):
        env = os.environ.copy()
        env["PATH"] = f"{sb.stubbin}:{env.get('PATH', '')}"
        log = Path(root) / "stub.log"
        env["STUB_LOG"] = str(log)
        proc = subprocess.run(
            ["bash", "-c", expand(overrides)], cwd=str(root), env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            universal_newlines=True, timeout=120,
        )
        return proc.returncode, proc.stdout

    root = Path(tempfile.mkdtemp(prefix="eager-multiqc-shell-"))
    try:
        prepare_tree(root)
        rc, out = run_shell(root, {})
        ok(rc == 0, f"direct multiqc staging positive control failed: {out[-1500:]}")
        ok((root / "results/multiqc/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
           "direct staging: qualimap file not staged")
        ok((root / "results/multiqc/multiqc_report.html").exists(),
           "direct staging: multiqc report missing")

        # Missing active default module input must fail closed (the pre-fix
        # `cp ... || true` masking would have returned 0 here).
        target = root / "results/qualimap/S1_rmdup_bamqc/qualimapReport.html"
        target.unlink()
        rc, out = run_shell(root, {})
        ok(rc != 0
           and "expected active-module input missing/empty" in out
           and "qualimapReport.html" in out,
           f"missing active qualimap input must fail closed: rc={rc} out={out[-800:]}")
        ok(not (root / "results/multiqc/qualimap/S1_rmdup_bamqc/qualimapReport.html").exists(),
           "failed staging must not leave the qualimap file staged")
        ok(not (root / "results/multiqc/multiqc_report.html").exists(),
           "failed staging must not run multiqc / leave a report")
        target.write_text("FIXTURE|qualimap\n")

        # Active gated branch without its input fails closed.
        rc, out = run_shell(root, {"run_sexdeterrmine": True})
        ok(rc != 0 and "sex_determination/sexdeterrmine.json" in out,
           f"active sexdeterrmine missing input must fail closed: rc={rc} out={out[-800:]}")

        # Single-stranded genotyping requires the single coverage suffix;
        # a stale double-only file must not satisfy it.
        dbl = root / "results/genotyping/double_eigenstrat_coverage_mqc.json"
        dbl.parent.mkdir(parents=True, exist_ok=True)
        dbl.write_text("FIXTURE|double\n")
        rc, out = run_shell(root, {
            "run_genotyping": True, "genotyping_tool": "pileupcaller",
            "single_stranded": True,
        })
        ok(rc != 0 and "single_eigenstrat_coverage_mqc.json" in out,
           f"single mode missing single coverage must fail closed: rc={rc} out={out[-800:]}")
        dbl.unlink()

        # Inactive branches do not require files; upstream-optional hops
        # json stays optional while the hops staging dir is created.
        rc, out = run_shell(root, {
            "run_maltextract": True, "metagenomic_tool": "malt",
        })
        ok(rc == 0,
           f"inactive branches + optional hops json must not fail: rc={rc} out={out[-800:]}")
        ok((root / "results/multiqc/hops").is_dir()
           and not list((root / "results/multiqc/hops").iterdir()),
           "optional hops dir should exist and be empty when no Wevid json exists")
    finally:
        shutil.rmtree(root, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    args = ap.parse_args()
    stubbin = Path(tempfile.mkdtemp(prefix="eager-audit2121-stubbin-"))
    for name in tb.STUB_NAMES:
        os.symlink(tb.STUB_TOOLS, stubbin / name)
    sb = tb.Sandbox(args.engine, stubbin)
    try:
        single_stranded_tests(sb)
        multiqc_branch_staging_tests(sb)
        multiqc_shell_fail_closed_tests(sb)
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
