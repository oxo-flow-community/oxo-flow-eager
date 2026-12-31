#!/usr/bin/env python3
"""Executed regression tests for the 2026-12-20 G3 scientific audit fixes."""
import argparse
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_branches as tb


def read_gz_text(path):
    with gzip.open(path, "rt", errors="replace") as fh:
        return fh.read()


def absolute_path_tests(sb):
    print("== executed absolute-path configuration tests ==")
    # Absolute raw_reads_dir must not be prefixed with $ROOT/.
    sb.clean()
    ext_raw = sb.path("external-raw-abs").resolve()
    ext_raw.mkdir(parents=True, exist_ok=True)
    for r in ("R1", "R2"):
        shutil.copy2(
            sb.path(f"test/fixtures/raw/S1_{r}.fastq.gz"),
            ext_raw / f"S1_{r}.fastq.gz",
        )
    res, _ = sb.run(
        f"raw_reads_dir={ext_raw}",
        target="input_reads_raw_cohort_S1",
        label="absolute raw_reads_dir",
    )
    if res.returncode == 0:
        for r in ("R1", "R2"):
            ok = sb.path(f"results/read_input/S1_{r}.fastq.gz").read_bytes() == (
                ext_raw / f"S1_{r}.fastq.gz"
            ).read_bytes()
            tb.ok(ok, f"absolute raw_reads_dir {r} must be staged byte-identically")

    # Absolute fasta input.
    sb.clean()
    fasta_abs = sb.path("test/fixtures/reference/genome.fa").resolve()
    res, _ = sb.run(
        f"fasta={fasta_abs}", target="make_fasta_index", label="absolute fasta"
    )
    if res.returncode == 0:
        tb.ok(
            sb.path("results/reference_genome/fasta_index/reference.fa").read_bytes()
            == fasta_abs.read_bytes(),
            "absolute fasta must be copied to the canonical reference",
        )

    # Absolute input_bam (BAM pass-through).
    sb.clean()
    bam_abs = sb.path("test/fixtures/bam/S1.bam").resolve()
    res, _ = sb.run(
        "bam_input=true",
        f"input_bam={bam_abs}",
        target="indexinputbam_cohort_S1",
        label="absolute input_bam",
    )
    if res.returncode == 0:
        tb.ok(
            sb.path("results/mapping/bwa/S1_PE.mapped.bam").read_bytes()
            == bam_abs.read_bytes(),
            "absolute input_bam must be copied byte-identically",
        )

    # Absolute pileupCaller BED/SNP config paths.
    sb.clean()
    absdir = sb.path("external-pileup-abs").resolve()
    absdir.mkdir(parents=True, exist_ok=True)
    bed = absdir / "pileup.bed"
    snp = absdir / "pileup.snp"
    bed.write_text("chr1\t0\t10\n")
    snp.write_text("chr1\t5\tA\tG\n")
    res, calls = sb.run(
        "run_genotyping=true",
        "genotyping_tool=pileupcaller",
        f"pileupcaller_bedfile={bed}",
        f"pileupcaller_snpfile={snp}",
        target="genotyping_pileupcaller",
        label="absolute pileupcaller bed/snp",
    )
    if res.returncode == 0:
        tb.ok(
            tb.has_call(calls, "samtools", "mpileup", "-l", str(bed)),
            "pileupcaller mpileup must receive the absolute BED path unchanged",
        )
        pc = tb.calls_of(calls, "pileupCaller")
        pc_args = pc[0]["args"] if pc else []
        tb.ok(
            pc and "-f" in pc_args and pc_args[pc_args.index("-f") + 1] == str(snp),
            f"pileupCaller must receive the exact absolute SNP path via -f: {pc_args}",
        )


def mtnuc_contamination_tests(sb):
    print("== executed mtnucratio / nuclear contamination tests ==")
    # mtnucratio success with an MT contig (per-rule adjacent outputs moved).
    sb.clean()
    res, calls = sb.run(
        "run_mtnucratio=true",
        target="mtnucratio_cohort_S1",
        env_extra={"STUB_BAM_HAS_MT": "1"},
        label="mtnucratio success",
    )
    if res.returncode == 0:
        out = sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratio")
        js = sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratiomtnuc.json")
        tb.ok(
            out.exists()
            and "# of reads on mitochondrium: 2" in out.read_text()
            and "mt/nuc Ratio: 0.5" in out.read_text(),
            "mtnucratio declared .mtnucratio output missing/wrong real format",
        )
        mdata = json.loads(js.read_text()) if js.exists() else {}
        tb.ok(
            mdata.get("metrics", {}).get("mt_nuc_ratio") == "0.5"
            and mdata.get("metadata", {}).get("tool_name") == "mtnuccalculator",
            f"mtnucratio declared .mtnucratiomtnuc.json missing/wrong fields: {mdata}",
        )
        tb.ok(
            not sb.path("results/deduplication/S1/S1_rmdup.bam.mtnucratio").exists()
            and not sb.path(
                "results/deduplication/S1/S1_rmdup.bam.mtnucratiomtnuc.json"
            ).exists(),
            "mtnucratio must remove adjacent input-dir real outputs",
        )
        tb.ok(
            not sb.path("results/deduplication/S1/S1_rmdup.bam.json").exists(),
            "mtnucratio must not leave/expect a bare .json adjacent file",
        )
        tb.ok(
            not sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratio.mini_fallback_note").exists(),
            "mtnucratio must not write the old empty mini fallback",
        )

    # Header matching is substring like MTtoNucCalculator 0.7: MT matches chrMT.
    sb.clean()
    res, _ = sb.run(
        "run_mtnucratio=true",
        target="mtnucratio_cohort_S1",
        env_extra={"STUB_BAM_MT_NAME": "chrMT"},
        label="mtnucratio chrMT substring match",
    )
    tb.ok(
        res.returncode == 0
        and sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratiomtnuc.json").exists(),
        "mtnucratio default MT identifier must match chrMT via substring like real 0.7",
    )

    # Tool failure injection: stale declared outputs are removed, no fake green.
    sb.clean()
    out = sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratio")
    js = sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratiomtnuc.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_MT\n")
    js.write_text("STALE_JSON\n")
    res, _ = sb.run(
        "run_mtnucratio=true",
        target="mtnucratio_cohort_S1",
        env_extra={"STUB_BAM_HAS_MT": "1", "STUB_MTNUC_MODE": "fail"},
        expect=1,
        label="mtnucratio injected failure",
    )
    tb.ok(not out.exists() and not js.exists(),
          "mtnucratio tool failure must remove stale declared outputs")
    tb.ok(
        not sb.path("results/deduplication/S1/S1_rmdup.bam.mtnucratio").exists()
        and not sb.path(
            "results/deduplication/S1/S1_rmdup.bam.mtnucratiomtnuc.json"
        ).exists(),
        "mtnucratio failure must not leave adjacent real outputs",
    )

    # Exit 0 with no output on an MT-positive BAM is a tool failure, not success.
    sb.clean()
    res, _ = sb.run(
        "run_mtnucratio=true",
        target="mtnucratio_cohort_S1",
        env_extra={"STUB_BAM_HAS_MT": "1", "STUB_MTNUC_MODE": "zero"},
        expect=1,
        label="mtnucratio exit-0 zero output",
    )
    tb.ok(
        "did not produce non-empty adjacent .mtnucratio and .mtnucratiomtnuc.json outputs"
        in res.stdout,
        "mtnucratio exit-0 zero output must fail closed with the real output names",
    )
    tb.ok(not out.exists() and not js.exists(), "zero-output mtnucratio must leave no outputs")

    # No MT contig: fail closed instead of writing empty outputs.
    sb.clean()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_MT\n")
    res, _ = sb.run(
        "run_mtnucratio=true",
        target="mtnucratio_cohort_S1",
        expect=1,
        label="mtnucratio no MT contig",
    )
    tb.ok(
        "target identifier 'MT' is absent" in res.stdout,
        "mtnucratio must fail closed clearly when the MT identifier is absent",
    )
    tb.ok(not out.exists() and not js.exists(),
          "missing-MT mtnucratio must not leave stale/empty outputs")

    # Multi-sample upstream nuclear contamination: samtools index + angsd
    # -r X:5000000-154900000 -doCounts 1 -iCounts 1 + contamination +
    # upstream print_x_contamination.py cohort aggregation.
    sb.clean()
    res, calls = sb.run(
        "run_nuclear_contamination=true",
        samples="first:2",
        jobs=2,
        label="contamination multisample",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            out = sb.path(f"results/nuclear_contamination/{s}.X.contamination.out")
            tb.ok(
                out.exists()
                and "We have nSNP sites: 100," in out.read_text()
                and "Method1  new_llh" in out.read_text(),
                f"contamination {s}: upstream .X.contamination.out missing/wrong",
            )
            tb.ok(
                not sb.path(
                    f"results/nuclear_contamination/{s}_nuclear_contamination.out"
                ).exists(),
                f"contamination {s}: old fabricated filename must not exist",
            )
        txt = sb.path("results/nuclear_contamination/nuclear_contamination.txt")
        js = sb.path("results/nuclear_contamination/nuclear_contamination_mqc.json")
        tlines = txt.read_text().splitlines() if txt.exists() else []
        tb.ok(
            tlines and tlines[0].startswith("Individual\tNum_SNPs\tMethod1_MOM_estimate")
            and any(line.startswith("S1\t100\t0.01\t0.02") for line in tlines)
            and any(line.startswith("S2\t100\t0.01\t0.02") for line in tlines),
            f"print_x_contamination.py summary missing header/sample rows: {tlines[:4]}",
        )
        jdata = json.loads(js.read_text()) if js.exists() else {}
        tb.ok(
            jdata.get("id") == "nuclear_contamination"
            and jdata.get("data", {}).get("S1", {}).get("Num_SNPs") == 100
            and jdata.get("data", {}).get("S2", {}).get("Num_SNPs") == 100,
            f"nuclear_contamination_mqc.json missing/wrong sample data: {jdata}",
        )
        ac = tb.calls_of(calls, "angsd")
        tb.ok(
            len(ac) == 2
            and len({c["cwd"] for c in ac}) == 2
            and all("eager-contam-" in c["cwd"] for c in ac)
            and all("-r" in c["args"] and c["args"][c["args"].index("-r") + 1] == "X:5000000-154900000"
                    and "-doCounts" in c["args"] and "-iCounts" in c["args"]
                    and c["args"][c["args"].index("-doCounts") + 1] == "1"
                    and c["args"][c["args"].index("-iCounts") + 1] == "1"
                    for c in ac),
            f"nuclear angsd commands wrong: {tb.flattened(ac)}",
        )
        cc = tb.calls_of(calls, "contamination")
        hap = str(sb.path("assets/angsd_resources/HapMapChrX.gz").resolve())
        tb.ok(
            len(cc) == 2
            and len({c["cwd"] for c in cc}) == 2
            and all("eager-contam-" in c["cwd"] for c in cc)
            and all(c["args"][c["args"].index("-h") + 1] == hap for c in cc)
            and all(c["args"][c["args"].index("-a") + 1].endswith(".doCounts.icnts.gz")
                    for c in cc),
            f"contamination upstream command wrong: {tb.flattened(cc)}",
        )
        tb.ok(
            all(not Path(c["cwd"]).exists() for c in ac + cc),
            "contamination must remove per-sample scratch dirs after success",
        )
        idx = [c for c in tb.calls_of(calls, "samtools")
               if c["args"] and c["args"][0] == "index"]
        abs_idx = [c for c in idx if any(
            a.startswith("/") and a.endswith("_rmdup.bam") for a in c["args"])]
        tb.ok(
            len(abs_idx) == 2
            and any("S1_rmdup.bam" in " ".join(c["args"]) for c in abs_idx)
            and any("S2_rmdup.bam" in " ".join(c["args"]) for c in abs_idx),
            f"nuclear contamination must index both input BAMs: {tb.flattened(idx)}",
        )
        tb.ok(not sb.path("bam.filelist").exists(),
              "contamination must not write shared bam.filelist in workflow root")
        tb.ok(
            not list(sb.path("results/nuclear_contamination").glob("*.tmp.*")),
            "contamination must not leave temp files in results/",
        )

    # Failure injection removes stale output.
    sb.clean()
    out = sb.path("results/nuclear_contamination/S1.X.contamination.out")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_CONTAM\n")
    res, _ = sb.run(
        "run_nuclear_contamination=true",
        target="nuclear_contamination_cohort_S1",
        env_extra={"STUB_FAIL": "contamination"},
        expect=1,
        label="contamination injected failure",
    )
    tb.ok(not out.exists(), "contamination failure must remove stale declared output")

    # Empty contamination report fails closed and leaves no output.
    sb.clean()
    res, _ = sb.run(
        "run_nuclear_contamination=true",
        target="nuclear_contamination_cohort_S1",
        env_extra={"STUB_CONTAM_MODE": "empty"},
        expect=1,
        label="contamination empty report",
    )
    tb.ok(
        "contamination produced an empty report" in res.stdout,
        "empty contamination report must fail closed",
    )
    tb.ok(not out.exists(), "empty contamination report must leave no declared output")


def scratch_tests(sb):
    print("== executed per-rule scratch / fake-green branch tests ==")
    # bam_trim: per-sample scratch, no shared tmp.bam, upstream default clip 0.
    sb.clean()
    res, calls = sb.run(
        "run_trim_bam=true",
        samples="first:2",
        jobs=2,
        target=["bam_trim_cohort_S1", "bam_trim_cohort_S2"],
        label="bam_trim multisample",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            tb.ok(
                sb.path(f"results/trimmed_bam/{s}_udgnone.trimmed.bam").exists()
                and sb.path(f"results/trimmed_bam/{s}_udgnone.trimmed.bam.bai").exists(),
                f"bam_trim {s}: declared outputs missing",
            )
        bm = tb.calls_of(calls, "bam")
        tb.ok(len(bm) == 2, f"bam_trim: expected 2 trimBam calls, got {len(bm)}")
        outs = [c["args"][2] for c in bm if len(c["args"]) > 2]
        tb.ok(
            len(set(outs)) == 2 and all("eager-bamtrim-" in o for o in outs),
            f"bam_trim must use distinct scratch output paths: {outs}",
        )
        tb.ok(
            all(not Path(o).parent.exists() for o in outs),
            "bam_trim must remove per-sample scratch dirs after success",
        )
        tb.ok(
            all("-L" in c["args"] and c["args"][c["args"].index("-L") + 1] == "0"
                and "-R" in c["args"] and c["args"][c["args"].index("-R") + 1] == "0"
                and "-c" not in c["args"]
                for c in bm),
            "bam_trim must use upstream default clip values 0/0 and no -c",
        )
        tb.ok(not sb.path("tmp.bam").exists(),
              "bam_trim must not leave shared tmp.bam in workflow root")

    sb.clean()
    out = sb.path("results/trimmed_bam/S1_udgnone.trimmed.bam")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_TRIM\n")
    res, _ = sb.run(
        "run_trim_bam=true",
        target="bam_trim_cohort_S1",
        env_extra={"STUB_FAIL": "bam"},
        expect=1,
        label="bam_trim failure injection",
    )
    tb.ok(not out.exists(), "bam_trim failure must remove stale output")

    # bedtools_coverage: per-sample genome file under scratch, absolute anno path.
    sb.clean()
    absbed = sb.path("external-anno-abs.bed").resolve()
    absbed.write_text("chr1\t0\t10\n")
    res, calls = sb.run(
        "run_bedtools_coverage=true",
        f"anno_file={absbed}",
        samples="first:2",
        jobs=2,
        target=["bedtools_coverage_cohort_S1", "bedtools_coverage_cohort_S2"],
        label="bedtools multisample",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            b = sb.path(f"results/bedtools/{s}_rmdup.breadth.gz")
            d = sb.path(f"results/bedtools/{s}_rmdup.depth.gz")
            tb.ok(
                b.exists() and "BEDTOOLS" in read_gz_text(b),
                f"bedtools {s}: breadth output missing/wrong",
            )
            tb.ok(
                d.exists() and "BEDTOOLS" in read_gz_text(d),
                f"bedtools {s}: depth output missing/wrong",
            )
        bt = tb.calls_of(calls, "bedtools")
        genomes = [c["args"][c["args"].index("-g") + 1] for c in bt if "-g" in c["args"]]
        tb.ok(
            len(bt) == 4 and len(set(genomes)) == 2
            and all("eager-bedtools-" in g for g in genomes),
            f"bedtools must use per-sample scratch genome files: {genomes}",
        )
        tb.ok(
            all(not Path(g).parent.exists() for g in genomes),
            "bedtools must remove per-sample scratch dirs after success",
        )
        tb.ok(
            all(str(absbed) in " ".join(c["args"]) for c in bt),
            "bedtools must receive the absolute annotation path unchanged",
        )
        tb.ok(
            all("-sorted" in c["args"] for c in bt),
            "bedtools default anno_file_is_unsorted=false must pass -sorted",
        )
        tb.ok(not sb.path("genome.txt").exists(),
              "bedtools must not leave shared genome.txt in workflow root")

    sb.clean()
    out = sb.path("results/bedtools/S1_rmdup.breadth.gz")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_BT\n")
    res, _ = sb.run(
        "run_bedtools_coverage=true",
        f"anno_file={absbed}",
        target="bedtools_coverage_cohort_S1",
        env_extra={"STUB_FAIL": "bedtools"},
        expect=1,
        label="bedtools failure injection",
    )
    tb.ok(not out.exists(), "bedtools failure must remove stale output")

    # endor_spy: unconditional bundled-repo helper, real numeric output contract.
    sb.clean()
    sb_dir = Path(tempfile.mkdtemp(prefix="eager-endorspy-tmp-"))
    try:
        res, calls = sb.run(
            target="endor_spy_cohort_S1",
            env_extra={"TMPDIR": str(sb_dir)},
            label="endor_spy bundled helper",
        )
        if res.returncode == 0:
            out = sb.path("results/endorspy/S1_endogenous_dna_mqc.json")
            data = json.loads(out.read_text()) if out.exists() else {}
            tb.ok(
                data.get("id") == "endorSpy"
                and data.get("data", {}).get("S1", {}).get("endogenous_dna") == 60.0
                and "endogenous_dna_post" not in data.get("data", {}).get("S1", {}),
                f"endor_spy must publish endorS.py numeric pre-filter output: {data}",
            )
            tb.ok(
                data.get("pconfig", {}).get("endogenous_dna", {}).get("max") == 100
                and "endogenous_dna_post" not in data.get("pconfig", {}),
                f"endor_spy single-file pconfig wrong: {data.get('pconfig')}",
            )
            tb.ok(
                not any(p.is_dir() for p in sb_dir.iterdir()),
                f"endor_spy must remove its per-sample scratch dir after success: {list(sb_dir.iterdir())}",
            )
        # Stale declared output must be cleared when the real helper rejects bad input.
        sb.clean()
        stale = sb.path("results/endorspy/S1_endogenous_dna_mqc.json")
        stale.parent.mkdir(parents=True, exist_ok=True)
        stale.write_text('{"STALE": true}\n')
        res, _ = sb.run(
            target="endor_spy_cohort_S1",
            env_extra={"STUB_FLAGSTAT_BAD": "1", "TMPDIR": str(sb_dir)},
            expect=1,
            label="endor_spy bad flagstat",
        )
        tb.ok(
            not stale.exists(),
            "endor_spy invalid flagstat input must fail closed without stale declared output",
        )
        tb.ok(
            not any(p.is_dir() for p in sb_dir.iterdir()),
            f"endor_spy must remove its scratch dir on failure too: {list(sb_dir.iterdir())}",
        )
    finally:
        shutil.rmtree(sb_dir, ignore_errors=True)

    # kraken: tar.gz DB unpack isolated in scratch; both samples parallel;
    # parse chain executed with real scripts/kraken_parse.py.
    sb.clean()
    tar_abs = sb.path("external-kraken-db-abs.tar.gz").resolve()
    with tarfile.open(tar_abs, "w:gz") as tf:
        for name in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            data = b"k2d\n"
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    res, calls = sb.run(
        "run_metagenomic_screening=true",
        "run_bam_filtering=true",
        "bam_unmapped_type=fastq",
        "metagenomic_complexity_filter=true",
        "metagenomic_tool=kraken",
        f"kraken2_db={tar_abs}",
        samples="first:2",
        jobs=2,
        target=[
            "metagenomic_complexity_filter_cohort_S1",
            "metagenomic_complexity_filter_cohort_S2",
            "kraken_cohort_S1", "kraken_cohort_S2",
            "kraken_parse_cohort_S1", "kraken_parse_cohort_S2",
            "kraken_merge",
        ],
        env_extra={"PYTHONNOUSERSITE": "1"},
        label="kraken scratch multisample",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            for rel in (
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.kraken.out",
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.kraken2_report",
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.kreport",
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.read_kraken_parsed.csv",
                f"results/metagenomic_classification/kraken/{s}.unmapped.fastq.kmer_kraken_parsed.csv",
            ):
                tb.ok(sb.path(rel).exists(), f"kraken {s}: missing output {rel}")
        parsed = sb.path(
            "results/metagenomic_classification/kraken/S1.unmapped.fastq.read_kraken_parsed.csv"
        )
        tb.ok(
            parsed.exists() and "TAXID" in parsed.read_text() and "123,5" in parsed.read_text(),
            "kraken_parse must parse the executed kraken report",
        )
        kc = tb.calls_of(calls, "kraken2")
        dbs = [c["args"][c["args"].index("--db") + 1] for c in kc if "--db" in c["args"]]
        tb.ok(
            len(kc) == 2 and len(set(dbs)) == 2
            and all("eager-kraken-" in d for d in dbs),
            f"kraken must unpack per-sample DBs in private scratch: {dbs}",
        )
        tb.ok(
            all(not Path(d).exists() for d in dbs),
            "kraken must remove per-sample scratch DBs after success",
        )
        shared = sb.path("results/metagenomic_classification/kraken")
        tb.ok(
            not list(shared.glob("*.k2d")) and not list(shared.glob("*.tar.gz")),
            "kraken scratch unpack must not leave .k2d/tar files in shared results",
        )
        tb.ok(
            not (shared / "S1.unmapped.fastq.gz").exists()
            and not (shared / "S2.unmapped.fastq.gz").exists(),
            "kraken must not leave normalization symlinks in shared results",
        )
        tb.ok(
            all(
                sb.path(
                    f"results/metagenomic_complexity_filter/{s}.unmapped.fastq.gz_bbduk.stats"
                ).exists()
                for s in ("S1", "S2")
            ),
            "metagenomic complexity filter outputs missing",
        )
        # kraken_merge runs unconditionally above (pandas is a test dependency
        # installed by CI); never silently drop its assertions.
        rc = sb.path(
            "results/metagenomic_classification/kraken/kraken_read_count.csv"
        )
        km = sb.path(
            "results/metagenomic_classification/kraken/kraken_kmer_duplication.csv"
        )
        tb.ok(
            rc.exists() and "TAXID" in rc.read_text()
            and "S1" in rc.read_text() and "S2" in rc.read_text()
            and km.exists() and "123" in km.read_text(),
            "kraken_merge outputs missing/wrong",
        )

    sb.clean()
    out = sb.path(
        "results/metagenomic_classification/kraken/S1.unmapped.fastq.kraken.out"
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_KRAKEN\n")
    res, _ = sb.run(
        "run_metagenomic_screening=true",
        "run_bam_filtering=true",
        "bam_unmapped_type=fastq",
        "metagenomic_tool=kraken",
        f"kraken2_db={tar_abs}",
        target="kraken_cohort_S1",
        env_extra={"STUB_FAIL": "kraken2"},
        expect=1,
        label="kraken failure injection",
    )
    tb.ok(not out.exists(), "kraken failure must remove stale output")


def remaining_branch_tests(sb):
    print("== executed remaining gated branches (mapdamage, pmdtools, sexdeterrmine, MALT) ==")
    # mapdamage calculation with upstream defaults (ymax 0.30, no downsample/SS).
    sb.clean()
    res, calls = sb.run(
        "damage_calculation_tool=mapdamage",
        target="mapdamage_calculation_cohort_S1",
        label="mapdamage calculation",
    )
    if res.returncode == 0:
        out = sb.path("results/mapdamage/results_S1_rmdup/Fragmisincorporation_plot.pdf")
        tb.ok(out.exists() and "MAPDAMAGE" in out.read_text(),
              "mapdamage_calculation output missing/wrong")
        md = tb.calls_of(calls, "mapDamage")
        args = md[0]["args"] if md else []
        tb.ok(
            md and "--ymax=0.3" in args and "--single-stranded" not in args
            and "-n" not in args,
            f"mapdamage defaults must be ymax=0.30 with no downsample/single-stranded: {args}",
        )

    # mapdamage rescaling defaults (seq length 12, no 5p/3p/SS flags).
    sb.clean()
    res, calls = sb.run(
        "run_mapdamage_rescaling=true",
        target="mapdamage_rescaling_cohort_S1",
        label="mapdamage rescaling",
    )
    if res.returncode == 0:
        out = sb.path("results/damage_rescaling/S1_rmdup_rescaled.bam")
        tb.ok(
            out.exists() and "MAPDAMAGE_RESCALED" in out.read_text()
            and sb.path("results/damage_rescaling/S1_rmdup_rescaled.bam.bai").exists(),
            "mapdamage_rescaling outputs missing/wrong",
        )
        md = tb.calls_of(calls, "mapDamage")
        args = md[0]["args"] if md else []
        tb.ok(
            md and "--seq-length=12" in args
            and not any(a.startswith("--rescale-length-") for a in args)
            and "--single-stranded" not in args,
            f"mapdamage_rescaling defaults wrong: {args}",
        )

    # mask_reference_for_pmdtools + pmdtools with upstream default treatment.
    sb.clean()
    absbed = sb.path("external-pmd-mask.bed").resolve()
    absbed.write_text("chr1\t0\t10\n")
    res, calls = sb.run(
        "run_pmdtools=true",
        "pmdtools_reference_mask=true",
        f"pmdtools_mask_bed={absbed}",
        target=["mask_reference_for_pmdtools", "pmdtools_masked_cohort_S1"],
        label="pmdtools + mask",
    )
    if res.returncode == 0:
        masked = sb.path("results/reference_genome/masked_reference/reference_masked.fa")
        tb.ok(
            masked.exists() and "MASKED" in masked.read_text(),
            "mask_reference_for_pmdtools output missing/wrong",
        )
        for rel in (
            "results/pmdtools/S1.pmd.bam",
            "results/pmdtools/S1.pmd.bam.bai",
            "results/pmdtools/S1.cpg.range.10.txt",
        ):
            tb.ok(sb.path(rel).exists() and sb.path(rel).stat().st_size > 0,
                  f"pmdtools output missing/empty: {rel}")
        pm = tb.calls_of(calls, "pmdtools")
        tb.ok(
            pm and all("--UDGminus" in c["args"] for c in pm)
            and all("--platypus" not in c["args"] for c in pm)
            and all("-n" in c["args"] and c["args"][c["args"].index("-n") + 1] == "10000"
                    for c in pm if "--deamination" in c["args"]),
            f"pmdtools defaults must use --UDGminus and max_reads=10000: {tb.flattened(pm)}",
        )
        calmd = [c for c in tb.calls_of(calls, "samtools")
                 if c["args"] and c["args"][0] == "calmd"]
        tb.ok(
            calmd and all(any("reference_masked.fa" in a for a in c["args"]) for c in calmd),
            f"pmdtools_masked must consume the masked reference: {tb.flattened(calmd)}",
        )

    # Default pmdtools path (mask off) consumes the canonical unmasked reference.
    sb.clean()
    res, calls = sb.run(
        "run_pmdtools=true",
        target="pmdtools_cohort_S1",
        label="pmdtools unmasked default",
    )
    if res.returncode == 0:
        calmd = [c for c in tb.calls_of(calls, "samtools")
                 if c["args"] and c["args"][0] == "calmd"]
        tb.ok(
            calmd and all(any("fasta_index/reference.fa" in a for a in c["args"])
                          for c in calmd)
            and not tb.calls_of(calls, "bedtools"),
            f"default pmdtools must use the unmasked reference without maskfasta: {tb.flattened(calmd)}",
        )

    # sexdeterrmine_prep + upstream samtools depth | sexdeterrmine contract.
    sb.clean()
    res, calls = sb.run(
        "run_sexdeterrmine=true",
        samples="first:2",
        target="sexdeterrmine",
        label="sexdeterrmine upstream cohort",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            tb.ok(
                sb.path(f"results/sexdeterrmine_prep/{s}.bam").exists(),
                f"sexdeterrmine_prep BAM {s} missing",
            )
        txt = sb.path("results/sex_determination/SexDet.txt")
        js = sb.path("results/sex_determination/sexdeterrmine.json")
        tlines = txt.read_text().splitlines() if txt.exists() else []
        tb.ok(
            tlines and tlines[0].startswith("#Sample\t#SnpsAut\t#SNPsX")
            and any(line.startswith("S1_rmdup_doublestrand.bam\t") for line in tlines)
            and any(line.startswith("S2_rmdup_doublestrand.bam\t") for line in tlines),
            f"SexDet.txt missing upstream header/renamed BAM rows: {tlines[:4]}",
        )
        jdata = json.loads(js.read_text()) if js.exists() else {}
        tb.ok(
            jdata.get("Metadata", {}).get("tool_name") == "Sex.DetERRmine"
            and "S1_rmdup_doublestrand.bam" in jdata and "S2_rmdup_doublestrand.bam" in jdata,
            f"sexdeterrmine.json missing upstream metadata/sample keys: {jdata.keys()}",
        )
        depth_calls = [c for c in tb.calls_of(calls, "samtools")
                       if c["args"] and c["args"][0] == "depth"]
        sd_calls = tb.calls_of(calls, "sexdeterrmine")
        tb.ok(
            len(depth_calls) == 1 and len(sd_calls) == 1
            and "-aa" in depth_calls[0]["args"]
            and "-q30" in depth_calls[0]["args"]
            and "-Q30" in depth_calls[0]["args"]
            and "-f" in depth_calls[0]["args"]
            and "bamlist.txt" in depth_calls[0]["args"]
            and "-b" not in depth_calls[0]["args"]
            and sd_calls[0]["args"] == ["-f", "bamlist.txt"],
            f"sexdeterrmine commands diverge from upstream: {tb.flattened(depth_calls + sd_calls)}",
        )
        tb.ok(
            depth_calls and "eager-sexdeterrmine." in depth_calls[0]["cwd"]
            and sd_calls and depth_calls[0]["cwd"] == sd_calls[0]["cwd"],
            "sexdeterrmine must run samtools depth and sexdeterrmine in the same scratch dir",
        )
        tb.ok(
            depth_calls and not Path(depth_calls[0]["cwd"]).exists(),
            "sexdeterrmine must remove its scratch dir after success",
        )
        tb.ok(
            not sb.path("results/sexdeterrmine/S1_sexdeterrmine.json").exists()
            and not sb.path(
                "results/reference_genome/sexdeterrmine_prep/ploidy_targets.bed"
            ).exists(),
            "old fabricated sexdeterrmine outputs must not exist",
        )

    # MALT + MaltExtract chain with absolute DB/taxon/NCBI config paths.
    sb.clean()
    malt_db = sb.path("external-malt-db").resolve()
    malt_db.mkdir(parents=True, exist_ok=True)
    taxon = sb.path("external-maltextract-taxon.txt").resolve()
    taxon.write_text("123\tRoot\n")
    ncbi_dir = sb.path("external-maltextract-ncbi").resolve()
    ncbi_dir.mkdir(parents=True, exist_ok=True)
    ncbi1 = ncbi_dir / "nodes.dmp"
    ncbi2 = ncbi_dir / "names.dmp"
    ncbi1.write_text("1\t|\troot\t|\n")
    ncbi2.write_text("1\t|\troot\t|\n")
    res, calls = sb.run(
        "run_metagenomic_screening=true",
        "run_bam_filtering=true",
        "bam_unmapped_type=fastq",
        "metagenomic_complexity_filter=true",
        "metagenomic_tool=malt",
        f"malt_db={malt_db}",
        "run_maltextract=true",
        f"maltextract_taxon_list={taxon}",
        f"maltextract_ncbifiles={ncbi1},{ncbi2}",
        target="maltextract",
        label="MALT + MaltExtract chain",
    )
    if res.returncode == 0:
        tb.ok(
            sb.path("results/metagenomic_classification/malt/malt.log").exists()
            and "MALT_RUN" in sb.path("results/metagenomic_classification/malt/malt.log").read_text(),
            "malt.log missing/wrong",
        )
        tb.ok(
            sb.path("results/metagenomic_classification/malt/all.rma6").exists(),
            "MALT rma6 output missing",
        )
        pdf = sb.path("results/maltextract/results/heatmap_overview_Wevid.pdf")
        tb.ok(
            pdf.exists() and "AMPS" in pdf.read_text(),
            "MaltExtract/postprocessing heatmap output missing/wrong",
        )
        mr = tb.calls_of(calls, "malt-run")
        tb.ok(
            mr and str(malt_db) in " ".join(mr[0]["args"]),
            "malt-run must receive the absolute MALT database path",
        )
        me = tb.calls_of(calls, "MaltExtract")
        tb.ok(
            me and str(taxon) in " ".join(me[0]["args"])
            and str(ncbi1) in " ".join(me[0]["args"])
            and str(ncbi2) in " ".join(me[0]["args"]),
            "MaltExtract must receive absolute taxon/NCBI paths unchanged",
        )


def mapdamage_pmdtools_branch_tests(sb):
    print("== executed mapdamage/pmdtools/sexdeterrmine branch variants + failure injection ==")
    # mapdamage_downsample != 0 and single_stranded
    sb.clean()
    res, calls = sb.run(
        "damage_calculation_tool=mapdamage",
        "mapdamage_downsample=500",
        "single_stranded=true",
        target="mapdamage_calculation_cohort_S1",
        label="mapdamage downsample/single",
    )
    if res.returncode == 0:
        md = tb.calls_of(calls, "mapDamage")
        args = md[0]["args"] if md else []
        tb.ok(
            "-n" in args and args[args.index("-n") + 1] == "500"
            and "--downsample-seed=1" in args and "--single-stranded" in args,
            f"mapdamage downsample/single flags wrong: {args}",
        )

    # rescale_length_5p/3p != 0
    sb.clean()
    res, calls = sb.run(
        "run_mapdamage_rescaling=true",
        "rescale_length_5p=3",
        "rescale_length_3p=5",
        "single_stranded=true",
        target="mapdamage_rescaling_cohort_S1",
        label="mapdamage rescale lengths/single",
    )
    if res.returncode == 0:
        md = tb.calls_of(calls, "mapDamage")
        args = md[0]["args"] if md else []
        tb.ok(
            "--rescale-length-5p=3" in args and "--rescale-length-3p=5" in args
            and "--single-stranded" in args,
            f"mapdamage rescale 5p/3p/single flags wrong: {args}",
        )

    # mapDamage stale-output clearing + failure injection for both rules.
    sb.clean()
    out = sb.path("results/mapdamage/results_S1_rmdup/Fragmisincorporation_plot.pdf")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_MAPDAMAGE\n")
    res, _ = sb.run(
        "damage_calculation_tool=mapdamage",
        target="mapdamage_calculation_cohort_S1",
        env_extra={"STUB_FAIL": "mapDamage"},
        expect=1,
        label="mapdamage calculation failure injection",
    )
    tb.ok(not out.exists(), "mapdamage calculation failure must clear stale output")
    sb.clean()
    out = sb.path("results/damage_rescaling/S1_rmdup_rescaled.bam")
    bai = sb.path("results/damage_rescaling/S1_rmdup_rescaled.bam.bai")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_RESCALED\n")
    bai.write_text("STALE_BAI\n")
    res, _ = sb.run(
        "run_mapdamage_rescaling=true",
        target="mapdamage_rescaling_cohort_S1",
        env_extra={"STUB_FAIL": "mapDamage"},
        expect=1,
        label="mapdamage rescaling failure injection",
    )
    tb.ok(not out.exists() and not bai.exists(),
          "mapdamage rescaling failure must clear stale bam/bai")

    # pmdtools: udg_type half/full, --platypus, large_ref -c indexing.
    for udg, treat in (("none", "--UDGminus"), ("half", "--UDGhalf"), ("full", "--CpG")):
        sb.clean()
        res, calls = sb.run(
            "run_pmdtools=true",
            f"udg_type={udg}",
            "large_ref=true",
            "pmdtools_platypus=true",
            target="pmdtools_cohort_S1",
            label=f"pmdtools udg={udg} platypus large_ref",
        )
        if res.returncode == 0:
            pm = tb.calls_of(calls, "pmdtools")
            tb.ok(
                pm and all(treat in c["args"] for c in pm)
                and any("--platypus" in c["args"] for c in pm),
                f"pmdtools udg={udg} treatment/platypus wrong: {tb.flattened(pm)}",
            )
            idx = [c for c in tb.calls_of(calls, "samtools")
                   if c["args"] and c["args"][0] == "index"
                   and any("S1.pmd.bam" in a for a in c["args"])]
            tb.ok(
                idx and any("-c" in c["args"] for c in idx),
                f"pmdtools large_ref=true must use samtools index -c: {tb.flattened(idx)}",
            )

    # pmdtools_masked carries the same udg/platypus/large_ref behavior.
    sb.clean()
    bed = sb.path("external-pmd2.bed").resolve()
    bed.write_text("chr1\t0\t10\n")
    res, calls = sb.run(
        "run_pmdtools=true",
        "pmdtools_reference_mask=true",
        f"pmdtools_mask_bed={bed}",
        "udg_type=half",
        "large_ref=true",
        "pmdtools_platypus=true",
        target=["mask_reference_for_pmdtools", "pmdtools_masked_cohort_S1"],
        label="pmdtools_masked udg=half platypus large_ref",
    )
    if res.returncode == 0:
        pm = tb.calls_of(calls, "pmdtools")
        idx = [c for c in tb.calls_of(calls, "samtools")
               if c["args"] and c["args"][0] == "index"
               and any("S1.pmd.bam" in a for a in c["args"])]
        tb.ok(
            pm and all("--UDGhalf" in c["args"] for c in pm)
            and any("--platypus" in c["args"] for c in pm)
            and idx and any("-c" in c["args"] for c in idx),
            "pmdtools_masked must honor udg/platypus/large_ref",
        )

    sb.clean()
    res, calls = sb.run(
        "run_pmdtools=true", "udg_type=minus",
        target="pmdtools_cohort_S1", expect=1,
        label="pmdtools invalid udg_type fail-closed",
    )
    tb.ok("unsupported udg_type 'minus'" in res.stdout,
          "pmdtools must fail fast on unsupported udg_type=minus")
    tb.ok(not tb.calls_of(calls, "pmdtools"),
          "pmdtools invalid udg_type must not invoke pmdtools")

    # sexdeterrmine single_stranded + bedfile + failure injection.
    sb.clean()
    bed = sb.path("external-sexdet.bed").resolve()
    bed.write_text("chr1\t0\t10\n")
    res, calls = sb.run(
        "run_sexdeterrmine=true",
        "single_stranded=true",
        f"sexdeterrmine_bedfile={bed}",
        samples="first:1",
        target="sexdeterrmine",
        label="sexdeterrmine single+bed",
    )
    if res.returncode == 0:
        depth_calls = [c for c in tb.calls_of(calls, "samtools")
                       if c["args"] and c["args"][0] == "depth"]
        tb.ok(
            depth_calls and "-b" in depth_calls[0]["args"]
            and depth_calls[0]["args"][depth_calls[0]["args"].index("-b") + 1] == str(bed),
            f"sexdeterrmine_bedfile must pass -b <bed>: {tb.flattened(depth_calls)}",
        )
        txt = sb.path("results/sex_determination/SexDet.txt")
        tb.ok(
            txt.exists() and any(
                line.startswith("S1_rmdup_singlestrand.bam\t")
                for line in txt.read_text().splitlines()
            ),
            "single_stranded=true must name BAMs *_rmdup_singlestrand.bam in SexDet.txt",
        )
        tb.ok(
            sb.path("results/deduplication/S1/S1_rmdup.bam").exists(),
            "single_stranded=true must keep the canonical declared BAM name",
        )
        tb.ok(
            not list(sb.path("results").rglob("*singlestrand*.bam")),
            "single_stranded=true must not emit *_singlestrand.bam files under results/",
        )

    sb.clean()
    txt = sb.path("results/sex_determination/SexDet.txt")
    js = sb.path("results/sex_determination/sexdeterrmine.json")
    txt.parent.mkdir(parents=True, exist_ok=True)
    txt.write_text("STALE_SEXDET\n")
    js.write_text("STALE_JSON\n")
    res, _ = sb.run(
        "run_sexdeterrmine=true",
        target="sexdeterrmine",
        env_extra={"STUB_FAIL": "sexdeterrmine"},
        expect=1,
        label="sexdeterrmine failure injection",
    )
    tb.ok(not txt.exists() and not js.exists(),
          "sexdeterrmine failure must clear stale SexDet.txt/json")


def typed_parameter_tests(sb):
    print("== executed typed parameter branches (bt2/circularfilter/bam_trim/angsd/multivcf/bedtools) ==")
    presets = [
        ("end-to-end", "no-preset", ""),
        ("end-to-end", "very-fast", "--very-fast"),
        ("end-to-end", "fast", "--fast"),
        ("end-to-end", "sensitive", "--sensitive"),
        ("end-to-end", "very-sensitive", "--very-sensitive"),
        ("local", "no-preset", ""),
        ("local", "very-fast", "--very-fast-local"),
        ("local", "fast", "--fast-local"),
        ("local", "sensitive", "--sensitive-local"),
        ("local", "very-sensitive", "--very-sensitive-local"),
    ]
    for align, sens, flag in presets:
        sb.clean()
        res, calls = sb.run(
            "mapper=bowtie2",
            f"bt2_alignmode={align}",
            f"bt2_sensitivity={sens}",
            target="bowtie2_cohort_S1",
            label=f"bowtie2 {align}/{sens}",
        )
        if res.returncode == 0:
            bt = tb.calls_of(calls, "bowtie2")
            args = bt[0]["args"] if bt else []
            known_presets = {
                "--very-fast", "--fast", "--sensitive", "--very-sensitive",
                "--very-fast-local", "--fast-local", "--sensitive-local",
                "--very-sensitive-local",
            }
            preset_flags = [a for a in args if a in known_presets]
            if flag:
                tb.ok(flag in args, f"bowtie2 {align}/{sens} missing {flag}: {args}")
            else:
                tb.ok(not preset_flags,
                      f"bowtie2 {align}/no-preset must not pass preset flags: {args}")

    sb.clean()
    res, calls = sb.run(
        "mapper=bowtie2",
        "skip_adapterremoval=true",
        "bt2n=1",
        "bt2l=20",
        "bt2_trim5=2",
        "bt2_trim3=3",
        "bt2_maxins=700",
        target="bowtie2_cohort_S1",
        label="bowtie2 N/L/trim/maxins",
    )
    if res.returncode == 0:
        args = tb.calls_of(calls, "bowtie2")[0]["args"]
        for flag, value in (("-N", "1"), ("-L", "20"), ("--trim5", "2"),
                            ("--trim3", "3"), ("--maxins", "700")):
            tb.ok(flag in args and args[args.index(flag) + 1] == value,
                  f"bowtie2 custom {flag} {value} missing: {args}")

    sb.clean()
    res, calls = sb.run(
        "mapper=circularmapper",
        "circulartarget=chr1",
        "circularextension=100",
        "circularfilter=true",
        target="circularmapper_cohort_S1",
        label="circularmapper filter=true",
    )
    if res.returncode == 0:
        rg = tb.calls_of(calls, "realignsamfile")
        args = rg[0]["args"] if rg else []
        tb.ok(
            "-f" in args and args[args.index("-f") + 1] == "true"
            and "-x" in args and args[args.index("-x") + 1] == "true",
            f"circularfilter=true must pass upstream '-f true -x true': {args}",
        )

    # bam_trim: udg_type/strandedness clip selection + softclip + full skip.
    trim_cases = [
        ("half", False, "11", "12", "udghalf", True,
         {"bamutils_clip_double_stranded_half_udg_left": "11",
          "bamutils_clip_double_stranded_half_udg_right": "12",
          "bamutils_softclip": "true"}),
        ("none", True, "21", "22", "udgnone", False,
         {"bamutils_clip_single_stranded_none_udg_left": "21",
          "bamutils_clip_single_stranded_none_udg_right": "22"}),
        ("half", True, "31", "32", "udghalf", False,
         {"bamutils_clip_single_stranded_half_udg_left": "31",
          "bamutils_clip_single_stranded_half_udg_right": "32"}),
    ]
    for udg, single, left, right, suffix, soft, overrides in trim_cases:
        sb.clean()
        args = ["run_trim_bam=true", f"udg_type={udg}",
                f"single_stranded={'true' if single else 'false'}"]
        args += [f"{k}={v}" for k, v in overrides.items()]
        res, calls = sb.run(
            *args,
            target="bam_trim_cohort_S1",
            label=f"bam_trim {udg}/single={single}",
        )
        if res.returncode == 0:
            out = sb.path(f"results/trimmed_bam/S1_{suffix}.trimmed.bam")
            tb.ok(out.exists() and sb.path(f"{out}.bai").exists(),
                  f"bam_trim {udg}/single={single}: output missing ({out})")
            bargs = tb.calls_of(calls, "bam")[0]["args"]
            tb.ok(
                "-L" in bargs and bargs[bargs.index("-L") + 1] == left
                and "-R" in bargs and bargs[bargs.index("-R") + 1] == right
                and (("-c" in bargs) == soft),
                f"bam_trim clip selection wrong ({udg}/single={single}): {bargs}",
            )
    sb.clean()
    res, calls = sb.run("run_trim_bam=true", "udg_type=full",
                        label="bam_trim udg_type=full skip")
    tb.ok(
        res.returncode == 0 and not tb.calls_of(calls, "bam")
        and not sb.path("results/trimmed_bam/S1_udgfull.trimmed.bam").exists(),
        "bam_trim must skip udg_type=full like upstream",
    )
    sb.clean()
    res, calls = sb.run(
        "run_trim_bam=true", "udg_type=minus",
        target="bam_trim_cohort_S1", expect=1,
        label="bam_trim invalid udg_type fail-closed",
    )
    tb.ok("unsupported udg_type 'minus'" in res.stdout,
          "bam_trim must fail fast on unsupported udg_type=minus")
    tb.ok(not tb.calls_of(calls, "bam")
          and not sb.path("results/trimmed_bam/S1_udgminus.trimmed.bam").exists(),
          "bam_trim invalid udg_type must not run trimBam or write _udgminus output")

    # write_allele_frequencies=true
    sb.clean()
    res, calls = sb.run(
        "run_genotyping=true",
        "genotyping_tool=ug",
        "run_multivcfanalyzer=true",
        "write_allele_frequencies=true",
        samples="first:2",
        target="multivcfanalyzer",
        label="multivcf write_allele_frequencies=true",
    )
    if res.returncode == 0:
        mv = tb.calls_of(calls, "multivcfanalyzer")
        margs = mv[0]["args"] if mv else []
        tb.ok("T" in margs and "F" not in margs,
              f"write_allele_frequencies=true must pass T: {margs}")

    # anno_file_is_unsorted=true
    sb.clean()
    absbed = sb.path("external-unsorted.bed").resolve()
    absbed.write_text("chr1\t0\t10\n")
    res, calls = sb.run(
        "run_bedtools_coverage=true",
        f"anno_file={absbed}",
        "anno_file_is_unsorted=true",
        target="bedtools_coverage_cohort_S1",
        label="bedtools unsorted=true",
    )
    if res.returncode == 0:
        bt = tb.calls_of(calls, "bedtools")
        tb.ok(bt and all("-sorted" not in c["args"] for c in bt),
              f"anno_file_is_unsorted=true must omit -sorted: {tb.flattened(bt)}")

    # angsd_createfasta=true with random and non-random fasta method
    for method, expected in (("random", "1"), ("majority", "2")):
        sb.clean()
        res, calls = sb.run(
            "run_genotyping=true",
            "genotyping_tool=angsd",
            "angsd_createfasta=true",
            f"angsd_fastamethod={method}",
            target="genotyping_angsd_cohort_S1",
            label=f"angsd createfasta fastamethod={method}",
        )
        if res.returncode == 0:
            aargs = tb.calls_of(calls, "angsd")[0]["args"]
            tb.ok(
                "-doFasta" in aargs
                and aargs[aargs.index("-doFasta") + 1] == expected
                and "-doCounts" in aargs and aargs[aargs.index("-doCounts") + 1] == "1",
                f"angsd_createfasta=true method={method} must pass -doFasta {expected} -doCounts 1: {aargs}",
            )


def genotyping_default_tests(sb):
    print("== executed default genotyping / bcftools auto-source tests ==")
    for tool, source in (
        ("hc", "haplotypecaller"),
        ("ug", "unifiedgenotyper"),
        ("freebayes", "freebayes"),
    ):
        sb.clean()
        res, calls = sb.run(
            "run_genotyping=true",
            f"genotyping_tool={tool}",
            target="bcftools_stats_cohort_S1",
            label=f"bcftools auto source {tool}",
        )
        if res.returncode == 0:
            stats = sb.path("results/bcftools/stats/S1.vcf.stats")
            tb.ok(
                stats.exists() and stats.read_text().startswith("BCFTOOLS|"),
                f"bcftools_stats default auto source {tool}: output missing/wrong",
            )
            bc = tb.calls_of(calls, "bcftools")
            tb.ok(
                bc and f"S1.{source}.vcf.gz" in " ".join(bc[0]["args"]),
                f"bcftools_stats auto source {tool} must consume S1.{source}.vcf.gz: {tb.flattened(bc)}",
            )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    args = ap.parse_args()
    stubbin = Path(tempfile.mkdtemp(prefix="eager-audit-stubbin-"))
    for name in tb.STUB_NAMES:
        os.symlink(tb.STUB_TOOLS, stubbin / name)
    sb = tb.Sandbox(args.engine, stubbin)
    try:
        absolute_path_tests(sb)
        mtnuc_contamination_tests(sb)
        scratch_tests(sb)
        remaining_branch_tests(sb)
        mapdamage_pmdtools_branch_tests(sb)
        typed_parameter_tests(sb)
        genotyping_default_tests(sb)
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
