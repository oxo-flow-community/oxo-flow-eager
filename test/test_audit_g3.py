#!/usr/bin/env python3
"""Executed regression tests for the 2026-12-20 G3 scientific audit fixes."""
import argparse
import gzip
import io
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
        tb.ok(
            pc and str(snp) in " ".join(pc[0]["args"]),
            f"pileupCaller must receive the absolute SNP path unchanged: {tb.flattened(pc)}",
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
        js = sb.path("results/mtnucratio/S1_rmdup.bam.json")
        tb.ok(
            out.exists() and "MTNUCRATIO" in out.read_text() and "MT" in out.read_text(),
            "mtnucratio declared .mtnucratio output missing/wrong",
        )
        tb.ok(
            js.exists() and '"header": "MT"' in js.read_text(),
            "mtnucratio declared .json output missing/wrong",
        )
        tb.ok(
            not sb.path("results/deduplication/S1/S1_rmdup.bam.mtnucratio").exists()
            and not sb.path("results/deduplication/S1/S1_rmdup.bam.json").exists(),
            "mtnucratio must remove adjacent input-dir outputs",
        )
        tb.ok(
            not sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratio.mini_fallback_note").exists(),
            "mtnucratio must not write the old empty mini fallback",
        )

    # Tool failure injection: stale declared outputs are removed, no fake green.
    sb.clean()
    out = sb.path("results/mtnucratio/S1_rmdup.bam.mtnucratio")
    js = sb.path("results/mtnucratio/S1_rmdup.bam.json")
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
        not sb.path("results/deduplication/S1/S1_rmdup.bam.mtnucratio").exists(),
        "mtnucratio failure must not leave adjacent outputs",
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
        "did not produce non-empty adjacent" in res.stdout,
        "mtnucratio exit-0 zero output must fail closed with a clear message",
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
        "target contig 'MT' is absent" in res.stdout,
        "mtnucratio must fail closed clearly when the MT contig is absent",
    )
    tb.ok(not out.exists() and not js.exists(),
          "missing-MT mtnucratio must not leave stale/empty outputs")

    # Multi-sample nuclear contamination: private scratch, exact one .out/sample,
    # no shared bam.filelist or temp glob leftovers.
    sb.clean()
    res, calls = sb.run(
        "run_nuclear_contamination=true",
        samples="first:2",
        jobs=2,
        label="contamination multisample",
    )
    if res.returncode == 0:
        for s in ("S1", "S2"):
            out = sb.path(f"results/nuclear_contamination/{s}_nuclear_contamination.out")
            txt = sb.path(f"results/nuclear_contamination/{s}_nuclear_contamination.txt")
            tb.ok(
                out.exists() and f"{s}_rmdup.bam" in out.read_text() and "X" in out.read_text(),
                f"contamination {s}: declared .out missing/wrong",
            )
            tb.ok(
                txt.exists() and "0.010" in txt.read_text() and "0.020" in txt.read_text(),
                f"contamination {s}: filtered .txt missing/wrong",
            )
        cc = tb.calls_of(calls, "contaminationX")
        tb.ok(
            len(cc) == 2 and len({c["cwd"] for c in cc}) == 2
            and all("eager-contam-" in c["cwd"] for c in cc),
            f"contamination must use distinct per-sample scratch dirs: {[c['cwd'] for c in cc]}",
        )
        tb.ok(
            all(not Path(c["cwd"]).exists() for c in cc),
            "contamination must remove per-sample scratch dirs after success",
        )
        tb.ok(
            all("-h" in c["args"] and c["args"][c["args"].index("-h") + 1] == "X"
                for c in cc),
            "contaminationX must receive the upstream default chrom X",
        )
        tb.ok(not sb.path("bam.filelist").exists(),
              "contamination must not write shared bam.filelist in workflow root")
        tb.ok(
            not list(sb.path("results/nuclear_contamination").glob("*.tmp.*")),
            "contamination must not leave temp files in results/",
        )

    # Failure injection removes stale output.
    sb.clean()
    out = sb.path("results/nuclear_contamination/S1_nuclear_contamination.out")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_CONTAM\n")
    res, _ = sb.run(
        "run_nuclear_contamination=true",
        target="nuclear_contamination_cohort_S1",
        env_extra={"STUB_FAIL": "contaminationX"},
        expect=1,
        label="contamination injected failure",
    )
    tb.ok(not out.exists(), "contamination failure must remove stale declared output")

    # print_nuclear_contamination no numeric rows: fail closed and remove output.
    sb.clean()
    res, _ = sb.run(
        "run_nuclear_contamination=true",
        target="print_nuclear_contamination_cohort_S1",
        env_extra={"STUB_CONTAM_MODE": "no_numeric"},
        expect=1,
        label="print contamination no numeric rows",
    )
    tb.ok(
        "no numeric contamination rows" in res.stdout,
        "print_nuclear_contamination must fail closed when no numeric rows exist",
    )
    tb.ok(
        not sb.path("results/nuclear_contamination/S1_nuclear_contamination.txt").exists(),
        "print_nuclear_contamination failure must not leave an empty declared output",
    )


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
                for c in bm),
            "bam_trim must use upstream default clip values 0/0",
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

    # endor_spy: PATH helper (no /opt/conda absolute path), real output contract.
    sb.clean()
    res, calls = sb.run(
        "run_endor_spy=true",
        target="endor_spy_cohort_S1",
        label="endor_spy PATH helper",
    )
    if res.returncode == 0:
        out = sb.path("results/endorspy/S1_endogenous_dna_mqc.json")
        tb.ok(
            out.exists() and '"id": "endorSpy"' in out.read_text(),
            "endor_spy must publish endorS.py's *_endogenous_dna_mqc.json",
        )
        ec = tb.calls_of(calls, "endorS.py")
        tb.ok(len(ec) == 1, "endor_spy must invoke endorS.py from PATH")
        tb.ok(
            ec and not Path(ec[0]["cwd"]).exists(),
            "endor_spy must remove its per-sample scratch dir after success",
        )
    sb.clean()
    res, _ = sb.run(
        "run_endor_spy=true",
        target="endor_spy_cohort_S1",
        env_extra={"STUB_ENDOR_MODE": "zero"},
        expect=1,
        label="endor_spy zero output",
    )
    tb.ok(
        not sb.path("results/endorspy/S1_endogenous_dna_mqc.json").exists(),
        "endor_spy zero output must fail closed without declared output",
    )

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
    merge_available = subprocess.run(
        ["python3", "-c", "import pandas"],
        cwd=str(sb.wd),
        env=sb.env(None, {"PYTHONNOUSERSITE": "1"}),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    ).returncode == 0
    merge_targets = ["kraken_merge"] if merge_available else []
    if not merge_available:
        print("  SKIP: kraken_merge execution requires pandas in test python3")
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
        ] + merge_targets,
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
        if merge_available:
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

    # sexdeterrmine_prep + sexdeterrmine executed with PATH stubs.
    sb.clean()
    res, calls = sb.run(
        "run_sexdeterrmine=true",
        target="sexdeterrmine_cohort_S1",
        label="sexdeterrmine",
    )
    if res.returncode == 0:
        tb.ok(
            sb.path("results/reference_genome/sexdeterrmine_prep/ploidy_targets.bed").exists(),
            "sexdeterrmine_prep output missing",
        )
        tb.ok(
            sb.path("results/sexdeterrmine/S1_sexdeterrmine.json").exists(),
            "sexdeterrmine output missing",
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
