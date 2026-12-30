#!/usr/bin/env python3
"""Deterministic boundary stubs for the executed branch tests.

Invoked through symlinks named after each external tool (see
test/test_branches.py). Every invocation is appended to $STUB_LOG as a JSON
line so tests can assert the exact arguments and inputs. The stubs write the
declared outputs with deterministic marker content; they do NOT implement the
real bioinformatics algorithms. Setting STUB_FAIL=<tool[,tool...]> makes the
named tool(s) exit 1 (failure-injection tests). STUB_AR_SKIP_PART=<part>
removes one AdapterRemoval part to verify fail-closed concatenation.
"""
import gzip
import json
import os
import re
import sys
from pathlib import Path

TOOL = Path(sys.argv[0]).name
ARGS = sys.argv[1:]


def stub_env(key):
    val = os.environ.get(key)
    if val is not None:
        return val
    here = Path.cwd()
    search = [here] + list(here.parents) + [Path(sys.argv[0]).parent]
    for p in search:
        marker = p / ".eager_stub_env.json"
        try:
            if marker.exists():
                data = json.loads(marker.read_text(encoding="utf-8"))
                if key in data:
                    return data[key]
        except (OSError, ValueError):
            pass
    return None


def log_path():
    path = stub_env("STUB_LOG")
    if path:
        return path
    here = Path.cwd()
    search = [here] + list(here.parents) + [Path(sys.argv[0]).parent]
    for p in search:
        marker = p / ".eager_stub_log"
        try:
            if marker.exists():
                return marker.read_text(encoding="utf-8").strip()
        except OSError:
            pass
    return None


def log(extra=None):
    path = log_path()
    if not path:
        return
    rec = {"tool": TOOL, "args": ARGS, "cwd": os.getcwd()}
    if extra:
        rec.update(extra)
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec) + "\n")


def maybe_fail():
    fails = [x.strip() for x in (stub_env("STUB_FAIL") or "").split(",") if x.strip()]
    tool_hit = TOOL in fails or any(TOOL.startswith(f + "_") for f in fails)
    arg_needle = stub_env("STUB_FAIL_ARGS") or ""
    if tool_hit and (not arg_needle or arg_needle in " ".join(ARGS)):
        log({"failed": True})
        print(f"stub {TOOL}: injected failure", file=sys.stderr)
        sys.exit(int(stub_env("STUB_FAIL_CODE") or "1"))


def first_line(path):
    try:
        if str(path).endswith(".gz"):
            try:
                with gzip.open(path, "rt", errors="replace") as fh:
                    return fh.readline().strip()
            except OSError:
                pass
        return Path(path).read_text(errors="replace").splitlines()[0].strip()
    except Exception:
        return f"<unreadable:{path}>"


def opt_value(args, names):
    for i, a in enumerate(args):
        if a in names and i + 1 < len(args):
            return args[i + 1]
        for n in names:
            if a.startswith(n + "="):
                return a.split("=", 1)[1]
    return None


def require_bai(path, tool):
    """Fail like real indexed-BAM consumers when the adjacent .bai is absent."""
    bai = Path(str(path) + ".bai")
    if not bai.exists() or bai.stat().st_size == 0:
        print(f"stub {tool}: BAM index missing/empty {bai}", file=sys.stderr)
        sys.exit(1)


def write(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def write_gz(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(p, "wt", encoding="utf-8") as fh:
        fh.write(text)


def read_maybe_gz(path):
    data = Path(path).read_bytes()
    try:
        return gzip.decompress(data).decode("utf-8", "replace")
    except Exception:
        return data.decode("utf-8", "replace")


def positional(args, value_opts):
    out = []
    skip = False
    for a in args:
        if skip:
            skip = False
            continue
        if a in value_opts:
            skip = True
            continue
        if a.startswith("-") and a != "-":
            continue
        out.append(a)
    return out


def do_rename(args):
    if len(args) < 2:
        sys.exit(1)
    pat, files = args[0], args[1:]
    m = re.match(r"s/(.*)/(.*)/(g?)$", pat)
    if not m:
        sys.exit(1)
    rx, rep = m.group(1), m.group(2)
    for f in files:
        if not Path(f).exists():
            print(f"rename: {f}: No such file", file=sys.stderr)
            sys.exit(1)
        new = re.sub(rx, rep, f)
        if new != f:
            os.rename(f, new)


def do_fastqc(args):
    outdir = opt_value(args, ["-o"]) or "."
    files = positional(args, {"-t", "-o"})
    for f in files:
        base = Path(f).name
        for suf in (".fastq.gz", ".fq.gz", ".gz"):
            if base.endswith(suf):
                base = base[: -len(suf)]
                break
        write(Path(outdir) / f"{base}_fastqc.zip", f"FASTQC_ZIP|{f}\n")
        write(Path(outdir) / f"{base}_fastqc.html", f"FASTQC_HTML|{f}\n")


def do_samtools(args):
    sub = args[0]
    rest = args[1:]
    if sub == "faidx":
        f = rest[-1]
        write(f + ".fai", f"FAI|{f}\n")
    elif sub == "index":
        pos = positional(rest, set())
        bam = pos[0]
        out = pos[1] if len(pos) > 1 else bam + ".bai"
        write(out, f"BAI|{bam}|{' '.join(rest)}\n")
    elif sub == "sort":
        out = opt_value(rest, ["-o"])
        pos = positional(rest, {"-@", "-o", "-O", "-m", "-T"})
        src = pos[0] if pos and pos[0] != "-" else None
        data = Path(src).read_text(errors="replace") if src and Path(src).exists() else sys.stdin.read()
        if out:
            write(out, data)
        else:
            sys.stdout.write(data)
    elif sub == "flagstat":
        bam = rest[-1]
        if stub_env("STUB_FLAGSTAT_BAD") == "1":
            print("not a samtools flagstat report")
            return
        if "filtered" in bam:
            print("50 + 0 in total (QC-passed reads + QC-failed reads)")
            print("0 + 0 secondary")
            print("0 + 0 supplementary")
            print("0 + 0 duplicates")
            print("30 + 0 mapped (60.00% : N/A)")
            print("20 + 0 unmapped")
        else:
            print("100 + 0 in total (QC-passed reads + QC-failed reads)")
            print("0 + 0 secondary")
            print("0 + 0 supplementary")
            print("0 + 0 duplicates")
            print("60 + 0 mapped (60.00% : N/A)")
            print("40 + 0 unmapped")
    elif sub == "view":
        if "-H" in rest:
            print("@HD\tVN:1.6\tSO:coordinate")
            print("@SQ\tSN:chr1\tLN:1800")
            print("@SQ\tSN:chr2\tLN:700")
            mt_name = stub_env("STUB_BAM_MT_NAME")
            if stub_env("STUB_BAM_HAS_MT") == "1" or mt_name:
                print(f"@SQ\tSN:{mt_name or 'MT'}\tLN:16569")
            return
        if "-Sb" in rest:
            sys.stdout.write(sys.stdin.read())
            return
        bam = next((a for a in rest if a.endswith(".bam")), None)
        if bam is None:
            pos = positional(rest, {"-@", "-q", "-F", "-f"})
            bam = pos[-1] if pos else "?"
        kind = "UNMAPPED" if "-f4" in rest else "FILTERED"
        print(f"VIEW_{kind}|{bam}|{' '.join(rest)}")
    elif sub == "calmd":
        print("CALMD|" + "|".join(rest))
    elif sub == "depth":
        bamlist = opt_value(rest, ["-f"])
        bed = opt_value(rest, ["-b"])
        if not bamlist or not Path(bamlist).exists():
            print(f"stub samtools depth: -f bamlist missing {bamlist}", file=sys.stderr)
            sys.exit(1)
        names = [x.strip() for x in Path(bamlist).read_text().splitlines() if x.strip()]
        if not names or any(not Path(n).exists() for n in names):
            print(f"stub samtools depth: invalid BAM list {names}", file=sys.stderr)
            sys.exit(1)
        if bed and not Path(bed).exists():
            print(f"stub samtools depth: BED missing {bed}", file=sys.stderr)
            sys.exit(1)
        if "-aa" not in rest or "-q30" not in rest or "-Q30" not in rest:
            print(f"stub samtools depth: unexpected flags {' '.join(rest)}", file=sys.stderr)
            sys.exit(1)
        print("1\t100" + "\t1" * len(names))
        print("X\t100" + "\t1" * len(names))
        print("Y\t100" + "\t0" * len(names))
    elif sub == "fastq":
        try:
            sys.stdin.read()
        except Exception:
            pass
        f1 = opt_value(rest, ["-1"])
        f2 = opt_value(rest, ["-2"])
        if f1 and f1 != "/dev/null":
            write(f1, "FASTQ_CONVERT|R1\n")
        if f2 and f2 != "/dev/null":
            write(f2, "FASTQ_CONVERT|R2\n")
        if not f1 and not f2:
            print("FASTQ_UNMAPPED|" + " ".join(rest))
    elif sub == "collate":
        pos = positional(rest, {"-@", "-O"})
        bam = pos[0] if pos else "?"
        print(f"COLLATED|{bam}")
    elif sub == "quickcheck":
        pos = positional(rest, set())
        if not pos:
            print("stub samtools quickcheck: no BAM files", file=sys.stderr)
            sys.exit(1)
        for f in pos:
            if not f.endswith(".bam") or not Path(f).exists() or Path(f).stat().st_size == 0:
                print(f"stub samtools quickcheck: bad BAM {f}", file=sys.stderr)
                sys.exit(1)
    elif sub == "mpileup":
        ref = opt_value(rest, ["-f"])
        if not ref or not Path(ref).exists():
            print(f"stub samtools mpileup: reference missing {ref}", file=sys.stderr)
            sys.exit(1)
        bed = opt_value(rest, ["-l"])
        if bed and not Path(bed).exists():
            print(f"stub samtools mpileup: bed missing {bed}", file=sys.stderr)
            sys.exit(1)
        # Positional arguments must be BAM files; reference FASTA/FAI passed
        # as positionals would fail in real samtools ("Exec format error").
        bams = []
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
            bams.append(a)
        if not bams:
            print("stub samtools mpileup: no positional BAM inputs", file=sys.stderr)
            sys.exit(1)
        for b in bams:
            if not b.endswith(".bam") or not Path(b).exists():
                print(f"stub samtools mpileup: positional input is not a valid BAM: {b}",
                      file=sys.stderr)
                sys.exit(1)
            require_bai(b, "samtools mpileup")
        print("MPILEUP|ref=" + ref + "|bams=" + ",".join(bams) + "|" + " ".join(rest))
    else:
        print(f"stub samtools: unsupported subcommand {sub}", file=sys.stderr)
        sys.exit(1)


def do_picard(args):
    sub = next((a for a in args if a in ("CreateSequenceDictionary", "MarkDuplicates", "AddOrReplaceReadGroups")), None)
    if sub == "CreateSequenceDictionary":
        src = next((a.split("=", 1)[1] for a in args if a.startswith("R=")), None) or ""
        out = next((a.split("=", 1)[1] for a in args if a.startswith("O=")), None)
        write(out, f"DICT|{src}\n")
    elif sub == "MarkDuplicates":
        inp = next((a.split("=", 1)[1] for a in args if a.startswith("INPUT=")), "")
        out = next((a.split("=", 1)[1] for a in args if a.startswith("OUTPUT=")), "")
        met = next((a.split("=", 1)[1] for a in args if a.startswith("METRICS_FILE=")), "")
        write(out, f"MARKDUP|{inp}\n")
        write(met, f"METRICS|{inp}\n")
    elif sub == "AddOrReplaceReadGroups":
        inp = next((a.split("=", 1)[1] for a in args if a.startswith("I=")), "")
        out = next((a.split("=", 1)[1] for a in args if a.startswith("O=")), "")
        if inp and not Path(inp).exists():
            print(f"stub picard AddOrReplaceReadGroups: input missing {inp}", file=sys.stderr)
            sys.exit(1)
        if inp:
            require_bai(inp, "picard AddOrReplaceReadGroups")
        write(out, f"ADDORREPLACEREADGROUPS|{inp}|{' '.join(args)}\n")
    else:
        print("stub picard: unsupported subcommand", file=sys.stderr)
        sys.exit(1)


def do_bwa(args):
    sub = args[0]
    rest = args[1:]
    if sub == "index":
        ref = rest[-1]
        for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            write(ref + ext, f"BWA_INDEX|{ref}|{ext}\n")
    elif sub == "aln":
        out = opt_value(rest, ["-f"])
        pos = positional(rest, {"-t", "-n", "-l", "-k", "-o", "-f"})
        ref, read = pos[0], pos[1]
        write(out, f"SAI|{ref}|{read}\n")
    elif sub == "samse":
        pos = positional(rest, {"-r"})
        ref, sai, read = pos[0], pos[1], pos[2]
        print(f"SAMSE|{ref}|{sai}|{read}")
    elif sub == "sampe":
        pos = positional(rest, {"-r"})
        ref, r1sai, r2sai, r1, r2 = pos[0], pos[1], pos[2], pos[3], pos[4]
        print(f"SAMPE|{ref}|{r1}|{r2}")
    elif sub == "mem":
        pos = positional(rest, {"-t", "-R", "-K", "-k"})
        ref, reads = pos[0], pos[1:]
        print(f"MEM|{ref}|{'|'.join(reads)}")
    else:
        print(f"stub bwa: unsupported subcommand {sub}", file=sys.stderr)
        sys.exit(1)


def do_bowtie2_build(args):
    ref, prefix = args[0], args[1]
    for ext in ("1", "2", "3", "4"):
        write(f"{prefix}.{ext}.bt2", f"BT2_INDEX|{ref}|{ext}\n")
    for ext in ("1", "2"):
        write(f"{prefix}.rev.{ext}.bt2", f"BT2_INDEX|{ref}|rev{ext}\n")


def do_bowtie2(args):
    x = opt_value(args, ["-x"])
    u = opt_value(args, ["-U"])
    r1 = opt_value(args, ["-1"])
    r2 = opt_value(args, ["-2"])
    rg = opt_value(args, ["--rg-id"])
    print(f"BT2_ALIGN|{x}|U={u}|1={r1}|2={r2}|rg={rg}", file=sys.stderr)
    print(f"BT2_ALIGN|{x}|U={u}|1={r1}|2={r2}|rg={rg}")


def do_circulargenerator(args):
    # Real circularmapper 1.93.5 CircularGenerator.java matches -s against
    # sequence names with String.contains (substring, not exact ID): target
    # chr1 matches chr10, and ALL substring-matching sequences are elongated
    # and listed in the marker (one name per line, in FASTA order). A
    # matched sequence shorter than -e aborts like the Java tool. On a
    # missing target the real tool STILL exits 0 and writes an unmodified
    # FASTA copy plus an empty marker.
    ext = opt_value(args, ["-e"])
    src = opt_value(args, ["-i"])
    target = opt_value(args, ["-s"])
    src_path = Path(src)
    out = f"{src_path.stem}_{ext}{src_path.suffix}"
    marker = f"{src_path.name}_{ext}_elongated"
    if not src_path.exists():
        print(f"stub circulargenerator: input missing {src}", file=sys.stderr)
        sys.exit(1)
    try:
        ext_n = int(ext)
    except (TypeError, ValueError):
        print(f"stub circulargenerator: invalid extension {ext}", file=sys.stderr)
        sys.exit(1)
    records = []
    cur_header = None
    cur_seq = []
    for line in src_path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if cur_header is not None:
                records.append((cur_header, "".join(cur_seq)))
            cur_header = line
            cur_seq = []
        elif cur_header is not None:
            cur_seq.append(line.strip())
    if cur_header is not None:
        records.append((cur_header, "".join(cur_seq)))
    if not records:
        print(f"stub circulargenerator: no FASTA records in {src}", file=sys.stderr)
        sys.exit(1)
    matched = []
    out_records = []
    for header, seq in records:
        fields = header[1:].split()
        name = fields[0] if fields else ""
        if target and target in name:
            if len(seq) < ext_n:
                print("stub circulargenerator: You cannot extend your sequence with a value longer than your actual sequence.",
                      file=sys.stderr)
                sys.exit(1)
            matched.append(name)
            out_records.append(f"{header}\n{seq}{seq[:ext_n]}\n")
        else:
            out_records.append(f"{header}\n{seq}\n")
    if matched:
        write(out, "".join(out_records))
        write(marker, "".join(name + "\n" for name in matched))
    else:
        # Reproduce the real tool: exit 0, unmodified FASTA copy, empty marker.
        write(out, src_path.read_text(errors="replace"))
        write(marker, "")


def do_realignsamfile(args):
    # Real RealignSAMFile derives its changed-sequence list from the marker
    # <absolute reference passed to -r>_<ext>_elongated. A missing/empty
    # marker silently skips header shortening/splitting in the Java tool;
    # the stub fails instead so tests catch marker-contract regressions.
    src = opt_value(args, ["-i"])
    ref = opt_value(args, ["-r"])
    ext = opt_value(args, ["-e"])
    if not src or not Path(src).exists():
        print(f"stub realignsamfile: input missing {src}", file=sys.stderr)
        sys.exit(1)
    if not ref:
        print("stub realignsamfile: missing -r reference", file=sys.stderr)
        sys.exit(1)
    ref_abs = str(Path(ref).resolve())
    marker = Path(f"{ref_abs}_{ext}_elongated")
    if not marker.exists() or marker.stat().st_size == 0:
        print(f"stub realignsamfile: missing/empty changed-sequence marker {marker}",
              file=sys.stderr)
        sys.exit(1)
    changed = marker.read_text(encoding="utf-8").split()
    write("tmp_realigned.bam",
          f"REALIGNED|ref={ref_abs}|ext={ext}|changed={','.join(changed)}|input={src}\n")


def do_adapterremoval(args):
    f1 = opt_value(args, ["--file1"])
    f2 = opt_value(args, ["--file2"])
    base = opt_value(args, ["--basename"])
    marker = first_line(f1) if f1 else "?"
    parts = [
        "collapsed.gz",
        "collapsed.truncated.gz",
        "singleton.truncated.gz",
        "pair1.truncated.gz",
        "pair2.truncated.gz",
    ]
    for part in parts:
        write_gz(f"{base}.{part}", f"{part}|{base}|{marker}|{first_line(f2) if f2 else '?'}\n")
    skip_part = stub_env("STUB_AR_SKIP_PART")
    if skip_part:
        t = Path(f"{base}.{skip_part}")
        if t.exists():
            t.unlink()
    write(f"{base}.settings", json.dumps(args) + "\n")


def do_adapterremoval_fixprefix(args):
    sys.stdout.write(read_maybe_gz(args[-1]))


def do_pigz(args):
    files = [a for a in args if not a.startswith("-") and not a.isdigit()]
    # -p <n> value is a bare digit; remove it by value position.
    cleaned = []
    skip = False
    for a in args:
        if skip:
            skip = False
            continue
        if a in ("-p", "-b", "-l"):
            skip = True
            continue
        if not a.startswith("-"):
            cleaned.append(a)
    files = cleaned
    if files:
        for f in files:
            src = Path(f)
            if "-d" in args:
                dst = Path(f[:-3]) if f.endswith(".gz") else Path(f + ".uncompressed")
                data = gzip.decompress(src.read_bytes()) if f.endswith(".gz") else src.read_bytes()
                dst.write_bytes(data)
                if src.exists():
                    src.unlink()
            else:
                dst = Path(f + ".gz")
                with gzip.open(dst, "wb") as fh:
                    fh.write(src.read_bytes())
                if src.exists():
                    src.unlink()
    else:
        data = sys.stdin.buffer.read()
        if "-d" in args:
            sys.stdout.buffer.write(gzip.decompress(data))
        else:
            sys.stdout.buffer.write(gzip.compress(data))


def do_fastp(args):
    i1 = opt_value(args, ["--in1"])
    i2 = opt_value(args, ["--in2"])
    o1 = opt_value(args, ["--out1"])
    o2 = opt_value(args, ["--out2"])
    js = opt_value(args, ["--json"])
    write_gz(o1, f"FASTP|{i1}|{i2}\n")
    if o2:
        write_gz(o2, f"FASTP|{i2}|{i1}\n")
    if js:
        write(js, json.dumps(args) + "\n")


def do_preseq(args):
    out = opt_value(args, ["-o"])
    write(out, "PRESEQ|" + " ".join(args) + f"|input={args[-1]}\n")


def do_dedup(args):
    inp = opt_value(args, ["-i"])
    base = Path(inp).name
    if base.endswith(".bam"):
        base = base[:-4]
    write(f"{base}_rmdup.bam", f"DEDUP|{inp}|{' '.join(args)}\n")
    write(f"{base}.hist", f"HIST|{inp}\n")
    write(f"{base}.dedup.json", json.dumps(args) + "\n")
    write("dedup_tool.log", f"dedup log for {inp}\n")


def do_damageprofiler(args):
    bam = opt_value(args, ["-i"])
    outdir = opt_value(args, ["-o"]) or "."
    base = Path(bam).name
    if base.endswith(".bam"):
        base = base[:-4]
    d = Path(outdir) / base
    for name in (
        "dmgprof.json",
        "lgdistribution.txt",
        "misincorporation.txt",
        "5pCtoT_freq.txt",
        "3pGtoA_freq.txt",
        "5p_freq_misincorporations.txt",
        "3p_freq_misincorporations.txt",
    ):
        write(d / name, f"DAMAGE|{bam}|{name}\n")


def do_qualimap(args):
    bam = opt_value(args, ["-bam"])
    outdir = opt_value(args, ["-outdir"])
    write(Path(outdir) / "qualimapReport.html", f"QUALIMAP|{bam}\n")


def do_multiqc(args):
    write("multiqc_report.html", "MULTIQC|" + " ".join(args) + "\n")
    write("multiqc_data/multiqc_general_stats.txt", "MULTIQC_DATA\n")
    write("multiqc_plots/plot.png", "MULTIQC_PLOT\n")


def do_pileupcaller(args):
    snp = opt_value(args, ["-f"])
    if snp and not Path(snp).exists():
        print(f"stub pileupCaller: SNP file missing {snp}", file=sys.stderr)
        sys.exit(1)
    try:
        sys.stdin.read()
    except Exception:
        pass
    prefix = opt_value(args, ["-e"]) or "pileupcaller.double"
    for ext in ("snp", "geno", "ind"):
        write(f"{prefix}.{ext}", f"PILEUPCALLER|{ext}|{' '.join(args)}\n")


def do_eigenstrat(args):
    print("S1 10 20\nS2 12 20")


def do_bgzip(args):
    files = []
    skip = False
    for a in args:
        if skip:
            skip = False
            continue
        if a in ("-@", "-b", "-l"):
            skip = True
            continue
        if not a.startswith("-"):
            files.append(a)
    for f in files:
        src = Path(f)
        if not src.exists():
            print(f"stub bgzip: missing {f}", file=sys.stderr)
            sys.exit(1)
        dst = Path(f + ".gz")
        with gzip.open(dst, "wb") as fh:
            fh.write(src.read_bytes())
        src.unlink()


def do_gatk3(args):
    sub = opt_value(args, ["-T"]) or ""
    out = opt_value(args, ["-o"])
    inp = opt_value(args, ["-I"])
    if inp and not Path(inp).exists():
        print(f"stub gatk3: input missing {inp}", file=sys.stderr)
        sys.exit(1)
    if sub == "RealignerTargetCreator":
        write(out, f"INTERVALS|{inp}|{' '.join(args)}\n")
    elif sub == "IndelRealigner":
        write(out, f"REALIGNED_BAM|{inp}|{' '.join(args)}\n")
    elif sub == "UnifiedGenotyper":
        write(out, f"VCF|UG|{inp}|{' '.join(args)}\n")
    else:
        print(f"stub gatk3: unsupported subcommand {sub}", file=sys.stderr)
        sys.exit(1)


def do_gatk(args):
    out = opt_value(args, ["-O"])
    inp = opt_value(args, ["-I"])
    if "HaplotypeCaller" in args and inp:
        if not Path(inp).exists():
            print(f"stub gatk: input missing {inp}", file=sys.stderr)
            sys.exit(1)
        require_bai(inp, "gatk HaplotypeCaller")
    write(out, f"VCF|HC|{inp}|{' '.join(args)}\n")


def do_freebayes(args):
    ref = opt_value(args, ["-f"])
    if not ref or not Path(ref).exists():
        print(f"stub freebayes: reference missing {ref}", file=sys.stderr)
        sys.exit(1)
    pos = positional(args, {"-f", "-p", "-C", "-g"})
    bam = pos[-1] if pos else "?"
    if bam and not Path(bam).exists():
        print(f"stub freebayes: input missing {bam}", file=sys.stderr)
        sys.exit(1)
    if bam:
        require_bai(bam, "freebayes")
    print(f"VCF|FREEBAYES|{bam}|ref={ref}|{' '.join(args)}")


def do_angsd(args):
    out = opt_value(args, ["-out"])
    if "-i" in args and "-bam" not in args:
        bam = opt_value(args, ["-i"])
        region = opt_value(args, ["-r"])
        if not bam or not Path(bam).exists():
            print(f"stub angsd counts: BAM missing {bam}", file=sys.stderr)
            sys.exit(1)
        require_bai(bam, "angsd counts")
        if "1" not in args or "-doCounts" not in args or "-iCounts" not in args:
            print(f"stub angsd counts: expected -doCounts 1 -iCounts 1: {args}", file=sys.stderr)
            sys.exit(1)
        write_gz(f"{out}.icnts.gz", f"ANGSD_ICNTS|{bam}|region={region}|{' '.join(args)}\n")
        return
    bamfile = opt_value(args, ["-bam"])
    if not bamfile or not Path(bamfile).exists():
        print(f"stub angsd: bam filelist missing {bamfile}", file=sys.stderr)
        sys.exit(1)
    bamlist = Path(bamfile).read_text()
    bans = [line.strip() for line in bamlist.splitlines() if line.strip()]
    if not bans:
        print(f"stub angsd: empty bam filelist {bamfile}", file=sys.stderr)
        sys.exit(1)
    for bam in bans:
        if not Path(bam).exists():
            print(f"stub angsd: BAM in filelist missing {bam}", file=sys.stderr)
            sys.exit(1)
        require_bai(bam, "angsd")
    write(f"{out}.arg", f"ANGSD_ARG|{out}|filelist={bamfile}|{bamlist.strip()}|{' '.join(args)}\n")
    write_gz(f"{out}.glf.gz", f"ANGSD_GLF|{out}|filelist={bamfile}\n")


def do_vcf2genome(args):
    draft = opt_value(args, ["-draft"])
    draftname = opt_value(args, ["-draftname"]) or "sample"
    vcf = opt_value(args, ["-in"])
    ref = opt_value(args, ["-ref"])
    refmod = opt_value(args, ["-refMod"])
    unc = opt_value(args, ["-uncertain"])
    if not vcf or not Path(vcf).exists():
        print(f"stub vcf2genome: VCF missing in cwd: {vcf}", file=sys.stderr)
        sys.exit(1)
    if ref and not Path(ref).exists():
        print(f"stub vcf2genome: reference missing: {ref}", file=sys.stderr)
        sys.exit(1)
    vcf_text = Path(vcf).read_text(errors="replace").splitlines()[0]
    write(draft, f">{draftname}\nCONSENSUS|{vcf_text}\n")
    write(refmod, f">{draftname}_refmod\nREFMOD|{vcf_text}\n")
    write(unc, f">{draftname}_uncertainty\nUNCERTAIN|{vcf_text}\n")


def do_multivcfanalyzer(args):
    vcfs = [a for a in args if a.endswith(".vcf")]
    if not vcfs:
        print("stub multivcfanalyzer: no *.vcf files in cwd", file=sys.stderr)
        sys.exit(1)
    contents = []
    for v in vcfs:
        if not Path(v).exists():
            print(f"stub multivcfanalyzer: missing {v}", file=sys.stderr)
            sys.exit(1)
        first = Path(v).read_text(errors="replace").splitlines()[0]
        contents.append(f"{v}={first}")
    marker = "|".join(contents)
    write("fullAlignment.fasta", f">full\nFULL|{marker}\n")
    write("info.txt", f"INFO|{marker}\n")
    write("snpAlignment.fasta", f">snp\nSNPALN|{marker}\n")
    write("snpAlignmentIncludingRefGenome.fasta", f">snp_ref\nSNPALNREF|{marker}\n")
    write("snpStatistics.tsv", f"SNPSTATS|{marker}\n")
    write("snpTable.tsv", f"SNPTABLE|{marker}\n")
    write("snpTableForSnpEff.tsv", f"SNPEFF|{marker}\n")
    write("snpTableWithUncertaintyCalls.tsv", f"UNCERTAIN|{marker}\n")
    write("structureGenotypes.tsv", f"STRUCT|{marker}\n")
    write("structureGenotypes_noMissingData-Columns.tsv", f"STRUCT2|{marker}\n")
    write("MultiVCFAnalyzer.json", json.dumps({"vcfs": vcfs}) + "\n")



def do_bcftools(args):
    print("BCFTOOLS|" + " ".join(args))


def do_mtnucratio(args):
    pos = positional(args, {"-Xmx"})
    if len(pos) < 2:
        print("stub mtnucratio: expected BAM and header", file=sys.stderr)
        sys.exit(1)
    bam, header = pos[0], pos[1]
    if not Path(bam).exists():
        print(f"stub mtnucratio: BAM missing {bam}", file=sys.stderr)
        sys.exit(1)
    mode = stub_env("STUB_MTNUC_MODE") or "ok"
    if mode == "fail":
        sys.exit(1)
    if mode == "zero":
        return
    out_txt = f"{bam}.mtnucratio"
    out_json = out_txt + "mtnuc.json"
    write(
        out_txt,
        "# of reads on mitochondrium: 2\n"
        "AVG Coverage on MT: 1.0\n"
        "# of reads on nuclear chromosomes: 5\n"
        "AVG Coverage on nuclear chromosomes: 2.0\n"
        "mt/nuc Ratio: 0.5\n",
    )
    write(
        out_json,
        json.dumps(
            {
                "metrics": {
                    "mtreads": 2,
                    "mt_cov_avg": 1.0,
                    "nucreads": 5,
                    "nuc_cov_avg": 2.0,
                    "mt_nuc_ratio": "0.5",
                },
                "metadata": {
                    "sample_name": Path(bam).name,
                    "tool_name": "mtnuccalculator",
                    "version": "0.7",
                },
            },
            indent=2,
        ),
    )


def do_contamination(args):
    icnts = opt_value(args, ["-a"])
    hapmap = opt_value(args, ["-h"])
    if not icnts or not Path(icnts).exists():
        print(f"stub contamination: counts missing {icnts}", file=sys.stderr)
        sys.exit(1)
    if not hapmap or not Path(hapmap).exists():
        print(f"stub contamination: HapMap missing {hapmap}", file=sys.stderr)
        sys.exit(1)
    mode = stub_env("STUB_CONTAM_MODE") or "ok"
    if mode == "empty":
        return
    print("We have nSNP sites: 100, total", file=sys.stderr)
    print("Method1  new_llh a:0 b:0.01 c:0.02 d:0.03 e:0.04", file=sys.stderr)
    print("Method2  new_llh a:0 b:0.05 c:0.06 d:0.07 e:0.08", file=sys.stderr)


def do_bam(args):
    if not args or args[0] != "trimBam":
        print(f"stub bam: unsupported args {args}", file=sys.stderr)
        sys.exit(1)
    if len(args) < 3 or not Path(args[1]).exists():
        print(f"stub bam: input missing {args[1:2]}", file=sys.stderr)
        sys.exit(1)
    write(args[2], f"BAMTRIM|{args[1]}|{' '.join(args[3:])}\n")


def do_bedtools(args):
    sub = args[0]
    rest = args[1:]
    if sub == "coverage":
        genome = opt_value(rest, ["-g"])
        anno = opt_value(rest, ["-a"])
        bam = opt_value(rest, ["-b"])
        for flag, val in (("-g", genome), ("-a", anno), ("-b", bam)):
            if not val or not Path(val).exists():
                print(f"stub bedtools coverage: {flag} missing {val}", file=sys.stderr)
                sys.exit(1)
        print(f"BEDTOOLS|genome={genome}|anno={anno}|bam={bam}|mean={'-mean' in rest}")
    elif sub == "maskfasta":
        fi = opt_value(rest, ["-fi"])
        bed = opt_value(rest, ["-bed"])
        fo = opt_value(rest, ["-fo"])
        for flag, val in (("-fi", fi), ("-bed", bed)):
            if not val or not Path(val).exists():
                print(f"stub bedtools maskfasta: {flag} missing {val}", file=sys.stderr)
                sys.exit(1)
        write(fo, f"MASKED|{fi}|{bed}\n")
    else:
        print(f"stub bedtools: unsupported subcommand {sub}", file=sys.stderr)
        sys.exit(1)


def do_bbduk(args):
    inp = out = None
    for a in args:
        if a.startswith("in="):
            inp = a.split("=", 1)[1]
        elif a.startswith("out="):
            out = a.split("=", 1)[1]
    if not inp or not Path(inp).exists():
        print(f"stub bbduk.sh: input missing {inp}", file=sys.stderr)
        sys.exit(1)
    write_gz(out, f"BBDUK|{inp}|{' '.join(args)}\n")
    print(f"BBDUK_STATS|{inp}", file=sys.stderr)


def do_kraken2(args):
    db = opt_value(args, ["--db"])
    out = opt_value(args, ["--output"])
    report = opt_value(args, ["--report"])
    if not db or not Path(db).is_dir():
        print(f"stub kraken2: database directory missing {db}", file=sys.stderr)
        sys.exit(1)
    if not list(Path(db).glob("*.k2d")):
        print(f"stub kraken2: database has no *.k2d files: {db}", file=sys.stderr)
        sys.exit(1)
    if not out or not report:
        print("stub kraken2: --output/--report required", file=sys.stderr)
        sys.exit(1)
    write(out, f"KRAKEN|db={db}|{' '.join(args)}\n")
    # 8-column report; kraken_parse expects reads=line[1], kmer=line[3],
    # unique=line[4], taxid=line[6].
    write(report, "100.0\t5\t5\t10\t5\tR\t123\tRoot\n")


def do_maltrun(args):
    db = opt_value(args, ["-d"])
    if not db or not Path(db).is_dir():
        print(f"stub malt-run: database missing {db}", file=sys.stderr)
        sys.exit(1)
    inputs = []
    if "-i" in args:
        for a in args[args.index("-i") + 1:]:
            if a.startswith("-"):
                break
            inputs.append(a)
    if not inputs or any(not Path(p).exists() for p in inputs):
        print(f"stub malt-run: missing input FASTQ(s): {inputs}", file=sys.stderr)
        sys.exit(1)
    write("all.rma6", f"MALT_RMA6|db={db}|inputs={','.join(inputs)}\n")
    print(f"MALT_RUN|db={db}|{' '.join(args)}", file=sys.stderr)
    print(f"MALT_RUN|db={db}|{' '.join(args)}")


def do_maltextract(args):
    outdir = opt_value(args, ["-o"]) or "results"
    taxon = opt_value(args, ["-t"])
    if not taxon or not Path(taxon).exists():
        print(f"stub MaltExtract: taxon list missing: {taxon}", file=sys.stderr)
        sys.exit(1)
    rma6 = []
    if "-i" in args:
        for a in args[args.index("-i") + 1:]:
            if a.startswith("-"):
                break
            rma6.append(a)
    if not rma6 or any(not Path(p).exists() for p in rma6):
        print(f"stub MaltExtract: missing rma6 input(s): {rma6}", file=sys.stderr)
        sys.exit(1)
    ncbi = []
    if "-r" in args:
        for a in args[args.index("-r") + 1:]:
            if a.startswith("-"):
                break
            ncbi.append(a)
    if not ncbi or any(not Path(p).exists() for p in ncbi):
        print(f"stub MaltExtract: missing NCBI file(s): {ncbi}", file=sys.stderr)
        sys.exit(1)
    Path(outdir).mkdir(parents=True, exist_ok=True)
    write(Path(outdir) / "MaltExtract.log", f"MALT_EXTRACT|{' '.join(args)}\n")


def do_postprocessing(args):
    rdir = opt_value(args, ["-r"]) or "results"
    taxon = opt_value(args, ["-n"])
    if not taxon or not Path(taxon).exists():
        print(f"stub postprocessing.AMPS.r: taxon list missing: {taxon}", file=sys.stderr)
        sys.exit(1)
    Path(rdir).mkdir(parents=True, exist_ok=True)
    write(Path(rdir) / "heatmap_overview_Wevid.pdf", f"AMPS|{rdir}|{' '.join(args)}\n")


def do_mapdamage(args):
    bam = opt_value(args, ["-i"])
    ref = opt_value(args, ["-r"])
    rescale_out = opt_value(args, ["--rescale-out"])
    if not bam or not Path(bam).exists():
        print(f"stub mapDamage: BAM missing {bam}", file=sys.stderr)
        sys.exit(1)
    if not ref or not Path(ref).exists():
        print(f"stub mapDamage: reference missing {ref}", file=sys.stderr)
        sys.exit(1)
    if rescale_out:
        write(rescale_out, f"MAPDAMAGE_RESCALED|{bam}|{' '.join(args)}\n")
    else:
        base = Path(bam).name
        if base.endswith(".bam"):
            base = base[:-4]
        write(
            Path(f"results_{base}") / "Fragmisincorporation_plot.pdf",
            f"MAPDAMAGE|{bam}|{' '.join(args)}\n",
        )


def do_pmdtools(args):
    data = sys.stdin.read()
    sys.stdout.write(f"PMDTOOLS|{' '.join(args)}|stdin={len(data)}\n")


def do_sexdeterrmine(args):
    bamlist = opt_value(args, ["-f"])
    if not bamlist or not Path(bamlist).exists():
        print(f"stub sexdeterrmine: -f bamlist missing {bamlist}", file=sys.stderr)
        sys.exit(1)
    samples = [x.strip() for x in Path(bamlist).read_text().splitlines() if x.strip()]
    if not samples or any(not Path(s).exists() for s in samples):
        print(f"stub sexdeterrmine: invalid BAM list {samples}", file=sys.stderr)
        sys.exit(1)
    depth_rows = [x for x in sys.stdin.read().splitlines() if x.strip()]
    if not depth_rows:
        print("stub sexdeterrmine: empty depth input", file=sys.stderr)
        sys.exit(1)
    print(
        "#Sample\t#SnpsAut\t#SNPsX\t#SnpsY\tNrAut\tNrX\tNrY\tx-rate\ty-rate\tErr(x-rate)\tErr(y-rate)"
    )
    data = {"Metadata": {"tool_name": "Sex.DetERRmine", "version": "1.1.2"}}
    for name in samples:
        print(f"{name}\t1\t1\t1\t1\t1\t0\t1.0\t0.0\t0.0\t0.0")
        data[name] = {
            "Snps Autosomal": 1,
            "XSnps": 1,
            "YSnps": 1,
            "NR Aut": 1,
            "NrX": 1,
            "NrY": 0,
            "RateX": 1.0,
            "RateY": 0.0,
            "RateErrX": 0.0,
            "RateErrY": 0.0,
        }
    write("sexdeterrmine.json", json.dumps(data, indent=2))


HANDLERS = {
    "rename": do_rename,
    "fastqc": do_fastqc,
    "samtools": do_samtools,
    "picard": do_picard,
    "bwa": do_bwa,
    "bowtie2-build": do_bowtie2_build,
    "bowtie2": do_bowtie2,
    "circulargenerator": do_circulargenerator,
    "realignsamfile": do_realignsamfile,
    "AdapterRemoval": do_adapterremoval,
    "AdapterRemovalFixPrefix": do_adapterremoval_fixprefix,
    "pigz": do_pigz,
    "fastp": do_fastp,
    "preseq": do_preseq,
    "dedup": do_dedup,
    "damageprofiler": do_damageprofiler,
    "qualimap": do_qualimap,
    "multiqc": do_multiqc,
    "pileupCaller": do_pileupcaller,
    "eigenstrat_snp_coverage": do_eigenstrat,
    "bgzip": do_bgzip,
    "gatk3": do_gatk3,
    "gatk": do_gatk,
    "freebayes": do_freebayes,
    "angsd": do_angsd,
    "vcf2genome": do_vcf2genome,
    "multivcfanalyzer": do_multivcfanalyzer,
    "bcftools": do_bcftools,
    "mtnucratio": do_mtnucratio,
    "contamination": do_contamination,
    "bam": do_bam,
    "bedtools": do_bedtools,
    "bbduk.sh": do_bbduk,
    "kraken2": do_kraken2,
    "malt-run": do_maltrun,
    "MaltExtract": do_maltextract,
    "postprocessing.AMPS.r": do_postprocessing,
    "mapDamage": do_mapdamage,
    "pmdtools": do_pmdtools,
    "sexdeterrmine": do_sexdeterrmine,
}


def main():
    maybe_fail()
    log()
    handler = HANDLERS.get(TOOL)
    if handler is None:
        print(f"stub_tools: no stub for {TOOL}", file=sys.stderr)
        sys.exit(127)
    handler(ARGS)


if __name__ == "__main__":
    main()
