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
    for p in [here] + list(here.parents):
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
    for p in [here] + list(here.parents):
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


def write(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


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
        print(f"FLAGSTAT|{rest[-1]}|0 + 0 in total")
    elif sub == "view":
        bam = next((a for a in rest if a.endswith(".bam")), None)
        if bam is None:
            pos = positional(rest, {"-@", "-q", "-F", "-f"})
            bam = pos[-1] if pos else "?"
        kind = "UNMAPPED" if "-f4" in rest else "FILTERED"
        print(f"VIEW_{kind}|{bam}|{' '.join(rest)}")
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
    elif sub == "mpileup":
        print("MPILEUP|" + " ".join(rest))
    else:
        print(f"stub samtools: unsupported subcommand {sub}", file=sys.stderr)
        sys.exit(1)


def do_picard(args):
    sub = next((a for a in args if a in ("CreateSequenceDictionary", "MarkDuplicates")), None)
    if sub == "CreateSequenceDictionary":
        src = opt_value(args, ["R", "R="]) or ""
        if src.endswith("="):
            src = ""
        src = next((a.split("=", 1)[1] for a in args if a.startswith("R=")), None) or src
        out = next((a.split("=", 1)[1] for a in args if a.startswith("O=")), None)
        write(out, f"DICT|{src}\n")
    elif sub == "MarkDuplicates":
        inp = next((a.split("=", 1)[1] for a in args if a.startswith("INPUT=")), "")
        out = next((a.split("=", 1)[1] for a in args if a.startswith("OUTPUT=")), "")
        met = next((a.split("=", 1)[1] for a in args if a.startswith("METRICS_FILE=")), "")
        write(out, f"MARKDUP|{inp}\n")
        write(met, f"METRICS|{inp}\n")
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
    ext = opt_value(args, ["-e"])
    src = opt_value(args, ["-i"])
    target = opt_value(args, ["-s"])
    out = f"{Path(src).name}_{ext}_elongated"
    write(out, f"ELONGATED|{src}|{target}|{ext}\n")


def do_realignsamfile(args):
    src = opt_value(args, ["-i"])
    write("tmp_realigned.bam", f"REALIGNED|{src}\n")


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
        write(f"{base}.{part}", f"{part}|{base}|{marker}|{first_line(f2) if f2 else '?'}\n")
    skip_part = stub_env("STUB_AR_SKIP_PART")
    if skip_part:
        t = Path(f"{base}.{skip_part}")
        if t.exists():
            t.unlink()
    write(f"{base}.settings", json.dumps(args) + "\n")


def do_adapterremoval_fixprefix(args):
    sys.stdout.write(Path(args[-1]).read_text())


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
                if f.endswith(".gz"):
                    dst = Path(f[:-3])
                else:
                    dst = Path(f + ".uncompressed")
                dst.write_bytes(src.read_bytes())
                if src.exists():
                    src.unlink()
            else:
                dst = Path(f + ".gz")
                dst.write_bytes(src.read_bytes())
                if src.exists():
                    src.unlink()
    else:
        sys.stdout.buffer.write(sys.stdin.buffer.read())


def do_fastp(args):
    i1 = opt_value(args, ["--in1"])
    i2 = opt_value(args, ["--in2"])
    o1 = opt_value(args, ["--out1"])
    o2 = opt_value(args, ["--out2"])
    js = opt_value(args, ["--json"])
    write(o1, f"FASTP|{i1}|{i2}\n")
    if o2:
        write(o2, f"FASTP|{i2}|{i1}\n")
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


def do_extract_map_reads(args):
    bam = args[0]
    fq1 = args[1]
    fq2 = opt_value(args, ["-rev"])
    of = opt_value(args, ["-of"])
    orv = opt_value(args, ["-or"])
    mode = opt_value(args, ["-m"])
    write(of, f"HOSTREMOVED_FWD|{bam}|{fq1}|{mode}\n")
    write(orv, f"HOSTREMOVED_REV|{bam}|{fq2}|{mode}\n")


def do_pileupcaller(args):
    try:
        sys.stdin.read()
    except Exception:
        pass
    prefix = opt_value(args, ["-e"]) or "pileupcaller.double"
    for ext in ("snp", "eigenstratgeno", "geno", "sites", "ind"):
        write(f"{prefix}.{ext}", f"PILEUPCALLER|{ext}|{' '.join(args)}\n")


def do_eigenstrat(args):
    print("S1 10 20\nS2 12 20")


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
    "extract_map_reads.py": do_extract_map_reads,
    "pileupCaller": do_pileupcaller,
    "eigenstrat_snp_coverage": do_eigenstrat,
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
