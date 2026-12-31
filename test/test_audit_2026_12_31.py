#!/usr/bin/env python3
"""Executed regression tests for the 2026-12-31 eager audit P2 fixes.

Covers:
1. E-P2-1 Sex.DetERRmine BAM labels: upstream renames each BAM to
   ${bam.baseName}_${strandedness}strand.bam. The port reconstructs the
   upstream base from the active preprocessing route (rmdup, trimmed,
   filtered, PE.mapped, BAM pass-through input base) and strandedness.
   Every route is executed against deterministic stubs, including failure
   injection and a mutation self-test reverting the shell to the old
   simplified S1_<strand>strand.bam label.
2. E-P2-2 fastp/AdapterRemoval/post-AR/FastQC naming: upstream derives names
   from r1.baseName, retaining the fastp .pG marker and input provenance.
   Default, fastp, post-AR and fastp+post-AR paths are executed with content,
   downstream-consumer, MultiQC staging, failure/rerun injection and
   mutation self-tests reverting each naming fix.
3. E-P2-3 Java heap flags: every explicit JVM heap is derived from the full
   declared task memory with the upstream unit, and rule CPU/memory mirrors
   the upstream labels. Rendered commands are asserted at default and
   alternate memory settings (including integer GB truncation), actual stub
   invocations verify shell arithmetic, and mutation self-tests revert the
   flags to a 3/4 heap cap and prove the assertions fail.
"""
import argparse
import gzip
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

# rule -> (flag prefix, unit, value kind, expected flag count per rule instance)
JAVA_RULES = {
    "make_seq_dict": ("-Xmx", "M", "mb", 1),
    "adapter_removal": ("-Xmx", "g", "gb", 1),
    "adapter_removal_fastp": ("-Xmx", "g", "gb", 1),
    "markduplicates": ("-Xmx", "M", "mb", 1),
    "markduplicates_filtered": ("-Xmx", "M", "mb", 1),
    "dedup": ("-Xmx", "g", "gb", 1),
    "dedup_filtered": ("-Xmx", "g", "gb", 1),
    "damageprofiler": ("-Xmx", "g", "gb", 1),
    "qualimap": ("--java-mem-size=", "G", "gb", 1),
    "qualimap_trimmed": ("--java-mem-size=", "G", "gb", 1),
    "circulargenerator": ("-Xmx", "g", "gb", 1),
    "circularmapper": ("-Xmx", "g", "gb", 1),
    "picard_addorreplacereadgroups": ("-Xmx", "g", "gb", 1),
    "genotyping_ug": ("-Xmx", "g", "gb", 3),
    "genotyping_ug_keep_realign": ("-Xmx", "g", "gb", 3),
    "genotyping_ug_rg": ("-Xmx", "g", "gb", 3),
    "genotyping_ug_rg_keep_realign": ("-Xmx", "g", "gb", 3),
    "genotyping_hc": ("-Xmx", "G", "gb", 1),
    "vcf2genome": ("-Xmx", "g", "gb", 1),
    "vcf2genome_named_outfile": ("-Xmx", "g", "gb", 1),
    "multivcfanalyzer": ("-Xmx", "g", "gb", 1),
    "mtnucratio": ("-Xmx", "g", "gb", 1),
    "metagenomic_complexity_filter": ("-Xmx", "g", "gb", 1),
    "malt": ("-J-Xmx", "g", "gb", 1),
    "maltextract": ("-Xmx", "g", "gb", 1),
}

# Rule CPU/memory must mirror the upstream process label (conf/base.config).
UPSTREAM_JAVA_RESOURCES = {
    "make_seq_dict": (1, 8192),
    "adapter_removal": (2, 4096),
    "adapter_removal_fastp": (2, 4096),
    "markduplicates": (2, 4096),
    "markduplicates_filtered": (2, 4096),
    "dedup": (2, 4096),
    "dedup_filtered": (2, 4096),
    "damageprofiler": (1, 4096),
    "qualimap": (2, 4096),
    "qualimap_trimmed": (2, 4096),
    "circulargenerator": (1, 8192),
    "circularmapper": (4, 8192),
    "picard_addorreplacereadgroups": (1, 1024),
    "genotyping_ug": (2, 4096),
    "genotyping_ug_keep_realign": (2, 4096),
    "genotyping_ug_rg": (2, 4096),
    "genotyping_ug_rg_keep_realign": (2, 4096),
    "genotyping_hc": (2, 4096),
    "vcf2genome": (2, 4096),
    "vcf2genome_named_outfile": (2, 4096),
    "multivcfanalyzer": (2, 4096),
    "mtnucratio": (1, 4096),
    "metagenomic_complexity_filter": (2, 4096),
    "malt": (2, 4096),
    "maltextract": (4, 8192),
}

FLAG_RE = re.compile(
    r"(?P<prefix>-J-Xmx|-Xmx|--java-mem-size=)\$\(\(\s*(?P<expr>[^)]*?)\s*\)\)(?P<unit>[A-Za-z])"
)


def parse_memory_mb(mem):
    m = re.fullmatch(r"(\d+)([MG])", mem.strip())
    if not m:
        raise ValueError(f"unsupported memory spec: {mem!r}")
    return int(m.group(1)) * (1024 if m.group(2) == "G" else 1)


def read_rule_infos(root):
    root = Path(root)
    infos = {}
    for rel in WORKFLOW_FILES:
        text = (root / rel).read_text(encoding="utf-8")
        for part in text.split("[[rules]]")[1:]:
            m = re.search(r'^name\s*=\s*"([^"]+)"', part, re.M)
            if not m:
                continue
            name = m.group(1)
            shell_m = re.search(r"shell\s*=\s*'''(.*?)'''", part, re.S)
            res_m = re.search(r"\[rules\.resources\](.*?)(?=\n\[\[|\Z)", part, re.S)
            res = res_m.group(1) if res_m else ""
            threads_m = re.search(r"^threads\s*=\s*(\d+)", res, re.M)
            memory_m = re.search(r'^memory\s*=\s*"([^"]+)"', res, re.M)
            infos[name] = {
                "shell": shell_m.group(1) if shell_m else "",
                "threads": int(threads_m.group(1)) if threads_m else None,
                "memory": memory_m.group(1) if memory_m else None,
            }
    return infos


def eval_shell_int(expr):
    expr = expr.strip()
    if not re.fullmatch(r"[0-9+\-*/() ]+", expr):
        raise ValueError(f"unexpected arithmetic expression: {expr!r}")
    py = expr.replace("/", "//")
    return int(eval(py, {"__builtins__": {}}, {}))


def expected_heap_value(rule, infos):
    mem_mb = parse_memory_mb(infos[rule]["memory"])
    kind = JAVA_RULES[rule][2]
    return mem_mb if kind == "mb" else mem_mb // 1024


def source_heap_errors(infos):
    errs = []
    seen = set()
    for rule, (prefix, unit, kind, count) in JAVA_RULES.items():
        if rule not in infos:
            errs.append(f"missing rule {rule}")
            continue
        shell = infos[rule]["shell"]
        matches = FLAG_RE.findall(shell)
        if matches:
            seen.add(rule)
        if len(matches) != count:
            errs.append(f"{rule}: expected {count} explicit heap flag(s), got {len(matches)}: {matches}")
            continue
        mem_mb = parse_memory_mb(infos[rule]["memory"])
        want = mem_mb if kind == "mb" else mem_mb // 1024
        for pfx, expr, got_unit in matches:
            try:
                got = eval_shell_int(expr.replace("{effective_memory_mb}", str(mem_mb)))
            except ValueError as exc:
                errs.append(f"{rule}: {exc}")
                continue
            if pfx != prefix or got_unit != unit or got != want:
                errs.append(
                    f"{rule}: heap flag {pfx}({expr}){got_unit} -> {got!r} "
                    f"does not match upstream style {prefix}{want}{unit}"
                )
    extra = sorted(r for r, i in infos.items()
                   if r not in JAVA_RULES and FLAG_RE.findall(i["shell"]))
    if extra:
        errs.append(f"unexpected explicit heap flags in rules: {extra}")
    missing_rules = sorted(set(JAVA_RULES) - seen)
    if missing_rules:
        errs.append(f"rules with no explicit heap flag: {missing_rules}")
    return errs


def parse_debug_blocks(text):
    blocks = {}
    current = None
    buf = []
    for line in text.splitlines():
        m = re.match(r"^── Rule: (\S+) ──$", line)
        if m:
            if current is not None:
                blocks.setdefault(tb.base_rule_name(current), []).append("\n".join(buf))
            current = m.group(1)
            buf = []
        elif current is not None:
            buf.append(line)
    if current is not None:
        blocks.setdefault(tb.base_rule_name(current), []).append("\n".join(buf))
    return blocks


def debug_heap_errors(debug_text, infos):
    errs = []
    blocks = parse_debug_blocks(debug_text)
    for rule, (prefix, unit, kind, count) in JAVA_RULES.items():
        instances = blocks.get(rule, [])
        if not instances:
            errs.append(f"{rule}: no expanded rule block in debug output")
            continue
        want = expected_heap_value(rule, infos)
        for idx, block in enumerate(instances):
            matches = FLAG_RE.findall(block)
            if len(matches) != count:
                errs.append(f"{rule}[{idx}]: expected {count} rendered heap flag(s), got {len(matches)}")
                continue
            for pfx, expr, got_unit in matches:
                try:
                    got = eval_shell_int(expr)
                except ValueError as exc:
                    errs.append(f"{rule}[{idx}]: {exc}")
                    continue
                if pfx != prefix or got_unit != unit or got != want:
                    errs.append(
                        f"{rule}[{idx}]: rendered {pfx}({expr}){got_unit} -> {got!r}, "
                        f"expected {prefix}{want}{unit}"
                    )
    return errs


def run_debug(sb):
    proc = subprocess.run(
        [sb.engine, "debug", "main.oxoflow"],
        cwd=str(sb.wd), env=sb.env(None),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True, timeout=120,
    )
    return proc.returncode, proc.stdout


def save_workflow_files(sb):
    return {rel: sb.path(rel).read_text(encoding="utf-8") for rel in WORKFLOW_FILES}


def restore_workflow_files(sb, saved):
    for rel, text in saved.items():
        sb.path(rel).write_text(text, encoding="utf-8")


def set_rule_memory_in_dir(root, memories):
    root = Path(root)
    changed = set()
    for rel in WORKFLOW_FILES:
        p = root / rel
        parts = p.read_text(encoding="utf-8").split("[[rules]]")
        out = [parts[0]]
        for part in parts[1:]:
            m = re.search(r'^name\s*=\s*"([^"]+)"', part, re.M)
            if m and m.group(1) in memories:
                new_part = re.sub(
                    r'^memory\s*=\s*"[^"]*"',
                    f'memory = "{memories[m.group(1)]}"',
                    part, count=1, flags=re.M,
                )
                if new_part != part:
                    changed.add(m.group(1))
                part = new_part
            out.append(part)
        p.write_text("[[rules]]".join(out), encoding="utf-8")
    return changed


def mutate_old_heap_in_dir(root):
    root = Path(root)
    n = 0
    for rel in WORKFLOW_FILES:
        p = root / rel
        s = p.read_text(encoding="utf-8")
        before = s
        s = s.replace("-Xmx$(( {effective_memory_mb} ))M",
                      "-Xmx$(( {effective_memory_mb} * 3 / 4 ))m")
        s = s.replace("-Xmx$(( {effective_memory_mb} / 1024 ))g",
                      "-Xmx$(( {effective_memory_mb} * 3 / 4 ))m")
        s = s.replace("-Xmx$(( {effective_memory_mb} / 1024 ))G",
                      "-Xmx$(( {effective_memory_mb} * 3 / 4 ))m")
        s = s.replace("--java-mem-size=$(( {effective_memory_mb} / 1024 ))G",
                      "--java-mem-size=$(( {effective_memory_mb} * 3 / 4 ))M")
        if s != before:
            n += s.count("* 3 / 4") - before.count("* 3 / 4")
            p.write_text(s, encoding="utf-8")
    return n


# ---------------------------------------------------------------------------
# Static checks
# ---------------------------------------------------------------------------
def static_tests():
    print("== static checks: heap flags/resources, naming docs, metadata ==")
    main = (REPO / "main.oxoflow").read_text(encoding="utf-8")
    rules = (REPO / "rules" / "branches.oxoflow").read_text(encoding="utf-8")
    combined = main + "\n" + rules
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    infos = read_rule_infos(REPO)

    ok("* 3 / 4" not in combined and "*3/4" not in combined,
       "no Java heap may retain a 3/4 task-memory cap")
    errs = source_heap_errors(infos)
    ok(not errs, f"static Java heap flags mismatch upstream: {errs}")
    ok(sum(JAVA_RULES[r][3] for r in JAVA_RULES) == 33,
       "regression coverage list must account for all 33 explicit heap flags")

    for rule, (cpu, mem_mb) in UPSTREAM_JAVA_RESOURCES.items():
        info = infos.get(rule, {})
        ok(info.get("threads") == cpu,
           f"{rule}: threads {info.get('threads')} != upstream label CPU {cpu}")
        ok(info.get("memory") is not None
           and parse_memory_mb(info["memory"]) == mem_mb,
           f"{rule}: memory {info.get('memory')} != upstream label {mem_mb} MB")

    fq_shell = infos["fastqc"]["shell"]
    ok("Xmx" not in fq_shell and "java-mem" not in fq_shell,
       "fastqc must not set an explicit JVM heap flag, matching upstream")

    ok("Base-derived preprocessing names" in readme,
       "README must document base-derived preprocessing naming")
    ok("{sample}_R1.fastq.pG.fq.gz" in readme
       and "{sample}_R1.fastq.pG.fq_L{lane}.pe" in readme
       and "{sample}_R1.fastq_L{lane}.pe" in readme
       and "{sample}_L{lane}_R{1,2}_postartrimmed.fq.gz" in readme,
       "README must state the exact upstream fastp/AR/post-AR names")
    ok("Sex.DetERRmine BAM labels" in readme
       and "{sample}_rmdup" in readme
       and "{sample}_udg{udg}.trimmed" in readme
       and "{sample}.filtered" in readme
       and "{sample}_PE.mapped" in readme
       and "user-supplied BAM file name" in readme,
       "README must document every SexDet base-derived label route")
    ok("There is no 3/4 heap cap" in readme
       and "FastQC sets no explicit JVM heap flag" in readme
       and "whole-GB flags truncate integer MB/1024" in readme,
       "README heap/resource claims must be exact")
    ok("mc_small" in readme and "sc_small" in readme
       and "1 CPU/7 GB/24 h" in readme,
       "README must describe upstream labels and the port default resources")

    meta = json.loads((REPO / "metadata.json").read_text(encoding="utf-8"))
    ok(meta.get("rule_count") == len(re.findall(r"^\[\[rules\]\]", combined, re.M)) == 93,
       "metadata rule_count must match parsed rules (93)")
    for new_rule in ("adapter_removal_fastp", "mapping_reads_ar_fastp",
                     "fastqc_after_clipping_fastp", "fastqc_after_clipping_postar",
                     "post_ar_fastq_trimming_fastp"):
        ok(new_rule in meta.get("scope", []), f"metadata scope missing {new_rule}")


# ---------------------------------------------------------------------------
# Executed heap assertions
# ---------------------------------------------------------------------------
# rule -> (tool, subcommand needle, flag prefix, unit, min invocations)
EXEC_HEAP_SPEC = {
    "make_seq_dict": ("picard", "CreateSequenceDictionary", "-Xmx", "M", 1),
    "adapter_removal": ("AdapterRemovalFixPrefix", None, "-Xmx", "g", 1),
    "adapter_removal_fastp": ("AdapterRemovalFixPrefix", None, "-Xmx", "g", 1),
    "markduplicates": ("picard", "MarkDuplicates", "-Xmx", "M", 1),
    "markduplicates_filtered": ("picard", "MarkDuplicates", "-Xmx", "M", 1),
    "dedup": ("dedup", None, "-Xmx", "g", 1),
    "dedup_filtered": ("dedup", None, "-Xmx", "g", 1),
    "damageprofiler": ("damageprofiler", None, "-Xmx", "g", 1),
    "qualimap": ("qualimap", None, "--java-mem-size=", "G", 1),
    "qualimap_trimmed": ("qualimap", None, "--java-mem-size=", "G", 1),
    "circulargenerator": ("circulargenerator", None, "-Xmx", "g", 1),
    "circularmapper": ("realignsamfile", None, "-Xmx", "g", 1),
    "picard_addorreplacereadgroups": ("picard", "AddOrReplaceReadGroups", "-Xmx", "g", 1),
    "genotyping_ug": ("gatk3", None, "-Xmx", "g", 3),
    "genotyping_ug_keep_realign": ("gatk3", None, "-Xmx", "g", 3),
    "genotyping_ug_rg": ("gatk3", None, "-Xmx", "g", 3),
    "genotyping_ug_rg_keep_realign": ("gatk3", None, "-Xmx", "g", 3),
    "genotyping_hc": ("gatk", "HaplotypeCaller", "-Xmx", "G", 1),
    "vcf2genome": ("vcf2genome", None, "-Xmx", "g", 1),
    "vcf2genome_named_outfile": ("vcf2genome", None, "-Xmx", "g", 1),
    "multivcfanalyzer": ("multivcfanalyzer", None, "-Xmx", "g", 1),
    "mtnucratio": ("mtnucratio", None, "-Xmx", "g", 1),
    "metagenomic_complexity_filter": ("bbduk.sh", None, "-Xmx", "g", 1),
    "malt": ("malt-run", None, "-J-Xmx", "g", 1),
    "maltextract": ("MaltExtract", None, "-Xmx", "g", 1),
}


def executed_heap_errors(calls, rules, infos, min_calls=None):
    errs = []
    for rule in rules:
        tool, needle, prefix, unit, min_default = EXEC_HEAP_SPEC[rule]
        tool_calls = [
            c for c in tb.calls_of(calls, tool)
            if needle is None or needle in c.get("args", [])
        ]
        want = expected_heap_value(rule, infos)
        want_token = f"{prefix}{want}{unit}"
        min_expected = (min_calls or {}).get(rule, min_default)
        if len(tool_calls) < min_expected:
            errs.append(f"{rule}: expected >= {min_expected} {tool} invocation(s), got {len(tool_calls)}")
            continue
        bad_seen = False
        for c in tool_calls:
            flags = [a for a in c.get("args", [])
                     if a.startswith(prefix) and a != prefix]
            if len(flags) != 1 or flags[0] != want_token:
                errs.append(
                    f"{rule}: {tool} heap arg {flags} != [{want_token}]; args={c.get('args')}"
                )
                bad_seen = True
        if not bad_seen and len(tool_calls) > min_default and rule == "genotyping_ug_rg":
            if len(tool_calls) % 3 != 0:
                errs.append(f"{rule}: expected gatk3 calls in groups of 3, got {len(tool_calls)}")
    return errs


def fastqc_no_heap_errors(calls):
    errs = []
    fqcs = tb.calls_of(calls, "fastqc")
    if not fqcs:
        return ["no executed fastqc calls to inspect"]
    for c in fqcs:
        joined = " ".join(map(str, c.get("args", [])))
        if "Xmx" in joined or "java-mem" in joined:
            errs.append(f"fastqc executed with explicit JVM heap flag: {joined}")
    return errs


def debug_and_memory_tests(sb):
    print("== rendered heap assertions at default and alternate memory settings ==")
    infos = read_rule_infos(REPO)
    rc, out = run_debug(sb)
    ok(rc == 0, f"engine debug failed: rc={rc} tail={out[-800:]}")
    errs = debug_heap_errors(out, infos)
    ok(not errs, f"default debug rendered heap errors: {errs[:8]}")
    # Numeric spot checks on the actually rendered commands.
    ok("$(( 8192 ))M" in out and "$(( 4096 / 1024 ))g" in out
       and "$(( 4096 / 1024 ))G" in out and "--java-mem-size=$(( 4096 / 1024 ))G" in out
       and "-J-Xmx$(( 4096 / 1024 ))g" in out,
       "default rendered commands must expose expected MB/GB heap expressions")

    alt = {
        "make_seq_dict": "3000M",
        "adapter_removal": "6G",
        "adapter_removal_fastp": "7G",
        "markduplicates": "5120M",
        "markduplicates_filtered": "3072M",
        "dedup": "6G",
        "dedup_filtered": "6G",
        "damageprofiler": "2500M",
        "qualimap": "6G",
        "qualimap_trimmed": "2500M",
        "circulargenerator": "5G",
        "circularmapper": "9G",
        "picard_addorreplacereadgroups": "3G",
        "genotyping_ug": "8G",
        "genotyping_ug_rg": "8G",
        "genotyping_hc": "7G",
        "vcf2genome": "3G",
        "multivcfanalyzer": "3G",
        "mtnucratio": "6G",
        "metagenomic_complexity_filter": "3G",
        "malt": "5G",
        "maltextract": "12G",
    }
    saved = save_workflow_files(sb)
    try:
        changed = set_rule_memory_in_dir(sb.wd, alt)
        ok(changed == set(alt),
           f"alternate memory rewrite missed rules: {sorted(set(alt) - changed)}")
        alt_infos = read_rule_infos(sb.wd)
        rc, out = run_debug(sb)
        ok(rc == 0, f"engine debug failed after memory rewrite: rc={rc} tail={out[-800:]}")
        errs = debug_heap_errors(out, alt_infos)
        ok(not errs, f"alternate-memory debug rendered heap errors: {errs[:8]}")
        # 2500M GB flags must truncate to 2 like Nextflow toGiga().
        ok("$(( 2500 / 1024 ))g" in out and "$(( 2500 / 1024 ))G" in out,
           "alternate memory debug must exercise integer GB truncation")
        # MB flags must preserve exact declared MB (no G conversion/rounding).
        ok("$(( 3000 ))M" in out and "$(( 5120 ))M" in out and "$(( 3072 ))M" in out,
           "alternate memory debug must preserve exact MB picard flags")
    finally:
        restore_workflow_files(sb, saved)

    # Mutation: revert every heap expression to the old 3/4 cap + old units.
    try:
        n = mutate_old_heap_in_dir(sb.wd)
        ok(n == 33, f"heap mutation should rewrite all 33 heap expressions, rewrote {n}")
        mutated_infos = read_rule_infos(sb.wd)
        rc, out = run_debug(sb)
        ok(rc == 0, f"engine debug failed on heap mutant: rc={rc} tail={out[-800:]}")
        mut_errs = debug_heap_errors(out, mutated_infos)
        ok(len(mut_errs) >= len(JAVA_RULES),
           f"3/4 heap mutation must fail rendered assertions for every Java rule; "
           f"got {len(mut_errs)} errors: {mut_errs[:4]}")
    finally:
        restore_workflow_files(sb, saved)


def executed_heap_tests(sb):
    print("== executed heap flags: default, alternate memory, all Java branches, mutation ==")
    infos = read_rule_infos(REPO)

    sb.clean()
    res, calls = sb.run(samples="first:1", label="heap default chain")
    if res.returncode == 0:
        rules = ["make_seq_dict", "adapter_removal", "markduplicates",
                 "damageprofiler", "qualimap"]
        errs = executed_heap_errors(calls, rules, infos)
        ok(not errs, f"default executed heap flags wrong: {errs}")
        ok(not fastqc_no_heap_errors(calls),
           f"default executed fastqc has heap flag: {fastqc_no_heap_errors(calls)}")

    # Alternate memory values executed through the real shell arithmetic.
    alt = {
        "make_seq_dict": "3000M",
        "adapter_removal": "6G",
        "markduplicates": "6G",
        "damageprofiler": "2500M",
        "qualimap": "6G",
    }
    saved = save_workflow_files(sb)
    try:
        changed = set_rule_memory_in_dir(sb.wd, alt)
        ok(changed == set(alt), f"alt executed memory rewrite missed: {sorted(set(alt) - changed)}")
        alt_infos = read_rule_infos(sb.wd)
        sb.clean()
        res, calls = sb.run(samples="first:1", label="heap alternate memory")
        if res.returncode == 0:
            errs = executed_heap_errors(calls, list(alt), alt_infos)
            ok(not errs, f"alternate-memory executed heap flags wrong: {errs}")
            try:
                assert expected_heap_value("make_seq_dict", alt_infos) == 3000
                assert expected_heap_value("markduplicates", alt_infos) == 6144
                assert expected_heap_value("adapter_removal", alt_infos) == 6
                assert expected_heap_value("damageprofiler", alt_infos) == 2
                assert expected_heap_value("qualimap", alt_infos) == 6
            except AssertionError:
                ok(False, "alternate memory expected values not computed as expected")
            ok("values ok", "alternate executed memory values cover MB exact, GB exact, GB floor")
    finally:
        restore_workflow_files(sb, saved)

    # Each remaining Java rule path executes its rendered heap flag.
    def run_case(label, overrides, target, expected_rules, env_extra=None,
                 samples="first:1", min_calls=None):
        sb.clean()
        res, calls = sb.run(*overrides, samples=samples, target=target,
                            env_extra=env_extra, label=label)
        if res.returncode == 0:
            case_infos = read_rule_infos(sb.wd)
            errs = executed_heap_errors(calls, expected_rules, case_infos, min_calls=min_calls)
            ok(not errs, f"{label}: heap flag errors: {errs}")

    run_case("heap dedup", ["dedupper=dedup"], "dedup_cohort_S1", ["dedup"])
    run_case("heap circularmapper",
             ["mapper=circularmapper", "circulartarget=chr1", "circularextension=100"],
             "circularmapper_cohort_S1", ["circulargenerator", "circularmapper"])
    run_case("heap ug/multivcf/vcf2genome",
             ["run_genotyping=true", "genotyping_tool=ug",
              "run_multivcfanalyzer=true", "run_vcf2genome=true"],
             None,
             ["picard_addorreplacereadgroups", "genotyping_ug_rg",
              "multivcfanalyzer", "vcf2genome"],
             samples="first:2",
             min_calls={"genotyping_ug_rg": 6,
                        "picard_addorreplacereadgroups": 2})
    run_case("heap UG keep realign",
             ["run_genotyping=true", "genotyping_tool=ug",
              "gatk_ug_keep_realign_bam=true"],
             "genotyping_ug_keep_realign_cohort_S1", ["genotyping_ug_keep_realign"])
    run_case("heap UG rg keep realign",
             ["run_genotyping=true", "genotyping_tool=ug",
              "run_multivcfanalyzer=true", "gatk_ug_keep_realign_bam=true"],
             None, ["picard_addorreplacereadgroups",
                    "genotyping_ug_rg_keep_realign"],
             samples="first:2",
             min_calls={"genotyping_ug_rg_keep_realign": 6,
                        "picard_addorreplacereadgroups": 2})
    run_case("heap vcf2genome named outfile",
             ["run_genotyping=true", "genotyping_tool=ug",
              "run_vcf2genome=true", "vcf2genome_outfile=custom"],
             "vcf2genome_named_outfile_cohort_S1",
             ["genotyping_ug", "vcf2genome_named_outfile"])
    run_case("heap HC", ["run_genotyping=true", "genotyping_tool=hc"],
             "genotyping_hc_cohort_S1", ["genotyping_hc"])
    run_case("heap mtnucratio", ["run_mtnucratio=true"],
             "mtnucratio_cohort_S1", ["mtnucratio"],
             env_extra={"STUB_BAM_HAS_MT": "1"})

    # bbduk + malt-run + MaltExtract executed together on the MALT path.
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
        "run_metagenomic_screening=true", "run_bam_filtering=true",
        "bam_unmapped_type=fastq", "metagenomic_complexity_filter=true",
        "metagenomic_tool=malt", f"malt_db={malt_db}",
        "run_maltextract=true", f"maltextract_taxon_list={taxon}",
        f"maltextract_ncbifiles={ncbi1},{ncbi2}",
        target="maltextract", label="heap bbduk+malt+maltextract",
    )
    if res.returncode == 0:
        errs = executed_heap_errors(
            calls, ["metagenomic_complexity_filter", "malt", "maltextract"],
            read_rule_infos(sb.wd),
        )
        ok(not errs, f"bbduk/malt/maltextract executed heap flags wrong: {errs}")

    # Executed mutation: old 3/4 heap cap must make the same checks fail and
    # produce the old numeric values in actual stub invocations.
    saved = save_workflow_files(sb)
    try:
        n = mutate_old_heap_in_dir(sb.wd)
        ok(n == 33, f"executed heap mutation rewrote {n} expressions, expected 33")
        mut_infos = read_rule_infos(sb.wd)
        sb.clean()
        res, calls = sb.run(samples="first:1", label="heap mutation old 3/4")
        if res.returncode == 0:
            errs = executed_heap_errors(
                calls,
                ["make_seq_dict", "adapter_removal", "markduplicates",
                 "damageprofiler", "qualimap"],
                mut_infos,
            )
            ok(bool(errs),
               "mutation reverting heaps to 3/4 cap was not detected by heap assertions")
            observed = set()
            for tool in ("picard", "AdapterRemovalFixPrefix", "damageprofiler", "qualimap"):
                for c in tb.calls_of(calls, tool):
                    for a in c.get("args", []):
                        if a.startswith("-Xmx") or a.startswith("--java-mem-size="):
                            observed.add(a)
            ok("-Xmx6144m" in observed and "-Xmx3072m" in observed
               and "--java-mem-size=3072M" in observed,
               f"heap mutation must actually execute old 3/4 values; observed={sorted(observed)}")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# E-P2-2 naming tests
# ---------------------------------------------------------------------------
def gz_text(path):
    data = Path(path).read_bytes()
    return gzip.decompress(data).decode("utf-8", "replace") if data else ""


def adapter_calls_for(calls, input_suffix):
    return [
        c for c in tb.calls_of(calls, "AdapterRemoval")
        if any(str(a).endswith(input_suffix) or input_suffix in str(a)
               for a in c.get("args", []))
    ]


def fastqc_calls_for(calls, input_substr):
    return [
        c for c in tb.calls_of(calls, "fastqc")
        if input_substr in " ".join(map(str, c.get("args", [])))
    ]


def default_naming_ok(sb, calls):
    ar = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
    ar_set = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.settings")
    old_ar = sb.path("results/adapterremoval/output/S1_R1_L0.pe.combined.fq.gz")
    old_ar2 = sb.path("results/adapterremoval/output/S1_R1.pG.fq_L0.pe.combined.fq.gz")
    zip_new = sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip")
    html_new = sb.path("results/fastqc/after_clipping/S1_R1.fastq_L0.pe.combined_fastqc.html")
    zip_old = sb.path("results/fastqc/after_clipping/zips/S1_R1_L0.pe.combined_fastqc.zip")
    mq_zip = sb.path("results/multiqc/fastqc/S1_R1.fastq_L0.pe.combined_fastqc.zip")
    mq_set = sb.path("results/multiqc/adapter_removal/S1_R1.fastq_L0.pe.settings")
    if not (ar.exists() and ar.stat().st_size > 0 and ar_set.exists()
            and zip_new.exists() and html_new.exists()
            and mq_zip.exists() and mq_set.exists()):
        return False
    if old_ar.exists() or old_ar2.exists() or zip_old.exists():
        return False
    if "|S1_R1.fastq_L0.pe|" not in gz_text(ar):
        return False
    ar_calls = adapter_calls_for(calls, "S1_R1.fastq_L0.pe")
    if not ar_calls:
        return False
    args = ar_calls[0].get("args", [])
    if "--basename" not in args or args[args.index("--basename") + 1] != "S1_R1.fastq_L0.pe":
        return False
    fq = fastqc_calls_for(calls, "results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
    if not fq:
        return False
    if "results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz" not in zip_new.read_text():
        return False
    return True


def fastp_naming_ok(sb, calls):
    fp1 = sb.path("results/FastP/S1_R1.fastq.pG.fq.gz")
    fp2 = sb.path("results/FastP/S1_R2.fastq.pG.fq.gz")
    old_fp1 = sb.path("results/FastP/S1_R1.pG.fq.gz")
    old_fp2 = sb.path("results/FastP/S1_R2.pG.fq.gz")
    pre1 = sb.path("results/pre_ar_reads/S1_R1.fastq.gz")
    ar = sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz")
    ar_set = sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.settings")
    old_ar = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
    zip_new = sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq.pG.fq_L0.pe.combined_fastqc.zip")
    html_new = sb.path("results/fastqc/after_clipping/S1_R1.fastq.pG.fq_L0.pe.combined_fastqc.html")
    mq_zip = sb.path("results/multiqc/fastqc/S1_R1.fastq.pG.fq_L0.pe.combined_fastqc.zip")
    mq_set = sb.path("results/multiqc/adapter_removal/S1_R1.fastq.pG.fq_L0.pe.settings")
    if not (fp1.exists() and fp2.exists() and pre1.exists()
            and ar.exists() and ar_set.exists()
            and zip_new.exists() and html_new.exists()
            and mq_zip.exists() and mq_set.exists()):
        return False
    if old_fp1.exists() or old_fp2.exists() or old_ar.exists():
        return False
    if not gz_text(fp1).startswith("FASTP|") or not gz_text(pre1).startswith("FASTP|"):
        return False
    if gz_text(pre1) != gz_text(fp1):
        return False
    fpc = tb.calls_of(calls, "fastp")
    if len(fpc) != 1:
        return False
    args = fpc[0].get("args", [])
    if "--out1" not in args or not args[args.index("--out1") + 1].endswith("S1_R1.fastq.pG.fq.gz"):
        return False
    if "--out2" not in args or not args[args.index("--out2") + 1].endswith("S1_R2.fastq.pG.fq.gz"):
        return False
    ar_calls = adapter_calls_for(calls, "S1_R1.fastq.pG.fq_L0.pe")
    if not ar_calls:
        return False
    aargs = ar_calls[0].get("args", [])
    if "--basename" not in aargs or aargs[aargs.index("--basename") + 1] != "S1_R1.fastq.pG.fq_L0.pe":
        return False
    combined = gz_text(ar)
    if "FASTP|" not in combined or "|S1_R1.fastq.pG.fq_L0.pe|" not in combined:
        return False
    if not fastqc_calls_for(calls, "results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz"):
        return False
    if "results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz" not in zip_new.read_text():
        return False
    return True


def postar_naming_ok(sb, calls):
    po = sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz")
    zip_new = sb.path("results/fastqc/after_clipping/zips/S1_L0_R1_postartrimmed_fastqc.zip")
    html_new = sb.path("results/fastqc/after_clipping/S1_L0_R1_postartrimmed_fastqc.html")
    old_zip = sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq_L0.pe.combined_fastqc.zip")
    old_zip2 = sb.path("results/fastqc/after_clipping/zips/S1_R1_L0.pe.combined_fastqc.zip")
    mq_zip = sb.path("results/multiqc/fastqc/S1_L0_R1_postartrimmed_fastqc.zip")
    mq_set = sb.path("results/multiqc/adapter_removal/S1_R1.fastq_L0.pe.settings")
    if not (po.exists() and zip_new.exists() and html_new.exists()
            and mq_zip.exists() and mq_set.exists()):
        return False
    if old_zip.exists() or old_zip2.exists():
        return False
    if not gz_text(po).startswith("FASTP|"):
        return False
    fpc = tb.calls_of(calls, "fastp")
    if len(fpc) != 1:
        return False
    args = fpc[0].get("args", [])
    if "--in1" not in args or not args[args.index("--in1") + 1].endswith(
            "results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz"):
        return False
    if "--in2" in args:
        return False
    if not fastqc_calls_for(calls, "results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz"):
        return False
    if "results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz" not in zip_new.read_text():
        return False
    return True


def fastp_postar_naming_ok(sb, calls):
    fp1 = sb.path("results/FastP/S1_R1.fastq.pG.fq.gz")
    ar = sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz")
    po = sb.path("results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz")
    zip_new = sb.path("results/fastqc/after_clipping/zips/S1_L0_R1_postartrimmed_fastqc.zip")
    mq_zip = sb.path("results/multiqc/fastqc/S1_L0_R1_postartrimmed_fastqc.zip")
    mq_set = sb.path("results/multiqc/adapter_removal/S1_R1.fastq.pG.fq_L0.pe.settings")
    old_ar = sb.path("results/adapterremoval/output/S1_R1.fastq_L0.pe.combined.fq.gz")
    if not (fp1.exists() and ar.exists() and po.exists()
            and zip_new.exists() and mq_zip.exists() and mq_set.exists()):
        return False
    if old_ar.exists():
        return False
    if "FASTP|" not in gz_text(ar) or not gz_text(po).startswith("FASTP|"):
        return False
    fpc = tb.calls_of(calls, "fastp")
    if len(fpc) != 2:
        return False
    postar_calls = [
        c for c in fpc
        if "--trim_front1" in c.get("args", [])
    ]
    if len(postar_calls) != 1:
        return False
    args = postar_calls[0].get("args", [])
    if "--in1" not in args or not args[args.index("--in1") + 1].endswith(
            "results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz"):
        return False
    if not fastqc_calls_for(calls, "results/post_ar_fastq_trimmed/S1_L0_R1_postartrimmed.fq.gz"):
        return False
    if not sb.path("results/fastqc/after_clipping/S1_L0_R1_postartrimmed_fastqc.html").exists():
        return False
    return True


def naming_tests(sb):
    print("== executed fastp/AdapterRemoval/post-AR/FastQC base-derived naming ==")
    # Default (fastp off, post-AR off).
    sb.clean()
    res, calls = sb.run(samples="first:1", label="naming default")
    if res.returncode == 0:
        ok(default_naming_ok(sb, calls),
           "default mode must publish base-derived AdapterRemoval/FastQC names")
        ok(not sb.path("results/adapterremoval/output/S1_R1_L0.pe.combined.fq.gz").exists(),
           "default mode must not use simplified AdapterRemoval base")

    # fastp active (two-colour chemistry): .pG marker retained in fastp output,
    # AdapterRemoval base, FastQC input/output and MultiQC staging.
    sb.clean()
    res, calls = sb.run("complexity_filter_poly_g=true", "colour_chemistry=2",
                        samples="first:1", label="naming fastp")
    if res.returncode == 0:
        ok(fastp_naming_ok(sb, calls),
           "fastp mode must retain .fastq.pG.fq base provenance through AR/FastQC/MultiQC")

    # post-AR trimming (fastp off): FastQC consumes postartrimmed directly.
    sb.clean()
    res, calls = sb.run("run_post_ar_trimming=true", samples="first:1",
                        label="naming post_ar")
    if res.returncode == 0:
        ok(postar_naming_ok(sb, calls),
           "post-AR mode must publish postartrimmed FastQC names and stage them to MultiQC")

    # fastp + post-AR combined gated branch.
    sb.clean()
    res, calls = sb.run("complexity_filter_poly_g=true", "colour_chemistry=2",
                        "run_post_ar_trimming=true", samples="first:1",
                        label="naming fastp+post_ar")
    if res.returncode == 0:
        ok(fastp_postar_naming_ok(sb, calls),
           "fastp+post-AR must consume the .pG combined read and publish postartrimmed names")

    # Failure injection + rerun: failing AdapterRemoval clears its declared
    # fastp-base outputs; rerun uses fresh fastp output, not stale files.
    sb.clean()
    ar = sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz")
    ar_set = sb.path("results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.settings")
    ar.parent.mkdir(parents=True, exist_ok=True)
    ar.write_text("STALE_AR\n")
    ar_set.write_text("STALE_SET\n")
    old_fp = sb.path("results/FastP/S1_R1.pG.fq.gz")
    old_fp.parent.mkdir(parents=True, exist_ok=True)
    old_fp.write_text("STALE_OLD_FASTP\n")
    res, calls = sb.run(
        "complexity_filter_poly_g=true", "colour_chemistry=2",
        target="adapter_removal_fastp_cohort_S1",
        env_extra={"STUB_FAIL": "AdapterRemoval"},
        expect=1, samples="first:1", label="fastp AR failure injection",
    )
    ok(not ar.exists() and not ar_set.exists(),
       "failed fastp-base AdapterRemoval must clear stale declared outputs")
    ok(sb.path("results/pre_ar_reads/S1_R1.fastq.gz").exists()
       and gz_text(sb.path("results/pre_ar_reads/S1_R1.fastq.gz")).startswith("FASTP|"),
       "fastp must stage fresh pre_ar_reads before AdapterRemoval failure")
    res, calls = sb.run(
        "complexity_filter_poly_g=true", "colour_chemistry=2",
        target="adapter_removal_fastp_cohort_S1",
        rerun=True, samples="first:1", label="fastp AR recovery rerun",
    )
    if res.returncode == 0:
        ok(ar.exists() and "FASTP|" in gz_text(ar) and "STALE" not in gz_text(ar),
           "fastp AR recovery output must be fresh, not stale")
        ok("--basename" in " ".join(tb.flattened(adapter_calls_for(calls, "S1_R1.fastq.pG.fq_L0.pe"))),
           "fastp AR recovery must use base-derived .pG basename")

    # FastQC failure injection clears stale base-derived fastp zip/html and
    # does not fabricate old/simplified names.
    sb.clean()
    fzip = sb.path("results/fastqc/after_clipping/zips/S1_R1.fastq.pG.fq_L0.pe.combined_fastqc.zip")
    fhtml = sb.path("results/fastqc/after_clipping/S1_R1.fastq.pG.fq_L0.pe.combined_fastqc.html")
    fzip.parent.mkdir(parents=True, exist_ok=True)
    fzip.write_text("STALE_FQC_ZIP\n")
    fhtml.parent.mkdir(parents=True, exist_ok=True)
    fhtml.write_text("STALE_FQC_HTML\n")
    res, calls = sb.run(
        "complexity_filter_poly_g=true", "colour_chemistry=2",
        target="fastqc_after_clipping_fastp_cohort_S1",
        env_extra={"STUB_FAIL": "fastqc"}, expect=1,
        samples="first:1", label="fastp fastqc failure injection",
    )
    ok(not fzip.exists() and not fhtml.exists(),
       "failed fastqc_after_clipping_fastp must clear stale declared outputs")
    ok(not sb.path("results/fastqc/after_clipping/zips/S1_R1_L0.pe.combined_fastqc.zip").exists(),
       "fastqc_after_clipping_fastp must not fall back to simplified names")
    res, calls = sb.run(
        "complexity_filter_poly_g=true", "colour_chemistry=2",
        target="fastqc_after_clipping_fastp_cohort_S1",
        rerun=True, samples="first:1", label="fastp fastqc recovery rerun",
    )
    if res.returncode == 0:
        ok(fzip.exists() and fhtml.exists()
           and "STALE" not in fzip.read_text()
           and "results/adapterremoval/output/S1_R1.fastq.pG.fq_L0.pe.combined.fq.gz"
               in fzip.read_text(),
           "fastp after-clipping FastQC recovery must publish base-derived zip/html")


def naming_mutation_tests(sb):
    print("== naming mutation self-tests (revert each fix -> checks fail) ==")
    saved = save_workflow_files(sb)

    # Mutation 1: old fastp output name without the .fastq base / .pG marker
    # path alignment (upstream r1.baseName.pG.fq.gz). Revert every FastP
    # fastq output/input reference to the old simplified {sample}_R1.pG.fq.gz.
    try:
        p = sb.path("main.oxoflow")
        text = p.read_text(encoding="utf-8")
        mut = text.replace("{sample}_R1.fastq.pG.fq.gz", "{sample}_R1.pG.fq.gz")
        mut = mut.replace("{sample}_R2.fastq.pG.fq.gz", "{sample}_R2.pG.fq.gz")
        ok(mut != text, "fastp naming mutation did not change workflow")
        p.write_text(mut, encoding="utf-8")
        sb.clean()
        res, calls = sb.run("complexity_filter_poly_g=true", "colour_chemistry=2",
                            samples="first:1", label="mutation old fastp naming")
        ok(res.returncode == 0,
           "fastp naming mutation sanity: mutated workflow should still run")
        if res.returncode == 0:
            ok(not fastp_naming_ok(sb, calls),
               "mutation reverting fastp .fastq.pG naming was not detected")
            ok(sb.path("results/FastP/S1_R1.pG.fq.gz").exists(),
               "fastp naming mutation sanity: old simplified fastp file expected")
    finally:
        restore_workflow_files(sb, saved)

    # Mutation 2: old simplified AdapterRemoval base (S1_R1_L0.pe, dropping
    # the fastq component) across default path + downstream consumers.
    try:
        for rel in WORKFLOW_FILES:
            p = sb.path(rel)
            text = p.read_text(encoding="utf-8")
            mut = text.replace("_R1.fastq_L", "_R1_L")
            p.write_text(mut, encoding="utf-8")
        sb.clean()
        res, calls = sb.run(samples="first:1", label="mutation old AR base naming")
        ok(res.returncode == 0,
           "AR base naming mutation sanity: mutated workflow should still run")
        if res.returncode == 0:
            ok(not default_naming_ok(sb, calls),
               "mutation reverting AdapterRemoval .fastq base naming was not detected")
            ok(sb.path("results/adapterremoval/output/S1_R1_L0.pe.combined.fq.gz").exists(),
               "AR base mutation sanity: old simplified AdapterRemoval file expected")
    finally:
        restore_workflow_files(sb, saved)

    # Mutation 3: post-AR FastQC consuming mapping_reads and publishing the
    # old pre-postAR name (and MultiQC expecting that old staged name).
    try:
        p = sb.path("main.oxoflow")
        text = p.read_text(encoding="utf-8")
        start = text.index('name = "fastqc_after_clipping_postar"')
        end = text.index("[[rules]]", start)
        block = text[start:end]
        mut_block = block.replace(
            'input = ["results/post_ar_fastq_trimmed/{sample}_L{config.lane}_R1_postartrimmed.fq.gz"]',
            'input = ["results/mapping_reads/{sample}_R1.fastq.gz"]',
        )
        mut_block = mut_block.replace(
            'results/fastqc/after_clipping/zips/{sample}_L{config.lane}_R1_postartrimmed_fastqc.zip',
            'results/fastqc/after_clipping/zips/{sample}_R1_L{config.lane}.pe.combined_fastqc.zip',
        )
        mut_block = mut_block.replace(
            'results/fastqc/after_clipping/{sample}_L{config.lane}_R1_postartrimmed_fastqc.html',
            'results/fastqc/after_clipping/{sample}_R1_L{config.lane}.pe.combined_fastqc.html',
        )
        shell_start = mut_block.index("shell = '''")
        tags_pos = mut_block.index("tags = ")
        old_shell = """shell = '''
set -euo pipefail
ROOT=$PWD
rootpath() {
  case "$1" in
    /*) printf '%s' "$1" ;;
    *) printf '%s/%s' "$ROOT" "$1" ;;
  esac
}
mkdir -p results/fastqc/after_clipping/zips
cd results/fastqc/after_clipping
rm -f {sample}_R1_fastqc.zip {sample}_R1_fastqc.html \\
      "{sample}_R1_L{config.lane}.pe.combined_fastqc.html" \\
      "zips/{sample}_R1_L{config.lane}.pe.combined_fastqc.zip"
fastqc -t {threads} -q -o . "$(rootpath "{input[0]}")"
mv {sample}_R1_fastqc.zip "zips/{sample}_R1_L{config.lane}.pe.combined_fastqc.zip"
mv {sample}_R1_fastqc.html "{sample}_R1_L{config.lane}.pe.combined_fastqc.html"
'''
"""
        mut_block = mut_block[:shell_start] + old_shell + mut_block[tags_pos:]
        mut = text[:start] + mut_block + text[end:]
        mut = mut.replace(
            'FQC_ZIP="${s}_L${LANE}_R1_postartrimmed_fastqc.zip"',
            'FQC_ZIP="${s}_R1_L${LANE}.pe.combined_fastqc.zip"',
        )
        ok(mut != text, "post-AR FastQC mutation did not change workflow")
        p.write_text(mut, encoding="utf-8")
        sb.clean()
        res, calls = sb.run("run_post_ar_trimming=true", samples="first:1",
                            label="mutation old post-AR FastQC naming")
        ok(res.returncode == 0,
           "post-AR FastQC mutation sanity: mutated workflow should still run")
        if res.returncode == 0:
            ok(not postar_naming_ok(sb, calls),
               "mutation reverting post-AR FastQC naming was not detected")
    finally:
        restore_workflow_files(sb, saved)


# ---------------------------------------------------------------------------
# E-P2-1 SexDet labels
# ---------------------------------------------------------------------------
def sexdet_rows(sb):
    txt = sb.path("results/sex_determination/SexDet.txt")
    if not txt.exists():
        return []
    return [
        line.split("\t", 1)[0]
        for line in txt.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]


def sexdet_label_errors(sb, expected_samples):
    errs = []
    txt = sb.path("results/sex_determination/SexDet.txt")
    js = sb.path("results/sex_determination/sexdeterrmine.json")
    if not txt.exists() or not js.exists():
        return ["SexDet.txt/sexdeterrmine.json missing"]
    rows = sexdet_rows(sb)
    if sorted(rows) != sorted(expected_samples):
        errs.append(f"SexDet rows {rows} != expected {expected_samples}")
    jdata = json.loads(js.read_text(encoding="utf-8"))
    for label in expected_samples:
        if label not in jdata:
            errs.append(f"sexdeterrmine.json missing key {label}")
    return errs


def mutate_sexdet_shell_to_old(sb):
    """Revert branches.oxoflow sexdeterrmine shell to the old simplified base."""
    p = sb.path("rules/branches.oxoflow")
    text = p.read_text(encoding="utf-8")
    pattern = re.compile(
        r"  sample_id=\$\(basename \"\$src\" \.bam\)\n"
        r".*?"
        r"  ln -s \"\$src\" \"\$SCRATCH/\$\{upstream_base\}_\$\{STRANDEDNESS\}strand\.bam\"\n",
        re.S,
    )
    replacement = (
        '  base=$(basename "$src" .bam)\n'
        '  ln -s "$src" "$SCRATCH/${base}_${STRANDEDNESS}strand.bam"\n'
    )
    mut, n = pattern.subn(replacement, text, count=1)
    if n != 1:
        raise AssertionError(f"sexdeterrmine shell mutation matched {n} times")
    p.write_text(mut, encoding="utf-8")


def sexdet_cases_tests(sb):
    print("== executed SexDet BAM labels for every upstream base route ==")
    cases = [
        ("default dedup", [], ["S1_rmdup_doublestrand.bam"], 1),
        ("default dedup two samples", [], ["S1_rmdup_doublestrand.bam",
                                           "S2_rmdup_doublestrand.bam"], 2),
        ("dedupper=dedup", ["dedupper=dedup"],
         ["S1_rmdup_doublestrand.bam"], 1),
        ("run_bam_filtering", ["run_bam_filtering=true"],
         ["S1_rmdup_doublestrand.bam"], 1),
        ("single strand", ["single_stranded=true"],
         ["S1_rmdup_singlestrand.bam"], 1),
        ("trim none", ["run_trim_bam=true"],
         ["S1_udgnone.trimmed_doublestrand.bam"], 1),
        ("trim half", ["run_trim_bam=true", "udg_type=half"],
         ["S1_udghalf.trimmed_doublestrand.bam"], 1),
        ("trim half single", ["run_trim_bam=true", "udg_type=half",
                              "single_stranded=true"],
         ["S1_udghalf.trimmed_singlestrand.bam"], 1),
        ("trim full keeps rmdup", ["run_trim_bam=true", "udg_type=full"],
         ["S1_rmdup_doublestrand.bam"], 1),
        ("skip dedup no filter", ["skip_deduplication=true"],
         ["S1_PE.mapped_doublestrand.bam"], 1),
        ("skip dedup filtered", ["skip_deduplication=true",
                                 "run_bam_filtering=true"],
         ["S1.filtered_doublestrand.bam"], 1),
        ("trim precedence over skip/filter",
         ["skip_deduplication=true", "run_bam_filtering=true",
          "run_trim_bam=true"],
         ["S1_udgnone.trimmed_doublestrand.bam"], 1),
        ("trim full + skip dedup no filter",
         ["run_trim_bam=true", "udg_type=full", "skip_deduplication=true"],
         ["S1_PE.mapped_doublestrand.bam"], 1),
        ("trim full + skip dedup filtered",
         ["run_trim_bam=true", "udg_type=full", "skip_deduplication=true",
          "run_bam_filtering=true"],
         ["S1.filtered_doublestrand.bam"], 1),
    ]
    for label, opts, expected, nsamples in cases:
        sb.clean()
        res, calls = sb.run(
            "run_sexdeterrmine=true", *opts,
            samples=f"first:{nsamples}", target="sexdeterrmine",
            label=f"sexdet {label}",
        )
        if res.returncode == 0:
            errs = sexdet_label_errors(sb, expected)
            ok(not errs, f"sexdet [{label}] label errors: {errs}")
            ok(not any(r == "S1_doublestrand.bam" or r == "S2_doublestrand.bam"
                       or r == "S1_singlestrand.bam" for r in sexdet_rows(sb)),
               f"sexdet [{label}] must not use old simplified labels")
            depth_calls = [c for c in tb.calls_of(calls, "samtools")
                           if c.get("args", [])[:1] == ["depth"]]
            sd_calls = tb.calls_of(calls, "sexdeterrmine")
            ok(len(depth_calls) == 1 and len(sd_calls) == 1
               and "-aa" in depth_calls[0]["args"]
               and "-q30" in depth_calls[0]["args"]
               and "-Q30" in depth_calls[0]["args"]
               and "-f" in depth_calls[0]["args"]
               and "bamlist.txt" in depth_calls[0]["args"]
               and sd_calls[0]["args"] == ["-f", "bamlist.txt"],
               f"sexdet [{label}] upstream depth/sexdeterrmine command wrong")
            ok(depth_calls and "eager-sexdeterrmine." in depth_calls[0].get("cwd", "")
               and sd_calls and depth_calls[0].get("cwd") == sd_calls[0].get("cwd")
               and not Path(depth_calls[0]["cwd"]).exists(),
               f"sexdet [{label}] must use and clean private scratch")

    # BAM pass-through: upstream indexinputbam keeps the user-supplied file
    # name, so skip_deduplication without filtering labels from that base.
    sb.clean()
    custom_bam = sb.path("custom-input.bam")
    shutil.copy2(sb.path("test/fixtures/bam/S1.bam"), custom_bam)
    res, calls = sb.run(
        "run_sexdeterrmine=true", "bam_input=true", "input_bam=custom-input.bam",
        "skip_deduplication=true", samples="first:1", target="sexdeterrmine",
        label="sexdet BAM pass-through skip dedup",
    )
    if res.returncode == 0:
        errs = sexdet_label_errors(sb, ["custom-input_doublestrand.bam"])
        ok(not errs, f"sexdet [BAM pass-through] label errors: {errs}")

    # Failure injection + rerun on the trimmed route: stale SexDet outputs are
    # cleared and recovery publishes the trimmed label.
    sb.clean()
    txt = sb.path("results/sex_determination/SexDet.txt")
    js = sb.path("results/sex_determination/sexdeterrmine.json")
    txt.parent.mkdir(parents=True, exist_ok=True)
    txt.write_text("STALE_SEXDET\n")
    js.write_text("STALE_JSON\n")
    res, calls = sb.run(
        "run_sexdeterrmine=true", "run_trim_bam=true",
        samples="first:1", target="sexdeterrmine",
        env_extra={"STUB_FAIL": "sexdeterrmine"}, expect=1,
        label="sexdet trimmed failure injection",
    )
    ok(not txt.exists() and not js.exists(),
       "failed trimmed sexdeterrmine must clear stale SexDet outputs")
    res, calls = sb.run(
        "run_sexdeterrmine=true", "run_trim_bam=true",
        samples="first:1", target="sexdeterrmine", rerun=True,
        label="sexdet trimmed recovery rerun",
    )
    if res.returncode == 0:
        errs = sexdet_label_errors(sb, ["S1_udgnone.trimmed_doublestrand.bam"])
        ok(not errs, f"sexdet trimmed recovery label errors: {errs}")
        ok("STALE" not in txt.read_text(encoding="utf-8"),
           "sexdet trimmed recovery must overwrite stale SexDet.txt")

    # Mutation self-test: old simplified S1_<strand>strand.bam label must fail
    # the same label assertions.
    saved = save_workflow_files(sb)
    try:
        mutate_sexdet_shell_to_old(sb)
        sb.clean()
        res, calls = sb.run("run_sexdeterrmine=true", samples="first:1",
                            target="sexdeterrmine",
                            label="mutation old SexDet label")
        ok(res.returncode == 0,
           "SexDet mutation sanity: old simplified label workflow should still run")
        if res.returncode == 0:
            errs = sexdet_label_errors(sb, ["S1_rmdup_doublestrand.bam"])
            ok(bool(errs),
               "mutation reverting SexDet labels to simplified base was not detected")
            ok(sexdet_rows(sb) == ["S1_doublestrand.bam"],
               f"SexDet mutation sanity: old simplified row expected, got {sexdet_rows(sb)}")
    finally:
        restore_workflow_files(sb, saved)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=os.environ.get("OXO", "oxo-flow"))
    args = ap.parse_args()
    static_tests()
    stubbin = Path(tempfile.mkdtemp(prefix="eager-audit1231-stubbin-"))
    for name in tb.STUB_NAMES:
        os.symlink(tb.STUB_TOOLS, stubbin / name)
    sb = tb.Sandbox(args.engine, stubbin)
    try:
        debug_and_memory_tests(sb)
        executed_heap_tests(sb)
        naming_tests(sb)
        naming_mutation_tests(sb)
        sexdet_cases_tests(sb)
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
