# oxo-flow-eager — Ancient DNA (aDNA): QC, mapping, damage estimation and genotyping

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Official port of [`nf-core/eager`](https://github.com/nf-core/eager) @ `2.5.3` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-eager/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-eager/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

This workflow turns a directory of paired-end ancient DNA (aDNA) sequencing
reads into a complete, publication-ready analysis: FastQC raw QC, an optional
fastp poly-G complexity filter, AdapterRemoval adapter clipping and read
merging, BWA aln mapping with ancient-DNA parameters, picard MarkDuplicates
(or DeDup) deduplication, preseq library-complexity curves, DamageProfiler
damage-pattern estimation, Qualimap BAM QC, optional pileupCaller genotyping
with eigenstrat SNP coverage, and a final MultiQC report. The default
processing path runs the same pinned tool versions as the upstream pipeline,
from the same exact-pinned conda environment (`envs/eager.yaml`), so `results/`
is reproducible from the same input. Optional non-default branches that need an
upstream helper not pinned in the env resolve it from `PATH` and fail fast
when absent; no rule hardcodes a container path (see **Tools** below).

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.12.0**. The recommended way is the
prebuilt release binary:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note: the
bioconda package may lag behind releases). Binaries for other platforms are on
the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-eager.git
cd oxo-flow-eager
```

### 3. Requirements

Derived from `main.oxoflow`:

- **Input data** — a directory of paired-end FASTQ pairs,
  `<raw_reads_dir>/<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz`
  (directory input mode; the sample name is the text before the `_R1`/`_R2`
  suffix; `raw_reads_dir` defaults to `test/fixtures/raw` and is a config
  knob, so real data needs no rule edits). Every mode stages exactly one
  source into the canonical read-input pair
  `results/read_input/{sample}_R{1,2}.fastq.gz` through mutually exclusive
  config-gated rules (`input_reads_raw`, `input_reads_lanemerge`,
  `input_reads_convert`); downstream rules declare that producer input and
  do not branch on file existence, so stale intermediates cannot override
  the current configuration on a rerun. AdapterRemoval (or post-AR trimming,
  when `run_post_ar_trimming=true`) output is staged into the canonical
  mapping-read pair `results/mapping_reads/{sample}_R{1,2}.fastq.gz`
  (`R2` is an empty placeholder for collapsed single-end mapping); mappers
  consume that pair and branch on `skip_adapterremoval` to choose collapsed
  (`samse`/`-U`/`bwa mem` single read) vs paired-end (`sampe`/`-1/-2`/
  `bwa mem` R1+R2) mode.
  BAM input is supported via `bam_input=true` + `input_bam=<path>`, with two
  mutually exclusive modes. Default (BAM pass-through): the `indexinputbam`
  rule copies the BAM to `results/mapping/bwa/{sample}_PE.mapped.bam`
  (+ index, with `samtools index -c` when `large_ref=true`) so the whole
  downstream BAM chain (flagstat, dedup, preseq, ...) runs on it unchanged;
  the FASTQ-only preprocessing chain is skipped. Alternatively
  (`run_convertinputbam=true`): `convert_bam` extracts a paired-end FASTQ
  pair (`results/convert_bam/{sample}_R{1,2}.fastq.gz`) that is staged by
  `input_reads_convert` into `results/read_input/` and feeds FastQC, fastp
  (when the poly-G gate is on) and AdapterRemoval in place of the raw pair
  (see the `convertBam` row below). Only paired-end reads are supported
  (the PE/SE-mixed merge branch of the upstream is not ported);
  `single_end=true` fails fast.
- **Optional — multi-lane input** (`run_lanemerge=true`): name the pairs
  `<raw_reads_dir>/<sample>_L<lane>_R1.fastq.gz` / `_R2.fastq.gz` (the
  lane-tagged style of upstream's TSV input mode). The `lanemerge` /
  `lanemerge_r2` rules concatenate each sample's per-lane pairs into one
  merged pair (`results/lanemerging/`) staged into `results/read_input/` by
  `input_reads_lanemerge`. All selected samples must be lane-tagged in this
  mode (there is no per-sample existence fallback); convert mode
  (`bam_input=true` + `run_convertinputbam=true`) takes precedence over
  `run_lanemerge` via mutually exclusive gates. Requires
  **oxo-flow >= 0.16.0** with `input_groups` support
  (Traitome/oxo-flow#231); with the gate off the default single-pair path
  is byte-identical.
- **Reference genome** — a FASTA via `fasta=...` (default: the bundled
  fixture `test/fixtures/reference/genome.fa`). The workflow builds the
  `.fai` index, the picard sequence dictionary and the BWA index itself
  into `results/reference_genome/`. A gzip-compressed FASTA requires
  `unzip_reference=true`: `unzip_reference` decompresses it and runs
  `samtools faidx` into the same canonical
  `results/reference_genome/fasta_index/reference.fa` (+ `.fai`) that
  `make_fasta_index` produces for plain input (the two rules are mutually
  exclusive; `make_seq_dict` / `make_bwa_index` consume the canonical
  reference).
- **Optional — genotyping** (off by default): enabling
  `run_genotyping=true genotyping_tool='pileupcaller'` requires
  `pileupcaller_snpfile=...` (SNP file) and `pileupcaller_bedfile=...`
  (BED file); the rule fails fast without them, mirroring upstream's
  exit-1 check.
- **Compute** — the largest rule needs **4 CPUs / 8 GB RAM**
  (`bwa_aln`); the reference-index and MultiQC rules use up to 8 GB
  (`make_seq_dict`, `make_bwa_index`, `multiqc`); the base-process default
  is 1 CPU / 7 GB / 24 h. Memory scales with the number of samples.
- **Tools** — the default processing path runs in a **single conda
  environment** defined by `envs/eager.yaml` (the exact nf-core/eager 2.5.3
  package pins from the upstream `environment.yml`), so you need **conda** at
  runtime — the engine creates the environment from the spec on first use,
  and the bench pre-builds it login-side. **Docker is no longer required** on
  the default path; the same pinned tools are installed from the conda
  environment instead of the `nfcore/eager:2.5.3` container. The spec's
  `name:` is normalized to `eager` because oxo-flow derives the env
  directory name from it and allows only `[A-Za-z0-9_-]` (upstream's
  `nf-core-eager-2.5.3` contains dots). `validate`, `lint` and `dry-run` need
  no environment — only a real run does.
  **Conda-backend scope:** all rules resolve tools from `PATH` (no
  container-absolute paths). The default path is fully provided by
  `envs/eager.yaml`; optional branches use upstream env tools (`angsd`,
  `contamination`, `samtools`, `sexdeterrmine`) plus the bundled upstream
  `scripts/print_x_contamination.py` and `assets/angsd_resources/HapMapChrX.gz`
  asset (kept from nf-core/eager 2.5.3). Only `endor_spy` (`endorS.py`) and
  `extract_map_reads.py` require helpers that are not pinned in that spec;
  those branches are gated off by default and fail fast with a clear error
  when the helper is absent. `endor_spy`, `nuclear_contamination`, and
  `sexdeterrmine` execute in per-sample scratch directories and validate
  their outputs.

## Usage

```bash
# 1. install oxo-flow (see Installation)
# 2. prepare data: test/fixtures/raw/<sample>_R1.fastq.gz / _R2.fastq.gz
#    (directory input mode; sample = text before the _R1/_R2 suffix)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run
oxo-flow run main.oxoflow -j 8
# 5. run a subset
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

Key config knobs (`KEY=VALUE` overrides work). Scientific defaults are
aligned to the upstream nf-core/eager 2.5.3 `nextflow.config` (enforced by the
static defaults-parity check in `test/test_branches.py`). The only deliberate
deviations are fixture/input-model values: `fasta="test/fixtures/reference/genome.fa"`,
`raw_reads_dir="test/fixtures/raw"`, `run_lanemerge=false` (explicit gate for
directory input), `multivcf_samples=["S1","S2"]` (fixture cohort), `run_endor_spy=false`
(upstream runs endorSpy unconditionally; the port gates the PATH-dependent
helper), `bam_input`/`input_bam` (directory-model BAM input), the split
`kraken2_db`/`malt_db` database parameters, `bcftools_stats_source="auto"`
(port auto-source selector matching upstream's per-tool VCF channel), and
`sexdeterrmine_bedfile=""` (upstream null; empty means omit `-b`). The
upstream `single_stranded` boolean selects the `_singlestrand` vs
`_doublestrand` BAM suffix. All other auditing parameters —
including host-removal mode, post-AR trimming, bowtie2 presets, circular
extension/target, GATK HC/FreeBayes/ANGSD defaults, MultiVCFAnalyzer
thresholds, mapDamage/PMDTools thresholds and `run_bcftools_stats=true` —
match upstream.

- `raw_reads_dir="test/fixtures/raw"` — directory of raw paired-end FASTQs
  (used by raw mode and lanemerge's lane-tagged pattern)
- `skip_fastqc`, `skip_adapterremoval`, `skip_preseq`, `skip_deduplication`,
  `skip_damage_calculation`, `skip_qualimap` — skip QC steps. Skipping
  AdapterRemoval stages the pre-AR pair into `mapping_reads` and maps it
  paired-end (config-gated); skipping deduplication runs `dedup_passthrough`
  so every downstream consumer still gets
  `results/deduplication/{sample}/{sample}_rmdup.bam`. `run_post_ar_trimming=true`
  feeds the trimmed reads into `mapping_reads` and (when AdapterRemoval runs)
  `fastqc_after_clipping`; `large_ref=true` adds `samtools index -c` (with
  an explicit `.bai` index path) for mappers, dedup/markduplicates,
  passthrough, filtering, bam_trim, mapDamage rescaling and RG replacement.
  `multivcf_samples` (default `["S1", "S2"]`) selects the cohort consumed
  by MultiVCFAnalyzer and must be overridden for other cohorts.
- `complexity_filter_poly_g=true` — enable the fastp poly-G filter
  (as upstream, only samples with 2-colour chemistry are filtered:
  also set `colour_chemistry=2`, e.g. NextSeq/NovaSeq; with the
  default `4` no sample is filtered, exactly as upstream)
- `mapper='bwaaln'|'bwamem'|'bowtie2'|'circularmapper'` — all mapper
  branches write the canonical mapped BAM
  `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`); each maps the
  AdapterRemoval output (or the pre-AR pair with `skip_adapterremoval=true`)
- `dedupper='markduplicates'|'dedup'` — DeDup passes `-m` when
  `dedup_all_merged=true`
- `preseq_mode='c_curve'|'lc_extrap'` — `lc_extrap` passes
  `preseq_bootstrap`, `preseq_maxextrap`, `preseq_cval`, `preseq_terms`;
  `-H` is used on the DeDup `.hist` file and `-B` on the mapped BAM
- `skip_trim`, `preserve5p`, `mergedonly` — wire the matching AdapterRemoval
  branches/part lists; `skip_collapse=true` and `single_end=true` fail fast
  (not ported)
- `run_genotyping=true genotyping_tool='pileupcaller'` — enable pileup
  genotyping; requires `pileupcaller_snpfile=... pileupcaller_bedfile=...`
  (fails fast without them); `pileupcaller_method`
  (`randomHaploid|randomDiploid|majorityCall`) and
  `pileupcaller_transitions_mode`
  (`AllSites|SkipTransitions|TransitionsMissing`) are wired.
  `genotyping_source` other than `raw` fails fast (only the deduplicated BAM
  channel is wired)
- `fasta=...` — reference genome FASTA (default: bundled fixture);
  `unzip_reference=true` for a `.gz` FASTA
- `clip_forward_adaptor` / `clip_reverse_adaptor` — adapter sequences
- `bwaalnn/bwaalnk/bwaalnl/bwaalno` — BWA aln parameters (Oliva et al. 2021)
- `run_lanemerge=true` — multi-lane input mode: merge each sample's
  `_L<lane>_`-tagged pairs before clipping (see Requirements; needs
  oxo-flow >= 0.16.0 with `input_groups` support)

## Source

Ported from **[nf-core/eager](https://github.com/nf-core/eager)**, version
`2.5.3` (MIT license), commit
`3f9d64ced5e287391bcd5517a0c40153a01268e5`. The port runs its default
processing path in one conda environment (`environment = { conda =
"envs/eager.yaml" }`) with the same pinned tool versions as upstream's
`nfcore/eager:2.5.3` container (`envs/eager.yaml` carries the upstream
`environment.yml` package pins verbatim; the environment `name:` is
normalized to `eager` for oxo-flow's env naming rules). Optional helper-based
branches resolve their upstream helper from `PATH` and fail fast when absent
(see **Tools** above).
Created 2026-08-15; this workflow may lag behind upstream releases. See
[NOTICE.md](NOTICE.md) for attribution.

## Fidelity

Every upstream process of nf-core/eager 2.5.3 (63 total: 56 top-level
processes plus 7 conditional/indented ones — `makeBWAIndex`,
`makeBT2Index`, `unzip_reference`, `seqtype_merge`, `mtnucratio`,
`nuclear_contamination`, `decomp_kraken`) is listed below.
The 17 processes on the default-parameters main path (directory input,
paired-end, `mapper=bwaaln`, `dedupper=markduplicates`) are ported
byte-faithfully. The non-default branches are ported as `rules/branches.oxoflow`
(each gated on its upstream param, off by default) — including the full
metagenomic screening chain (bbduk complexity filter, kraken, kraken_parse,
kraken_merge, malt, maltextract; note the old "needs the upstream's bundled
MALT install (no conda package)" exclusion reason was wrong — the upstream
`environment.yml` pins `bioconda::malt=0.61` and `bioconda::hops=0.35`, so
MALT and MaltExtract are provided by the pinned conda environment
`envs/eager.yaml`, matching the `nfcore/eager:2.5.3` container).
The multi-lane raw-level merges (`lanemerge`, `lanemerge_hostremoval_fastq`)
are ported as a gated mode (`run_lanemerge`, off by default) built on the
`input_groups` engine primitive (Traitome/oxo-flow#231, oxo-flow >= 0.16.0) —
see the rows below. The remaining `not ported` rows are the BAM-level
library/seqtype channel merges (the port's model has one library per sample),
or nf-core boilerplate (`output_documentation`, `get_software_versions`).

| Upstream process | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| unzip_reference | `unzip_reference` | pigz 2.6, samtools 1.12 | `gunzip -c` + `samtools faidx` into the canonical `results/reference_genome/fasta_index/reference.fa` (+ `.fai`); `when = config.unzip_reference`. Mutually exclusive with `make_fasta_index` (`when = !config.unzip_reference`), and `make_seq_dict` / `make_bwa_index` consume the canonical reference. |
| makeFastaIndex | `make_fasta_index` | samtools 1.12 | `samtools faidx` verbatim on plain input; copies the input to `results/reference_genome/fasta_index/reference.fa` (canonical name; skipped when `unzip_reference=true`) |
| makeSeqDict | `make_seq_dict` | picard 2.26.0 | `picard -Xmx8192M CreateSequenceDictionary` verbatim; output named `reference.dict` (upstream `<fasta-base>.dict`) |
| makeBWAIndex | `make_bwa_index` | bwa 0.7.17 | `cp` into `BWAIndex/` + `bwa index` verbatim; canonical file name `reference.fa` |
| fastqc | `fastqc` | fastqc 0.11.9 | `fastqc -t N -q r1 r2` + rename `*_fastqc.zip` → `*_raw_fastqc.zip` verbatim (per-instance scoped rename; zips moved to `zips/` like the upstream publishDir saveAs). One rule consumes the canonical `results/read_input/` pair for raw, lanemerge and convert modes; stale outputs are cleared before FastQC runs |
| fastp | `fastp` | fastp 0.20.1 | Off by default, same as upstream (`complexity_filter_poly_g=false`). PE flags verbatim; input is the canonical `results/read_input/` pair (no existence-check precedence). **Upstream feeds fastp only the 2-colour-chemistry branch** (`ch_input_for_fastp.twocol`, main.nf lines 723-746): with the default `colour_chemistry=4` fastp runs on zero samples even when the flag is on. The port mirrors this gate (`when = complexity_filter_poly_g && colour_chemistry == 2`); use `colour_chemistry=2` to actually filter poly-G |
| adapter_removal | `adapter_removal` | adapterremoval 2.3.2, adapterremovalfixprefix 0.0.5, pigz 2.6 | Runs on the canonical `results/pre_ar_reads/` pair (fastp output when active, else `read_input`) — no shell existence checks. Default PE collapse branch verbatim (`--collapse --trimns --trimqualities`, upstream 5-file cat list, `AdapterRemovalFixPrefix \| pigz -p <cpus-1>` with the thread count guarded at minimum 1); `skip_trim`, `preserve5p` and `mergedonly` select the matching upstream command/part list. `skip_collapse=true` fails fast (not ported). Stale workdir parts and declared outputs are removed before the tool runs |
| fastqc_after_clipping | `fastqc_after_clipping` | fastqc 0.11.9 | Verbatim; zips to `zips/` |
| bwa | `bwa_aln` | bwa 0.7.17, samtools 1.12 | Consumes `results/mapping_reads/{sample}_R{1,2}.fastq.gz` + BWA index. Collapsed branch: `bwa aln -n/-l/-k/-o` + `bwa samse` with the eager `@RG` string; `skip_adapterremoval=true` switches to paired `bwa aln` R1/R2 + `bwa sampe` (upstream PE branch). Both sort/index to the canonical mapped-BAM contract `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`; `samtools index -c` under `large_ref=true`) |
| bwamem | `bwamem` | bwa 0.7.17, samtools 1.12 | `bwa mem -t N` + sort + index with the eager @RG string; `when = config.mapper == 'bwamem'`. Collapsed mode maps `mapping_reads` R1 single-end; `skip_adapterremoval=true` passes R1+R2. Writes canonical `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`) |
| bowtie2 | `bowtie2` | bowtie2 2.4.4, samtools 1.12 | Collapsed branch `bowtie2 -x reference -U <mapping_reads R1>`; `skip_adapterremoval=true` uses `-1/-2` on `mapping_reads` R1/R2. Emits `--rg-id`/`--rg` read-group metadata and writes the canonical mapped-BAM path (+ `.bai`); `when = config.mapper == 'bowtie2'` |
| makeBT2Index | `make_bt2_index` | bowtie2 2.4.4 | `bowtie2-build` into `results/reference_genome/bt2_index/`; `when = config.mapper == 'bowtie2'` |
| circulargenerator | `circulargenerator` | circularmapper 1.93.5, bwa | Copies the canonical reference into `results/reference_genome/circularmapper_index/reference.fa`, runs `circulargenerator -e -i -s`, and keeps the tool's three related outputs together: elongated FASTA `reference_<ext>.fa`, the changed-sequence marker `reference.fa_<ext>_elongated`, and the unmodified `reference.fa` copy (`RealignSAMFile` derives `<reference passed to -r>_<ext>_elongated`). Real 1.93.5 matches `-s` against sequence names with `String.contains` (substring, NOT exact ID): target `chr1` also matches `chr10`/`chr11`, and every substring-matching sequence is elongated and listed in the marker (one name per line, FASTA order). The rule preserves this upstream behavior (multi-match is accepted and realigns all matched contigs; documented, with a unique target recommended when only one contig should be circularized). Real 1.93.5 exits 0 on a missing target writing an UNMODIFIED FASTA copy + 0-byte marker, so the rule fails fast unless the marker is non-empty AND the elongated FASTA differs from the reference; it then runs `bwa index reference_<ext>.fa` (indexing the FASTA, never the marker). The bundled fixture has no `MT` contig; default `circulartarget=MT` (upstream default, with `circularextension=500`) therefore fails fast explicitly, and `circulartarget=chr1` exercises the real branch on the fixture (unique there: only `chr1`/`chr2` headers) |
| circularmapper | `circularmapper` | bwa + circularmapper 1.93.5 | Consumes `mapping_reads` R1/R2, elongated FASTA `reference_<ext>.fa`, the unmodified `reference.fa`, and the changed-sequence marker. Collapsed `bwa aln`/`bwa samse` or paired `bwa aln` R1/R2 + `bwa sampe` (`skip_adapterremoval=true`) feeds `realignsamfile -r reference.fa -e <ext>` with the marker beside `-r` so header shortening/splitting/re-projection actually run; `bwa index`/`aln` never see the marker. All intermediates (`tmp.out`, `tmp_realigned.bam`, `.sai`) live in a per-sample `mktemp -d` scratch with an `EXIT` trap, so parallel samples do not race; final output is canonical `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`) |
| convertBam | `convert_bam` | samtools 1.12, pigz | BAM-to-FASTQ mode: `when = config.bam_input && config.run_convertinputbam`. Extracts a PAIR: `samtools collate -O -u \| samtools fastq -1/-2 -s /dev/null -0 /dev/null -n -F 0x900` + pigz (samtools fastq -1/-2 write FILES, not stdout; collate ensures mate pairing for the unique-QNAME requirement). Deviation from upstream's SE-only shape: the port is pure-PE. WIRED: `input_reads_convert` stages the pair into `results/read_input/`, feeding the single `fastqc` rule, fastp (when enabled) and `adapter_removal`; stale temp/declared outputs are cleared before conversion. Fixture `test/fixtures/bam/S1.bam` is dry-run-tested in test/run.sh and executed in test/test_branches.py |
| indexinputbam | `indexinputbam` | samtools 1.12 | Verbatim gate (`bam != 'NA' && !run_convertinputbam` → `config.bam_input && !config.run_convertinputbam`) and script (`samtools index` with `-c` under `large_ref=true`; output tuple includes `.bai`). Copies the input BAM to the canonical mapped-BAM path `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bam.bai`) so the whole downstream chain (flagstat, markduplicates/dedup/passthrough, preseq, damageprofiler, qualimap, ...) consumes it unchanged; FASTQ preprocessing is when-gated off in this mode. Naming compromise: the CSI index produced by `-c` lands in a `.bai`-named file (upstream emits `*.{bai,csi}`) |
| hostremoval_input_fastq | `hostremoval_input_fastq` | extract_map_reads.py (bundled) | One rule for every mapper, consuming the canonical mapped BAM and the canonical `results/read_input/{sample}_R{1,2}.fastq.gz` pair (`samtools index`, `-m`, `-merged` whenever `skip_collapse=false` (default), `-of`/`-or`, `-t`; default `-m remove` per upstream); `when = config.hostremoval_input_fastq && (!config.bam_input || config.run_convertinputbam)`. No existence-check fallback; lanemerge and convert inputs are already staged in `read_input`. The helper resolves from `PATH` per **Tools** |
| samtools_flagstat | `samtools_flagstat` | samtools 1.12 | Verbatim: `samtools flagstat > {libraryid}_flagstat.stats` |
| samtools_filter | `samtools_filter` | samtools 1.12, pigz 2.6 | One rule consuming the canonical mapped BAM (`when = config.run_bam_filtering`); minreadlength-0 branches selected by `bam_unmapped_type`: `discard` (`-F4 -q <thr>`, default) and `fastq` (upstream `-f4` / `-F4 -q` + `samtools fastq -tN \| pigz -p <cpus-1>` + `rm`, with the pigz thread count guarded at minimum 1), both verbatim. `discard` writes an EMPTY `{sample}.unmapped.fastq.gz` placeholder (never consumed; metagenomic rules are gated on `bam_unmapped_type == 'fastq'`). Unsupported `keep`/`bam`/`both` values fail fast; stale filter outputs are cleared before filtering |
| samtools_flagstat_after_filter | `samtools_flagstat_after_filter` | samtools 1.12 | `samtools flagstat` on the filtered BAM; `when = config.run_bam_filtering` |
| picard_addorreplacereadgroups | `picard_addorreplacereadgroups` | picard 2.26.0, samtools | RG replacement for MultiVCFAnalyzer; output `{sample}_rg.bam` is consumed by `genotyping_ug_rg` when `run_genotyping && genotyping_tool == 'ug' && run_multivcfanalyzer` (no longer a dead-end); `samtools index -c` under `large_ref=true` |
| markduplicates | `markduplicates` | picard 2.26.0, samtools 1.12 | Default dedupper. picard MarkDuplicates verbatim (`-Xmx4096M`, `REMOVE_DUPLICATES=TRUE AS=TRUE`, `VALIDATION_STRINGENCY=SILENT`) + `samtools index`. INPUT is the canonical mapped BAM directly; stale rule-scoped outputs are cleared first. With `skip_deduplication=true`, `dedup_passthrough` copies the mapped BAM to the same `{sample}_rmdup.bam` contract (+ `.bai`) |
| dedup | `dedup` | dedup 0.12.8, samtools 1.12 | Alternative dedupper (`dedupper='dedup'`). Verbatim: `dedup -Xmx4g -i ... -o . -u [-m]`, `mv *.log dedup.log`, in-place `samtools sort`, index. `dedup_all_merged=true` passes `-m`; upstream's `mv {bam}` becomes a `cp` preserving the shared mapped BAM; stale outputs/logs are cleared first |
| preseq | `preseq` (+ `preseq_dedup`) | preseq 3.1.2 | `preseq_mode = c_curve \| lc_extrap`; `lc_extrap` passes `preseq_bootstrap -n`, `preseq_maxextrap -e`, `preseq_cval -cval`, `preseq_terms -x`; `preseq` consumes the mapped BAM with `-B` (markduplicates or `skip_deduplication=true`), `preseq_dedup` consumes the DeDup `.hist` with `-H`. Output is kept at `results/preseq/{sample}_PE.mapped.preseq`; invalid modes fail fast |
| bedtools | `bedtools_coverage` | bedtools 2.30.0, pigz | verbatim genome.txt + `bedtools coverage` breadth/depth, with the genome file under a per-sample `mktemp -d` scratch (no shared `genome.txt`) and absolute `anno_file` paths preserved; `when = config.run_bedtools_coverage` |
| damageprofiler | `damageprofiler` | damageprofiler 0.4.9 | Verbatim: `-Xmx4g -i <rmdup bam> -r <fasta> -l 100 -t 15 -o . -yaxis_damageplot 0.30`; output lands in `results/damageprofiler/<bam-basename>/` as upstream |
| mapdamage_calculation | `mapdamage_calculation` | mapdamage2 2.2.1 | verbatim `mapDamage -i -r --ymax --no-stats` (+ `-n <N> --downsample-seed=1` when `mapdamage_downsample != 0`, `--single-stranded` when `single_stranded=true`); stale output dir cleared at start and removed on failure; `when = !skip_damage_calculation && damage_calculation_tool == 'mapdamage'` |
| mapdamage_rescaling | `mapdamage_rescaling` | mapdamage2 2.2.1, samtools | verbatim `--rescale --rescale-out --seq-length` (+ optional `--rescale-length-5p/3p` and `--single-stranded`) + index (`-c` with `large_ref=true`); stale bam/bai cleared at start and removed on failure; `when = config.run_mapdamage_rescaling` |
| mask_reference_for_pmdtools | `mask_reference_for_pmdtools` | bedtools 2.30.0 | `bedtools maskfasta`; requires non-empty `pmdtools_mask_bed`, output validated; `when = pmdtools_reference_mask && run_pmdtools` |
| pmdtools | `pmdtools` / `pmdtools_masked` | pmdtools 0.60, samtools | verbatim calmd|pmdtools filter + range chain incl. the 141 trap; `pmdtools_masked` consumes the masked reference when `pmdtools_reference_mask=true`, `pmdtools` consumes canonical `reference.fa` otherwise; treatment follows `udg_type` (`--UDGminus` default, `--UDGhalf`, `--CpG`), `pmdtools_platypus=true` adds `--platypus`, max reads 10000, `large_ref=true` uses `samtools index -c`; `when = config.run_pmdtools` |
| bam_trim | `bam_trim` | bamutil 1.0.15, samtools | `bam trimBam -L -R` in a per-sample `mktemp -d` scratch (no shared `tmp.bam`) + sort/index; skips `udg_type=full` like upstream, selects the upstream double/single × half/none clip values from `single_stranded`/`udg_type` (defaults 0/0; `-c` when `bamutils_softclip=true`), output `{sample}_udg{udg_type}.trimmed.bam`; `when = config.run_trim_bam && config.udg_type != 'full'` |
| post_ar_fastq_trimming | `post_ar_fastq_trimming` (+ `_noar`) | fastp 0.20.1 | Default collapsed branch trims the combined AdapterRemoval read (`--trim_front1/--trim_tail1`). `post_ar_fastq_trimming_noar` runs when `skip_adapterremoval=true` using the PE branch on `pre_ar_reads` R1/R2 with `--trim_front1/2 --trim_tail1/2` and both outputs. WIRED: `mapping_reads_postar[_noar]` consumes the trimmed output into the canonical mapping-read pair (feeding mappers), and `fastqc_after_clipping` consumes it through `mapping_reads` when AdapterRemoval runs; `when = config.run_post_ar_trimming` |
| lanemerge | `lanemerge` + `lanemerge_r2` | cat (pigz 2.6) | Gated multi-lane mode (`run_lanemerge=true`, off by default): groups each sample's lane-tagged pairs from `raw_reads_dir` (`{sample}_L{lane}_R{1,2}.fastq.gz`) via `input_groups` (group_by = sample, keep = lane; Traitome/oxo-flow#231, oxo-flow >= 0.16.0) and `cat`s them into `results/lanemerging/`, staged into `results/read_input/` by `input_reads_lanemerge`. All selected samples must be lane-tagged; convert mode takes precedence over `run_lanemerge`. Deviations: merges raw per-lane pairs pre-clipping (not post-AR) and always merges R2 (pure-PE); a fail-fast `{input}` guard prevents silently empty merges |
| lanemerge_hostremoval_fastq | `hostremoval_input_fastq` | extract_map_reads.py (bundled) | Ported via the canonical `results/read_input/` staging: with `run_lanemerge=true` that pair is the lanemerged pair (all selected samples must be lane-tagged); with BAM-convert mode it is the converted pair. The old per-sample raw-file fallback was removed; `hostremoval_input_fastq` consumes `read_input` directly |
| library_merge | — | samtools 1.12 | not applicable — data model: upstream merges the per-LIBRARY dedup BAMs of a sample (`samtools merge`, main.nf 1967); the port's directory-input model has ONE library per sample (library = sample, lane = 0) and one BAM per sample at every stage, so there are no multi-library BAMs to merge. Model-checked 2026-09-07 (oxo-flow 0.17.2, 4-probe feasibility study): undeclared `{library}` fails at run; `[[values]]` fan-out + expand_inputs re-fans the merge per library value (last-writer-wins, not a gather); `input_groups` (group_by = sample) DOES fold `S1_LIB1`/`S1_LIB2` into one S1 group — but only after re-keying the entire chain per `{sample}_{library}` (upstream runs every step per library), a sizable model change. Declare each library as its own sample (or pre-merge) before running |
| additional_library_merge | — | samtools 1.12 | not applicable — data model: same constraint as `library_merge` (merges the per-library bam_trim BAMs, main.nf 2320); the port has one BAM per sample per stage |
| seqtype_merge | — | samtools 1.12 | not applicable — data model: upstream merges the per-seqtype mapped BAMs of mixed PE/SE libraries into one BAM per library (`samtools merge`, main.nf 1597); the port is pure-PE (sample = text before `_R1`/`_R2`) with one mapped BAM per sample, so there are no mixed-PE/SE BAMs to merge. Convert SE samples to PE or run SE-only samples separately |
| qualimap | `qualimap` | qualimap 2.2.2d | Default path, ported: `qualimap bamqc -bam <rmdup bam> -nt 2 -outdir . -outformat "HTML" --java-mem-size=4G` verbatim; output lands in `results/qualimap/<bam-base>_bamqc/` as upstream |
| genotyping_pileupcaller (+ `genotyping_pileupcaller_single`) | `genotyping_pileupcaller` / `genotyping_pileupcaller_single` | samtools 1.12, sequencetools 1.5.2 | Off by default (`run_genotyping=false`). Two mutually exclusive strandedness twins mirror upstream main.nf 2610-2625: `single_stranded=false` runs `genotyping_pileupcaller` (`--<pileupcaller_method> [transition flag] --sampleNames <csv> [-f <snp>] -e pileupcaller.double`, outputs `pileupcaller.double.{snp,geno,ind}`), while `single_stranded=true` runs `genotyping_pileupcaller_single` with `--singleStrandMode` and **no** transition filter (upstream sets transitions_mode="" for strandedness == "single"), writing `pileupcaller.single.{snp,geno,ind}`. Both declare reference.fa/.fai inputs plus the BAM fan-in via `expand_inputs`, separate `{input}` into BAM-only positionals vs the declared reference files (fail-closed on unexpected/empty inputs), validate each BAM with `samtools quickcheck -v`, pass the reference only via `-f`, and clear stale double/single outputs before running. `pileupcaller_method` (`randomHaploid|randomDiploid|majorityCall`) and `pileupcaller_transitions_mode` (`AllSites|SkipTransitions|TransitionsMissing`) are validated (invalid values fail fast); `genotyping_source` other than `raw` fails fast; `-l`/`-f` require `pileupcaller_bedfile`/`pileupcaller_snpfile` (fail-fast guard, upstream exit-1 parity); declared outputs match real pileupCaller 1.5.2 `.snp`/`.geno`/`.ind` (no `.eigenstratgeno`/`.sites`) |
| genotyping_ug | `genotyping_ug` (+ `genotyping_ug_rg`) | gatk3 3.5, bgzip | GATK3 RealignerTargetCreator → IndelRealigner → UnifiedGenotyper → bgzip; `when = run_genotyping && genotyping_tool == 'ug'`. When `run_multivcfanalyzer=true`, `picard_addorreplacereadgroups` runs first and `genotyping_ug_rg` consumes `results/genotyping/{sample}_rg.bam` (upstream `ch_readgroup_replacement_for_ug`); otherwise `genotyping_ug` consumes the rmdup BAM. Both declare the reference dictionary input and write `results/genotyping/{sample}.unifiedgenotyper.vcf.gz` |
| genotyping_hc | `genotyping_hc` | gatk4 4.2.0.0, bgzip | verbatim HaplotypeCaller flags + bgzip; `when = run_genotyping && genotyping_tool == 'hc'` |
| genotyping_freebayes | `genotyping_freebayes` | freebayes 1.3.5, bgzip | `freebayes -f <canonical reference.fa> ... <rmdup bam>` + bgzip; declares both rmdup BAM and `results/reference_genome/fasta_index/reference.fa` (+ `.fai`) inputs so targeted genotyping/BAM pass-through schedules the reference; `when = run_genotyping && genotyping_tool == 'freebayes'` |
| genotyping_angsd | `genotyping_angsd` | angsd 0.935 | Runs in `results/genotyping/` with a per-sample filelist under a `mktemp -d` scratch directory (trap-cleaned; no shared `bam.filelist` and no undeclared filelist left in `results/`), invokes `angsd -bam <scratch>/{sample}.bam.filelist -GL <code> -doGlF <code> -out {sample}.angsd` with upstream default names `samtools`/`binary` translated to `1`/`1`, and declares both real outputs `results/genotyping/{sample}.angsd.arg` and `{sample}.angsd.glf.gz` (real angsd 0.935 writes both for `-doGlF 1` and `4`); fails fast if `.arg` or `.glf.gz` is not produced; `beagle`/`2` (writes `.beagle.gz`) and other unsupported values fail fast because only `binary`/`text` (numeric `1`/`4`) match the declared `.glf.gz` output; `when = run_genotyping && genotyping_tool == 'angsd'` |
| bcftools_stats | `bcftools_stats` | bcftools 1.12 | `bcftools stats <vcf.gz> -F <fasta>`; `run_bcftools_stats` defaults to upstream `true`, gated on a compatible genotyping tool (`ug`/`hc`/`freebayes`), with `bcftools_stats_source="auto"` deriving the VCF from `genotyping_tool` (explicit `unifiedgenotyper|haplotypecaller|freebayes` override supported); stale output cleared and output validated |
| eigenstrat_snp_coverage (+ `eigenstrat_snp_coverage_single`) | `eigenstrat_snp_coverage` / `eigenstrat_snp_coverage_single` | eigenstratdatabasetools 1.0.2, python 3.9.4 | Off by default, same as upstream. Exclusive strandedness twins: double consumes `pileupcaller.double.{snp,geno,ind}` and writes `double_eigenstrat_coverage.txt` + `double_eigenstrat_coverage_mqc.json`; single consumes `pileupcaller.single.{snp,geno,ind}` and writes `single_eigenstrat_coverage.txt` + `single_eigenstrat_coverage_mqc.json`. Verbatim: `eigenstrat_snp_coverage -i pileupcaller.<strandedness> ><strandedness>_eigenstrat_coverage.txt` + `parse_snp_cov.py` (bundled upstream script, called via `python3 scripts/parse_snp_cov.py` — oxo-flow does not auto-add `bin/` to PATH). Both clear stale double/single coverage files on entry and failure |
| metagenomic_complexity_filter | `metagenomic_complexity_filter` | bbduk 38.92 | verbatim `bbduk.sh -Xmx<g>g in=... threads=N entropymask=f entropy=<entropy> out=<in>_lowcomplexityremoved.fq.gz 2> <in>_bbduk.stats` — the output keeps upstream's `${input}_lowcomplexityremoved.fq.gz` naming; `when = metagenomic_complexity_filter && run_bam_filtering && bam_unmapped_type == 'fastq'` (upstream validates the same combination at workflow start, main.nf 115-122) |
| malt | `malt` | malt 0.61 | verbatim `malt-run -J-Xmx<g>g -t N -v -o . -d <db> [-a . -f SAM] -id -m -at -top <min-supp> -mq --memoryMode -i <all fastqs>` — one instance over ALL samples' unmapped reads (upstream `collect()`); reads the entropy-filtered fastqs when the complexity filter is on (upstream channel switch); `--database` is split into `malt_db` + `kraken2_db`; the percent/reads min-support exclusivity check (main.nf 129-134) is a shell guard; the per-input `.rma6` outputs are undeclared (no fixed template) — only `malt.log` is declared; live-verified on bioinfo-wsx 2026-09-08 (nfcore/eager:2.5.3, MALT 0.6.1): DB built via `malt-build -i genome_acc.fa -o malt-db2 -s1 -t 4 -mh 100 -v` + acc2taxa map → 9606, `--memoryMode map` required (load OOMs), engine-verbatim full run reaches malt ✓ 17.9s with `-mq 100` (run-malt7.out) and chain v6 (percent min-support 0.01) produced rma6s feeding maltextract; `when = run_metagenomic_screening && run_bam_filtering && bam_unmapped_type == 'fastq' && metagenomic_tool == 'malt'` |
| maltextract | `maltextract` | hops 0.35 | verbatim `MaltExtract -Xmx<g>g -t <taxon_list> -i <rma6s> -o results/ -r <ncbifiles> -p N -f -a --minPI <flags>` + `postprocessing.AMPS.r -r results/ -m -t N -n <taxon_list> -j`; requires `maltextract_taxon_list` + `maltextract_ncbifiles` (fail-fast guard); consumes the rma6s via glob with a DAG edge through `malt.log`; live-verified on bioinfo-wsx 2026-09-08 (nfcore/eager:2.5.3, MaltExtract 1.7 + AMPS): def_anc mode with `--destackingOff --dupRemOff --downSampOff` over the chain-v6 rma6s passed all 3 AMPS damage gates (default dr4 = 1.0 from editDistance [15,6,3,2], ancient dr4 = 1.0, mapDam = C>T_1 = 1.0) and rendered `heatmap_overview_Wevid.pdf` + `.tsv` + `.json` + per-sample candidate-profile PDFs; note the dr4 rise-penalty means damage-free fixtures leave the trg1 gate empty (image() crash) — the fixture needs light C>T damage; `when = run_maltextract && metagenomic_tool == 'malt'` (upstream verbatim) |
| kraken | `kraken` | kraken2 2.1.2 | verbatim `kraken2 --db <db> --threads N --output <prefix>.kraken.out --report-minimizer-data --report <prefix>.kraken2_report <fastq>` + `cut -f1-3,6-8 > <prefix>.kreport`; reads the entropy-filtered fastq when the complexity filter is on (upstream channel switch); the output prefix is normalized to `{sample}.unmapped.fastq` in both branches (upstream prefixes by the input basename — see deviations); live-verified on tx-ubuntu 2026-08-27 (synthetic 2-taxon kraken2 DB built in-container via `kraken2-build --add-to-library` with `kraken:taxid|` headers; 14/14 injected alien reads classified as *Alienus syntheticus*, 18 succeeded / 0 failed); `when = run_metagenomic_screening && run_bam_filtering && bam_unmapped_type == 'fastq' && metagenomic_tool == 'kraken'` |
| kraken_parse | `kraken_parse` | python 3.9.4 | verbatim `kraken_parse.py -c <min_support_reads> -or <read csv> -ok <kmer csv> <kreport>` (upstream script bundled in `scripts/`, called via `python3 scripts/kraken_parse.py` — oxo-flow does not auto-add `bin/` to PATH); gated on the same `when` as kraken (upstream no-ops the process via an empty channel); live-verified on tx-ubuntu 2026-08-27 (same run as kraken) |
| kraken_merge | `kraken_merge` | python 3.9.4 | verbatim `merge_kraken_res.py -or kraken_read_count.csv -ok kraken_kmer_duplication.csv` (upstream script bundled in `scripts/`; it scans the working dir for the per-sample CSVs, which the fan-in gathers into one instance); gated on the same `when` as kraken; live-verified on tx-ubuntu 2026-08-27 (same run as kraken) |
| decomp_kraken | `kraken` (folded in) | kraken2 2.1.2 | folded into the kraken shell: a `.tar.gz` `kraken2_db` is unpacked inside the rule's per-sample `mktemp -d` scratch (`tar xzf`, `mkdir -p <db>`, `mv *.k2d <db>/`) — no when-expression can test a filename suffix; fails if no `.k2d` results (deviation, documented below) |
| sexdeterrmine | `sexdeterrmine` | sexdeterrmine 1.1.2 | upstream cohort contract: stages BAMs as `*_<single/double>strand.bam` in per-rule scratch, writes `bamlist.txt`, runs `samtools depth -aa -q30 -Q30 [-b <sexdeterrmine_bedfile>] -f bamlist.txt \| sexdeterrmine -f bamlist.txt > SexDet.txt`, publishes `results/sex_determination/SexDet.txt` + `sexdeterrmine.json`; stale outputs cleared/failure-cleaned; `when = config.run_sexdeterrmine` |
| sexdeterrmine_prep | `sexdeterrmine_prep` | sexdeterrmine 1.1.2 | Stages the deduplicated BAM at `results/sexdeterrmine_prep/{sample}.bam` (upstream renames per-library BAMs; the cohort rule reproduces the `*_<strandedness>strand.bam` names in scratch); `when = config.run_sexdeterrmine` |
| mtnucratio | `mtnucratio` | mtnucratio 0.7 (`bioconda::mtnucratio=0.7` in `envs/eager.yaml`) | real `mtnucratio -Xmx`; expects real adjacent outputs `<bam>.mtnucratio` + `<bam>.mtnucratiomtnuc.json` (moved atomically to declared `results/mtnucratio/{sample}_rmdup.bam.mtnucratio` + `.mtnucratiomtnuc.json`), matches `@SQ` headers by substring like MTtoNucCalculator 0.7 (`MT` matches `chrMT`), validates real text metrics/JSON fields, fails closed on missing identifier/tool error/zero output, clears stale/adjacent outputs; `when = config.run_mtnucratio` |
| nuclear_contamination | `nuclear_contamination` | angsd 0.935, contamination | upstream command: `samtools index <bam>`; `angsd -i <bam> -r ${contamination_chrom_name}:5000000-154900000 -doCounts 1 -iCounts 1 -minMapQ 30 -minQ 30 -out {sample}.doCounts`; `contamination -a {sample}.doCounts.icnts.gz -h <bundled assets/angsd_resources/HapMapChrX.gz> 2> {sample}.X.contamination.out` in per-sample scratch; output `results/nuclear_contamination/{sample}.X.contamination.out`, stale/failure cleanup; `when = config.run_nuclear_contamination` |
| endorSpy | `endor_spy` | endorSpy | `endorS.py` from `PATH` in per-sample scratch, publishing `results/endorspy/{sample}_endogenous_dna_mqc.json` (real helper filename), non-empty validation, stale removal; `when = config.run_endor_spy` (upstream runs it unconditionally; the port gates it to keep the default path unchanged) |
| print_nuclear_contamination | `print_nuclear_contamination` | bundled `scripts/print_x_contamination.py` | upstream cohort aggregation (`print_x_contamination.py <all *.X.contamination.out>`), publishes `results/nuclear_contamination/nuclear_contamination.txt` (header + per-individual rows) and `nuclear_contamination_mqc.json`; validates per-sample inputs and removes stale/failed outputs; `when = config.run_nuclear_contamination` |
| multivcfanalyzer | `multivcfanalyzer` | multivcfanalyzer 0.85.2, pigz | Copies each UG VCF from `results/genotyping/` into `results/multivcfanalyzer/` before `pigz -d` (so `*.vcf` is non-empty in the tool workdir and the shared input is not mutated), runs the cohort `multivcfanalyzer ... *.vcf`, then compresses the outputs; `when = run_genotyping && genotyping_tool == 'ug' && run_multivcfanalyzer && gatk_ploidy == 2` (upstream parity). Cohort list `multivcf_samples` defaults to `["S1", "S2"]` and must be overridden for another cohort |
| vcf2genome | `vcf2genome` | vcf2genome 0.91, pigz | Copies the UG VCF into `results/consensus_sequence/` before decompressing (fixes the `$OLDPWD` path that looked for a missing `.vcf` in the consensus dir), runs `vcf2genome` with the canonical reference, verifies/compresses `{sample}.fasta`, `_refmod` and `_uncertainty`; `when = config.run_vcf2genome` |
| multiqc | `multiqc` | multiqc 1.16 | `multiqc -f --config assets/multiqc_config.yaml .` (the upstream `--title/--filename` run-name flags are nf-core boilerplate and are dropped). Stages every upstream multiqc process input into `results/multiqc/<module>/` with upstream directory/file names: default modules (fastqc_raw, fastqc, adapter_removal, flagstat, preseq, damageprofiler, qualimap, markdup/dedup, fastp, genotyping) and gated branches (mapping/bt2, flagstat_filtered, mapdamage, sexdeterrmine, mutnucratio [upstream spelling], endorspy, nuclear_contamination, multivcfanalyzer, bcftools_stats, fastp_lowcomplexityfilter, malt, kraken, hops). Staging is fail-closed per active module/sample (a missing active input exits 1; inactive branches are absent); only upstream-optional `hops/*_Wevid.json` stays optional. Report at `results/multiqc/multiqc_report.html` |
| output_documentation | — | — | not ported — nf-core boilerplate docs process (markdown_to_html.py of static run docs); upstream runs it unconditionally, so porting it would change the default plan for zero analytical value |
| get_software_versions | — | — | not ported — nf-core boilerplate versions process (scrapes `$workflow`/`$nextflow` native variables into a versions.yml; a versions.yml has no oxo-flow equivalent, and `scrape_software_versions.py` targets Nextflow env vars) |

Additional deviations from upstream (all on the default path):

- The `publishDir` mechanism has no oxo-flow equivalent: outputs are written
  directly at the `results/...` paths upstream publishes to (see
  `output = [...]` in `main.oxoflow`); `publish_dir_mode`/`saveAs` are
  folded into the shells where they rename files.
- Reference files use the canonical name `reference.fa` (and
  `reference.dict`) in `results/reference_genome/` instead of the input
  fasta basename; all reference-consuming rules point at those copies.
- Upstream labels are baked into per-rule `[rules.resources]`:
  `sc_tiny` 1 cpu/1G/4h, `sc_small` 1/4G, `sc_medium` 1/8G, `mc_small`
  2/4G, `mc_medium` 4/8G, plus the base-process default (1 cpu/7G/24h)
  used by the undefined `mc_tiny` label (eigenstrat_snp_coverage).
  JVM heaps are byte-identical (`-Xmx8192M`, `-Xmx4096M`, `-Xmx4g`,
  `--java-mem-size=4G`).
- Gated-mode deviations (`run_lanemerge=true`, off by default):
  - upstream runs `lanemerge` on the per-library collapsed fastqs AFTER
    AdapterRemoval (main.nf 1125); the port merges the raw per-lane pairs
    BEFORE clipping (the `lanemerge_hostremoval_fastq` raw-level semantics)
    so that clipping, mapping, dedup, damage and QC all run on the merged
    pair exactly once. The lane-tagged naming (`{sample}_L{lane}_R{1,2}`)
    is upstream's TSV input-mode style; the port gates on `run_lanemerge`
    (auto-detection from filenames is impossible for a when-expression).
    All selected samples must be lane-tagged; convert mode takes precedence
    over `run_lanemerge` (mutually exclusive `when` gates). The port always
    merges R2 as well (pure-PE, both ends must exist).
  - `fastqc` runs once on the canonical read-input pair (raw, lanemerged or
    BAM-converted), replacing the old `fastqc_lanemerged` / `fastqc_baminput`
    twins.
- Contract deviations from the 2026-12-18 audit fixes:
  - All mappers (`bwaaln`, `bwamem`, `bowtie2`, `circularmapper`) consume the
    canonical `results/mapping_reads/{sample}_R{1,2}.fastq.gz` pair and write
    the canonical mapped-BAM contract
    `results/mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`), so every
    downstream rule (flagstat, dedup, preseq, damageprofiler, qualimap,
    filtering, genotyping, ...) consumes it unchanged. One rule per mapper
    branches on `skip_adapterremoval` (collapsed vs paired-end) instead of
    duplicating `*_noar` rules; `mapping_reads_{ar,postar,prear,postar_noar}`
    stage the selected reads config-gated. `samtools_filter` and
    `hostremoval_input_fastq` are single rules again (no per-mapper BAM naming).
  - `skip_adapterremoval=true` bypasses AdapterRemoval and maps the pre-AR
    pair paired-end through `mapping_reads_prear`; `skip_deduplication=true`
    runs `dedup_passthrough` to keep the `_rmdup.bam` contract for all
    consumers. `post_ar_fastq_trimming[_noar]` feeds
    `mapping_reads_postar[_noar]` (mappers) and `fastqc_after_clipping`
    (mapping QC), matching upstream `ch_post_ar_trimming_for_lanemerge`
    routing.
  - Input selection is config-gated staging, not file existence: stale
    `convert_bam` / `lanemerging` / `FastP` files cannot override a raw run,
    and toggling modes on rerun overwrites the canonical inputs. Adapter
    removal, mappers, dedup/markduplicates, preseq and the filter rule clear
    their rule-scoped stale outputs before running.
  - `preseq_mode`/`preseq_bootstrap`/`preseq_maxextrap`/`preseq_cval`/
    `preseq_terms`, `dedup_all_merged`, `pileupcaller_method` and
    `pileupcaller_transitions_mode` are wired; `skip_trim`/`preserve5p`/
    `mergedonly` wire the matching AdapterRemoval branches. `skip_collapse`
    and `single_end=true` fail fast (not ported); `genotyping_source` other
    than `raw` fails fast; `save_reference` is a documented no-op (outputs
    are always kept under `results/reference_genome/`). `pigz -p` values from
    `threads-1` are clamped to at least 1.
  - `run_bam_filtering=true` routes the filtered BAM into
    `markduplicates_filtered` / `dedup_filtered` / `dedup_passthrough_filtered`
    / `preseq_filtered` (upstream `ch_filtering_for_*` semantics); the
    unfiltered BAM still feeds `samtools_flagstat` and hostremoval.
  - `unzip_reference=true` now owns the canonical reference (`gunzip` +
    `samtools faidx`) while `make_fasta_index` is gated off; `make_seq_dict`
    and `make_bwa_index` consume `results/reference_genome/fasta_index/reference.fa`.
  - `circulargenerator` mirrors the real circularmapper 1.93.5 contract:
    the elongated FASTA `reference_<ext>.fa` is indexed/aligned; the
    changed-sequence marker `reference.fa_<ext>_elongated` and unmodified
    `reference.fa` copy are KEPT beside each other because `RealignSAMFile`
    derives `<reference passed to -r>_<ext>_elongated` from `-r` (deleting
    the marker silently skips header shortening/boundary re-projection, and
    drops mapped reads with filtering). Real 1.93.5 `CircularGenerator.java`
    matches `-s` via `String.contains` against sequence names (substring, not
    exact ID): target `chr1` matches `chr10`/`chr11`, and all matching
    records are elongated and written to the marker in FASTA order. The rule
    keeps that upstream behavior (does not fail on multi-match); choose a
    target string that is unique if only one contig must be circularized.
    Real 1.93.5 exits 0 on a missing target by writing an unmodified FASTA
    copy + 0-byte marker, so the rule fails fast unless the marker is
    non-empty AND the FASTA differs from the reference. `circularmapper` runs
    in a per-sample `mktemp -d` scratch with an `EXIT` trap (no shared
    `tmp.out`/`tmp_realigned.bam` race). Fixture has `chr1`/`chr2`, no
    `MT`: default `circulartarget=MT` (upstream default, with
    `circularextension=500`) fails fast; use `circulartarget=chr1` on the
    fixture (unique) or a reference with an `MT` contig.
  - Absolute-path safety: shells resolve input/config paths through a
    `rootpath` helper that prefixes only relative paths; absolute
    `raw_reads_dir`, `fasta`, `input_bam`, `pileupcaller_*file`, `anno_file`,
    `kraken2_db`, `malt_db`, and `maltextract_*` paths are passed unchanged
    (previously a `$ROOT/` prefix produced nonexistent `$ROOT//abs/...`).
  - Per-rule scratch/fail-closed fixes: `bam_trim` uses per-sample private
    `mktemp -d` scratch (`tmp.bam` no longer shared), skips `udg_type=full`,
    and selects the upstream double/single × half/none clip values from
    `single_stranded`/`udg_type`; `bedtools_coverage` writes its genome file
    under per-sample scratch (no shared `genome.txt`) and honors
    `anno_file_is_unsorted`; `endor_spy` runs `endorS.py` from `PATH` and
    publishes the real `{sample}_endogenous_dna_mqc.json`; `nuclear_contamination`
    runs upstream `samtools index` + `angsd -r ${contamination_chrom_name}:5000000-154900000
    -doCounts 1 -iCounts 1` + `contamination -a ... -h assets/angsd_resources/HapMapChrX.gz`
    in per-sample scratch, and `print_nuclear_contamination` runs the bundled
    upstream `scripts/print_x_contamination.py` cohort step; `sexdeterrmine`
    runs upstream `samtools depth -aa -q30 -Q30 [-b bed] -f bamlist.txt |
    sexdeterrmine -f bamlist.txt` with per-library `*_<strandedness>strand.bam`
    staging; `hostremoval_input_fastq` passes upstream `-merged` on the
    collapsed-read path; `kraken` unpacks `.tar.gz` DBs and creates its
    normalization symlink inside per-sample scratch (no shared `.k2d`
    extraction); `mtnucratio` expects real 0.7 outputs
    `<bam>.mtnucratio` + `<bam>.mtnucratiomtnuc.json`, matches `@SQ` headers
    by substring, and fails closed on missing identifier/tool errors/zero
    output; `mapdamage_calculation`/`mapdamage_rescaling` clear stale outputs
    and clean up on failure; `pmdtools`/`pmdtools_masked` honor `udg_type`,
    `pmdtools_platypus`, and `large_ref` (`-c` index). All scratch dirs are
    removed by EXIT traps and stale outputs are cleared on failure.
  - Genotyping branch paths and wiring fixed and executed with stubs:
    `vcf2genome` copies/decompresses the VCF in `results/consensus_sequence/`
    (shared UG VCF untouched), `multivcfanalyzer` decompresses copies in its
    own workdir before running, and `genotyping_angsd` writes the declared
    `results/genotyping/{sample}.angsd.arg` + `{sample}.angsd.glf.gz` using a
    per-sample filelist in a trap-cleaned `mktemp -d` scratch (no undeclared
    filelist in `results/`); `angsd_glformat` accepts upstream names
    `binary`/`text` (and numeric `1`/`4`) only, so
    `2` (beagle -> `.beagle.gz`) fails fast with a clear error instead of
    misdeclaring outputs.
    UG + MultiVCFAnalyzer routes through
    `picard_addorreplacereadgroups` → `{sample}_rg.bam` via
    `genotyping_ug_rg`; `genotyping_freebayes` and
    `genotyping_pileupcaller` declare the canonical reference inputs, and
    `genotyping_pileupcaller` filters `{input}` to BAM-only positionals
    (validated with `samtools quickcheck`, unexpected inputs fail closed;
    reference only via `-f`, with 3 declared outputs matching real
    pileupCaller 1.5.2: `.snp`, `.geno`, `.ind`); `genotyping_angsd` keeps
    its per-sample filelist in a `mktemp -d` scratch cleaned by trap (no
    undeclared filelist);
    `multivcfanalyzer` is gated on `gatk_ploidy == 2`; `multivcf_samples`
    defaults to `["S1", "S2"]` (documented override). `single_end=true`
    fails fast on every route (FASTQ, lanemerge, BAM pass-through, BAM
    convert); `large_ref=true` adds `samtools index -c` on the main
    mapped/dedup/filter/trim/rescale/RG paths; `rm -rf` paths are quoted.
  - MultiQC staging now mirrors every upstream multiqc process input
    (including the previously omitted mapping/bt2, flagstat_filtered,
    mapdamage, sexdeterrmine, mutnucratio, endorspy, multivcfanalyzer,
    nuclear_contamination and bcftools_stats directories) and fails closed
    when an active module's per-sample input is missing instead of masking
    copies with `|| true`; inactive branches are absent and the
    upstream-optional `hops/*_Wevid.json` stays optional. `mutnucratio` uses
    upstream's directory spelling.
  - The test stubs now write real gzip streams for pigz/fastp/AdapterRemoval
    parts/bgzip and tests decompress/assert valid gzip content; the
    circulargenerator stub mimics both the elongated FASTA and the marker.
- Metagenomic-chain deviations (`rules/branches.oxoflow` B32-B37, all off by
  default):
  - upstream's run-level validation (main.nf 115-137) becomes rule gates +
    fail-fast shell guards (oxo-flow has no params-validation stage).
  - `kraken_parse`/`kraken_merge` carry the same `when` as `kraken`
    (upstream no-ops them via empty channels).
  - `decomp_kraken` (`.tar.gz` kraken2 DB unpack) is folded into the
    `kraken` shell — no when-expression can test a filename suffix — and
    happens in a per-sample `mktemp -d` scratch directory with an EXIT trap
    (no shared extraction files or globbed `mv *.k2d`).
  - the kraken output prefix is normalized to `{sample}.unmapped.fastq`
    in both filter branches (upstream prefixes by the input basename,
    which differs when the complexity filter is on); the normalization
    symlink lives in the same per-sample scratch directory.
  - MALT `.rma6` outputs are undeclared (per-input names, no fixed
    template; `.sai` precedent); only `malt.log` is declared and
    `maltextract` consumes the rma6s via glob with a DAG edge through
    `malt.log`.
  - upstream's single `--database` param is split into `malt_db` and
    `kraken2_db`.
  - the single `samtools_filter` rule consumes the canonical mapped BAM for
    every mapper and writes an empty `{sample}.unmapped.fastq.gz` placeholder
    in discard mode (engine output-existence contract; never consumed — the
    metagenomic rules are gated on `bam_unmapped_type == 'fastq'`).
  - the kraken metagenomic chain (kraken/kraken_parse/kraken_merge) is
    live-verified on tx-ubuntu 2026-08-27 with a synthetic 2-taxon
    kraken2 DB (build recipe: `kraken2-build --add-to-library` with
    `kraken:taxid|N|` sequence headers — a manual `seqid2taxid.map`
    alone builds an EMPTY table, and the map must be sorted);
    `bam_unmapped_type=fastq` + `run_bam_filtering` + 
    `run_metagenomic_screening` + `metagenomic_tool=kraken`, 18
    succeeded / 0 failed. The MALT half (malt/maltextract) is also
    live-verified on bioinfo-wsx 2026-09-08 (nfcore/eager:2.5.3,
    MALT 0.6.1 + MaltExtract 1.7 + AMPS): MALT DB built with
    `malt-build -i genome_acc.fa -o malt-db2 -s1 -t 4 -mh 100 -v` and an
    accession→taxid map pointing the two synthetic contigs at 9606;
    `--memoryMode map` is required (--memoryMode load OOMs even on the
    600 Mb test index); the engine-verbatim full run reaches malt ✓
    (17.9s, `-mq 100`), and the chain-v6 evidence run (percent
    min-support 0.01, MaltExtract autos-off) passed all 3 AMPS damage
    gates (dr4 = 1.0, ancient dr4 = 1.0, mapDam = 1.0) and rendered the
    overview heatmap (`heatmap_overview_Wevid.pdf`/`.tsv`/`.json`).
    Two fixture lessons from the verification: (1) a poly-A reference
    contig makes every read maximally ambiguous — MALT drops them all
    below the 0.01 min-support; build fixtures from unique windows of a
    random-sequence contig; (2) MaltExtract's dr4 rise-penalty leaves the
    trg1 target set empty for damage-free reads — the fixture needs light
    5'-C>T damage or AMPS halts with `image(): increasing 'x' and 'y'
    values expected`.
- Upstream's startup parameter validation (e.g. the pileupCaller
  bed/snp exit-1 check, main.nf lines 74-78) has no oxo-flow
  equivalent: the checks live as fail-fast guards at the top of the
  affected rule shells (`genotyping_pileupcaller`,
  `genotyping_pileupcaller_single`), so an invalid invocation fails when the
  rule runs rather than at workflow start.
- Upstream `errorStrategy retry` (signals 143/137/104/134/139/140, max 3)
  and the exit-1 retry on dedup/markduplicates/damageprofiler/qualimap are
  not ported (oxo-flow has no signal-based retry); `preseq`'s
  `errorStrategy 'ignore'` is likewise not ported.
- The `preserve5p` / `mergedonly` / `skip_trim` AR branches are wired in `adapter_removal`; `skip_collapse` is not ported and fails fast.
- `run_pmdtools`, `run_trim_bam`, `run_post_ar_trimming`,
  `run_mapdamage_rescaling`, `run_bedtools_coverage`, `run_vcf2genome`,
  `run_multivcfanalyzer`, `run_sexdeterrmine`, `run_mtnucratio`,
  `run_nuclear_contamination`, `run_endorSpy`, `run_convertinputbam`,
  `run_hostremoval` and the non-default mapper/dedupper/damage-tool/
  genotyping-tool choices are all ported as the gated branch rules above
  (the port's keys are `run_endor_spy`, `bam_input` and
  `hostremoval_input_fastq` where the upstream names `run_endorSpy`,
  `run_convertinputbam` and `hostremoval_input_fastq` differ);
  `run_bam_filtering` (incl. the metagenomic screening chain under
  `run_metagenomic_screening` with `metagenomic_tool` = `kraken`/`malt`) IS
  ported. Default values are kept in `[config]` where a config key exists.
  Upstream's `bam` param (`run_convertinputbam` switching its behaviour) is
  ported as `bam_input` + `input_bam` + `run_convertinputbam`: `bam_input=true`
  alone runs the `indexinputbam` pass-through (BAM is the mapping output);
  adding `run_convertinputbam=true` routes through the `convert_bam` bam2fq
  extraction instead — see both rows above.

## Test

```bash
bash test/run.sh
```

`test/run.sh` runs `validate`, `lint` (warnings acceptable, errors not),
dry-run checks for default, gated modes, BAM input/convert and stale-file
precedence, a debug check that no literal `{wildcards}` leak into expanded
commands, and `test/test_branches.py --engine "$OXO"` plus
`test/test_audit_g3.py --engine "$OXO"` and
`test/test_audit_2026_12_21.py --engine "$OXO"`.

`test/test_branches.py` performs static checks (strict shells, config-key
wiring, env pins, config guards, upstream defaults parity), a 44-case engine
dry-run plan matrix (every gated branch/config combination must be reachable
with no `unreachable` rules), and executed runs against the real oxo-flow
engine in a temporary workdir with deterministic boundary stubs
(`test/stub_tools.py`) — 1201 assertions covering all four mappers with and
without AdapterRemoval (collapsed/paired mapping_reads contracts), the 2x2
skip matrix, the full AdapterRemoval flag matrix (8 combinations), stale-file
precedence and mode toggles, BAM pass-through/convert, lanemerge, fastp,
dedup/preseq modes, pileupCaller method/transitions, filters, post-AR
collapsed/paired wiring into mapping and FastQC, unzip reference, genotyping
branch paths (`genotyping_ug`/`genotyping_ug_rg`/`hc`/`freebayes`/`angsd`,
`vcf2genome`, `multivcfanalyzer`, `bcftools_stats`, RG replacement),
per-sample ANGSD filelists, declared `.arg` + `.glf.gz` outputs and multi-sample parallel execution,
reference-dependency tests under BAM pass-through, pileupcaller BAM-only
positional contract + 3-file real output contract + stub-level
negative/positive mpileup argument checks, quickcheck fail-closed
failure injection and quickcheck stub contracts,
large_ref indexing, single_end guards on every route (including lanemerge),
failure injection, rerun recovery and numeric/content/gzip validation
checks. The stub pigz/fastp/bgzip and AdapterRemoval parts write real gzip
streams and tests assert valid gzip content; circulargenerator's stub
mirrors the real 1.93.5 missing-target behavior (exit 0 + unmodified FASTA
+ empty marker) and substring matching (`chr1` matches `chr10`; multi-match
elongates/lists all matches in order), realignsamfile's stub derives
`<ref>_<ext>_elongated` from `-r` and fails when absent, and the samtools
mpileup stub rejects reference.fa/.fai positionals, so contract regressions
are caught. Multi-sample `-j 2` tests cover circularmapper scratch
isolation and ANGSD per-sample scratch filelists.
`test/test_audit_g3.py` adds 203 executed regression assertions for the G3
audit fixes (202 in CI when pandas is absent and `kraken_merge` is skipped):
absolute `raw_reads_dir`/`fasta`/`input_bam`/`pileupcaller`/`anno_file`/
`kraken`/`malt`/pmdtools paths (no `$ROOT//abs` corruption), mtnucratio real
0.7 `.mtnucratio` + `.mtnucratiomtnuc.json` outputs/substring header/real
JSON fields and missing-MT/tool-failure/zero-output fail-closed behavior,
upstream nuclear contamination (`samtools index` + `angsd` counts +
`contamination` + bundled HapMapChrX.gz + bundled `print_x_contamination.py`),
per-sample scratch isolation/cleanup for bam_trim/bedtools/contamination/
endor_spy/kraken (including a tar.gz kraken DB and parallel `-j 2` samples),
upstream sexdeterrmine (`samtools depth | sexdeterrmine`, singled/doubled
naming, bedfile, failure cleanup), upstream default flags (mapDamage, PMDTools,
bowtie2, hostremoval `-merged`, post-AR, FreeBayes/HC/ANGSD/VCF2Genome/
MultiVCFAnalyzer/BCFtools), all bowtie2 preset/alignmode variants and
N/L/trim/maxins options, circularfilter, `udg_type` half/full (including
bam_trim skip for full and clip selection), softclip, unsorted BED,
write_allele_frequencies, mapdamage downsample/rescale lengths/stale cleanup,
PMTools platypus/large_ref `-c`, ANGSD createfasta/fastamethod, MALT chain
execution, and `kraken_merge` output when pandas is available.
`test/test_audit_2026_12_21.py` adds 158 executed checks for the 2026-12-21
audit: double/single genotyping plan isolation, `--singleStrandMode` plus
transition suppression and single output naming across all transitions
modes, eigenstrat single numeric JSON, stale cross-mode cleanup and failure
injection; MultiQC staged-set/content assertions for every gated branch via
targeted engine runs (`target multiqc`), plus direct executed shell tests
proving missing active-module inputs fail closed (no `|| true` masking) while
inactive branches and upstream-optional hops stay optional.
The stubs assert command-line contracts and write deterministic marker
outputs; they do not implement the algorithms. Real-tool evidence is
recorded under **Live verification** below.

## Live verification

Historical container smoke (tx-ubuntu, oxo-flow 0.14.1, eager docker image
2.5.3) ran 14 branch smoke steps on the mini fixture. E2/E3 (bwamem/bowtie2)
were rule-level smoke runs before the downstream-BAM contract was unified;
the full graph for those branches is now covered by the executed stub suite
and the targeted real-environment re-verification below.

**Re-verification (2026-12-18, bench host `csu-bioinfo`, engine
`oxo-flow 0.36.1+b6702d36`, prebuilt conda env from `envs/eager.yaml`, tiny
fixtures; no env installs):**

| Case | Evidence |
|---|---|
| default chain (`multiqc` target = full 16-rule default plan) | 16/16 rules succeeded with real tools: `input_reads_raw`, `make_fasta_index`, `fastqc`, `pre_ar_reads_input`, `make_bwa_index`, `make_seq_dict`, `adapter_removal`, `mapping_reads_ar`, `bwa_aln`, `fastqc_after_clipping`, `markduplicates`, `preseq`, `samtools_flagstat`, `damageprofiler`, `qualimap`, `multiqc` |
| `mapper=bwamem` (`samtools_flagstat` target) | 8/8 succeeded with real `bwa mem` consuming `mapping_reads` and writing canonical `results/mapping/bwa/S1_PE.mapped.bam` |
| `mapper=bowtie2` (`samtools_flagstat` target) | 8/8 succeeded including `make_bt2_index`, `mapping_reads` and RG-tagged `bowtie2` |
| `mapper=circularmapper` (`circulartarget=chr1`, `circularextension=100`, `samtools_flagstat` target) | 8/8 succeeded with real `circulargenerator`/`bwa`/`realignsamfile`: elongated FASTA `reference_100.fa` (2,705 B), unmodified `reference.fa` copy (2,604 B) + 5-byte marker `reference.fa_100_elongated` (`chr1`) preserved together; BAM header `@SQ SN:chr1 LN:1800` (shortened from elongated 1900, proving RealignSAMFile consumed the marker; no IOException in log); mapped BAM ~73.3 KB (73,244 B / 73,362 B across runs); flagstat 3,585/3,635 mapped (98.62%). Current upstream default extension is 500; the rule is extension-parametric |
| `mapper=circularmapper` default `MT` (`circulargenerator` target) | **exit 1** on the fixture (no `MT` contig) with explicit "did not elongate target 'MT' (empty/missing changed-sequence marker ...)" error; real tool writes unmodified FASTA+0-byte marker, now caught |
| real circulargenerator 1.93.5 substring/multi-match probe | 300-bp `>chr10 synthetic` reference with `-s chr1`: exit 0, marker `chr10` (6 B), elongated FASTA changed (423 B); 3-record `chr10`/`chr1`/`chr11` reference with `-s chr1`: exit 0, marker lines `chr10`, `chr1`, `chr11` (17 B), all three sequences elongated 300 → 400 bp. Confirms `String.contains` substring semantics and all-match elongation |
| `run_genotyping=true genotyping_tool=angsd` (`genotyping_angsd_cohort_S1` target) | 9/9 succeeded with real ANGSD 0.935, writing both declared outputs `S1.angsd.arg` (6,506 B) and `S1.angsd.glf.gz` (23,461 B); direct probes: `-doGlF 1` wrote `.glf.gz`, `-doGlF 4` wrote `.glf.gz`, while `-doGlF 2` + `-doMajorMinor 1 -doMaf 1` wrote `.beagle.gz` (and `-doGlF 2` without major/minor wrote no GLF) — hence the `1`/`4` guard |
| `run_genotyping=true genotyping_tool=pileupcaller` (`genotyping_pileupcaller` target) | 9/9 succeeded with real samtools 1.12 + pileupCaller 1.5.2 on a synthetic BED/SNP fixture: real `samtools mpileup` logged `[mpileup] 1 samples in 1 input files` (only the BAM positional; reference passed via `-f`), real pileupCaller logged `S1 1 1 8.0 8.0 8.0` and wrote the 3 declared outputs `pileupcaller.double.snp` (20 B), `.geno` (2 B), `.ind` (13 B). Direct contract probe: BAM-only positional exit 0 (50 lines); reference.fa/.fai as positionals exit 1 (`reference.fa.fai: Exec format error`) |
| `run_post_ar_trimming=true` (`samtools_flagstat` target) | 9/9 succeeded: real fastp post-AR trim → `mapping_reads_postar` → `bwa_aln` → flagstat |
| `skip_adapterremoval=true` (`samtools_flagstat` target) | 7/7 succeeded via `mapping_reads_prear` + paired `bwa_aln` branch |
| `skip_deduplication=true` (`damageprofiler` target) | 9/9 succeeded via `mapping_reads_ar` + `dedup_passthrough` + downstream damageprofiler |
| `adapter_removal` stage alone | 3/3 succeeded with real AdapterRemoval (4.0s) |
| `test/run.sh` + `test/test_branches.py` | Historical run on engine 0.36.1+b6702d36: 823 executed/stub assertions, 0 failed; 44 plan-matrix cases. Current branch (2026-12-21): 1208 branch assertions + 203 G3 audit assertions + 158 2026-12-21 audit assertions (single-stranded genotyping twins, MultiQC per-branch staging and fail-closed shell checks) PASS on oxo-flow 0.38.0 with deterministic stubs (CI reports 202 G3 audit assertions when pandas is absent and `kraken_merge` is skipped) |
| `validate` / `lint` | 77 rules, 0 errors (lint warnings only: intentional mutually exclusive shared-output writers) |

Historical container-based run table (kept for provenance):

All 14 branch smoke steps live-passed on the mini fixture:

| Step | Branch | Status |
|---|---|---|
| E1 | default path (regression) | ✅ |
| E2 | mapper = bwamem | ✅ (rule-level smoke; full graph re-verified above) |
| E3 | mapper = bowtie2 | ✅ (rule-level smoke; full graph re-verified above) |
| E4 | run_bam_filtering | ✅ |
| E5 | run_endor_spy | ✅ |
| E6 | run_post_ar_trimming | ✅ |
| E7 | damage_calculation_tool = mapdamage | ✅ |
| E8 | run_mapdamage_rescaling | ✅ |
| E9 | run_trim_bam | ✅ |
| E10 | run_pmdtools | ✅ |
| E11 | genotyping = freebayes | ✅ |
| E12 | genotyping = hc | ✅ |
| E13 | run_bcftools_stats | ✅ |
| E14 | run_mtnucratio | ⚠ historical mini fixture fallback removed: the old empty-output "success" was a fake green; the branch now exits nonzero when the reference has no `MT` contig. Use a reference with `MT` (or `mtnucratio_header`) to run it |

The metagenomic chain status after the MALT live verification (2026-09-08,
bioinfo-wsx): E15's kraken half was live-verified on tx-ubuntu 2026-08-27;
E16 (malt + maltextract) is live-verified too — see the deviation notes
above for the DB recipe, the `--memoryMode map` requirement, and the two
fixture lessons (unique-window reads + light C>T damage).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. This workflow is a port
of [nf-core/eager](https://github.com/nf-core/eager) (MIT); upstream
attribution in [NOTICE.md](NOTICE.md), upstream license text in
[LICENSE.upstream](LICENSE.upstream).
