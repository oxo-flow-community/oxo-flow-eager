# oxo-flow-eager — Ancient DNA (aDNA): QC, mapping, damage estimation and genotyping

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-eager-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Official port of [`nf-core/eager`](https://github.com/nf-core/eager) @ `2.5.3` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-eager/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-eager/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

This workflow turns a directory of paired-end ancient DNA (aDNA) sequencing
reads into a complete, publication-ready analysis: FastQC raw QC, an optional
fastp poly-G complexity filter, AdapterRemoval adapter clipping and read
merging, BWA aln mapping with ancient-DNA parameters, picard MarkDuplicates
(or DeDup) deduplication, preseq library-complexity curves, DamageProfiler
damage-pattern estimation, Qualimap BAM QC, optional pileupCaller genotyping
with eigenstrat SNP coverage, Endogenous DNA estimation (endorSpy), and a
final MultiQC report. The default processing path uses the same top-level
package pins as the upstream `environment.yml` in one conda environment
(`envs/eager.yaml`; a direct-pin spec, not a full transitive lock) and runs the
same tool versions and commands as the upstream pipeline, so `results/` is
reproducible from the same input with the same channels/solver. The upstream
analysis helpers (`endorS.py`, `extract_map_reads.py`, and the other bundled
scripts) live verbatim in `scripts/`, so no branch requires an external helper
on `PATH`; no rule hardcodes a container path (see **Tools** below).

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.12.0** for the default single-pair
path. The gated multi-lane mode (`run_lanemerge=true`) additionally requires
**oxo-flow >= 0.16.0** (`input_groups` support); with the gate off the default
path is unchanged. Validated and CI-pinned on **oxo-flow v0.38.0**; release
binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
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
  when `run_post_ar_trimming=true`) output keeps the upstream base-derived
  AdapterRemoval/post-AR names and is staged into the canonical mapping-read
  pair `results/mapping_reads/{sample}_R{1,2}.fastq.gz` (`R2` is an empty
  placeholder for collapsed single-end mapping); mappers consume that pair
  and branch on `skip_adapterremoval` to choose collapsed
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
  **oxo-flow >= 0.16.0** with `input_groups` support; with the gate off the
  default single-pair path is byte-identical.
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
- **Tools / environments** — the default processing path runs in a **single
  pinned conda environment** defined by `envs/eager.yaml` (the nf-core/eager
  2.5.3 package pins from the upstream `environment.yml`). **Conda or mamba
  is required; no container runtime is needed.** `oxo-flow run` creates the
  content-addressed environment (`eager-<hash8>`) from the spec on first use
  and reuses it; `oxo-flow env list main.oxoflow` / `oxo-flow env check
  main.oxoflow` inspect and verify the backend/spec (`env check` does not
  build). For pre-staged/offline hosts create it ahead of time with
  `conda env create -n eager-<sha256(envs/eager.yaml)[:8]> -f envs/eager.yaml`.
  `validate`, `lint` and `dry-run` need no environment — only a real run
  does. The spec's `name:` is `eager` because oxo-flow derives the env name
  from it and allows only `[A-Za-z0-9_-]`.
  **Conda-backend scope:** all rules resolve tools from `PATH` (no
  container-absolute paths). The default path is fully provided by
  `envs/eager.yaml`; optional branches use upstream env tools (`angsd`,
  `contamination`, `samtools`, `sexdeterrmine`) plus the bundled upstream
  helpers kept verbatim from nf-core/eager 2.5.3: `scripts/endorS.py`,
  `scripts/extract_map_reads.py` (requires the pinned `pysam`/`xopen` from
  `envs/eager.yaml`), `scripts/filter_bam_fragment_length.py` (requires the
  pinned `pysam`; used when `bam_filter_minreadlength > 0`),
  `scripts/print_x_contamination.py`,
  `scripts/parse_snp_cov.py`, `scripts/kraken_parse.py`,
  `scripts/merge_kraken_res.py`, and `assets/angsd_resources/HapMapChrX.gz`.
  No rule resolves a helper from the external `PATH`; a missing bundled
  helper fails fast with a clear error. `endor_spy`, `nuclear_contamination`,
  and `sexdeterrmine` execute in per-sample scratch directories and validate
  their outputs. `envs/eager.yaml` lists the upstream top-level package pins
  (no full transitive lock); sub-dependencies are resolved by conda/mamba.

## Usage

```bash
# 1. Install oxo-flow (see Installation).
# 2. Preview the plan on the shipped fixtures (test/fixtures/raw +
#    test/fixtures/reference; fixture cohort S1,S2):
oxo-flow dry-run main.oxoflow
# 3. Run on the fixtures:
oxo-flow run main.oxoflow -j 2
# 4. Run your own data (see "Run on your own data" below):
oxo-flow dry-run main.oxoflow --samples @cohort.tsv \
    raw_reads_dir=/data/reads fasta=/data/ref/genome.fa
oxo-flow run main.oxoflow -j 8 --samples @cohort.tsv \
    raw_reads_dir=/data/reads fasta=/data/ref/genome.fa
# 5. Run a subset (e.g. just the final MultiQC report):
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

### Run on your own data

**Directory input (default).** Put each sample's paired FASTQ files at
`<raw_reads_dir>/<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz`; the sample
id is the text before `_R1`/`_R2`. Only paired-end reads are supported
(`single_end=true` fails fast). The fixture defaults point `raw_reads_dir` at
`test/fixtures/raw` and `fasta` at `test/fixtures/reference/genome.fa`; the
shipped fixtures produce fixture-level results only.

**Cohort declaration.** The sample list comes from
`[workflow] sample_groups_file = "test/fixtures/groups.tsv"` (a TSV with
`name` and comma-separated `samples`):

```tsv
name	samples
cohort	S1,S2
```

Select your own samples per run with `--samples @cohort.tsv` (same format,
replaces the declared sample set) or filter the default cohort with
`--samples S1,S2` / `--samples first:2`. For a permanent setup, edit
`[workflow] sample_groups_file` (or the file it points to) in
`main.oxoflow`. `multivcf_samples` (default `["S1", "S2"]`) selects the
cohort consumed by MultiVCFAnalyzer/genotyping — edit
`[config] multivcf_samples = ["S1", "S2"]` in `main.oxoflow` for another
cohort.

**References.** Point `fasta=/path/genome.fa` at your reference; the
workflow builds its `.fai`, `.dict` and BWA index (plus the Bowtie2 index
when `mapper=bowtie2`). For a gzip-compressed FASTA set
`unzip_reference=true`; the decompressed canonical reference is written to
`results/reference_genome/fasta_index/reference.fa`.

**Multi-lane input.** With `run_lanemerge=true` name the pairs
`<raw_reads_dir>/<sample>_L<lane>_R1.fastq.gz` / `_R2.fastq.gz`; all selected
samples must be lane-tagged. This gated mode requires oxo-flow >= 0.16.0
(`input_groups`).

**BAM input.** Set `bam_input=true input_bam=/path/sample.bam` to use an
already-mapped BAM (pass-through into the downstream BAM chain; FASTQ
preprocessing is skipped), or add `run_convertinputbam=true` to convert the
BAM into a paired FASTQ pair first. Sample ids still come from the cohort
declaration.

**Genotyping.** Enable `run_genotyping=true` with
`genotyping_tool=pileupcaller` plus `pileupcaller_snpfile=...` and
`pileupcaller_bedfile=...` (the rule fails fast without them), or another
supported tool (`ug`, `hc`, `freebayes`, `angsd`). `genotyping_source`
selects the genotyping BAM with upstream semantics: `raw` and `trimmed` use
the bamutils channel (the deduplicated BAM by default, or the trimmed BAM when
`run_trim_bam=true` and `udg_type` is `none`/`half`; `trimmed` also requires
`run_trim_bam=true`), `pmd` uses the pmdtools BAM (`run_pmdtools=true`), and
`rescaled` uses the mapDamage-rescaled BAM (`run_mapdamage_rescaling=true`).
Invalid combinations fail fast with a clear message.

Copy-paste example for a two-sample directory cohort with local references:

```bash
printf 'name\tsamples\ncohort\tS1,S2\n' > cohort.tsv
oxo-flow dry-run main.oxoflow --samples @cohort.tsv \
    raw_reads_dir=/data/reads fasta=/data/ref/genome.fa
oxo-flow run main.oxoflow -j 8 --samples @cohort.tsv \
    raw_reads_dir=/data/reads fasta=/data/ref/genome.fa
```

Flags (`--samples`, `-j`, `-t`) come before `KEY=VALUE` overrides. See
`Configuration` below for the full key list.

## Outputs and QC

Representative deliverables under `results/` in the engine workdir (`out_dir`
is accepted for upstream compatibility but is a no-op; outputs cannot be
relocated with it):

- `reference_genome/` — canonical `fasta_index/reference.fa` (+ `.fai`),
  `fasta_index/reference.dict` and `seq_dict/reference.dict`, `bwa_index/`,
  `bt2_index/` (Bowtie2), and `circularmapper_index/` (circularmapper).
- `read_input/{sample}_R{1,2}.fastq.gz`, `pre_ar_reads/`, `mapping_reads/` —
  staged canonical inputs. Preprocessing outputs keep upstream base-derived
  names: `FastP/` has `{sample}_R{1,2}.fastq.pG.fq.gz` (poly-G filter) and
  `{sample}_L{lane}_polyg_fastp.json`; `adapterremoval/output/` has
  `{sample}_R1.fastq_L{lane}.pe.combined.fq.gz` / `.pe.settings` when fastp
  is off and `{sample}_R1.fastq.pG.fq_L{lane}.pe.combined.fq.gz` /
  `.pe.settings` when fastp is active; `post_ar_fastq_trimmed/` has
  `{sample}_L{lane}_R{1,2}_postartrimmed.fq.gz`;
  `fastqc/after_clipping/` has the corresponding base-derived
  `*_fastqc.html` and `zips/*_fastqc.zip` (`{sample}_R1.fastq_L{lane}.pe.combined_fastqc`,
  `{sample}_R1.fastq.pG.fq_L{lane}.pe.combined_fastqc`, or
  `{sample}_L{lane}_R1_postartrimmed_fastqc`); `fastqc/input_fastq/` has
  `{sample}_R{1,2}_raw_fastqc.{html,zip}`.
- `mapping/bwa/{sample}_PE.mapped.bam` (+ `.bai`) — canonical mapped BAM for
  every mapper.
- `deduplication/{sample}/{sample}_rmdup.bam` (+ `.bai`) and
  `{sample}_rmdup.metrics` (MarkDuplicates) or `{sample}.hist` /
  `{sample}.dedup.json` (DeDup).
- `samtools/stats/{sample}_flagstat.stats`; `preseq/{sample}_PE.mapped.preseq`;
  `damageprofiler/{sample}_rmdup/` (DamageProfiler tables/plots) or
  `mapdamage/`; `qualimap/{sample}_rmdup_bamqc/qualimapReport.html`.
- `genotyping/` — `pileupcaller.{double,single}.{snp,geno,ind}`,
  `{double,single}_eigenstrat_coverage.txt` (+ `_mqc.json`), GATK/FreeBayes/
  ANGSD VCF/GLF outputs; `multivcfanalyzer/` and `consensus_sequence/` are
  results-root siblings.
- `endorspy/{sample}_endogenous_dna_mqc.json` (always produced, like
  upstream; includes `endogenous_dna_post` when `run_bam_filtering=true`).
- Gated QC branches: `sex_determination/SexDet.txt` +
  `sexdeterrmine.json`, `mtnucratio/`, `nuclear_contamination/`,
  `bedtools/{sample}_rmdup.{breadth,depth}.gz`, `multiqc/` module staging.
- Metagenomics: `metagenomic_complexity_filter/`,
  `metagenomic_classification/{kraken,malt}/`, `maltextract/results/`, and
  `multiqc/` staging.
- `multiqc/multiqc_report.html` (+ `multiqc_data/`, `multiqc_plots/`) —
  aggregated report over all active modules.

**QC checklist before interpreting aDNA results:**

- **Damage:** inspect `damageprofiler/{sample}_rmdup/5pCtoT_freq.txt` /
  `3pGtoA_freq.txt` (or mapDamage output) — terminal deamination patterns
  should match the expected ancient-DNA signal for the library/UDG treatment.
- **Mapping and duplicates:** `samtools_flagstat` mapped fraction,
  Qualimap report, MarkDuplicates rate; very low mapping or extreme duplicate
  rates flag contamination/low complexity.
- **Library complexity:** `preseq` curve (`{sample}_PE.mapped.preseq`).
- **Endogenous DNA / contamination / sex:** `endorspy/` outputs (pre/post
  filtering percentages), plus `nuclear_contamination/` and
  `sex_determination/` when enabled.
- **MultiQC:** review all active modules together; fixture runs are tiny
  synthetic data and should not be used to judge real library quality.

## Configuration

All 181 `[config]` keys are listed below with defaults and units/allowed
values. Scientific defaults are aligned to upstream nf-core/eager 2.5.3
`nextflow.config`; the remaining 37 upstream `nextflow.config` keys are listed
in **Unported upstream parameters** below (passing one is not silently
applied: oxo-flow warns that the override is not a declared `[config]` key).
Deliberate deviations are fixture/input-model values
(`fasta`, `raw_reads_dir`, `run_lanemerge` explicit gate,
`multivcf_samples` fixture cohort, BAM input keys, split `kraken2_db`/`malt_db`,
`bcftools_stats_source="auto"`, `sexdeterrmine_bedfile=""`). Key notes:
`colour_chemistry=2` is required to actually run fastp poly-G when
`complexity_filter_poly_g=true`; `skip_collapse=true` and `single_end=true`
fail fast (not ported); `genotyping_source` supports `raw`, `trimmed`, `pmd`,
and `rescaled` with upstream routing/guards (see the Genotyping section);
`endorSpy` runs unconditionally like upstream (no config key);
`save_reference` is a no-op (references are always kept); `out_dir` is
accepted as a no-op (all outputs are written under `results/` in the engine
workdir); `run_maltextract` requires `metagenomic_tool="malt"` and the
taxon/NCBI files; `run_mtnucratio` requires a reference with the `MT` contig
(or `mtnucratio_header`).

#### Input, libraries and step skips

| key | default | notes / units |
|---|---|---|
| `fasta` | "test/fixtures/reference/genome.fa" | path; reference FASTA (plain, or `.gz` with `unzip_reference=true`) |
| `raw_reads_dir` | "test/fixtures/raw" | directory; `<sample>_R1.fastq.gz` / `_R2.fastq.gz` (or `_L<lane>_R{1,2}` with `run_lanemerge=true`) |
| `bam` | false | bool; upstream `bam` alias is NOT supported — fail-fast guard in input-start rules; use `bam_input=true` with `input_bam=<path>` |
| `input` | (empty) | path; upstream `input` TSV/single-file alias is NOT supported — fail-fast guard; use `raw_reads_dir` (FASTQ) or `bam_input` + `input_bam` (BAM) |
| `single_end` | false | bool; only `false` supported (true fails fast; PE-only port) |
| `seqtype` | "PE" | `PE`; PE-only port |
| `lane` | 0 | int; directory-input lane id (0) |
| `run_lanemerge` | false | bool; gate for multi-lane merge; requires oxo-flow >= 0.16.0 (`input_groups`); all samples must be lane-tagged |
| `udg_type` | "none" | library UDG treatment: `none` (default; PMDTools `--UDGminus`) \| `half` \| `full` (upstream enum; other values fail fast in `bam_trim`/`pmdtools`) |
| `colour_chemistry` | 4 | int; 2 = 2-colour (enables fastp poly-G when `complexity_filter_poly_g=true`), 4 = 4-colour (no fastp) |
| `out_dir` | "results" | directory; accepted no-op (not ported) — outputs are always written under `results/` in the engine workdir |
| `skip_fastqc` | false | bool |
| `skip_adapterremoval` | false | bool |
| `skip_preseq` | false | bool |
| `skip_deduplication` | false | bool |
| `skip_damage_calculation` | false | bool |
| `skip_qualimap` | false | bool |
| `snpcapture_bed` | (empty) | path; optional 3/6-column SNP-capture BED passed to Qualimap bamqc as `-gff` for on-target metrics (Qualimap results only, not MultiQC); empty omits `-gff`; missing/empty path fails fast |
| `complexity_filter_poly_g` | false | bool; enable fastp poly-G filter (requires `colour_chemistry=2`) |
| `complexity_filter_poly_g_min` | 10 | int; minimum poly-G length (bp) |
| `clip_forward_adaptor` | "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC" | AdapterRemoval forward adapter sequence (5'->3') |
| `clip_reverse_adaptor` | "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA" | AdapterRemoval reverse adapter sequence (5'->3') |
| `clip_adapters_list` | (empty) | path; AdapterRemoval adapter-list file (forward/reverse columns) overriding `clip_forward_adaptor`/`clip_reverse_adaptor` via `--adapter-list` in trim branches; not passed when `skip_trim=true` like upstream (the configured path is still validated fail-closed whenever non-empty); missing/empty path fails fast |
| `clip_readlength` | 30 | int; minimum read length after clipping (bp) |
| `clip_min_read_quality` | 20 | int; minimum base quality for clipping |
| `skip_collapse` | false | bool; only false supported (true fails fast) |
| `skip_trim` | false | bool; AdapterRemoval skip-trim branch |
| `preserve5p` | false | bool; AdapterRemoval preserve-5p branch |
| `mergedonly` | false | bool; AdapterRemoval merged-only branch |
| `qualitymax` | 41 | int; maximum base quality score |

#### Mapping

| key | default | notes / units |
|---|---|---|
| `mapper` | "bwaaln" | `bwaaln` (default), `bwamem`, `bowtie2`, `circularmapper` |
| `bwaalnn` | 0.01 | float; BWA aln `-n` mismatch fraction |
| `bwaalnk` | 2 | int; BWA aln `-k` maximum edit distance allowed in a seed |
| `bwaalnl` | 1024 | int; BWA aln `-l` seed length |
| `bwaalno` | 2 | int; BWA aln `-o` gap-open penalty |
| `large_ref` | false | bool; CSI index (`samtools index -c`) for large references |
| `save_reference` | false | bool; no-op (references always kept under `results/reference_genome/`) |
| `bt2_alignmode` | "local" | `local` \| `end-to-end` |
| `bt2_sensitivity` | "sensitive" | bowtie2 preset: `no-preset` \| `very-fast` \| `fast` \| `sensitive` (default) \| `very-sensitive` |
| `bt2n` | 0 | int; bowtie2 -N mismatches in seed |
| `bt2l` | 0 | int; bowtie2 seed length |
| `bt2_trim5` | 0 | int; bases trimmed from 5' end (bp) |
| `bt2_trim3` | 0 | int; bases trimmed from 3' end (bp) |
| `bt2_maxins` | 500 | int; maximum insert size (bp) |
| `circularextension` | 500 | int; circularmapper extension length (bp) |
| `circulartarget` | "MT" | string; contig name to circularize (e.g. `MT`, `chr1`) |
| `circularfilter` | false | bool; enable circularfilter |

#### Deduplication, complexity and damage

| key | default | notes / units |
|---|---|---|
| `dedupper` | "markduplicates" | `markduplicates` (default) \| `dedup` |
| `dedup_all_merged` | false | bool; pass `-m` to DeDup |
| `preseq_step_size` | 1000 | int; preseq step size |
| `preseq_mode` | "c_curve" | `c_curve` (default) \| `lc_extrap` |
| `preseq_bootstrap` | 100 | int; lc_extrap bootstrap iterations |
| `preseq_maxextrap` | 10000000000 | int; lc_extrap maximum extrapolation |
| `preseq_cval` | 0.95 | float; lc_extrap confidence level |
| `preseq_terms` | 100 | int; lc_extrap number of terms |
| `damage_calculation_tool` | "damageprofiler" | `damageprofiler` (default) \| `mapdamage` |
| `damageprofiler_length` | 100 | int; read length considered (bp) |
| `damageprofiler_threshold` | 15 | int; damage threshold |
| `damageprofiler_yaxis` | 0.30 | float; y-axis maximum |

#### Genotyping (pileupCaller, GATK, FreeBayes, ANGSD, VCF2Genome, MultiVCFAnalyzer)

| key | default | notes / units |
|---|---|---|
| `min_adap_overlap` | 1 | int; minimum adapter overlap (bp) |
| `run_genotyping` | false | bool; enable genotyping branch |
| `genotyping_tool` | (empty) | empty (off) or `pileupcaller`, `ug`, `hc`, `freebayes`, `angsd` |
| `genotyping_source` | "raw" | `raw` (bamutils channel: deduplicated BAM, or trimmed BAM when run_trim_bam=true and udg_type is none/half, matching upstream main.nf 2373-2382) \| `trimmed` (same bamutils channel; requires run_trim_bam=true) \| `pmd` (pmdtools BAM; requires run_pmdtools=true) \| `rescaled` (mapDamage rescaling BAM; requires run_mapdamage_rescaling=true) |
| `pileupcaller_method` | "randomHaploid" | `randomHaploid` \| `randomDiploid` \| `majorityCall` |
| `pileupcaller_transitions_mode` | "AllSites" | `AllSites` \| `SkipTransitions` \| `TransitionsMissing` |
| `pileupcaller_min_map_quality` | 30 | int; minimum mapping quality |
| `pileupcaller_min_base_quality` | 30 | int; minimum base quality |
| `pileupcaller_snpfile` | (empty) | path; required with pileupCaller |
| `pileupcaller_bedfile` | (empty) | path; required with pileupCaller |
| `gatk_call_conf` | 30 | float; GATK call confidence threshold |
| `gatk_ploidy` | 2 | int; ploidy |
| `gatk_downsample` | 250 | int; GATK downsampling target |
| `gatk_ug_genotype_model` | "SNP" | GATK UnifiedGenotyper `-glm` model: `SNP` (default) \| `INDEL` \| `BOTH` \| `GENERALPLOIDYSNP` \| `GENERALPLOIDYINDEL` |
| `gatk_ug_out_mode` | "EMIT_VARIANTS_ONLY" | GATK UnifiedGenotyper output mode: `EMIT_VARIANTS_ONLY` (default) \| `EMIT_ALL_SITES` \| `EMIT_ALL_CONFIDENT_SITES` |
| `gatk_ug_defaultbasequalities` | (empty) | GATK3 default base-qualities override |
| `gatk_dbsnp` | (empty) | path; optional dbSNP VCF passed as `--dbsnp` to GATK3 UnifiedGenotyper and GATK HaplotypeCaller (upstream schema notes gzip is not accepted); empty omits the flag; missing/empty path fails fast |
| `gatk_ug_keep_realign_bam` | false | bool; keep the IndelRealigner BAM and index (`results/genotyping/{sample}.realign.bam` + `.realign.bam.bai`) beside the UG VCF via gated twin rules; default false removes them |
| `gatk_hc_out_mode` | "EMIT_VARIANTS_ONLY" | GATK HaplotypeCaller output mode: `EMIT_VARIANTS_ONLY` (default) \| `EMIT_ALL_ACTIVE_SITES` \| `EMIT_ALL_CONFIDENT_SITES` |
| `gatk_hc_emitrefconf` | "GVCF" | GATK HaplotypeCaller emit-ref-confidence mode: `GVCF` (default) \| `NONE` \| `BP_RESOLUTION` |
| `freebayes_p` | 2 | int; FreeBayes ploidy |
| `freebayes_C` | 1 | int; FreeBayes minimum supporting observations |
| `freebayes_g` | 0 | int; FreeBayes minimum gap size |
| `angsd_glmodel` | "samtools" | ANGSD genotype-likelihood model: `samtools` (default) \| `gatk` \| `soapsnp` \| `syk` (numeric 1-4 also accepted) |
| `angsd_glformat` | "binary" | `binary` (default) \| `text` (writes `.glf.gz`; numeric 1/4 accepted; upstream `beagle`/`binary_three` are not ported and fail fast) |
| `angsd_createfasta` | false | bool; have ANGSD create a FASTA (-doFasta) |
| `angsd_fastamethod` | "random" | ANGSD `-doFasta` base-calling mode: `random` (default) \| `common` |
| `run_bcftools_stats` | true | bool; default true (runs when a compatible genotyping tool is active) |
| `bcftools_stats_source` | "auto" | `auto` or explicit `unifiedgenotyper` \| `haplotypecaller` \| `freebayes` |
| `run_vcf2genome` | false | bool; enable the VCF2Genome consensus branch |
| `vcf2genome_outfile` | (empty) | string; filename suffix for the consensus FASTA; empty keeps `{sample}.fasta{,_refmod,_uncertainty}.gz`, non-empty selects the gated `vcf2genome_named_outfile` twin producing `{sample}_<outfile>.fasta{,_refmod,_uncertainty}.gz`; must match `[A-Za-z0-9._-]+` (single safe filename component), other values fail fast |
| `vcf2genome_header` | (empty) | string; FASTA entry header passed to vcf2genome `-draftname`; empty uses the sample name |
| `vcf2genome_minc` | 5 | int; minimum supporting reads |
| `vcf2genome_minfreq` | 0.8 | float; minimum allele frequency (0-1) |
| `vcf2genome_minq` | 30 | int; minimum base quality |
| `run_multivcfanalyzer` | false | bool; enable MultiVCFAnalyzer (with genotyping_tool=ug, gatk_ploidy=2) |
| `multivcf_samples` | ["S1", "S2"] | list; cohort samples for MultiVCFAnalyzer |
| `additional_vcf_files` | (empty) | path or wildcard pattern (e.g. `'extra/*.vcf.gz'`); extra pre-made VCFs (`.vcf.gz` or `.vcf`) included alongside the UG sample VCFs in MultiVCFAnalyzer; no match, non-file, unsupported suffix or workdir basename collision fails fast |
| `snp_eff_results` | "NA" | path or NA; SnpEff-annotated VCF for MultiVCFAnalyzer |
| `reference_gff_annotations` | "NA" | path or NA |
| `reference_gff_exclude` | "NA" | path or NA |
| `write_allele_frequencies` | false | bool; write allele-frequency output |
| `min_genotype_quality` | 30 | int; minimum genotype quality |
| `min_base_coverage` | 5 | int; minimum base coverage |
| `min_allele_freq_hom` | 0.9 | float; homozygous allele-frequency threshold |
| `min_allele_freq_het` | 0.9 | float; heterozygous allele-frequency threshold |

#### BAM/FASTQ input modes, filtering and trimming

| key | default | notes / units |
|---|---|---|
| `unzip_reference` | false | bool; decompress gzipped reference FASTA |
| `bam_input` | false | bool; use a BAM input instead of FASTQs |
| `input_bam` | (empty) | path; input BAM when `bam_input=true` |
| `run_convertinputbam` | false | bool; with `bam_input=true`, convert BAM to paired FASTQs |
| `hostremoval_input_fastq` | false | bool; enable host-removal helper on raw FASTQs |
| `hostremoval_mode` | "remove" | `strip` \| `replace` \| `remove` (default) (upstream enum; passed to bundled `scripts/extract_map_reads.py -m`) |
| `run_bam_filtering` | false | bool; enable BAM filtering |
| `bam_unmapped_type` | "discard" | `discard` (default) \| `fastq` (metagenomic branches require `fastq`; upstream `keep`/`bam`/`both` are not ported and fail fast) |
| `bam_mapping_quality_threshold` | 0 | int; minimum mapping quality for BAM filtering |
| `bam_filter_minreadlength` | 0 | int >= 0; minimum mapped fragment/read length kept after filtering (0 = off); when > 0 the bundled upstream `scripts/filter_bam_fragment_length.py -a -l N` runs in per-rule scratch for the `discard`/`fastq` branches; negative/non-integer values fail fast |
| `run_bedtools_coverage` | false | bool; enable bedtools coverage |
| `anno_file` | (empty) | path; BED annotation for bedtools coverage |
| `anno_file_is_unsorted` | false | bool; whether the annotation BED needs sorting |
| `run_post_ar_trimming` | false | bool; enable post-AdapterRemoval trimming |
| `post_ar_trim_front` | 7 | int; bases trimmed from 5' end (bp) |
| `post_ar_trim_tail` | 7 | int; bases trimmed from 3' end (bp) |
| `post_ar_trim_front2` | 7 | int; R2 5' trim (bp) |
| `post_ar_trim_tail2` | 7 | int; R2 3' trim (bp) |
| `run_trim_bam` | false | bool; enable bamutil trimming; trimmed BAMs feed Qualimap, Sex.DetERRmine prep, and genotyping when udg_type is none/half (udg_type=full stays untrimmed, like upstream) |
| `bamutils_clip_double_stranded_none_udg_left` | 0 | int; bamutil clip length, double-stranded none-UDG left (bp) |
| `bamutils_clip_double_stranded_none_udg_right` | 0 | int; bamutil clip length, double-stranded none-UDG right (bp) |
| `bamutils_clip_double_stranded_half_udg_left` | 0 | int; bamutil clip length, double-stranded half-UDG left (bp) |
| `bamutils_clip_double_stranded_half_udg_right` | 0 | int; bamutil clip length, double-stranded half-UDG right (bp) |
| `bamutils_clip_single_stranded_none_udg_left` | 0 | int; bamutil clip length, single-stranded none-UDG left (bp) |
| `bamutils_clip_single_stranded_none_udg_right` | 0 | int; bamutil clip length, single-stranded none-UDG right (bp) |
| `bamutils_clip_single_stranded_half_udg_left` | 0 | int; bamutil clip length, single-stranded half-UDG left (bp) |
| `bamutils_clip_single_stranded_half_udg_right` | 0 | int; bamutil clip length, single-stranded half-UDG right (bp) |
| `bamutils_softclip` | false | bool; soft-clip in bamutil |

#### Downstream QC, contamination, damage-rescaling and metagenomics

| key | default | notes / units |
|---|---|---|
| `run_sexdeterrmine` | false | bool; enable sexdeterrmine |
| `sexdeterrmine_bedfile` | (empty) | path; optional BED for sexdeterrmine |
| `run_mtnucratio` | false | bool; enable mt/nuclear ratio |
| `mtnucratio_header` | "MT" | string; MT contig header (e.g. `MT`) |
| `run_nuclear_contamination` | false | bool; enable nuclear contamination estimate |
| `contamination_chrom_name` | "X" | string; chromosome name for contamination (e.g. `X`) |
| `mapdamage_downsample` | 0 | int; 0 = no downsampling; otherwise reads per sample |
| `mapdamage_yaxis` | 0.30 | float; mapDamage y-axis maximum |
| `run_mapdamage_rescaling` | false | bool; enable mapDamage rescaling |
| `rescale_seqlength` | 12 | int; read length used for rescaling (bp) |
| `rescale_length_5p` | 0 | int; 5' trimming before rescaling (bp) |
| `rescale_length_3p` | 0 | int; 3' trimming before rescaling (bp) |
| `run_pmdtools` | false | bool; enable PMDTools |
| `pmdtools_reference_mask` | false | bool; mask reference before PMDTools |
| `pmdtools_mask_bed` | (empty) | path; BED mask for PMDTools |
| `pmdtools_threshold` | 3 | int; PMDTools damage threshold |
| `pmdtools_range` | 10 | int; PMDTools range |
| `pmdtools_max_reads` | 10000 | int; PMDTools maximum reads |
| `pmdtools_platypus` | false | bool; add --platypus to PMDTools |
| `run_metagenomic_screening` | false | bool; enable metagenomic screening (also needs BAM filtering with `fastq` unmapped output) |
| `metagenomic_tool` | (empty) | `malt` \| `kraken` \| empty (off) |
| `kraken2_db` | (empty) | path; Kraken2 DB (`.tar.gz` unpacked in scratch) |
| `malt_db` | (empty) | path; MALT database |
| `metagenomic_complexity_filter` | false | bool; enable bbduk entropy complexity filter on unmapped reads |
| `metagenomic_complexity_entropy` | 0.3 | float; entropy threshold for low-complexity filtering |
| `metagenomic_min_support_reads` | 1 | int; minimum supporting reads |
| `percent_identity` | 85 | float/int; percent identity threshold |
| `malt_mode` | "BlastN" | `BlastN` (default) \| `BlastP` \| `BlastX` (upstream enum) |
| `malt_alignment_mode` | "SemiGlobal" | `Local` \| `SemiGlobal` (default) (upstream enum) |
| `malt_top_percent` | 1 | int; top percent for MALT |
| `malt_min_support_mode` | "percent" | `percent` \| `reads` |
| `malt_min_support_percent` | 0.01 | float; minimum support fraction |
| `malt_max_queries` | 100 | int; maximum queries |
| `malt_memory_mode` | "load" | `load` (default) \| `page` \| `map` |
| `malt_sam_output` | false | bool; request SAM output from MALT |
| `run_maltextract` | false | bool; enable MaltExtract (requires MALT) |
| `maltextract_taxon_list` | (empty) | path; required with MaltExtract |
| `maltextract_ncbifiles` | (empty) | path; required with MaltExtract |
| `maltextract_filter` | "def_anc" | MaltExtract filter preset: `def_anc` (default) \| `default` \| `ancient` \| `scan` \| `crawl` \| `srna` (upstream enum) |
| `maltextract_toppercent` | 0.01 | float; top percent |
| `maltextract_destackingoff` | false | bool; disable destacking in MaltExtract |
| `maltextract_downsamplingoff` | false | bool; disable downsampling in MaltExtract |
| `maltextract_duplicateremovaloff` | false | bool; disable duplicate removal in MaltExtract |
| `maltextract_matches` | false | bool; emit MaltExtract match details |
| `maltextract_megansummary` | false | bool; emit MEGAN summary from MaltExtract |
| `maltextract_percentidentity` | 85.0 | float; percent identity |
| `maltextract_topalignment` | false | bool; emit top-alignment output from MaltExtract |
| `single_stranded` | false | bool; single-stranded library mode (selects single-strand pileupCaller/eigenstrat twins, bam_trim clip set, mapDamage/MALTExtract single-stranded flags; sexdeterrmine scratch symlinks use upstream base-derived `<bam-base>_singlestrand.bam` labels in `SexDet.txt`, e.g. `{sample}_rmdup_singlestrand.bam` — scratch/SexDet.txt naming only, not a declared BAM output suffix) |

## Fidelity

The default path (directory input, paired-end, `mapper=bwaaln`,
`dedupper=markduplicates`) mirrors the 17 nf-core/eager 2.5.3 default-path
processes with the upstream command flags and pinned tool versions in the
single `envs/eager.yaml` environment. Optional non-default branches are
config-gated and off by default:

| branch / key | behaviour |
|---|---|
| `mapper=bwamem` / `bowtie2` / `circularmapper` | alternate mappers write the same canonical mapped BAM; Bowtie2 builds `bt2_index`; circularmapper builds the elongated reference/index (`circulartarget`, `circularextension`) |
| `run_lanemerge=true` | merges per-lane raw pairs before clipping; requires oxo-flow >= 0.16.0; all selected samples must be lane-tagged |
| `bam_input=true` | `input_bam` pass-through into the downstream BAM chain, or with `run_convertinputbam=true` converts BAM to paired FASTQs |
| `complexity_filter_poly_g=true` | fastp poly-G filter, active only with `colour_chemistry=2` (upstream two-colour gate) |
| `skip_adapterremoval`, `skip_deduplication`, `run_post_ar_trimming`, `run_trim_bam` | canonical staging/passthrough wiring keeps downstream contracts intact while fastp, AdapterRemoval, post-AR trimming and after-clipping FastQC preserve upstream base-derived output names (`.pG` marker included); `run_trim_bam=true` with `udg_type` none/half routes the trimmed BAM into Qualimap (`qualimap_trimmed`), Sex.DetERRmine prep (`sexdeterrmine_prep_trimmed`), and genotyping (`genotyping_input_trimmed`); `udg_type=full` skips trimming and keeps the deduplicated BAM, matching upstream bamutils channel routing |
| `damage_calculation_tool=mapdamage`, `run_mapdamage_rescaling`, `run_pmdtools` | alternate damage/QC branches with the upstream flags and fail-closed output checks |
| `run_genotyping=true` | `pileupcaller` (double/single-stranded twins + eigenstrat coverage), `ug`, `hc`, `freebayes`, `angsd`; `genotyping_source` raw/trimmed/pmd/rescaled is routed through canonical `results/genotyping_input/{sample}.bam` with upstream guards; `gatk_dbsnp` adds `--dbsnp` to UG/HC; `gatk_ug_keep_realign_bam=true` selects the realign-BAM-preserving UG twins; `run_multivcfanalyzer` (plus `additional_vcf_files`), `run_vcf2genome` (plus `vcf2genome_outfile`/`vcf2genome_header`), `run_bcftools_stats` gate downstream genotyping outputs |
| `snpcapture_bed`, `clip_adapters_list`, `bam_filter_minreadlength` | optional SNP-capture BED for Qualimap `-gff`; AdapterRemoval `--adapter-list` overriding the configured adapter pair in trim branches; post-mapping fragment-length filtering via the bundled `scripts/filter_bam_fragment_length.py` (`discard`/`fastq` branches; 0 = off) |
| `run_sexdeterrmine`, `run_mtnucratio`, `run_nuclear_contamination`, `run_bedtools_coverage` | optional QC branches; `run_sexdeterrmine` consumes the trimmed BAM when `run_trim_bam=true` and `udg_type` is none/half |
| endorSpy (unconditional) | runs on `samtools_flagstat` output like upstream; with `run_bam_filtering=true` `endor_spy_filtered` passes pre- and post-filter flagstats to bundled `scripts/endorS.py` for `endogenous_dna` and `endogenous_dna_post`; its MultiQC JSON is always staged |
| `run_metagenomic_screening`, `run_maltextract` | unmapped-read filtering (`bam_unmapped_type=fastq`), bbduk entropy filter, Kraken2 or MALT classification, optional MaltExtract evaluation |

Documented limitations and deviations:

- **Paired-end only:** `single_end=true` and `skip_collapse=true` fail fast;
  the port has one library per sample, so upstream's BAM-level library and
  mixed-PE/SE seqtype merge branches are not applicable/ported.
- **Not ported:** nf-core boilerplate `output_documentation` and
  `get_software_versions`; references use canonical `reference.fa` /
  `reference.dict` names and outputs are written directly at their
  `results/...` paths (no `publishDir`).
- **`out_dir` is a no-op:** accepted for upstream compatibility but not
  ported; all rule outputs are declared under `results/` in the engine
  workdir, so `--arg out_dir=...` does not relocate them (no `publishDir`).
- **Helpers:** the default path is fully provided by `envs/eager.yaml`.
  Upstream helper scripts (`scripts/endorS.py`,
  `scripts/extract_map_reads.py`, `scripts/filter_bam_fragment_length.py`,
  `scripts/print_x_contamination.py`,
  `scripts/parse_snp_cov.py`, `scripts/kraken_parse.py`,
  `scripts/merge_kraken_res.py`) are bundled verbatim under their MIT
  licenses (see NOTICE.md) and invoked directly; no helper is resolved from
  the external `PATH`.
- **Environment spec:** `envs/eager.yaml` uses the upstream
  `environment.yml` top-level pins. It is not a full transitive lock, so conda
  may resolve sub-dependencies differently across solves; pin/export a lock
  for bit-exact environment reproduction.
- **Genotyping input staging:** upstream passes the selected BAM path directly
  into the genotyping processes; the port stages it as a hard link (copy
  fallback) at the canonical declared path `results/genotyping_input/{sample}.bam`
  together with its adjacent `.bam.bai` index (hard-linked/copied from the
  source BAM's index, with a `samtools index` fallback that honors
  `large_ref`), so every genotyping tool and indexed-BAM consumer uses the
  same canonical pair. Upstream 2.5.3 routes both
  `raw` and `trimmed` through the bamutils channel, so with `run_trim_bam=true`
  and `udg_type` none/half the trimmed BAM is genotyped even when
  `genotyping_source=raw`; `udg_type=full` leaves it untrimmed. The port
  mirrors this upstream behavior exactly.
- **Base-derived preprocessing names:** fastp, AdapterRemoval, post-AR
  trimming and after-clipping FastQC follow upstream `r1.baseName` naming
  (`{sample}_R1.fastq.pG.fq.gz` from the canonical
  `{sample}_R1.fastq.gz` input; AdapterRemoval base
  `{sample}_R1.fastq.pG.fq_L{lane}.pe` when fastp is active and
  `{sample}_R1.fastq_L{lane}.pe` otherwise; post-AR
  `{sample}_L{lane}_R{1,2}_postartrimmed.fq.gz`; FastQC after clipping
  derives from the actual AR/post-AR input stem). Only
  `results/pre_ar_reads/` and `results/mapping_reads/` are canonical staging
  aliases; MultiQC stages the filename matching the active mode.
- **Sex.DetERRmine BAM labels:** upstream renames each BAM to
  `${bam.baseName}_${strandedness}strand.bam` (baseName strips only the last
  extension). The port keeps its canonical prep staging path
  `results/sexdeterrmine_prep/{sample}.bam` but reconstructs the upstream
  base in the cohort scratch symlinks: `{sample}_rmdup` for
  dedup/markduplicates/full-UDG, `{sample}_udg{udg}.trimmed` when
  `run_trim_bam=true` with `udg_type` none/half, `{sample}.filtered` when
  `skip_deduplication=true` and `run_bam_filtering=true`, and
  `{sample}_PE.mapped` when `skip_deduplication=true` without filtering
  (except BAM pass-through, where upstream `indexinputbam` keeps the
  user-supplied BAM file name, so the label uses that input's base name);
  `SexDet.txt` and `sexdeterrmine.json` therefore report the same
  single-library labels as upstream (upstream multi-library merge labels are
  not applicable because the port has one library per sample).
- **Resources:** rule CPU/memory declarations for Java-using rules mirror
  the upstream process labels (`sc_tiny` 1 CPU/1 GB, `sc_small` 1/4 GB,
  `sc_medium` 1/8 GB, `mc_small` 2/4 GB, `mc_medium` 4/8 GB; base default
  1 CPU/7 GB/24 h), and every explicit JVM heap is derived from the rule's
  full declared task memory exactly as upstream derives it from
  `task.memory` (whole-GB flags truncate integer MB/1024 like Nextflow
  `toGiga()`, MB flags use the declared MB): `-Xmx<MB>M` for picard
  CreateSequenceDictionary and MarkDuplicates; `-Xmx<GB>g` for
  AdapterRemovalFixPrefix, dedup, damageprofiler, circulargenerator, realignsamfile, picard
  AddOrReplaceReadGroups, gatk3, vcf2genome, multivcfanalyzer, mtnucratio,
  bbduk.sh, and MaltExtract; `-J-Xmx<GB>g` for malt-run;
  `--java-options "-Xmx<GB>G"` for GATK HaplotypeCaller; and
  `--java-mem-size=<GB>G` for Qualimap bamqc. There is no 3/4 heap cap.
  FastQC sets no explicit JVM heap flag in the port, matching upstream.
  Some optional-branch wall-time limits are longer than upstream's 4 h label
  default.
- **Gated multi-lane deviation:** merging happens on raw per-lane pairs
  before AdapterRemoval (upstream merges post-AR per-library collapsed
  FASTQs), and R2 is always merged (pure paired-end).
- **Crash-safety:** config-gated input staging prevents stale intermediates
  from overriding the active mode; rule-scoped outputs are cleared before
  reruns and validated fail-closed.

Numbered upstream-parameter deviations (P3 audit):

1. Upstream `null` defaults for optional path strings are exposed as empty
   strings (`snpcapture_bed`, `clip_adapters_list`, `gatk_dbsnp`,
   `additional_vcf_files`), matching the port's other optional path keys
   (`pileupcaller_snpfile`, `pileupcaller_bedfile`, `anno_file`,
   `sexdeterrmine_bedfile`).
2. `snpcapture_bed` is validated fail-closed in `qualimap`/`qualimap_trimmed`
   (upstream `checkIfExists` at launch) and passed only to Qualimap bamqc as
   `-gff`; on-target metrics remain in the Qualimap results directory and are
   not added to MultiQC, as upstream documents.
3. `clip_adapters_list` is validated fail-closed in both AdapterRemoval rules
   (`adapter_removal`, `adapter_removal_fastp`) whenever non-empty, even
   with `skip_trim=true`, and passed as `--adapter-list` only in the trimming
   branches; `skip_trim=true` still passes `--adapter1 "" --adapter2 ""` and
   does not pass the list to AdapterRemoval, matching upstream.
4. `bam_filter_minreadlength > 0` runs the bundled upstream
   `scripts/filter_bam_fragment_length.py` (`-a -l N -o <scratch>/<sample>`)
   in per-rule `mktemp` scratch for the ported `discard` and `fastq`
   branches, validates the filtered BAM and moves it to the declared path
   before indexing. Upstream `keep`/`bam`/`both` `bam_unmapped_type` branches
   remain unported and fail fast; `discard` keeps its empty unmapped FASTQ
   placeholder required by the engine output contract.
5. `gatk_dbsnp` is passed as `--dbsnp` to UnifiedGenotyper (after `-nt`) and
   HaplotypeCaller (after `-O`), validated fail-closed; the upstream schema
   note that gzip is not accepted remains the user's responsibility for the
   file contents.
6. `gatk_ug_keep_realign_bam=true` selects gated twin rules
   (`genotyping_ug_keep_realign`, `genotyping_ug_rg_keep_realign`) that run
   `samtools index` and keep `results/genotyping/{sample}.realign.bam` plus
   the adjacent `{sample}.realign.bam.bai`; upstream's optional output
   pattern `*.realign.{bam,bai}` / publish pattern `*realign.bai` is
   imprecise about the `samtools index` suffix. The default twins remove
   stale realign BAM/index files before running.
7. `vcf2genome_outfile` non-empty selects the gated twin
   `vcf2genome_named_outfile` with upstream names
   `{sample}_<outfile>.fasta{,_refmod,_uncertainty}.gz`; the value must be a
   single safe filename component matching `[A-Za-z0-9._-]+` (upstream
   interpolates an arbitrary string into the filename), otherwise it fails
   fast. `vcf2genome_header` maps to `-draftname` in both twins (default:
   sample name). The default `vcf2genome` path and outputs are unchanged.
8. `additional_vcf_files` accepts one path or wildcard pattern (upstream
   `Channel.fromPath`, e.g. `'extra/*.vcf.gz'`), supports `.vcf.gz` and plain
   `.vcf`, and fails fast on no match, a non-file entry, an unsupported
   suffix, or a workdir basename collision. Copies are staged inside the
   MultiVCFAnalyzer workdir and removed after the run; upstream checks
   existence at launch and effectively decompresses only `.vcf.gz` inputs.
9. The 37 upstream `nextflow.config` keys listed next are not exposed as
   `[config]` keys; overriding one makes oxo-flow emit its explicit
   `not a declared [config] key ... It changes nothing` warning rather than
   silently applying or pretending to support it.

## Unported upstream parameters

The following nf-core/eager 2.5.3 `nextflow.config` parameters are not
exposed as `[config]` keys. They are listed with their upstream defaults and
behaviour so the gap is explicit; passing one as an override is reported by
oxo-flow as an unknown override that changes nothing.

| upstream parameter | upstream default | upstream behaviour | port behaviour |
|---|---|---|---|
| `awscli` | null | AWS Batch CLI path (`awscli` config) | not applicable — no AWS Batch integration; ignored with engine warning |
| `awsqueue` | null | AWS Batch queue name | not applicable — no AWS Batch integration; ignored with engine warning |
| `awsregion` | "eu-west-1" | AWS Batch region | not applicable — no AWS Batch integration; ignored with engine warning |
| `bt2_index` | null | path to a prebuilt Bowtie2 index directory/base | unsupported — port builds the Bowtie2 index from `fasta` (`make_bt2_index`) |
| `bwa_index` | null | path to prebuilt BWA index files | unsupported — port builds the BWA index from `fasta` (`make_bwa_index`) |
| `config_profile_contact` | false | nf-core institutional config contact shown in summary | not applicable — no nf-core institutional profiles; ignored with engine warning |
| `config_profile_description` | false | nf-core institutional config description | not applicable — no nf-core institutional profiles; ignored with engine warning |
| `config_profile_name` | null | nf-core institutional profile name | not applicable — no nf-core institutional profiles; ignored with engine warning |
| `config_profile_url` | false | nf-core institutional config URL | not applicable — no nf-core institutional profiles; ignored with engine warning |
| `custom_config_base` | "https://raw.githubusercontent.com/nf-core/configs/${params.custom_config_version}" | base URL for remote nf-core config includes | not applicable — no remote Nextflow config includes; ignored with engine warning |
| `custom_config_version` | "master" | branch/tag used in `custom_config_base` | not applicable — no remote Nextflow config includes; ignored with engine warning |
| `database` | null | single combined Kraken2/MALT database path | mapped to the port keys `kraken2_db` / `malt_db`; `database` itself is not exposed |
| `email` | false | email address for the Nextflow completion summary | not applicable — no email sending; use oxo-flow logs/report; ignored with engine warning |
| `email_on_fail` | false | email address used when the workflow fails | not applicable — no email sending; use oxo-flow logs/report; ignored with engine warning |
| `enable_conda` | false | Nextflow conda profile switch | not applicable — oxo-flow builds and runs the conda env spec itself; ignored with engine warning |
| `fasta_index` | null | path to a prebuilt `.fai` FASTA index | unsupported — port builds the index from `fasta` (`make_fasta_index`) |
| `genome` | false | iGenomes genome key resolved via `conf/igenomes.config` | not applicable — no iGenomes support; set `fasta`; ignored with engine warning |
| `genomes` | false | iGenomes genome map loaded from `conf/igenomes.config` | not applicable — no iGenomes support; set `fasta`; ignored with engine warning |
| `help` | false | print the nf-core help message and exit | not applicable — use `oxo-flow --help` / README; ignored with engine warning |
| `hostnames` | false | hostname map used for email formatting | not applicable — no email sending; ignored with engine warning |
| `igenomes_base` | "s3://ngi-igenomes/igenomes" | base path for iGenomes references | not applicable — no iGenomes support; ignored with engine warning |
| `igenomes_ignore` | true | disable iGenomes config loading | not applicable — iGenomes are never loaded; ignored with engine warning |
| `input_paths` | null | comma-separated list of input FASTQ/BAM paths | not ported — port uses directory input `raw_reads_dir`; ignored with engine warning |
| `max_cpus` | 16 | Nextflow per-task CPU clamp in `conf/base.config` | not applicable — port declares per-rule CPU and uses oxo-flow `-j`; ignored with engine warning |
| `max_memory` | "128.GB" | Nextflow per-task memory clamp in `conf/base.config` | not applicable — port declares per-rule memory; ignored with engine warning |
| `max_multiqc_email_size` | "25.MB" | maximum MultiQC report size attached to emails | not applicable — no email sending; ignored with engine warning |
| `max_time` | "240.h" | Nextflow per-task time clamp in `conf/base.config` | not applicable — port declares per-rule time limits; ignored with engine warning |
| `monochrome_logs` | false | disable ANSI colors in Nextflow logs | not applicable — oxo-flow controls its own logging; ignored with engine warning |
| `multiqc_config` | false | path to a custom MultiQC config YAML | unsupported — port always uses bundled `assets/multiqc_config.yaml`; ignored with engine warning |
| `outdir` | "./results" | publishDir output root directory | not applicable — outputs are declared under `results/` in the engine workdir; `out_dir` is accepted as a documented no-op; ignored with engine warning |
| `plaintext_email` | false | send plaintext instead of HTML email | not applicable — no email sending; ignored with engine warning |
| `publish_dir_mode` | "copy" | Nextflow publishDir copy/move/link mode | not applicable — no publishDir; outputs are declared rule outputs under `results/`; ignored with engine warning |
| `schema_ignore_params` | "genomes,input_paths" | nf-core schema validation ignore list | not applicable — nf-core parameter schema is not used; ignored with engine warning |
| `seq_dict` | null | path to a prebuilt sequence dictionary | unsupported — port builds the dictionary from `fasta` (`make_seq_dict`) |
| `show_hidden_params` | false | include hidden parameters in nf-core help output | not applicable — no nf-core help renderer; ignored with engine warning |
| `tracedir` | "${params.outdir}/pipeline_info" | Nextflow trace/timeline/report output directory | not applicable — use oxo-flow run reports/logs; ignored with engine warning |
| `validate_params` | true | run nf-core JSON-schema parameter validation | not applicable — oxo-flow `validate`/`lint` and the test suite validate the workflow; ignored with engine warning |

## Test

```bash
bash test/run.sh
```

The suite runs `validate`, `lint`, default/gated/BAM/stale-precedence
dry-runs and a debug wildcard check, then executed branch and contract tests
against the engine in a temporary workdir with deterministic boundary stubs:
all mappers with/without AdapterRemoval, the skip/trim/AdapterRemoval flag
matrix, BAM pass-through/convert, lanemerge, fastp, dedup/preseq,
pileupCaller/GATK/FreeBayes/ANGSD genotyping, filters, reference handling,
downstream QC and metagenomics branches, MultiQC staging/fail-closed checks,
failure injection, rerun recovery and numeric/content/gzip assertions. The
stubs assert command-line and output contracts; they do not implement the
bioinformatics algorithms. The suite needs `oxo-flow`, `bash` and `python3`
with `pandas` (for the `kraken_merge` execution test, which always runs); it
does not build conda environments or use the network. CI pins the oxo-flow
v0.38.0 release asset with its SHA-256 and installs Python + `pandas` for the
test runner (see `.github/workflows/ci.yml`).

**Non-destructive:** before cleaning the tree, `test/run.sh` backs up any
existing `results/`, `.oxo-flow/` and `logs/` to a sibling backup directory
and restores them on exit (including on failure), so it is safe to run in a
checkout containing real outputs. Paths are preserved by their full relative
path (nested paths are not collapsed to a basename), and restoration is
fail-closed: if any path cannot be restored, the backup is retained and
reported and the suite exits non-zero (preserving a failing test's status).
`test/preserve_outputs_test.sh` verifies this in a private sandbox and runs
first, including backup/restore failure injection in the helper and
through the real `test/run.sh`.

## Source

Ported from **[nf-core/eager](https://github.com/nf-core/eager)**, version
`2.5.3` (MIT license), commit
`3f9d64ced5e287391bcd5517a0c40153a01268e5`. The port runs its default
processing path in one conda environment (`environment = { conda =
"envs/eager.yaml" }`) with the same top-level package pins as upstream's
`nfcore/eager:2.5.3` environment (not a full transitive lock). Upstream
helpers are bundled verbatim in `scripts/` (see **Tools** above).
Created 2026-08-15; this workflow may lag behind upstream releases. See
[NOTICE.md](NOTICE.md) for attribution.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. This workflow is a port
of [nf-core/eager](https://github.com/nf-core/eager) (MIT); upstream
attribution in [NOTICE.md](NOTICE.md), upstream license text in
[LICENSE.upstream](LICENSE.upstream).
