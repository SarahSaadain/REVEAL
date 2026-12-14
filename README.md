# REVEAL

**R**ead-based **E**stimation and **V**isualization of **E**lement **A**bundance and **L**oci

A Python toolkit for converting BAM/SAM alignment files to sequence overview (SO) format, with support for variant detection (SNPs, indels), coverage normalization, and visualization-ready outputs.

## Overview

REVEAL processes short-read alignments to extract coverage, SNP, and indel information for each reference sequence. It is particularly useful for analyzing genomic regions of interest (e.g. TEs, genes, symbionts) and their coverage and variation.

If you want to use REVEAL as part of a automated pipeline, check out [pastForward](https://github.com/SarahSaadain/pastForward).

### Workflow

![REVEAL Pipeline](img/reveal_pipeline.svg)

## Features

- **BAM/SAM Processing**: Converts alignments to sequence overview (SO) format with pysam
- **Variant Detection**: Identifies SNPs and indels with configurable thresholds
- **Coverage Analysis**: Tracks read depth per position with ambiguous mapping support
- **Normalization**: Normalizes coverage using single-copy genes (SCGs) as reference
- **Copy Number Estimation**: Computes average copy number from coverage data
- **Visualization**: Generates tab-delimited output compatible with R/ggplot2
- **Batch Plotting**: Automates running the R visualization script across one or multiple sample folders

## Installation

### Requirements

- Python 3.10+
- pysam
- R + tidyverse (for visualization)
- conda (recommended)
- (Optional) samtools (for BAM/FASTA indexing)

### Install via conda (recommended)

Create or activate a conda environment, then run the installer:

```bash
conda create -n REVEAL
conda activate REVEAL
bash shell/install.sh
```

The installer will:
1. Install all dependencies (pysam, R, tidyverse) into the active environment via conda
2. Copy the scripts into `$CONDA_PREFIX/lib/reveal/`
3. Create the `REVEAL` entry point in `$CONDA_PREFIX/bin/` so the command is available anywhere while the environment is active

After installation:

```bash
REVEAL --help
```

### Manual install

If you prefer not to use the installer:

```bash
pip install pysam
# install R and tidyverse separately, then run scripts directly:
python src/reveal.py --help
```

## Usage

All tools are accessible through the central `REVEAL` command:

```bash
python src/reveal.py --help
```

```
usage: REVEAL [-h] <subcommand> ...

Subcommands:
  bam2so        Convert BAM/SAM → .so (sequence overview)
  gcmodel       Fit a sample's GC model from genome reads
  normalize     Normalize .so coverage to single-copy genes
  estimate      Estimate per-entry coverage statistics
  so2plotable   Convert .so → R-plottable format
  plot          Render .plotable files to PNG via R
```

Each subcommand accepts `--help` for its full parameter list:

```bash
python src/reveal.py bam2so --help
```

---

### 1. Convert BAM/SAM to Sequence Overview Format

```bash
REVEAL bam2so \
  --infile alignments.bam \
  --fasta reference.fasta \
  --mapqth 5 \
  --mc-snp 5 \
  --mf-snp 0.1 \
  --mc-indel 3 \
  --mf-indel 0.01 \
  --outfile output.so
```

**Parameters:**
- `--infile`: Input BAM or SAM file (required)
- `--fasta`: Reference FASTA file (required)
- `--mapqth`: Mapping quality threshold (default: 5). Reads below this are counted as "ambiguous"
- `--mc-snp`: Minimum SNP count (default: 5)
- `--mf-snp`: Minimum SNP frequency (default: 0.1)
- `--mc-indel`: Minimum indel count (default: 3)
- `--mf-indel`: Minimum indel frequency (default: 0.01)
- `--outfile`: Output SO file; if omitted, prints to stdout
- `--log-level`: Logging verbosity, one of DEBUG, INFO, WARNING, ERROR, CRITICAL (default: INFO)

**GC-bias correction (optional, off by default):**
- `--gc-correct`: Learn the sample's GC bias from the reads on the single-copy genes and weight each read by the inverse of the bias at its fragment's GC. Coverage becomes fractional; SNP and indel counts and frequencies stay unweighted
- `--gc-model-in FILE`: Apply a GC model from `REVEAL gcmodel` or an earlier `--gc-correct` run instead of fitting one. The model must come from the same sample. Implies `--gc-correct`
- `--scg-end`: Suffix that identifies single-copy genes for the fit (default: `_scg`)
- `--gc-max-weight`: Upper limit of a read's weight (default: 5)
- `--gc-model FILE`: Where to write the fitted model (default: `<outfile>.gcmodel.tsv`)

How the model works:
- Reads are binned by fragment GC in 2 % bins. Each bin's factor is observed fragments over possible start positions, smoothed across neighbouring bins.
- Multi-copy stretches inside SCGs are masked before fitting.
- Reads at a GC with too little SCG support get weight 1, not an extrapolated correction.
- With fewer than 5000 usable SCG fragments the correction is skipped with a warning and the output is uncorrected.

With `--outfile`, a corrected run also writes `<outfile>.gcreads.tsv` with one row per sequence:

| column | meaning |
|--------|---------|
| `seqid` | sequence name |
| `reads` | reads on the sequence |
| `mean_weight` | mean GC weight of those reads |
| `frac_outside_scg_gc` | share of reads at a GC the SCGs do not cover; these reads are not corrected |

A high `frac_outside_scg_gc` means the copy number of that sequence is not GC-corrected. This is common for AT-rich features when the SCGs are GC-rich. Use `REVEAL gcmodel` for those.

---

### 1b. Fit the GC Model from Genome Regions

```bash
REVEAL gcmodel \
  --infile sample_on_genome.bam \
  --fasta genome.fa \
  --bed regions.bed \
  --outfile sample.gcmodel.tsv

REVEAL bam2so --infile lib.bam --fasta library.fa --gc-model-in sample.gcmodel.tsv --outfile lib.so
```

This fits the same model as `--gc-correct`, but from reads on genome regions, which can span a wider GC range than the SCGs.
- Use unique, single-copy regions. Leave out repeats, N stretches and sex chromosomes.
- Each BED region is treated as its own sequence. Only fragments that lie fully inside a region count.
- Keep the BED to a few tens of Mb, because the fit scans every region once per fragment length.

**Parameters:**
- `--infile`: Indexed BAM or CRAM of the sample's reads on the genome (required)
- `--fasta`: Indexed genome FASTA the reads were mapped to (required)
- `--bed`: Regions to learn from (chrom, start, end; 0-based) (required)
- `--mapqth`: Minimum mapping quality (default: 5, as bam2so)
- `--mask-lower`: Treat soft-masked (lower-case) bases as N, so repeats are left out
- `--min-fragments`: Skip the model (all weights 1) below this many fragments (default: 5000)
- `--outfile`: GC model TSV (required)

---

### 2. Normalize Coverage by Single-Copy Genes

```bash
REVEAL normalize \
  --so input.so \
  --scg-end _scg \
  --end-distance 100 \
  --window 250 \
  --outfile normalized.so
```

**Parameters:**
- `--so`: Input SO file (required)
- `--scg-end`: Suffix used to identify single-copy genes (default: `_scg`)
- `--end-distance`: Number of bases to exclude from sequence ends during normalization (default: 100)
- `--exclude-quantile`: Ignored (the factor is the median of window medians); accepted so old command lines still run
- `--window`: Window size in bp for the SCG window median (default: 250). `0` gives the plain median (old behaviour). See [Copy number and sequencing depth](#copy-number-and-sequencing-depth).
- `--min-depth`: Reject samples whose raw SCG depth is below this value (default: 0.5). The command exits with status 1 and writes no normalized output; the report is still written. `0` disables the filter. See [validation](docs/validation.md#5-thinning-tests-source-of-the-low-depth-bias-and-the-95--interval)
- `--outfile`: Output file; if omitted, prints to stdout
- `--log-level`: Logging verbosity (default: INFO)

---

### 3. Estimate Copy Number

```bash
REVEAL estimate \
  --so normalized.so \
  --end-distance 100 \
  --exclude-quantile 25 \
  --outfile copy_numbers.txt
```

Outputs tab-delimited format: `seqname <tab> length <tab> mean_coverage <tab> min_coverage <tab> max_coverage <tab> ...`

**Parameters:**
- `--so`: Input SO file (required)
- `--end-distance`: Distance from sequence ends to exclude (default: 100)
- `--exclude-quantile`: Quantile threshold for excluding extreme coverage values (default: 25)
- `--outfile`: Output file; if omitted, prints to stdout
- `--log-level`: Logging verbosity (default: INFO)

---

### 4. Convert to Plotable Format

```bash
# Write all sequences to a single file
REVEAL so2plotable \
  --so input.so \
  --sample-id year1933 \
  --seq-ids gypsy,act_scg \
  --outfile sequences.plotable

# Write each sequence to its own file in a directory
REVEAL so2plotable \
  --so input.so \
  --sample-id year1933 \
  --seq-ids ALL \
  --outdir myplotables/ \
  --prefix strain1_
```

Generates visualization-ready tab-delimited output with columns: `seqname`, `sampleid`, `feature` (cov / ambcov / mcov / snp / del / ins), `position`, `value`.

**Parameters:**
- `--so`: Input SO file (required)
- `--sample-id`: Label for this sample, embedded in every output row (default: `x`)
- `--seq-ids`: Comma-separated list of sequence IDs to include, or `ALL` (default: `ALL`)
- `--outfile`: Write all selected sequences into a single plotable file
- `--outdir`: Write one `.plotable` file per sequence into this directory (mutually exclusive with `--outfile`)
- `--prefix`: Filename prefix applied when using `--outdir` (only valid with `--outdir`)
- `--mask-bed`: BED file of regions to mask (0-based coordinates); masked positions are moved from `cov` to `mcov` and excluded from SNP/indel output
- `--mask-ymax`: Mask positions where coverage exceeds this integer value; excess coverage is capped and moved to `mcov`
- `--log-level`: Logging verbosity (default: INFO)

**Notes:**
- Both normalized and non-normalized SO files can be visualized.
- Plotable files from different samples and sequences can be freely concatenated, enabling joint visualization across samples (e.g. `cat sample1/*.plotable sample2/*.plotable > combined.plotable`).

---

### 5. Plot

`REVEAL plot` automates running `visualize-plotable.R` on one or more folders of `.plotable` files.

**Single folder (plot each file independently):**
```bash
REVEAL plot \
  --folder Dmel01_plottable \
  --outdir results/
```

**Multiple folders (merge same-named files across samples, then plot; enables facetting):**
```bash
REVEAL plot \
  --folders Dmel01_plottable Dmel02_plottable Dmel03_plottable \
  --outdir merged_results/
```

**Parameters:**
- `--folder`: Single sample folder; each `.plotable` file is plotted independently (mutually exclusive with `--folders`)
- `--folders`: One or more sample folders; `.plotable` files with matching names are merged before plotting (mutually exclusive with `--folder`)
- `--outdir` / `-o`: Output directory for the generated plots. Required when `--folders` is used; defaults to the source folder when `--folder` is used.
- `--log`: Use a logarithmic y-axis:
  - `--log` (no value): always use log scale
  - `--log 1000` (with a value): automatically switch to log scale if the maximum coverage exceeds the given threshold

**Examples:**
```bash
# Always use log scale
REVEAL plot --folder Dmel01_plottable --outdir results/ --log

# Auto-switch to log scale if max coverage exceeds 1000
REVEAL plot --folders Dmel01_plottable Dmel02_plottable --outdir merged_results/ --log 1000
```

---

### 6. Visualize directly with R

```bash
Rscript src/visualize-plotable.R sequences.plotable output.png
```

Supported output extensions: `.png`, `.pdf`, `.eps`, `.svg`.

Plotable files from different samples can be concatenated and passed directly to the R script to invoke facetting:
```bash
cat sample1.plotable sample2.plotable > combined.plotable
Rscript src/visualize-plotable.R combined.plotable output.png
```

An optional `--log` flag enables a logarithmic y-axis:
```bash
Rscript src/visualize-plotable.R sequences.plotable output.png --log
Rscript src/visualize-plotable.R sequences.plotable output.png --log=1000
```

---

## Copy number and sequencing depth

Full validation with figures: [docs/validation.md](docs/validation.md).

### How copy number is computed

Copy number is feature depth divided by SCG depth.
Both depths use the same statistic, the window median.
The sequence is cut into consecutive windows of 250 bp.
REVEAL takes the mean depth of each window.
The window median is the median of these window means.
A last window shorter than half the window size is dropped.
A sequence shorter than one window uses its plain mean.
For SCGs, `--end-distance` bp are removed at each end first.
The SCG factor is the median of the window medians over all SCGs.
The feature value is `median_cov` from `REVEAL covstats`.
Set the window size with `--window` in `REVEAL normalize` and `REVEAL covstats`.
Use the same value in both.
`--window 0` gives the plain median of per-position depths.
This reproduces results of older REVEAL versions.

Why windows?
At low depth, per-position depths are small integers.
A plain median then sticks to an integer, such as 2 or 3.
This biases copy numbers, mostly upward.
Window means are not stuck on integers.
A plain mean is not used either.
Repeats inside an SCG inflate a mean.
Genes can also have uneven depth along their length.
The window median stays robust as long as repeats or high-depth parts cover less than half of the windows.

### Effect of sample depth

The depth that matters is the mean SCG depth.
This is the raw SCG depth of the sample, before normalization.
We tested REVEAL on a *D. melanogaster* TE library (133 TEs) and on dog *AMY2B*.
We compared subsamples of the reads with the full data.
We also compared simulated reads with the copy number in the assembly.

| SCG depth | Old median: worst shift vs full data | Window median (250 bp) |
|---|---|---|
| below 1x (tested to 0.25x) | up to +94 % (Dmel), +113 % (dog) | within 6 % (Dmel), 12 % (dog) |
| 1-3x | -7 to +36 % | within 7 % (Dmel), 12 % (dog) |
| 3x or more | -3 to +11 % | within 4 % (Dmel) |

With the window median, at least 98 % of Dmel TEs are within 20 % of the full-data value at 3x or more.
At 1-3x at least 89 % are, and below 1x at least 94 %.
With the old median, below 3x only 2-9 % are.
At normal depth, accuracy against the assembly copy number is unchanged.

Recommendations:
- Aim for at least 1x SCG depth. Compare samples at different depths with care below 3x.
- Below 1x, estimates are biased upward and noisier per feature. Below 0.5x, do not use them.
- Samples with no SCG coverage are refused (normalization factor is zero).

### How accurate is each result?

REVEAL reports this in three places:
- `REVEAL normalize` logs the raw SCG depth and writes it to `<outfile>.report.tsv`, with a depth class (`>=3x`, `1-3x`, `<1x`) and `scg_cv`, the coefficient of variation of the per-SCG depths. Below 1x it logs a warning. `<outfile>.scg_spread.tsv` lists the depth of every SCG (absolute and relative to the factor), to see whether one gene drives the factor.
- `REVEAL covstats --norm-report <report>` copies the depth and class into every row. It also adds `cn_lo` and `cn_hi`, a 95 % bootstrap interval for each copy number.
- `REVEAL plot --stats <covstats.tsv>` draws the copy number as a dashed line with its interval as a band, and labels the SCG depth.

The interval measures noise: low depth, short features, patchy coverage and disagreeing SCGs.
It does not cover the biases listed below.
On reads thinned from 13 real samples, the interval contained the full-data value for 96 % of features at 1-3x and 98 % at 3x or more.
Below 1x it is too narrow, because the estimates there run high (see below).

### Why copy numbers rise at low depth

At low depth, most SCG windows hold only 0, 1 or 2 reads.
Their median falls below the true depth, so the SCG factor is too low.
Dividing by a factor that is too low pushes copy numbers up.
Multi-copy features are measured well themselves, so they carry the full error.
Features near one copy are sparse too, and their own error partly cancels it.
In thinning tests, multi-copy TEs read about 10-12 % high at 0.5-1x SCG depth and about 5-7 % high at 1-3x.
Below 0.5x the error grows quickly.
The guard refuses a sample only when the SCG factor is 0, which with the window median almost never happens.
Details: [docs/validation.md](docs/validation.md#5-thinning-tests-source-of-the-low-depth-bias-and-the-95--interval).

### Known limits

- Short, damaged (ancient) reads underestimate TE copy number by about 12-15 % in *D. melanogaster*. Old, diverged copies attract few short reads.
- Copies more than about 10 % diverged from the consensus are largely missed.
- The window median fails if repeats cover more than half of an SCG. The old median failed in the same case.

---

## File Formats

### Sequence Overview (SO) Format

A tab-delimited format containing:
- Coverage per position
- Ambiguous coverage (low MAPQ reads)
- SNP calls with per-base allele counts
- Indel calls (insertions/deletions) with position, length, count and frequency (count / unweighted depth; files from before 1.2.0 have no frequency column and are still read)

### Plotable Format

Tab-delimited format for direct plotting in R/ggplot2:
```
seqname  sampleid  feature  position  value
TE_001   sample_1  cov      1         42.5
TE_001   sample_1  snp      100       A  T  3
```

Feature types:
- `cov`: per-position coverage (unmasked)
- `ambcov`: per-position coverage from low-MAPQ (ambiguously mapping) reads
- `mcov`: per-position masked coverage. Positions masked via `--mask-bed` or `--mask-ymax` are visualized separately, to indicate regions excluded from variant calling
- `snp`: SNP calls (columns: seqname, sampleid, snp, pos, ref_base, alt_base, count)
- `ins`: insertion calls (columns: seqname, sampleid, ins, pos, length, count)
- `del`: deletion calls (columns: seqname, sampleid, del, start, end, start_cov, end_cov, count)

---

## Examples

### Complete Pipeline

```bash
# 1. Convert BAM to SO
REVEAL bam2so \
  --infile reads.bam \
  --fasta te_library.fasta \
  --outfile raw.so

# 2. Normalize coverage
REVEAL normalize \
  --so raw.so \
  --scg-end _scg \
  --outfile normalized.so

# 3. Estimate copy numbers
REVEAL estimate \
  --so normalized.so \
  --outfile copy_numbers.txt

# 4. Format for plotting (one file per sequence)
REVEAL so2plotable \
  --so normalized.so \
  --sample-id my_sample \
  --seq-ids ALL \
  --outdir my_sample_plotables/

# 5. Plot all sequences in the folder
REVEAL plot \
  --folder my_sample_plotables/ \
  --outdir my_sample_plots/
```

### Adjusting Variant Thresholds

```bash
REVEAL bam2so \
  --infile reads.bam \
  --fasta te_library.fasta \
  --mc-snp 10 \
  --mf-snp 0.2 \
  --outfile output.so
```

### Comparing Multiple Samples

```bash
# Generate plotables per sample
for sample in Dmel01 Dmel02 Dmel03; do
  REVEAL so2plotable \
    --so ${sample}_normalized.so \
    --sample-id ${sample} \
    --seq-ids ALL \
    --outdir ${sample}_plotables/
done

# Merge and plot
REVEAL plot \
  --folders Dmel01_plotables Dmel02_plotables Dmel03_plotables \
  --outdir merged_plots/
```

---

## Core Modules

### `modules.py`

Contains shared utilities:
- **SeqEntry**: Data class for sequence overview records
- **SeqBuilder**: Accumulates reads for a sequence and extracts variants
- **SeqEntryReader**: Iterator over SO files (supports gzip)
- **Writer**: Output writer (file or stdout)
- **NormFactor**: Normalization using SCG coverage
- **SNP, Indel**: Variant data classes

### `bam2so.py`

Main conversion pipeline:
1. Loads reference FASTA
2. Iterates alignments (skips unmapped, secondary, supplementary)
3. Builds per-position coverage, SNPs, and indels
4. Writes SO format output; sequences with zero coverage are also written

### `normalize-so.py`

Normalizes coverage to SCG depth. The normalization factor is the median of the per-SCG window medians, after excluding the sequence ends. See [Copy number and sequencing depth](#copy-number-and-sequencing-depth).

### `estimate-so.py`

Computes per-sequence coverage statistics (useful for copy number estimation when coverage has been normalized to SCGs).

### `so2plotable.py`

Transforms SO entries into a tab-delimited format suitable for visualization. Supports writing all sequences to one file or splitting into per-sequence files in an output directory. Optionally masks coverage peaks via a BED file (`--mask-bed`) or a coverage ceiling (`--mask-ymax`); masked positions are output as a separate `mcov` track and excluded from SNP/indel reporting.

### `run_plotable.py`

Batch runner that automates calling `visualize-plotable.R` on folders of `.plotable` files. Supports single-sample mode (independent plots) and multi-sample mode (merge matching files for facetted plots).

### `REVEAL.py`

Central dispatcher. All subcommands (`bam2so`, `normalize`, `estimate`, `so2plotable`, `plot`) delegate to the corresponding script, so `REVEAL <subcommand> --help` always shows the original script's full help.

---

## Development

### Testing

Unit tests live in `tests/` and cover `modules.py`. Run them with:

```bash
pip install pytest numpy pysam
pytest
```

### Synthetic test data

`tests/synthetic.py` builds a small data set with a known truth: 20 single-copy genes (`_scg`), TEs with copy numbers 0, 1, 5, 20 and 100, and one SNP at 50 % frequency. Reads are written to a BAM at their true positions, so no aligner is needed. `tests/test_synthetic.py` runs `bam2so`, `normalize`, `estimate` and `snpstats` on it and checks the copy numbers and the SNP.

To check an installation by hand:

```bash
python tests/synthetic.py synth/            # writes ref.fa, sample.bam, truth.tsv
REVEAL bam2so --infile synth/sample.bam --fasta synth/ref.fa --outfile synth/raw.so
REVEAL normalize --so synth/raw.so --outfile synth/norm.so
REVEAL estimate --so synth/norm.so          # mean coverage per sequence = copy number; compare with truth.tsv
```

Use `--depth` and `--seed` to change the single-copy depth and the random reads.

### Golden-output regression

`tests/test_golden.py` runs the same pipeline (plus `covstats` and `indelstats`) and compares the normalize report, SCG spread, estimate, covstats, snpstats and indelstats files with the stored copies in `tests/golden/`. Numbers must match to a relative 1e-6. A failure means the output changed. If the change is intended, review the diff, refresh and commit:

```bash
UPDATE_GOLDEN=1 pytest tests/test_golden.py
```

---

## Tips & Best Practices

1. **FASTA indexing**: Create a `.fai` index for faster access:
   ```bash
   samtools faidx reference.fasta
   ```

2. **BAM indexing**: Ensure BAM files are sorted and indexed:
   ```bash
   samtools sort -o sorted.bam input.bam
   samtools index sorted.bam
   ```

3. **Threshold tuning**: Adjust `--mc-snp`, `--mf-snp`, etc. based on coverage depth and expected variation rates.

4. **Single-copy genes**: If normalizing, ensure your reference includes sequences with the `_scg` suffix (or your chosen `--scg-end`); coverage is normalized to the median of their window medians.

5. **Large files**: SO format can be space-intensive. Consider gzip compression for archival:
   ```bash
   gzip output.so
   # SO files ending in .gz are read automatically
   REVEAL so2plotable --so output.so.gz ...
   ```

6. **Multi-sample comparison**: Use `REVEAL plot --folders` to merge plotable files across samples automatically rather than concatenating files by hand.

---

## Troubleshooting

### "Reference 'X' not found in FASTA"
Ensure the BAM header references sequences present in your FASTA file:
```bash
samtools view -H alignments.bam | head
samtools faidx reference.fasta && head reference.fasta.fai
```

### Missing FASTA index
```bash
samtools faidx reference.fasta
```

### pysam import errors
```bash
pip install --upgrade pysam
```

### Normalization factor is zero
This usually means no sequences with the `--scg-end` suffix were found, or their coverage is effectively zero. Verify that your reference FASTA includes properly named SCG sequences and that reads mapped to them. REVEAL refuses to normalize such samples.

---

## Acknowledgements

REVEAL is based on [teplotter](https://github.com/RobertKofler/teplotter).


## Authors

[Robert Kofler](https://github.com/RobertKofler), [SarahSaadain](https://github.com/SarahSaadain)

## License

MIT License (MIT)

## Citation

If you use REVEAL in your research, please cite:

> Saadain, S., Kapun, M., & Kofler, R. (2026). pastForward: a Snakemake pipeline for ancient and historical DNA with eukaryote-wide taxonomic screening and tracking of copy-number variation. *bioRxiv*. https://doi.org/10.64898/2026.08.07.743613
