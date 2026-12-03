# Coverage Stats: `so2covstats` and `covcompare`

Per-sequence coverage statistics and cross-sample copy-number comparison.

---

## Overview

| Script | Subcommand | Input | Output |
|---|---|---|---|
| `so2covstats.py` | `REVEAL covstats` | one `.so` file | one `.covstats.tsv` per sample |
| `compare_covstats.py` | `REVEAL covcompare` | two or more `.covstats.tsv` | one wide comparison `.tsv` |

Typical workflow:

```
# step 1: per-sample stats
REVEAL covstats --so sample1.so --sample-id Dmel1933_SL07
REVEAL covstats --so sample2.so --sample-id Dmel1940_SL12

# step 2: compare across samples
REVEAL covcompare --stats Dmel1933_SL07.covstats.tsv Dmel1940_SL12.covstats.tsv \
    --cn-fc 1.0 --cn-abs 10 --outfile comparison.tsv
```

---

## `so2covstats.py`: per-sequence stats

Streams through a `.so` file and computes one summary row per sequence.
Memory usage is O(number of sequences), not O(number of positions).

### Output columns

#### Coverage

| Column | Description |
|---|---|
| `seqid` | Sequence name |
| `sampleid` | Value of `--sample-id` |
| `seq_len` | Number of positions in the sequence |
| `median_cov` | Window median of coverage. The sequence is cut into 250 bp windows (`--window`). The value is the median of the window mean coverages. A sequence shorter than one window gets its plain mean. `--window 0` gives the plain median of all positions (old behaviour). When data is SCG-normalised this is a copy-number proxy (1 = single-copy, 2 = duplicated, etc.). See [Copy number and sequencing depth](../README.md#copy-number-and-sequencing-depth). |
| `cn_lo`, `cn_hi` | 95 % bootstrap interval of `median_cov` (`--bootstrap`, default 200 rounds). Each round resamples the feature's windows and the SCGs. Wide intervals come from low depth, short features, patchy coverage or disagreeing SCGs. NaN for features with fewer than 3 windows. Biases are not covered (see [validation](validation.md)). |
| `scg_depth`, `depth_class`, `scg_cv` | Raw SCG depth of the sample, its class (`>=3x`, `1-3x`, `<1x`) and the coefficient of variation (SD/mean) of the per-SCG depths. Only with `--norm-report`. |
| `mean_cov` | Mean coverage across all positions. Unlike `median_cov` it is pulled up by coverage spikes, so `mean_cov` clearly above `median_cov` points to a few very deeply covered regions (e.g. a short sub-sequence attracting multi-mapping reads). Use `median_cov` as the copy-number proxy and `mean_cov` as a cross-check. |
| `mad_cov` | Median absolute deviation (MAD) of per-position coverage. Defined as `median(|cov_i − median_cov|)`. Measures how spread-out coverage is around the median while being resistant to outliers (e.g. a single deep-coverage spike does not inflate it the way standard deviation would). A low MAD relative to the median means coverage is flat and uniform; a high MAD means coverage is patchy or uneven. |
| `cv_cov` | Coefficient of variation: `MAD / median_cov`. Scale-independent: a sequence with median 2 and MAD 0.4 has the same `cv_cov` (0.2) as one with median 50 and MAD 10, making it useful for comparing coverage evenness across sequences at very different copy numbers. Values close to 0 indicate flat, uniform coverage; values > 0.5 suggest substantial patchiness. Set to NaN when `median_cov = 0` (no coverage at all). |
| `max_cov` | Peak coverage; useful for spotting sharp spikes |
| `breadth_cov` | Breadth of coverage: fraction of positions with coverage >= 0.1. `1` = every position covered, `0.4` = 40% of the sequence covered. Low values indicate an absent sequence or a large internal deletion. Complements `median_cov`: a sequence can have a high median while only part of it is present. |

**Interpreting MAD and cv_cov together:**

| Scenario | `median_cov` | `mad_cov` | `cv_cov` | Likely biology |
|---|---|---|---|---|
| Single-copy, even coverage | ~1 | small (< 0.2) | < 0.2 | Clean single-copy element |
| Tandem repeat with uniform copies | ~N | small relative to median | < 0.2 | Stable repeat family at copy number N |
| Partially deleted / heterozygous | ~0.5 | moderate | 0.3-0.8 | Element partially present or hemizygous |
| Mosaic or chimeric insertion | any | high | > 0.5 | Uneven coverage from assembly artefacts or structural variation |
| Absent | ~0 | ~0 | NaN | Element not present in this sample |

> MAD is preferred over standard deviation here because TE coverage tracks frequently contain sharp spikes (e.g. from short repeated sub-sequences that attract multi-mapping reads). A single spike can double the standard deviation while barely moving the MAD.

#### SNP summary (aggregate, not per-position)

| Column | Description |
|---|---|
| `n_snps` | Total alt-allele observations across all positions |
| `snp_density` | `n_snps` per 100 bp (length-normalised) |
| `median_alt` | Median alt-allele count across SNP positions |

> For per-position SNP and indel detail, see [snp_stats.md](snp_stats.md).

### Usage

```
REVEAL covstats --so FILE --sample-id ID [--outfile FILE] [--window N] [--bootstrap N] [--seed N] [--norm-report FILE]
```

| Argument | Default | Description |
|---|---|---|
| `--so` | required | Input `.so` file |
| `--sample-id` | required | Sample identifier written into the output |
| `--outfile` / `-o` | `<sample_id>.covstats.tsv` | Output TSV path |
| `--window` | `250` | Window size in bp for `median_cov`. `0` gives the plain median (old behaviour). Use the same value as for `REVEAL normalize`. |
| `--bootstrap` | `200` | Bootstrap rounds for `cn_lo`/`cn_hi`; `0` turns it off. |
| `--seed` | `1` | Random seed for the bootstrap. |
| `--scg-end` | `_scg` | Suffix of SCG names, for resampling the SCGs. |
| `--norm-report` | none | Report written by `REVEAL normalize`; adds `scg_depth` and `depth_class`. |

---

## `compare_covstats.py`: cross-sample comparison

Loads two or more `.covstats.tsv` files, pivots to wide format (one row per
sequence, one column block per sample), and flags sequences whose copy number shifts across samples.

### Flags

A sequence is flagged when **any** condition below is met. Multiple flags are pipe-separated in the `flag` column.

| Flag | Condition | Catches |
|---|---|---|
| `CN_FC` | `cn_log2fc >= --cn-fc` | Relative shifts at low copy number (e.g. 1 → 5 = log2FC 2.32) |
| `CN_ABS` | `cn_abs >= --cn-abs` | Large absolute shifts at high copy number (e.g. 50 → 70) |
| `CN_GAINLOSS` | `cn_min = 0` and `cn_max >= --cn-gainloss` | Whole-sequence gain or loss (e.g. 0 → 2), which `CN_FC` cannot see because `cn_log2fc` is NaN when `cn_min = 0` |

### Cross-sample summary columns added

| Column | Formula |
|---|---|
| `cn_min` | Lowest `median_cov` across samples |
| `cn_max` | Highest `median_cov` across samples |
| `cn_abs` | `cn_max − cn_min` |
| `cn_log2fc` | `log2(cn_max / cn_min)`; NaN when `cn_min = 0` |

### Per-sample columns (wide format)

For each sample `S` and each metric `M` from the list below, the output contains a column `M__S`:

`median_cov`, `mean_cov`, `mad_cov`, `cv_cov`, `max_cov`, `breadth_cov`,
`n_snps`, `snp_density`, `median_alt`

### Usage

```
REVEAL covcompare --stats FILE [FILE ...] [options]
```

| Argument | Default | Description |
|---|---|---|
| `--stats` | required (≥2) | `.covstats.tsv` files from `so2covstats.py` |
| `--outfile` / `-o` | `comparison.tsv` | Output TSV path |
| `--cn-fc` | `2.0` | log2 fold-change threshold for `CN_FC` flag |
| `--cn-abs` | `10` | Absolute copy-number difference threshold for `CN_ABS` flag |
| `--cn-gainloss` | `1` | Minimum `cn_max` for the `CN_GAINLOSS` flag when `cn_min = 0` |
| `--flagged-only` | off | Only write sequences that have at least one flag |

### Output sort order

Flagged sequences first, then by `cn_abs` descending within each group.

---

## Notes

- `median_cov` is the recommended copy-number proxy when the `.so` file was produced from SCG-normalised coverage. See `REVEAL normalize --help`.
- `breadth_cov` close to 1.0 typically indicates a sequence present in the sample; `breadth_cov` close to 0 indicates absence or a large deletion.
- `n_snps` / `snp_density` / `median_alt` here are **aggregate** summaries.
  To compare per-position SNP allele frequencies and detect allele flips between samples, use `REVEAL snpstats` + `REVEAL snpcompare`
  (see [snp_stats.md](snp_stats.md)).
