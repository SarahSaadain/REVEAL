# Validation of REVEAL copy numbers

This page tests how well REVEAL estimates copy number.
It asks four questions.

1. How close are estimates to a known truth?
2. Do short, damaged reads (historic or ancient DNA) change the estimate?
3. How does the estimate change when sequencing depth drops?
4. Does the 250 bp window median fix the low-depth bias of the old plain median?
5. Where does the remaining low-depth bias come from, and does the reported 95 % interval hold?

The short version is in the README, section [Copy number and sequencing depth](../README.md#copy-number-and-sequencing-depth).

## Summary

- With simulated reads at about 20x, *D. melanogaster* TE estimates match the assembly copy number. The median shift is -0.8 % for modern read lengths.
- Short, damaged reads lower TE estimates by about 12-13 % in *D. melanogaster*. Dog *AMY2B* and human *AMY1A* change by 2 % or less.
- With the old plain median, estimates rise at low depth. Below 1x SCG depth the median shift reached +94 % (*D. melanogaster*) and +113 % (dog).
- The 250 bp window median keeps the median shift within 6 % (*D. melanogaster*) and 12 % (dog) down to about 0.25x.
- Below about 0.5x SCG depth, estimates rise again with the window median. The cause is the SCG factor: at low depth it is measured too low, so copy numbers come out too high. Multi-copy features carry the full error (section 5).
- The 95 % interval from `REVEAL covstats` contains the full-data value for 96 % of features at 1-3x and 98 % at 3x or more. Below 1x it is too narrow.
- At 3x SCG depth or more, both statistics agree with the assembly truth to within a few percent.
- Real human reads gave *AMY1A* about 30 % below the assembly count. Simulated reads from the same assemblies did not. The cause was not tested.

## Design

### Organisms and features

| Organism | Features | Normalisers |
|---|---|---|
| *D. melanogaster* | 133 TE consensus sequences | 20 SCGs |
| Dog | *AMY2B* (repeats masked) | 20 SCGs |
| Human | *AMY1A*, *AMY2A*, *AMY2B* from GRCh38 (repeats masked) | 20 autosomal SCGs |

Human SCGs were chosen by BUSCO (`primates_odb12`) through the pastForward pipeline (v2.2.0).
SCG candidates on the X chromosome were removed before the choice.
For human, only *AMY1A* results are shown here.

### Groups

Each organism has up to five groups of read sets.

| Group | What it is | Truth |
|---|---|---|
| Simulated modern | Reads simulated from an assembly, modern length | copy number in the assembly |
| Simulated historic | Reads simulated from the same assembly, historic length and damage | copy number in the assembly |
| Real modern | Sequencing reads of a modern sample | none |
| Real modern, chopped + damaged | The same modern reads, cut to a historic length distribution and given historic damage | the same reads before chopping |
| Real historic / ancient | Sequencing reads of a historic or ancient sample | none (human: published estimate) |

Samples and assemblies:

| Organism | Real historic / ancient | Real modern | Simulation source |
|---|---|---|---|
| *D. melanogaster* | 18SL10, 18SL12, 18SL13 (19th century; Shpak et al.) | DmelSTO11-14, -16, -17 | GCA_020141495.1, GCA_927720205.1, GCA_927717585.1 |
| Dog | Clup02 (about 5,000 BP), Clup03 (about 7,000 BP) (Botigué et al. 2017) | Clup04, Clup05 | Boxer GCF_000002285.5, Basenji GCA_013276365.2 |
| Human | Ust'-Ishim, Peștera Muierii 1 | HG00096, HG00864, HG01890, HG02282, NA18989, NA19434 (1000 Genomes, 30x) | phased amylase haplotypes of the same six samples (Yilmaz et al. 2024) |

Each modern sample was paired with one historic sample.
The pair partner gave the length distribution and the damage profile (mapDamage) for the chopped reads.
Simulated historic reads used the same profiles.
Reads were simulated with gargammel (`fragSim`, `deamSim`).
*D. melanogaster* and dog simulations had about 20x SCG depth.
Human simulations had 10x per haplotype (20x in total).
Simulated modern human reads were 150 bp long.

Dog simulations used only part of each assembly: every contig with *AMY2B*, plus each SCG with 50 kb on each side.
Human real reads were first filtered by k-mer match (bbduk, k = 25) to the amylase locus, the amylase haplotypes and all SCG candidates.
Human simulations used the amylase haplotypes plus all SCG candidates.

### Subsampling

Every read set was subsampled to fractions 1, 0.5, 0.25, 0.1 and 0.05 (`seqkit sample`, seed 11).
Fraction 1 is called "full data" below.

### Mapping and REVEAL

- *D. melanogaster* and dog: `bwa-mem2 mem` to the feature library, then `REVEAL bam2so --mapqth 5`, `REVEAL normalize --end-distance 100 --exclude-quantile 25` and `REVEAL covstats`.
- Human: the same steps run inside pastForward v2.2.0.
- These runs used released REVEAL versions (v1.0.1 / v1.1.0). These versions use the plain per-position median for SCGs and features.

### Coverage guard

REVEAL stops when the SCG normalisation factor is 0.
In the runs with the old plain median, this refused two read sets: chopped Clup04 and chopped Clup05 at fraction 0.05.
In these sets, 71 % and 68 % of SCG positions had no reads.
They are not counted as results of the plain median.
With the window median the guard refuses far fewer samples (section 5).

## How the truth was derived

**D. melanogaster.**
RepeatMasker was run with the TE library on each assembly.
For each TE family, all hits were stacked on the consensus sequence.
The truth is the median of this stacked depth over consensus positions.
This is the same statistic REVEAL reports.
The main truth uses only hits with at most 10 % divergence from the consensus.
**This cut-off was chosen after the results were seen.**
Results at 5 %, 20 % and with all hits are shown below.

**Dog.**
The library was aligned to each assembly with minimap2.
Alignments at 90 %, 95 % and 98 % identity all give the same count.
Boxer has 1 copy of *AMY2B*, Basenji has 2.
All 20 SCGs have 1 copy in both.

**Human.**
The library was aligned with minimap2 to each phased haplotype of the amylase locus.
*AMY1A* hits with at least 95 % identity were counted.
The truth per sample is the mean over its two haplotypes, which is the haploid copy number REVEAL reports.

| Sample | HG01890 | HG00096 | HG00864 | HG02282 | NA19434 | NA18989 |
|---|---|---|---|---|---|---|
| *AMY1A* per haplotype | 1 | 2 | 3 | 4 | 4 | 7.5 |

The NA18989 assembly is fragmented, so its count is less certain.
The two ancient genomes have no truth.
They are compared with published GeneToCN estimates (Yilmaz et al. 2024), divided by two: 3 copies for Ust'-Ishim, 4 for Peștera Muierii 1.

## Metrics

- **SCG depth**: mean over SCGs of the plain median per-position depth, before normalisation. This is the x axis of the depth plots.
- **Shift**: estimate compared with a reference, as log2((estimate + 0.5) / (reference + 0.5)). The 0.5 keeps features with 0 copies finite. Shifts are shown as percent (2^shift - 1).
- **Reference**: the assembly truth, or the full data of the same reads, or the unchopped reads.
- Only features with a reference of at least 1 copy are used. Human uses the plain ratio estimate / reference.
- **Per dataset**: the median shift over features, the share of features within 20 %, the share within 2-fold, and the Spearman rank correlation.
- **Depth bins**: below 1x, 1-3x, 3x or more.

For dog and human there is one feature per dataset, so no rank correlation.

## Results

### 1. Accuracy against the truth

![Simulated reads against the assembly truth](img/validation/sim_vs_truth.png)

*Left: D. melanogaster TEs, simulated reads, full data, all three assemblies. Middle: the median shift depends on the divergence cut-off used for the truth. Right: human AMY1A, full data. Dashed line: estimate = truth.*

*D. melanogaster*, full data (381 TE-assembly pairs with truth of at least 1 copy):

| Reads | Median shift | Within 20 % | Within 2-fold | Spearman |
|---|---|---|---|---|
| Simulated modern | -0.8 % | 75 % | 95 % | 0.95 |
| Simulated historic | -12.5 % | 49 % | 95 % | 0.91 |

The truth cut-off matters.
Recent copies attract reads. Old, diverged copies do not.

| Truth counts copies | Modern: median shift | Modern: within 20 % | Historic: median shift | Historic: within 20 % |
|---|---|---|---|---|
| up to 5 % diverged (366 pairs) | +28.3 % | 43 % | +10.6 % | 57 % |
| up to 10 % diverged (381) | -0.8 % | 75 % | -12.5 % | 49 % |
| up to 20 % diverged (391) | -15.0 % | 50 % | -30.4 % | 30 % |
| all copies (391) | -26.8 % | 26 % | -40.8 % | 16 % |

Two examples:

- INE-1 has 1,344-1,408 copies in the assemblies when all hits count, but only 28-35 within 10 % divergence. REVEAL estimates 3.8-5.8 copies from simulated modern reads.
- Q-element is overestimated in all three assemblies. Its truth is 0 (GCA_020141495.1) or 1 copy within 10 % divergence. REVEAL estimates 7.0-9.7 from simulated modern reads and 12.1-17.3 from simulated historic reads. Reads from related families may map to it. This was not tested.

Dog, *AMY2B*, simulated reads at 4.7x SCG depth or more (fractions 0.25-1):

| Assembly | Truth | Modern reads | Historic reads |
|---|---|---|---|
| Basenji | 2 | 1.89-2.04 | 1.91-1.99 |
| Boxer | 1 | 0.78-1.02 | 0.82-0.88 |

Human, *AMY1A*, full data, estimate / truth:

| Reads | Range over 6 samples | Median |
|---|---|---|
| Simulated, modern length | 0.90-1.00 | 0.98 |
| Simulated, ancient length + damage | 0.92-0.96 | 0.95 |
| Real 1000 Genomes reads | 0.62-0.82 | 0.69 |
| Real reads, chopped + damaged | 0.61-0.80 | 0.68 |

Simulated reads give the assembly count.
Real reads from the same six people give about 30 % less.
The difference holds for every sample.
Its cause was not tested.
Possible causes include the k-mer pre-filter, differences between real and simulated reads, and the truth count itself.

The two ancient human genomes give higher values than the published estimates.
Ust'-Ishim gives 5.28 copies (published 3).
Peștera Muierii 1 gives 6.00 copies (published 4).
These values are stable across fractions with the window median (Ust'-Ishim 4.86-5.12, Peștera Muierii 1 5.70-6.35).

### 2. Effect of short, damaged reads

![Chopped and damaged reads against the same modern reads](img/validation/chopped_vs_modern.png)

*Left: D. melanogaster TEs, the same modern reads before and after chopping and damage, full data. Right: median shift per sample.*

This test needs no assembly.
The chopped reads are the same molecules as the modern reads, only shorter and damaged.

| Organism | Shift, chopped + damaged vs modern (full data) |
|---|---|
| *D. melanogaster* (median over TEs) | -13.1 %, -12.3 %, -12.7 % |
| Dog *AMY2B* | +1.2 % (9.25 vs 9.13), +1.5 % (9.40 vs 9.25) |
| Human *AMY1A* | -1.4 % to -2.4 % (6 samples) |

In *D. melanogaster* the rank order of TEs is kept (Spearman 0.98 in all three samples).
97-99 % of TEs stay within 2-fold.
Simulated reads show the same pattern: -12.5 % for historic reads, -0.8 % for modern reads (section 1).

A likely reason: TE families have many diverged copies.
Short reads with damage map less often to a diverged copy.
*AMY2B* and *AMY1A* copies are nearly identical, so they lose few reads.
This explanation was not tested directly.

### 3. Effect of SCG depth, and the window median

![Copy-number shift against SCG depth](img/validation/depth_shift.png)

*Each fraction compared with the full data of the same read set. Orange circles: plain median (old). Blue squares: 250 bp window median. D. melanogaster: one point per read set (median over TEs). Dog and human: one point per read set and gene.*

**How the window-median numbers were made.**
The window-median values were not produced by running the new REVEAL code.
They were recomputed offline from the per-position depths in the `.so` files of the runs above.
The offline code uses the same rule as `REVEAL normalize --window 250` and `REVEAL covstats --window 250`.
SCG ends were trimmed by 100 bp, as in `normalize`.
Copy number = feature window median / median of the SCG window medians.
As a check, the offline plain median reproduced the REVEAL output (human: largest difference 0.005 copies, from rounding).

Median shift against the full data of the same reads (min to max over read sets):

| Organism | SCG depth | Read sets | Plain median (old) | 250 bp window median |
|---|---|---|---|---|
| *D. melanogaster* | below 1x | 4 | +2.8 to +94.0 % | -2.0 to +5.6 % |
| | 1-3x | 21 | -7.1 to +35.5 % | -6.6 to +6.7 % |
| | 3x or more | 35 | -3.1 to +10.6 % | -2.0 to +3.8 % |
| Dog *AMY2B* | below 1x | 5 | -37.8 to +112.9 % | -11.2 to +12.1 % |
| | 1-3x | 8 | -14.9 to +19.4 % | -3.7 to +12.4 % |
| | 3x or more | 9 | -3.2 to +6.3 % | -3.1 to +12.4 % |
| Human *AMY1A* | below 1x | 9 | -100 to +567 % | -32.2 to +11.4 % |
| | 1-3x | 38 | -100 to +19.0 % | -32.8 to +28.4 % |
| | 3x or more | 57 | -16.8 to +12.7 % | -14.9 to +7.6 % |

Share of *D. melanogaster* TEs within 20 % of the full-data value (lowest read set in each bin):

| SCG depth | Plain median | 250 bp window median |
|---|---|---|
| below 1x | 2 % | 94 % |
| 1-3x | 9 % | 89 % |
| 3x or more | 98 % | 98 % |

Notes:

- With the plain median, per-position depths at low coverage are small integers. The median then sticks to an integer, and copy numbers jump.
- A shift of -100 % means the plain median of the gene was 0.
- Dog and human values are single genes in single read sets. They are noisier than the *D. melanogaster* values, which are medians over 133 TEs.
- The dog maximum of +12.4 % at 3x or more is the simulated Basenji set at 4.9x. With the window median it gives 2.11 copies, against 1.82 at full data (truth 2).
- At full data the two statistics can differ by a few percent. Dog Clup05 gives 9.25 copies with the plain median and 8.73 with the window median.

**Against the truth**, at 3x SCG depth or more (median over read sets of the median shift):

| Reads | Plain median | 250 bp window median |
|---|---|---|
| *D. melanogaster*, simulated modern | -0.8 % | -1.0 % |
| *D. melanogaster*, simulated historic | -12.5 % | -13.2 % |
| Dog, simulated modern | -3.8 % | -4.4 % |
| Dog, simulated historic | -5.8 % | -4.7 % |

So the window median removes the low-depth bias and keeps the accuracy at normal depth.

**Ancient dogs.**
Their *AMY2B* values are below 1 copy, so they are not in the table above.
Values per fraction:

| Sample | SCG depth (x) | 0.70 | 1.05 | 3.55 | 7.20 | 14.70 |
|---|---|---|---|---|---|---|
| Clup02 | plain median | 0.00 | 0.95 | 0.28 | 0.56 | 0.54 |
| | window median | 0.39 | 0.58 | 0.50 | 0.59 | 0.53 |

| Sample | SCG depth (x) | 0.10 | 1.00 | 2.80 | 5.20 | 10.90 |
|---|---|---|---|---|---|---|
| Clup03 | plain median | 0.00 | 1.00 | 0.71 | 0.96 | 0.83 |
| | window median | 0.91 | 0.80 | 0.77 | 0.86 | 0.87 |

For a feature near one copy, the plain median is unstable even at 3.55x (0.28 vs 0.54 at full data).
The window median stays between 0.39 and 0.59 for Clup02 and between 0.77 and 0.91 for Clup03.

**The coverage guard with the window median.**
With the window median, the factor is 0 only if every SCG window is empty.
The two dog sets refused by the plain median give a factor above 0.
Offline, they give 10.26 and 10.32 copies of *AMY2B* (full data with the window median: 9.17 and 9.08).

### 4. Window size

![Window size sweep](img/validation/window_size.png)

*Left: worst median shift against the full data, per depth bin. Right: median shift against the truth for simulated reads at 3x or more. Solid: D. melanogaster. Dashed: dog. Dotted line: 250 bp.*

Window sizes from 50 to 1,000 bp were tested in the same way.

| Window (bp) | 50 | 100 | 150 | 200 | 250 | 350 | 500 | 750 | 1000 |
|---|---|---|---|---|---|---|---|---|---|
| *D. melanogaster* below 1x: worst shift vs full data (%) | 16.7 | 10.6 | 9.6 | 8.4 | 5.6 | 5.4 | 3.8 | 4.6 | 4.0 |
| Dog, 3x or more: median shift vs truth (%) | -4.4 | -4.8 | -5.4 | -5.2 | -4.7 | -6.8 | -9.0 | -8.2 | -11.0 |

- Small windows bring the low-depth bias back. Each window then holds few reads.
- Large windows move the dog estimate down against the truth. With few windows per SCG, repeats inside an SCG carry more weight.
- 250 bp is a compromise between the two.
- The dog curves are noisy, because each point is one gene.

Other statistics were also tried offline.
An interpolated median still failed below 1x (*D. melanogaster*: +15.1 to +27.4 %).
A plain mean was not used.
In *D. melanogaster* at full depth, an SCG factor from plain means was up to 1.11 times the median factor, because of repeats inside SCGs.

### 5. Thinning tests: source of the low-depth bias, and the 95 % interval

These tests use REVEAL with `--window 250` and the bootstrap interval (`cn_lo`, `cn_hi`) directly, not offline recomputation.
They use 13 samples: 5 dog samples with the *AMY2B* library (10-22x SCG depth) and 8 insect samples with a library of about 1,500 TEs (7-22x).
No BAM files were used.
Instead, reads were rebuilt from the coverage of each `.so` file: a read starts where coverage rises and ends where it drops.
The rebuilt reads give back the exact coverage.
A random fraction of them was kept (`docs/validation/thinning/thin.py`).
Only features at 0.5 copies or more at full data are counted.

Two tests were run.

- **All reads thinned** to 50, 20, 10, 5 and 2 %. The expected value is the full-data copy number.
- **Only SCG reads thinned** to 50, 20, 10, 5, 2 and 1 %. Feature reads stay as they are. The expected value is the full-data copy number divided by the fraction kept. Any deviation then comes from the SCG factor alone. This test ran with both the window median and the old plain median.

![All reads thinned](img/validation/thinning_all_reads.png)

*All reads thinned. Left: estimate divided by the full-data value, median per thinned sample. Right: share of features whose 95 % interval contains the full-data value.*

![Only SCG reads thinned](img/validation/thinning_scg_only.png)

*Only SCG reads thinned. Left: estimate divided by the expected value, median per thinned sample, window median and old plain median. Right: share of features whose 95 % interval contains the expected value (window median).*

Median shift over features, and the share of 95 % intervals that contain the expected value:

| SCG depth | All reads thinned: insect TEs | All reads thinned: dog *AMY2B* | Interval holds | SCG only: old median | SCG only: window median | Interval holds |
|---|---|---|---|---|---|---|
| below 0.5x | +29 % | +61 % | 83 % | +251 % | +63 % | 40 % |
| 0.5-1x | +10 % | +10 % | 92 % | +20 % | +14 % | 88 % |
| 1-3x | +5 % | +7 % | 96 % | +14 % | +7 % | 98 % |
| 3x or more | +2 % | -2 % | 98 % | +6 % | +1 % | 100 % |

The SCG-only test reaches much lower depths (down to 0.003x) than the all-reads test, so the rows below 0.5x are not comparable between the two.

**Where the bias comes from.**
At low depth, most 250 bp windows on an SCG hold 0, 1 or 2 reads.
The median of such sparse windows falls below the true mean depth.
So the SCG factor comes out too low.
Dividing by a factor that is too low pushes every copy number up.
Example: true SCG depth 0.5x, a TE with 10 copies at 5x.
If the factor is measured as 0.44x, the TE gets 5 / 0.44 = 11.4 copies, 13 % too high.
The TE itself is measured well, because its windows hold many reads.
The old plain median has the same problem, more strongly, because it sticks to whole numbers.

**Uniformly thin samples.**
When the whole sample is thin, features are thin too.
A feature near one copy is about as sparse as the SCGs.
Its own estimate is too low by about the same amount, and the two errors cancel.
A multi-copy feature is measured well, so nothing cancels the low factor.
Median shift for the insect TEs, by copy number at full data:

| SCG depth | Copies | Only SCG reads thinned | All reads thinned |
|---|---|---|---|
| 0.5-1x | 0.5-2 | +13.5 % | +6.7 % |
| | 2-5 | +13.5 % | +10.2 % |
| | 5-20 | +13.5 % | +11.3 % |
| | more than 20 | +13.5 % | +12.2 % |
| 1-3x | 0.5-2 | +6.7 % | +3.3 % |
| | more than 20 | +6.8 % | +6.5 % |
| 3x or more | all | +1.2 % | +1.8 to +2.7 % |

So a uniformly thin sample halves the bias for features near one copy, but multi-copy TEs keep almost all of it.
Samples at different depths can then differ by depth alone: at 0.5-1x a multi-copy TE reads about 10-12 % higher than at full depth.

**The 95 % interval.**
The interval resamples the windows of each feature and the SCGs.
It covers noise, not the downward error of the SCG factor.
It holds at 1x or more (96-100 %).
Below 1x it is too narrow, because the estimates are biased there.

**Rejecting low-depth samples.**
Below about 0.5x the SCG factor is too unreliable for copy numbers.
`REVEAL normalize` therefore rejects a sample whose raw SCG depth is below `--min-depth` (default 0.5).
It exits with status 1 and writes no normalized output.
Set `--min-depth 0` to keep such samples anyway.

**The coverage guard with the window median.**
The zero-factor guard alone would pass near-empty samples.
With the old plain median, it refused 29 of 91 SCG-only thinned runs.
With the window median it refused 2 of 91, and samples down to 0.003x SCG depth gave output, with copy numbers about 20 times too high.
The `--min-depth` rejection above closes this gap: those samples are below 0.5x and are refused.
REVEAL also logs a warning below 1x.

### SCG spread

At full data, the normalised SCG values differ little between SCGs.
The standard deviation over the 20 SCGs is 0.04-0.14 copies in *D. melanogaster* and 0.03-0.12 copies in dog.

## Limits

- **Truth is the assembly the reads came from.** It is not a population value. For *D. melanogaster* it depends on the divergence cut-off, and the 10 % cut-off was chosen after the results were seen.
- **Cross-mapping is under-represented** in the dog simulation and in all human sets. Only reads from the target regions and the SCGs were included. Reads from the rest of the genome could map to the features in a whole-genome run.
- **One feature per dataset** in dog and human. Single-gene results are noisy, and no rank correlation is possible.
- **Clean SCGs.** The *D. melanogaster* SCGs have few repeats. The window median and the plain median both fail if repeats or high-depth regions cover more than half of the windows of an SCG. This case was not tested.
- **Window-median results are offline.** They come from the `.so` files of runs with the plain median, not from runs of REVEAL with `--window 250`. The new code uses the same rule. The normalised `.so` file stores depths with two decimals, so values can differ slightly.
- **Human real reads** give *AMY1A* about 30 % below the assembly count. The cause is unknown.
- **Thinning tests use rebuilt reads.** Reads were rebuilt from coverage, not taken from BAM files. Read lengths are an approximation. Real subsampled reads may behave slightly differently.
- **Small sample numbers**: three historic and three modern *D. melanogaster* samples, two of each for dog, six modern and two ancient humans.

## Reproducing

### Figures and numbers on this page

```bash
pip install pandas matplotlib
python docs/validation/make_figures.py
```

The script reads the tables in `docs/validation/data/`.
It writes the four PNG files to `docs/img/validation/` and prints the numbers used on this page.

| File in `docs/validation/data/` | Content |
|---|---|
| `lowdepth_schemes.tsv` | per read set: median shift vs full data and vs truth, for the plain median, an interpolated median and window medians of 50-1,000 bp (*D. melanogaster*, dog) |
| `dmel_sim_vs_truth_cutoffs.tsv` | *D. melanogaster* simulated reads vs truth, all cut-offs and fractions |
| `dmel_sim_vs_truth.tsv`, `dog_sim_vs_truth.tsv` | simulated reads vs truth (10 % cut-off) per read set |
| `dmel_sim_vs_truth_per_te_f1.tsv` | *D. melanogaster* estimates and truths per TE, full data |
| `dog_sim_vs_truth_per_feature.tsv` | dog *AMY2B* estimates and truth per simulated read set |
| `dmel_chopped_vs_modern.tsv`, `dog_chopped_vs_modern.tsv` | chopped vs modern summaries per fraction |
| `chopped_vs_modern_per_feature_f1.tsv` | normalised estimates per feature, modern and chopped, full data |
| `dog_real_window_stats.tsv` | dog real reads: plain median and 250 bp window median per SCG and *AMY2B* |
| `dmel_scg_spread.tsv`, `dog_scg_spread.tsv` | spread of normalised SCG values |
| `hsap_estimates.tsv` | human estimates (plain median) and truth per read set and gene |
| `hsap_window_stats.tsv` | human: per-sequence plain median, interpolated median and window medians from the `.so` data |

### Thinning tests

```bash
docs/validation/thinning/run_thinning.sh <workdir> <sample>_coverage.tsv.gz ...
```

The input is the raw `.so` file of each sample (from `REVEAL bam2so`). The script thins the reads, runs `normalize` and `covstats`, and draws both figures. `plot_thinning.py` labels samples whose name starts with `Clup` as dog and all others as the insect TE library.

### The full validation

The read processing ran as Snakemake workflows outside this repository.
The steps are:

1. **Profiles.** Map historic reads to the reference and run mapDamage2. Keep the length distribution and `misincorporation.txt`.
2. **Simulated reads.** gargammel `fragSim` with the length distribution, then `deamSim -mapdamage <misincorporation.txt> double` for historic reads.
3. **Chopped reads** (`chop_reads.py`). For each modern read, draw a length from the historic distribution (at most the read length) and take a random substring. Then add damage with `deamSim`.
4. **Subsampling.** `seqkit sample -s 11 -p <fraction>`.
5. **Mapping and REVEAL.** `bwa-mem2 mem` to the feature library, `samtools sort`, then `REVEAL bam2so --mapqth 5`, `REVEAL normalize --end-distance 100 --exclude-quantile 25` and `REVEAL covstats`. Human: pastForward v2.2.0.
6. **Truth.** `rm_truth.py` (*D. melanogaster*, from RepeatMasker `.out` files). `dog_regions.py` (dog and human, from minimap2 PAF output with `-c --secondary=yes`).
7. **Summaries.** `analyse.py` writes the per-dataset tables. `normtest2.py` reads the `.so` files and writes the per-sequence medians and window medians. `lowdepth_schemes.py` turns these into `lowdepth_schemes.tsv`.

To test the current REVEAL directly, rerun step 5 with `--window 250` (the default) in both `normalize` and `covstats`, and `--window 0` for the old behaviour.

## Data sources

- *D. melanogaster* historic samples: Shpak et al. (19th-century Swedish samples). Modern Swedish samples DmelSTO11-14, -16, -17.
- Dog: Botigué et al. 2017 (Clup02, Clup03), modern Clup04 and Clup05.
- Human: 1000 Genomes 30x data; amylase haplotypes and GeneToCN estimates from Yilmaz et al. 2024 (Zenodo 13247145); Ust'-Ishim (ERR566093) and Peștera Muierii 1 (ERR5948289).
