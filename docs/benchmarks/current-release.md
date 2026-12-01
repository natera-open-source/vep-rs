# Results for vep-rs 1.0.0

Results of vep-rs 1.0.0 on whole genomes: agreement with Ensembl VEP, wall time against Ensembl VEP and fastVEP, and structural variants.

## At a glance

- **Agreement:** adjusted F1 1.000000000 against Ensembl VEP 116.3 on all six whole-genome datasets ([tables](#agreement-with-ensembl-vep)).
- **Speed:** 278 to 440 times faster than Ensembl VEP 116.2 per population dataset ([tables](#wall-time)).
- **Against fastVEP v0.6.2:** 4.9 to 19.4 times faster per population dataset ([tables](#wall-time)).
- **Plugins:** adjusted F1 1.000000000 on each of the 31 supported plugins ([plugin results](plugins.md)).
- **How it was measured:** machines, datasets and protocol ([method](method.md)); the record behind each number ([provenance](provenance.md)).

The figures the paper reports stay as published ([the paper's figures](../published-figures.md)).

## The figure

![Five panels comparing vep-rs v1.0.0 and fastVEP v0.6.2 against Ensembl VEP 116.3: raw F1 per dataset, wall time per dataset and architecture, raw F1 per plugin, the plugins each tool reads and the ready-made Ensembl VEP caches checked.](../assets/comparison.png)

- (a) Raw F1 per dataset on a log(1 - F1) axis. A marker is its tool's adjusted F1, joined to the end of its bar by a line where the two differ. All six is the pool of the six whole-genome datasets, the ClinVar and the population datasets. On an F1 axis a value is a place, not a length: every bar starts at the left edge of its plot, left of where an F1 of 0 stands, and ends at the place of its F1. An F1 of exactly 1 is drawn where the axis reads 1, past a break in the axis line, and 67 of the 67 adjusted markers of vep-rs stand there.
- (b) Wall time per dataset and architecture. Circles are filled for ARM and open for x86. From left to right, the circles of every dataset and architecture are those of vep-rs, fastVEP and Ensembl VEP. A ClinVar line is the median of its runs, any other the sum of the medians of its dataset's separately timed parts (the record's methodology note: "a dataset's figure is the sum of its per-chromosome medians"). Each dataset, or each separately timed part of one, is timed in 1 run for Ensembl VEP, against 5 for vep-rs and fastVEP. Ensembl VEP's wall times are Ensembl VEP 116.2's figures, carried forward from the earlier reference generation. The concordance panels compare against Ensembl VEP 116.3's output.
- (c) Raw F1 per plugin: plugins verified on real data; TranscriptAnnotator on its committed table; plugins whose data cannot be redistributed on synthetic fixtures, marked synthetic. The bar is each tool's per-feature raw F1 and the marker its tool's adjusted F1, as in (a). A cross marks a plugin for which the comparator has no counterpart ("no such source"). fastVEP has a figure on 14 of the 58 rows, its marker on 12 of them, and a cross (no such source) on 44. vep-rs's adjusted F1 is exactly 1 on 58 of the 58 rows. LoFTEE's reference ran with stand-ins for the MaxEntScan files its module bundles, on the Ensembl VEP image with samtools added.
- (d) The plugins each tool reads: vep-rs 31 and fastVEP 7. Counts are of the 31 plugins vep-rs supports, of Ensembl VEP's 87. Plugins vep-rs does not port are not counted; the plugin results page lists them by reason.
- (e) The ready-made Ensembl VEP caches that are exact, of those checked: 34,289 of 34,289. The bar counts the caches on which vep-rs's output reads exact on the genome check's generated input, of those checked against the stored output of Ensembl VEP 116.3. By set, exact of checked: species caches 1,286 of 1,286, bacterial and archaeal genomes 31,289 of 31,289, fungal and protist collection genomes 1,625 of 1,625 and human pangenome assemblies 89 of 89. fastVEP v0.6.2's documentation says that its gene models come from a GFF3 file and that it reads no Ensembl VEP transcript cache, so it has no counterpart in this panel, where a cross stands in its row.

## Agreement with Ensembl VEP

Against Ensembl VEP 116.3. A population dataset is scored per chromosome and its shards pooled; each ClinVar release is one genome-wide file. The per-chromosome tables are in the [provenance records](provenance.md#records). The tools are vep-rs v1.0.0 and fastVEP v0.6.2.

**Adjusted F1**

| Dataset | vep-rs | fastVEP |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 1.000000000 | 0.999998155 |
| gnomAD v2.1.1 (GRCh37) | 1.000000000 | 0.992171814 |
| 1000 Genomes Phase 3 (GRCh37) | 1.000000000 | 0.992739048 |
| 1000 Genomes high-coverage (GRCh38) | 1.000000000 | 0.999998351 |
| ClinVar (GRCh37) | 1.000000000 | 0.994842832 |
| ClinVar (GRCh38) | 1.000000000 | 0.999990961 |
| All six (GRCh37 and GRCh38) | 1.000000000 | 0.999220767 |

**Raw F1**

| Dataset | vep-rs | fastVEP |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 0.999998742 | 0.999997730 |
| gnomAD v2.1.1 (GRCh37) | 0.999998870 | 0.992171351 |
| 1000 Genomes Phase 3 (GRCh37) | 0.999996784 | 0.992738862 |
| 1000 Genomes high-coverage (GRCh38) | 0.999990580 | 0.999998124 |
| ClinVar (GRCh37) | 0.999911749 | 0.994836380 |
| ClinVar (GRCh38) | 0.999885970 | 0.999982066 |
| All six (GRCh37 and GRCh38) | 0.999996637 | 0.999220253 |

**Tuples, vep-rs**

Compared counts the tuples Ensembl VEP wrote, and Matched those the tool wrote alike.

| Dataset | Compared | Matched |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,550,744 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 885,663,901 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 286,648,556 |
| 1000 Genomes high-coverage (GRCh38) | 905,822,094 | 905,820,986 |
| ClinVar (GRCh37) | 33,483,881 | 33,480,926 |
| ClinVar (GRCh38) | 125,572,619 | 125,558,300 |
| All six (GRCh37 and GRCh38) | 11,838,755,797 | 11,838,723,413 |

**Tuples each tool wrote**

| Dataset | vep-rs | fastVEP |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,562,823 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 889,340,923 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 287,915,532 |
| 1000 Genomes high-coverage (GRCh38) | 905,836,944 | 905,822,094 |
| ClinVar (GRCh37) | 33,483,881 | 33,742,985 |
| ClinVar (GRCh38) | 125,572,619 | 125,572,619 |
| All six (GRCh37 and GRCh38) | 11,838,770,647 | 11,843,956,976 |

**Tuples, fastVEP**

| Dataset | Compared | Matched |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,541,024 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 880,554,964 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 285,196,507 |
| 1000 Genomes high-coverage (GRCh38) | 905,822,094 | 905,820,395 |
| ClinVar (GRCh37) | 33,483,881 | 33,439,866 |
| ClinVar (GRCh38) | 125,572,619 | 125,570,367 |
| All six (GRCh37 and GRCh38) | 11,838,755,797 | 11,832,123,123 |

**Variants and shards**

| Dataset | Variants | Shards |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 759,336,320 | 24 |
| gnomAD v2.1.1 (GRCh37) | 261,942,336 | 23 |
| 1000 Genomes Phase 3 (GRCh37) | 84,805,772 | 25 |
| 1000 Genomes high-coverage (GRCh38) | 73,554,796 | 23 |
| ClinVar (GRCh37) | 4,388,172 | 1 |
| ClinVar (GRCh38) | 4,398,127 | 1 |
| All six (GRCh37 and GRCh38) | 1,188,425,523 | 97 |

**fastVEP without `--exclude-readthrough --exclude-artifact`**

| Dataset | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| ClinVar (GRCh37) | 0.994836380 | 0.994842832 |
| ClinVar (GRCh38) | 0.997611376 | 0.997620229 |

**fastVEP without `--exclude-readthrough --exclude-artifact`, tuples**

| Dataset | Written | Matched |
| --- | --- | --- |
| ClinVar (GRCh37) | 33,742,985 | 33,439,866 |
| ClinVar (GRCh38) | 126,169,408 | 125,570,355 |

F1 is deterministic per binary and independent of architecture.

## Wall time

Seconds: a population dataset as the sum of its per-chromosome medians, each ClinVar release as its whole-file median. Times faster is the other tool's time divided by vep-rs's, taken only where both were measured under this protocol. All four population datasets hold 1,179,639,224 variants. [Method](method.md#timing) states the protocol and the machines.

In the third table of each architecture the largest cell is vep-rs's largest chromosome of the dataset, or the whole file for ClinVar. With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.

### ARM (c9gd.8xlarge)

**Against Ensembl VEP 116.2**

| Dataset | vep-rs (s) | Ensembl VEP 116.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 581 | 255,394 | 440x |
| gnomAD v2.1.1 (GRCh37) | 206 | 88,002 | 427x |
| 1000 Genomes Phase 3 (GRCh37) | 18 | 7,209 | 406x |
| 1000 Genomes high-coverage (GRCh38) | 39 | 15,817 | 410x |
| ClinVar (GRCh37) | 2.22 | 719.22 | 324x |
| ClinVar (GRCh38) | 8.91 | 2,543.75 | 285x |
| All four population datasets (GRCh37 and GRCh38) | 843 | 366,422 | 434x |

**Against fastVEP v0.6.2**

| Dataset | vep-rs (s) | fastVEP v0.6.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 581 | 4,981 | 8.6x |
| gnomAD v2.1.1 (GRCh37) | 206 | 3,995 | 19.4x |
| 1000 Genomes Phase 3 (GRCh37) | 18 | 112 | 6.3x |
| 1000 Genomes high-coverage (GRCh38) | 39 | 194 | 5.0x |
| ClinVar (GRCh37) | 2.22 | 6.89 | 3.1x |
| ClinVar (GRCh38) | 8.91 | 12.99 | 1.5x |
| All four population datasets (GRCh37 and GRCh38) | 843 | 9,281 | 11.0x |

**vep-rs on its largest chromosome**

| Dataset | Largest cell | Median (s) | P5 to P95 (s) |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | chromosome 2 | 54.33 | 54.27 to 54.41 |
| gnomAD v2.1.1 (GRCh37) | chromosome 2 | 17.13 | 16.98 to 17.33 |
| 1000 Genomes Phase 3 (GRCh37) | chromosome 2 | 1.46 | 1.45 to 1.48 |
| 1000 Genomes high-coverage (GRCh38) | chromosome 1 | 3.30 | 3.28 to 3.31 |
| ClinVar (GRCh37) | whole file | 2.22 | 1.96 to 2.48 |
| ClinVar (GRCh38) | whole file | 8.91 | 7.22 to 9.64 |

### x86 (c8id.8xlarge)

**Against Ensembl VEP 116.2**

| Dataset | vep-rs (s) | Ensembl VEP 116.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 817 | 265,212 | 324x |
| gnomAD v2.1.1 (GRCh37) | 374 | 103,809 | 278x |
| 1000 Genomes Phase 3 (GRCh37) | 22 | 7,039 | 321x |
| 1000 Genomes high-coverage (GRCh38) | 53 | 17,660 | 331x |
| ClinVar (GRCh37) | 2.85 | 837.80 | 294x |
| ClinVar (GRCh38) | 9.99 | 3,093.35 | 310x |
| All four population datasets (GRCh37 and GRCh38) | 1,267 | 393,720 | 311x |

**Against fastVEP v0.6.2**

| Dataset | vep-rs (s) | fastVEP v0.6.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 817 | 6,038 | 7.4x |
| gnomAD v2.1.1 (GRCh37) | 374 | 4,340 | 11.6x |
| 1000 Genomes Phase 3 (GRCh37) | 22 | 142 | 6.5x |
| 1000 Genomes high-coverage (GRCh38) | 53 | 263 | 4.9x |
| ClinVar (GRCh37) | 2.85 | 9.71 | 3.4x |
| ClinVar (GRCh38) | 9.99 | 17.92 | 1.8x |
| All four population datasets (GRCh37 and GRCh38) | 1,267 | 10,783 | 8.5x |

**vep-rs on its largest chromosome**

| Dataset | Largest cell | Median (s) | P5 to P95 (s) |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | chromosome 2 | 74.57 | 74.33 to 75.15 |
| gnomAD v2.1.1 (GRCh37) | chromosome 2 | 31.02 | 30.86 to 31.75 |
| 1000 Genomes Phase 3 (GRCh37) | chromosome 2 | 1.73 | 1.68 to 1.83 |
| 1000 Genomes high-coverage (GRCh38) | chromosome 2 | 4.57 | 4.44 to 4.71 |
| ClinVar (GRCh37) | whole file | 2.85 | 2.84 to 2.94 |
| ClinVar (GRCh38) | whole file | 9.99 | 9.37 to 11.48 |

- **All of gnomAD v4.1:** 759,336,320 variants, 24 chromosomes: 581 s on one ARM machine, 817 s on x86.
- **Against vep-rs v0.6.0:** vep-rs v1.0.0's summed per-chromosome medians divided by vep-rs v0.6.0's; a figure below 1 is a shorter wall time for vep-rs v1.0.0 ([how both were timed](method.md#vep-rs-releases-compared)).
  - gnomAD v4.1, 1.01x on ARM and 1.04x on x86
  - gnomAD v2.1.1, 1.00x on ARM and 0.99x on x86
  - 1000 Genomes Phase 3, 1.00x on ARM and 1.00x on x86
  - 1000 Genomes high-coverage, 1.02x on ARM and 1.02x on x86
- **fastVEP without `--exclude-readthrough --exclude-artifact`:** its ClinVar whole-file medians are 6.81 s (GRCh37) and 12.98 s (GRCh38) on ARM and 9.69 s (GRCh37) and 17.74 s (GRCh38) on x86.

## Structural variants

The structural-variant per-VCF sets (16 files per assembly, the files' counts pooled), against Ensembl VEP 116.3. fastVEP v0.6.2's rows are its scoring against the same reference, its adjusted figure differing from its raw one where the documented classes reach its rows (GRCh37 and GRCh38; GRCh37 and GRCh38 without `--exclude-readthrough --exclude-artifact`).

**Adjusted F1**

| File set | vep-rs | fastVEP |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 1.000000000 | 0.991030253 |
| SV per-VCF (16 files) GRCh38 | 1.000000000 | 0.993078943 |

**Raw F1**

| File set | vep-rs | fastVEP |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.962209462 | 0.990714674 |
| SV per-VCF (16 files) GRCh38 | 0.904240533 | 0.992731811 |

**Tuples, vep-rs**

| File set | Compared | Matched |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 317,047 | 315,037 |
| SV per-VCF (16 files) GRCh38 | 1,455,318 | 1,442,317 |

**Tuples each tool wrote**

| File set | vep-rs | fastVEP |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 337,773 | 314,164 |
| SV per-VCF (16 files) GRCh38 | 1,734,800 | 1,445,542 |

**Tuples, fastVEP**

| File set | Compared | Matched |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 317,047 | 312,675 |
| SV per-VCF (16 files) GRCh38 | 1,455,318 | 1,439,888 |

**fastVEP without `--exclude-readthrough --exclude-artifact`**

| File set | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.990714674 | 0.991030253 |
| SV per-VCF (16 files) GRCh38 | 0.991225274 | 0.991571366 |

**fastVEP without `--exclude-readthrough --exclude-artifact`, tuples**

| File set | Written | Matched |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 314,164 | 312,675 |
| SV per-VCF (16 files) GRCh38 | 1,449,844 | 1,439,835 |

The released version on `c9gd.8xlarge` and `c8id.8xlarge`, 16 files per assembly run as 16 processes: a start-up-bound regime, excluded from every speed-up on this page. With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.

**Wall time, ARM (c9gd.8xlarge)**

| File set | vep-rs (s) | P5 to P95 (s) |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.57 | 0.57 to 0.60 |
| SV per-VCF (16 files) GRCh38 | 1.50 | 1.48 to 1.59 |

**Wall time, x86 (c8id.8xlarge)**

| File set | vep-rs (s) | P5 to P95 (s) |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.97 | 0.93 to 0.99 |
| SV per-VCF (16 files) GRCh38 | 2.30 | 2.22 to 2.32 |

<!-- readme-section: Why vep-rs | fragments: benchmarks/current-release.md -->
