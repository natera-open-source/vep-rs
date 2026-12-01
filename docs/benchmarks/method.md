# How the results were measured

How the current release's results were measured: the machines, the datasets, the timing protocol, the scoring and what the adjusted F1 sets aside.

The results are on [the results page](current-release.md) and [the plugin results page](plugins.md). [The provenance page](provenance.md) lists the record behind each number.

## Machines

- **vep-rs and fastVEP** ran the population datasets on `c9gd.8xlarge` (ARM Graviton5) and `c8id.8xlarge` (x86 Intel), 32 vCPU with local NVMe. These are the newest available class per architecture (Graviton5 against 8th-generation Intel).
- **Ensembl VEP 116.2's figures** are its single reference run per chromosome of the same inputs under the same protocol, on `c9gd.8xlarge` and `c8id.8xlarge` (the same processors with 64 GiB). They are carried forward from the earlier reference generation. The concordance tables compare against Ensembl VEP 116.3's output.
- **gnomAD v4.1 chromosomes 1, 2 and 3** are the exception: Ensembl VEP ran them on a larger class, over the standard class's 64 GiB.
  - ARM: `c9gd.12xlarge`, 48 vCPU / 96 GiB; peak memory 77.9, 76.4 and 80.2 GiB.
  - x86: `c8id.12xlarge`, 48 vCPU / 96 GiB; peak memory 73.2, 75.7 and 77.3 GiB.
- **The ClinVar rows** are the released version's whole-file medians on `c9gd.8xlarge` and `c8id.8xlarge`. The comparators' times on them were measured on the same classes under the same protocol: fastVEP v0.6.2 as the median over 5 machines and Ensembl VEP 116.2 as one machine's timed run.
- **The structural-variant sets** ran the released version on the same two classes, 16 files per assembly as 16 processes. That is a start-up-bound regime, excluded from every speed-up.

## Datasets

- **Four population datasets**, 1,179,639,224 variants in all: gnomAD v4.1 (GRCh38), gnomAD v2.1.1 (GRCh37), 1000 Genomes Phase 3 (GRCh37) and 1000 Genomes high-coverage (GRCh38). The speed figures cover all of them under one protocol.
- **Two genome-wide ClinVar releases**, one on each assembly. With the four population datasets they are the six whole-genome datasets of the concordance figures: 1,188,425,523 variants, 11,838,755,797 annotation tuples, 11,838,723,413 matched, against Ensembl VEP 116.3.
- **Structural variants**: the per-VCF sets, 16 files per assembly, the files' counts pooled.

A population dataset is scored per chromosome and its shards pooled; each ClinVar release is one genome-wide file.

## Timing

- **Protocol.** For vep-rs and fastVEP, a cell is the median of 5 independent machine measurements on both architectures, with `--fork 16` on sites-only inputs. For Ensembl VEP it is its reference run per chromosome on the population datasets and, on ClinVar, a timed run on the same classes.
- **Each measurement** runs on a fresh instance after a discarded warmup, whose output is flushed and deleted before the timed run.
- **A dataset's figure** is the sum of its per-chromosome medians for a population dataset and the whole-file median for a ClinVar release. The speed figures are those sums at 16 threads, over 5 machines for vep-rs and fastVEP and over Ensembl VEP's one reference run per chromosome.
- **Times faster** is a tool's time divided by vep-rs's, taken only where both were measured under this protocol.
- **P5 and P95.** With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.
- **Peak memory.** Each release page on the [Releases](https://github.com/natera-open-source/vep-rs/releases) page states each dataset's peak RSS per architecture beside its wall time. That figure is the largest per-chromosome median of the release measurement, and the README's Peak memory row is the largest of them. Where the release measured it, the page also states the peak of a whole genome annotated as one input file. [Installation](../getting-started/installation.md#memory) states what a run holds in memory and how the figure grows with the chromosomes one input file touches.

## Scoring

- **Terms.** A variant is one VCF record. A tuple is one output row reduced to its Location, Allele, Feature, Feature_type and Consequence set. F1 pools a dataset's chromosomes by summed counts.
- **Concordance.** One run per dataset of a build of the released version, against Ensembl VEP 116.3's output on the same inputs, with the same comparator, cache and reference FASTA. F1 is deterministic per binary and independent of architecture.
- **fastVEP v0.6.2** was scored on the same Ensembl VEP output, with the same comparator, cache and reference and the same classes set aside. Its rows state its own tuple counts.
- **fastVEP's flags.** It was run with `--exclude-readthrough --exclude-artifact`, the two flags its documentation gives for a run comparable with a run on Ensembl VEP's cache. The results page also states its ClinVar and structural-variant figures without them.

## Adjusted F1

The adjusted F1 sets aside only the documented cases where Ensembl VEP's own output is wrong, or where the two engines represent a record differently. Each case is traced to the mechanism in Ensembl VEP's source and reproducible from the record ([intended divergences](../intended-divergences.md)).

- The tuples it sets aside are the documented classes of that page. Every tuple outside those classes is matched.
- vep-rs's remaining disagreements with Ensembl VEP are therefore deliberate, documented corrections rather than defects.
- fastVEP's adjusted figure differs from its raw one where the documented classes reach its rows. They reach every whole-genome row of its tables: the six datasets, their pool, and both ClinVar rows without `--exclude-readthrough --exclude-artifact`.

## HGVS scope

HGVS notation is outside every F1 above.

## Plugins

- **The plugin tuple** is one populated plugin field of one output row: its Location, Allele, Feature, field name and value.
- **Raw and adjusted F1.** Raw F1 compares a plugin's tuples as the two engines wrote them. Adjusted F1 sets aside the tuples of the documented classes of [intended divergences](../intended-divergences.md) and nothing else. The plugin results state the tuple counts behind each F1.
- **Equal numbers.** Two numbers are equal when they differ by at most 0.000001 of the larger of the two and by at most 0.000001 outright, both conditions. The record also counts the values that are equal under that rule and differ as text.

The 31 plugins vep-rs supports are scored, each on the data its kind allows:

- **A plugin verified on real data**: on the genome-wide ClinVar dataset of each assembly it supports and on the whole-genome population datasets of that assembly its row names, with the publishers' files. The row's counts are summed over those datasets.
- **A plugin whose data cannot be redistributed**: on the synthetic fixtures under `tests/golden/116/`. Each such row is marked synthetic and scored on every reference set of its fixture.
- **TranscriptAnnotator**, which reads a table of the user's own: on the committed table of the documented layout.
- **LoFTEE.** The Ensembl VEP reference ran LoFTEE's module with stand-ins for the MaxEntScan files it bundles, splice predictions off, on the Ensembl VEP image with samtools added.
- **Plugins that vep-rs does not port** are not counted; [Plugins not ported, by reason](plugins.md#plugins-not-ported-by-reason) lists them.

fastVEP v0.6.2 ran twice, on databases it built from the data Ensembl VEP read:

- **Its commands.** `run plugins: --output-format tab --exclude-readthrough --exclude-artifact --sa-dir <databases>/plugins` and `run pli: --output-format tab --exclude-readthrough --exclude-artifact --sa-dir <databases>/pli`.
- **Its data.** For its rows not marked synthetic, the publishers' files: REVEL from the publisher's comma-separated archive, LOEUF and pLI from the constraint tables the plugins read. For its rows marked synthetic, the same synthetic fixtures.
- **No counterpart.** A plugin for which fastVEP has no counterpart is marked "no such source".
- **Two figures a row.** fastVEP attaches a value to an allele and writes it on every feature of that allele. Its rows therefore state a per-feature figure, on the tuple above, and a per-allele figure, on the tuple without the Feature.
- **A class not applied.** Where a documented class that is not applied would set a tuple of one of fastVEP's rows aside, the row states no adjusted F1 and names the class in its place.

## vep-rs releases compared

- **Re-scored.** vep-rs v0.6.0 was re-scored against the same Ensembl VEP 116.3 reference (`previous_release_concordance`). On four datasets vep-rs v1.0.0 matches fewer tuples than that re-scoring:
  - ClinVar GRCh37: 33,480,926 against 33,481,512, 586 fewer;
  - ClinVar GRCh38: 125,558,300 against 125,560,727, 2,427 fewer;
  - SV per-VCF (16 files) GRCh37: 315,037 against 315,565, 528 fewer;
  - SV per-VCF (16 files) GRCh38: 1,442,317 against 1,444,384, 2,067 fewer.
- **Timed.** vep-rs v0.6.0's archived binaries were timed on the four population datasets on the same day as vep-rs v1.0.0, on the same instance classes and with the same number of machines per cell (`previous_release_wall_time`). [Wall time](current-release.md#wall-time) states the ratios.
