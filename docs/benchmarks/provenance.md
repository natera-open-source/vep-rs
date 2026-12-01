# Where each number comes from

Every value of the results pages is recorded in a file under `docs/concordance-provenance/`: the records, what each holds, and how to reproduce the figures.

## Records

One row a record of [the results](current-release.md) and [the plugin results](plugins.md). The plugin wall times have a record of their own, linked [under their tables](plugins.md#wall-time-with-each-plugin).

| Record | Holds | File |
| --- | --- | --- |
| Release | The ClinVar and structural-variant cells, the per-column field agreement, the compiler and build inputs of the measured binaries, the reference sets, the same-day comparison against v0.6.0, and the whole-genome concordance per chromosome | [`docs/concordance-provenance/2026-11-24-release-v1.0.0.json`](../../docs/concordance-provenance/2026-11-24-release-v1.0.0.json) |
| Population | Every chromosome's wall-time median, P5 and P95 for all three engines, with the 5 wall times behind vep-rs's and fastVEP's, and fastVEP's concordance per chromosome; fastVEP ran with `--exclude-readthrough --exclude-artifact` | [`docs/concordance-provenance/2026-11-24-population-v1.0.0.json`](../../docs/concordance-provenance/2026-11-24-population-v1.0.0.json) |
| fastVEP concordance | fastVEP v0.6.2's ClinVar and structural-variant figures with `--exclude-readthrough --exclude-artifact`, scored on the same Ensembl VEP output with the same comparator, cache and reference, the same classes set aside | [`docs/concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2.json`](../../docs/concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2.json) |
| fastVEP concordance, no extra flags | fastVEP v0.6.2's ClinVar and structural-variant figures without `--exclude-readthrough --exclude-artifact`, scored on the same Ensembl VEP output with the same comparator, cache and reference, the same classes set aside | [`docs/concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2-no-extra-args.json`](../../docs/concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2-no-extra-args.json) |
| Comparator wall time | The comparators' ClinVar wall times, measured on the same classes as vep-rs under the same protocol; fastVEP ran with `--exclude-readthrough --exclude-artifact` | [`docs/concordance-provenance/2026-11-24-comparator-walltime-v1.0.0.json`](../../docs/concordance-provenance/2026-11-24-comparator-walltime-v1.0.0.json) |
| Comparator wall time, no extra flags | fastVEP v0.6.2's ClinVar wall times without `--exclude-readthrough --exclude-artifact`, on the same classes and number of machines per cell as its times with them | [`docs/concordance-provenance/2026-11-24-comparator-walltime-v1.0.0-no-extra-args.json`](../../docs/concordance-provenance/2026-11-24-comparator-walltime-v1.0.0-no-extra-args.json) |
| Plugins | Every plugin's tuple counts per engine, assembly and dataset or fixture reference set, the Ensembl VEP references they were scored against, each tool's version, binaries and arguments, the plugins each tool reads and the plugins not ported, by reason | [`docs/concordance-provenance/2026-11-24-plugins-v1.0.0.json`](../../docs/concordance-provenance/2026-11-24-plugins-v1.0.0.json) |
| Release v0.6.0 | vep-rs v0.6.0's own record, with the figures it published | [`docs/concordance-provenance/2026-11-19-release-v0.6.0.json`](../../docs/concordance-provenance/2026-11-19-release-v0.6.0.json) |
| Population v0.6.0 | vep-rs v0.6.0's whole-genome measurement | [`docs/concordance-provenance/2026-11-19-population-v0.6.0.json`](../../docs/concordance-provenance/2026-11-19-population-v0.6.0.json) |

## Reproducing the figures

1. `scripts/concordance/run_clone_measurement.sh` re-measures the ClinVar and structural-variant cells on your own machines.
2. `scripts/concordance/run_concordance.sh` times both engines on a directory of your own VCFs.
3. [scripts/README.md](../../scripts/README.md#reproducing-the-published-concordance) is the runbook for reproducing the concordance numbers.
