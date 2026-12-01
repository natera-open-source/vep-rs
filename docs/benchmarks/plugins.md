# Plugin results for vep-rs 1.0.0

Plugin results of vep-rs 1.0.0: each supported plugin's agreement with Ensembl VEP, the plugins each tool reads, and wall time with each plugin.

## Agreement by plugin

Against Ensembl VEP 116.3, on the plugin tuple stated under [Method](method.md#plugins), for vep-rs v1.0.0 and fastVEP v0.6.2.

- A plugin verified on real data is scored on the genome-wide ClinVar dataset of the assembly and on the whole-genome population datasets its Data cell names, the row's counts summed over those datasets.
- TranscriptAnnotator is scored on its committed tables (`GRCh37-plugin-transcript-annotator` and `GRCh38-plugin-transcript-annotator` under `tests/golden/116/`).
- fastVEP's figure beside vep-rs's is its per-feature figure. `no such source` marks a plugin for which fastVEP has no counterpart.
- `not applied` names a documented class that would set a tuple of the row aside and is not applied, so the row states no adjusted F1.
- In a tuple table, Compared counts the tuples Ensembl VEP wrote, Written those the tool wrote and Matched those both wrote alike.

### GRCh38

**Adjusted F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AlphaMissense | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | not applied: `alphamissense_two_digit_transcript_version` |
| AncestralAllele | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| Blosum62 | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| Conservation | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| DosageSensitivity | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| Downstream | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| gnomADc | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| gnomADMt | ClinVar | 1.000000000 | no such source |
| GWAS | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| HGVSIntronOffset | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| LOEUF | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | 0.126768028 |
| LoFTEE | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| LoFtool | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| NearestExonJB | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| NMD | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| OpenTargets | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| pLI | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | 0.321598242 |
| REVEL | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | 0.141474058 |
| TSSDistance | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| UTRAnnotator | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| TranscriptAnnotator | committed table (4 sets) | 1.000000000 | no such source |

**Raw F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AlphaMissense | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999989386 | 0.678869469 |
| AncestralAllele | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| Blosum62 | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| Conservation | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| DosageSensitivity | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999999663 | no such source |
| Downstream | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.788623456 | no such source |
| gnomADc | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999974559 | no such source |
| gnomADMt | ClinVar | 1.000000000 | no such source |
| GWAS | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.992879519 | no such source |
| HGVSIntronOffset | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999989214 | no such source |
| LOEUF | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | 0.126768028 |
| LoFTEE | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.701568401 | no such source |
| LoFtool | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| NearestExonJB | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999998744 | no such source |
| NMD | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.997501109 | no such source |
| OpenTargets | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| pLI | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | 0.321598242 |
| REVEL | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.999615192 | 0.141474058 |
| TSSDistance | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 1.000000000 | no such source |
| UTRAnnotator | ClinVar, gnomAD v4.1 and 1000 Genomes high-coverage | 0.972638074 | no such source |
| TranscriptAnnotator | committed table (4 sets) | 1.000000000 | no such source |

**Tuples, vep-rs**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 182,213,448 | 182,217,316 | 182,213,448 |
| AncestralAllele | 9,601,363,499 | 9,601,363,499 | 9,601,363,499 |
| Blosum62 | 96,829,002 | 96,829,002 | 96,829,002 |
| Conservation | 9,867,420,929 | 9,867,420,929 | 9,867,420,929 |
| DosageSensitivity | 14,187,431,686 | 14,187,441,252 | 14,187,431,686 |
| Downstream | 10,273,147 | 10,339,334 | 8,127,743 |
| gnomADc | 15,951,642,432 | 15,952,454,100 | 15,951,642,432 |
| gnomADMt | 297,545 | 297,545 | 297,545 |
| GWAS | 47,507,412 | 46,907,131 | 46,871,133 |
| HGVSIntronOffset | 16,960,725,510 | 16,960,830,466 | 16,960,595,049 |
| LOEUF | 6,310,931,246 | 6,310,931,246 | 6,310,931,246 |
| LoFTEE | 22,020,844 | 21,991,124 | 15,438,703 |
| LoFtool | 6,140,527,244 | 6,140,527,244 | 6,140,527,244 |
| NearestExonJB | 445,543,072 | 445,543,287 | 445,542,620 |
| NMD | 2,074,273 | 2,074,368 | 2,069,137 |
| OpenTargets | 237,997,475 | 237,997,475 | 237,997,475 |
| pLI | 7,149,538,152 | 7,149,538,152 | 7,149,538,152 |
| REVEL | 15,521,504 | 15,509,567 | 15,509,565 |
| TSSDistance | 988,520,633 | 988,520,633 | 988,520,633 |
| UTRAnnotator | 128,606,861 | 128,571,747 | 125,070,853 |
| TranscriptAnnotator | 117 | 117 | 117 |

**Tuples, fastVEP per feature**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 182,213,448 | 350,983,024 | 180,985,403 |
| LOEUF | 6,310,931,246 | 7,814,639,134 | 895,335,349 |
| pLI | 7,149,538,152 | 7,343,677,336 | 2,330,496,309 |
| REVEL | 15,521,504 | 197,337,209 | 15,056,993 |

**fastVEP per allele**

| Plugin or source | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| AlphaMissense | 0.991301689 | not applied: `alphamissense_two_digit_transcript_version` |
| LOEUF | 0.152210361 | 0.152210361 |
| pLI | 0.336761589 | 0.336761589 |
| REVEL | 0.925996734 | 0.925996734 |

**Tuples, fastVEP per allele**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 13,936,401 | 13,986,606 | 13,840,062 |
| LOEUF | 359,558,712 | 437,456,820 | 60,657,011 |
| pLI | 398,673,174 | 402,874,742 | 134,965,275 |
| REVEL | 6,893,122 | 7,616,035 | 6,717,716 |

### GRCh37

**Adjusted F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AlphaMissense | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | not applied: `alphamissense_two_digit_transcript_version` |
| AncestralAllele | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| Blosum62 | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| DosageSensitivity | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| Downstream | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| gnomADc | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| HGVSIntronOffset | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| LOEUF | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | 0.372314461 |
| LoFTEE (synthetic conservation data) | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| LoFtool | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| NearestExonJB | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| NMD | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| pLI | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | 0.335975996 |
| REVEL | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | 0.491066649 |
| TSSDistance | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| UTRAnnotator | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| TranscriptAnnotator | committed table (1 set) | 1.000000000 | no such source |

**Raw F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AlphaMissense | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999898596 | 0.477551794 |
| AncestralAllele | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| Blosum62 | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999999933 | no such source |
| DosageSensitivity | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| Downstream | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.788773777 | no such source |
| gnomADc | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| HGVSIntronOffset | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999994243 | no such source |
| LOEUF | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | 0.372314461 |
| LoFTEE (synthetic conservation data) | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999789348 | no such source |
| LoFtool | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| NearestExonJB | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999984277 | no such source |
| NMD | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.998055310 | no such source |
| pLI | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | 0.335975996 |
| REVEL | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.999666140 | 0.491066649 |
| TSSDistance | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 1.000000000 | no such source |
| UTRAnnotator | ClinVar, gnomAD v2.1.1 and 1000 Genomes Phase 3 | 0.968206068 | no such source |
| TranscriptAnnotator | committed table (1 set) | 1.000000000 | no such source |

**Tuples, vep-rs**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 27,293,920 | 27,299,456 | 27,293,920 |
| AncestralAllele | 1,138,649,670 | 1,138,649,670 | 1,138,649,670 |
| Blosum62 | 14,821,388 | 14,821,386 | 14,821,386 |
| DosageSensitivity | 1,798,317,572 | 1,798,317,572 | 1,798,317,572 |
| Downstream | 1,461,951 | 1,471,823 | 1,157,042 |
| gnomADc | 13,255,991,683 | 13,255,991,683 | 13,255,991,683 |
| HGVSIntronOffset | 1,645,147,996 | 1,645,157,824 | 1,645,143,439 |
| LOEUF | 736,165,178 | 736,165,178 | 736,165,178 |
| LoFTEE (synthetic conservation data) | 4,296,635 | 4,295,751 | 4,295,288 |
| LoFtool | 772,751,242 | 772,751,242 | 772,751,242 |
| NearestExonJB | 48,368,874 | 48,370,079 | 48,368,716 |
| NMD | 318,050 | 318,041 | 317,427 |
| pLI | 896,438,668 | 896,438,668 | 896,438,668 |
| REVEL | 12,333,981 | 12,326,072 | 12,325,910 |
| TSSDistance | 125,704,335 | 125,704,335 | 125,704,335 |
| UTRAnnotator | 9,481,803 | 9,478,293 | 9,178,640 |
| TranscriptAnnotator | 18 | 18 | 18 |

**Tuples, fastVEP per feature**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 27,293,920 | 34,675,396 | 14,796,779 |
| LOEUF | 736,165,178 | 935,155,009 | 311,128,337 |
| pLI | 896,438,668 | 905,826,604 | 302,758,935 |
| REVEL | 12,333,981 | 36,325,361 | 11,947,490 |

**fastVEP per allele**

| Plugin or source | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| AlphaMissense | 0.698912693 | 0.699069738 |
| LOEUF | 0.503377599 | 0.503377599 |
| pLI | 0.343101860 | 0.343101860 |
| REVEL | 0.955212957 | 0.955212957 |

**Tuples, fastVEP per allele**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AlphaMissense | 8,724,832 | 4,785,153 | 4,721,150 |
| LOEUF | 159,738,518 | 185,596,881 | 86,917,052 |
| pLI | 173,189,135 | 175,943,079 | 59,893,956 |
| REVEL | 4,673,814 | 4,855,192 | 4,551,115 |

## Synthetic fixtures

Every row is marked synthetic: the plugin's data cannot be redistributed, so it is scored on the synthetic fixture of its assembly under `tests/golden/116/`, its counts summed over the fixture's reference sets. Each of fastVEP's rows is scored on 1 set of its fixture.

**Adjusted F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AVI (GRCh38) | synthetic fixture (1 set) | 1.000000000 | no such source |
| BayesDel (GRCh37) | synthetic fixture (1 set) | 1.000000000 | no such source |
| BayesDel (GRCh38) | synthetic fixture (1 set) | 1.000000000 | no such source |
| CADD (GRCh37) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| CADD (GRCh38) | synthetic fixture (4 sets) | 1.000000000 | no such source |
| CADD (structural variants) (GRCh38) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| ClinPred (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| ClinPred (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| dbNSFP (GRCh37) | synthetic fixture (5 sets) | 1.000000000 | 0.012578616 |
| dbNSFP (GRCh38) | synthetic fixture (9 sets) | 1.000000000 | 0.062717770 |
| dbscSNV (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| dbscSNV (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| MaxEntScan (GRCh37) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| MaxEntScan (GRCh38) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| PrimateAI (GRCh37) | synthetic fixture (1 set) | 1.000000000 | 1.000000000 |
| PrimateAI (GRCh38) | synthetic fixture (1 set) | 1.000000000 | 1.000000000 |
| SpliceAI (GRCh37) | synthetic fixture (4 sets) | 1.000000000 | 0.748815166 |
| SpliceAI (GRCh38) | synthetic fixture (4 sets) | 1.000000000 | 0.700000000 |
| SpliceVault (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| SpliceVault (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |

**Raw F1**

| Plugin or source | Data | vep-rs | fastVEP |
| --- | --- | --- | --- |
| AVI (GRCh38) | synthetic fixture (1 set) | 1.000000000 | no such source |
| BayesDel (GRCh37) | synthetic fixture (1 set) | 1.000000000 | no such source |
| BayesDel (GRCh38) | synthetic fixture (1 set) | 1.000000000 | no such source |
| CADD (GRCh37) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| CADD (GRCh38) | synthetic fixture (4 sets) | 1.000000000 | no such source |
| CADD (structural variants) (GRCh38) | synthetic fixture (3 sets) | 1.000000000 | no such source |
| ClinPred (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| ClinPred (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| dbNSFP (GRCh37) | synthetic fixture (5 sets) | 1.000000000 | 0.012578616 |
| dbNSFP (GRCh38) | synthetic fixture (9 sets) | 1.000000000 | 0.062717770 |
| dbscSNV (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| dbscSNV (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| MaxEntScan (GRCh37) | synthetic fixture (3 sets) | 0.995277957 | no such source |
| MaxEntScan (GRCh38) | synthetic fixture (3 sets) | 0.999236164 | no such source |
| PrimateAI (GRCh37) | synthetic fixture (1 set) | 1.000000000 | 1.000000000 |
| PrimateAI (GRCh38) | synthetic fixture (1 set) | 1.000000000 | 1.000000000 |
| SpliceAI (GRCh37) | synthetic fixture (4 sets) | 0.828009828 | 0.683982684 |
| SpliceAI (GRCh38) | synthetic fixture (4 sets) | 0.787272727 | 0.611650485 |
| SpliceVault (GRCh37) | synthetic fixture (2 sets) | 1.000000000 | no such source |
| SpliceVault (GRCh38) | synthetic fixture (2 sets) | 1.000000000 | no such source |

**Tuples, vep-rs**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| AVI (GRCh38) | 414 | 414 | 414 |
| BayesDel (GRCh37) | 118 | 118 | 118 |
| BayesDel (GRCh38) | 14 | 14 | 14 |
| CADD (GRCh37) | 708 | 708 | 708 |
| CADD (GRCh38) | 112 | 112 | 112 |
| CADD (structural variants) (GRCh38) | 120 | 120 | 120 |
| ClinPred (GRCh37) | 78 | 78 | 78 |
| ClinPred (GRCh38) | 14 | 14 | 14 |
| dbNSFP (GRCh37) | 697 | 697 | 697 |
| dbNSFP (GRCh38) | 4,670 | 4,670 | 4,670 |
| dbscSNV (GRCh37) | 188 | 188 | 188 |
| dbscSNV (GRCh38) | 1,376 | 1,376 | 1,376 |
| MaxEntScan (GRCh37) | 4,659 | 4,659 | 4,637 |
| MaxEntScan (GRCh38) | 14,401 | 14,401 | 14,390 |
| PrimateAI (GRCh37) | 88 | 88 | 88 |
| PrimateAI (GRCh38) | 11 | 11 | 11 |
| SpliceAI (GRCh37) | 2,266 | 2,618 | 2,022 |
| SpliceAI (GRCh38) | 2,090 | 2,310 | 1,732 |
| SpliceVault (GRCh37) | 189 | 189 | 189 |
| SpliceVault (GRCh38) | 245 | 245 | 245 |

**Tuples, fastVEP per feature**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| dbNSFP (GRCh37) | 88 | 230 | 2 |
| dbNSFP (GRCh38) | 126 | 448 | 18 |
| PrimateAI (GRCh37) | 88 | 88 | 88 |
| PrimateAI (GRCh38) | 11 | 11 | 11 |
| SpliceAI (GRCh37) | 103 | 128 | 79 |
| SpliceAI (GRCh38) | 95 | 111 | 63 |

**fastVEP per allele**

| Plugin or source | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| dbNSFP (GRCh37) | 0.105263158 | 0.105263158 |
| dbNSFP (GRCh38) | 0.500000000 | 0.500000000 |
| PrimateAI (GRCh37) | 1.000000000 | 1.000000000 |
| PrimateAI (GRCh38) | 1.000000000 | 1.000000000 |
| SpliceAI (GRCh37) | 0.625000000 | 0.677966102 |
| SpliceAI (GRCh38) | 0.612903226 | 0.666666667 |

**Tuples, fastVEP per allele**

| Plugin or source | Compared | Written | Matched |
| --- | --- | --- | --- |
| dbNSFP (GRCh37) | 16 | 22 | 2 |
| dbNSFP (GRCh38) | 38 | 34 | 18 |
| PrimateAI (GRCh37) | 11 | 11 | 11 |
| PrimateAI (GRCh38) | 11 | 11 | 11 |
| SpliceAI (GRCh37) | 32 | 32 | 20 |
| SpliceAI (GRCh38) | 31 | 31 | 19 |

## Plugins each tool reads

A tool reads a plugin when it writes at least one per-feature tuple of it. The counts are of the 31 plugins vep-rs supports; the plugins it does not port are not counted.

| Tool | Plugins read | Of |
| --- | --- | --- |
| vep-rs v1.0.0 | 31 | 31 |
| fastVEP v0.6.2 | 7 | 31 |

**Where each plugin is read**

| Tool | On ClinVar | On synthetic fixtures | On a committed table |
| --- | --- | --- | --- |
| vep-rs v1.0.0 | 20 | 10 | 1 |
| fastVEP v0.6.2 | 4 | 3 | 0 |

## Plugins not ported, by reason

The support table of [the plugins page](../plugins.md#support-table) lists 87 Ensembl VEP plugins; vep-rs does not port these 56.

| Reason | Plugins | Count |
| --- | --- | --- |
| removed from or absent from Ensembl VEP's release 116 collection, or resting on a retired resource | AVADA, CCDSFilter, CSN, DAS, FlagLRG, Gwava, GXA, HGVSReferenceBase, neXtProt, NonSynonymousFilter, PostGAP, RankFilter, RefSeqHGVS, RiboseqORFs, StructuralVariantOverlap, SubsetVCF | 16 |
| needing a live database, a web service or an external program | FATHMM, GeneSplicer, GO, LD, LocalID, LOVD, mutfunc, NearestGene, Paralogues, Phenotypes, PolyPhen_SIFT, ProtVar, SameCodon | 13 |
| data for GRCh37 only | CAPICE, FATHMM_MKL, FunMotifs, Geno2MP, MPC, MTR, VARITY | 7 |
| specialised data, rarely used | Enformer, IntAct, MaveDB, MechPredict, PhenotypeOrthologous, ReferenceQuality, satMutMPRA | 7 |
| writing files or reports, or rewriting or filtering output | DeNovo, Draw, G2P, ProteinSeqs, SingleLetterAA | 5 |
| commercial or restricted licence | GeneBe, Mastermind, PON_P2, PromoterAI | 4 |
| covered by something vep-rs has | Carol, Condel, EVE, SpliceRegion | 4 |
| Total |  | 56 |

<!-- plugin-wall-time: begin -->

## Wall time with each plugin

Seconds for one annotation run of the genome-wide ClinVar dataset of each assembly: 4,388,172 variants on GRCh37 and 4,398,127 variants on GRCh38. The engines timed are vep-rs v1.0.0 and Ensembl VEP 116.3. `Times faster` is Ensembl VEP's figure divided by vep-rs's, computed before either is rounded.

- A plugin's row is the run of the first row, `No plugin`, with that one plugin added.
- HGVSIntronOffset, which reads `--hgvs`, is added to the run under `--hgvs`.
- The 20 plugins timed are verified on real data, and the [Agreement by plugin](#agreement-by-plugin) tables score them on ClinVar.
- A plugin whose data cannot be redistributed is not timed, and neither is TranscriptAnnotator, which reads a table of the user's own.

### ARM (c9gd.8xlarge)

**GRCh37**

| Plugin | vep-rs (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 2.06 | 1,271.36 | 619x |
| No plugin, `--hgvs` | 6.30 | 1,586.09 | 252x |
| AlphaMissense | 41.89 | 1,380.81 | 33.0x |
| AncestralAllele | 6.24 | 1,444.06 | 231x |
| Blosum62 | 4.83 | 1,470.12 | 304x |
| DosageSensitivity | 8.85 | 1,544.92 | 175x |
| Downstream | 21.27 | 1,473.06 | 69.3x |
| gnomADc | 210.10 | 2,181.00 | 10.4x |
| HGVSIntronOffset | 13.75 | 1,547.11 | 113x |
| LOEUF | 186.11 | 1,650.07 | 8.9x |
| LoFtool | 8.49 | 1,433.72 | 169x |
| NearestExonJB | 11.39 | 1,497.79 | 131x |
| NMD | 4.40 | 1,457.15 | 331x |
| pLI | 9.13 | 1,493.46 | 164x |
| REVEL | 44.23 | 1,535.44 | 34.7x |
| TSSDistance | 4.10 | 1,472.09 | 359x |
| UTRAnnotator | 4.26 | 1,714.13 | 402x |

**GRCh38**

| Plugin | vep-rs (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 7.69 | 3,708.45 | 483x |
| No plugin, `--hgvs` | 23.88 | 4,222.00 | 177x |
| AlphaMissense | 47.26 | 3,746.75 | 79.3x |
| AncestralAllele | 15.92 | 3,460.03 | 217x |
| Blosum62 | 18.06 | 3,458.85 | 192x |
| Conservation | 16.65 | 5,626.90 | 338x |
| DosageSensitivity | 31.35 | 3,849.89 | 123x |
| Downstream | 70.50 | 3,858.43 | 54.7x |
| gnomADc | 80.84 | 4,869.35 | 60.2x |
| gnomADMt | 10.30 | 4,050.22 | 393x |
| GWAS | 12.13 | 4,079.26 | 336x |
| HGVSIntronOffset | 53.53 | 4,957.34 | 92.6x |
| LOEUF | 91.77 | 4,365.30 | 47.6x |
| LoFTEE | 1,085.49 | 10,141.20 | 9.3x |
| LoFtool | 29.83 | 3,638.60 | 122x |
| NearestExonJB | 41.71 | 3,705.35 | 88.8x |
| NMD | 15.12 | 4,000.75 | 265x |
| OpenTargets | 42.86 | 4,225.77 | 98.6x |
| pLI | 31.65 | 4,037.04 | 128x |
| REVEL | 50.19 | 4,108.96 | 81.9x |
| TSSDistance | 12.93 | 3,960.81 | 306x |
| UTRAnnotator | 13.38 | 3,722.67 | 278x |

### x86 (c8id.8xlarge)

**GRCh37**

| Plugin | vep-rs (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 3.07 | 1,026.69 | 334x |
| No plugin, `--hgvs` | 9.66 | 1,294.86 | 134x |
| AlphaMissense | 55.70 | 1,212.23 | 21.8x |
| AncestralAllele | 8.59 | 1,079.60 | 126x |
| Blosum62 | 8.33 | 1,081.77 | 130x |
| DosageSensitivity | 11.44 | 1,053.31 | 92.1x |
| Downstream | 50.39 | 1,100.73 | 21.8x |
| gnomADc | 238.68 | 2,206.56 | 9.2x |
| HGVSIntronOffset | 19.98 | 1,347.29 | 67.4x |
| LOEUF | 202.81 | 1,487.94 | 7.3x |
| LoFtool | 10.66 | 1,016.26 | 95.3x |
| NearestExonJB | 15.41 | 1,033.45 | 67.1x |
| NMD | 7.42 | 1,057.35 | 142x |
| pLI | 13.17 | 1,069.89 | 81.2x |
| REVEL | 55.63 | 1,191.70 | 21.4x |
| TSSDistance | 6.86 | 1,047.73 | 153x |
| UTRAnnotator | 6.47 | 1,248.34 | 193x |

**GRCh38**

| Plugin | vep-rs (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 9.99 | 3,516.17 | 352x |
| No plugin, `--hgvs` | 36.63 | 4,688.72 | 128x |
| AlphaMissense | 62.10 | 3,760.73 | 60.6x |
| AncestralAllele | 20.49 | 3,651.43 | 178x |
| Blosum62 | 24.97 | 3,625.24 | 145x |
| Conservation | 20.66 | 5,799.53 | 281x |
| DosageSensitivity | 39.41 | 3,727.71 | 94.6x |
| Downstream | 191.83 | 3,856.49 | 20.1x |
| gnomADc | 99.10 | 4,416.30 | 44.6x |
| gnomADMt | 14.24 | 3,541.59 | 249x |
| GWAS | 17.73 | 3,592.02 | 203x |
| HGVSIntronOffset | 77.89 | 5,103.18 | 65.5x |
| LOEUF | 99.78 | 4,068.43 | 40.8x |
| LoFTEE | 1,210.78 | 7,083.69 | 5.9x |
| LoFtool | 36.41 | 3,595.54 | 98.8x |
| NearestExonJB | 59.91 | 3,613.16 | 60.3x |
| NMD | 23.18 | 3,596.98 | 155x |
| OpenTargets | 51.80 | 4,057.12 | 78.3x |
| pLI | 39.05 | 3,570.55 | 91.4x |
| REVEL | 63.33 | 3,805.47 | 60.1x |
| TSSDistance | 19.05 | 3,524.43 | 185x |
| UTRAnnotator | 18.97 | 3,908.05 | 206x |

**Method**

- For a row and architecture both engines ran on one machine: `c9gd.8xlarge` (ARM Graviton5) or `c8id.8xlarge` (x86 Intel), 32 vCPU with local NVMe.
- Each engine ran with `--fork 16` and `--buffer_size 5000`.
- The timed span is the engine's process alone.
- vep-rs's figure is the median of 5 timed runs, after one discarded full run.
- Ensembl VEP's figure is one timed run.
- Ensembl VEP ran with `--stats_text`, as its concordance reference runs do, where the ClinVar rows of the release's [Wall time](current-release.md#wall-time) tables time it with `--no_stats`.
- Ensembl VEP ran LoFTEE's module with stand-ins for the MaxEntScan files it bundles, on its image with samtools added.
- Every timed run is in [`docs/concordance-provenance/plugin-walltime-v1.0.0.json`](../concordance-provenance/plugin-walltime-v1.0.0.json).

<!-- plugin-wall-time: end -->
