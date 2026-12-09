kind: Added
area: Caches, reference FASTA and the cache tools

`vep-cache-builder --prediction-db <path>` reads the SIFT and PolyPhen matrices from the `PolyPhen_SIFT.db` of an Ensembl VEP installation, which covers the RefSeq peptides Ensembl's MySQL server lacks. For a RefSeq GFF3 the build also needs `--fasta` with a RefSeq protein FASTA (`>NP_… pep transcript:NM_…`); without it the Ensembl FASTA is downloaded, no transcript finds its record and the cache carries no matrices.
