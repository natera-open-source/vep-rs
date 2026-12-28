kind: Fixed
area: Caches, reference FASTA and the cache tools

`vep-cache-builder` takes no protein FASTA record for a transcript whose CDS lines mark ribosomal slippage, so its rows read both residues from the genome.
