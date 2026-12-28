# Ribosomal slippage fixture

Three RefSeq models whose protein is made by ribosomal slippage, with the genome around
them and their proteins. `gff3_ribosomal_slippage_one_frame.rs` builds a cache from them
and annotates one substitution on each gene.

The files hold public NCBI RefSeq data for GRCh38.p14, fetched on 2026-12-28:

- `genome.fa` and `genome.fa.fai` hold two sequences. `7` is `NC_000007.14:94656001-94670000`
  and `19` is `NC_000019.10:2269001-2274000`, each fetched with E-utilities `efetch`
  (`db=nuccore`, `rettype=fasta`). Their positions are those of the slices, so GRCh38
  `7:94665370` is `7:9370` here and `19:2271925` is `19:2925`.
- `model.gff3` holds the NCBI GFF3 lines of the `gene`, `mRNA`, `exon` and `CDS` rows of
  NM_015068.3 (PEG10) and of NM_004152.3 and NM_001301020.1 (OAZ1). Their sequence
  identifiers are renamed to `7` and `19`, and their coordinates are moved onto the slices.
  The CDS lines carry `exception=ribosomal slippage`: PEG10's two lines overlap by one base,
  and OAZ1's leave one base out.
- `proteins.fa` holds NP_055883.2, NP_004143.1 and NP_001287949.1, fetched with `efetch`
  (`db=protein`). Each header is rewritten as `>NP_… pep transcript:NM_…`, the form the
  cache builder reads.
