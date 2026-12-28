// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! A substitution on a RefSeq model whose protein is made by ribosomal
//! slippage, read through the `vep` binary on a cache that `vep-cache-builder`
//! writes from the model's GFF3 lines, the genome and the RefSeq protein FASTA.
//!
//! The GFF3 marks the slip with `exception=ribosomal slippage` and two CDS
//! lines that overlap by one base (PEG10, a -1 shift) or leave one base out
//! (OAZ1, a +1 shift). Ensembl VEP's GFF reader reads neither: it stores the
//! translation of the transcript's genomic coding sequence as the peptide
//! (`BaseGXF.pm:719-764`), so both residues of a row come from the genomic
//! frame (`TranscriptVariationAllele.pm:742-770`). The protein FASTA record is
//! in the slipped frame past the slip, so the build sets aside the record of a
//! transcript the mark names, and the reference residue is the genome's as
//! well. Ensembl VEP 116.3, run with
//! `--gff` on the same RefSeq release, writes `p.Ser605Tyr` on NM_015068.3 and
//! `p.Arg146=` and `p.Arg144=` on NM_004152.3 and NM_001301020.1.
//!
//! The fixture `fixtures/gff3-ribosomal-slippage/` holds the models, the
//! genome around them and the three proteins (its README names their source).

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::process::Stdio;

mod common;

/// The fixture directory.
fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/gff3-ribosomal-slippage")
        .join(name)
}

/// The two substitutions, at GRCh38 `7:94665370` and `19:2271925`, at their
/// places on the fixture's two sequences, which open at `7:94656001` and
/// `19:2269001`.
const RECORDS: &str = "##fileformat=VCFv4.2\n\
                       #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                       7\t9370\tpeg10\tC\tA\t.\t.\t.\n\
                       19\t2925\toaz1\tC\tA\t.\t.\t.\n";

/// The GRCh38 cache of release 116 that the cache builder writes into `dir`
/// from the fixture's GFF3, genome and protein FASTA, by the library calls its
/// binary makes for such a build: a protein FASTA makes it a build of the
/// cache's content (`builder::is_cache_content`).
fn cache_built_with_the_proteins(dir: &Path) -> PathBuf {
    use vep_cache_builder::{builder, fasta, gff3 as model, info};

    let genome = vep_fasta::IndexedFasta::from_path(fixture("genome.fa")).unwrap();
    let proteins = fasta::parse_protein_fasta(&fixture("proteins.fa")).unwrap();
    let names = model::SequenceNames::of_fasta(&genome, Some("GRCh38"));
    let file = fixture("model.gff3");
    let genes = model::parse_gff3(&file, model::Reading::EnsemblCache, &names).unwrap();
    let codon_tables = builder::codon_tables(&genes, None, &HashMap::new(), &names).unwrap();
    let cache = dir.join("json_cache");
    let sources = builder::BuildSources {
        protein_sequences: Some(&proteins),
        prediction_data: None,
        genome_fasta: Some(&genome),
        gtf_tags: None,
        core_dumps: None,
    };
    let stats = builder::build_cache(&genes, &file, &cache, &sources, &codon_tables).unwrap();
    info::CacheInfoJson::new(
        "homo_sapiens",
        "GRCh38",
        116,
        &stats,
        None,
        BTreeMap::new(),
        None,
    )
    .write(&cache)
    .unwrap();
    vep_core::cache_manifest::CacheManifest::write(&cache).unwrap();
    cache
}

/// `(Feature, Consequence, Protein_position, Amino_acids, Codons, HGVSp)` of
/// every row of the two records, in output order. The tab output writes the
/// `=` of an HGVSp as `%3D`, as Ensembl VEP's does.
fn rows(dir: &Path) -> Vec<[String; 6]> {
    let input = dir.join("records.vcf");
    std::fs::write(&input, RECORDS).unwrap();
    let out = dir.join("out.txt");
    let output = common::isolated_vep(dir)
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(&out)
        .arg("--json_cache")
        .arg(cache_built_with_the_proteins(dir))
        .arg("--fasta")
        .arg(fixture("genome.fa"))
        .args(["--assembly", "GRCh38", "--offline", "--hgvs"])
        .args(["--force_overwrite", "--no_stats", "--no_headers", "--quiet"])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::fs::read_to_string(&out)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let c: Vec<&str> = line.split('\t').collect();
            let hgvsp = c[13]
                .split(';')
                .find_map(|kv| kv.strip_prefix("HGVSp="))
                .unwrap_or("-");
            [c[4], c[6], c[9], c[10], c[11], hgvsp].map(str::to_string)
        })
        .collect()
}

#[test]
fn both_residues_of_a_slipped_protein_come_from_the_genomic_frame() {
    let dir = tempfile::tempdir().unwrap();
    let expected = [
        [
            "NM_015068.3",
            "missense_variant",
            "605",
            "S/Y",
            "tCc/tAc",
            "NP_055883.2:p.Ser605Tyr",
        ],
        [
            "NM_001301020.1",
            "synonymous_variant",
            "144",
            "R",
            "Cgg/Agg",
            "NP_001287949.1:p.Arg144%3D",
        ],
        [
            "NM_004152.3",
            "synonymous_variant",
            "146",
            "R",
            "Cgg/Agg",
            "NP_004143.1:p.Arg146%3D",
        ],
    ]
    .map(|row| row.map(str::to_string));
    assert_eq!(rows(dir.path()), expected);
}
