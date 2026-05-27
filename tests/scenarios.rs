//! End-to-end scenarios: small hand-crafted VCFs with known truth.
//!
//! Each scenario constructs one or more VCF strings, parses them through the
//! same code path as the CLI, runs `merge_calls`, and asserts the merged output
//! matches expectations. These complement the per-module unit tests by
//! exercising the full pipeline (parse -> resolve BNDs -> merge).

use std::io::Cursor;

use survivors::merge::{MergeOptions, MergedSv, merge_calls};
use survivors::record::{SvCall, parse_vcf_reader};
use survivors::sv_type::SvType;

const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=250000000>
##contig=<ID=chr2,length=250000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample
";

fn parse(vcf: &str) -> Vec<SvCall> {
    let (calls, _) = parse_vcf_reader(Cursor::new(vcf)).expect("parse should succeed");
    calls
}

fn merge(named_inputs: Vec<(&str, Vec<SvCall>)>, opts: &MergeOptions) -> Vec<MergedSv> {
    let owned: Vec<(String, Vec<SvCall>)> = named_inputs
        .into_iter()
        .map(|(n, c)| (n.to_string(), c))
        .collect();
    let (merged, _) = merge_calls(owned, opts);
    merged
}

// ---------------------------------------------------------------------------
// 1. Two callers agree on a DEL with slightly different breakpoints.
// ---------------------------------------------------------------------------
#[test]
fn two_callers_agree_on_del_merges_with_supp_2() {
    let caller_a = format!(
        "{HEADER}chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=1000\tGT\t0/1\n"
    );
    let caller_b = format!(
        "{HEADER}chr1\t1050\tB1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2030;SVLEN=980\tGT\t0/1\n"
    );

    let merged = merge(
        vec![("A", parse(&caller_a)), ("B", parse(&caller_b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1, "DELs should collapse into one record");
    assert_eq!(merged[0].support(2), 2);
    assert_eq!(merged[0].sv_type, SvType::Del);
}

// ---------------------------------------------------------------------------
// 2. Two callers report DELs too far apart — must remain separate.
// ---------------------------------------------------------------------------
#[test]
fn dels_too_far_apart_do_not_merge() {
    let a = format!(
        "{HEADER}chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=1000\tGT\t0/1\n"
    );
    let b = format!(
        "{HEADER}chr1\t5000\tB1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=6000;SVLEN=1000\tGT\t0/1\n"
    );

    let merged = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 2);
    assert!(merged.iter().all(|m| m.support(2) == 1));
}

// ---------------------------------------------------------------------------
// 3. Same coordinates, different SV type — must NOT merge by default.
// ---------------------------------------------------------------------------
#[test]
fn del_and_dup_at_same_locus_do_not_merge() {
    let a = format!(
        "{HEADER}chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=1000\tGT\t0/1\n"
    );
    let b = format!(
        "{HEADER}chr1\t1000\tB1\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=2000;SVLEN=1000\tGT\t0/1\n"
    );

    let merged = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 2);
}

// ---------------------------------------------------------------------------
// 4. DUP and INS at same locus — bridge with --bridge-dup-ins.
// ---------------------------------------------------------------------------
#[test]
fn dup_and_ins_only_merge_when_bridge_enabled() {
    let smoove = format!(
        "{HEADER}chr1\t1000\tS1\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=1500;SVLEN=500\tGT\t0/1\n"
    );
    let sniffles = format!(
        "{HEADER}chr1\t1010\tN1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=1010;SVLEN=500\tGT\t0/1\n"
    );

    let no_bridge = merge(
        vec![("smoove", parse(&smoove)), ("sniffles", parse(&sniffles))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(no_bridge.len(), 2, "no bridge -> stays separate");

    let with_bridge = merge(
        vec![("smoove", parse(&smoove)), ("sniffles", parse(&sniffles))],
        &MergeOptions {
            max_dist: 500,
            bridge_dup_ins: true,
            ..Default::default()
        },
    );
    assert_eq!(with_bridge.len(), 1);
    assert_eq!(with_bridge[0].support(2), 2);
}

// ---------------------------------------------------------------------------
// 5. One caller emits a BND that resolves to INV; the other reports a symbolic
//    INV. They should merge after BND classification.
// ---------------------------------------------------------------------------
#[test]
fn bnd_resolved_inv_merges_with_symbolic_inv() {
    // smoove-style head-to-head INV breakend at chr1:1000 with mate at 2000
    let bnd_caller = format!(
        "{HEADER}chr1\t1000\tE_1\tN\tN]chr1:2000]\t.\tPASS\tSVTYPE=BND;STRANDS=++;MATEID=E_2\tGT\t0/1\n\
         chr1\t2000\tE_2\tN\tN]chr1:1000]\t.\tPASS\tSVTYPE=BND;STRANDS=++;MATEID=E_1\tGT\t0/1\n"
    );
    let sym_caller = format!(
        "{HEADER}chr1\t1020\tI1\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=1980;SVLEN=960\tGT\t0/1\n"
    );

    let merged = merge(
        vec![("bnd", parse(&bnd_caller)), ("sym", parse(&sym_caller))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].sv_type, SvType::Inv);
    assert_eq!(merged[0].support(2), 2);
}

// ---------------------------------------------------------------------------
// 6. Manta-style novel insertion as BND with inserted sequence —
//    should classify as INS and merge with a symbolic INS at the same locus.
// ---------------------------------------------------------------------------
#[test]
fn bnd_with_inserted_sequence_merges_with_symbolic_ins() {
    let inserted = "ACGTACGTACGTACGT"; // 16 bp, above INS heuristic threshold
    let manta = format!(
        "{HEADER}chr1\t1000\tM1\tN\tN{inserted}[chr1:1001[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
    );
    let sniffles = format!(
        "{HEADER}chr1\t1005\tN1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=1005;SVLEN=16\tGT\t0/1\n"
    );

    let merged = merge(
        vec![("manta", parse(&manta)), ("sniffles", parse(&sniffles))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].sv_type, SvType::Ins);
    assert_eq!(merged[0].support(2), 2);
}

// ---------------------------------------------------------------------------
// 7. Mate-pair BNDs in a single input file: parser must collapse to one
//    SvCall, so the merger doesn't see two near-duplicate records.
// ---------------------------------------------------------------------------
#[test]
fn mate_pair_in_single_input_is_collapsed_at_parse() {
    let smoove = format!(
        "{HEADER}chr1\t1000\tev_1\tN\tN[chr2:5000[\t.\tPASS\tSVTYPE=BND;MATEID=ev_2\tGT\t0/1\n\
         chr2\t5000\tev_2\tN\t]chr1:1000]N\t.\tPASS\tSVTYPE=BND;MATEID=ev_1\tGT\t0/1\n"
    );
    let calls = parse(&smoove);
    assert_eq!(calls.len(), 1, "mate pair should collapse to one record");

    let merged = merge(
        vec![("smoove", calls)],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].sv_type, SvType::Tra);
}

// ---------------------------------------------------------------------------
// 8. Inter-chromosomal translocations from two callers at the same junction
//    should merge into a single TRA record.
// ---------------------------------------------------------------------------
#[test]
fn inter_chr_tra_merges_across_callers() {
    let a = format!("{HEADER}chr1\t1000\tA1\tN\tN[chr2:5000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n");
    let b = format!("{HEADER}chr1\t1050\tB1\tN\tN[chr2:5030[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n");
    let merged = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].sv_type, SvType::Tra);
    assert_eq!(merged[0].support(2), 2);
}

// ---------------------------------------------------------------------------
// 9. TRAs going to different mate chromosomes must NOT merge even if the
//    anchor coordinates are close.
// ---------------------------------------------------------------------------
#[test]
fn tras_to_different_mate_chroms_stay_separate() {
    let a = format!("{HEADER}chr1\t1000\tA1\tN\tN[chr2:5000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n");
    let b = format!("{HEADER}chr1\t1050\tB1\tN\tN[chr3:5000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n");
    let merged = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 2);
}

// ---------------------------------------------------------------------------
// 10. Strand requirement: same DEL coords, different STRANDS, should split
//     when --require-strand is set.
// ---------------------------------------------------------------------------
#[test]
fn require_strand_splits_calls_with_different_strands() {
    let a = format!(
        "{HEADER}chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;STRANDS=+-\tGT\t0/1\n"
    );
    let b = format!(
        "{HEADER}chr1\t1010\tB1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2010;STRANDS=-+\tGT\t0/1\n"
    );

    let lenient = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            require_strand_match: false,
            ..Default::default()
        },
    );
    assert_eq!(lenient.len(), 1);

    let strict = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            require_strand_match: true,
            ..Default::default()
        },
    );
    assert_eq!(strict.len(), 2);
}

// ---------------------------------------------------------------------------
// 11. Cross-chromosome DELs (impossible biology, but a data-integrity guard):
//     same start chr/pos, but END on different chr -> not the same event.
//     This guards against accidentally merging on POS alone.
// ---------------------------------------------------------------------------
#[test]
fn dels_on_different_chroms_do_not_merge() {
    let a = format!("{HEADER}chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n");
    let b = format!("{HEADER}chr2\t1000\tB1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n");
    let merged = merge(
        vec![("A", parse(&a)), ("B", parse(&b))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 2);
}

// ---------------------------------------------------------------------------
// 12. Two distinct events within one sample that fall close together —
//     they cluster together because pos is within max_dist of each other,
//     but the cluster has SUPP=1 (single sample).
//     Make sure --min-support 2 then drops it.
// ---------------------------------------------------------------------------
#[test]
fn within_sample_cluster_does_not_inflate_support() {
    let a = format!(
        "{HEADER}\
         chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n\
         chr1\t1100\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2050\tGT\t0/1\n"
    );
    let merged_supp1 = merge(
        vec![("A", parse(&a))],
        &MergeOptions {
            max_dist: 500,
            min_support: 1,
            ..Default::default()
        },
    );
    // both calls cluster into a single MergedSv, but support is 1 (one sample)
    assert_eq!(merged_supp1.len(), 1);
    assert_eq!(merged_supp1[0].support(1), 1);

    let merged_supp2 = merge(
        vec![("A", parse(&a))],
        &MergeOptions {
            max_dist: 500,
            min_support: 2,
            ..Default::default()
        },
    );
    assert_eq!(merged_supp2.len(), 0);
}

// ---------------------------------------------------------------------------
// 13. The bracket-form-vs-spec issue: a smoove-style intra-chr INV breakend
//     should classify as INV, not as DEL/DUP, even though the chromosomes
//     match — guarding against the C++ SURVIVOR coercion bug.
// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// 14. Length filter: --min-length drops short calls; TRAs pass through
//     because they have no length.
// ---------------------------------------------------------------------------
#[test]
fn min_length_filters_short_calls_but_keeps_tra() {
    let a = format!(
        "{HEADER}\
         chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=1030;SVLEN=30\tGT\t0/1\n\
         chr1\t2000\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2200;SVLEN=200\tGT\t0/1\n\
         chr1\t3000\tA3\tN\tN[chr2:5000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
    );
    let merged = merge(
        vec![("A", parse(&a))],
        &MergeOptions {
            max_dist: 500,
            min_length: 50,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 2, "30bp DEL dropped; 200bp DEL and TRA kept");
    assert!(merged.iter().any(|m| m.sv_type == SvType::Del));
    assert!(merged.iter().any(|m| m.sv_type == SvType::Tra));
}

#[test]
fn max_length_filters_long_calls() {
    let a = format!(
        "{HEADER}\
         chr1\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=1500;SVLEN=500\tGT\t0/1\n\
         chr1\t10000\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=20000;SVLEN=10000\tGT\t0/1\n"
    );
    let merged = merge(
        vec![("A", parse(&a))],
        &MergeOptions {
            max_dist: 500,
            max_length: Some(5000),
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].median_len(), Some(500));
}

// ---------------------------------------------------------------------------
// 15. Output ordering: merged records must be sorted by (chrom, pos).
// ---------------------------------------------------------------------------
#[test]
fn merged_records_are_sorted_by_chrom_then_pos() {
    // Deliberately out-of-order input
    let a = format!(
        "{HEADER}\
         chr2\t1000\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n\
         chr1\t9000\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=10000\tGT\t0/1\n\
         chr1\t1000\tA3\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n"
    );
    let merged = merge(
        vec![("A", parse(&a))],
        &MergeOptions {
            max_dist: 500,
            ..Default::default()
        },
    );
    assert_eq!(merged.len(), 3);
    let coords: Vec<(String, u64)> = merged
        .iter()
        .map(|m| (m.chrom.clone(), m.median_pos()))
        .collect();
    let mut sorted = coords.clone();
    sorted.sort();
    assert_eq!(coords, sorted, "output should be sorted by (chrom, pos)");
}

#[test]
fn intra_chr_bnd_with_inverted_form_classifies_as_inv() {
    let smoove = format!(
        "{HEADER}\
         chr1\t1000\tev_1\tN\tN]chr1:2000]\t.\tPASS\tSVTYPE=BND;STRANDS=++;MATEID=ev_2\tGT\t0/1\n\
         chr1\t2000\tev_2\tN\tN]chr1:1000]\t.\tPASS\tSVTYPE=BND;STRANDS=++;MATEID=ev_1\tGT\t0/1\n"
    );
    let calls = parse(&smoove);
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].sv_type, SvType::Inv);
}
