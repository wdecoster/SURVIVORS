use std::collections::HashMap;
use std::io::{self, Write};

use crate::record::SvCall;
use crate::sv_type::SvType;

#[derive(Debug, Clone)]
pub struct MergeOptions {
    pub max_dist: u64,
    pub require_strand_match: bool,
    pub bridge_dup_ins: bool,
    pub min_support: usize,
    pub min_length: u64,
    pub max_length: Option<u64>,
}

impl Default for MergeOptions {
    fn default() -> Self {
        Self {
            max_dist: 500,
            require_strand_match: false,
            bridge_dup_ins: false,
            min_support: 1,
            min_length: 0,
            max_length: None,
        }
    }
}

fn passes_length_filter(call: &SvCall, opts: &MergeOptions) -> bool {
    match call.sv_len {
        None => true,
        Some(l) => {
            if l < opts.min_length {
                return false;
            }
            if let Some(max) = opts.max_length
                && l > max
            {
                return false;
            }
            true
        }
    }
}

#[derive(Debug)]
pub struct MergedSv {
    pub chrom: String,
    pub end_chrom: String,
    pub sv_type: SvType,
    pub members: Vec<(usize, SvCall)>,
}

impl MergedSv {
    pub fn supporting_samples(&self, n_samples: usize) -> Vec<bool> {
        let mut v = vec![false; n_samples];
        for (idx, _) in &self.members {
            if *idx < n_samples {
                v[*idx] = true;
            }
        }
        v
    }

    pub fn support(&self, n_samples: usize) -> usize {
        self.supporting_samples(n_samples)
            .iter()
            .filter(|x| **x)
            .count()
    }

    pub fn median_pos(&self) -> u64 {
        let mut xs: Vec<u64> = self.members.iter().map(|(_, c)| c.pos).collect();
        xs.sort_unstable();
        xs[xs.len() / 2]
    }

    pub fn median_end(&self) -> u64 {
        let mut xs: Vec<u64> = self.members.iter().map(|(_, c)| c.end_pos).collect();
        xs.sort_unstable();
        xs[xs.len() / 2]
    }

    pub fn median_len(&self) -> Option<u64> {
        let mut xs: Vec<u64> = self.members.iter().filter_map(|(_, c)| c.sv_len).collect();
        if xs.is_empty() {
            return None;
        }
        xs.sort_unstable();
        Some(xs[xs.len() / 2])
    }
}

#[derive(Debug, Hash, PartialEq, Eq, Clone)]
struct GroupKey {
    chrom: String,
    end_chrom: String,
    sv_type: SvType,
    strands: Option<(char, char)>,
}

fn merge_type(t: SvType, opts: &MergeOptions) -> SvType {
    if opts.bridge_dup_ins {
        match t {
            SvType::Dup | SvType::Ins => SvType::Ins,
            other => other,
        }
    } else {
        t
    }
}

fn make_group_key(call: &SvCall, opts: &MergeOptions) -> GroupKey {
    GroupKey {
        chrom: call.chrom.clone(),
        end_chrom: call.end_chrom.clone(),
        sv_type: merge_type(call.sv_type, opts),
        strands: if opts.require_strand_match {
            call.strands
        } else {
            None
        },
    }
}

fn calls_overlap(a: &SvCall, b: &SvCall, max_dist: u64) -> bool {
    a.pos.abs_diff(b.pos) < max_dist && a.end_pos.abs_diff(b.end_pos) < max_dist
}

pub fn merge_calls(
    inputs: Vec<(String, Vec<SvCall>)>,
    opts: &MergeOptions,
) -> (Vec<MergedSv>, Vec<String>) {
    let n_samples = inputs.len();
    let sample_names: Vec<String> = inputs.iter().map(|(n, _)| n.clone()).collect();

    let mut groups: HashMap<GroupKey, Vec<(usize, SvCall)>> = HashMap::new();
    for (sample_idx, (_, calls)) in inputs.into_iter().enumerate() {
        for c in calls {
            if !passes_length_filter(&c, opts) {
                continue;
            }
            let key = make_group_key(&c, opts);
            groups.entry(key).or_default().push((sample_idx, c));
        }
    }

    let mut merged: Vec<MergedSv> = Vec::new();
    for (key, mut members) in groups {
        members.sort_by_key(|(_, c)| (c.pos, c.end_pos));
        let clusters = cluster_within_group(members, opts.max_dist);
        for cluster in clusters {
            let support = cluster
                .iter()
                .map(|(i, _)| *i)
                .collect::<std::collections::HashSet<_>>()
                .len();
            if support >= opts.min_support {
                merged.push(MergedSv {
                    chrom: key.chrom.clone(),
                    end_chrom: key.end_chrom.clone(),
                    sv_type: key.sv_type,
                    members: cluster,
                });
            }
        }
    }

    merged.sort_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a.median_pos().cmp(&b.median_pos()))
    });

    let _ = n_samples;
    (merged, sample_names)
}

#[derive(Debug, Default, Clone)]
pub struct MergeSummary {
    pub sample_names: Vec<String>,
    pub total: usize,
    pub by_type_supp: HashMap<(SvType, usize), usize>,
    pub by_type_suppvec: HashMap<(SvType, String), usize>,
}

pub fn summarize(merged: &[MergedSv], sample_names: &[String]) -> MergeSummary {
    let n = sample_names.len();
    let mut s = MergeSummary {
        sample_names: sample_names.to_vec(),
        total: merged.len(),
        ..Default::default()
    };
    for m in merged {
        let supp_vec: String = m
            .supporting_samples(n)
            .iter()
            .map(|b| if *b { '1' } else { '0' })
            .collect();
        let supp = supp_vec.chars().filter(|c| *c == '1').count();
        *s.by_type_supp.entry((m.sv_type, supp)).or_insert(0) += 1;
        *s.by_type_suppvec.entry((m.sv_type, supp_vec)).or_insert(0) += 1;
    }
    s
}

pub fn print_summary<W: Write>(s: &MergeSummary, mut w: W) -> io::Result<()> {
    let n = s.sample_names.len();
    writeln!(w, "[SURVIVORS merge] summary")?;
    writeln!(w, "  inputs ({n}):")?;
    for (i, name) in s.sample_names.iter().enumerate() {
        writeln!(w, "    [{i}] {name}")?;
    }
    writeln!(w, "  merged records: {}", s.total)?;

    let types_in_use = {
        let mut t: Vec<SvType> = s.by_type_supp.keys().map(|(t, _)| *t).collect();
        t.sort_by_key(|t| format!("{t}"));
        t.dedup();
        t
    };

    writeln!(w)?;
    writeln!(w, "  by SV type x support count:")?;
    write!(w, "    {:<6}", "type")?;
    for k in 1..=n {
        write!(w, "  SUPP={k:<3}")?;
    }
    writeln!(w, "  total")?;
    for t in &types_in_use {
        write!(w, "    {:<6}", format!("{t}"))?;
        let mut total = 0usize;
        for k in 1..=n {
            let c = s.by_type_supp.get(&(*t, k)).copied().unwrap_or(0);
            total += c;
            write!(w, "  {c:>7}")?;
        }
        writeln!(w, "  {total:>5}")?;
    }

    if n == 2 {
        writeln!(w)?;
        writeln!(
            w,
            "  by SV type x exclusive support (counts under a sample name = records found only by that input; \"shared\" = found by both):"
        )?;
        let a = &s.sample_names[0];
        let b = &s.sample_names[1];
        let wa = a.len().max(5);
        let wb = b.len().max(5);
        writeln!(
            w,
            "    {:<6}  {:>wa$}  {:>wb$}  {:>6}",
            "type",
            a,
            b,
            "shared",
            wa = wa,
            wb = wb
        )?;
        for t in &types_in_use {
            let only_a = s
                .by_type_suppvec
                .get(&(*t, "10".into()))
                .copied()
                .unwrap_or(0);
            let only_b = s
                .by_type_suppvec
                .get(&(*t, "01".into()))
                .copied()
                .unwrap_or(0);
            let both = s
                .by_type_suppvec
                .get(&(*t, "11".into()))
                .copied()
                .unwrap_or(0);
            writeln!(
                w,
                "    {:<6}  {only_a:>wa$}  {only_b:>wb$}  {both:>6}",
                format!("{t}"),
                wa = wa,
                wb = wb
            )?;
        }
    } else if n > 2 {
        writeln!(w)?;
        writeln!(w, "  by SV type x SUPP_VEC ({n}-input breakdown):")?;
        let mut keys: Vec<_> = s.by_type_suppvec.iter().collect();
        keys.sort_by(|a, b| {
            format!("{}", a.0.0)
                .cmp(&format!("{}", b.0.0))
                .then_with(|| a.0.1.cmp(&b.0.1))
        });
        for ((t, vec), n) in keys {
            writeln!(w, "    {t:<6}  {vec}  {n}")?;
        }
    }

    Ok(())
}

pub fn write_vcf<W: Write>(
    writer: &mut W,
    merged: &[MergedSv],
    sample_names: &[String],
) -> io::Result<()> {
    write_header(writer, sample_names)?;
    for (i, m) in merged.iter().enumerate() {
        write_record(writer, m, sample_names, i)?;
    }
    Ok(())
}

fn write_header<W: Write>(writer: &mut W, sample_names: &[String]) -> io::Result<()> {
    writeln!(writer, "##fileformat=VCFv4.2")?;
    writeln!(writer, "##source=SURVIVORS")?;
    writeln!(writer, "##ALT=<ID=DEL,Description=\"Deletion\">")?;
    writeln!(writer, "##ALT=<ID=DUP,Description=\"Duplication\">")?;
    writeln!(writer, "##ALT=<ID=INV,Description=\"Inversion\">")?;
    writeln!(writer, "##ALT=<ID=INS,Description=\"Insertion\">")?;
    writeln!(writer, "##ALT=<ID=BND,Description=\"Breakend\">")?;
    writeln!(
        writer,
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End coordinate\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length of the SV\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Mate chromosome\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SUPP,Number=1,Type=Integer,Description=\"Number of input samples supporting this call\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description=\"Support vector (one bit per input sample)\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=ID,Number=1,Type=String,Description=\"Original variant ID in the contributing input\">"
    )?;
    write!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    )?;
    for n in sample_names {
        write!(writer, "\t{n}")?;
    }
    writeln!(writer)?;
    Ok(())
}

fn write_record<W: Write>(
    writer: &mut W,
    m: &MergedSv,
    sample_names: &[String],
    index: usize,
) -> io::Result<()> {
    let n_samples = sample_names.len();
    let supp_vec: String = m
        .supporting_samples(n_samples)
        .iter()
        .map(|b| if *b { '1' } else { '0' })
        .collect();
    let supp = supp_vec.chars().filter(|c| *c == '1').count();
    let pos = m.median_pos();
    let end = m.median_end();
    let len = m.median_len();

    let alt = format_alt(m, pos, end);
    let id = format!("SURVIVORS_{index}");

    write!(
        writer,
        "{}\t{}\t{}\tN\t{}\t.\tPASS\t",
        m.chrom, pos, id, alt
    )?;
    let mut info = format!("SVTYPE={};", m.sv_type);
    if m.chrom == m.end_chrom {
        info.push_str(&format!("END={end};"));
    } else {
        info.push_str(&format!("CHR2={};END={};", m.end_chrom, end));
    }
    if let Some(l) = len {
        info.push_str(&format!("SVLEN={l};"));
    }
    info.push_str(&format!("SUPP={supp};SUPP_VEC={supp_vec}"));
    write!(writer, "{info}\tGT:ID")?;

    let mut per_sample: Vec<(String, String)> = (0..n_samples)
        .map(|_| ("./.".to_string(), ".".to_string()))
        .collect();
    for (sidx, c) in &m.members {
        if *sidx < n_samples {
            per_sample[*sidx] = (c.genotype.clone(), c.id.clone());
        }
    }
    for (gt, oid) in &per_sample {
        write!(writer, "\t{gt}:{oid}")?;
    }
    writeln!(writer)?;
    Ok(())
}

fn format_alt(m: &MergedSv, _pos: u64, end: u64) -> String {
    match m.sv_type {
        SvType::Tra | SvType::Bnd => format!("N[{}:{}[", m.end_chrom, end),
        SvType::Del => "<DEL>".to_string(),
        SvType::Dup => "<DUP>".to_string(),
        SvType::Inv => "<INV>".to_string(),
        SvType::Ins => "<INS>".to_string(),
        SvType::Cnv => "<CNV>".to_string(),
    }
}

fn cluster_within_group(members: Vec<(usize, SvCall)>, max_dist: u64) -> Vec<Vec<(usize, SvCall)>> {
    let mut clusters: Vec<Vec<(usize, SvCall)>> = Vec::new();
    for (idx, call) in members.into_iter() {
        let mut matched: Option<usize> = None;
        for (ci, cluster) in clusters.iter().enumerate().rev() {
            let max_pos_in_cluster = cluster.iter().map(|(_, c)| c.pos).max().unwrap_or(0);
            if call.pos.saturating_sub(max_pos_in_cluster) >= max_dist
                && max_pos_in_cluster.saturating_sub(call.pos) >= max_dist
            {
                continue;
            }
            if cluster
                .iter()
                .any(|(_, c)| calls_overlap(c, &call, max_dist))
            {
                matched = Some(ci);
                break;
            }
        }
        match matched {
            Some(ci) => clusters[ci].push((idx, call)),
            None => clusters.push(vec![(idx, call)]),
        }
    }
    clusters
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(chrom: &str, pos: u64, end: u64, t: SvType, sample_id: &str) -> SvCall {
        SvCall {
            chrom: chrom.to_string(),
            pos,
            end_chrom: chrom.to_string(),
            end_pos: end,
            sv_type: t,
            sv_len: Some(end.abs_diff(pos)),
            strands: None,
            genotype: "0/1".to_string(),
            id: sample_id.to_string(),
            original_alt: String::new(),
            quality: None,
        }
    }

    #[test]
    fn merges_two_close_dels() {
        let a = vec![call("chr1", 1000, 2000, SvType::Del, "a")];
        let b = vec![call("chr1", 1100, 2050, SvType::Del, "b")];
        let opts = MergeOptions {
            max_dist: 500,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), a), ("B".into(), b)], &opts);
        assert_eq!(merged.len(), 1);
        assert_eq!(merged[0].members.len(), 2);
    }

    #[test]
    fn does_not_merge_when_too_far() {
        let a = vec![call("chr1", 1000, 2000, SvType::Del, "a")];
        let b = vec![call("chr1", 5000, 6000, SvType::Del, "b")];
        let opts = MergeOptions {
            max_dist: 500,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), a), ("B".into(), b)], &opts);
        assert_eq!(merged.len(), 2);
    }

    #[test]
    fn does_not_merge_different_types() {
        let a = vec![call("chr1", 1000, 2000, SvType::Del, "a")];
        let b = vec![call("chr1", 1000, 2000, SvType::Dup, "b")];
        let opts = MergeOptions {
            max_dist: 500,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), a), ("B".into(), b)], &opts);
        assert_eq!(merged.len(), 2);
    }

    #[test]
    fn bridges_dup_and_ins_when_enabled() {
        let mut a_call = call("chr1", 1000, 1000, SvType::Ins, "a");
        a_call.sv_len = Some(500);
        let b = vec![call("chr1", 1050, 1050, SvType::Dup, "b")];
        let opts = MergeOptions {
            max_dist: 500,
            bridge_dup_ins: true,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), vec![a_call]), ("B".into(), b)], &opts);
        assert_eq!(merged.len(), 1);
    }

    #[test]
    fn min_support_filters_singletons() {
        let a = vec![call("chr1", 1000, 2000, SvType::Del, "a")];
        let b = vec![call("chr1", 5000, 6000, SvType::Del, "b")];
        let opts = MergeOptions {
            max_dist: 500,
            min_support: 2,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), a), ("B".into(), b)], &opts);
        assert_eq!(merged.len(), 0);
    }

    #[test]
    fn does_not_merge_same_sample_with_itself() {
        let a = vec![
            call("chr1", 1000, 2000, SvType::Del, "a1"),
            call("chr1", 1100, 2050, SvType::Del, "a2"),
        ];
        let opts = MergeOptions {
            max_dist: 500,
            min_support: 2,
            ..Default::default()
        };
        let (merged, _) = merge_calls(vec![("A".into(), a)], &opts);
        assert_eq!(merged.len(), 0);
    }
}
