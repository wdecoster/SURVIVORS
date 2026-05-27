use std::collections::HashMap;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

use crate::bnd::{BndAlt, JoinForm, classify_bnd, parse_bnd_alt};
use crate::io::{open_vcf, open_vcf_writer};
use crate::sv_type::SvType;

#[derive(Debug, Default, Clone)]
pub struct ResolveStats {
    pub bnd_records: usize,
    pub non_bnd_records: usize,
    pub by_resolved_type: HashMap<SvType, usize>,
    pub mate_pairs_collapsed: usize,
    pub mate_absent_intra: usize,
    pub mate_absent_inter: usize,
    pub mateid_missing_intra: usize,
    pub mateid_missing_inter: usize,
    pub parse_errors: usize,
    pub mate_type_mismatches: Vec<(String, SvType, SvType)>,
    pub bracket_strands: HashMap<(JoinForm, String), usize>,
}

#[derive(Debug, Clone)]
struct PendingMate {
    is_intra: bool,
    resolved: SvType,
}

#[derive(Debug, Clone)]
pub struct ResolveOptions {
    pub collapse_mates: bool,
    pub require_mate: bool,
}

impl Default for ResolveOptions {
    fn default() -> Self {
        Self {
            collapse_mates: true,
            require_mate: false,
        }
    }
}

pub fn resolve_file(
    input: &Path,
    output: Option<&Path>,
    options: &ResolveOptions,
) -> io::Result<ResolveStats> {
    let reader = open_vcf(input)?;
    let writer: Box<dyn Write> = match output {
        Some(p) => open_vcf_writer(p)?,
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };
    resolve_stream(reader, writer, options)
}

pub fn resolve_stream<R: BufRead, W: Write>(
    reader: R,
    mut writer: W,
    options: &ResolveOptions,
) -> io::Result<ResolveStats> {
    let mut stats = ResolveStats::default();
    let mut pending: HashMap<String, PendingMate> = HashMap::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') {
            writeln!(writer, "{line}")?;
            continue;
        }
        if let Some(rewritten) = process_record(&line, options, &mut pending, &mut stats)? {
            writeln!(writer, "{rewritten}")?;
        }
    }

    for (_, p) in pending {
        if p.is_intra {
            stats.mate_absent_intra += 1;
        } else {
            stats.mate_absent_inter += 1;
        }
    }
    Ok(stats)
}

fn process_record(
    line: &str,
    options: &ResolveOptions,
    pending: &mut HashMap<String, PendingMate>,
    stats: &mut ResolveStats,
) -> io::Result<Option<String>> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 8 {
        return Ok(Some(line.to_string()));
    }
    let chrom = fields[0];
    let pos: u64 = fields[1].parse().unwrap_or(0);
    let id = fields[2];
    let alt = fields[4];
    let info = fields[7];

    let svtype = info_get(info, "SVTYPE");
    let is_bnd = matches!(svtype.as_deref(), Some("BND"));

    if !is_bnd {
        stats.non_bnd_records += 1;
        return Ok(Some(line.to_string()));
    }
    stats.bnd_records += 1;

    let parsed: BndAlt = match parse_bnd_alt(alt) {
        Ok(b) => b,
        Err(_) => {
            stats.parse_errors += 1;
            return Ok(Some(line.to_string()));
        }
    };
    let resolved = classify_bnd(chrom, pos, &parsed);
    *stats.by_resolved_type.entry(resolved).or_insert(0) += 1;

    if let Some(raw) = info_get(info, "STRANDS") {
        let s = raw.split(':').next().unwrap_or(&raw).to_string();
        if s.len() == 2 && s.chars().all(|c| c == '+' || c == '-') {
            *stats.bracket_strands.entry((parsed.form, s)).or_insert(0) += 1;
        }
    }

    let is_intra = chrom == parsed.mate_chrom;
    let mateid = info_get(info, "MATEID");
    match mateid.as_deref() {
        None => {
            if is_intra {
                stats.mateid_missing_intra += 1;
            } else {
                stats.mateid_missing_inter += 1;
            }
            if options.require_mate {
                return Ok(None);
            }
        }
        Some(m) => {
            if let Some(prev) = pending.remove(id) {
                if prev.resolved != resolved {
                    stats
                        .mate_type_mismatches
                        .push((id.to_string(), prev.resolved, resolved));
                }
                if options.collapse_mates {
                    stats.mate_pairs_collapsed += 1;
                    return Ok(None);
                }
            } else {
                pending.insert(m.to_string(), PendingMate { is_intra, resolved });
            }
        }
    }

    Ok(Some(rewrite_info_svtype(line, resolved, &parsed)))
}

fn rewrite_info_svtype(line: &str, resolved: SvType, parsed: &BndAlt) -> String {
    let mut fields: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
    let info_idx = 7;
    let info = &fields[info_idx];

    let mut new_parts: Vec<String> = Vec::with_capacity(info.split(';').count() + 2);
    let mut svtype_seen = false;
    for part in info.split(';') {
        if let Some(rest) = part.strip_prefix("SVTYPE=") {
            new_parts.push(format!("SVTYPE={resolved}"));
            new_parts.push(format!("ORIG_SVTYPE={rest}"));
            svtype_seen = true;
        } else {
            new_parts.push(part.to_string());
        }
    }
    if !svtype_seen {
        new_parts.push(format!("SVTYPE={resolved}"));
    }
    if resolved == SvType::Ins && !parsed.inserted_seq.is_empty() {
        new_parts.push(format!("SVLEN={}", parsed.inserted_seq.len()));
    }
    fields[info_idx] = new_parts.join(";");
    fields.join("\t")
}

fn info_get(info: &str, key: &str) -> Option<String> {
    for part in info.split(';') {
        if let Some(rest) = part.strip_prefix(&format!("{key}=")) {
            return Some(rest.to_string());
        }
        if part == key {
            return Some(String::new());
        }
    }
    None
}

pub fn print_summary<W: Write>(stats: &ResolveStats, mut w: W) -> io::Result<()> {
    writeln!(w, "[SURVIVORS resolve] summary")?;
    writeln!(
        w,
        "  total records:           {}",
        stats.bnd_records + stats.non_bnd_records
    )?;
    writeln!(w, "  BND records read:        {}", stats.bnd_records)?;
    writeln!(w, "  non-BND records (pass):  {}", stats.non_bnd_records)?;
    writeln!(w, "  resolved types:")?;
    let mut keys: Vec<_> = stats.by_resolved_type.iter().collect();
    keys.sort_by_key(|(k, _)| format!("{k}"));
    for (t, n) in keys {
        writeln!(w, "    {t:<4} {n}")?;
    }
    writeln!(
        w,
        "  mate pairs collapsed:    {}",
        stats.mate_pairs_collapsed
    )?;
    writeln!(
        w,
        "  MATEID set, partner absent (intra-chr): {} (suspicious)",
        stats.mate_absent_intra
    )?;
    writeln!(
        w,
        "  MATEID set, partner absent (inter-chr): {} (expected for region-subset VCFs)",
        stats.mate_absent_inter
    )?;
    writeln!(
        w,
        "  MATEID absent (intra-chr): {} (suspicious)",
        stats.mateid_missing_intra
    )?;
    writeln!(
        w,
        "  MATEID absent (inter-chr): {}",
        stats.mateid_missing_inter
    )?;
    writeln!(w, "  ALT parse errors:        {}", stats.parse_errors)?;
    writeln!(
        w,
        "  mate type mismatches:    {}",
        stats.mate_type_mismatches.len()
    )?;
    for (id, a, b) in &stats.mate_type_mismatches {
        writeln!(w, "    {id}: first half {a}, second half {b}")?;
    }
    if !stats.bracket_strands.is_empty() {
        writeln!(w, "  bracket form x STRANDS (when STRANDS present):")?;
        let mut keys: Vec<_> = stats.bracket_strands.iter().collect();
        keys.sort_by_key(|((f, s), _)| (format!("{f:?}"), s.clone()));
        for ((form, strands), n) in keys {
            writeln!(w, "    {form:<10?} {strands:<2}  {n}")?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn run(input: &str, options: ResolveOptions) -> (String, ResolveStats) {
        let mut out = Vec::new();
        let stats = resolve_stream(Cursor::new(input), &mut out, &options).unwrap();
        (String::from_utf8(out).unwrap(), stats)
    }

    #[test]
    fn passes_through_non_bnd_records() {
        let vcf = format!("{HEADER}chr1\t100\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=500\n");
        let (out, stats) = run(&vcf, ResolveOptions::default());
        assert!(out.contains("SVTYPE=DEL"));
        assert_eq!(stats.bnd_records, 0);
        assert_eq!(stats.non_bnd_records, 1);
    }

    #[test]
    fn classifies_intra_chr_bnd_as_del() {
        let vcf =
            format!("{HEADER}chr1\t1000\tev_1\tN\tN[chr1:2000[\t.\t.\tSVTYPE=BND;MATEID=ev_2\n");
        let (out, stats) = run(&vcf, ResolveOptions::default());
        assert!(out.contains("SVTYPE=DEL"));
        assert!(out.contains("ORIG_SVTYPE=BND"));
        assert_eq!(stats.by_resolved_type.get(&SvType::Del), Some(&1));
    }

    #[test]
    fn collapses_mate_pair() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev_1\tN\tN[chr1:2000[\t.\t.\tSVTYPE=BND;MATEID=ev_2\n\
             chr1\t2000\tev_2\tN\t]chr1:1000]N\t.\t.\tSVTYPE=BND;MATEID=ev_1\n"
        );
        let (out, stats) = run(&vcf, ResolveOptions::default());
        let body_lines = out.lines().filter(|l| !l.starts_with('#')).count();
        assert_eq!(body_lines, 1);
        assert_eq!(stats.mate_pairs_collapsed, 1);
    }

    #[test]
    fn keeps_both_mates_when_collapse_off() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev_1\tN\tN[chr1:2000[\t.\t.\tSVTYPE=BND;MATEID=ev_2\n\
             chr1\t2000\tev_2\tN\t]chr1:1000]N\t.\t.\tSVTYPE=BND;MATEID=ev_1\n"
        );
        let opts = ResolveOptions {
            collapse_mates: false,
            require_mate: false,
        };
        let (out, _) = run(&vcf, opts);
        let body_lines = out.lines().filter(|l| !l.starts_with('#')).count();
        assert_eq!(body_lines, 2);
    }

    #[test]
    fn require_mate_drops_unmated() {
        let vcf = format!("{HEADER}chr1\t1000\tlonely\tN\tN[chr2:200[\t.\t.\tSVTYPE=BND\n");
        let opts = ResolveOptions {
            collapse_mates: true,
            require_mate: true,
        };
        let (out, stats) = run(&vcf, opts);
        let body_lines = out.lines().filter(|l| !l.starts_with('#')).count();
        assert_eq!(body_lines, 0);
        assert_eq!(stats.mateid_missing_inter, 1);
    }

    #[test]
    fn mate_pair_type_disagreement_is_recorded() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev_1\tN\tN[chr1:2000[\t.\t.\tSVTYPE=BND;MATEID=ev_2\n\
             chr1\t2000\tev_2\tN\tN]chr1:1000]\t.\t.\tSVTYPE=BND;MATEID=ev_1\n"
        );
        let (_, stats) = run(&vcf, ResolveOptions::default());
        assert_eq!(stats.mate_type_mismatches.len(), 1);
        let (id, a, b) = &stats.mate_type_mismatches[0];
        assert_eq!(id, "ev_2");
        assert_eq!(*a, SvType::Del);
        assert_eq!(*b, SvType::Inv);
    }

    #[test]
    fn cross_tab_strands_recorded() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev_1\tN\tN]chr1:2000]\t.\t.\tSVTYPE=BND;STRANDS=++:5;MATEID=ev_2\n"
        );
        let (_, stats) = run(&vcf, ResolveOptions::default());
        let count = stats
            .bracket_strands
            .get(&(JoinForm::AfterRev, "++".to_string()));
        assert_eq!(count, Some(&1));
    }

    #[test]
    fn ins_sets_svlen() {
        let vcf =
            format!("{HEADER}chr1\t100\t.\tN\tNACGTACGTACGTACGT[chr1:101[\t.\t.\tSVTYPE=BND\n");
        let (out, _) = run(&vcf, ResolveOptions::default());
        assert!(out.contains("SVTYPE=INS"));
        assert!(out.contains("SVLEN=16"));
    }
}
