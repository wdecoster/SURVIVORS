use std::io::{self, BufRead};
use std::path::Path;

use crate::bnd::{classify_bnd, parse_bnd_alt};
use crate::io::open_vcf;
use crate::sv_type::SvType;

#[derive(Debug, Clone)]
pub struct SvCall {
    pub chrom: String,
    pub pos: u64,
    pub end_chrom: String,
    pub end_pos: u64,
    pub sv_type: SvType,
    pub sv_len: Option<u64>,
    pub strands: Option<(char, char)>,
    pub genotype: String,
    pub id: String,
    pub original_alt: String,
    pub quality: Option<f64>,
}

#[derive(Debug, Default, Clone)]
pub struct ParseStats {
    pub records_seen: usize,
    pub records_kept: usize,
    pub records_skipped_no_type: usize,
    pub bnd_resolved: usize,
    pub bnd_parse_errors: usize,
    pub mate_pairs_collapsed: usize,
    /// Number of sample columns declared on the #CHROM header line.
    /// SURVIVORS reads only the first sample; >1 here means data was discarded.
    pub n_samples_in_input: usize,
}

pub fn parse_vcf(path: &Path) -> io::Result<(Vec<SvCall>, ParseStats)> {
    parse_vcf_reader(open_vcf(path)?)
}

pub fn parse_vcf_reader<R: BufRead>(reader: R) -> io::Result<(Vec<SvCall>, ParseStats)> {
    let mut calls = Vec::new();
    let mut stats = ParseStats::default();
    let mut seen_mate_ids: std::collections::HashSet<String> = std::collections::HashSet::new();

    for line in reader.lines() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        if line.starts_with("#CHROM") {
            stats.n_samples_in_input = count_samples_on_chrom_line(&line);
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        stats.records_seen += 1;

        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 8 {
            stats.records_skipped_no_type += 1;
            continue;
        }

        let chrom = fields[0].to_string();
        let pos: u64 = match fields[1].parse() {
            Ok(p) => p,
            Err(_) => {
                stats.records_skipped_no_type += 1;
                continue;
            }
        };
        let id = fields[2].to_string();
        let alt = fields[4].to_string();
        let quality = fields[5].parse::<f64>().ok();
        let info = fields[7];

        let raw_svtype = info_get(info, "SVTYPE");
        let sv_type_initial = raw_svtype
            .as_deref()
            .and_then(SvType::parse)
            .or_else(|| classify_from_alt(&alt));

        let sv_type = match sv_type_initial {
            Some(t) => t,
            None => {
                stats.records_skipped_no_type += 1;
                continue;
            }
        };

        let strands = parse_strands(info_get(info, "STRANDS").as_deref());
        let svlen = info_get(info, "SVLEN")
            .as_deref()
            .and_then(|s| s.parse::<i64>().ok())
            .map(|v| v.unsigned_abs());
        let end_pos_info = info_get(info, "END")
            .as_deref()
            .and_then(|s| s.parse::<u64>().ok());
        let chr2 = info_get(info, "CHR2");

        let genotype = parse_genotype(&fields).unwrap_or_else(|| "./.".to_string());

        let (resolved_type, end_chrom, end_pos, sv_len_final) = if sv_type == SvType::Bnd {
            match parse_bnd_alt(&alt) {
                Ok(bnd) => {
                    let resolved = classify_bnd(&chrom, pos, &bnd);
                    stats.bnd_resolved += 1;

                    let mateid = info_get(info, "MATEID");
                    if let Some(m) = mateid.as_deref() {
                        if seen_mate_ids.remove(&id) {
                            stats.mate_pairs_collapsed += 1;
                            continue;
                        }
                        seen_mate_ids.insert(m.to_string());
                    }

                    let len = if resolved == SvType::Ins && !bnd.inserted_seq.is_empty() {
                        Some(bnd.inserted_seq.len() as u64)
                    } else if bnd.mate_chrom == chrom {
                        Some(bnd.mate_pos.abs_diff(pos))
                    } else {
                        None
                    };
                    (resolved, bnd.mate_chrom, bnd.mate_pos, len)
                }
                Err(_) => {
                    stats.bnd_parse_errors += 1;
                    continue;
                }
            }
        } else {
            let end_chrom = chr2.unwrap_or_else(|| chrom.clone());
            let end_pos = end_pos_info
                .or_else(|| svlen.map(|l| pos + l))
                .unwrap_or(pos);
            let len = svlen.or_else(|| {
                if end_chrom == chrom {
                    Some(end_pos.abs_diff(pos))
                } else {
                    None
                }
            });
            (sv_type, end_chrom, end_pos, len)
        };

        calls.push(SvCall {
            chrom,
            pos,
            end_chrom,
            end_pos,
            sv_type: resolved_type,
            sv_len: sv_len_final,
            strands,
            genotype,
            id,
            original_alt: alt,
            quality,
        });
        stats.records_kept += 1;
    }
    Ok((calls, stats))
}

fn count_samples_on_chrom_line(line: &str) -> usize {
    // #CHROM POS ID REF ALT QUAL FILTER INFO [FORMAT sample1 sample2 ...]
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() <= 9 {
        // No FORMAT column or no sample columns at all.
        0
    } else {
        fields.len() - 9
    }
}

fn classify_from_alt(alt: &str) -> Option<SvType> {
    let trimmed = alt.trim_start_matches('<').trim_end_matches('>');
    SvType::parse(trimmed)
}

fn parse_strands(s: Option<&str>) -> Option<(char, char)> {
    let s = s?;
    let s = s.split(':').next()?;
    let bytes = s.as_bytes();
    if bytes.len() != 2 {
        return None;
    }
    let a = bytes[0] as char;
    let b = bytes[1] as char;
    if (a == '+' || a == '-') && (b == '+' || b == '-') {
        Some((a, b))
    } else {
        None
    }
}

fn parse_genotype(fields: &[&str]) -> Option<String> {
    if fields.len() < 10 {
        return None;
    }
    let sample = fields[9];
    let gt = sample.split(':').next()?;
    Some(gt.to_string())
}

pub fn info_get(info: &str, key: &str) -> Option<String> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const HEADER: &str =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n";

    fn parse(s: &str) -> (Vec<SvCall>, ParseStats) {
        parse_vcf_reader(Cursor::new(s)).unwrap()
    }

    #[test]
    fn parses_symbolic_del() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev1\tN\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000\tGT\t0/1\n"
        );
        let (calls, _) = parse(&vcf);
        assert_eq!(calls.len(), 1);
        let c = &calls[0];
        assert_eq!(c.sv_type, SvType::Del);
        assert_eq!(c.pos, 1000);
        assert_eq!(c.end_pos, 2000);
        assert_eq!(c.sv_len, Some(1000));
        assert_eq!(c.genotype, "0/1");
    }

    #[test]
    fn resolves_bnd_to_inv() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev_1\tN\tN]chr1:2000]\t.\tPASS\tSVTYPE=BND;STRANDS=++;MATEID=ev_2\tGT\t0/1\n"
        );
        let (calls, stats) = parse(&vcf);
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].sv_type, SvType::Inv);
        assert_eq!(stats.bnd_resolved, 1);
    }

    #[test]
    fn collapses_mate_pair_at_parse_time() {
        let vcf = format!(
            "{HEADER}\
            chr1\t1000\tev_1\tN\tN]chr1:2000]\t.\tPASS\tSVTYPE=BND;MATEID=ev_2\tGT\t0/1\n\
            chr1\t2000\tev_2\tN\tN]chr1:1000]\t.\tPASS\tSVTYPE=BND;MATEID=ev_1\tGT\t0/1\n"
        );
        let (calls, stats) = parse(&vcf);
        assert_eq!(calls.len(), 1);
        assert_eq!(stats.mate_pairs_collapsed, 1);
    }

    #[test]
    fn parses_strands() {
        let vcf = format!(
            "{HEADER}chr1\t1000\tev1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;STRANDS=+-:5\tGT\t0/1\n"
        );
        let (calls, _) = parse(&vcf);
        assert_eq!(calls[0].strands, Some(('+', '-')));
    }

    #[test]
    fn computes_sv_len_from_end_when_missing() {
        let vcf =
            format!("{HEADER}chr1\t1000\tev1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n");
        let (calls, _) = parse(&vcf);
        assert_eq!(calls[0].sv_len, Some(1000));
    }
}
