use crate::sv_type::SvType;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum JoinForm {
    AfterFwd,
    AfterRev,
    BeforeRev,
    BeforeFwd,
}

impl JoinForm {
    pub fn is_inverted(self) -> bool {
        matches!(self, JoinForm::AfterRev | JoinForm::BeforeFwd)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BndAlt {
    pub form: JoinForm,
    pub mate_chrom: String,
    pub mate_pos: u64,
    pub inserted_seq: String,
}

#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum BndParseError {
    #[error("ALT does not contain a single bracket pair: {0}")]
    NoBracketPair(String),
    #[error("mate locus is malformed: {0}")]
    BadMateLocus(String),
    #[error("mate position is not a valid integer: {0}")]
    BadMatePos(String),
}

pub fn parse_bnd_alt(alt: &str) -> Result<BndAlt, BndParseError> {
    let (lb_idx, lb_ch) = match alt.find(['[', ']']) {
        Some(i) => (i, alt.as_bytes()[i] as char),
        None => return Err(BndParseError::NoBracketPair(alt.to_string())),
    };
    let rb_idx = match alt[lb_idx + 1..].find(['[', ']']) {
        Some(i) => lb_idx + 1 + i,
        None => return Err(BndParseError::NoBracketPair(alt.to_string())),
    };
    if alt.as_bytes()[rb_idx] as char != lb_ch {
        return Err(BndParseError::NoBracketPair(alt.to_string()));
    }

    let locus = &alt[lb_idx + 1..rb_idx];
    let colon = locus
        .rfind(':')
        .ok_or_else(|| BndParseError::BadMateLocus(locus.to_string()))?;
    let mate_chrom = locus[..colon].to_string();
    let mate_pos: u64 = locus[colon + 1..]
        .parse()
        .map_err(|_| BndParseError::BadMatePos(locus[colon + 1..].to_string()))?;

    let before = &alt[..lb_idx];
    let after = &alt[rb_idx + 1..];
    let anchor_before = !before.is_empty();
    let anchor_after = !after.is_empty();

    let (form, inserted_seq) = match (anchor_before, anchor_after, lb_ch) {
        (true, false, '[') => (JoinForm::AfterFwd, before[1..].to_string()),
        (true, false, ']') => (JoinForm::AfterRev, before[1..].to_string()),
        (false, true, ']') => (JoinForm::BeforeRev, after[..after.len() - 1].to_string()),
        (false, true, '[') => (JoinForm::BeforeFwd, after[..after.len() - 1].to_string()),
        _ => return Err(BndParseError::NoBracketPair(alt.to_string())),
    };

    Ok(BndAlt {
        form,
        mate_chrom,
        mate_pos,
        inserted_seq,
    })
}

const INS_SEQ_THRESHOLD: usize = 10;

// Edge case: same-chr BND with mate distance ~0 and no inserted sequence.
//
// A `+/-` (non-inverting) BND that connects position p to position p+1 is
// geometrically indistinguishable from a novel sequence insertion at p when
// considering the bracket form alone -- the junction joins adjacent reference
// positions either way. The disambiguator is whether the ALT carries an
// inserted sequence between the anchor base and the bracket.
//
// We classify as INS only when:
//   - the inserted sequence in ALT is >= INS_SEQ_THRESHOLD bp,
//   - the mate is on the same chromosome, and
//   - the mate position is adjacent to the anchor (|delta| <= 1).
//
// When those conditions don't hold, we fall through to DEL/DUP/INV based on
// bracket form and position ordering. The trade-off:
//   - Manta encodes novel insertions as BND with the sequence in ALT -- caught.
//   - LUMPY / smoove / Delly emit symbolic <INS> records for insertions and
//     don't use BND for them -- not relevant.
//   - PE-only insertion calls with no sequence in ALT are rare in mainstream
//     callers; if they appear, we would classify them as a near-zero-length
//     DEL or DUP. We prefer this over a more aggressive heuristic
//     ("|mate-pos - anchor-pos| < N -> INS") because that would misclassify
//     genuine micro-deletions, which short-read callers do legitimately emit.
pub fn classify_bnd(anchor_chrom: &str, anchor_pos: u64, alt: &BndAlt) -> SvType {
    if alt.inserted_seq.len() >= INS_SEQ_THRESHOLD
        && anchor_chrom == alt.mate_chrom
        && alt.mate_pos.abs_diff(anchor_pos) <= 1
    {
        return SvType::Ins;
    }

    if anchor_chrom != alt.mate_chrom {
        return SvType::Tra;
    }

    if alt.form.is_inverted() {
        return SvType::Inv;
    }

    match alt.form {
        JoinForm::AfterFwd => {
            if alt.mate_pos > anchor_pos {
                SvType::Del
            } else {
                SvType::Dup
            }
        }
        JoinForm::BeforeRev => {
            if alt.mate_pos < anchor_pos {
                SvType::Del
            } else {
                SvType::Dup
            }
        }
        _ => unreachable!("inverted forms handled above"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(alt: &str) -> BndAlt {
        parse_bnd_alt(alt).expect("parse should succeed")
    }

    #[test]
    fn parses_after_fwd() {
        let b = parse("N[chr2:200[");
        assert_eq!(b.form, JoinForm::AfterFwd);
        assert_eq!(b.mate_chrom, "chr2");
        assert_eq!(b.mate_pos, 200);
        assert_eq!(b.inserted_seq, "");
    }

    #[test]
    fn parses_after_rev() {
        let b = parse("N]chr2:200]");
        assert_eq!(b.form, JoinForm::AfterRev);
    }

    #[test]
    fn parses_before_rev() {
        let b = parse("]chr2:200]N");
        assert_eq!(b.form, JoinForm::BeforeRev);
    }

    #[test]
    fn parses_before_fwd() {
        let b = parse("[chr2:200[N");
        assert_eq!(b.form, JoinForm::BeforeFwd);
    }

    #[test]
    fn captures_inserted_sequence_after_anchor() {
        let b = parse("NACGTACGT[chr2:200[");
        assert_eq!(b.form, JoinForm::AfterFwd);
        assert_eq!(b.inserted_seq, "ACGTACGT");
    }

    #[test]
    fn captures_inserted_sequence_before_anchor() {
        let b = parse("[chr2:200[ACGTACGTN");
        assert_eq!(b.form, JoinForm::BeforeFwd);
        assert_eq!(b.inserted_seq, "ACGTACGT");
    }

    #[test]
    fn rejects_mismatched_brackets() {
        assert!(parse_bnd_alt("N[chr2:200]").is_err());
    }

    #[test]
    fn classifies_inter_chr_as_tra() {
        let b = parse("N[chr2:200[");
        assert_eq!(classify_bnd("chr1", 100, &b), SvType::Tra);
    }

    #[test]
    fn classifies_fwd_fwd_forward_skip_as_del() {
        let b = parse("N[chr1:2000[");
        assert_eq!(classify_bnd("chr1", 1000, &b), SvType::Del);
    }

    #[test]
    fn classifies_fwd_fwd_backward_jump_as_dup() {
        let b = parse("N[chr1:500[");
        assert_eq!(classify_bnd("chr1", 1000, &b), SvType::Dup);
    }

    #[test]
    fn classifies_del_mate_record() {
        let b = parse("]chr1:1000]N");
        assert_eq!(classify_bnd("chr1", 2000, &b), SvType::Del);
    }

    #[test]
    fn classifies_dup_mate_record() {
        let b = parse("]chr1:2000]N");
        assert_eq!(classify_bnd("chr1", 1000, &b), SvType::Dup);
    }

    #[test]
    fn classifies_after_rev_as_inv() {
        let b = parse("N]chr1:2000]");
        assert_eq!(classify_bnd("chr1", 1000, &b), SvType::Inv);
    }

    #[test]
    fn classifies_before_fwd_as_inv() {
        let b = parse("[chr1:1000[N");
        assert_eq!(classify_bnd("chr1", 2000, &b), SvType::Inv);
    }

    #[test]
    fn classifies_inserted_seq_at_adjacent_pos_as_ins() {
        let b = parse("NACGTACGTACGT[chr1:101[");
        assert_eq!(classify_bnd("chr1", 100, &b), SvType::Ins);
    }
}
