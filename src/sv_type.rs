use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SvType {
    Del,
    Dup,
    Inv,
    Ins,
    Tra,
    Bnd,
    Cnv,
}

impl fmt::Display for SvType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            SvType::Del => "DEL",
            SvType::Dup => "DUP",
            SvType::Inv => "INV",
            SvType::Ins => "INS",
            SvType::Tra => "TRA",
            SvType::Bnd => "BND",
            SvType::Cnv => "CNV",
        };
        f.write_str(s)
    }
}

impl SvType {
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "DEL" => Some(SvType::Del),
            "DUP" => Some(SvType::Dup),
            "INV" => Some(SvType::Inv),
            "INS" | "ALU" | "LINE1" | "SVA" => Some(SvType::Ins),
            "TRA" => Some(SvType::Tra),
            "BND" => Some(SvType::Bnd),
            "CNV" => Some(SvType::Cnv),
            _ => None,
        }
    }
}
