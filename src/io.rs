use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;

/// Open a VCF file for reading, transparently handling gzip / bgzip.
///
/// `MultiGzDecoder` is used (not `GzDecoder`) so that bgzipped VCFs --
/// which are technically multi-member gzip streams -- are read in full.
pub fn open_vcf(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let f = File::open(path)?;
    if is_gzipped(path) {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

/// Open a VCF file for writing, gzipping if the path ends in `.gz` / `.bgz`.
///
/// Note: this writes a standard single-member gzip stream. It is *not* BGZF
/// (block-gzip) compatible with tools that require random-access indexed gzip.
/// For typical downstream use (decompression, parsing) it is fully
/// interoperable with any standard gzip reader, including SURVIVORS' own input
/// reader.
pub fn open_vcf_writer(path: &Path) -> io::Result<Box<dyn Write>> {
    let f = File::create(path)?;
    if is_gzipped(path) {
        Ok(Box::new(BufWriter::new(GzEncoder::new(
            f,
            Compression::default(),
        ))))
    } else {
        Ok(Box::new(BufWriter::new(f)))
    }
}

fn is_gzipped(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .map(|s| s.eq_ignore_ascii_case("gz") || s.eq_ignore_ascii_case("bgz"))
        .unwrap_or(false)
}

/// Sample-friendly name from a VCF path: strips `.gz`/`.bgz` and `.vcf` suffixes.
pub fn sample_name_from_path(path: &Path) -> String {
    let mut name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample")
        .to_string();
    for suffix in &[".gz", ".bgz", ".GZ", ".BGZ"] {
        if let Some(stripped) = name.strip_suffix(suffix) {
            name = stripped.to_string();
            break;
        }
    }
    for suffix in &[".vcf", ".VCF"] {
        if let Some(stripped) = name.strip_suffix(suffix) {
            name = stripped.to_string();
            break;
        }
    }
    name
}
