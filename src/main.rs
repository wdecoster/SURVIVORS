use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};

use survivors::io::{open_vcf_writer, sample_name_from_path};
use survivors::merge::{
    MergeOptions, merge_calls, print_summary as print_merge_summary, summarize as summarize_merge,
    write_vcf,
};
use survivors::record::parse_vcf;
use survivors::resolve::{ResolveOptions, print_summary, resolve_file};

#[derive(Parser)]
#[command(name = "SURVIVORS", version, about = "Structural variant utilities")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Decode and reclassify BND records in a single VCF.
    Resolve {
        /// Input VCF (uncompressed).
        input: PathBuf,
        /// Output VCF (default: stdout).
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Keep both halves of a MATEID pair instead of collapsing to one record.
        #[arg(long)]
        keep_mates: bool,
        /// Drop BND records whose MATEID is missing from the input.
        #[arg(long)]
        require_mate: bool,
    },
    /// Merge SV calls from multiple input VCFs.
    Merge {
        /// Two or more input VCFs (uncompressed, .vcf.gz, or .vcf.bgz).
        #[arg(required = true, num_args = 1..)]
        inputs: Vec<PathBuf>,
        /// Output VCF (default: stdout).
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Maximum distance (bp) between matching breakpoints to merge.
        #[arg(long, default_value_t = 500)]
        max_dist: u64,
        /// Require STRANDS match (when present) between calls to merge.
        #[arg(long)]
        require_strand: bool,
        /// Treat DUP and INS as the same SV type for merging.
        #[arg(long)]
        bridge_dup_ins: bool,
        /// Minimum number of supporting input samples per output record.
        #[arg(long, default_value_t = 1)]
        min_support: usize,
        /// Minimum SV length (bp). Records without a length (e.g. TRA) pass through.
        #[arg(long, default_value_t = 0)]
        min_length: u64,
        /// Maximum SV length (bp). Records without a length pass through.
        #[arg(long)]
        max_length: Option<u64>,
    },
    /// Union of input VCFs (sensitive: any caller's calls are kept). Equivalent to
    /// `merge --min-support 1` with permissive matching.
    Highsens {
        #[arg(required = true, num_args = 1..)]
        inputs: Vec<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, default_value_t = 500)]
        max_dist: u64,
        #[arg(long, default_value_t = 0)]
        min_length: u64,
        #[arg(long)]
        max_length: Option<u64>,
    },
    /// Intersection of input VCFs (confident: a call must appear in every input).
    /// Equivalent to `merge --min-support N` where N is the number of inputs.
    Highconf {
        #[arg(required = true, num_args = 1..)]
        inputs: Vec<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, default_value_t = 500)]
        max_dist: u64,
        #[arg(long, default_value_t = 0)]
        min_length: u64,
        #[arg(long)]
        max_length: Option<u64>,
    },
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("SURVIVORS: {err}");
            ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> io::Result<()> {
    match cli.command {
        Command::Resolve {
            input,
            output,
            keep_mates,
            require_mate,
        } => {
            let opts = ResolveOptions {
                collapse_mates: !keep_mates,
                require_mate,
            };
            let stats = resolve_file(&input, output.as_deref(), &opts)?;
            print_summary(&stats, io::stderr())?;
            Ok(())
        }
        Command::Merge {
            inputs,
            output,
            max_dist,
            require_strand,
            bridge_dup_ins,
            min_support,
            min_length,
            max_length,
        } => run_merge(
            inputs,
            output.as_deref(),
            MergeOptions {
                max_dist,
                require_strand_match: require_strand,
                bridge_dup_ins,
                min_support,
                min_length,
                max_length,
            },
        ),
        Command::Highsens {
            inputs,
            output,
            max_dist,
            min_length,
            max_length,
        } => {
            let opts = MergeOptions {
                max_dist,
                require_strand_match: false,
                bridge_dup_ins: false,
                min_support: 1,
                min_length,
                max_length,
            };
            run_merge(inputs, output.as_deref(), opts)
        }
        Command::Highconf {
            inputs,
            output,
            max_dist,
            min_length,
            max_length,
        } => {
            let n = inputs.len();
            let opts = MergeOptions {
                max_dist,
                require_strand_match: false,
                bridge_dup_ins: false,
                min_support: n,
                min_length,
                max_length,
            };
            run_merge(inputs, output.as_deref(), opts)
        }
    }
}

fn run_merge(inputs: Vec<PathBuf>, output: Option<&Path>, opts: MergeOptions) -> io::Result<()> {
    let opts = &opts;
    let mut parsed = Vec::with_capacity(inputs.len());
    for path in &inputs {
        let name = sample_name_from_path(path);
        let (calls, stats) = parse_vcf(path)?;
        eprintln!(
            "  {}: {} records seen, {} kept, {} BNDs resolved, {} mate pairs collapsed",
            name,
            stats.records_seen,
            stats.records_kept,
            stats.bnd_resolved,
            stats.mate_pairs_collapsed
        );
        if stats.n_samples_in_input > 1 {
            eprintln!(
                "  WARNING: {} declares {} sample columns; SURVIVORS reads only the first. \
                 If this file is a joint-genotyped multi-sample VCF, the other samples are ignored. \
                 Use one VCF per sample to merge across samples.",
                name, stats.n_samples_in_input
            );
        }
        parsed.push((name, calls));
    }

    let (merged, sample_names) = merge_calls(parsed, opts);

    let mut writer: Box<dyn Write> = match output {
        Some(p) => open_vcf_writer(p)?,
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };
    write_vcf(&mut writer, &merged, &sample_names)?;
    writer.flush()?;
    drop(writer);

    let summary = summarize_merge(&merged, &sample_names);
    print_merge_summary(&summary, io::stderr())?;
    Ok(())
}
