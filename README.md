# SURVIVORS

Structural variant VCF merging — a Rust reimplementation focused on the
`merge` step, building on the ideas of
[SURVIVOR](https://github.com/fritzsedlazeck/SURVIVOR).

SURVIVOR has been the workhorse for combining SV calls across callers for
years, and SURVIVORS started as a focused experiment to see how a few specific
aspects of the BND handling could be tightened up while writing the merge step
in Rust. The goals are narrow:

- **Classify BND records by bracket form per VCF 4.2 spec.** All four bracket
  orientations are decoded into the four corresponding junction types, and
  intra-chromosomal BNDs are mapped to DEL / DUP / INV / INS based on the
  junction geometry rather than chromosome equality alone.
- **Collapse mate-pair BND records linked by `MATEID`** at parse time so a
  single junction reported from both sides isn't counted twice.
- **Opt-in DUP↔INS bridging** (`--bridge-dup-ins`) for cases where the same
  tandem-duplication event is reported as `<DUP>` by one caller and `<INS>` by
  another.
- **Novel insertions encoded as BND with sequence in ALT** (Manta-style) are
  classified as INS.

SURVIVORS is not a replacement for SURVIVOR — only the `merge` subcommand is
reimplemented, and the rest of SURVIVOR's functionality (simulation,
filtering, annotation, statistics) is not in scope here.

## Install

### Pre-built binaries (recommended)

Each tagged release on the
[Releases page](https://github.com/wdecoster/SURVIVORS/releases) attaches
ready-to-run binaries:

| asset | use on |
| ----- | ------ |
| `SURVIVORS-linux-musl` | any Linux distribution (statically linked, no glibc dependency) |
| `SURVIVORS-linux`      | Linux with reasonably recent glibc |
| `SURVIVORS-macos`      | macOS |

Download the appropriate file, make it executable, and run:

```bash
curl -L -o SURVIVORS https://github.com/wdecoster/SURVIVORS/releases/latest/download/SURVIVORS-linux-musl
chmod +x SURVIVORS
./SURVIVORS --help
```

### From source

Requires a recent Rust toolchain (edition 2024, i.e. Rust 1.85 or later).

```bash
git clone https://github.com/wdecoster/SURVIVORS
cd SURVIVORS
cargo build --release
# binary is at target/release/SURVIVORS
```

Or install from this checkout into `~/.cargo/bin`:

```bash
cargo install --path .
```

## Commands

```
SURVIVORS resolve   <input.vcf>                          decode/classify BNDs in one VCF
SURVIVORS merge     <vcf1> <vcf2> [...]                  merge across inputs
SURVIVORS highsens  <vcf1> <vcf2> [...]                  union  (min-support = 1)
SURVIVORS highconf  <vcf1> <vcf2> [...]                  intersection (min-support = N)
```

All commands accept uncompressed `.vcf`, gzipped `.vcf.gz`, and bgzipped
`.vcf.bgz` (BGZF is read transparently as multi-member gzip).

### `resolve`

Read one VCF and rewrite every `SVTYPE=BND` record into a typed SV (`DEL`,
`DUP`, `INV`, `INS`, or `TRA`) based on the bracket form, mate chromosome, and
mate position. Mate pairs sharing a `MATEID` are collapsed to one record by
default.

```bash
SURVIVORS resolve sample.vcf.gz -o sample.resolved.vcf
```

Output VCF preserves the original `SVTYPE` in a new `ORIG_SVTYPE=BND` info tag
so the reclassification is auditable. A summary on stderr reports
type counts, mate-pair statistics, and a bracket × STRANDS cross-tabulation
(useful for spotting caller-convention inconsistencies).

Flags:
- `--keep-mates` — emit both halves of each mate pair instead of collapsing.
- `--require-mate` — drop BND records whose `MATEID` is missing in the file.

### `merge`

Combine SV calls from two or more input VCFs. Each merged record carries a
`SUPP_VEC` bit per input indicating which callers contributed.

```bash
SURVIVORS merge long_read.vcf.gz short_read.vcf.gz \
    --max-dist 500 \
    --min-length 50 \
    -o merged.vcf
```

Flags:
- `--max-dist N` (default 500) — bp tolerance on both breakpoints.
- `--min-support N` (default 1) — drop records supported by fewer than N inputs.
- `--bridge-dup-ins` — treat DUP and INS as the same SV type for merging.
- `--require-strand` — only merge calls whose STRANDS field agrees.
- `--min-length N` / `--max-length N` — length filters; records without a
  length (e.g. TRA) pass through.

### `highsens` and `highconf`

Two presets matching the equivalent commands in
[surpyvor](https://github.com/wdecoster/surpyvor):

- `highsens` is `merge --min-support 1` with permissive matching — keeps every
  call from any input.
- `highconf` is `merge --min-support N` where `N` is the number of inputs —
  keeps only calls supported by every input.

Both accept `--max-dist`, `--min-length`, `--max-length`.

## What gets emitted

Output is a VCF sorted by `(chrom, pos)` with one record per merged event:

- `INFO`: `SVTYPE`, `END` (or `CHR2;END` for inter-chr), `SVLEN` (median across
  members), `SUPP` (number of contributing inputs), `SUPP_VEC` (bitstring).
- `FORMAT`: `GT:ID` — original genotype and original variant ID from each
  contributing input. Inputs that didn't contribute show `./.:.`.
- Translocations (`SVTYPE=TRA`) are written in BND bracket notation pointing at
  the mate locus.

## How BND handling compares to `SURVIVOR merge`

The two tools take different approaches to the trickier corners of BND
classification. SURVIVORS makes a few specific choices intended to interpret
the bracket notation more literally:

| topic                          | SURVIVORS                                                |
| ------------------------------ | -------------------------------------------------------- |
| intra-chromosomal BND          | typed by bracket form + position order (DEL / DUP / INV) |
| BND bracket orientations       | all four forms (`t[p[`, `t]p]`, `]p]t`, `[p[t`) decoded  |
| mate-pair de-duplication       | collapse on `MATEID` at parse time                       |
| DUP vs INS across callers      | opt-in via `--bridge-dup-ins`                            |
| BND with inserted ALT sequence | classified as INS when the inserted sequence is present  |

These are design choices for a specific use case (merging SV callers whose
output mixes BND and symbolic forms heavily), not a verdict on SURVIVOR's
defaults. If you're happy with `SURVIVOR merge`'s behaviour on your inputs,
there's no reason to switch.

## Input requirements

**One sample per input VCF.** SURVIVORS reads only the first sample column of
each input. If your file declares multiple sample columns on the `#CHROM`
header line (i.e. a joint-genotyped multi-sample VCF), the others are ignored
and a warning is printed to stderr. To merge across samples, run SURVIVORS once
with one single-sample VCF per sample.

## Limitations and notes

- The interval data structure is a sliding-window cluster per
  `(chrom, end_chrom, sv_type)` group — fine for whole-genome scale on a single
  machine; if you push it to extreme scales let me know.
- A `+/-` BND with mate distance ~0 and no inserted sequence is currently
  classified as a near-zero-length DEL/DUP rather than INS. See the comment on
  `classify_bnd` in `src/bnd.rs` for the trade-off and how to revisit.

## Testing

```bash
cargo test
```

The test suite covers:
- BND ALT decoding for all 4 bracket forms (`src/bnd.rs`)
- VCF parsing including symbolic and BND records (`src/record.rs`)
- The merge predicate, grouping, and bridging (`src/merge.rs`)
- End-to-end scenarios with curated VCFs (`tests/scenarios.rs`)

## License

MIT (same as SURVIVOR).
