use clap::{Args, Parser, Subcommand};
use flate2::read::MultiGzDecoder;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

const IO_BUF_CAP: usize = 1 << 20;

fn open_read(path: &str) -> Box<dyn BufRead> {
    let file = File::open(path).unwrap_or_else(|err| {
        eprintln!("Error: Failed to open file '{}': {}", path, err);
        std::process::exit(1);
    });
    if path.ends_with(".gz") {
        Box::new(BufReader::with_capacity(
            IO_BUF_CAP,
            MultiGzDecoder::new(file),
        ))
    } else {
        Box::new(BufReader::with_capacity(IO_BUF_CAP, file))
    }
}

fn open_write(path: &str) -> Box<dyn Write> {
    let file = File::create(path).unwrap_or_else(|err| {
        eprintln!("Error: Failed to create output file '{}': {}", path, err);
        std::process::exit(1);
    });
    Box::new(BufWriter::with_capacity(IO_BUF_CAP, file))
}

fn trim_newline(v: &mut Vec<u8>) {
    while let Some(&last) = v.last() {
        if last == b'\n' || last == b'\r' {
            v.pop();
        } else {
            break;
        }
    }
}

fn uppercase_ascii_in_place(v: &mut [u8]) {
    for base in v {
        base.make_ascii_uppercase();
    }
}

fn load_whitelist(path: &str) -> (HashSet<Vec<u8>>, usize) {
    let reader = open_read(path);
    let mut set = HashSet::new();
    let mut lengths = HashSet::new();

    for line in reader.lines() {
        let line = line.expect("Read error");
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut entry = trimmed
            .split_whitespace()
            .next()
            .expect("non-empty line must include barcode")
            .as_bytes()
            .to_vec();
        uppercase_ascii_in_place(&mut entry);
        lengths.insert(entry.len());
        set.insert(entry);
    }

    if set.is_empty() {
        eprintln!("[whitelist:{}] file contained no barcodes", path);
        std::process::exit(1);
    }

    if lengths.len() != 1 {
        eprintln!(
            "[whitelist:{}] entries must have uniform length; got {:?}",
            path, lengths
        );
        std::process::exit(1);
    }

    (set, *lengths.iter().next().unwrap())
}

fn generate_and_check(
    seq_bytes: &[u8],
    pos: usize,
    edits_left: usize,
    current: &mut Vec<u8>,
    alphabet: &[u8],
    whitelist: &HashSet<Vec<u8>>,
    candidates: &mut Vec<Vec<u8>>,
) {
    if candidates.len() >= 2 {
        return;
    }

    if pos == seq_bytes.len() {
        if edits_left == 0 && whitelist.contains(current) {
            candidates.push(current.clone());
        }
        return;
    }

    current.push(seq_bytes[pos]);
    generate_and_check(
        seq_bytes,
        pos + 1,
        edits_left,
        current,
        alphabet,
        whitelist,
        candidates,
    );
    current.pop();

    if edits_left == 0 {
        return;
    }

    for &ch in alphabet {
        if ch == seq_bytes[pos] {
            continue;
        }
        current.push(ch);
        generate_and_check(
            seq_bytes,
            pos + 1,
            edits_left - 1,
            current,
            alphabet,
            whitelist,
            candidates,
        );
        current.pop();
    }
}

struct MatchContext {
    candidates: Vec<Vec<u8>>,
    current: Vec<u8>,
    alphabet: [u8; 4],
}

impl MatchContext {
    fn new(seq_len: usize) -> Self {
        Self {
            candidates: Vec::with_capacity(16),
            current: Vec::with_capacity(seq_len),
            alphabet: [b'A', b'C', b'G', b'T'],
        }
    }
}

#[derive(Debug, Clone, Eq, PartialEq)]
enum BarcodeMatch {
    Unique(Vec<u8>),
    NoMatch,
    Ambiguous,
}

fn best_match(
    seq: &[u8],
    whitelist: &HashSet<Vec<u8>>,
    max_edits: usize,
    ctx: &mut MatchContext,
) -> BarcodeMatch {
    if whitelist.contains(seq) {
        return BarcodeMatch::Unique(seq.to_vec());
    }

    for d in 1..=max_edits {
        ctx.candidates.clear();
        ctx.current.clear();

        generate_and_check(
            seq,
            0,
            d,
            &mut ctx.current,
            &ctx.alphabet,
            whitelist,
            &mut ctx.candidates,
        );

        if ctx.candidates.len() == 1 {
            return BarcodeMatch::Unique(ctx.candidates[0].clone());
        }
        if ctx.candidates.len() > 1 {
            return BarcodeMatch::Ambiguous;
        }
    }

    BarcodeMatch::NoMatch
}

#[derive(Debug)]
struct FastqRecord {
    header: Vec<u8>,
    seq: Vec<u8>,
    plus: Vec<u8>,
    qual: Vec<u8>,
}

impl FastqRecord {
    fn new() -> Self {
        Self {
            header: Vec::with_capacity(256),
            seq: Vec::with_capacity(256),
            plus: Vec::with_capacity(64),
            qual: Vec::with_capacity(256),
        }
    }
}

fn read_fastq_record(reader: &mut dyn BufRead, record: &mut FastqRecord) -> io::Result<bool> {
    record.header.clear();
    record.seq.clear();
    record.plus.clear();
    record.qual.clear();

    if reader.read_until(b'\n', &mut record.header)? == 0 {
        return Ok(false);
    }
    if reader.read_until(b'\n', &mut record.seq)? == 0
        || reader.read_until(b'\n', &mut record.plus)? == 0
        || reader.read_until(b'\n', &mut record.qual)? == 0
    {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "incomplete FASTQ record",
        ));
    }

    trim_newline(&mut record.seq);
    uppercase_ascii_in_place(&mut record.seq);

    Ok(true)
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
enum DropReason {
    R1TooShort,
    R2TooShort,
    BarcodeNoMatch,
    BarcodeAmbiguous,
    PrimerMismatch,
}

impl DropReason {
    fn as_str(self) -> &'static str {
        match self {
            DropReason::R1TooShort => "r1_too_short",
            DropReason::R2TooShort => "r2_too_short",
            DropReason::BarcodeNoMatch => "barcode_no_match",
            DropReason::BarcodeAmbiguous => "barcode_ambiguous",
            DropReason::PrimerMismatch => "primer_mismatch",
        }
    }
}

#[derive(Debug, Clone, Eq, PartialEq, Hash)]
struct CountKey {
    barcode: Vec<u8>,
    umi: Vec<u8>,
    target: Vec<u8>,
}

fn parse_r1(
    seq: &[u8],
    barcode_len: usize,
    umi_len: usize,
    whitelist: &HashSet<Vec<u8>>,
    max_edits: usize,
    ctx: &mut MatchContext,
) -> Result<(Vec<u8>, Vec<u8>), DropReason> {
    if seq.len() < barcode_len + umi_len {
        return Err(DropReason::R1TooShort);
    }

    let barcode_raw = &seq[..barcode_len];
    let umi = seq[barcode_len..barcode_len + umi_len].to_vec();

    match best_match(barcode_raw, whitelist, max_edits, ctx) {
        BarcodeMatch::Unique(barcode) => Ok((barcode, umi)),
        BarcodeMatch::NoMatch => Err(DropReason::BarcodeNoMatch),
        BarcodeMatch::Ambiguous => Err(DropReason::BarcodeAmbiguous),
    }
}

fn parse_r2(
    seq: &[u8],
    primer: &[u8],
    constant_len: usize,
    target_len: usize,
) -> Result<Vec<u8>, DropReason> {
    let needed_len = primer.len() + constant_len + target_len;
    if seq.len() < needed_len {
        return Err(DropReason::R2TooShort);
    }

    if &seq[..primer.len()] != primer {
        return Err(DropReason::PrimerMismatch);
    }

    let target_start = primer.len() + constant_len;
    Ok(seq[target_start..target_start + target_len].to_vec())
}

#[derive(Debug)]
struct ParseInputs {
    r1: String,
    r2: String,
    whitelist: String,
    primer: String,
    constant: usize,
    umi_len: usize,
    target_len: usize,
    barcode_mismatches: usize,
}

#[derive(Debug)]
struct ParseStats {
    n_in: u64,
    matched_count: u64,
    dropped_count: u64,
    drop_counts: HashMap<DropReason, u64>,
}

#[derive(Debug)]
struct ParseResult {
    tuple_counts: HashMap<CountKey, u64>,
    stats: ParseStats,
}

fn parse_fastqs(inputs: &ParseInputs) -> ParseResult {
    let (whitelist, barcode_len) = load_whitelist(&inputs.whitelist);
    let mut primer = inputs.primer.as_bytes().to_vec();
    uppercase_ascii_in_place(&mut primer);

    let mut r1_reader = open_read(&inputs.r1);
    let mut r2_reader = open_read(&inputs.r2);

    let mut tuple_counts: HashMap<CountKey, u64> = HashMap::with_capacity(2048);
    let mut drop_counts: HashMap<DropReason, u64> = HashMap::new();

    let mut n_in: u64 = 0;
    let mut matched_count: u64 = 0;
    let mut dropped_count: u64 = 0;

    let mut r1_record = FastqRecord::new();
    let mut r2_record = FastqRecord::new();
    let mut match_ctx = MatchContext::new(barcode_len);

    loop {
        let has_r1 = read_fastq_record(&mut *r1_reader, &mut r1_record).expect("R1 read error");
        let has_r2 = read_fastq_record(&mut *r2_reader, &mut r2_record).expect("R2 read error");

        if has_r1 != has_r2 {
            eprintln!(
                "Error: R1 and R2 have different number of records; mismatch detected at read pair {}",
                n_in + 1
            );
            std::process::exit(1);
        }
        if !has_r1 {
            break;
        }
        n_in += 1;

        let (barcode, umi) = match parse_r1(
            &r1_record.seq,
            barcode_len,
            inputs.umi_len,
            &whitelist,
            inputs.barcode_mismatches,
            &mut match_ctx,
        ) {
            Ok(parsed) => parsed,
            Err(reason) => {
                dropped_count += 1;
                *drop_counts.entry(reason).or_insert(0) += 1;
                continue;
            }
        };

        let target = match parse_r2(&r2_record.seq, &primer, inputs.constant, inputs.target_len) {
            Ok(target) => target,
            Err(reason) => {
                dropped_count += 1;
                *drop_counts.entry(reason).or_insert(0) += 1;
                continue;
            }
        };

        matched_count += 1;
        let key = CountKey {
            barcode,
            umi,
            target,
        };
        *tuple_counts.entry(key).or_insert(0) += 1;
    }

    ParseResult {
        tuple_counts,
        stats: ParseStats {
            n_in,
            matched_count,
            dropped_count,
            drop_counts,
        },
    }
}

fn write_counts_tsv(path: &str, counts: &HashMap<CountKey, u64>) {
    let mut out = open_write(path);
    let mut rows: Vec<_> = counts.iter().collect();
    rows.sort_by(|a, b| {
        a.0.barcode
            .cmp(&b.0.barcode)
            .then(a.0.umi.cmp(&b.0.umi))
            .then(a.0.target.cmp(&b.0.target))
    });

    writeln!(out, "barcode\tumi\ttarget\tcount").expect("output write error");
    for (key, count) in rows {
        writeln!(
            out,
            "{}\t{}\t{}\t{}",
            String::from_utf8_lossy(&key.barcode),
            String::from_utf8_lossy(&key.umi),
            String::from_utf8_lossy(&key.target),
            count
        )
        .expect("output write error");
    }
    out.flush().expect("output flush error");
}

fn strip_suffix_ci_once(s: &str, suffix: &str) -> Option<String> {
    let lower = s.to_ascii_lowercase();
    if lower.ends_with(suffix) {
        Some(s[..s.len().saturating_sub(suffix.len())].to_string())
    } else {
        None
    }
}

fn strip_many_ci(mut s: String, suffixes: &[&str]) -> String {
    loop {
        let mut changed = false;
        for suffix in suffixes {
            if let Some(next) = strip_suffix_ci_once(&s, suffix) {
                s = next;
                changed = true;
                break;
            }
        }
        if !changed {
            break;
        }
    }
    s
}

fn derive_output_prefix(path: &str) -> String {
    let base = Path::new(path)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(path)
        .to_string();

    let mut prefix = base;
    prefix = strip_many_ci(prefix, &[".gz"]);
    prefix = strip_many_ci(prefix, &[".fastq", ".fq", ".tsv", ".txt"]);
    prefix = strip_many_ci(
        prefix,
        &[
            ".parsed",
            ".collapsed",
            ".called",
            ".calls",
            ".r1",
            "_r1",
            "-r1",
            ".r2",
            "_r2",
            "-r2",
        ],
    );
    if prefix.is_empty() {
        "ironthrone".to_string()
    } else {
        prefix
    }
}

fn stage_output_path(prefix: &str, stage: &str) -> String {
    format!("{prefix}.{stage}.tsv")
}

fn read_counts_tsv(path: &str) -> HashMap<CountKey, u64> {
    let reader = open_read(path);
    let mut counts: HashMap<CountKey, u64> = HashMap::with_capacity(2048);
    let mut saw_nonempty = false;

    for (line_no, line) in reader.lines().enumerate() {
        let line = line.unwrap_or_else(|err| {
            eprintln!(
                "Error: failed to read '{}' at line {}: {}",
                path,
                line_no + 1,
                err
            );
            std::process::exit(1);
        });
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }

        if !saw_nonempty && trimmed.eq_ignore_ascii_case("barcode\tumi\ttarget\tcount") {
            saw_nonempty = true;
            continue;
        }
        saw_nonempty = true;

        let mut parts = trimmed.split('\t');
        let (Some(barcode_s), Some(umi_s), Some(target_s), Some(count_s), None) = (
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
        ) else {
            eprintln!(
                "Error: expected 4 tab-separated columns in '{}', line {}",
                path,
                line_no + 1
            );
            std::process::exit(1);
        };

        let mut barcode = barcode_s.as_bytes().to_vec();
        let mut umi = umi_s.as_bytes().to_vec();
        let mut target = target_s.as_bytes().to_vec();
        uppercase_ascii_in_place(&mut barcode);
        uppercase_ascii_in_place(&mut umi);
        uppercase_ascii_in_place(&mut target);

        let count = count_s.parse::<u64>().unwrap_or_else(|err| {
            eprintln!(
                "Error: invalid count '{}' in '{}', line {}: {}",
                count_s,
                path,
                line_no + 1,
                err
            );
            std::process::exit(1);
        });

        let key = CountKey {
            barcode,
            umi,
            target,
        };
        *counts.entry(key).or_insert(0) += count;
    }

    counts
}

fn hamming_within(a: &[u8], b: &[u8], max_distance: usize) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut dist = 0usize;
    for (x, y) in a.iter().zip(b.iter()) {
        if x != y {
            dist += 1;
            if dist > max_distance {
                return false;
            }
        }
    }
    true
}

#[derive(Debug, Default)]
struct CollapseStats {
    barcodes: u64,
    umis_before: u64,
    umis_after: u64,
    components_collapsed: u64,
    merged_umis: u64,
}

fn collapse_counts(
    raw_counts: HashMap<CountKey, u64>,
    max_distance: usize,
) -> (HashMap<CountKey, u64>, CollapseStats) {
    let mut by_barcode: HashMap<Vec<u8>, HashMap<Vec<u8>, HashMap<Vec<u8>, u64>>> = HashMap::new();
    for (key, count) in raw_counts {
        let umi_map = by_barcode.entry(key.barcode).or_default();
        let target_map = umi_map.entry(key.umi).or_default();
        *target_map.entry(key.target).or_insert(0) += count;
    }

    let mut collapsed: HashMap<CountKey, u64> = HashMap::with_capacity(2048);
    let mut stats = CollapseStats::default();

    for (barcode, umi_map) in by_barcode {
        stats.barcodes += 1;

        let mut umi_ids: Vec<Vec<u8>> = umi_map.keys().cloned().collect();
        umi_ids.sort();

        stats.umis_before += umi_ids.len() as u64;
        if umi_ids.is_empty() {
            continue;
        }

        let total_reads: Vec<u64> = umi_ids
            .iter()
            .map(|umi| umi_map.get(umi).expect("UMI key must exist").values().sum())
            .collect();

        let mut seen = vec![false; umi_ids.len()];
        for i in 0..umi_ids.len() {
            if seen[i] {
                continue;
            }

            let mut stack = vec![i];
            let mut component = Vec::new();
            while let Some(idx) = stack.pop() {
                if seen[idx] {
                    continue;
                }
                seen[idx] = true;
                component.push(idx);

                for j in 0..umi_ids.len() {
                    if seen[j] {
                        continue;
                    }
                    if hamming_within(&umi_ids[idx], &umi_ids[j], max_distance) {
                        stack.push(j);
                    }
                }
            }

            stats.umis_after += 1;
            if component.len() > 1 {
                stats.components_collapsed += 1;
            }

            let mut representative = component[0];
            for &idx in &component[1..] {
                if total_reads[idx] > total_reads[representative]
                    || (total_reads[idx] == total_reads[representative]
                        && umi_ids[idx] < umi_ids[representative])
                {
                    representative = idx;
                }
            }

            let rep_umi = umi_ids[representative].clone();
            let mut merged_targets: HashMap<Vec<u8>, u64> = HashMap::new();
            for &idx in &component {
                for (target, count) in umi_map
                    .get(&umi_ids[idx])
                    .expect("UMI key must exist during merge")
                {
                    *merged_targets.entry(target.clone()).or_insert(0) += *count;
                }
            }

            for (target, count) in merged_targets {
                let key = CountKey {
                    barcode: barcode.clone(),
                    umi: rep_umi.clone(),
                    target,
                };
                *collapsed.entry(key).or_insert(0) += count;
            }
        }
    }

    stats.merged_umis = stats.umis_before.saturating_sub(stats.umis_after);
    (collapsed, stats)
}

fn report_parse_summary(stats: &ParseStats, report_unmatched: bool) {
    let yield_pct = if stats.n_in == 0 {
        0.0
    } else {
        (stats.matched_count as f64 / stats.n_in as f64) * 100.0
    };
    eprintln!(
        "[parse] read_pairs={} matched={} dropped={} yield={:.2}%",
        stats.n_in, stats.matched_count, stats.dropped_count, yield_pct
    );

    if report_unmatched {
        let mut reasons: Vec<_> = stats.drop_counts.iter().collect();
        reasons.sort_by_key(|(reason, _)| **reason);
        for (reason, count) in reasons {
            eprintln!("{}\t{}", reason.as_str(), count);
        }
    }
}

fn report_collapse_summary(stats: &CollapseStats, max_distance: usize, report_details: bool) {
    let reduction_pct = if stats.umis_before == 0 {
        0.0
    } else {
        (stats.merged_umis as f64 / stats.umis_before as f64) * 100.0
    };

    eprintln!(
        "[collapse] barcodes={} umi_before={} umi_after={} merged={} reduction={:.2}% max_distance={}",
        stats.barcodes,
        stats.umis_before,
        stats.umis_after,
        stats.merged_umis,
        reduction_pct,
        max_distance
    );

    if report_details {
        eprintln!("components_collapsed\t{}", stats.components_collapsed);
    }
}

#[derive(Args, Debug, Clone)]
struct ParseInputArgs {
    #[arg(long, required = true, help = "R1 FASTQ(.gz) with [BC][UMI]")]
    r1: String,

    #[arg(
        long,
        required = true,
        help = "R2 FASTQ(.gz) with [GoT Primer][Constant][Target]"
    )]
    r2: String,

    #[arg(long, required = true, help = "barcode whitelist file")]
    whitelist: String,

    #[arg(
        long,
        required = true,
        help = "GoT primer sequence expected at start of R2"
    )]
    primer: String,

    #[arg(
        long,
        required = true,
        help = "length of constant region after primer in R2"
    )]
    constant: usize,

    #[arg(long, default_value_t = 12, help = "UMI length")]
    umi_len: usize,

    #[arg(long, default_value_t = 3, help = "target length")]
    target_len: usize,

    #[arg(
        long,
        default_value_t = 1,
        help = "max barcode Hamming edits for whitelist correction"
    )]
    barcode_mismatches: usize,
}

impl From<ParseInputArgs> for ParseInputs {
    fn from(value: ParseInputArgs) -> Self {
        Self {
            r1: value.r1,
            r2: value.r2,
            whitelist: value.whitelist,
            primer: value.primer,
            constant: value.constant,
            umi_len: value.umi_len,
            target_len: value.target_len,
            barcode_mismatches: value.barcode_mismatches,
        }
    }
}

#[derive(Args, Debug)]
struct ParseCommand {
    #[command(flatten)]
    input: ParseInputArgs,

    #[arg(
        short = 'o',
        long,
        help = "output prefix for stage files (default: basename derived from --r1)"
    )]
    output_prefix: Option<String>,

    #[arg(long, help = "print unmatched read categories to stderr")]
    report_unmatched: bool,
}

#[derive(Args, Debug)]
struct CollapseCommand {
    #[arg(
        long,
        required = true,
        help = "input parse TSV with barcode,umi,target,count"
    )]
    input: String,

    #[arg(
        short = 'o',
        long,
        help = "output prefix for stage files (default: basename derived from --input)"
    )]
    output_prefix: Option<String>,

    #[arg(
        long,
        default_value_t = 1,
        help = "max UMI Hamming distance for collapsing"
    )]
    umi_max_distance: usize,

    #[arg(long, help = "print additional collapse diagnostics to stderr")]
    report_collapse: bool,
}

#[derive(Args, Debug)]
struct RunCommand {
    #[command(flatten)]
    input: ParseInputArgs,

    #[arg(
        short = 'o',
        long,
        help = "output prefix for stage files (default: basename derived from --r1)"
    )]
    output_prefix: Option<String>,

    #[arg(long, help = "print unmatched read categories to stderr")]
    report_unmatched: bool,

    #[arg(
        long,
        default_value_t = 1,
        help = "max UMI Hamming distance for collapsing"
    )]
    umi_max_distance: usize,

    #[arg(long, help = "print additional collapse diagnostics to stderr")]
    report_collapse: bool,
}

#[derive(Subcommand, Debug)]
enum Commands {
    Run(RunCommand),
    Parse(ParseCommand),
    Collapse(CollapseCommand),
}

#[derive(Parser, Debug)]
#[command(version, about = "Parse GoT FASTQs and collapse UMIs.")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

fn main() {
    let cli = Cli::parse();
    match cli.command {
        Commands::Parse(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input.r1));
            let parsed_out = stage_output_path(&prefix, "parsed");
            let parse_inputs: ParseInputs = cmd.input.into();
            let parse_result = parse_fastqs(&parse_inputs);
            write_counts_tsv(&parsed_out, &parse_result.tuple_counts);
            report_parse_summary(&parse_result.stats, cmd.report_unmatched);
            eprintln!("[output] {}", parsed_out);
        }
        Commands::Collapse(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input));
            let collapsed_out = stage_output_path(&prefix, "collapsed");
            let raw_counts = read_counts_tsv(&cmd.input);
            let (collapsed_counts, collapse_stats) =
                collapse_counts(raw_counts, cmd.umi_max_distance);
            write_counts_tsv(&collapsed_out, &collapsed_counts);
            report_collapse_summary(&collapse_stats, cmd.umi_max_distance, cmd.report_collapse);
            eprintln!("[output] {}", collapsed_out);
        }
        Commands::Run(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input.r1));
            let parsed_out = stage_output_path(&prefix, "parsed");
            let collapsed_out = stage_output_path(&prefix, "collapsed");

            let parse_inputs: ParseInputs = cmd.input.into();
            let parse_result = parse_fastqs(&parse_inputs);
            report_parse_summary(&parse_result.stats, cmd.report_unmatched);
            write_counts_tsv(&parsed_out, &parse_result.tuple_counts);
            eprintln!("[output] {}", parsed_out);

            let (collapsed_counts, collapse_stats) =
                collapse_counts(parse_result.tuple_counts, cmd.umi_max_distance);
            write_counts_tsv(&collapsed_out, &collapsed_counts);
            report_collapse_summary(&collapse_stats, cmd.umi_max_distance, cmd.report_collapse);
            eprintln!("[output] {}", collapsed_out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(items: &[&[u8]]) -> HashSet<Vec<u8>> {
        items.iter().map(|item| item.to_vec()).collect()
    }

    fn make_counts(items: &[(&[u8], &[u8], &[u8], u64)]) -> HashMap<CountKey, u64> {
        let mut out = HashMap::new();
        for (barcode, umi, target, count) in items {
            out.insert(
                CountKey {
                    barcode: (*barcode).to_vec(),
                    umi: (*umi).to_vec(),
                    target: (*target).to_vec(),
                },
                *count,
            );
        }
        out
    }

    fn count_for(
        counts: &HashMap<CountKey, u64>,
        barcode: &[u8],
        umi: &[u8],
        target: &[u8],
    ) -> u64 {
        counts
            .get(&CountKey {
                barcode: barcode.to_vec(),
                umi: umi.to_vec(),
                target: target.to_vec(),
            })
            .copied()
            .unwrap_or(0)
    }

    #[test]
    fn best_match_resolves_single_edit() {
        let whitelist = set(&[b"ACGT"]);
        let mut ctx = MatchContext::new(4);
        let call = best_match(b"ACGA", &whitelist, 1, &mut ctx);
        assert_eq!(call, BarcodeMatch::Unique(b"ACGT".to_vec()));
    }

    #[test]
    fn best_match_reports_ambiguity() {
        let whitelist = set(&[b"AAAA", b"AAAT"]);
        let mut ctx = MatchContext::new(4);
        let call = best_match(b"AAAG", &whitelist, 1, &mut ctx);
        assert_eq!(call, BarcodeMatch::Ambiguous);
    }

    #[test]
    fn parse_r1_extracts_barcode_and_umi() {
        let whitelist = set(&[b"ACGT"]);
        let mut ctx = MatchContext::new(4);
        let (barcode, umi) =
            parse_r1(b"ACGTTGCA", 4, 4, &whitelist, 0, &mut ctx).expect("parse should pass");
        assert_eq!(barcode, b"ACGT".to_vec());
        assert_eq!(umi, b"TGCA".to_vec());
    }

    #[test]
    fn parse_r1_rejects_short_read() {
        let whitelist = set(&[b"ACGT"]);
        let mut ctx = MatchContext::new(4);
        let err =
            parse_r1(b"ACGT", 4, 4, &whitelist, 0, &mut ctx).expect_err("expected short read");
        assert_eq!(err, DropReason::R1TooShort);
    }

    #[test]
    fn parse_r2_extracts_target() {
        let target =
            parse_r2(b"PRIMERCONSTGTA", b"PRIMER", 5, 3).expect("R2 should parse successfully");
        assert_eq!(target, b"GTA".to_vec());
    }

    #[test]
    fn parse_r2_detects_primer_mismatch() {
        let err = parse_r2(b"XRIMERCONSTGTA", b"PRIMER", 5, 3).expect_err("expected mismatch");
        assert_eq!(err, DropReason::PrimerMismatch);
    }

    #[test]
    fn derive_output_prefix_from_fastq_path() {
        let prefix = derive_output_prefix("test/test.R1.fastq.gz");
        assert_eq!(prefix, "test");
    }

    #[test]
    fn derive_output_prefix_from_stage_file() {
        let prefix = derive_output_prefix("/tmp/sample.parsed.tsv");
        assert_eq!(prefix, "sample");
    }

    #[test]
    fn collapse_merges_near_umis_within_barcode() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 2),
            (b"BC1", b"AAAT", b"WT", 3),
            (b"BC1", b"CCCC", b"MUT", 1),
            (b"BC2", b"AAAA", b"WT", 2),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 1);

        assert_eq!(stats.barcodes, 2);
        assert_eq!(stats.umis_before, 4);
        assert_eq!(stats.umis_after, 3);
        assert_eq!(stats.merged_umis, 1);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"WT"), 5);
        assert_eq!(count_for(&collapsed, b"BC1", b"CCCC", b"MUT"), 1);
        assert_eq!(count_for(&collapsed, b"BC2", b"AAAA", b"WT"), 2);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAA", b"WT"), 0);
    }

    #[test]
    fn collapse_preserves_target_breakdown() {
        let raw = make_counts(&[
            (b"BC1", b"AAAA", b"WT", 8),
            (b"BC1", b"AAAA", b"MUT", 2),
            (b"BC1", b"AAAT", b"WT", 2),
            (b"BC1", b"AAAT", b"MUT", 16),
        ]);
        let (collapsed, stats) = collapse_counts(raw, 1);

        assert_eq!(stats.umis_before, 2);
        assert_eq!(stats.umis_after, 1);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"WT"), 10);
        assert_eq!(count_for(&collapsed, b"BC1", b"AAAT", b"MUT"), 18);
    }
}
