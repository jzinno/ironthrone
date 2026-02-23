use clap::{Args, Parser, Subcommand, ValueEnum};

use crate::collapse::collapse_counts;
use crate::io::{
    derive_output_prefix, read_counts_tsv, stage_output_path, write_counts_tsv,
    write_r1_umi_counts_tsv,
};
use crate::parse::parse_fastqs;
use crate::types::{
    CollapseStats, CountKey, CountTable, ParseInputs, ParseResult, ParseStats, PrimerDistanceMode,
    R1UmiCountTable, R1UmiKey, ToolResult,
};

#[derive(Debug, Clone, Copy, Eq, PartialEq, ValueEnum)]
enum PrimerDistanceModeArg {
    Hamming,
    Levenshtein,
}

impl From<PrimerDistanceModeArg> for PrimerDistanceMode {
    fn from(value: PrimerDistanceModeArg) -> Self {
        match value {
            PrimerDistanceModeArg::Hamming => PrimerDistanceMode::Hamming,
            PrimerDistanceModeArg::Levenshtein => PrimerDistanceMode::Levenshtein,
        }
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
        value_enum,
        default_value_t = PrimerDistanceModeArg::Hamming,
        help = "primer distance mode: hamming or levenshtein"
    )]
    primer_distance_mode: PrimerDistanceModeArg,

    #[arg(
        long,
        default_value_t = 0,
        help = "max primer distance allowed at start of R2 using --primer-distance-mode"
    )]
    primer_max_distance: usize,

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
        long = "barcode-max-distance",
        default_value_t = 1,
        help = "max barcode Hamming distance for whitelist correction"
    )]
    barcode_max_distance: usize,

    #[arg(
        long,
        help = "emit <prefix>.r1_umi_counts.tsv with barcode/UMI read counts from R1 before R2 filtering; counts are UMI-collapsed with --umi-max-distance"
    )]
    emit_r1_umi_counts: bool,
}

impl From<ParseInputArgs> for ParseInputs {
    fn from(value: ParseInputArgs) -> Self {
        Self {
            r1: value.r1,
            r2: value.r2,
            whitelist: value.whitelist,
            primer: value.primer,
            primer_distance_mode: value.primer_distance_mode.into(),
            primer_max_distance: value.primer_max_distance,
            constant: value.constant,
            umi_len: value.umi_len,
            target_len: value.target_len,
            barcode_max_distance: value.barcode_max_distance,
            emit_r1_umi_counts: value.emit_r1_umi_counts,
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

    #[arg(
        long,
        default_value_t = 1,
        help = "max UMI Hamming distance for collapsing emitted R1 barcode/UMI counts"
    )]
    umi_max_distance: usize,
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

fn run_parse_stage(
    parse_inputs: &ParseInputs,
    parsed_out: &str,
    r1_umi_counts_out: Option<&str>,
    umi_max_distance: usize,
    report_unmatched: bool,
) -> ToolResult<ParseResult> {
    let parse_result = parse_fastqs(parse_inputs)?;
    write_counts_tsv(parsed_out, &parse_result.tuple_counts)?;
    let mut wrote_r1_umi_counts = false;
    if let Some(path) = r1_umi_counts_out
        && let Some(counts) = parse_result.r1_umi_counts.as_ref()
    {
        let (collapsed_counts, _) = collapse_r1_umi_counts(counts, umi_max_distance);
        write_r1_umi_counts_tsv(path, &collapsed_counts)?;
        wrote_r1_umi_counts = true;
    }
    report_parse_summary(&parse_result.stats, report_unmatched);
    eprintln!("[output] {parsed_out}");
    if wrote_r1_umi_counts && let Some(path) = r1_umi_counts_out {
        eprintln!("[output] {path}");
    }
    Ok(parse_result)
}

fn collapse_r1_umi_counts(
    raw_counts: &R1UmiCountTable,
    umi_max_distance: usize,
) -> (R1UmiCountTable, CollapseStats) {
    let mut as_count_table: CountTable = CountTable::with_capacity(raw_counts.len());
    for (key, count) in raw_counts {
        let count_key = CountKey {
            barcode: key.barcode.clone(),
            umi: key.umi.clone(),
            target: b"R1".to_vec(),
        };
        *as_count_table.entry(count_key).or_insert(0) += *count;
    }

    let (collapsed_count_table, collapse_stats) = collapse_counts(as_count_table, umi_max_distance);

    let mut collapsed_r1_counts: R1UmiCountTable = R1UmiCountTable::with_capacity(raw_counts.len());
    for (key, count) in collapsed_count_table {
        let r1_key = R1UmiKey {
            barcode: key.barcode,
            umi: key.umi,
        };
        *collapsed_r1_counts.entry(r1_key).or_insert(0) += count;
    }

    (collapsed_r1_counts, collapse_stats)
}

fn run_collapse_stage(
    raw_counts: crate::types::CountTable,
    collapsed_out: &str,
    umi_max_distance: usize,
    report_collapse: bool,
) -> ToolResult<()> {
    let (collapsed_counts, collapse_stats) = collapse_counts(raw_counts, umi_max_distance);
    write_counts_tsv(collapsed_out, &collapsed_counts)?;
    report_collapse_summary(&collapse_stats, umi_max_distance, report_collapse);
    eprintln!("[output] {collapsed_out}");
    Ok(())
}

pub fn run() -> ToolResult<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Parse(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input.r1));
            let parsed_out = stage_output_path(&prefix, "parsed");
            let r1_umi_counts_out = cmd
                .input
                .emit_r1_umi_counts
                .then(|| format!("{prefix}.r1_umi_counts.tsv"));
            let parse_inputs: ParseInputs = cmd.input.into();
            let _ = run_parse_stage(
                &parse_inputs,
                &parsed_out,
                r1_umi_counts_out.as_deref(),
                cmd.umi_max_distance,
                cmd.report_unmatched,
            )?;
            Ok(())
        }
        Commands::Collapse(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input));
            let collapsed_out = stage_output_path(&prefix, "collapsed");
            let raw_counts = read_counts_tsv(&cmd.input)?;
            run_collapse_stage(
                raw_counts,
                &collapsed_out,
                cmd.umi_max_distance,
                cmd.report_collapse,
            )
        }
        Commands::Run(cmd) => {
            let prefix = cmd
                .output_prefix
                .unwrap_or_else(|| derive_output_prefix(&cmd.input.r1));
            let parsed_out = stage_output_path(&prefix, "parsed");
            let collapsed_out = stage_output_path(&prefix, "collapsed");
            let r1_umi_counts_out = cmd
                .input
                .emit_r1_umi_counts
                .then(|| format!("{prefix}.r1_umi_counts.tsv"));
            let parse_inputs: ParseInputs = cmd.input.into();
            let parse_result = run_parse_stage(
                &parse_inputs,
                &parsed_out,
                r1_umi_counts_out.as_deref(),
                cmd.umi_max_distance,
                cmd.report_unmatched,
            )?;
            run_collapse_stage(
                parse_result.tuple_counts,
                &collapsed_out,
                cmd.umi_max_distance,
                cmd.report_collapse,
            )
        }
    }
}
