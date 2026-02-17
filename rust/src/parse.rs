use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead};

use crate::io::{load_whitelist, open_read, trim_newline, uppercase_ascii_in_place};
use crate::types::{
    CountKey, CountTable, DropReason, ParseInputs, ParseResult, ParseStats, ToolResult,
};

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

pub fn parse_fastqs(inputs: &ParseInputs) -> ToolResult<ParseResult> {
    let (whitelist, barcode_len) = load_whitelist(&inputs.whitelist)?;
    let mut primer = inputs.primer.as_bytes().to_vec();
    uppercase_ascii_in_place(&mut primer);

    let mut r1_reader = open_read(&inputs.r1)?;
    let mut r2_reader = open_read(&inputs.r2)?;

    let mut tuple_counts: CountTable = HashMap::with_capacity(2048);
    let mut drop_counts: HashMap<DropReason, u64> = HashMap::new();

    let mut n_in: u64 = 0;
    let mut matched_count: u64 = 0;
    let mut dropped_count: u64 = 0;

    let mut r1_record = FastqRecord::new();
    let mut r2_record = FastqRecord::new();
    let mut match_ctx = MatchContext::new(barcode_len);

    loop {
        let has_r1 = read_fastq_record(&mut *r1_reader, &mut r1_record)
            .map_err(|err| format!("R1 read error: {}", err))?;
        let has_r2 = read_fastq_record(&mut *r2_reader, &mut r2_record)
            .map_err(|err| format!("R2 read error: {}", err))?;

        if has_r1 != has_r2 {
            return Err(format!(
                "R1 and R2 have different number of records; mismatch detected at read pair {}",
                n_in + 1
            ));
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

    Ok(ParseResult {
        tuple_counts,
        stats: ParseStats {
            n_in,
            matched_count,
            dropped_count,
            drop_counts,
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(items: &[&[u8]]) -> HashSet<Vec<u8>> {
        items.iter().map(|item| item.to_vec()).collect()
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
}
