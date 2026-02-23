use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead};
use triple_accel::hamming::hamming;
use triple_accel::levenshtein::levenshtein_simd_k;

use crate::io::{load_whitelist, open_read, trim_newline, uppercase_ascii_in_place};
use crate::types::{
    CountKey, CountTable, DropReason, ParseInputs, ParseResult, ParseStats, PrimerDistanceMode,
    R1UmiCountTable, R1UmiKey, ToolResult,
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

fn primer_distance_within(
    a: &[u8],
    b: &[u8],
    metric: PrimerDistanceMode,
    max_distance: usize,
) -> bool {
    let max_distance = match u32::try_from(max_distance) {
        Ok(distance) => distance,
        Err(_) => return true,
    };

    match metric {
        PrimerDistanceMode::Hamming => {
            if a.len() != b.len() {
                return false;
            }
            hamming(a, b) <= max_distance
        }
        PrimerDistanceMode::Levenshtein => levenshtein_simd_k(a, b, max_distance).is_some(),
    }
}

fn deduce_levenshtein_primer_end(
    seq: &[u8],
    primer: &[u8],
    max_distance: usize,
    max_end_from_len: usize,
) -> Option<usize> {
    let max_distance_u32 = match u32::try_from(max_distance) {
        Ok(distance) => distance,
        Err(_) => u32::MAX,
    };
    let primer_len = primer.len();
    let min_end = primer_len.saturating_sub(max_distance);
    let max_end = primer_len
        .saturating_add(max_distance)
        .min(max_end_from_len);

    if min_end > max_end {
        return None;
    }

    let mut best: Option<(u32, usize)> = None;
    for end in min_end..=max_end {
        let Some(dist) = levenshtein_simd_k(primer, &seq[..end], max_distance_u32) else {
            continue;
        };

        let replace = match best {
            None => true,
            Some((best_dist, best_end)) => {
                dist < best_dist
                    || (dist == best_dist
                        && (end.abs_diff(primer_len), end)
                            < (best_end.abs_diff(primer_len), best_end))
            }
        };

        if replace {
            best = Some((dist, end));
        }
    }

    best.map(|(_, end)| end)
}

fn parse_r2(
    seq: &[u8],
    primer: &[u8],
    primer_distance_mode: PrimerDistanceMode,
    primer_max_distance: usize,
    constant_len: usize,
    target_len: usize,
) -> Result<Vec<u8>, DropReason> {
    match primer_distance_mode {
        PrimerDistanceMode::Hamming => {
            let needed_len = primer.len() + constant_len + target_len;
            if seq.len() < needed_len {
                return Err(DropReason::R2TooShort);
            }

            if !primer_distance_within(
                &seq[..primer.len()],
                primer,
                primer_distance_mode,
                primer_max_distance,
            ) {
                return Err(DropReason::PrimerMismatch);
            }

            let target_start = primer.len() + constant_len;
            Ok(seq[target_start..target_start + target_len].to_vec())
        }
        PrimerDistanceMode::Levenshtein => {
            let trailing_len = constant_len + target_len;
            let Some(max_primer_end_from_len) = seq.len().checked_sub(trailing_len) else {
                return Err(DropReason::R2TooShort);
            };

            let min_primer_end = primer.len().saturating_sub(primer_max_distance);
            if max_primer_end_from_len < min_primer_end {
                return Err(DropReason::R2TooShort);
            }

            let primer_end = deduce_levenshtein_primer_end(
                seq,
                primer,
                primer_max_distance,
                max_primer_end_from_len,
            )
            .ok_or(DropReason::PrimerMismatch)?;

            let target_start = primer_end + constant_len;
            Ok(seq[target_start..target_start + target_len].to_vec())
        }
    }
}

pub fn parse_fastqs(inputs: &ParseInputs) -> ToolResult<ParseResult> {
    let (whitelist, barcode_len) = load_whitelist(&inputs.whitelist)?;
    let mut primer = inputs.primer.as_bytes().to_vec();
    uppercase_ascii_in_place(&mut primer);

    let mut r1_reader = open_read(&inputs.r1)?;
    let mut r2_reader = open_read(&inputs.r2)?;

    let mut tuple_counts: CountTable = HashMap::with_capacity(2048);
    let mut r1_umi_counts: Option<R1UmiCountTable> = if inputs.emit_r1_umi_counts {
        Some(HashMap::with_capacity(2048))
    } else {
        None
    };
    let mut drop_counts: HashMap<DropReason, u64> = HashMap::new();

    let mut n_in: u64 = 0;
    let mut matched_count: u64 = 0;
    let mut dropped_count: u64 = 0;

    let mut r1_record = FastqRecord::new();
    let mut r2_record = FastqRecord::new();
    let mut match_ctx = MatchContext::new(barcode_len);

    loop {
        let has_r1 = read_fastq_record(&mut *r1_reader, &mut r1_record)
            .map_err(|err| format!("R1 read error: {err}"))?;
        let has_r2 = read_fastq_record(&mut *r2_reader, &mut r2_record)
            .map_err(|err| format!("R2 read error: {err}"))?;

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
            inputs.barcode_max_distance,
            &mut match_ctx,
        ) {
            Ok(parsed) => parsed,
            Err(reason) => {
                dropped_count += 1;
                *drop_counts.entry(reason).or_insert(0) += 1;
                continue;
            }
        };

        if let Some(counts) = &mut r1_umi_counts {
            let key = R1UmiKey {
                barcode: barcode.clone(),
                umi: umi.clone(),
            };
            *counts.entry(key).or_insert(0) += 1;
        }

        let target = match parse_r2(
            &r2_record.seq,
            &primer,
            inputs.primer_distance_mode,
            inputs.primer_max_distance,
            inputs.constant,
            inputs.target_len,
        ) {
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
        r1_umi_counts,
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
    use std::fs;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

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
        let target = parse_r2(
            b"PRIMERCONSTGTA",
            b"PRIMER",
            PrimerDistanceMode::Hamming,
            0,
            5,
            3,
        )
        .expect("R2 should parse successfully");
        assert_eq!(target, b"GTA".to_vec());
    }

    #[test]
    fn parse_r2_detects_primer_mismatch() {
        let err = parse_r2(
            b"XRIMERCONSTGTA",
            b"PRIMER",
            PrimerDistanceMode::Hamming,
            0,
            5,
            3,
        )
        .expect_err("expected mismatch");
        assert_eq!(err, DropReason::PrimerMismatch);
    }

    #[test]
    fn parse_r2_allows_primer_mismatch_within_distance() {
        let target = parse_r2(
            b"XRIMERCONSTGTA",
            b"PRIMER",
            PrimerDistanceMode::Hamming,
            1,
            5,
            3,
        )
        .expect("R2 should parse with one primer mismatch allowed");
        assert_eq!(target, b"GTA".to_vec());
    }

    #[test]
    fn parse_r2_levenshtein_accepts_shifted_primer() {
        let target = parse_r2(
            b"AACGCCGTA",
            b"ACGT",
            PrimerDistanceMode::Levenshtein,
            2,
            2,
            3,
        )
        .expect("R2 should parse with two edits in levenshtein mode");
        assert_eq!(target, b"GTA".to_vec());
    }

    #[test]
    fn parse_r2_hamming_rejects_shifted_primer() {
        let err = parse_r2(b"AACGCCGTA", b"ACGT", PrimerDistanceMode::Hamming, 2, 2, 3)
            .expect_err("shifted primer should fail in hamming mode");
        assert_eq!(err, DropReason::PrimerMismatch);
    }

    #[test]
    fn parse_r2_levenshtein_still_checks_r2_length() {
        let err = parse_r2(b"AACGCC", b"ACGT", PrimerDistanceMode::Levenshtein, 2, 2, 3)
            .expect_err("short R2 should fail before primer matching");
        assert_eq!(err, DropReason::R2TooShort);
    }

    #[test]
    fn parse_r2_levenshtein_respects_max_distance() {
        let err = parse_r2(
            b"AACGCCGTA",
            b"ACGT",
            PrimerDistanceMode::Levenshtein,
            1,
            2,
            3,
        )
        .expect_err("primer distance should exceed max edits");
        assert_eq!(err, DropReason::PrimerMismatch);
    }

    #[test]
    fn parse_r2_levenshtein_deduces_boundary_for_primer_indel_example() {
        let primer = b"CGCCCCATCTTCATCATCACTGAGTACA";
        let canonical_seq = b"CGCCCCATCTTCATCATCACTGAGTACATGGCCAATGGCTCCCTCCTGAA";
        let indel_seq = b"CGCCCCATTTCATCATCACTGAGTACATGGCCAATGGCTCCCTCCTGAAC";

        let canonical_target = parse_r2(
            canonical_seq,
            primer,
            PrimerDistanceMode::Levenshtein,
            1,
            11,
            3,
        )
        .expect("canonical sequence should parse");
        assert_eq!(canonical_target, b"TCC".to_vec());

        let indel_target = parse_r2(indel_seq, primer, PrimerDistanceMode::Levenshtein, 1, 11, 3)
            .expect("indel sequence should parse in levenshtein mode");
        assert_eq!(indel_target, b"TCC".to_vec());
        assert_ne!(indel_target, b"CCC".to_vec());
    }

    #[test]
    fn parse_r2_hamming_keeps_prior_behavior_on_primer_indel_example() {
        let err = parse_r2(
            b"CGCCCCATTTCATCATCACTGAGTACATGGCCAATGGCTCCCTCCTGAAC",
            b"CGCCCCATCTTCATCATCACTGAGTACA",
            PrimerDistanceMode::Hamming,
            1,
            11,
            3,
        )
        .expect_err("hamming mode should still reject this indel primer");
        assert_eq!(err, DropReason::PrimerMismatch);
    }

    #[test]
    fn parse_r2_hamming_still_accepts_exact_match() {
        let target = parse_r2(b"ACGTCCGTA", b"ACGT", PrimerDistanceMode::Hamming, 0, 2, 3)
            .expect("exact hamming match should parse");
        assert_eq!(target, b"GTA".to_vec());
    }

    fn write_text(path: &PathBuf, body: &str) {
        fs::write(path, body).expect("failed to write test file");
    }

    #[test]
    fn parse_fastqs_emits_r1_umi_counts_before_r2_filtering() {
        let mut dir = std::env::temp_dir();
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before unix epoch")
            .as_nanos();
        dir.push(format!(
            "ironthrone-parse-test-{}-{}",
            std::process::id(),
            ts
        ));
        fs::create_dir_all(&dir).expect("failed to create temp dir");

        let whitelist_path = dir.join("whitelist.txt");
        let r1_path = dir.join("reads.R1.fastq");
        let r2_path = dir.join("reads.R2.fastq");

        write_text(&whitelist_path, "ACGT\n");
        write_text(
            &r1_path,
            "@r1/1\nACGTTGCA\n+\nFFFFFFFF\n@r2/1\nACGTTGCA\n+\nFFFFFFFF\n",
        );
        write_text(
            &r2_path,
            "@r1/2\nPRIMERCONSTAAA\n+\nFFFFFFFFFFFFFF\n@r2/2\nXRIMERCONSTAAA\n+\nFFFFFFFFFFFFFF\n",
        );

        let inputs = ParseInputs {
            r1: r1_path.to_string_lossy().into_owned(),
            r2: r2_path.to_string_lossy().into_owned(),
            whitelist: whitelist_path.to_string_lossy().into_owned(),
            primer: "PRIMER".to_string(),
            primer_distance_mode: PrimerDistanceMode::Hamming,
            primer_max_distance: 0,
            constant: 5,
            umi_len: 4,
            target_len: 3,
            barcode_max_distance: 0,
            emit_r1_umi_counts: true,
        };

        let result = parse_fastqs(&inputs).expect("parse should succeed");
        assert_eq!(result.stats.n_in, 2);
        assert_eq!(result.stats.matched_count, 1);
        assert_eq!(result.stats.dropped_count, 1);
        assert_eq!(
            result
                .stats
                .drop_counts
                .get(&DropReason::PrimerMismatch)
                .copied(),
            Some(1)
        );

        let tuple_key = CountKey {
            barcode: b"ACGT".to_vec(),
            umi: b"TGCA".to_vec(),
            target: b"AAA".to_vec(),
        };
        assert_eq!(result.tuple_counts.get(&tuple_key).copied(), Some(1));

        let r1_key = R1UmiKey {
            barcode: b"ACGT".to_vec(),
            umi: b"TGCA".to_vec(),
        };
        let r1_counts = result
            .r1_umi_counts
            .as_ref()
            .expect("r1 umi counts should be present");
        assert_eq!(r1_counts.get(&r1_key).copied(), Some(2));

        fs::remove_dir_all(&dir).expect("failed to clean temp dir");
    }

    #[test]
    fn parse_fastqs_levenshtein_deduces_target_for_user_indel_example() {
        let mut dir = std::env::temp_dir();
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before unix epoch")
            .as_nanos();
        dir.push(format!(
            "ironthrone-parse-levenshtein-test-{}-{}",
            std::process::id(),
            ts
        ));
        fs::create_dir_all(&dir).expect("failed to create temp dir");

        let whitelist_path = dir.join("whitelist.txt");
        let r1_path = dir.join("reads.R1.fastq");
        let r2_path = dir.join("reads.R2.fastq");

        write_text(&whitelist_path, "ACGT\n");
        write_text(
            &r1_path,
            "@r1/1\nACGTTGCA\n+\nFFFFFFFF\n@r2/1\nACGTTGCA\n+\nFFFFFFFF\n",
        );
        write_text(
            &r2_path,
            "@r1/2\nCGCCCCATCTTCATCATCACTGAGTACATGGCCAATGGCTCCCTCCTGAA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n@r2/2\nCGCCCCATTTCATCATCACTGAGTACATGGCCAATGGCTCCCTCCTGAAC\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
        );

        let inputs = ParseInputs {
            r1: r1_path.to_string_lossy().into_owned(),
            r2: r2_path.to_string_lossy().into_owned(),
            whitelist: whitelist_path.to_string_lossy().into_owned(),
            primer: "CGCCCCATCTTCATCATCACTGAGTACA".to_string(),
            primer_distance_mode: PrimerDistanceMode::Levenshtein,
            primer_max_distance: 1,
            constant: 11,
            umi_len: 4,
            target_len: 3,
            barcode_max_distance: 1,
            emit_r1_umi_counts: false,
        };

        let result = parse_fastqs(&inputs).expect("parse should succeed");
        assert_eq!(result.stats.n_in, 2);
        assert_eq!(result.stats.matched_count, 2);
        assert_eq!(result.stats.dropped_count, 0);

        let tuple_key = CountKey {
            barcode: b"ACGT".to_vec(),
            umi: b"TGCA".to_vec(),
            target: b"TCC".to_vec(),
        };
        assert_eq!(result.tuple_counts.get(&tuple_key).copied(), Some(2));

        fs::remove_dir_all(&dir).expect("failed to clean temp dir");
    }
}
