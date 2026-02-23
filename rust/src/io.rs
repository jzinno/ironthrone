use flate2::read::MultiGzDecoder;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::types::{CountKey, CountTable, IO_BUF_CAP, R1UmiCountTable, ToolResult};

pub fn open_read(path: &str) -> ToolResult<Box<dyn BufRead>> {
    let file =
        File::open(path).map_err(|err| format!("Failed to open file '{path}': {err}"))?;
    if path.ends_with(".gz") {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_CAP,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_CAP, file)))
    }
}

pub fn open_write(path: &str) -> ToolResult<Box<dyn Write>> {
    let file = File::create(path)
        .map_err(|err| format!("Failed to create output file '{path}': {err}"))?;
    Ok(Box::new(BufWriter::with_capacity(IO_BUF_CAP, file)))
}

pub fn trim_newline(v: &mut Vec<u8>) {
    while let Some(&last) = v.last() {
        if last == b'\n' || last == b'\r' {
            v.pop();
        } else {
            break;
        }
    }
}

pub fn uppercase_ascii_in_place(v: &mut [u8]) {
    for base in v {
        base.make_ascii_uppercase();
    }
}

pub fn load_whitelist(path: &str) -> ToolResult<(HashSet<Vec<u8>>, usize)> {
    let reader = open_read(path)?;
    let mut set = HashSet::new();
    let mut lengths = HashSet::new();

    for (line_no, line) in reader.lines().enumerate() {
        let line = line.map_err(|err| format!("Read error in '{path}': {err}"))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut entry = trimmed
            .split_whitespace()
            .next()
            .ok_or_else(|| format!("Invalid whitelist line in '{path}': '{line}'"))?
            .as_bytes()
            .to_vec();
        if entry.ends_with(b"-1") {
            entry.truncate(entry.len().saturating_sub(2));
        }
        if entry.is_empty() {
            return Err(format!(
                "[whitelist:{}] invalid barcode at line {}: '{}'",
                path,
                line_no + 1,
                line
            ));
        }
        uppercase_ascii_in_place(&mut entry);
        lengths.insert(entry.len());
        set.insert(entry);
    }

    if set.is_empty() {
        return Err(format!("[whitelist:{path}] file contained no barcodes"));
    }

    if lengths.len() != 1 {
        return Err(format!(
            "[whitelist:{path}] entries must have uniform length; got {lengths:?}"
        ));
    }

    Ok((
        set,
        *lengths.iter().next().expect("length set cannot be empty"),
    ))
}

pub fn write_counts_tsv(path: &str, counts: &CountTable) -> ToolResult<()> {
    let mut out = open_write(path)?;
    let mut rows: Vec<_> = counts.iter().collect();
    rows.sort_by(|a, b| {
        a.0.barcode
            .cmp(&b.0.barcode)
            .then(a.0.umi.cmp(&b.0.umi))
            .then(a.0.target.cmp(&b.0.target))
    });

    writeln!(out, "barcode\tumi\ttarget\tcount")
        .map_err(|err| format!("output write error for '{path}': {err}"))?;
    for (key, count) in rows {
        writeln!(
            out,
            "{}\t{}\t{}\t{}",
            String::from_utf8_lossy(&key.barcode),
            String::from_utf8_lossy(&key.umi),
            String::from_utf8_lossy(&key.target),
            count
        )
        .map_err(|err| format!("output write error for '{path}': {err}"))?;
    }
    out.flush()
        .map_err(|err| format!("output flush error for '{path}': {err}"))?;
    Ok(())
}

pub fn write_r1_umi_counts_tsv(path: &str, counts: &R1UmiCountTable) -> ToolResult<()> {
    let mut out = open_write(path)?;
    let mut rows: Vec<_> = counts.iter().collect();
    rows.sort_by(|a, b| a.0.barcode.cmp(&b.0.barcode).then(a.0.umi.cmp(&b.0.umi)));

    writeln!(out, "barcode\tumi\tcount")
        .map_err(|err| format!("output write error for '{path}': {err}"))?;
    for (key, count) in rows {
        writeln!(
            out,
            "{}\t{}\t{}",
            String::from_utf8_lossy(&key.barcode),
            String::from_utf8_lossy(&key.umi),
            count
        )
        .map_err(|err| format!("output write error for '{path}': {err}"))?;
    }
    out.flush()
        .map_err(|err| format!("output flush error for '{path}': {err}"))?;
    Ok(())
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

pub fn derive_output_prefix(path: &str) -> String {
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

pub fn stage_output_path(prefix: &str, stage: &str) -> String {
    format!("{prefix}.{stage}.tsv")
}

pub fn read_counts_tsv(path: &str) -> ToolResult<CountTable> {
    let reader = open_read(path)?;
    let mut counts: CountTable = CountTable::with_capacity(2048);
    let mut saw_nonempty = false;

    for (line_no, line) in reader.lines().enumerate() {
        let line = line
            .map_err(|err| format!("failed to read '{}' at line {}: {}", path, line_no + 1, err))?;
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
            return Err(format!(
                "expected 4 tab-separated columns in '{}', line {}",
                path,
                line_no + 1
            ));
        };

        let mut barcode = barcode_s.as_bytes().to_vec();
        let mut umi = umi_s.as_bytes().to_vec();
        let mut target = target_s.as_bytes().to_vec();
        uppercase_ascii_in_place(&mut barcode);
        uppercase_ascii_in_place(&mut umi);
        uppercase_ascii_in_place(&mut target);

        let count = count_s.parse::<u64>().map_err(|err| {
            format!(
                "invalid count '{}' in '{}', line {}: {}",
                count_s,
                path,
                line_no + 1,
                err
            )
        })?;

        let key = CountKey {
            barcode,
            umi,
            target,
        };
        *counts.entry(key).or_insert(0) += count;
    }

    Ok(counts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn unique_temp_path(file_name: &str) -> PathBuf {
        let mut path = std::env::temp_dir();
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before unix epoch")
            .as_nanos();
        path.push(format!(
            "ironthrone-io-test-{}-{}-{}",
            std::process::id(),
            ts,
            file_name
        ));
        path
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
    fn load_whitelist_strips_dash_one_suffix() {
        let path = unique_temp_path("whitelist.txt");
        fs::write(&path, "acgt-1\nTGCA\n").expect("failed to write whitelist fixture");

        let (whitelist, barcode_len) = load_whitelist(&path.to_string_lossy())
            .expect("whitelist should parse after stripping suffix");
        assert_eq!(barcode_len, 4);
        assert!(whitelist.contains(b"ACGT".as_slice()));
        assert!(whitelist.contains(b"TGCA".as_slice()));

        fs::remove_file(&path).expect("failed to remove whitelist fixture");
    }
}
