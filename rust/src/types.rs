use std::collections::HashMap;

pub const IO_BUF_CAP: usize = 1 << 20;
pub type ToolResult<T> = Result<T, String>;

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum DropReason {
    R1TooShort,
    R2TooShort,
    BarcodeNoMatch,
    BarcodeAmbiguous,
    PrimerMismatch,
}

impl DropReason {
    pub fn as_str(self) -> &'static str {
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
pub struct CountKey {
    pub barcode: Vec<u8>,
    pub umi: Vec<u8>,
    pub target: Vec<u8>,
}

#[derive(Debug, Clone, Eq, PartialEq, Hash)]
pub struct R1UmiKey {
    pub barcode: Vec<u8>,
    pub umi: Vec<u8>,
}

pub type CountTable = HashMap<CountKey, u64>;
pub type R1UmiCountTable = HashMap<R1UmiKey, u64>;
pub type TargetCounts = HashMap<Vec<u8>, u64>;
pub type UmiCounts = HashMap<Vec<u8>, TargetCounts>;
pub type BarcodeCounts = HashMap<Vec<u8>, UmiCounts>;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum PrimerDistanceMode {
    Hamming,
    Levenshtein,
}

#[derive(Debug)]
pub struct ParseInputs {
    pub r1: String,
    pub r2: String,
    pub whitelist: String,
    pub primer: String,
    pub primer_distance_mode: PrimerDistanceMode,
    pub primer_max_distance: usize,
    pub constant: usize,
    pub umi_len: usize,
    pub target_len: usize,
    pub barcode_max_distance: usize,
    pub emit_r1_umi_counts: bool,
}

#[derive(Debug)]
pub struct ParseStats {
    pub n_in: u64,
    pub matched_count: u64,
    pub dropped_count: u64,
    pub drop_counts: HashMap<DropReason, u64>,
}

#[derive(Debug)]
pub struct ParseResult {
    pub tuple_counts: CountTable,
    pub r1_umi_counts: Option<R1UmiCountTable>,
    pub stats: ParseStats,
}

#[derive(Debug, Default)]
pub struct CollapseStats {
    pub barcodes: u64,
    pub umis_before: u64,
    pub umis_after: u64,
    pub components_collapsed: u64,
    pub merged_umis: u64,
}
