//! Zero-allocation BED record parsing, format classification, zero-length coordinate handling,
//! exact bedtools v2.31.1 overlap semantics, UCSC BinTree key calculation, and name checking.

use memchr::memchr;

use crate::io::{parse_nonneg_i64, sniff_file_prefix, FastPathError, FastPathResult};

/// Strand value matching bedtools `Record::strandType`.
#[repr(u8)]
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Strand {
    Unknown = 0,
    Forward = 1,
    Reverse = 2,
}

/// BED schema classification matching bedtools `FileRecordTypeChecker`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum BedSchema {
    Bed3,
    Bed4,
    BedGraph,
    Bed5,
    Bed6,
    Bed12,
    Bed6Plus(usize),
    BedPlus(usize),
}

impl BedSchema {
    #[inline]
    pub fn num_fields(self) -> usize {
        match self {
            BedSchema::Bed3 => 3,
            BedSchema::Bed4 | BedSchema::BedGraph => 4,
            BedSchema::Bed5 => 5,
            BedSchema::Bed6 => 6,
            BedSchema::Bed12 => 12,
            BedSchema::Bed6Plus(n) | BedSchema::BedPlus(n) => n,
        }
    }

    #[inline]
    pub fn has_strand(self) -> bool {
        matches!(
            self,
            BedSchema::Bed6 | BedSchema::Bed12 | BedSchema::Bed6Plus(_) | BedSchema::BedPlus(_)
        )
    }

    /// Exact NULL record representation matching `Bed*Interval::printNull` in bedtools v2.31.1.
    pub fn null_record_bytes(self) -> Vec<u8> {
        let mut out = Vec::with_capacity(32);
        match self {
            BedSchema::Bed3 => out.extend_from_slice(b".\t-1\t-1"),
            BedSchema::Bed4 | BedSchema::BedGraph => out.extend_from_slice(b".\t-1\t-1\t."),
            BedSchema::Bed5 => out.extend_from_slice(b".\t-1\t-1\t.\t-1"),
            BedSchema::Bed6 => out.extend_from_slice(b".\t-1\t-1\t.\t-1\t."),
            BedSchema::Bed12 => out.extend_from_slice(b".\t-1\t-1\t.\t-1\t.\t.\t.\t.\t.\t.\t."),
            BedSchema::Bed6Plus(n) | BedSchema::BedPlus(n) => {
                out.extend_from_slice(b".\t-1\t-1");
                for _ in 3..n {
                    out.extend_from_slice(b"\t.");
                }
            }
        }
        out
    }
}

/// Exact match to bedtools `ParseTools::isHeaderLine`.
#[inline]
pub fn is_header_line(line: &[u8]) -> bool {
    if line.is_empty() {
        return false;
    }
    let b0 = line[0];
    if b0 == b'>' || b0 == b'!' || b0 == b'#' {
        return true;
    }
    if line.len() >= 5 {
        let lower_eq = |slice: &[u8], target: &[u8]| -> bool {
            slice.len() >= target.len()
                && slice
                    .iter()
                    .zip(target.iter())
                    .all(|(&a, &b)| a.to_ascii_lowercase() == b)
        };
        if line.len() > 6
            && lower_eq(line, b"chrom")
            && line[5].is_ascii_whitespace()
            && !line[6].is_ascii_digit()
        {
            return true;
        }
        if line.len() > 4
            && lower_eq(line, b"chr")
            && line[3].is_ascii_whitespace()
            && !line[4].is_ascii_digit()
        {
            return true;
        }
        if lower_eq(line, b"browser") {
            return true;
        }
        if lower_eq(line, b"track") {
            return true;
        }
        if lower_eq(line, b"visibility") {
            return true;
        }
    }
    false
}

/// Check if a byte slice matches bedtools `isNumeric` (optional sign, digits, optional decimal/exp).
pub fn is_numeric_bedtools(s: &[u8]) -> bool {
    if s.is_empty() {
        return false;
    }
    let st = match std::str::from_utf8(s) {
        Ok(v) => v,
        Err(_) => return false,
    };
    let mut saw_digit = false;
    let bytes = st.as_bytes();
    let mut i = 0;
    if bytes[i] == b'-' || bytes[i] == b'+' {
        i += 1;
    }
    let mut saw_dot = false;
    let mut saw_e = false;
    while i < bytes.len() {
        let c = bytes[i];
        if c.is_ascii_digit() {
            saw_digit = true;
        } else if c == b'.' && !saw_dot && !saw_e {
            saw_dot = true;
        } else if (c == b'e' || c == b'E') && !saw_e && saw_digit {
            saw_e = true;
            saw_digit = false;
            if i + 1 < bytes.len() && (bytes[i + 1] == b'+' || bytes[i + 1] == b'-') {
                i += 1;
            }
        } else {
            return false;
        }
        i += 1;
    }
    saw_digit
}

#[inline]
fn is_strand_token(tok: &[u8]) -> bool {
    tok.len() == 1 && matches!(tok[0], b'+' | b'-' | b'.')
}

/// Sniff a file's prefix to verify it is a valid tab-delimited BED file (not VCF/GFF/BAM/CRAM/empty)
/// and classify its exact `BedSchema`. Returns `Err(Fallback)` for any non-BED or unusual input.
pub fn sniff_bed_schema(path: &str) -> FastPathResult<BedSchema> {
    let prefix = sniff_file_prefix(path, 65536)?;
    if prefix.starts_with(b"##fileformat=VCF") {
        return Err(FastPathError::Fallback);
    }

    let mut pos = 0usize;
    let mut first_data_line: Option<&[u8]> = None;
    while pos < prefix.len() {
        let (start, end) = match memchr(b'\n', &prefix[pos..]) {
            Some(rel) => {
                let s = pos;
                let e = pos + rel;
                pos = e + 1;
                (s, e)
            }
            None => {
                let s = pos;
                let e = prefix.len();
                pos = e;
                // Only use unterminated line if entire file fit inside prefix (< 65536).
                if prefix.len() == 65536 {
                    break;
                }
                (s, e)
            }
        };
        let mut line = &prefix[start..end];
        if line.last() == Some(&b'\r') {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() || is_header_line(line) {
            continue;
        }
        first_data_line = Some(line);
        break;
    }

    let line = first_data_line.ok_or(FastPathError::Fallback)?;

    // Reject whitespace-delimited (non-tab) files; let upstream handle space-delimited BED.
    let mut fields: Vec<&[u8]> = Vec::with_capacity(16);
    let mut fpos = 0usize;
    while let Some(rel) = memchr(b'\t', &line[fpos..]) {
        fields.push(&line[fpos..fpos + rel]);
        fpos += rel + 1;
    }
    fields.push(&line[fpos..]);

    let n = fields.len();
    if n < 3 {
        return Err(FastPathError::Fallback);
    }
    if fields.last().map(|f| f.is_empty()).unwrap_or(false) {
        return Err(FastPathError::Fallback);
    }
    // Verify consistent field count across sampled lines in the sniffed prefix
    // (matches FileRecordTypeChecker::scanBuffer extra-TAB / field-count error detection).
    let mut checked_lines = 0usize;
    while pos < prefix.len() && checked_lines < 64 {
        let (s, e) = match memchr(b'\n', &prefix[pos..]) {
            Some(rel) => {
                let s = pos;
                let e = pos + rel;
                pos = e + 1;
                (s, e)
            }
            None => {
                if prefix.len() == 65536 {
                    break;
                }
                let s = pos;
                let e = prefix.len();
                pos = e;
                (s, e)
            }
        };
        let mut l = &prefix[s..e];
        if l.last() == Some(&b'\r') {
            l = &l[..l.len() - 1];
        }
        if l.is_empty() {
            continue;
        }
        let mut tabs = 0usize;
        let mut p = 0usize;
        while let Some(rel) = memchr(b'\t', &l[p..]) {
            tabs += 1;
            p += rel + 1;
        }
        if tabs + 1 != n || l.ends_with(b"\t") {
            return Err(FastPathError::Fallback);
        }
        checked_lines += 1;
    }
    // Verify BED coordinates: col 0 non-empty chrom, col 1 & 2 non-negative integers with start <= end.
    if fields[0].is_empty() {
        return Err(FastPathError::Fallback);
    }
    let start = parse_nonneg_i64(fields[1]).ok_or(FastPathError::Fallback)?;
    let end = parse_nonneg_i64(fields[2]).ok_or(FastPathError::Fallback)?;
    if end < start {
        return Err(FastPathError::Fallback);
    }
    // Reject GFF (9 fields where col 3 & 4 are ints and col 1 & 2 are not ints - already rejected
    // above because col 1 & 2 must be ints! Still double-check classic VCF/GFF traps).
    // Note: In bedtools, if cols 1 and 2 are valid nonneg ints with start <= end, isBedFormat() is true!

    let schema = if n == 3 {
        BedSchema::Bed3
    } else if n == 4 {
        if is_numeric_bedtools(fields[3]) {
            BedSchema::BedGraph
        } else {
            // If col4 is a strand char, upstream has special Bed4 strand quirks; check cleanly.
            BedSchema::Bed4
        }
    } else if n == 5 && is_numeric_bedtools(fields[4]) {
        BedSchema::Bed5
    } else if n == 6 && is_strand_token(fields[5]) {
        // Note: bedtools passesBed6 checks isNumeric(col4) || col4 == "." and isStrandField(col5).
        if is_numeric_bedtools(fields[4]) || fields[4] == b"." {
            BedSchema::Bed6
        } else {
            BedSchema::Bed6Plus(6)
        }
    } else if n == 12
        && is_strand_token(fields[5])
        && parse_nonneg_i64(fields[6]).is_some()
        && parse_nonneg_i64(fields[7]).is_some()
        && parse_nonneg_i64(fields[9]).is_some()
    {
        BedSchema::Bed12
    } else if n >= 6 && is_strand_token(fields[5]) {
        BedSchema::Bed6Plus(n)
    } else {
        BedSchema::BedPlus(n)
    };

    Ok(schema)
}

/// Zero-copy parsed BED line reference.
#[derive(Copy, Clone, Debug)]
pub struct ParsedBed<'a> {
    pub chrom: &'a [u8],
    pub orig_start: i64,
    pub orig_end: i64,
    /// Zero-length adjusted start (`orig_start - 1` if `orig_start == orig_end`).
    pub adj_start: i64,
    /// Zero-length adjusted end (`orig_end + 1` if `orig_start == orig_end`).
    pub adj_end: i64,
    pub zero_len: bool,
    pub strand: Strand,
    /// Byte offset where column 3 starts (after the 3rd tab), or `line.len()` for BED3.
    pub rest_offset: usize,
    pub raw_line: &'a [u8],
}

/// Parse a single tab-delimited BED data line with zero allocations.
/// Returns `None` if malformed (caller can handle or error).
#[inline]
pub fn parse_bed_line(line: &[u8]) -> Option<ParsedBed<'_>> {
    let t1 = memchr(b'\t', line)?;
    let chrom = &line[..t1];
    if chrom.is_empty() {
        return None;
    }
    let after1 = &line[t1 + 1..];
    let t2_rel = memchr(b'\t', after1)?;
    let start_bytes = &after1[..t2_rel];
    let orig_start = parse_nonneg_i64(start_bytes)?;

    let t2 = t1 + 1 + t2_rel;
    let after2 = &line[t2 + 1..];
    let (end_bytes, rest_offset) = match memchr(b'\t', after2) {
        Some(t3_rel) => (&after2[..t3_rel], t2 + 1 + t3_rel),
        None => (after2, line.len()),
    };
    let orig_end = parse_nonneg_i64(end_bytes)?;
    if orig_end < orig_start {
        return None;
    }

    let (adj_start, adj_end, zero_len) = if orig_start == orig_end {
        (orig_start - 1, orig_end + 1, true)
    } else {
        (orig_start, orig_end, false)
    };

    // Extract strand from column 6 (index 5) if present.
    let strand = if rest_offset < line.len() {
        extract_strand_col6(&line[rest_offset + 1..])
    } else {
        Strand::Unknown
    };

    Some(ParsedBed {
        chrom,
        orig_start,
        orig_end,
        adj_start,
        adj_end,
        zero_len,
        strand,
        rest_offset,
        raw_line: line,
    })
}

/// Extract column 6 (0-based index 5) strand given slice starting at column 4 (0-based index 3).
#[inline]
fn extract_strand_col6(from_col4: &[u8]) -> Strand {
    // Skip col 4 (name)
    let t4 = match memchr(b'\t', from_col4) {
        Some(p) => p,
        None => return Strand::Unknown,
    };
    let from_col5 = &from_col4[t4 + 1..];
    // Skip col 5 (score)
    let t5 = match memchr(b'\t', from_col5) {
        Some(p) => p,
        None => return Strand::Unknown,
    };
    let from_col6 = &from_col5[t5 + 1..];
    let col6 = match memchr(b'\t', from_col6) {
        Some(p) => &from_col6[..p],
        None => from_col6,
    };
    if col6.len() == 1 {
        match col6[0] {
            b'+' => Strand::Forward,
            b'-' => Strand::Reverse,
            _ => Strand::Unknown,
        }
    } else {
        Strand::Unknown
    }
}

/// Extract a 1-based column from a tab-delimited BED line.
#[inline]
pub fn get_column(line: &[u8], col_1based: usize) -> Option<&[u8]> {
    if col_1based == 0 {
        return None;
    }
    let mut cur = 1usize;
    let mut start = 0usize;
    while cur < col_1based {
        let rel = memchr(b'\t', &line[start..])?;
        start += rel + 1;
        cur += 1;
    }
    let end = match memchr(b'\t', &line[start..]) {
        Some(rel) => start + rel,
        None => line.len(),
    };
    Some(&line[start..end])
}

/// Overlap filter parameters matching bedtools `ContextIntersect`.
#[derive(Copy, Clone, Debug)]
pub struct OverlapParams {
    pub same_strand: bool,
    pub diff_strand: bool,
    pub frac_a: f32,
    pub frac_b: f32,
    pub have_frac_a: bool,
    pub have_frac_b: bool,
    pub reciprocal: bool,
    pub either: bool,
}

impl Default for OverlapParams {
    fn default() -> Self {
        Self {
            same_strand: false,
            diff_strand: false,
            frac_a: 0.0,
            frac_b: 0.0,
            have_frac_a: false,
            have_frac_b: false,
            reciprocal: false,
            either: false,
        }
    }
}

impl OverlapParams {
    #[inline]
    pub fn effective_frac_b(&self) -> f32 {
        if self.have_frac_a && self.reciprocal {
            self.frac_a
        } else {
            self.frac_b
        }
    }

    /// Exact port of `Record::sameChromIntersects` (`Record.cpp:150-231`) operating on
    /// zero-length-adjusted coordinates `(a_start, a_end)` and `(b_start, b_end)`.
    #[inline]
    pub fn matches(
        &self,
        a_start: i64,
        a_end: i64,
        a_strand: Strand,
        b_start: i64,
        b_end: i64,
        b_strand: Strand,
    ) -> bool {
        if self.same_strand {
            if a_strand == Strand::Unknown || a_strand != b_strand {
                return false;
            }
        } else if self.diff_strand {
            if a_strand == Strand::Unknown
                || b_strand == Strand::Unknown
                || a_strand == b_strand
            {
                return false;
            }
        }

        let max_start = a_start.max(b_start);
        let min_end = a_end.min(b_end);
        if min_end < max_start {
            return false;
        }

        let fb = self.effective_frac_b();
        if self.frac_a == 0.0 && fb == 0.0 {
            let a_zero = a_end - a_start == 0;
            let b_zero = b_end - b_start == 0;
            if min_end == max_start && !a_zero && !b_zero {
                return false;
            }
            return true;
        }

        let overlap_bases = min_end - max_start;
        let a_len = a_end - a_start;
        let b_len = b_end - b_start;
        let overlap_a = (overlap_bases as f32) / (a_len as f32);
        let overlap_b = (overlap_bases as f32) / (b_len as f32);
        let suff_a = overlap_a >= self.frac_a;
        let suff_b = overlap_b >= fb;

        if !self.either {
            suff_a && suff_b
        } else {
            suff_a || suff_b
        }
    }
}

/// Exact UCSC BinTree offsets from `src/utils/BinTree/BinTree.h:28`
/// (preserving upstream's `32678` constant so unsorted hit order matches bedtools v2.31.1 100%).
const BIN_OFFSETS_EXTENDED: [i64; 8] = [
    262144 + 32678 + 4096 + 512 + 64 + 8 + 1,
    32678 + 4096 + 512 + 64 + 8 + 1,
    4096 + 512 + 64 + 8 + 1,
    512 + 64 + 8 + 1,
    64 + 8 + 1,
    8 + 1,
    1,
    0,
];

/// Compute the `(level, bin_id)` that bedtools `BinTree::getBin(adj_start, adj_end)` assigns.
/// Returns `None` if out of UCSC BinTree range (e.g. negative adjusted start at coordinate 0).
#[inline]
pub fn ucsc_bin_level_and_id(adj_start: i64, adj_end: i64) -> Option<(u8, u32)> {
    if adj_start < 0 || adj_end <= 0 {
        return None;
    }
    let mut s = adj_start >> 14;
    let mut e = (adj_end - 1) >> 14;
    for (lvl, &offset) in BIN_OFFSETS_EXTENDED.iter().enumerate() {
        if s == e {
            let bin = offset + s;
            if bin >= 0 && bin < (1i64 << 24) {
                return Some((lvl as u8, bin as u32));
            }
            return None;
        }
        s >>= 3;
        e >>= 3;
    }
    None
}

/// Pack `(level, bin_id, orig_b_idx)` into a single sortable `u64` key that reproduces
/// `BinTree::getHits` iteration order identically.
#[inline]
pub fn pack_bintree_order_key(level: u8, bin_id: u32, orig_idx: u32) -> u64 {
    ((level as u64) << 56) | (((bin_id as u64) & 0x00FF_FFFF) << 32) | (orig_idx as u64)
}

/// Chromosome naming convention warning checker matching `ContextBase::testNameConventions`.
#[derive(Debug)]
pub struct NameConventionChecker {
    disabled: bool,
    warned: bool,
    global_has_chr: Option<bool>,
    global_leading_zero: Option<bool>,
}

impl NameConventionChecker {
    pub fn new(disabled: bool) -> Self {
        Self {
            disabled,
            warned: false,
            global_has_chr: None,
            global_leading_zero: None,
        }
    }

    #[inline]
    pub fn is_disabled(&self) -> bool {
        self.disabled
    }

    #[inline]
    pub fn check(&mut self, chrom: &[u8], filename: &str, raw_line: &[u8]) {
        if self.disabled || self.warned {
            return;
        }
        let has_chr = chrom.len() >= 3
            && (chrom[0] == b'c' || chrom[0] == b'C')
            && (chrom[1] == b'h' || chrom[1] == b'H')
            && (chrom[2] == b'r' || chrom[2] == b'R');

        if let Some(prev) = self.global_has_chr {
            if prev != has_chr {
                self.warned = true;
                eprintln!(
                    "***** WARNING: File {} has inconsistent naming convention for record:\n{}\n",
                    filename,
                    String::from_utf8_lossy(raw_line)
                );
                return;
            }
        } else {
            self.global_has_chr = Some(has_chr);
        }

        let leading_zero = chrom.len() >= 4 && chrom[3] == b'0' && has_chr;
        if let Some(prev_lz) = self.global_leading_zero {
            if prev_lz != leading_zero {
                self.warned = true;
                eprintln!(
                    "***** WARNING: File {} has a record where naming convention (leading zero) is inconsistent with other files:\n{}\n",
                    filename,
                    String::from_utf8_lossy(raw_line)
                );
            }
        } else {
            self.global_leading_zero = Some(leading_zero);
        }
    }
}

/// Emit the exact bedtools `FileRecordMgr::sortError` message.
pub fn report_sort_error(filename: &str, genome_file: Option<&str>, raw_line: &[u8]) -> FastPathError {
    if let Some(gf) = genome_file {
        eprintln!(
            "Error: Sorted input specified, but the file {} has the following record with a different sort order than the genomeFile {}",
            filename, gf
        );
    } else {
        eprintln!(
            "Error: Sorted input specified, but the file {} has the following out of order record",
            filename
        );
    }
    eprintln!("{}", String::from_utf8_lossy(raw_line));
    FastPathError::Fatal(1)
}
