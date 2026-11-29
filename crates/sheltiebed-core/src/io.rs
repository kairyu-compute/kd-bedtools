//! High-throughput BED file I/O, multi-member gzip/BGZF decompression via libdeflater,
//! BED format sniffing (safe fallback to upstream C++ on BAM/CRAM/VCF/GFF/stdin/invalid),
//! fast integer parsing, and buffered stdout output.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use libdeflate_sys::{
    libdeflate_alloc_decompressor, libdeflate_free_decompressor, libdeflate_gzip_decompress_ex,
    libdeflate_result_LIBDEFLATE_INSUFFICIENT_SPACE, libdeflate_result_LIBDEFLATE_SUCCESS,
};
use libdeflater::Decompressor;
use memchr::memchr;

/// Sentinel returned by fast paths to hand execution transparently to upstream bedtools2 C++.
pub const FALLBACK_TO_UPSTREAM: i32 = -2;

/// Outcome of attempting to run a SheltieBed fast path.
#[derive(Debug)]
pub enum FastPathError {
    /// Input or options are outside the Rust fast path; run unmodified upstream C++.
    Fallback,
    /// Hard runtime error already reported to stderr (exit code 1).
    Fatal(i32),
}

impl From<io::Error> for FastPathError {
    fn from(err: io::Error) -> Self {
        if err.kind() == io::ErrorKind::BrokenPipe {
            FastPathError::Fatal(0)
        } else {
            eprintln!("***** ERROR: I/O error: {}", err);
            FastPathError::Fatal(1)
        }
    }
}

pub type FastPathResult<T> = Result<T, FastPathError>;

/// Parse an advisory memory budget string (e.g. "512M", "2G", "65536K", "104857600", "512MB").
pub fn parse_memory_budget(s: &str) -> Result<usize, String> {
    let raw = s.trim();
    if raw.is_empty() {
        return Err("empty memory budget".to_string());
    }
    let upper = raw.to_ascii_uppercase();
    let (num_str, mult): (&str, u64) = if let Some(v) = upper.strip_suffix("GIB") {
        (v, 1024 * 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix("GB") {
        (v, 1024 * 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix('G') {
        (v, 1024 * 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix("MIB") {
        (v, 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix("MB") {
        (v, 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix('M') {
        (v, 1024 * 1024)
    } else if let Some(v) = upper.strip_suffix("KIB") {
        (v, 1024)
    } else if let Some(v) = upper.strip_suffix("KB") {
        (v, 1024)
    } else if let Some(v) = upper.strip_suffix('K') {
        (v, 1024)
    } else if let Some(v) = upper.strip_suffix('B') {
        (v, 1)
    } else {
        (upper.as_str(), 1)
    };
    let n: u64 = num_str
        .trim()
        .parse()
        .map_err(|_| format!("invalid memory budget value: '{}'", s))?;
    if n == 0 {
        return Err(format!("memory budget must be > 0: '{}'", s));
    }
    let bytes = n
        .checked_mul(mult)
        .ok_or_else(|| format!("memory budget overflow: '{}'", s))?;
    usize::try_from(bytes).map_err(|_| format!("memory budget exceeds address space: '{}'", s))
}

/// Check if a path is a regular seekable file (rejects "-", "stdin", FIFOs, missing files).
pub fn is_regular_file(path: &str) -> bool {
    if path.is_empty() || path == "-" || path == "stdin" {
        return false;
    }
    match std::fs::metadata(path) {
        Ok(meta) => meta.is_file(),
        Err(_) => false,
    }
}

/// Decompress a single-member or multi-member gzip (including BGZF) byte stream using libdeflater.
/// Returns `Ok(None)` if the input is not valid gzip or is a BAM/CRAM stream.
pub fn decompress_gzip_all(compressed: &[u8]) -> Result<Option<Vec<u8>>, io::Error> {
    if compressed.len() < 18 || compressed[0] != 0x1f || compressed[1] != 0x8b {
        return Ok(None);
    }

    let raw_dec = unsafe { libdeflate_alloc_decompressor() };
    if raw_dec.is_null() {
        return Err(io::Error::new(
            io::ErrorKind::OutOfMemory,
            "failed to allocate libdeflate decompressor",
        ));
    }
    struct DecGuard(*mut libdeflate_sys::libdeflate_decompressor);
    impl Drop for DecGuard {
        fn drop(&mut self) {
            unsafe { libdeflate_free_decompressor(self.0) };
        }
    }
    let dec_guard = DecGuard(raw_dec);

    let mut out = Vec::with_capacity(compressed.len().saturating_mul(3).max(65536));
    let mut pos = 0usize;

    while pos < compressed.len() {
        if compressed.len() - pos < 18 {
            return Ok(None);
        }
        if compressed[pos] != 0x1f || compressed[pos + 1] != 0x8b {
            return Ok(None);
        }

        // Check for BGZF extra subfield (BC\x02\x00 + uint16 bsize) for exact member slicing.
        let member_slice = if let Some(bsize) = parse_bgzf_member_len(&compressed[pos..]) {
            if pos + bsize > compressed.len() {
                return Ok(None);
            }
            &compressed[pos..pos + bsize]
        } else {
            &compressed[pos..]
        };

        // Estimate uncompressed size from ISIZE footer for this member if single/BGZF member.
        let mut capacity_guess = if member_slice.len() >= 4 {
            let isize_val = u32::from_le_bytes([
                member_slice[member_slice.len() - 4],
                member_slice[member_slice.len() - 3],
                member_slice[member_slice.len() - 2],
                member_slice[member_slice.len() - 1],
            ]) as usize;
            isize_val.clamp(65536, 64 * 1024 * 1024)
        } else {
            65536
        };

        let mut member_buf = vec![0u8; capacity_guess];
        let (consumed, produced) = loop {
            let mut in_used: usize = 0;
            let mut out_used: usize = 0;
            let res = unsafe {
                libdeflate_gzip_decompress_ex(
                    dec_guard.0,
                    member_slice.as_ptr() as *const std::ffi::c_void,
                    member_slice.len(),
                    member_buf.as_mut_ptr() as *mut std::ffi::c_void,
                    member_buf.len(),
                    &mut in_used,
                    &mut out_used,
                )
            };
            if res == libdeflate_result_LIBDEFLATE_SUCCESS {
                break (in_used, out_used);
            } else if res == libdeflate_result_LIBDEFLATE_INSUFFICIENT_SPACE {
                capacity_guess = capacity_guess.saturating_mul(2);
                if capacity_guess > 2 * 1024 * 1024 * 1024 {
                    return Ok(None);
                }
                member_buf.resize(capacity_guess, 0);
            } else {
                return Ok(None);
            }
        };

        if out.is_empty() && produced >= 4 && &member_buf[..4] == b"BAM\x01" {
            // BAM file: hand off to upstream C++/htslib.
            return Ok(None);
        }

        out.extend_from_slice(&member_buf[..produced]);
        if consumed == 0 {
            return Ok(None);
        }
        pos += consumed;
    }

    Ok(Some(out))
}

/// If `slice` begins with a valid BGZF block header, return its total compressed block size.
#[inline]
fn parse_bgzf_member_len(slice: &[u8]) -> Option<usize> {
    if slice.len() < 18 {
        return None;
    }
    if slice[0] != 0x1f || slice[1] != 0x8b || slice[2] != 8 {
        return None;
    }
    let flg = slice[3];
    if (flg & 0x04) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([slice[10], slice[11]]) as usize;
    if 12 + xlen > slice.len() {
        return None;
    }
    let mut off = 12usize;
    let end = 12 + xlen;
    while off + 4 <= end {
        let si1 = slice[off];
        let si2 = slice[off + 1];
        let slen = u16::from_le_bytes([slice[off + 2], slice[off + 3]]) as usize;
        if off + 4 + slen > end {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([slice[off + 4], slice[off + 5]]) as usize;
            return Some(bsize + 1);
        }
        off += 4 + slen;
    }
    None
}

/// Read a small decompressed prefix from a regular file (plain or gzip) to sniff its format.
/// Returns `Ok(None)` if file is BAM, CRAM, empty, or unreadable as plain/gzip.
pub fn sniff_file_prefix(path: &str, max_bytes: usize) -> FastPathResult<Vec<u8>> {
    if !is_regular_file(path) {
        return Err(FastPathError::Fallback);
    }
    let mut file = File::open(path).map_err(|_| FastPathError::Fallback)?;
    let mut head = [0u8; 4];
    let n = file.read(&mut head).map_err(|_| FastPathError::Fallback)?;
    if n == 0 {
        // Empty file: let upstream handle exact empty-file semantics.
        return Err(FastPathError::Fallback);
    }
    // Reject CRAM magic immediately.
    if n >= 4 && &head[..4] == b"CRAM" {
        return Err(FastPathError::Fallback);
    }
    // Reject bzip2 / xz / bam raw magic.
    if n >= 4 && (&head[..4] == b"BAM\x01" || &head[..2] == b"BZ" || &head[..4] == b"\xfd7zX") {
        return Err(FastPathError::Fallback);
    }

    if n >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        // Gzipped input: read first compressed chunk or full file if small, decompress first member.
        let meta = file.metadata().map_err(|_| FastPathError::Fallback)?;
        let file_len = meta.len() as usize;
        let read_len = file_len.min(512 * 1024);
        let mut comp = Vec::with_capacity(read_len);
        comp.extend_from_slice(&head[..n]);
        if read_len > n {
            let mut rest = vec![0u8; read_len - n];
            let r = file.read(&mut rest).map_err(|_| FastPathError::Fallback)?;
            comp.extend_from_slice(&rest[..r]);
        }
        // Try BGZF first member if present; otherwise if whole file fits, decompress first member.
        if let Some(bsize) = parse_bgzf_member_len(&comp) {
            if bsize <= comp.len() {
                let mut dec = Decompressor::new();
                let mut out = vec![0u8; 65536];
                match dec.gzip_decompress(&comp[..bsize], &mut out) {
                    Ok(prod) => {
                        if prod >= 4 && &out[..4] == b"BAM\x01" {
                            return Err(FastPathError::Fallback);
                        }
                        out.truncate(prod.min(max_bytes));
                        return Ok(out);
                    }
                    Err(_) => return Err(FastPathError::Fallback),
                }
            }
        }
        // Standard gzip: read whole file if <= 64MB, else fall back if we cannot sniff prefix.
        if file_len > read_len {
            if file_len > 128 * 1024 * 1024 {
                return Err(FastPathError::Fallback);
            }
            comp.reserve(file_len - comp.len());
            file.read_to_end(&mut comp).map_err(|_| FastPathError::Fallback)?;
        }
        match decompress_gzip_all(&comp).map_err(|_| FastPathError::Fallback)? {
            Some(mut plain) => {
                if plain.is_empty() {
                    return Err(FastPathError::Fallback);
                }
                plain.truncate(max_bytes);
                Ok(plain)
            }
            None => Err(FastPathError::Fallback),
        }
    } else {
        let mut buf = Vec::with_capacity(max_bytes.min(65536));
        buf.extend_from_slice(&head[..n]);
        if max_bytes > n {
            let mut rest = vec![0u8; max_bytes - n];
            let r = file.read(&mut rest).map_err(|_| FastPathError::Fallback)?;
            buf.extend_from_slice(&rest[..r]);
        }
        Ok(buf)
    }
}

/// Load an entire plain or gzipped BED file into a contiguous `Vec<u8>`.
pub fn read_all_bed_bytes(path: &str) -> FastPathResult<Vec<u8>> {
    if !is_regular_file(path) {
        return Err(FastPathError::Fallback);
    }
    let raw = std::fs::read(path).map_err(|_| FastPathError::Fallback)?;
    if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        match decompress_gzip_all(&raw)? {
            Some(plain) => Ok(plain),
            None => Err(FastPathError::Fallback),
        }
    } else {
        Ok(raw)
    }
}

/// Streaming line reader that supports both plain files (zero-copy chunked BufReader, O(1) RAM)
/// and `.gz` / BGZF files (decompressed via libdeflater).
pub enum BedLineStream {
    Plain {
        reader: BufReader<File>,
        buf: Vec<u8>,
        pos: usize,
        end: usize,
        eof: bool,
        line_scratch: Vec<u8>,
    },
    Memory {
        data: Vec<u8>,
        pos: usize,
    },
}

impl BedLineStream {
    pub fn open(path: &str) -> FastPathResult<Self> {
        if !is_regular_file(path) {
            return Err(FastPathError::Fallback);
        }
        let mut file = File::open(path).map_err(|_| FastPathError::Fallback)?;
        let mut magic = [0u8; 2];
        let n = file.read(&mut magic).map_err(|_| FastPathError::Fallback)?;
        if n == 0 {
            return Err(FastPathError::Fallback);
        }
        if n == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
            drop(file);
            let data = read_all_bed_bytes(path)?;
            return Ok(BedLineStream::Memory { data, pos: 0 });
        }
        // Reopen or seek back to 0 for buffered streaming.
        let file = File::open(path).map_err(|_| FastPathError::Fallback)?;
        Ok(BedLineStream::Plain {
            reader: BufReader::with_capacity(256 * 1024, file),
            buf: vec![0u8; 256 * 1024],
            pos: 0,
            end: 0,
            eof: false,
            line_scratch: Vec::with_capacity(512),
        })
    }

    /// Return the next raw line (without trailing `\n` or `\r\n`), or `Ok(None)` at EOF.
    #[inline]
    pub fn next_line(&mut self) -> io::Result<Option<&[u8]>> {
        match self {
            BedLineStream::Memory { data, pos } => {
                if *pos >= data.len() {
                    return Ok(None);
                }
                let start = *pos;
                let line_end = match memchr(b'\n', &data[start..]) {
                    Some(rel) => {
                        *pos = start + rel + 1;
                        start + rel
                    }
                    None => {
                        *pos = data.len();
                        data.len()
                    }
                };
                let mut slice = &data[start..line_end];
                if slice.last() == Some(&b'\r') {
                    slice = &slice[..slice.len() - 1];
                }
                Ok(Some(slice))
            }
            BedLineStream::Plain {
                reader,
                buf,
                pos,
                end,
                eof,
                line_scratch,
            } => {
                // Fast path: full line already inside internal buffer.
                if *pos < *end {
                    if let Some(rel) = memchr(b'\n', &buf[*pos..*end]) {
                        let start = *pos;
                        *pos = start + rel + 1;
                        let mut slice = &buf[start..start + rel];
                        if slice.last() == Some(&b'\r') {
                            slice = &slice[..slice.len() - 1];
                        }
                        return Ok(Some(slice));
                    }
                }

                line_scratch.clear();
                loop {
                    if *pos < *end {
                        if let Some(rel) = memchr(b'\n', &buf[*pos..*end]) {
                            line_scratch.extend_from_slice(&buf[*pos..*pos + rel]);
                            *pos += rel + 1;
                            if line_scratch.last() == Some(&b'\r') {
                                line_scratch.pop();
                            }
                            return Ok(Some(line_scratch.as_slice()));
                        } else {
                            line_scratch.extend_from_slice(&buf[*pos..*end]);
                            *pos = 0;
                            *end = 0;
                        }
                    }

                    if *eof {
                        if line_scratch.is_empty() {
                            return Ok(None);
                        }
                        if line_scratch.last() == Some(&b'\r') {
                            line_scratch.pop();
                        }
                        return Ok(Some(line_scratch.as_slice()));
                    }

                    let n = reader.read(buf)?;
                    if n == 0 {
                        *eof = true;
                    } else {
                        *pos = 0;
                        *end = n;
                    }
                }
            }
        }
    }
}

/// High-throughput buffered stdout writer (256 KiB buffer + itoa fast integer writes).
pub struct FastWriter {
    inner: BufWriter<io::StdoutLock<'static>>,
    itoa_buf: itoa::Buffer,
}

impl FastWriter {
    pub fn stdout() -> Self {
        let out = io::stdout().lock();
        Self {
            inner: BufWriter::with_capacity(256 * 1024, out),
            itoa_buf: itoa::Buffer::new(),
        }
    }

    #[inline]
    pub fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.inner.write_all(bytes)
    }

    #[inline]
    pub fn write_byte(&mut self, b: u8) -> io::Result<()> {
        self.inner.write_all(&[b])
    }

    #[inline]
    pub fn write_i64(&mut self, v: i64) -> io::Result<()> {
        let s = self.itoa_buf.format(v);
        self.inner.write_all(s.as_bytes())
    }

    #[inline]
    pub fn write_usize(&mut self, v: usize) -> io::Result<()> {
        let s = self.itoa_buf.format(v);
        self.inner.write_all(s.as_bytes())
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Fast non-negative ASCII decimal integer parser for BED coordinates.
/// Rejects empty slices, signs, spaces, or non-digits.
#[inline]
pub fn parse_nonneg_i64(bytes: &[u8]) -> Option<i64> {
    if bytes.is_empty() || bytes.len() > 18 {
        return None;
    }
    let mut val: i64 = 0;
    for &b in bytes {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        val = val * 10 + (d as i64);
    }
    Some(val)
}

/// Format a 32-bit float with libc `snprintf("%0.7f", val)` to match bedtools `asprintf` bit-for-bit.
pub fn format_f32_7(val: f32, out: &mut [u8; 64]) -> usize {
    let fmt = b"%0.7f\0";
    let n = unsafe {
        libc::snprintf(
            out.as_mut_ptr() as *mut libc::c_char,
            out.len(),
            fmt.as_ptr() as *const libc::c_char,
            val as f64,
        )
    };
    if n <= 0 {
        0
    } else {
        (n as usize).min(out.len() - 1)
    }
}

/// Format an f64 with libc `snprintf("%.10g", val)` to match C++ `std::setprecision(10)` in KeyListOps.
pub fn format_f64_10g(val: f64, out: &mut [u8; 64]) -> usize {
    let fmt = b"%.10g\0";
    let n = unsafe {
        libc::snprintf(
            out.as_mut_ptr() as *mut libc::c_char,
            out.len(),
            fmt.as_ptr() as *const libc::c_char,
            val,
        )
    };
    if n <= 0 {
        0
    } else {
        (n as usize).min(out.len() - 1)
    }
}

/// Load a genome `.chrom.sizes` or `.fai` file into a map of chromosome name -> rank (`0..`).
/// Matches bedtools `NewGenomeFile` / `BedSort::SortBedOnFaidx` first-column tab splitting.
pub fn load_genome_order(path: &str) -> FastPathResult<(rustc_hash::FxHashMap<Vec<u8>, u32>, Vec<Vec<u8>>)> {
    if !Path::new(path).is_file() {
        return Err(FastPathError::Fallback);
    }
    let bytes = std::fs::read(path).map_err(|_| FastPathError::Fallback)?;
    let mut map = rustc_hash::FxHashMap::default();
    let mut names = Vec::new();
    let mut pos = 0usize;
    while pos < bytes.len() {
        let line_end = match memchr(b'\n', &bytes[pos..]) {
            Some(rel) => {
                let e = pos + rel;
                let s = pos;
                pos = e + 1;
                (s, e)
            }
            None => {
                let s = pos;
                let e = bytes.len();
                pos = e;
                (s, e)
            }
        };
        let mut line = &bytes[line_end.0..line_end.1];
        if line.last() == Some(&b'\r') {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() {
            continue;
        }
        let chrom = match memchr(b'\t', line) {
            Some(t) => &line[..t],
            None => line,
        };
        if chrom.is_empty() {
            continue;
        }
        if map.contains_key(chrom) {
            // Duplicate chrom in genome/faidx: let upstream emit its exact error message.
            return Err(FastPathError::Fallback);
        }
        let rank = names.len() as u32;
        let owned = chrom.to_vec();
        map.insert(owned.clone(), rank);
        names.push(owned);
    }
    if names.is_empty() {
        return Err(FastPathError::Fallback);
    }
    Ok((map, names))
}
