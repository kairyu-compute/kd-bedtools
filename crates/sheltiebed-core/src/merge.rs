//! Streaming O(1)-memory fast path for `bedtools merge`.
//!
//! Supports `-i`, `-d` (including negative distances), `-s`, `-S +/-`, `-c`, `-o`
//! (`count`, `distinct`, `collapse`, `sum`, `min`, `max`, `mean`, `first`, `last`),
//! `-delim`, and `-header`, matching bedtools v2.31.1 byte-for-byte.

use std::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap};

use rustc_hash::FxHashSet;

use crate::bed::{
    get_column, is_header_line, is_numeric_bedtools, parse_bed_line, report_sort_error,
    sniff_bed_schema, BedSchema, Strand,
};
use crate::io::{format_f64_10g, BedLineStream, FastPathError, FastPathResult, FastWriter};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum DesiredStrand {
    Any,
    SameEither,
    ForwardOnly,
    ReverseOnly,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum ColOpKind {
    Count,
    Distinct,
    Collapse,
    Sum,
    Min,
    Max,
    Mean,
    First,
    Last,
}

#[derive(Debug)]
struct MergeOpts {
    input_path: String,
    max_distance: i64,
    strand_mode: DesiredStrand,
    col_ops: Vec<(usize, ColOpKind)>,
    delim: Vec<u8>,
    header: bool,
}

fn parse_op_kind(s: &str) -> Option<ColOpKind> {
    match s {
        "count" => Some(ColOpKind::Count),
        "distinct" => Some(ColOpKind::Distinct),
        "collapse" => Some(ColOpKind::Collapse),
        "sum" => Some(ColOpKind::Sum),
        "min" => Some(ColOpKind::Min),
        "max" => Some(ColOpKind::Max),
        "mean" => Some(ColOpKind::Mean),
        "first" => Some(ColOpKind::First),
        "last" => Some(ColOpKind::Last),
        _ => None,
    }
}

fn parse_args(args: &[String]) -> FastPathResult<MergeOpts> {
    let mut input_path: Option<String> = None;
    let mut max_distance: i64 = 0;
    let mut strand_mode = DesiredStrand::Any;
    let mut cols_str: Option<String> = None;
    let mut ops_str: Option<String> = None;
    let mut delim = b",".to_vec();
    let mut header = false;

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-i" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                input_path = Some(args[i + 1].clone());
                i += 2;
            }
            "-d" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                max_distance = args[i + 1].parse::<i64>().map_err(|_| FastPathError::Fallback)?;
                i += 2;
            }
            "-s" => {
                strand_mode = DesiredStrand::SameEither;
                i += 1;
            }
            "-S" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                match args[i + 1].as_str() {
                    "+" => strand_mode = DesiredStrand::ForwardOnly,
                    "-" => strand_mode = DesiredStrand::ReverseOnly,
                    _ => return Err(FastPathError::Fallback),
                }
                i += 2;
            }
            "-c" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                cols_str = Some(args[i + 1].clone());
                i += 2;
            }
            "-o" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                ops_str = Some(args[i + 1].clone());
                i += 2;
            }
            "-delim" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                delim = args[i + 1].as_bytes().to_vec();
                i += 2;
            }
            "-header" => {
                header = true;
                i += 1;
            }
            _ => return Err(FastPathError::Fallback),
        }
    }

    let input_path = input_path.ok_or(FastPathError::Fallback)?;

    // Parse -c / -o pairings identically to KeyListOps::isValidColumnOps.
    let col_ops = match (cols_str, ops_str) {
        (None, None) => Vec::new(),
        (Some(cs), Some(os)) => {
            let cols: Vec<usize> = cs
                .split(',')
                .map(|t| t.parse::<usize>())
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| FastPathError::Fallback)?;
            let ops: Vec<ColOpKind> = os
                .split(',')
                .map(parse_op_kind)
                .collect::<Option<Vec<_>>>()
                .ok_or(FastPathError::Fallback)?;
            if cols.is_empty() || ops.is_empty() {
                return Err(FastPathError::Fallback);
            }
            if cols.len() > 1 && ops.len() > 1 && cols.len() != ops.len() {
                return Err(FastPathError::Fallback);
            }
            let n = cols.len().max(ops.len());
            let mut pairs = Vec::with_capacity(n);
            for k in 0..n {
                let col = if cols.len() > 1 { cols[k] } else { cols[0] };
                let op = if ops.len() > 1 { ops[k] } else { ops[0] };
                if col == 0 {
                    return Err(FastPathError::Fallback);
                }
                pairs.push((col, op));
            }
            pairs
        }
        _ => {
            // Only one of -c or -o supplied: let upstream apply its exact error/default.
            return Err(FastPathError::Fallback);
        }
    };

    Ok(MergeOpts {
        input_path,
        max_distance,
        strand_mode,
        col_ops,
        delim,
        header,
    })
}

/// Owned BED record used by the merge stream and opposite-strand lookahead queue.
#[derive(Clone, Debug)]
struct MergeRec {
    chrom: Vec<u8>,
    orig_start: i64,
    orig_end: i64,
    adj_start: i64,
    adj_end: i64,
    zero_len: bool,
    strand: Strand,
    seq: u64,
    raw_line: Vec<u8>,
}

impl MergeRec {
    #[inline]
    fn cmp_record(&self, other: &Self) -> Ordering {
        self.chrom
            .cmp(&other.chrom)
            .then_with(|| self.adj_start.cmp(&other.adj_start))
            .then_with(|| self.adj_end.cmp(&other.adj_end))
    }

    #[inline]
    fn cmp_heap_asc(&self, other: &Self) -> Ordering {
        self.cmp_record(other).then_with(|| self.seq.cmp(&other.seq))
    }
}

impl PartialEq for MergeRec {
    fn eq(&self, other: &Self) -> bool {
        self.cmp_heap_asc(other) == Ordering::Equal
    }
}
impl Eq for MergeRec {}
impl PartialOrd for MergeRec {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for MergeRec {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reverse order so Rust's max-heap BinaryHeap behaves as a min-heap matching
        // bedtools StrandQueue's priority_queue<Record*, ..., RecordPtrSortDescFunctor>.
        other.cmp_heap_asc(self)
    }
}

/// Exact port of bedtools `StrandQueue` (min-heap per strand by Record::<).
#[derive(Default)]
struct StrandQueue {
    fwd: BinaryHeap<MergeRec>,
    rev: BinaryHeap<MergeRec>,
    unk: BinaryHeap<MergeRec>,
}

impl StrandQueue {
    fn push(&mut self, rec: MergeRec) {
        match rec.strand {
            Strand::Forward => self.fwd.push(rec),
            Strand::Reverse => self.rev.push(rec),
            Strand::Unknown => self.unk.push(rec),
        }
    }

    fn pop_any(&mut self) -> Option<MergeRec> {
        let mut best_q: Option<usize> = None;
        let queues = [&self.fwd, &self.rev, &self.unk];
        for (idx, q) in queues.iter().enumerate() {
            if let Some(cand) = q.peek() {
                match best_q {
                    None => best_q = Some(idx),
                    Some(prev_idx) => {
                        let prev = queues[prev_idx].peek().unwrap();
                        if cand.cmp_record(prev) == Ordering::Less {
                            best_q = Some(idx);
                        }
                    }
                }
            }
        }
        match best_q {
            Some(0) => self.fwd.pop(),
            Some(1) => self.rev.pop(),
            Some(2) => self.unk.pop(),
            _ => None,
        }
    }

    fn pop_strand(&mut self, strand: Strand) -> Option<MergeRec> {
        match strand {
            Strand::Forward => self.fwd.pop(),
            Strand::Reverse => self.rev.pop(),
            Strand::Unknown => self.unk.pop(),
        }
    }
}

/// Column aggregator state for one `-c`/`-o` output column across a merged cluster.
struct ColAgg {
    col: usize,
    op: ColOpKind,
    count: usize,
    sum: f64,
    min: f64,
    max: f64,
    has_num: bool,
    last_non_num: Option<Vec<u8>>,
    distinct: BTreeSet<Vec<u8>>,
    collapse: Vec<u8>,
    first: Vec<u8>,
    last: Vec<u8>,
}

impl ColAgg {
    fn new(col: usize, op: ColOpKind) -> Self {
        Self {
            col,
            op,
            count: 0,
            sum: 0.0,
            min: f64::INFINITY,
            max: f64::NEG_INFINITY,
            has_num: false,
            last_non_num: None,
            distinct: BTreeSet::new(),
            collapse: Vec::new(),
            first: Vec::new(),
            last: Vec::new(),
        }
    }

    #[inline]
    fn reset(&mut self) {
        self.count = 0;
        self.sum = 0.0;
        self.min = f64::INFINITY;
        self.max = f64::NEG_INFINITY;
        self.has_num = false;
        self.last_non_num = None;
        self.distinct.clear();
        self.collapse.clear();
        self.first.clear();
        self.last.clear();
    }

    #[inline]
    fn add(&mut self, raw_line: &[u8], delim: &[u8]) -> FastPathResult<()> {
        if self.op == ColOpKind::Count {
            self.count += 1;
            return Ok(());
        }
        let val = get_column(raw_line, self.col).ok_or_else(|| {
            eprintln!(
                "***** ERROR: requested column {}, but record has fewer fields. Exiting.",
                self.col
            );
            FastPathError::Fatal(1)
        })?;
        self.count += 1;
        match self.op {
            ColOpKind::Count => {}
            ColOpKind::Collapse => {
                if self.count > 1 {
                    self.collapse.extend_from_slice(delim);
                }
                self.collapse.extend_from_slice(val);
            }
            ColOpKind::Distinct => {
                if !self.distinct.contains(val) {
                    self.distinct.insert(val.to_vec());
                }
            }
            ColOpKind::First => {
                if self.count == 1 {
                    self.first.extend_from_slice(val);
                }
            }
            ColOpKind::Last => {
                self.last.clear();
                self.last.extend_from_slice(val);
            }
            ColOpKind::Sum | ColOpKind::Mean | ColOpKind::Min | ColOpKind::Max => {
                let num = if is_numeric_bedtools(val) {
                    std::str::from_utf8(val)
                        .ok()
                        .and_then(|s| s.parse::<f64>().ok())
                        .unwrap_or(0.0)
                } else {
                    self.last_non_num = Some(val.to_vec());
                    f64::NAN
                };
                self.sum += num;
                if !self.has_num {
                    self.min = num;
                    self.max = num;
                    self.has_num = true;
                } else {
                    if num < self.min {
                        self.min = num;
                    }
                    if num > self.max {
                        self.max = num;
                    }
                }
            }
        }
        Ok(())
    }

    fn write_result(&self, out: &mut FastWriter, delim: &[u8]) -> std::io::Result<()> {
        let mut fbuf = [0u8; 64];
        match self.op {
            ColOpKind::Count => out.write_usize(self.count),
            ColOpKind::Collapse => out.write_all(&self.collapse),
            ColOpKind::Distinct => {
                let mut first = true;
                for item in &self.distinct {
                    if !first {
                        out.write_all(delim)?;
                    }
                    first = false;
                    out.write_all(item)?;
                }
                Ok(())
            }
            ColOpKind::First => out.write_all(&self.first),
            ColOpKind::Last => out.write_all(&self.last),
            ColOpKind::Sum => {
                if self.sum.is_nan() {
                    out.write_byte(b'.')
                } else {
                    let n = format_f64_10g(self.sum, &mut fbuf);
                    out.write_all(&fbuf[..n])
                }
            }
            ColOpKind::Mean => {
                let mean = self.sum / ((self.count as f32) as f64);
                if mean.is_nan() {
                    out.write_byte(b'.')
                } else {
                    let n = format_f64_10g(mean, &mut fbuf);
                    out.write_all(&fbuf[..n])
                }
            }
            ColOpKind::Min => {
                if self.min.is_nan() {
                    out.write_byte(b'.')
                } else {
                    let n = format_f64_10g(self.min, &mut fbuf);
                    out.write_all(&fbuf[..n])
                }
            }
            ColOpKind::Max => {
                if self.max.is_nan() {
                    out.write_byte(b'.')
                } else {
                    let n = format_f64_10g(self.max, &mut fbuf);
                    out.write_all(&fbuf[..n])
                }
            }
        }
    }
}

pub fn run(args: &[String]) -> FastPathResult<()> {
    let opts = parse_args(args)?;
    let schema = sniff_bed_schema(&opts.input_path)?;

    if opts.strand_mode != DesiredStrand::Any
        && (!schema.has_strand() || matches!(schema, BedSchema::Bed4))
    {
        return Err(FastPathError::Fallback);
    }
    let num_fields = schema.num_fields();
    for &(col, _) in &opts.col_ops {
        if col > num_fields {
            // Let upstream emit its exact column range error.
            return Err(FastPathError::Fallback);
        }
    }

    // Ultra-fast zero-allocation path when unstranded (`DesiredStrand::Any`) and no `-c`/`-o`!
    if opts.strand_mode == DesiredStrand::Any && opts.col_ops.is_empty() {
        return run_fast_unstranded_bed3(&opts);
    }

    run_general(&opts)
}

/// Specialized zero-allocation O(1)-memory streaming path for plain `bedtools merge [-d N] -i file`.
fn run_fast_unstranded_bed3(opts: &MergeOpts) -> FastPathResult<()> {
    let mut stream = BedLineStream::open(&opts.input_path)?;
    let mut out = FastWriter::stdout();

    let mut found_chroms: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut prev_chrom: Vec<u8> = Vec::new();
    let mut prev_start: i64 = i64::MAX;
    let mut has_prev_rec = false;

    let mut in_header = true;
    let mut header_buf: Vec<u8> = Vec::new();
    let mut header_printed = !opts.header;

    let mut has_cluster = false;
    let mut cl_chrom: Vec<u8> = Vec::new();
    let mut cl_orig_start: i64 = 0;
    let mut cl_adj_start: i64 = 0;
    let mut cl_adj_end: i64 = 0;
    let mut cl_orig_end: i64 = 0;
    let mut cl_composite = false;
    let mut cl_zero_len = false;

    while let Some(line) = stream.next_line()? {
        if line.is_empty() {
            continue;
        }
        if in_header && is_header_line(line) {
            if opts.header {
                header_buf.extend_from_slice(line);
                header_buf.push(b'\n');
            }
            continue;
        }
        in_header = false;
        if !header_printed {
            if !header_buf.is_empty() {
                out.write_all(&header_buf)?;
            }
            header_printed = true;
        }

        let rec = parse_bed_line(line).ok_or_else(|| {
            eprintln!("Error: malformed BED line in {}", opts.input_path);
            FastPathError::Fatal(1)
        })?;

        // Sort order enforcement matching FileRecordMgr::testInputSortOrder.
        if !has_prev_rec || rec.chrom != prev_chrom.as_slice() {
            if found_chroms.contains(rec.chrom) {
                return Err(report_sort_error(&opts.input_path, None, line));
            }
            found_chroms.insert(rec.chrom.to_vec());
            prev_chrom.clear();
            prev_chrom.extend_from_slice(rec.chrom);
            prev_start = rec.orig_start;
            has_prev_rec = true;
        } else {
            if rec.orig_start < prev_start {
                return Err(report_sort_error(&opts.input_path, None, line));
            }
            prev_start = rec.orig_start;
        }

        if !has_cluster {
            has_cluster = true;
            cl_chrom.clear();
            cl_chrom.extend_from_slice(rec.chrom);
            cl_orig_start = rec.orig_start;
            cl_orig_end = rec.orig_end;
            cl_adj_start = rec.adj_start;
            cl_adj_end = rec.adj_end;
            cl_zero_len = rec.zero_len;
            cl_composite = false;
        } else if rec.chrom == cl_chrom.as_slice()
            && rec.adj_start <= cl_adj_end.saturating_add(opts.max_distance)
        {
            cl_composite = true;
            if rec.adj_end > cl_adj_end {
                cl_adj_end = rec.adj_end;
            }
        } else {
            // Flush current cluster.
            let (out_s, out_e) = if !cl_composite && cl_zero_len {
                (cl_orig_start, cl_orig_end)
            } else {
                (cl_adj_start, cl_adj_end)
            };
            out.write_all(&cl_chrom)?;
            out.write_byte(b'\t')?;
            out.write_i64(out_s)?;
            out.write_byte(b'\t')?;
            out.write_i64(out_e)?;
            out.write_byte(b'\n')?;

            cl_chrom.clear();
            cl_chrom.extend_from_slice(rec.chrom);
            cl_orig_start = rec.orig_start;
            cl_orig_end = rec.orig_end;
            cl_adj_start = rec.adj_start;
            cl_adj_end = rec.adj_end;
            cl_zero_len = rec.zero_len;
            cl_composite = false;
        }
    }

    if !header_printed && !header_buf.is_empty() {
        out.write_all(&header_buf)?;
    }

    if has_cluster {
        let (out_s, out_e) = if !cl_composite && cl_zero_len {
            (cl_orig_start, cl_orig_end)
        } else {
            (cl_adj_start, cl_adj_end)
        };
        out.write_all(&cl_chrom)?;
        out.write_byte(b'\t')?;
        out.write_i64(out_s)?;
        out.write_byte(b'\t')?;
        out.write_i64(out_e)?;
        out.write_byte(b'\n')?;
    }

    out.flush()?;
    Ok(())
}

/// General streaming merge supporting `-s`, `-S +/-`, `-d`, and `-c`/`-o`/`-delim`.
/// Matches `FileRecordMergeMgr::getNextRecord` (`FileRecordMergeMgr.cpp:27-163`) exactly.
fn run_general(opts: &MergeOpts) -> FastPathResult<()> {
    let mut stream = BedLineStream::open(&opts.input_path)?;
    let mut out = FastWriter::stdout();

    let mut found_chroms: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut prev_chrom: Vec<u8> = Vec::new();
    let mut prev_start: i64 = i64::MAX;
    let mut has_prev_rec = false;
    let mut in_header = true;
    let mut header_buf: Vec<u8> = Vec::new();
    let mut header_printed = !opts.header;
    let mut eof = false;
    let mut seq_counter: u64 = 0;

    let mut read_next = |stream: &mut BedLineStream,
                         header_buf: &mut Vec<u8>|
     -> FastPathResult<Option<MergeRec>> {
        if eof {
            return Ok(None);
        }
        while let Some(line) = stream.next_line()? {
            if line.is_empty() {
                continue;
            }
            if in_header && is_header_line(line) {
                if opts.header {
                    header_buf.extend_from_slice(line);
                    header_buf.push(b'\n');
                }
                continue;
            }
            in_header = false;
            let rec = parse_bed_line(line).ok_or_else(|| {
                eprintln!("Error: malformed BED line in {}", opts.input_path);
                FastPathError::Fatal(1)
            })?;
            if !has_prev_rec || rec.chrom != prev_chrom.as_slice() {
                if found_chroms.contains(rec.chrom) {
                    return Err(report_sort_error(&opts.input_path, None, line));
                }
                found_chroms.insert(rec.chrom.to_vec());
                prev_chrom.clear();
                prev_chrom.extend_from_slice(rec.chrom);
                prev_start = rec.orig_start;
                has_prev_rec = true;
            } else {
                if rec.orig_start < prev_start {
                    return Err(report_sort_error(&opts.input_path, None, line));
                }
                prev_start = rec.orig_start;
            }
            let seq = seq_counter;
            seq_counter += 1;
            return Ok(Some(MergeRec {
                chrom: rec.chrom.to_vec(),
                orig_start: rec.orig_start,
                orig_end: rec.orig_end,
                adj_start: rec.adj_start,
                adj_end: rec.adj_end,
                zero_len: rec.zero_len,
                strand: rec.strand,
                seq,
                raw_line: if opts.col_ops.is_empty() {
                    Vec::new()
                } else {
                    line.to_vec()
                },
            }));
        }
        eof = true;
        Ok(None)
    };

    let mut stored = StrandQueue::default();
    let mut aggs: Vec<ColAgg> = opts
        .col_ops
        .iter()
        .map(|&(c, op)| ColAgg::new(c, op))
        .collect();

    let push_storage = |stored: &mut StrandQueue, rec: MergeRec| {
        let reject = (opts.strand_mode == DesiredStrand::ForwardOnly
            && rec.strand != Strand::Forward)
            || (opts.strand_mode == DesiredStrand::ReverseOnly && rec.strand != Strand::Reverse)
            || (opts.strand_mode != DesiredStrand::Any && rec.strand == Strand::Unknown);
        if !reject {
            stored.push(rec);
        }
    };

    loop {
        let mut start_rec = stored.pop_any();
        while start_rec.is_none() {
            let next = match read_next(&mut stream, &mut header_buf)? {
                Some(r) => r,
                None => break,
            };
            if (opts.strand_mode == DesiredStrand::ForwardOnly && next.strand != Strand::Forward)
                || (opts.strand_mode == DesiredStrand::ReverseOnly
                    && next.strand != Strand::Reverse)
                || (opts.strand_mode != DesiredStrand::Any && next.strand == Strand::Unknown)
            {
                continue;
            }
            start_rec = Some(next);
        }

        let start_rec = match start_rec {
            Some(r) => r,
            None => break,
        };

        if !header_printed {
            if !header_buf.is_empty() {
                out.write_all(&header_buf)?;
            }
            header_printed = true;
        }

        let must_match_strand = opts.strand_mode != DesiredStrand::Any;
        let must_keep_opposite = opts.strand_mode == DesiredStrand::SameEither;
        let curr_strand = start_rec.strand;
        let must_be_fwd = opts.strand_mode == DesiredStrand::ForwardOnly
            || (opts.strand_mode == DesiredStrand::SameEither && curr_strand == Strand::Forward);
        let must_be_rev = opts.strand_mode == DesiredStrand::ReverseOnly
            || (opts.strand_mode == DesiredStrand::SameEither && curr_strand == Strand::Reverse);

        for agg in &mut aggs {
            agg.reset();
            agg.add(&start_rec.raw_line, &opts.delim)?;
        }

        let mut curr_end = start_rec.adj_end;
        let mut made_composite = false;

        loop {
            let mut taken_from_storage = false;
            let next_rec = if let Some(r) = if must_match_strand {
                stored.pop_strand(curr_strand)
            } else {
                stored.pop_any()
            } {
                taken_from_storage = true;
                r
            } else {
                match read_next(&mut stream, &mut header_buf)? {
                    Some(r) => r,
                    None => break,
                }
            };

            let must_delete = must_match_strand && next_rec.strand == Strand::Unknown;
            if next_rec.chrom != start_rec.chrom {
                if !must_delete {
                    push_storage(&mut stored, next_rec);
                }
                break;
            }
            if next_rec.adj_start > curr_end.saturating_add(opts.max_distance) {
                if !must_delete {
                    push_storage(&mut stored, next_rec);
                }
                break;
            }
            if must_delete {
                continue;
            }
            if !taken_from_storage
                && ((must_be_fwd && next_rec.strand != Strand::Forward)
                    || (must_be_rev && next_rec.strand != Strand::Reverse))
            {
                if must_keep_opposite {
                    push_storage(&mut stored, next_rec);
                }
                continue;
            }

            for agg in &mut aggs {
                agg.add(&next_rec.raw_line, &opts.delim)?;
            }
            made_composite = true;
            if next_rec.adj_end > curr_end {
                curr_end = next_rec.adj_end;
            }
        }

        let (out_s, out_e) = if !made_composite && start_rec.zero_len {
            (start_rec.orig_start, start_rec.orig_end)
        } else {
            (start_rec.adj_start, curr_end)
        };
        out.write_all(&start_rec.chrom)?;
        out.write_byte(b'\t')?;
        out.write_i64(out_s)?;
        out.write_byte(b'\t')?;
        out.write_i64(out_e)?;
        let mut last_err: Option<(usize, &[u8])> = None;
        for agg in &aggs {
            out.write_byte(b'\t')?;
            agg.write_result(&mut out, &opts.delim)?;
            if let Some(ref bad) = agg.last_non_num {
                last_err = Some((agg.col, bad.as_slice()));
            }
        }
        if let Some((col, bad)) = last_err {
            eprintln!(
                " ***** WARNING: Non numeric value {} in {}.",
                String::from_utf8_lossy(bad),
                col
            );
        }
        out.write_byte(b'\n')?;
    }

    if !header_printed && !header_buf.is_empty() {
        out.write_all(&header_buf)?;
    }

    out.flush()?;
    Ok(())
}
