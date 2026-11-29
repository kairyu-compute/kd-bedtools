//! Fast flat-buffer and advisory external-merge BED sort.
//!
//! Supports default lexicographic `(chrom, start)`, `-g`/`-faidx`, `-sizeA`, `-sizeD`,
//! `-chrThenSizeA`, `-chrThenSizeD`, `-i`, `-header`, and advisory `--memory-budget` /
//! `SHELTIEBED_MEMORY_BUDGET` (switching transparently to bounded external k-way merge sort
//! when the input exceeds the advisory memory budget).

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufWriter, Write};

use memchr::memchr;
use rustc_hash::FxHashMap;

use crate::bed::{is_header_line, parse_bed_line, sniff_bed_schema};
use crate::io::{
    load_genome_order, parse_memory_budget, read_all_bed_bytes, BedLineStream, FastPathError,
    FastPathResult, FastWriter,
};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum SortMode {
    Default,
    Faidx,
    SizeAsc,
    SizeDesc,
    ChromThenSizeAsc,
    ChromThenSizeDesc,
}

#[derive(Debug)]
struct SortOpts {
    input_path: String,
    mode: SortMode,
    faidx_path: Option<String>,
    header: bool,
    memory_budget: Option<usize>,
}

fn parse_args(args: &[String]) -> FastPathResult<SortOpts> {
    let mut input_path: Option<String> = None;
    let mut mode = SortMode::Default;
    let mut sort_choices = 0usize;
    let mut faidx_path: Option<String> = None;
    let mut header = false;
    let mut memory_budget: Option<usize> = std::env::var("SHELTIEBED_MEMORY_BUDGET")
        .ok()
        .and_then(|s| parse_memory_budget(&s).ok());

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
            "-sizeA" => {
                mode = SortMode::SizeAsc;
                sort_choices += 1;
                i += 1;
            }
            "-sizeD" => {
                mode = SortMode::SizeDesc;
                sort_choices += 1;
                i += 1;
            }
            "-chrThenSizeA" => {
                mode = SortMode::ChromThenSizeAsc;
                sort_choices += 1;
                i += 1;
            }
            "-chrThenSizeD" => {
                mode = SortMode::ChromThenSizeDesc;
                sort_choices += 1;
                i += 1;
            }
            "-faidx" | "-g" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                faidx_path = Some(args[i + 1].clone());
                mode = SortMode::Faidx;
                sort_choices += 1;
                i += 2;
            }
            "-header" => {
                header = true;
                i += 1;
            }
            "--memory-budget" => {
                if i + 1 >= args.len() {
                    eprintln!("***** ERROR: --memory-budget requires a size argument (e.g. 512M). *****");
                    return Err(FastPathError::Fatal(1));
                }
                match parse_memory_budget(&args[i + 1]) {
                    Ok(bytes) => memory_budget = Some(bytes),
                    Err(msg) => {
                        eprintln!("***** ERROR: {} *****", msg);
                        return Err(FastPathError::Fatal(1));
                    }
                }
                i += 2;
            }
            s if s.starts_with("--memory-budget=") => {
                let val = &s["--memory-budget=".len()..];
                match parse_memory_budget(val) {
                    Ok(bytes) => memory_budget = Some(bytes),
                    Err(msg) => {
                        eprintln!("***** ERROR: {} *****", msg);
                        return Err(FastPathError::Fatal(1));
                    }
                }
                i += 1;
            }
            // -chrThenScoreA, -chrThenScoreD, -h, etc. fall back to upstream C++.
            _ => return Err(FastPathError::Fallback),
        }
    }

    if sort_choices > 1 {
        return Err(FastPathError::Fallback);
    }
    let input_path = input_path.ok_or(FastPathError::Fallback)?;

    Ok(SortOpts {
        input_path,
        mode,
        faidx_path,
        header,
        memory_budget,
    })
}

/// Compact 32-byte record index pointing directly into the flat input byte buffer.
#[derive(Copy, Clone, Debug)]
struct SortRec {
    chrom_rank: u32,
    orig_start: i64,
    /// Size matching `bedtools` (`adj_end - adj_start`, i.e., `2` for zero-len intervals in BedFile).
    size: i64,
    line_off: u64,
    line_len: u32,
    orig_idx: u32,
}

#[inline]
fn compare_records(a: &SortRec, b: &SortRec, mode: SortMode) -> Ordering {
    match mode {
        SortMode::Default | SortMode::Faidx => a
            .chrom_rank
            .cmp(&b.chrom_rank)
            .then_with(|| a.orig_start.cmp(&b.orig_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx)),
        SortMode::SizeAsc => a
            .size
            .cmp(&b.size)
            .then_with(|| a.chrom_rank.cmp(&b.chrom_rank))
            .then_with(|| a.orig_start.cmp(&b.orig_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx)),
        SortMode::SizeDesc => b
            .size
            .cmp(&a.size)
            .then_with(|| a.chrom_rank.cmp(&b.chrom_rank))
            .then_with(|| a.orig_start.cmp(&b.orig_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx)),
        SortMode::ChromThenSizeAsc => a
            .chrom_rank
            .cmp(&b.chrom_rank)
            .then_with(|| a.size.cmp(&b.size))
            .then_with(|| a.orig_start.cmp(&b.orig_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx)),
        SortMode::ChromThenSizeDesc => a
            .chrom_rank
            .cmp(&b.chrom_rank)
            .then_with(|| b.size.cmp(&a.size))
            .then_with(|| a.orig_start.cmp(&b.orig_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx)),
    }
}

pub fn run(args: &[String]) -> FastPathResult<()> {
    let opts = parse_args(args)?;
    // Verify tab-delimited BED input before proceeding.
    let _schema = sniff_bed_schema(&opts.input_path)?;

    let faidx_map = if let Some(ref fp) = opts.faidx_path {
        Some(load_genome_order(fp)?.0)
    } else {
        None
    };

    // Advisory memory-budget external merge sort trigger:
    // Estimate in-memory footprint as ~2x uncompressed size (buffer + SortRec array).
    // Only trigger external merge when a budget was explicitly set and plain file size * 2 > budget.
    if let Some(budget) = opts.memory_budget {
        if let Ok(meta) = std::fs::metadata(&opts.input_path) {
            let est_bytes = (meta.len() as usize).saturating_mul(2);
            if est_bytes > budget && budget >= 256 * 1024 {
                return run_external_sort(&opts, faidx_map.as_ref(), budget);
            }
        }
    }

    run_in_memory_sort(&opts, faidx_map.as_ref())
}

fn run_in_memory_sort(
    opts: &SortOpts,
    faidx_map: Option<&FxHashMap<Vec<u8>, u32>>,
) -> FastPathResult<()> {
    let data = read_all_bed_bytes(&opts.input_path)?;

    // Intern chromosome names and scan all lines into a compact flat Vec<SortRec>.
    let mut chrom_to_id: FxHashMap<&[u8], u32> = FxHashMap::default();
    let mut chrom_names: Vec<&[u8]> = Vec::new();
    let mut records: Vec<SortRec> = Vec::with_capacity((data.len() / 32).max(1024));
    let mut header_spans: Vec<(usize, usize)> = Vec::new();

    let mut pos = 0usize;
    let mut in_header = true;
    let mut last_chrom: &[u8] = b"";
    let mut last_chrom_id: u32 = 0;

    while pos < data.len() {
        let start = pos;
        let line_end = match memchr(b'\n', &data[pos..]) {
            Some(rel) => {
                pos = start + rel + 1;
                start + rel
            }
            None => {
                pos = data.len();
                data.len()
            }
        };
        let mut end = line_end;
        if end > start && data[end - 1] == b'\r' {
            end -= 1;
        }
        let line = &data[start..end];
        if line.is_empty() {
            continue;
        }
        if in_header && is_header_line(line) {
            if opts.header {
                header_spans.push((start, end));
            }
            continue;
        }
        in_header = false;

        let parsed = parse_bed_line(line).ok_or(FastPathError::Fallback)?;

        let cid = if !last_chrom.is_empty() && parsed.chrom == last_chrom {
            last_chrom_id
        } else if let Some(fmap) = faidx_map {
            match fmap.get(parsed.chrom) {
                Some(&rank) => {
                    last_chrom = parsed.chrom;
                    last_chrom_id = rank;
                    rank
                }
                None => {
                    // Undefined chrom in faidx: fall back so upstream emits exact stderr error.
                    return Err(FastPathError::Fallback);
                }
            }
        } else if let Some(&id) = chrom_to_id.get(parsed.chrom) {
            last_chrom = parsed.chrom;
            last_chrom_id = id;
            id
        } else {
            let id = chrom_names.len() as u32;
            chrom_names.push(parsed.chrom);
            chrom_to_id.insert(parsed.chrom, id);
            last_chrom = parsed.chrom;
            last_chrom_id = id;
            id
        };

        let orig_idx = records.len() as u32;
        records.push(SortRec {
            chrom_rank: cid,
            orig_start: parsed.orig_start,
            size: parsed.adj_end - parsed.adj_start,
            line_off: start as u64,
            line_len: (end - start) as u32,
            orig_idx,
        });
    }

    // If not using faidx, map interned chrom IDs to exact ASCII lexicographical ranks.
    if faidx_map.is_none() && !chrom_names.is_empty() {
        let mut order: Vec<usize> = (0..chrom_names.len()).collect();
        order.sort_unstable_by(|&i, &j| chrom_names[i].cmp(chrom_names[j]));
        let mut id_to_rank = vec![0u32; chrom_names.len()];
        for (rank, &orig_id) in order.iter().enumerate() {
            id_to_rank[orig_id] = rank as u32;
        }
        for rec in &mut records {
            rec.chrom_rank = id_to_rank[rec.chrom_rank as usize];
        }
    }

    let mode = opts.mode;
    records.sort_unstable_by(|a, b| compare_records(a, b, mode));

    let mut out = FastWriter::stdout();
    for &(hs, he) in &header_spans {
        out.write_all(&data[hs..he])?;
        out.write_byte(b'\n')?;
    }
    for rec in &records {
        let s = rec.line_off as usize;
        let e = s + rec.line_len as usize;
        out.write_all(&data[s..e])?;
        out.write_byte(b'\n')?;
    }
    out.flush()?;
    Ok(())
}

/// Bounded external k-way merge sort used when explicit `--memory-budget` is smaller than input.
fn run_external_sort(
    opts: &SortOpts,
    faidx_map: Option<&FxHashMap<Vec<u8>, u32>>,
    budget_bytes: usize,
) -> FastPathResult<()> {
    let mut stream = BedLineStream::open(&opts.input_path)?;
    let chunk_limit = (budget_bytes / 2).max(128 * 1024);

    let temp_dir = std::env::temp_dir();
    let pid = std::process::id();
    let mut run_paths: Vec<std::path::PathBuf> = Vec::new();
    let mut header_lines: Vec<Vec<u8>> = Vec::new();
    let mut in_header = true;

    let mut chunk_buf: Vec<u8> = Vec::with_capacity(chunk_limit.min(8 * 1024 * 1024));
    let mut chunk_recs: Vec<(Vec<u8>, i64, i64, usize, usize, u64)> = Vec::new();
    let mut global_idx: u64 = 0;

    let flush_run = |run_paths: &mut Vec<std::path::PathBuf>,
                     chunk_buf: &mut Vec<u8>,
                     chunk_recs: &mut Vec<(Vec<u8>, i64, i64, usize, usize, u64)>|
     -> FastPathResult<()> {
        if chunk_recs.is_empty() {
            return Ok(());
        }
        let mode = opts.mode;
        chunk_recs.sort_unstable_by(|a, b| {
            let cmp_chrom = || -> Ordering {
                if let Some(fmap) = faidx_map {
                    let ra = fmap.get(&a.0).copied().unwrap_or(u32::MAX);
                    let rb = fmap.get(&b.0).copied().unwrap_or(u32::MAX);
                    ra.cmp(&rb)
                } else {
                    a.0.cmp(&b.0)
                }
            };
            match mode {
                SortMode::Default | SortMode::Faidx => cmp_chrom()
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.5.cmp(&b.5)),
                SortMode::SizeAsc => a
                    .2
                    .cmp(&b.2)
                    .then_with(cmp_chrom)
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.5.cmp(&b.5)),
                SortMode::SizeDesc => b
                    .2
                    .cmp(&a.2)
                    .then_with(cmp_chrom)
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.5.cmp(&b.5)),
                SortMode::ChromThenSizeAsc => cmp_chrom()
                    .then_with(|| a.2.cmp(&b.2))
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.5.cmp(&b.5)),
                SortMode::ChromThenSizeDesc => cmp_chrom()
                    .then_with(|| b.2.cmp(&a.2))
                    .then_with(|| a.1.cmp(&b.1))
                    .then_with(|| a.5.cmp(&b.5)),
            }
        });

        let run_path = temp_dir.join(format!("sheltiebed_sort_{}_{}.tmp", pid, run_paths.len()));
        let f = File::create(&run_path)?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        for &(_, _, _, off, len, _) in chunk_recs.iter() {
            w.write_all(&chunk_buf[off..off + len])?;
            w.write_all(b"\n")?;
        }
        w.flush()?;
        run_paths.push(run_path);
        chunk_buf.clear();
        chunk_recs.clear();
        Ok(())
    };

    while let Some(line) = stream.next_line()? {
        if line.is_empty() {
            continue;
        }
        if in_header && is_header_line(line) {
            if opts.header {
                header_lines.push(line.to_vec());
            }
            continue;
        }
        in_header = false;
        let parsed = parse_bed_line(line).ok_or(FastPathError::Fallback)?;
        if let Some(fmap) = faidx_map {
            if !fmap.contains_key(parsed.chrom) {
                for p in &run_paths {
                    let _ = std::fs::remove_file(p);
                }
                return Err(FastPathError::Fallback);
            }
        }
        let off = chunk_buf.len();
        chunk_buf.extend_from_slice(line);
        chunk_recs.push((
            parsed.chrom.to_vec(),
            parsed.orig_start,
            parsed.adj_end - parsed.adj_start,
            off,
            line.len(),
            global_idx,
        ));
        global_idx += 1;

        if chunk_buf.len() + chunk_recs.len() * 64 >= chunk_limit {
            flush_run(&mut run_paths, &mut chunk_buf, &mut chunk_recs)?;
        }
    }
    flush_run(&mut run_paths, &mut chunk_buf, &mut chunk_recs)?;

    // K-way min-heap merge across sorted temp runs.
    struct HeapItem {
        chrom: Vec<u8>,
        chrom_rank: Option<u32>,
        orig_start: i64,
        size: i64,
        run_idx: usize,
        seq: u64,
        line: Vec<u8>,
        mode: SortMode,
    }

    impl HeapItem {
        fn cmp_asc(&self, other: &Self) -> Ordering {
            let cmp_chrom = || -> Ordering {
                match (self.chrom_rank, other.chrom_rank) {
                    (Some(a), Some(b)) => a.cmp(&b),
                    _ => self.chrom.cmp(&other.chrom),
                }
            };
            match self.mode {
                SortMode::Default | SortMode::Faidx => cmp_chrom()
                    .then_with(|| self.orig_start.cmp(&other.orig_start))
                    .then_with(|| self.run_idx.cmp(&other.run_idx))
                    .then_with(|| self.seq.cmp(&other.seq)),
                SortMode::SizeAsc => self
                    .size
                    .cmp(&other.size)
                    .then_with(cmp_chrom)
                    .then_with(|| self.orig_start.cmp(&other.orig_start))
                    .then_with(|| self.run_idx.cmp(&other.run_idx))
                    .then_with(|| self.seq.cmp(&other.seq)),
                SortMode::SizeDesc => other
                    .size
                    .cmp(&self.size)
                    .then_with(cmp_chrom)
                    .then_with(|| self.orig_start.cmp(&other.orig_start))
                    .then_with(|| self.run_idx.cmp(&other.run_idx))
                    .then_with(|| self.seq.cmp(&other.seq)),
                SortMode::ChromThenSizeAsc => cmp_chrom()
                    .then_with(|| self.size.cmp(&other.size))
                    .then_with(|| self.orig_start.cmp(&other.orig_start))
                    .then_with(|| self.run_idx.cmp(&other.run_idx))
                    .then_with(|| self.seq.cmp(&other.seq)),
                SortMode::ChromThenSizeDesc => cmp_chrom()
                    .then_with(|| other.size.cmp(&self.size))
                    .then_with(|| self.orig_start.cmp(&other.orig_start))
                    .then_with(|| self.run_idx.cmp(&other.run_idx))
                    .then_with(|| self.seq.cmp(&other.seq)),
            }
        }
    }

    impl PartialEq for HeapItem {
        fn eq(&self, other: &Self) -> bool {
            self.cmp(other) == Ordering::Equal
        }
    }
    impl Eq for HeapItem {}
    impl PartialOrd for HeapItem {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for HeapItem {
        fn cmp(&self, other: &Self) -> Ordering {
            // Reverse for min-heap behavior in BinaryHeap.
            other.cmp_asc(self)
        }
    }

    let mut readers: Vec<BedLineStream> = Vec::with_capacity(run_paths.len());
    let mut seqs: Vec<u64> = vec![0; run_paths.len()];
    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::with_capacity(run_paths.len());

    for (ridx, path) in run_paths.iter().enumerate() {
        let pstr = path.to_string_lossy();
        let mut r = BedLineStream::open(&pstr)?;
        if let Some(line) = r.next_line()? {
            if let Some(parsed) = parse_bed_line(line) {
                heap.push(HeapItem {
                    chrom: parsed.chrom.to_vec(),
                    chrom_rank: faidx_map.and_then(|m| m.get(parsed.chrom).copied()),
                    orig_start: parsed.orig_start,
                    size: parsed.adj_end - parsed.adj_start,
                    run_idx: ridx,
                    seq: 0,
                    line: line.to_vec(),
                    mode: opts.mode,
                });
                seqs[ridx] = 1;
            }
        }
        readers.push(r);
    }

    let mut out = FastWriter::stdout();
    for h in &header_lines {
        out.write_all(h)?;
        out.write_byte(b'\n')?;
    }

    while let Some(item) = heap.pop() {
        out.write_all(&item.line)?;
        out.write_byte(b'\n')?;
        let ridx = item.run_idx;
        if let Some(next_line) = readers[ridx].next_line()? {
            if let Some(parsed) = parse_bed_line(next_line) {
                let seq = seqs[ridx];
                seqs[ridx] += 1;
                heap.push(HeapItem {
                    chrom: parsed.chrom.to_vec(),
                    chrom_rank: faidx_map.and_then(|m| m.get(parsed.chrom).copied()),
                    orig_start: parsed.orig_start,
                    size: parsed.adj_end - parsed.adj_start,
                    run_idx: ridx,
                    seq,
                    line: next_line.to_vec(),
                    mode: opts.mode,
                });
            }
        }
    }

    out.flush()?;
    for p in &run_paths {
        let _ = std::fs::remove_file(p);
    }
    Ok(())
}
