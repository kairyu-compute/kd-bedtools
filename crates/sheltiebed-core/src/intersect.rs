//! Fast-path `intersect` supporting both `-sorted` streaming sweep-line and unsorted IITree
//! queries with exact bedtools v2.31.1 byte-for-byte output formatting and UCSC BinTree hit order.

use crate::bed::{
    is_header_line, parse_bed_line, sniff_bed_schema, BedSchema, NameConventionChecker,
    OverlapParams,
};
use crate::io::{
    parse_memory_budget, BedLineStream, FastPathError, FastPathResult, FastWriter,
};
use crate::sweep::{SortedSweep, UnsortedDb};

#[derive(Debug)]
struct IntersectOpts {
    a_path: String,
    b_path: String,
    genome_path: Option<String>,
    sorted: bool,
    wa: bool,
    wb: bool,
    u: bool,
    v: bool,
    c: bool,
    wo: bool,
    wao: bool,
    loj: bool,
    header: bool,
    no_name_check: bool,
    params: OverlapParams,
    _memory_budget: Option<usize>,
}

fn parse_args(args: &[String]) -> FastPathResult<IntersectOpts> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut genome_path: Option<String> = None;
    let mut sorted = false;
    let mut wa = false;
    let mut wb = false;
    let mut u = false;
    let mut v = false;
    let mut c = false;
    let mut wo = false;
    let mut wao = false;
    let mut loj = false;
    let mut header = false;
    let mut no_name_check = false;
    let mut params = OverlapParams::default();
    let mut memory_budget: Option<usize> = std::env::var("SHELTIEBED_MEMORY_BUDGET")
        .ok()
        .and_then(|s| parse_memory_budget(&s).ok());

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-a" => {
                if i + 1 >= args.len() || a_path.is_some() {
                    return Err(FastPathError::Fallback);
                }
                a_path = Some(args[i + 1].clone());
                i += 2;
            }
            "-b" => {
                if i + 1 >= args.len() || b_path.is_some() {
                    return Err(FastPathError::Fallback);
                }
                b_path = Some(args[i + 1].clone());
                i += 2;
                // Multiple -b files: hand off to upstream C++.
                if i < args.len() && !args[i].starts_with('-') {
                    return Err(FastPathError::Fallback);
                }
            }
            "-g" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                genome_path = Some(args[i + 1].clone());
                i += 2;
            }
            "-sorted" => {
                sorted = true;
                i += 1;
            }
            "-wa" => {
                wa = true;
                i += 1;
            }
            "-wb" => {
                wb = true;
                i += 1;
            }
            "-u" => {
                u = true;
                i += 1;
            }
            "-v" => {
                v = true;
                i += 1;
            }
            "-c" => {
                c = true;
                i += 1;
            }
            "-wo" => {
                wo = true;
                i += 1;
            }
            "-wao" => {
                wao = true;
                wo = true;
                i += 1;
            }
            "-loj" => {
                loj = true;
                i += 1;
            }
            "-f" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                let val: f32 = args[i + 1].parse().map_err(|_| FastPathError::Fallback)?;
                params.frac_a = val;
                params.have_frac_a = true;
                i += 2;
            }
            "-F" => {
                if i + 1 >= args.len() {
                    return Err(FastPathError::Fallback);
                }
                let val: f32 = args[i + 1].parse().map_err(|_| FastPathError::Fallback)?;
                params.frac_b = val;
                params.have_frac_b = true;
                i += 2;
            }
            "-r" => {
                params.reciprocal = true;
                i += 1;
            }
            "-e" => {
                params.either = true;
                i += 1;
            }
            "-s" => {
                params.same_strand = true;
                i += 1;
            }
            "-S" => {
                params.diff_strand = true;
                i += 1;
            }
            "-header" => {
                header = true;
                i += 1;
            }
            "-nonamecheck" => {
                no_name_check = true;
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
            _ => {
                // Any exotic flag (-split, -abam, -bed, -C, -names, -filenames, -sortout, -h, etc.)
                return Err(FastPathError::Fallback);
            }
        }
    }

    let a_path = a_path.ok_or(FastPathError::Fallback)?;
    let b_path = b_path.ok_or(FastPathError::Fallback)?;

    // Validate option combinations identically to ContextIntersect::isValidState;
    // on any invalid combination, fall back so upstream prints its exact error & help.
    if u && v {
        return Err(FastPathError::Fallback);
    }
    if c && (u || wb) {
        return Err(FastPathError::Fallback);
    }
    if params.have_frac_a && (params.frac_a <= 0.0 || params.frac_a > 1.0 || params.frac_a.is_nan())
    {
        return Err(FastPathError::Fallback);
    }
    if params.have_frac_b && (params.frac_b <= 0.0 || params.frac_b > 1.0 || params.frac_b.is_nan())
    {
        return Err(FastPathError::Fallback);
    }
    if params.have_frac_b && !params.have_frac_a && params.either {
        return Err(FastPathError::Fallback);
    }
    if params.have_frac_b && params.reciprocal {
        return Err(FastPathError::Fallback);
    }
    if wo && (wa || wb || c || u) {
        return Err(FastPathError::Fallback);
    }
    if params.same_strand && params.diff_strand {
        return Err(FastPathError::Fallback);
    }
    // Upstream quirk: -g without -sorted is rejected or ignored in certain combos; let upstream handle.
    if genome_path.is_some() && !sorted {
        return Err(FastPathError::Fallback);
    }

    Ok(IntersectOpts {
        a_path,
        b_path,
        genome_path,
        sorted,
        wa,
        wb,
        u,
        v,
        c,
        wo,
        wao,
        loj,
        header,
        no_name_check,
        params,
        _memory_budget: memory_budget,
    })
}

/// Write query record with clipped `(max_start, min_end)` coordinates (default / `-wb` output).
#[inline]
fn write_clipped_query(
    out: &mut FastWriter,
    chrom: &[u8],
    max_start: i64,
    min_end: i64,
    raw_line: &[u8],
    rest_offset: usize,
) -> std::io::Result<()> {
    out.write_all(chrom)?;
    out.write_byte(b'\t')?;
    out.write_i64(max_start)?;
    out.write_byte(b'\t')?;
    out.write_i64(min_end)?;
    if rest_offset < raw_line.len() {
        out.write_all(&raw_line[rest_offset..])?;
    }
    Ok(())
}

/// Write a single overlap pair matching `RecordOutputMgr::reportOverlapDetail` verbatim,
/// including bedtools's exact zero-length overlap coordinate and `-wo` length quirks.
#[inline]
#[allow(clippy::too_many_arguments)]
fn write_overlap_detail(
    out: &mut FastWriter,
    opts: &IntersectOpts,
    q_chrom: &[u8],
    q_orig_start: i64,
    q_orig_end: i64,
    q_rest_offset: usize,
    q_raw: &[u8],
    b_adj_start: i64,
    b_adj_end: i64,
    b_zero_len: bool,
    b_raw: &[u8],
) -> std::io::Result<()> {
    // Matches RecordOutputMgr.cpp:251 + 367-427:
    // keyRecord was already undone to (orig_start, orig_end), while hitRecord still has adjusted coords!
    let mut max_start = q_orig_start.max(b_adj_start);
    let mut min_end = q_orig_end.min(b_adj_end);

    if !opts.wa && !opts.wb && !opts.wo && !opts.loj {
        write_clipped_query(out, q_chrom, max_start, min_end, q_raw, q_rest_offset)?;
    } else if (opts.wa && opts.wb) || opts.loj {
        out.write_all(q_raw)?;
        out.write_byte(b'\t')?;
        out.write_all(b_raw)?;
    } else if opts.wa {
        out.write_all(q_raw)?;
    } else if opts.wb {
        write_clipped_query(out, q_chrom, max_start, min_end, q_raw, q_rest_offset)?;
        out.write_byte(b'\t')?;
        out.write_all(b_raw)?;
    } else if opts.wo {
        if b_zero_len {
            max_start += 1;
            min_end -= 1;
        }
        let overlap_bases = min_end - max_start;
        out.write_all(q_raw)?;
        out.write_byte(b'\t')?;
        out.write_all(b_raw)?;
        out.write_byte(b'\t')?;
        out.write_i64(overlap_bases)?;
    }
    out.write_byte(b'\n')
}

pub fn run(args: &[String]) -> FastPathResult<()> {
    let opts = parse_args(args)?;

    // Sniff schemas of both inputs before producing any output.
    let a_schema = sniff_bed_schema(&opts.a_path)?;
    let b_schema = sniff_bed_schema(&opts.b_path)?;

    // Check strandedness support identically to ContextBase::strandedToolSupported.
    if (opts.params.same_strand || opts.params.diff_strand)
        && (!a_schema.has_strand() || !b_schema.has_strand())
    {
        return Err(FastPathError::Fallback);
    }
    // Reject Bed4 strand edge case (rare non-standard 4-col strand file) to upstream.
    if (opts.params.same_strand || opts.params.diff_strand)
        && (matches!(a_schema, BedSchema::Bed4) || matches!(b_schema, BedSchema::Bed4))
    {
        return Err(FastPathError::Fallback);
    }

    let need_b_lines = opts.wb || opts.wo || opts.wao || opts.loj;
    let null_b = if opts.wao || opts.loj {
        b_schema.null_record_bytes()
    } else {
        Vec::new()
    };

    if opts.sorted {
        run_sorted(&opts, need_b_lines, &null_b)
    } else {
        run_unsorted(&opts, need_b_lines, &null_b)
    }
}

fn run_sorted(opts: &IntersectOpts, need_b_lines: bool, null_b: &[u8]) -> FastPathResult<()> {
    let run_to_query_end = opts.v || opts.c || opts.wo || opts.wao || opts.loj;
    let mut sweep = SortedSweep::open(
        &opts.a_path,
        &opts.b_path,
        opts.genome_path.as_deref(),
        need_b_lines,
        run_to_query_end,
        opts.no_name_check,
    )?;

    let mut out = FastWriter::stdout();
    let printable = !(opts.u || opts.v || opts.c);
    let mut header_printed = !opts.header;

    sweep.run(opts.params, |q, cache, line_pool, hit_indices, a_header| {
        if !header_printed {
            if !a_header.is_empty() {
                out.write_all(a_header)?;
            }
            header_printed = true;
        }

        if printable {
            if hit_indices.is_empty() {
                if opts.wao {
                    out.write_all(&q.raw_line)?;
                    out.write_byte(b'\t')?;
                    out.write_all(null_b)?;
                    out.write_all(b"\t0\n")?;
                } else if opts.loj {
                    out.write_all(&q.raw_line)?;
                    out.write_byte(b'\t')?;
                    out.write_all(null_b)?;
                    out.write_byte(b'\n')?;
                }
            } else {
                for &idx in hit_indices {
                    let b = &cache[idx];
                    write_overlap_detail(
                        &mut out,
                        opts,
                        &q.chrom,
                        q.orig_start,
                        q.orig_end,
                        q.rest_offset,
                        &q.raw_line,
                        b.adj_start,
                        b.adj_end,
                        b.zero_len,
                        line_pool.get(b.line_slot),
                    )?;
                }
            }
        } else if opts.u {
            if !hit_indices.is_empty() {
                out.write_all(&q.raw_line)?;
                out.write_byte(b'\n')?;
            }
        } else if opts.v {
            if hit_indices.is_empty() {
                out.write_all(&q.raw_line)?;
                out.write_byte(b'\n')?;
            }
        } else if opts.c {
            out.write_all(&q.raw_line)?;
            out.write_byte(b'\t')?;
            out.write_usize(hit_indices.len())?;
            out.write_byte(b'\n')?;
        }

        Ok(())
    })?;

    if !header_printed {
        let h = sweep.take_header();
        if !h.is_empty() {
            out.write_all(&h)?;
        }
    }

    out.flush()?;
    Ok(())
}

fn run_unsorted(opts: &IntersectOpts, need_b_lines: bool, null_b: &[u8]) -> FastPathResult<()> {
    let mut name_checker = NameConventionChecker::new(opts.no_name_check);

    // Output order depends on B's UCSC BinTree order when emitting per-hit records with B coords/text
    // (default clipped coords, -wb, -wo, -wao, -loj). -wa alone only depends on count, and -u/-v/-c do not!
    let need_bin_order = !(opts.u || opts.v || opts.c || (opts.wa && !opts.wb && !opts.loj));

    // Load B first (matching BinTree::loadDB name-check order).
    let db = UnsortedDb::load(&opts.b_path, need_b_lines, need_bin_order, &mut name_checker)?;

    // Open A stream before emitting anything.
    let mut a_stream = BedLineStream::open(&opts.a_path)?;
    let mut out = FastWriter::stdout();

    let printable = !(opts.u || opts.v || opts.c);
    let mut in_header = true;
    let mut header_buf: Vec<u8> = Vec::new();
    let mut header_printed = !opts.header;

    // Reusable per-query hit buffer: stores (bin_key, adj_start, adj_end, zero_len, payload_idx).
    let mut hits: Vec<(u64, i64, i64, bool, u32)> = Vec::with_capacity(64);

    // Cache last looked-up chrom to avoid hashing on sorted/grouped A files.
    let mut last_chrom: Vec<u8> = Vec::new();
    let mut last_tree: Option<*const crate::iitree::IITree> = None;

    while let Some(line) = a_stream.next_line()? {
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
            eprintln!("Error: malformed BED line in {}", opts.a_path);
            FastPathError::Fatal(1)
        })?;
        name_checker.check(rec.chrom, &opts.a_path, line);

        // Look up chromosome tree (with 1-entry cache).
        let tree_opt = if rec.chrom == last_chrom.as_slice() {
            last_tree.map(|p| unsafe { &*p })
        } else {
            last_chrom.clear();
            last_chrom.extend_from_slice(rec.chrom);
            let found = db.chrom_trees.get(&last_chrom);
            last_tree = found.map(|t| t as *const crate::iitree::IITree);
            found
        };

        if opts.u {
            let mut found_any = false;
            if let Some(tree) = tree_opt {
                tree.overlap_while(rec.adj_start, rec.adj_end, |b| {
                    if opts.params.matches(
                        rec.adj_start,
                        rec.adj_end,
                        rec.strand,
                        b.adj_start,
                        b.adj_end,
                        b.strand,
                    ) {
                        found_any = true;
                        false
                    } else {
                        true
                    }
                });
            }
            if found_any {
                out.write_all(line)?;
                out.write_byte(b'\n')?;
            }
        } else if opts.v {
            let mut found_any = false;
            if let Some(tree) = tree_opt {
                tree.overlap_while(rec.adj_start, rec.adj_end, |b| {
                    if opts.params.matches(
                        rec.adj_start,
                        rec.adj_end,
                        rec.strand,
                        b.adj_start,
                        b.adj_end,
                        b.strand,
                    ) {
                        found_any = true;
                        false
                    } else {
                        true
                    }
                });
            }
            if !found_any {
                out.write_all(line)?;
                out.write_byte(b'\n')?;
            }
        } else if opts.c {
            let mut count = 0usize;
            if let Some(tree) = tree_opt {
                tree.overlap_while(rec.adj_start, rec.adj_end, |b| {
                    if opts.params.matches(
                        rec.adj_start,
                        rec.adj_end,
                        rec.strand,
                        b.adj_start,
                        b.adj_end,
                        b.strand,
                    ) {
                        count += 1;
                    }
                    true
                });
            }
            out.write_all(line)?;
            out.write_byte(b'\t')?;
            out.write_usize(count)?;
            out.write_byte(b'\n')?;
        } else if printable {
            hits.clear();
            if let Some(tree) = tree_opt {
                tree.overlap_while(rec.adj_start, rec.adj_end, |b| {
                    if opts.params.matches(
                        rec.adj_start,
                        rec.adj_end,
                        rec.strand,
                        b.adj_start,
                        b.adj_end,
                        b.strand,
                    ) {
                        hits.push((b.bin_key, b.adj_start, b.adj_end, b.zero_len, b.payload_idx));
                    }
                    true
                });
            }

            if hits.is_empty() {
                if opts.wao {
                    out.write_all(line)?;
                    out.write_byte(b'\t')?;
                    out.write_all(null_b)?;
                    out.write_all(b"\t0\n")?;
                } else if opts.loj {
                    out.write_all(line)?;
                    out.write_byte(b'\t')?;
                    out.write_all(null_b)?;
                    out.write_byte(b'\n')?;
                }
            } else {
                if need_bin_order && hits.len() > 1 {
                    hits.sort_unstable_by_key(|h| h.0);
                }
                for &(_, b_adj_start, b_adj_end, b_zero_len, payload_idx) in &hits {
                    let b_raw = if need_b_lines {
                        db.get_line(payload_idx)
                    } else {
                        b""
                    };
                    write_overlap_detail(
                        &mut out,
                        opts,
                        rec.chrom,
                        rec.orig_start,
                        rec.orig_end,
                        rec.rest_offset,
                        line,
                        b_adj_start,
                        b_adj_end,
                        b_zero_len,
                        b_raw,
                    )?;
                }
            }
        }
    }

    if !header_printed && !header_buf.is_empty() {
        out.write_all(&header_buf)?;
    }

    out.flush()?;
    Ok(())
}
