//! Fast-path `subtract` supporting both `-sorted` streaming sweep-line and unsorted IITree
//! using O(k log k) exact interval complement arithmetic (zero per-base bitmaps).
//!
//! Supports default fractional removal, `-A`, `-N`, `-f`, `-F`, `-r`, `-e`, `-s`, `-S`,
//! `-g`, `-header`, and `-nonamecheck`, matching bedtools v2.31.1 byte-for-byte.

use crate::bed::{
    is_header_line, parse_bed_line, sniff_bed_schema, BedSchema, NameConventionChecker,
    OverlapParams,
};
use crate::io::{BedLineStream, FastPathError, FastPathResult, FastWriter};
use crate::sweep::{SortedSweep, UnsortedDb};

#[derive(Debug)]
struct SubtractOpts {
    a_path: String,
    b_path: String,
    genome_path: Option<String>,
    sorted: bool,
    remove_all: bool,
    remove_sum: bool,
    subtract_fraction: f32,
    header: bool,
    no_name_check: bool,
    params: OverlapParams,
}

fn parse_args(args: &[String]) -> FastPathResult<SubtractOpts> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut genome_path: Option<String> = None;
    let mut sorted = false;
    let mut remove_all = false;
    let mut remove_sum = false;
    let mut header = false;
    let mut no_name_check = false;
    let mut params = OverlapParams::default();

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
            "-A" => {
                remove_all = true;
                i += 1;
            }
            "-N" => {
                remove_sum = true;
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
            _ => return Err(FastPathError::Fallback),
        }
    }

    let a_path = a_path.ok_or(FastPathError::Fallback)?;
    let b_path = b_path.ok_or(FastPathError::Fallback)?;

    // Validate identically to ContextSubtract::isValidState + ContextIntersect::isValidState.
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
    if params.same_strand && params.diff_strand {
        return Err(FastPathError::Fallback);
    }
    if genome_path.is_some() && !sorted {
        return Err(FastPathError::Fallback);
    }

    // Matches SubtractFile constructor (subtractFile.cpp:15-18) + ContextSubtract default (1e-9).
    let mut subtract_fraction: f32 = 1e-9_f32;
    if remove_sum {
        // In ContextSubtract::handle_N(), haveFractionA becomes true; if user didn't pass -f,
        // ContextBase::_overlapFractionA defaults to 0.0 (which fails isValidState! -> wait:
        // ContextIntersect::isValidState rejects _haveFractionA && _overlapFractionA <= 0.0!).
        if !params.have_frac_a {
            return Err(FastPathError::Fallback);
        }
        subtract_fraction = params.frac_a;
        params.frac_a = 1e-9_f32;
    }

    Ok(SubtractOpts {
        a_path,
        b_path,
        genome_path,
        sorted,
        remove_all,
        remove_sum,
        subtract_fraction,
        header,
        no_name_check,
        params,
    })
}

/// Emit subtracted pieces of one A interval given clamped overlapping B intervals in `spans`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn emit_subtracted(
    out: &mut FastWriter,
    opts: &SubtractOpts,
    q_chrom: &[u8],
    q_orig_start: i64,
    q_orig_end: i64,
    q_adj_start: i64,
    q_adj_end: i64,
    q_rest_offset: usize,
    q_raw: &[u8],
    spans: &mut Vec<(i64, i64)>,
) -> std::io::Result<()> {
    if spans.is_empty() {
        out.write_all(q_raw)?;
        out.write_byte(b'\n')?;
        return Ok(());
    }

    let key_len = q_adj_end - q_adj_start;

    // Filter spans identically to subtractFile.cpp:82-99.
    let mut write_idx = 0usize;
    for r in 0..spans.len() {
        let (s, e) = spans[r];
        let cov_len = e - s;
        let cov_pct = (cov_len as f32) / (key_len as f32);
        if opts.remove_sum || cov_pct >= opts.subtract_fraction {
            spans[write_idx] = (s, e);
            write_idx += 1;
        }
    }
    spans.truncate(write_idx);

    if spans.is_empty() {
        // !basesRemoved: emit original A.
        out.write_all(q_raw)?;
        out.write_byte(b'\n')?;
        return Ok(());
    }

    if opts.remove_all {
        return Ok(());
    }

    // Sort and merge covered intervals in O(k log k).
    if spans.len() > 1 {
        spans.sort_unstable_by_key(|&(s, _)| s);
    }

    let mut covered_bases: i64 = 0;
    let mut merged_end_idx = 0usize;
    let mut cur_s = spans[0].0;
    let mut cur_e = spans[0].1;
    for r in 1..spans.len() {
        let (s, e) = spans[r];
        if s <= cur_e {
            if e > cur_e {
                cur_e = e;
            }
        } else {
            spans[merged_end_idx] = (cur_s, cur_e);
            merged_end_idx += 1;
            covered_bases += cur_e - cur_s;
            cur_s = s;
            cur_e = e;
        }
    }
    spans[merged_end_idx] = (cur_s, cur_e);
    merged_end_idx += 1;
    covered_bases += cur_e - cur_s;

    if opts.remove_sum {
        // Matches subtractFile.cpp:114-124 exactly (f32 arithmetic + strict `>`).
        let uncovered = key_len - covered_bases;
        let pct_covered: f32 = 1.0_f32 - (uncovered as f32) / (key_len as f32);
        if pct_covered > opts.subtract_fraction {
            return Ok(());
        } else {
            out.write_all(q_raw)?;
            out.write_byte(b'\n')?;
            return Ok(());
        }
    }

    // Emit uncovered complement blocks, clipped to [q_orig_start, q_orig_end] matching
    // RecordOutputMgr::reportOverlapDetail on zero-length records.
    let mut cursor = q_adj_start;
    for &(cs, ce) in &spans[..merged_end_idx] {
        if cs > cursor {
            let bs = cursor.max(q_orig_start);
            let be = cs.min(q_orig_end);
            out.write_all(q_chrom)?;
            out.write_byte(b'\t')?;
            out.write_i64(bs)?;
            out.write_byte(b'\t')?;
            out.write_i64(be)?;
            if q_rest_offset < q_raw.len() {
                out.write_all(&q_raw[q_rest_offset..])?;
            }
            out.write_byte(b'\n')?;
        }
        if ce > cursor {
            cursor = ce;
        }
    }
    if cursor < q_adj_end {
        let bs = cursor.max(q_orig_start);
        let be = q_adj_end.min(q_orig_end);
        out.write_all(q_chrom)?;
        out.write_byte(b'\t')?;
        out.write_i64(bs)?;
        out.write_byte(b'\t')?;
        out.write_i64(be)?;
        if q_rest_offset < q_raw.len() {
            out.write_all(&q_raw[q_rest_offset..])?;
        }
        out.write_byte(b'\n')?;
    }

    Ok(())
}

pub fn run(args: &[String]) -> FastPathResult<()> {
    let opts = parse_args(args)?;

    let a_schema = sniff_bed_schema(&opts.a_path)?;
    let b_schema = sniff_bed_schema(&opts.b_path)?;

    if (opts.params.same_strand || opts.params.diff_strand)
        && (!a_schema.has_strand()
            || !b_schema.has_strand()
            || matches!(a_schema, BedSchema::Bed4)
            || matches!(b_schema, BedSchema::Bed4))
    {
        return Err(FastPathError::Fallback);
    }

    if opts.sorted {
        run_sorted(&opts)
    } else {
        run_unsorted(&opts)
    }
}

fn run_sorted(opts: &SubtractOpts) -> FastPathResult<()> {
    let mut sweep = SortedSweep::open(
        &opts.a_path,
        &opts.b_path,
        opts.genome_path.as_deref(),
        false,
        true,
        opts.no_name_check,
    )?;

    let mut out = FastWriter::stdout();
    let mut header_printed = !opts.header;
    let mut spans: Vec<(i64, i64)> = Vec::with_capacity(32);

    sweep.run(opts.params, |q, cache, _line_pool, hit_indices, a_header| {
        if !header_printed {
            if !a_header.is_empty() {
                out.write_all(a_header)?;
            }
            header_printed = true;
        }

        spans.clear();
        for &idx in hit_indices {
            let b = &cache[idx];
            let s = q.adj_start.max(b.adj_start);
            let e = q.adj_end.min(b.adj_end);
            if e > s {
                spans.push((s, e));
            }
        }

        emit_subtracted(
            &mut out,
            opts,
            &q.chrom,
            q.orig_start,
            q.orig_end,
            q.adj_start,
            q.adj_end,
            q.rest_offset,
            &q.raw_line,
            &mut spans,
        )?;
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

fn run_unsorted(opts: &SubtractOpts) -> FastPathResult<()> {
    let mut name_checker = NameConventionChecker::new(opts.no_name_check);
    let db = UnsortedDb::load(&opts.b_path, false, false, &mut name_checker)?;

    let mut a_stream = BedLineStream::open(&opts.a_path)?;
    let mut out = FastWriter::stdout();

    let mut in_header = true;
    let mut header_buf: Vec<u8> = Vec::new();
    let mut header_printed = !opts.header;

    let mut spans: Vec<(i64, i64)> = Vec::with_capacity(32);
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

        let tree_opt = if rec.chrom == last_chrom.as_slice() {
            last_tree.map(|p| unsafe { &*p })
        } else {
            last_chrom.clear();
            last_chrom.extend_from_slice(rec.chrom);
            let found = db.chrom_trees.get(&last_chrom);
            last_tree = found.map(|t| t as *const crate::iitree::IITree);
            found
        };

        spans.clear();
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
                    let s = rec.adj_start.max(b.adj_start);
                    let e = rec.adj_end.min(b.adj_end);
                    if e > s {
                        spans.push((s, e));
                    }
                }
                true
            });
        }

        emit_subtracted(
            &mut out,
            opts,
            rec.chrom,
            rec.orig_start,
            rec.orig_end,
            rec.adj_start,
            rec.adj_end,
            rec.rest_offset,
            line,
            &mut spans,
        )?;
    }

    if !header_printed && !header_buf.is_empty() {
        out.write_all(&header_buf)?;
    }

    out.flush()?;
    Ok(())
}
