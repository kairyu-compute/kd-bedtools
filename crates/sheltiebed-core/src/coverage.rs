//! Fast-path `coverage` for BED-vs-BED inputs (sorted sweep & unsorted IITree).
//!
//! Replaces bedtools's O(query_len) per-base depth array with exact O(k log k) union-length
//! calculation (default) and O(k) overlap-length sum (`-mean`) / hit counting (`-counts`),
//! using libc `snprintf("%0.7f", f32)` for 100% bit-for-bit identical output formatting.

use crate::bed::{
    is_header_line, parse_bed_line, sniff_bed_schema, BedSchema, NameConventionChecker,
    OverlapParams,
};
use crate::io::{format_f32_7, BedLineStream, FastPathError, FastPathResult, FastWriter};
use crate::sweep::{SortedSweep, UnsortedDb};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum CovMode {
    Default,
    Counts,
    Mean,
}

#[derive(Debug)]
struct CoverageOpts {
    a_path: String,
    b_path: String,
    genome_path: Option<String>,
    sorted: bool,
    mode: CovMode,
    header: bool,
    no_name_check: bool,
    params: OverlapParams,
}

fn parse_args(args: &[String]) -> FastPathResult<CoverageOpts> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut genome_path: Option<String> = None;
    let mut sorted = false;
    let mut mode: Option<CovMode> = None;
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
            "-counts" => {
                if mode.is_some() {
                    return Err(FastPathError::Fallback);
                }
                mode = Some(CovMode::Counts);
                i += 1;
            }
            "-mean" => {
                if mode.is_some() {
                    return Err(FastPathError::Fallback);
                }
                mode = Some(CovMode::Mean);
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
            // -d (per-base), -hist, -split, -abam, etc. fall back to upstream C++.
            _ => return Err(FastPathError::Fallback),
        }
    }

    let a_path = a_path.ok_or(FastPathError::Fallback)?;
    let b_path = b_path.ok_or(FastPathError::Fallback)?;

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

    Ok(CoverageOpts {
        a_path,
        b_path,
        genome_path,
        sorted,
        mode: mode.unwrap_or(CovMode::Default),
        header,
        no_name_check,
        params,
    })
}

/// Compute union length of clamped intervals `(s, e)` with `s < e` in O(k log k).
#[inline]
fn union_covered_len(spans: &mut [(i64, i64)]) -> i64 {
    if spans.is_empty() {
        return 0;
    }
    if spans.len() == 1 {
        return spans[0].1 - spans[0].0;
    }
    spans.sort_unstable_by_key(|&(s, _)| s);
    let mut total = 0i64;
    let mut cur_s = spans[0].0;
    let mut cur_e = spans[0].1;
    for &(s, e) in &spans[1..] {
        if s <= cur_e {
            if e > cur_e {
                cur_e = e;
            }
        } else {
            total += cur_e - cur_s;
            cur_s = s;
            cur_e = e;
        }
    }
    total += cur_e - cur_s;
    total
}

#[inline]
fn write_cov_default(
    out: &mut FastWriter,
    raw_line: &[u8],
    hit_count: usize,
    bases_covered: i64,
    query_len: i64,
    fbuf: &mut [u8; 64],
) -> std::io::Result<()> {
    let frac: f32 = (bases_covered as f32) / (query_len as f32);
    let fn_len = format_f32_7(frac, fbuf);
    out.write_all(raw_line)?;
    out.write_byte(b'\t')?;
    out.write_usize(hit_count)?;
    out.write_byte(b'\t')?;
    out.write_i64(bases_covered)?;
    out.write_byte(b'\t')?;
    out.write_i64(query_len)?;
    out.write_byte(b'\t')?;
    out.write_all(&fbuf[..fn_len])?;
    out.write_byte(b'\n')
}

#[inline]
fn write_cov_mean(
    out: &mut FastWriter,
    raw_line: &[u8],
    depth_sum: i64,
    query_len: i64,
    fbuf: &mut [u8; 64],
) -> std::io::Result<()> {
    let mean: f32 = (depth_sum as f32) / (query_len as f32);
    let fn_len = format_f32_7(mean, fbuf);
    out.write_all(raw_line)?;
    out.write_byte(b'\t')?;
    out.write_all(&fbuf[..fn_len])?;
    out.write_byte(b'\n')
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

fn run_sorted(opts: &CoverageOpts) -> FastPathResult<()> {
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
    let mut spans: Vec<(i64, i64)> = Vec::with_capacity(64);
    let mut fbuf = [0u8; 64];

    sweep.run(opts.params, |q, cache, _line_pool, hit_indices, a_header| {
        if !header_printed {
            if !a_header.is_empty() {
                out.write_all(a_header)?;
            }
            header_printed = true;
        }

        let query_len = q.adj_end - q.adj_start;
        match opts.mode {
            CovMode::Counts => {
                out.write_all(&q.raw_line)?;
                out.write_byte(b'\t')?;
                out.write_usize(hit_indices.len())?;
                out.write_byte(b'\n')?;
            }
            CovMode::Mean => {
                let mut sum = 0i64;
                for &idx in hit_indices {
                    let b = &cache[idx];
                    let s = q.adj_start.max(b.adj_start);
                    let e = q.adj_end.min(b.adj_end);
                    if e > s {
                        sum += e - s;
                    }
                }
                write_cov_mean(&mut out, &q.raw_line, sum, query_len, &mut fbuf)?;
            }
            CovMode::Default => {
                spans.clear();
                for &idx in hit_indices {
                    let b = &cache[idx];
                    let s = q.adj_start.max(b.adj_start);
                    let e = q.adj_end.min(b.adj_end);
                    if e > s {
                        spans.push((s, e));
                    }
                }
                let covered = union_covered_len(&mut spans);
                write_cov_default(
                    &mut out,
                    &q.raw_line,
                    hit_indices.len(),
                    covered,
                    query_len,
                    &mut fbuf,
                )?;
            }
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

fn run_unsorted(opts: &CoverageOpts) -> FastPathResult<()> {
    let mut name_checker = NameConventionChecker::new(opts.no_name_check);
    let db = UnsortedDb::load(&opts.b_path, false, false, &mut name_checker)?;

    let mut a_stream = BedLineStream::open(&opts.a_path)?;
    let mut out = FastWriter::stdout();

    let mut in_header = true;
    let mut header_buf: Vec<u8> = Vec::new();
    let mut header_printed = !opts.header;

    let mut spans: Vec<(i64, i64)> = Vec::with_capacity(64);
    let mut fbuf = [0u8; 64];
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

        let query_len = rec.adj_end - rec.adj_start;
        match opts.mode {
            CovMode::Counts => {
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
            }
            CovMode::Mean => {
                let mut sum = 0i64;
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
                                sum += e - s;
                            }
                        }
                        true
                    });
                }
                write_cov_mean(&mut out, line, sum, query_len, &mut fbuf)?;
            }
            CovMode::Default => {
                spans.clear();
                let mut hit_count = 0usize;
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
                            hit_count += 1;
                            let s = rec.adj_start.max(b.adj_start);
                            let e = rec.adj_end.min(b.adj_end);
                            if e > s {
                                spans.push((s, e));
                            }
                        }
                        true
                    });
                }
                let covered = union_covered_len(&mut spans);
                write_cov_default(&mut out, line, hit_count, covered, query_len, &mut fbuf)?;
            }
        }
    }

    if !header_printed && !header_buf.is_empty() {
        out.write_all(&header_buf)?;
    }

    out.flush()?;
    Ok(())
}
