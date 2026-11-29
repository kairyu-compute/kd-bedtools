//! SheltieBed Rust fast-path core (`libsheltiebed_core.a`).
//!
//! Exposed to `src/bedtools.cpp` via the C-ABI entry point `sheltiebed_try_fastpath(argc, argv)`.
//! Returns `0` on fast-path completion, `> 0` on runtime error, or `-2` (`FALLBACK_TO_UPSTREAM`)
//! to transparently hand execution to unmodified upstream `bedtools2 v2.31.1` C++.

pub mod bed;
pub mod coverage;
pub mod iitree;
pub mod intersect;
pub mod io;
pub mod merge;
pub mod sort;
pub mod subtract;
pub mod sweep;

use std::ffi::CStr;
use std::os::raw::{c_char, c_int};

use crate::io::{FastPathError, FALLBACK_TO_UPSTREAM};

fn dispatch(args: &[String]) -> i32 {
    if args.len() < 2 {
        return FALLBACK_TO_UPSTREAM;
    }

    if let Ok(val) = std::env::var("SHELTIEBED_FORCE_UPSTREAM") {
        let trimmed = val.trim();
        if !trimmed.is_empty() && trimmed != "0" && !trimmed.eq_ignore_ascii_case("false") {
            return FALLBACK_TO_UPSTREAM;
        }
    }

    let subcmd = args[1].as_str();
    let sub_args = &args[2..];

    let res = match subcmd {
        "intersect" => intersect::run(sub_args),
        "merge" => merge::run(sub_args),
        "subtract" => subtract::run(sub_args),
        "coverage" => coverage::run(sub_args),
        "sort" => sort::run(sub_args),
        _ => return FALLBACK_TO_UPSTREAM,
    };

    match res {
        Ok(()) => 0,
        Err(FastPathError::Fallback) => FALLBACK_TO_UPSTREAM,
        Err(FastPathError::Fatal(code)) => code,
    }
}

/// C-ABI entry point called by `src/bedtools.cpp` `main()` before upstream dispatch.
///
/// # Safety
/// `argv` must point to an array of `argc` valid NUL-terminated C strings.
#[no_mangle]
pub unsafe extern "C" fn sheltiebed_try_fastpath(
    argc: c_int,
    argv: *const *const c_char,
) -> c_int {
    if argc < 2 || argv.is_null() {
        return FALLBACK_TO_UPSTREAM;
    }

    let mut args = Vec::with_capacity(argc as usize);
    for i in 0..(argc as usize) {
        let ptr = *argv.add(i);
        if ptr.is_null() {
            return FALLBACK_TO_UPSTREAM;
        }
        match CStr::from_ptr(ptr).to_str() {
            Ok(s) => args.push(s.to_string()),
            Err(_) => return FALLBACK_TO_UPSTREAM,
        }
    }

    dispatch(&args)
}

#[cfg(test)]
mod tests {
    use crate::bed::{
        is_header_line, pack_bintree_order_key, parse_bed_line, ucsc_bin_level_and_id,
        OverlapParams, Strand,
    };
    use crate::iitree::{IITree, IvNode};
    use crate::io::{decompress_gzip_all, format_f32_7, format_f64_10g, parse_memory_budget};

    #[test]
    fn memory_budget_parser() {
        assert_eq!(parse_memory_budget("512M").unwrap(), 512 * 1024 * 1024);
        assert_eq!(parse_memory_budget("2G").unwrap(), 2 * 1024 * 1024 * 1024);
        assert_eq!(parse_memory_budget("64K").unwrap(), 64 * 1024);
        assert_eq!(parse_memory_budget("1048576").unwrap(), 1048576);
        assert_eq!(parse_memory_budget("128MiB").unwrap(), 128 * 1024 * 1024);
        assert!(parse_memory_budget("0").is_err());
        assert!(parse_memory_budget("abc").is_err());
    }

    #[test]
    fn header_line_detection_matches_bedtools() {
        assert!(is_header_line(b"#comment"));
        assert!(is_header_line(b"track name=foo"));
        assert!(is_header_line(b"browser position chr1:1-100"));
        assert!(is_header_line(b"chrom\tstart\tend"));
        assert!(is_header_line(b"chr\tstart\tend"));
        assert!(!is_header_line(b"chr1\t10\t20"));
        assert!(!is_header_line(b"chr\t10\t20"));
    }

    #[test]
    fn zero_len_and_bookended_overlap_semantics() {
        let a = parse_bed_line(b"chr1\t10\t20\ta1\t1\t+").unwrap();
        let b_book = parse_bed_line(b"chr1\t20\t30\tb1\t1\t+").unwrap();
        let b_zero = parse_bed_line(b"chr1\t10\t10\tbz\t1\t+").unwrap();
        let b_zero_end = parse_bed_line(b"chr1\t20\t20\tbz2\t1\t-").unwrap();
        let p = OverlapParams::default();

        // Book-ended intervals do not overlap in default mode.
        assert!(!p.matches(
            a.adj_start,
            a.adj_end,
            a.strand,
            b_book.adj_start,
            b_book.adj_end,
            b_book.strand
        ));
        // Zero-length at boundary [10,10) adjusted to [9,11) overlaps [10,20).
        assert!(p.matches(
            a.adj_start,
            a.adj_end,
            a.strand,
            b_zero.adj_start,
            b_zero.adj_end,
            b_zero.strand
        ));
        // Zero-length at end [20,20) adjusted to [19,21) overlaps [10,20).
        assert!(p.matches(
            a.adj_start,
            a.adj_end,
            a.strand,
            b_zero_end.adj_start,
            b_zero_end.adj_end,
            b_zero_end.strand
        ));

        // Same strand vs diff strand checks.
        let p_same = OverlapParams {
            same_strand: true,
            ..Default::default()
        };
        assert!(!p_same.matches(
            a.adj_start,
            a.adj_end,
            a.strand,
            b_zero_end.adj_start,
            b_zero_end.adj_end,
            b_zero_end.strand
        ));
        let p_diff = OverlapParams {
            diff_strand: true,
            ..Default::default()
        };
        assert!(p_diff.matches(
            a.adj_start,
            a.adj_end,
            a.strand,
            b_zero_end.adj_start,
            b_zero_end.adj_end,
            b_zero_end.strand
        ));
    }

    #[test]
    fn fraction_and_reciprocal_overlap() {
        let p = OverlapParams {
            frac_a: 0.5,
            have_frac_a: true,
            reciprocal: true,
            ..Default::default()
        };
        // A=[0,100), B=[50,150): overlap=50 -> 50/100=0.5, 50/100=0.5 -> true.
        assert!(p.matches(0, 100, Strand::Unknown, 50, 150, Strand::Unknown));
        // A=[0,100), B=[50,200): overlap=50 -> 50/100=0.5, 50/150=0.333 -> false with -r.
        assert!(!p.matches(0, 100, Strand::Unknown, 50, 200, Strand::Unknown));
        // With -e (either), true because A meets 0.5.
        let p_either = OverlapParams {
            frac_a: 0.5,
            frac_b: 0.5,
            have_frac_a: true,
            have_frac_b: true,
            either: true,
            ..Default::default()
        };
        assert!(p_either.matches(0, 100, Strand::Unknown, 50, 200, Strand::Unknown));
    }

    #[test]
    fn ucsc_bin_key_ordering() {
        let (l0, b0) = ucsc_bin_level_and_id(100, 200).unwrap();
        let (l1, b1) = ucsc_bin_level_and_id(100, 20_000).unwrap();
        assert_eq!(l0, 0);
        assert_eq!(l1, 1);
        assert!(pack_bintree_order_key(l0, b0, 10) < pack_bintree_order_key(l1, b1, 0));
    }

    #[test]
    fn libc_float_formatting_matches_bedtools() {
        let mut buf = [0u8; 64];
        let n = format_f32_7(1.0_f32 / 3.0_f32, &mut buf);
        assert_eq!(&buf[..n], b"0.3333333");
        let n2 = format_f64_10g(7.0 / 3.0, &mut buf);
        assert_eq!(&buf[..n2], b"2.333333333");
        let n3 = format_f64_10g(42.0, &mut buf);
        assert_eq!(&buf[..n3], b"42");
    }

    #[test]
    fn iitree_all_small_sizes_exact() {
        for n in 1..=66usize {
            let mut tree = IITree::with_capacity(n);
            let mut ivs = Vec::with_capacity(n);
            for i in 0..n {
                let s = ((i * 37) % 100) as i64;
                let e = s + ((i % 19) as i64) + 1;
                ivs.push((s, e));
                tree.push(IvNode {
                    adj_start: s,
                    adj_end: e,
                    max_end: e,
                    bin_key: i as u64,
                    payload_idx: i as u32,
                    strand: Strand::Forward,
                    zero_len: false,
                });
            }
            tree.index();
            for q in 0..20 {
                let qs = (q * 5) as i64;
                let qe = qs + 13;
                let mut got = Vec::new();
                tree.overlap_while(qs, qe, |node| {
                    got.push(node.payload_idx);
                    true
                });
                got.sort_unstable();
                let mut exp: Vec<u32> = ivs
                    .iter()
                    .enumerate()
                    .filter(|(_, &(s, e))| s < qe && e > qs)
                    .map(|(i, _)| i as u32)
                    .collect();
                exp.sort_unstable();
                assert_eq!(got, exp, "failed for n={n}, query=[{qs},{qe})");
            }
        }
    }

    #[test]
    fn multi_member_gzip_roundtrip() {
        let mut comp = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
        let p1 = b"chr1\t10\t20\n";
        let p2 = b"chr1\t30\t40\n";
        let mut b1 = vec![0u8; comp.gzip_compress_bound(p1.len())];
        let n1 = comp.gzip_compress(p1, &mut b1).unwrap();
        b1.truncate(n1);
        let mut b2 = vec![0u8; comp.gzip_compress_bound(p2.len())];
        let n2 = comp.gzip_compress(p2, &mut b2).unwrap();
        b2.truncate(n2);
        let mut combined = Vec::new();
        combined.extend_from_slice(&b1);
        combined.extend_from_slice(&b2);

        let dec = decompress_gzip_all(&combined).unwrap().unwrap();
        assert_eq!(dec, b"chr1\t10\t20\nchr1\t30\t40\n");
    }
}
