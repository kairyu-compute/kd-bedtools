#!/usr/bin/env python3
"""Differential parity verification for SheltieBed vs stock bedtools v2.31.1.

Verifies 0 byte-for-byte diffs across randomized edge-case BED3/4/5/6/12/BED+/BED.gz
datasets and optional 500k Canidae fixtures under both default Rust fast paths and
SHELTIEBED_FORCE_UPSTREAM=1.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


def run_cmd(binary: str, args: list[str], env_extra: dict[str, str] | None = None) -> tuple[int, bytes, bytes]:
    env = os.environ.copy()
    env.pop("SHELTIEBED_FORCE_UPSTREAM", None)
    env.pop("SHELTIEBED_MEMORY_BUDGET", None)
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run([binary, *args], capture_output=True, env=env)
    return proc.returncode, proc.stdout, proc.stderr


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def first_line_diff(a: bytes, b: bytes) -> str:
    la = a.splitlines()
    lb = b.splitlines()
    if len(la) != len(lb):
        return f"line count differs: baseline={len(la)} vs sheltiebed={len(lb)}"
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1} differs:\n  baseline  : {x!r}\n  sheltiebed: {y!r}"
    return f"byte diff (len {len(a)} vs {len(b)})"


def assert_exact_parity(
    label: str,
    baseline_bin: str,
    sheltie_bin: str,
    args: list[str],
    sheltie_extra_args: list[str] | None = None,
    check_force_upstream: bool = True,
) -> None:
    rc_base, out_base, err_base = run_cmd(baseline_bin, args)
    if rc_base != 0:
        raise AssertionError(
            f"[{label}] baseline failed (rc={rc_base}): {err_base.decode(errors='replace')}"
        )

    s_args = args + (sheltie_extra_args or [])
    rc_sh, out_sh, err_sh = run_cmd(sheltie_bin, s_args)
    if rc_sh != 0:
        raise AssertionError(
            f"[{label}] sheltiebed failed (rc={rc_sh}): {err_sh.decode(errors='replace')}"
        )
    if out_base != out_sh:
        raise AssertionError(
            f"[{label}] BYTE DIFF (Rust fast path):\n{first_line_diff(out_base, out_sh)}"
        )

    if check_force_upstream:
        rc_up, out_up, err_up = run_cmd(
            sheltie_bin, s_args, env_extra={"SHELTIEBED_FORCE_UPSTREAM": "1"}
        )
        if rc_up != 0:
            raise AssertionError(
                f"[{label}] SHELTIEBED_FORCE_UPSTREAM=1 failed (rc={rc_up}): {err_up.decode(errors='replace')}"
            )
        if out_base != out_up:
            raise AssertionError(
                f"[{label}] BYTE DIFF (SHELTIEBED_FORCE_UPSTREAM=1):\n{first_line_diff(out_base, out_up)}"
            )


def assert_sort_key_and_multiset_parity(
    label: str,
    baseline_bin: str,
    sheltie_bin: str,
    args: list[str],
    genome_order: list[str] | None = None,
    sheltie_extra_args: list[str] | None = None,
) -> None:
    """Verify exact multiset equality and exact sort-key monotonicity for inputs with ties.

    Note: upstream bedtools sort uses unstable C++ std::sort(sortByStart), whose tie order
    on equal (chrom, start) depends on the C++ standard library (libc++ vs libstdc++).
    SheltieBed uses deterministic stable tie-breaking, so we verify exact multiset parity
    within every (chrom, start) key bucket and exact key ordering.
    """
    rc_base, out_base, err_base = run_cmd(baseline_bin, args)
    if rc_base != 0:
        raise AssertionError(f"[{label}] baseline failed: {err_base.decode(errors='replace')}")
    s_args = args + (sheltie_extra_args or [])
    rc_sh, out_sh, err_sh = run_cmd(sheltie_bin, s_args)
    if rc_sh != 0:
        raise AssertionError(f"[{label}] sheltiebed failed: {err_sh.decode(errors='replace')}")

    lines_base = out_base.splitlines()
    lines_sh = out_sh.splitlines()
    if len(lines_base) != len(lines_sh):
        raise AssertionError(f"[{label}] line count mismatch: {len(lines_base)} vs {len(lines_sh)}")

    rank_map = {c.encode(): i for i, c in enumerate(genome_order)} if genome_order else None

    def key_fn(line: bytes) -> tuple:
        parts = line.split(b"\t")
        c = parts[0]
        s = int(parts[1])
        return (rank_map[c], s) if rank_map is not None else (c, s)

    keys_base = [key_fn(l) for l in lines_base]
    keys_sh = [key_fn(l) for l in lines_sh]
    if keys_base != keys_sh:
        raise AssertionError(f"[{label}] sort key sequence differs!")
    if Counter(lines_base) != Counter(lines_sh):
        raise AssertionError(f"[{label}] multiset of sorted lines differs!")


def make_random_bed(
    rng: random.Random,
    n: int,
    chroms: list[str],
    cols: int = 6,
    allow_zero_len: bool = True,
    allow_bookend: bool = True,
    unique_starts: bool = False,
    with_header: bool = False,
    sorted_out: bool = False,
) -> str:
    rows: list[tuple[str, int, int, str, int, str, list[str]]] = []
    used_keys: set[tuple[str, int]] = set()
    strands = ["+", "-", "."]

    # Inject explicit book-ended and spanning intervals when requested.
    if allow_bookend and not unique_starts and n >= 12:
        rows.append((chroms[0], 100, 200, "bk1", 10, "+", []))
        rows.append((chroms[0], 200, 300, "bk2", 20, "-", []))
        rows.append((chroms[0], 0, 60000, "span_huge", 99, "+", []))
    if allow_zero_len and not unique_starts and n >= 12:
        rows.append((chroms[0], 150, 150, "zl1", 5, "+", []))
        rows.append((chroms[0], 200, 200, "zl2", 15, "-", []))
        rows.append((chroms[0], 250, 250, "zl3", 25, ".", []))

    idx = len(rows)
    while len(rows) < n:
        c = rng.choice(chroms)
        s = rng.randint(5, 50000)
        if unique_starts:
            while (c, s) in used_keys:
                s += 1
            used_keys.add((c, s))
        if allow_zero_len and rng.random() < 0.06:
            e = s
        else:
            length = rng.choice([1, 2, 5, 10, 50, 200, 1500, 20000]) if rng.random() < 0.25 else rng.randint(1, 800)
            e = s + length
        name = f"f_{idx}"
        score = rng.randint(0, 1000)
        strand = rng.choice(strands)
        rows.append((c, s, e, name, score, strand, []))
        idx += 1

    if sorted_out:
        rows.sort(key=lambda r: (r[0], r[1], r[2]))

    out_lines: list[str] = []
    if with_header:
        out_lines.append("#sheltiebed synthetic header")
        out_lines.append("track name=test_track")

    for r in rows:
        c, s, e, name, score, strand, _ = r
        if cols == 3:
            out_lines.append(f"{c}\t{s}\t{e}")
        elif cols == 4:
            out_lines.append(f"{c}\t{s}\t{e}\t{name}")
        elif cols == 5:
            out_lines.append(f"{c}\t{s}\t{e}\t{name}\t{score}")
        elif cols == 6:
            out_lines.append(f"{c}\t{s}\t{e}\t{name}\t{score}\t{strand}")
        elif cols == 8:
            out_lines.append(f"{c}\t{s}\t{e}\t{name}\t{score}\t{strand}\textra1\textra2")
        elif cols == 12:
            block_len = max(1, e - s)
            out_lines.append(
                f"{c}\t{s}\t{e}\t{name}\t{score}\t{strand}\t{s}\t{e}\t0,0,0\t1\t{block_len}\t0"
            )
        else:
            raise ValueError(f"unsupported cols={cols}")

    return "\n".join(out_lines) + "\n"


def write_multi_member_gz(path: Path, text: str) -> None:
    raw = text.encode("utf-8")
    mid = len(raw) // 2
    p1 = gzip.compress(raw[:mid])
    p2 = gzip.compress(raw[mid:])
    path.write_bytes(p1 + p2)


def run_randomized_edge_suite(baseline_bin: str, sheltie_bin: str) -> int:
    rng = random.Random(20261129)
    chroms = ["chr1", "chr2", "chr3", "chr10"]
    cases = 0

    with tempfile.TemporaryDirectory(prefix="sheltiebed_parity_") as td:
        tmp = Path(td)

        # Genome file in custom non-lexicographical order.
        genome_custom = tmp / "custom.chrom.sizes"
        genome_custom.write_text("chr10\t100000\nchr2\t100000\nchr1\t100000\nchr3\t100000\n")

        # Generate rich unsorted & sorted BED6 files (with zero-len, book-ended, spanning, ties, unknown strands).
        a_uns = tmp / "a_uns.bed"
        b_uns = tmp / "b_uns.bed"
        a_uns.write_text(make_random_bed(rng, 800, chroms, cols=6, with_header=True, sorted_out=False))
        b_uns.write_text(make_random_bed(rng, 800, chroms, cols=6, with_header=True, sorted_out=False))

        a_srt = tmp / "a_srt.bed"
        b_srt = tmp / "b_srt.bed"
        a_srt.write_text(make_random_bed(rng, 800, chroms, cols=6, with_header=True, sorted_out=True))
        b_srt.write_text(make_random_bed(rng, 800, chroms, cols=6, with_header=True, sorted_out=True))

        # Gzipped inputs (single-member + multi-member concatenated gzip!).
        a_gz = tmp / "a_srt.bed.gz"
        b_gz = tmp / "b_srt.bed.gz"
        a_gz.write_bytes(gzip.compress(a_srt.read_bytes()))
        write_multi_member_gz(b_gz, b_srt.read_text())

        # Custom genome-ordered sorted files for -g testing.
        custom_order = {"chr10": 0, "chr2": 1, "chr1": 2, "chr3": 3}
        def sort_by_custom(src: Path, dst: Path) -> None:
            data = [l for l in src.read_text().splitlines() if not l.startswith("#") and not l.startswith("track")]
            data.sort(key=lambda l: (custom_order[l.split("\t")[0]], int(l.split("\t")[1])))
            dst.write_text("\n".join(data) + "\n")
        a_g = tmp / "a_g.bed"
        b_g = tmp / "b_g.bed"
        sort_by_custom(a_srt, a_g)
        sort_by_custom(b_srt, b_g)

        # 1. INTERSECT parity across all modes (unsorted + sorted + gz + -g + multi-col schemas).
        intersect_variants = [
            ("default", []),
            ("wa", ["-wa"]),
            ("wb", ["-wb"]),
            ("wa_wb", ["-wa", "-wb"]),
            ("u", ["-u"]),
            ("v", ["-v"]),
            ("c", ["-c"]),
            ("wo", ["-wo"]),
            ("wao", ["-wao"]),
            ("loj", ["-loj"]),
            ("f_0.5", ["-f", "0.5"]),
            ("F_0.5", ["-F", "0.5"]),
            ("f_0.5_r", ["-f", "0.5", "-r"]),
            ("f_0.5_F_0.8_e", ["-f", "0.5", "-F", "0.8", "-e"]),
            ("s", ["-s"]),
            ("S", ["-S"]),
            ("s_wo", ["-s", "-wo"]),
            ("S_wao", ["-S", "-wao"]),
            ("header_c", ["-header", "-c"]),
            ("header_wao", ["-header", "-wao"]),
        ]
        for name, flags in intersect_variants:
            assert_exact_parity(
                f"intersect_unsorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["intersect", "-a", str(a_uns), "-b", str(b_uns), *flags],
            )
            cases += 1
            assert_exact_parity(
                f"intersect_sorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["intersect", "-sorted", "-a", str(a_srt), "-b", str(b_srt), *flags],
            )
            cases += 1

        # Gzipped intersect (both single-member and multi-member gzip) + -g custom genome + --memory-budget.
        assert_exact_parity(
            "intersect_gz_sorted_wo",
            baseline_bin,
            sheltie_bin,
            ["intersect", "-sorted", "-a", str(a_gz), "-b", str(b_gz), "-wo"],
        )
        assert_exact_parity(
            "intersect_gz_unsorted_wao",
            baseline_bin,
            sheltie_bin,
            ["intersect", "-a", str(a_gz), "-b", str(b_gz), "-wao"],
            sheltie_extra_args=["--memory-budget", "64M"],
        )
        assert_exact_parity(
            "intersect_sorted_genome_g",
            baseline_bin,
            sheltie_bin,
            ["intersect", "-sorted", "-g", str(genome_custom), "-a", str(a_g), "-b", str(b_g), "-wao"],
        )
        cases += 3

        # Multi-column schemas (BED3, BED4, BED5, BED8/Bed6Plus, BED12) with -wao NULL formatting & -wo.
        for cols in [3, 4, 5, 8, 12]:
            fa = tmp / f"a_bed{cols}.bed"
            fb = tmp / f"b_bed{cols}.bed"
            fa.write_text(make_random_bed(rng, 250, chroms, cols=cols, sorted_out=True))
            fb.write_text(make_random_bed(rng, 250, chroms, cols=cols, sorted_out=True))
            assert_exact_parity(
                f"intersect_bed{cols}_wao",
                baseline_bin,
                sheltie_bin,
                ["intersect", "-a", str(fa), "-b", str(fb), "-wao"],
            )
            assert_exact_parity(
                f"intersect_bed{cols}_sorted_wo",
                baseline_bin,
                sheltie_bin,
                ["intersect", "-sorted", "-a", str(fa), "-b", str(fb), "-wo"],
            )
            cases += 2

        # 2. MERGE parity across -d (pos/0/neg), -s, -S +/-, -c/-o, -delim, -header, .gz.
        merge_variants = [
            ("default", []),
            ("d_10", ["-d", "10"]),
            ("d_neg1", ["-d", "-1"]),
            ("d_neg5", ["-d", "-5"]),
            ("d_neg25", ["-d", "-25"]),
            ("s", ["-s"]),
            ("s_d_5", ["-s", "-d", "5"]),
            ("s_d_neg3", ["-s", "-d", "-3"]),
            ("S_plus", ["-S", "+"]),
            ("S_minus", ["-S", "-"]),
            ("ops_all", ["-c", "4,4,4,5,5,5,5,4,4", "-o", "count,distinct,collapse,sum,min,max,mean,first,last"]),
            ("ops_delim", ["-c", "4,6", "-o", "collapse,distinct", "-delim", "|"]),
            ("ops_broadcast_op", ["-c", "4,5,6", "-o", "collapse"]),
            ("ops_broadcast_col", ["-c", "5", "-o", "count,sum,min,max,mean"]),
            ("s_ops", ["-s", "-c", "4,5,6", "-o", "count,mean,distinct"]),
            ("header", ["-header", "-c", "5", "-o", "sum"]),
        ]
        for name, flags in merge_variants:
            assert_exact_parity(
                f"merge_{name}",
                baseline_bin,
                sheltie_bin,
                ["merge", "-i", str(a_srt), *flags],
            )
            cases += 1
        assert_exact_parity(
            "merge_gz_ops",
            baseline_bin,
            sheltie_bin,
            ["merge", "-i", str(a_gz), "-s", "-c", "4,5", "-o", "distinct,sum"],
        )
        cases += 1

        # 3. SUBTRACT parity across default, -A, -N, -f, -F, -r, -e, -s, -S, -sorted, -g, .gz.
        subtract_variants = [
            ("default", []),
            ("A", ["-A"]),
            ("A_f_0.5", ["-A", "-f", "0.5"]),
            ("N_f_0.3", ["-N", "-f", "0.3"]),
            ("N_f_0.5", ["-N", "-f", "0.5"]),
            ("N_f_0.8", ["-N", "-f", "0.8"]),
            ("f_0.4", ["-f", "0.4"]),
            ("F_0.4", ["-F", "0.4"]),
            ("f_0.4_r", ["-f", "0.4", "-r"]),
            ("f_0.5_F_0.7_e", ["-f", "0.5", "-F", "0.7", "-e"]),
            ("s", ["-s"]),
            ("S", ["-S"]),
            ("s_A_f_0.5", ["-s", "-A", "-f", "0.5"]),
            ("header", ["-header"]),
        ]
        for name, flags in subtract_variants:
            assert_exact_parity(
                f"subtract_unsorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["subtract", "-a", str(a_uns), "-b", str(b_uns), *flags],
            )
            cases += 1
            assert_exact_parity(
                f"subtract_sorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["subtract", "-sorted", "-a", str(a_srt), "-b", str(b_srt), *flags],
            )
            cases += 1
        assert_exact_parity(
            "subtract_gz_sorted",
            baseline_bin,
            sheltie_bin,
            ["subtract", "-sorted", "-a", str(a_gz), "-b", str(b_gz)],
        )
        assert_exact_parity(
            "subtract_sorted_genome_g",
            baseline_bin,
            sheltie_bin,
            ["subtract", "-sorted", "-g", str(genome_custom), "-a", str(a_g), "-b", str(b_g)],
        )
        cases += 2

        # 4. COVERAGE parity across default, -counts, -mean, -s, -S, -f, -r, -sorted, -g, .gz.
        coverage_variants = [
            ("default", []),
            ("counts", ["-counts"]),
            ("mean", ["-mean"]),
            ("s", ["-s"]),
            ("S", ["-S"]),
            ("f_0.3", ["-f", "0.3"]),
            ("f_0.3_r", ["-f", "0.3", "-r"]),
            ("header_default", ["-header"]),
        ]
        for name, flags in coverage_variants:
            assert_exact_parity(
                f"coverage_unsorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["coverage", "-a", str(a_uns), "-b", str(b_uns), *flags],
            )
            cases += 1
            assert_exact_parity(
                f"coverage_sorted_{name}",
                baseline_bin,
                sheltie_bin,
                ["coverage", "-sorted", "-a", str(a_srt), "-b", str(b_srt), *flags],
            )
            cases += 1
        assert_exact_parity(
            "coverage_gz_default",
            baseline_bin,
            sheltie_bin,
            ["coverage", "-sorted", "-a", str(a_gz), "-b", str(b_gz)],
        )
        assert_exact_parity(
            "coverage_sorted_genome_g",
            baseline_bin,
            sheltie_bin,
            ["coverage", "-sorted", "-g", str(genome_custom), "-a", str(a_g), "-b", str(b_g)],
        )
        cases += 2

        # 5. SORT parity: unique-start exact byte parity + external merge sort + duplicate-start key parity.
        s_uniq = tmp / "sort_unique.bed"
        s_uniq.write_text(
            make_random_bed(
                rng, 600, chroms, cols=6, allow_zero_len=True, allow_bookend=False, unique_starts=True, with_header=True
            )
        )
        s_uniq_gz = tmp / "sort_unique.bed.gz"
        s_uniq_gz.write_bytes(gzip.compress(s_uniq.read_bytes()))

        # Distinct sizes for strict byte-for-byte size-sort tests.
        s_sizes = tmp / "sort_sizes.bed"
        size_lines = []
        for idx in range(200):
            c = chroms[idx % len(chroms)]
            st = (idx * 73) % 40000 + 10
            ln = idx + 5  # strictly unique lengths!
            size_lines.append(f"{c}\t{st}\t{st + ln}\ts_{idx}\t{idx}\t+")
        rng.shuffle(size_lines)
        s_sizes.write_text("\n".join(size_lines) + "\n")

        for name, args, extra in [
            ("sort_default_unique", ["sort", "-i", str(s_uniq)], None),
            ("sort_header_unique", ["sort", "-header", "-i", str(s_uniq)], None),
            ("sort_gz_unique", ["sort", "-i", str(s_uniq_gz)], None),
            ("sort_g_unique", ["sort", "-g", str(genome_custom), "-i", str(s_uniq)], None),
            ("sort_faidx_unique", ["sort", "-faidx", str(genome_custom), "-i", str(s_uniq)], None),
            ("sort_sizeA", ["sort", "-sizeA", "-i", str(s_sizes)], None),
            ("sort_sizeD", ["sort", "-sizeD", "-i", str(s_sizes)], None),
            ("sort_chrThenSizeA", ["sort", "-chrThenSizeA", "-i", str(s_sizes)], None),
            ("sort_chrThenSizeD", ["sort", "-chrThenSizeD", "-i", str(s_sizes)], None),
            # Advisory external merge sort (< input size -> forces multi-run external k-way merge!).
            ("sort_external_budget", ["sort", "-i", str(s_uniq)], ["--memory-budget", "256K"]),
        ]:
            assert_exact_parity(name, baseline_bin, sheltie_bin, args, sheltie_extra_args=extra)
            cases += 1

        # Verify duplicate-start sort multiset & key ordering parity + external merge determinism.
        assert_sort_key_and_multiset_parity(
            "sort_ties_default", baseline_bin, sheltie_bin, ["sort", "-i", str(a_uns)]
        )
        assert_sort_key_and_multiset_parity(
            "sort_ties_external",
            baseline_bin,
            sheltie_bin,
            ["sort", "-i", str(a_uns)],
            sheltie_extra_args=["--memory-budget", "256K"],
        )
        cases += 2

        # 6. Fallback verification (-split on BED12, coverage -hist, coverage -d).
        b12a = tmp / "a_bed12.bed"
        b12b = tmp / "b_bed12.bed"
        assert_exact_parity(
            "fallback_intersect_split",
            baseline_bin,
            sheltie_bin,
            ["intersect", "-split", "-a", str(b12a), "-b", str(b12b), "-wo"],
        )
        assert_exact_parity(
            "fallback_coverage_hist",
            baseline_bin,
            sheltie_bin,
            ["coverage", "-hist", "-a", str(b12a), "-b", str(b12b)],
        )
        cases += 2

    return cases


def run_large_fixture_suite(baseline_bin: str, sheltie_bin: str, fixture_dir: Path) -> int:
    iv_a = fixture_dir / "intervals_a.bed"
    iv_b = fixture_dir / "intervals_b.bed"
    iv_u = fixture_dir / "intervals_unsorted.bed"
    genome = fixture_dir / "genome_4c.chrom.sizes"
    bam = fixture_dir / "aligned_4c.bam"

    cases = 0
    large_exact = [
        ("500k_intersect_sorted_default", ["intersect", "-sorted", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_wa_wb", ["intersect", "-sorted", "-wa", "-wb", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_c", ["intersect", "-sorted", "-c", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_u", ["intersect", "-sorted", "-u", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_v", ["intersect", "-sorted", "-v", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_wo", ["intersect", "-sorted", "-wo", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_wao", ["intersect", "-sorted", "-wao", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_f05_r_s", ["intersect", "-sorted", "-f", "0.5", "-r", "-s", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_sorted_g", ["intersect", "-sorted", "-g", str(genome), "-c", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_unsorted_default", ["intersect", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_unsorted_wa_wb", ["intersect", "-wa", "-wb", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_unsorted_c", ["intersect", "-c", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_intersect_unsorted_wo", ["intersect", "-wo", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_merge_default", ["merge", "-i", str(iv_a)]),
        ("500k_merge_d100", ["merge", "-d", "100", "-i", str(iv_a)]),
        ("500k_merge_d_neg10", ["merge", "-d", "-10", "-i", str(iv_a)]),
        ("500k_merge_s", ["merge", "-s", "-i", str(iv_a)]),
        ("500k_merge_ops", ["merge", "-i", str(iv_a), "-c", "4,5,5,5,5,6", "-o", "count,sum,min,max,mean,distinct"]),
        ("500k_subtract_sorted", ["subtract", "-sorted", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_subtract_unsorted", ["subtract", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_subtract_sorted_A_f05", ["subtract", "-sorted", "-A", "-f", "0.5", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_subtract_sorted_N_f05", ["subtract", "-sorted", "-N", "-f", "0.5", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_coverage_sorted", ["coverage", "-sorted", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_coverage_unsorted", ["coverage", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_coverage_sorted_counts", ["coverage", "-sorted", "-counts", "-a", str(iv_a), "-b", str(iv_b)]),
        ("500k_coverage_sorted_mean", ["coverage", "-sorted", "-mean", "-a", str(iv_a), "-b", str(iv_b)]),
    ]
    for idx, (label, args) in enumerate(large_exact):
        # Verify SHELTIEBED_FORCE_UPSTREAM=1 on representative 500k cases to keep runtime snappy.
        check_up = idx in (0, 11, 13, 18, 22)
        assert_exact_parity(label, baseline_bin, sheltie_bin, args, check_force_upstream=check_up)
        cases += 1

    # 250k unsorted sort parity (default, -g, and external --memory-budget 2M).
    assert_sort_key_and_multiset_parity(
        "250k_sort_default", baseline_bin, sheltie_bin, ["sort", "-i", str(iv_u)]
    )
    assert_sort_key_and_multiset_parity(
        "250k_sort_g",
        baseline_bin,
        sheltie_bin,
        ["sort", "-g", str(genome), "-i", str(iv_u)],
        genome_order=["chr1", "chr2", "chr3", "chr4"],
    )
    assert_sort_key_and_multiset_parity(
        "250k_sort_external_2M",
        baseline_bin,
        sheltie_bin,
        ["sort", "-i", str(iv_u)],
        sheltie_extra_args=["--memory-budget", "2M"],
    )
    cases += 3

    # Verify BAM input falls back cleanly to unmodified upstream C++/htslib with 0 byte diffs.
    if bam.is_file():
        assert_exact_parity(
            "fallback_bam_intersect",
            baseline_bin,
            sheltie_bin,
            ["intersect", "-abam", str(bam), "-b", str(iv_b), "-bed", "-u"],
            check_force_upstream=False,
        )
        cases += 1

    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity test suite for SheltieBed.")
    parser.add_argument("--baseline", required=True, help="Path to stock bedtools v2.31.1 binary")
    parser.add_argument("--sheltiebed", required=True, help="Path to sheltiebed binary")
    parser.add_argument(
        "--large-fixtures",
        type=Path,
        default=None,
        help="Optional directory with 500k intervals_a.bed / intervals_b.bed / intervals_unsorted.bed",
    )
    args = parser.parse_args()

    edge_cases = run_randomized_edge_suite(args.baseline, args.sheltiebed)
    print(f"PASS: randomized edge-case parity suite ({edge_cases} cases, 0 byte-for-byte diffs)")

    if args.large_fixtures is not None:
        large_cases = run_large_fixture_suite(args.baseline, args.sheltiebed, args.large_fixtures)
        print(f"PASS: 500k fixture parity suite ({large_cases} cases, 0 diffs)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
