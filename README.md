# SheltieBed

SheltieBed (`0.1.0rc1`) is an MIT-licensed, Rust-accelerated derivative of `arq5x/bedtools2 v2.31.1` (pinned upstream commit `705ccfdf2c9a77d71560c8adcece0663c2f5e18e`).

## Drop-in compatibility with BEDTools v2.31.1

SheltieBed builds `bin/sheltiebed` along with a `bin/bedtools` compatibility symlink and legacy subcommand wrappers (`intersectBed`, `mergeBed`, `sortBed`, and others). All upstream `bedtools2` subcommands and flags continue to work identically.

Before dispatching to the unmodified upstream C++ subcommands in `src/bedtools.cpp`, `sheltiebed` calls `sheltiebed_try_fastpath(argc, argv)` from the compiled Rust static library (`crates/sheltiebed-core`, linked as `libsheltiebed_core.a`).

- When the subcommand, flags, and inputs match a verified plain or `.gz`/BGZF BED fast path, Rust runs it directly and exits with the result code.
- When any unsupported format (`BAM`, `CRAM`, `VCF`, `GFF`, `stdin`) or option (such as `-split`, `-hist`, `-d` per-base coverage, or multi-database `-b`) is present, `sheltiebed_try_fastpath` returns `-2` and `sheltiebed` executes unmodified upstream `bedtools2 v2.31.1` C++.
- Set `SHELTIEBED_FORCE_UPSTREAM=1` to bypass the Rust fast paths entirely and run unmodified upstream C++.

## Rust fast paths (`crates/sheltiebed-core`)

1. **`intersect`**:
   - Streaming `-sorted` chrom-sweep (with `-g` genome ordering, active-window cache compaction, chromosome order checks, and name-convention checks) and unsorted flat implicit augmented interval tree (`IITree`) with exact UCSC `BinTree` hit-order preservation.
   - Supports default clipped output, `-wa`, `-wb`, `-u`, `-v`, `-c`, `-wo`, `-wao`, `-loj`, `-f`, `-F`, `-r`, `-e`, `-s`, `-S`, `-g`, `-header`, `-nonamecheck`, plain and `.bed.gz` inputs, and zero-length / book-ended intervals.
2. **`merge`**:
   - O(1)-memory streaming merge supporting `-d` (including negative distances), `-s`, `-S +` / `-S -`, `-c`/`-o` (`count`, `distinct`, `collapse`, `sum`, `min`, `max`, `mean`, `first`, `last`), `-delim`, and `-header`.
3. **`subtract`**:
   - Streaming `-sorted` sweep and unsorted `IITree` using O(k log k) interval complement arithmetic instead of per-base bitmaps.
   - Supports default fractional removal, `-A`, `-N`, `-f`, `-F`, `-r`, `-e`, `-s`, `-S`, `-g`, and `-header`.
4. **`coverage`**:
   - Streaming `-sorted` sweep and unsorted `IITree` using O(k log k) union-length calculation (default) and O(k) overlap-length sum (`-mean`) or hit counts (`-counts`), with `snprintf("%0.7f", f32)` matching upstream formatting bit-for-bit.
5. **`sort`**:
   - Contiguous flat-buffer sort supporting default `(chrom, start)`, `-g` / `-faidx`, `-sizeA`, `-sizeD`, `-chrThenSizeA`, `-chrThenSizeD`, `-i`, and `-header`.
6. **Advisory memory budget (`--memory-budget` / `SHELTIEBED_MEMORY_BUDGET`)**:
   - Accepted on `sort` and `intersect` (for example `--memory-budget 512M` or `SHELTIEBED_MEMORY_BUDGET=512M`). In advisory mode, `sort` switches automatically to bounded external k-way merge sort when the estimated input footprint exceeds the budget. If execution falls back to upstream C++, the flag is stripped cleanly.

## Building from source

Requires a C++11 compiler (`clang++` or `g++`), GNU `make`, `zlib`, `bzip2`, `liblzma`, and a Rust toolchain (`rustc` and `cargo`).

```bash
make -j
./bin/sheltiebed --version
```

Run Rust unit tests:

```bash
cargo test --release --manifest-path crates/sheltiebed-core/Cargo.toml
```

Run differential parity verification against a stock `bedtools v2.31.1` binary:

```bash
python3 tests/ci_sheltiebed_parity.py --baseline /path/to/stock/bedtools --sheltiebed ./bin/sheltiebed
```

## License and citations

SheltieBed is licensed under the MIT License (`LICENSE`), preserving upstream `Copyright (c) 2009-2019 Aaron Quinlan`. See `THIRD_PARTY_NOTICES.md` for vendored HTSlib and Cargo crate notices.

If you use SheltieBed or BEDTools in research, please cite upstream BEDTools:

- Quinlan AR and Hall IM, 2010. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 26, 6, pp. 841-842.
