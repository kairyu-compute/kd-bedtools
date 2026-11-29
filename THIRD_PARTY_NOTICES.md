# Third-Party Notices

SheltieBed (`0.1.0rc1`) is an MIT-licensed derivative of `arq5x/bedtools2 v2.31.1` (pinned upstream commit `705ccfdf2c9a77d71560c8adcece0663c2f5e18e`).

## Upstream BEDTools

- **Project**: BEDTools (`https://github.com/arq5x/bedtools2`)
- **Version**: `v2.31.1` (`705ccfdf2c9a77d71560c8adcece0663c2f5e18e`)
- **License**: MIT License
- **Copyright**: `Copyright (c) 2009-2019 Aaron Quinlan` (see `LICENSE`)
- **Note**: BEDTools v2.29+ is distributed under the MIT License (`LICENSE`). Some unmodified upstream C++ files retain historical 2009-2011 GPL header comments from prior to the upstream MIT relicensing.

## Vendored HTSlib (from upstream BEDTools)

- **Location**: `src/utils/htslib`
- **License**: MIT/Expat License (`src/utils/htslib/LICENSE`), with `src/utils/htslib/cram/` under the Modified 3-Clause BSD License.
- **Copyright**: `Copyright (C) 2012-2018 Genome Research Ltd.`

## Rust Cargo Dependencies (`crates/sheltiebed-core`)

All `9` resolved external Cargo crates in `crates/sheltiebed-core/Cargo.lock` are strictly permissive (`0` GPL, AGPL, LGPL, or MPL crates):

| Crate | Version | License | Purpose |
| :--- | :--- | :--- | :--- |
| `cc` | `1.12.0` | MIT OR Apache-2.0 | Build-time C compiler driver for `libdeflate-sys` |
| `find-msvc-tools` | `0.1.16` | MIT OR Apache-2.0 | Build-time toolchain helper (`cc` transitive) |
| `itoa` | `1.0.19` | MIT OR Apache-2.0 | Fast integer-to-ASCII formatting |
| `libc` | `0.2.191` | MIT OR Apache-2.0 | C ABI types and `snprintf` float formatting |
| `libdeflate-sys` | `1.26.1` | Apache-2.0 (vendored `libdeflate`: MIT) | Native multi-member gzip and BGZF decompression |
| `libdeflater` | `1.26.1` | Apache-2.0 | Safe Rust wrapper for `libdeflate` |
| `memchr` | `2.8.3` | Unlicense OR MIT | SIMD-accelerated delimiter and newline scanning |
| `rustc-hash` | `2.1.3` | Apache-2.0 OR MIT | Fast `FxHashMap` / `FxHashSet` for chromosome interning |
| `shlex` | `2.0.1` | MIT OR Apache-2.0 | Build-time argument quoting (`cc` transitive) |
