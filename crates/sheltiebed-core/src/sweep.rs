//! Shared interval query engines for `intersect`, `subtract`, and `coverage`:
//! 1. `UnsortedDb`: compact flat per-chromosome `IITree` index over file B with optional
//!    single-arena raw line storage (allocated only when `-wb`/`-wo`/`-wao`/`-loj` needs B text).
//! 2. `SortedSweep`: zero-allocation O(active-window) streaming chrom-sweep matching bedtools
//!    `NewChromSweep` semantics, chromosome ordering tracker, `-g` genome order, and sort checks.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::bed::{
    is_header_line, pack_bintree_order_key, parse_bed_line, report_sort_error,
    ucsc_bin_level_and_id, NameConventionChecker, OverlapParams, Strand,
};
use crate::iitree::{IITree, IvNode};
use crate::io::{load_genome_order, BedLineStream, FastPathError, FastPathResult};

/// Compact B record stored when unsorted B is indexed in memory.
#[derive(Copy, Clone, Debug)]
pub struct LineSpan {
    pub offset: u64,
    pub len: u32,
}

/// Unsorted database B indexed into flat per-chromosome IITrees.
pub struct UnsortedDb {
    pub chrom_trees: FxHashMap<Vec<u8>, IITree>,
    /// Contiguous raw bytes of all B lines (empty unless `store_lines == true`).
    pub line_arena: Vec<u8>,
    /// Offsets into `line_arena` indexed by `IvNode.payload_idx` (empty unless `store_lines == true`).
    pub line_spans: Vec<LineSpan>,
}

impl UnsortedDb {
    /// Load file B into flat per-chromosome IITrees.
    /// `need_bin_key`: compute exact UCSC BinTree key so multi-hit output matches `BinTree::getHits`.
    pub fn load(
        b_path: &str,
        store_lines: bool,
        need_bin_key: bool,
        name_checker: &mut NameConventionChecker,
    ) -> FastPathResult<Self> {
        let mut stream = BedLineStream::open(b_path)?;
        let mut chrom_trees: FxHashMap<Vec<u8>, IITree> = FxHashMap::default();
        let mut line_arena: Vec<u8> = if store_lines {
            Vec::with_capacity(1024 * 1024)
        } else {
            Vec::new()
        };
        let mut line_spans: Vec<LineSpan> = if store_lines {
            Vec::with_capacity(65536)
        } else {
            Vec::new()
        };

        let mut in_header = true;
        let mut rec_idx: u32 = 0;

        // Cache last chrom pointer/bytes to avoid hashing on every consecutive same-chrom line.
        let mut last_chrom: Vec<u8> = Vec::new();

        while let Some(line) = stream.next_line()? {
            if line.is_empty() {
                continue;
            }
            if in_header && is_header_line(line) {
                continue;
            }
            in_header = false;
            let rec = parse_bed_line(line).ok_or(FastPathError::Fallback)?;

            // Check naming conventions matching BinTree::loadDB().
            name_checker.check(rec.chrom, b_path, line);

            let bin_key = if need_bin_key {
                match ucsc_bin_level_and_id(rec.adj_start, rec.adj_end) {
                    Some((lvl, bid)) => pack_bintree_order_key(lvl, bid, rec_idx),
                    None => {
                        return Err(FastPathError::Fallback);
                    }
                }
            } else {
                rec_idx as u64
            };

            let payload_idx = if store_lines {
                let offset = line_arena.len() as u64;
                line_arena.extend_from_slice(line);
                let idx = line_spans.len() as u32;
                line_spans.push(LineSpan {
                    offset,
                    len: line.len() as u32,
                });
                idx
            } else {
                rec_idx
            };

            let node = IvNode {
                adj_start: rec.adj_start,
                adj_end: rec.adj_end,
                max_end: rec.adj_end,
                bin_key,
                payload_idx,
                strand: rec.strand,
                zero_len: rec.zero_len,
            };

            if rec.chrom == last_chrom.as_slice() {
                if let Some(tree) = chrom_trees.get_mut(&last_chrom) {
                    tree.push(node);
                }
            } else {
                last_chrom.clear();
                last_chrom.extend_from_slice(rec.chrom);
                chrom_trees
                    .entry(last_chrom.clone())
                    .or_insert_with(|| IITree::with_capacity(4096))
                    .push(node);
            }

            rec_idx = rec_idx.checked_add(1).ok_or(FastPathError::Fallback)?;
        }

        for tree in chrom_trees.values_mut() {
            tree.index();
        }

        Ok(Self {
            chrom_trees,
            line_arena,
            line_spans,
        })
    }

    #[inline]
    pub fn get_line(&self, payload_idx: u32) -> &[u8] {
        let span = self.line_spans[payload_idx as usize];
        let start = span.offset as usize;
        &self.line_arena[start..start + span.len as usize]
    }
}

/// Compact 32-byte Copy record kept inside the L1-cache-resident active window of `SortedSweep`.
#[derive(Copy, Clone, Debug)]
pub struct SweepDbRec {
    pub adj_start: i64,
    pub adj_end: i64,
    pub chrom_sym: u32,
    pub chrom_id: i32,
    /// Slot index into `SweepLinePool` when `store_b_lines` is enabled; `u32::MAX` otherwise.
    pub line_slot: u32,
    pub strand: Strand,
    pub zero_len: bool,
}

/// Reusable slab of raw B line buffers for the small active sweep window (only used when `-wb`/`-wo`/`-wao`/`-loj`).
#[derive(Default)]
pub struct SweepLinePool {
    slots: Vec<Vec<u8>>,
    free: Vec<u32>,
}

impl SweepLinePool {
    #[inline]
    fn alloc(&mut self, bytes: &[u8]) -> u32 {
        if let Some(slot) = self.free.pop() {
            let buf = &mut self.slots[slot as usize];
            buf.clear();
            buf.extend_from_slice(bytes);
            slot
        } else {
            let slot = self.slots.len() as u32;
            self.slots.push(bytes.to_vec());
            slot
        }
    }

    #[inline]
    fn release(&mut self, slot: u32) {
        if slot != u32::MAX {
            self.free.push(slot);
        }
    }

    #[inline]
    pub fn get(&self, slot: u32) -> &[u8] {
        if slot == u32::MAX {
            b""
        } else {
            &self.slots[slot as usize]
        }
    }
}

/// Owned A record for the current streaming query position.
#[derive(Debug)]
pub struct SweepQueryRec {
    pub chrom: Vec<u8>,
    pub chrom_sym: u32,
    pub chrom_id: i32,
    pub orig_start: i64,
    pub orig_end: i64,
    pub adj_start: i64,
    pub adj_end: i64,
    pub zero_len: bool,
    pub strand: Strand,
    pub rest_offset: usize,
    pub raw_line: Vec<u8>,
}

/// Interns chromosome names into compact `u32` IDs for O(1) equality checks in the inner loop.
#[derive(Default)]
struct ChromInterner {
    map: FxHashMap<Vec<u8>, u32>,
    names: Vec<Vec<u8>>,
}

impl ChromInterner {
    fn intern(&mut self, chrom: &[u8]) -> u32 {
        if let Some(&id) = self.map.get(chrom) {
            id
        } else {
            let id = self.names.len() as u32;
            let owned = chrom.to_vec();
            self.map.insert(owned.clone(), id);
            self.names.push(owned);
            id
        }
    }

    #[inline]
    fn name(&self, id: u32) -> &[u8] {
        &self.names[id as usize]
    }
}

/// Per-file sort-order validator matching `FileRecordMgr::testInputSortOrder`.
struct FileSortValidator {
    filename: String,
    genome_filename: Option<String>,
    found_chroms: FxHashSet<u32>,
    prev_chrom: Vec<u8>,
    prev_chrom_sym: u32,
    prev_chrom_id: i32,
    prev_start: i64,
    has_prev: bool,
}

impl FileSortValidator {
    fn new(filename: &str, genome_filename: Option<&str>) -> Self {
        Self {
            filename: filename.to_string(),
            genome_filename: genome_filename.map(|s| s.to_string()),
            found_chroms: FxHashSet::default(),
            prev_chrom: Vec::new(),
            prev_chrom_sym: u32::MAX,
            prev_chrom_id: -1,
            prev_start: i64::MAX,
            has_prev: false,
        }
    }

    #[inline]
    fn validate(
        &mut self,
        chrom: &[u8],
        orig_start: i64,
        raw_line: &[u8],
        interner: &mut ChromInterner,
        genome_map: Option<&FxHashMap<Vec<u8>, u32>>,
    ) -> FastPathResult<(u32, i32, bool)> {
        if self.has_prev && chrom == self.prev_chrom.as_slice() {
            if orig_start < self.prev_start {
                return Err(report_sort_error(&self.filename, None, raw_line));
            }
            self.prev_start = orig_start;
            return Ok((self.prev_chrom_sym, self.prev_chrom_id, false));
        }

        let sym = interner.intern(chrom);
        if self.found_chroms.contains(&sym) {
            return Err(report_sort_error(&self.filename, None, raw_line));
        }
        let chrom_id = if let Some(gmap) = genome_map {
            match gmap.get(chrom) {
                Some(&id) => {
                    let id_i32 = id as i32;
                    if self.has_prev && id_i32 < self.prev_chrom_id {
                        return Err(report_sort_error(
                            &self.filename,
                            self.genome_filename.as_deref(),
                            raw_line,
                        ));
                    }
                    self.prev_chrom_id = id_i32;
                    id_i32
                }
                None => {
                    eprintln!(
                        "Error: unable to find chromosome {} in genome file {}",
                        String::from_utf8_lossy(chrom),
                        self.genome_filename.as_deref().unwrap_or("")
                    );
                    return Err(FastPathError::Fatal(1));
                }
            }
        } else {
            -1
        };
        self.found_chroms.insert(sym);
        self.prev_chrom.clear();
        self.prev_chrom.extend_from_slice(chrom);
        self.prev_chrom_sym = sym;
        self.prev_start = orig_start;
        self.has_prev = true;
        Ok((sym, chrom_id, true))
    }
}

/// Cross-file chromosome order tracker matching `NewChromSweep::testChromOrder` / `queryChromAfterDbRec`.
struct ChromOrderTracker {
    has_genome: bool,
    a_filename: String,
    b_filename: String,
    tracks: [FxHashMap<u32, usize>; 2],
    prev_chrom: [Option<u32>; 2],
    lexico_disproven: bool,
    lexico_assumed: bool,
}

impl ChromOrderTracker {
    fn new(has_genome: bool, a_filename: &str, b_filename: &str) -> Self {
        Self {
            has_genome,
            a_filename: a_filename.to_string(),
            b_filename: b_filename.to_string(),
            tracks: [FxHashMap::default(), FxHashMap::default()],
            prev_chrom: [None, None],
            lexico_disproven: false,
            lexico_assumed: false,
        }
    }

    fn test_chrom_order(
        &mut self,
        file_idx: usize,
        chrom_sym: u32,
        raw_line: &[u8],
        interner: &ChromInterner,
    ) -> FastPathResult<()> {
        if self.has_genome {
            return Ok(());
        }
        if !self.tracks[file_idx].contains_key(&chrom_sym) {
            let order = self.tracks[file_idx].len();
            self.tracks[file_idx].insert(chrom_sym, order);
        }
        if let Some(prev_sym) = self.prev_chrom[file_idx] {
            if prev_sym == chrom_sym {
                return Ok(());
            }
            self.prev_chrom[file_idx] = Some(chrom_sym);

            let other = 1 - file_idx;
            if let (Some(&curr_ord), Some(&prev_ord)) = (
                self.tracks[other].get(&chrom_sym),
                self.tracks[other].get(&prev_sym),
            ) {
                if curr_ord < prev_ord {
                    let fname = if file_idx == 0 {
                        &self.a_filename
                    } else {
                        &self.b_filename
                    };
                    eprintln!(
                        "ERROR: chromomsome sort ordering for file {} is inconsistent with other files. Record was:",
                        fname
                    );
                    eprintln!("{}", String::from_utf8_lossy(raw_line));
                    return Err(FastPathError::Fatal(1));
                }
            }

            if !self.lexico_disproven && interner.name(chrom_sym) < interner.name(prev_sym) {
                if self.lexico_assumed {
                    let fname = if file_idx == 0 {
                        &self.a_filename
                    } else {
                        &self.b_filename
                    };
                    eprintln!(
                        "ERROR: Sort order was unspecified, and file {} is not sorted lexicographically.",
                        fname
                    );
                    eprintln!("       Please rerun with the -g option for a genome file.\n       See documentation for details.");
                    return Err(FastPathError::Fatal(1));
                }
                self.lexico_disproven = true;
            }
        } else {
            self.prev_chrom[file_idx] = Some(chrom_sym);
        }
        Ok(())
    }

    fn query_chrom_after_db(
        &mut self,
        q: &SweepQueryRec,
        db: &SweepDbRec,
        interner: &ChromInterner,
    ) -> bool {
        if self.has_genome {
            return q.chrom_id > db.chrom_id;
        }
        let q_ord = self.tracks[0].get(&q.chrom_sym).copied().unwrap_or(0);
        if let Some(&db_ord) = self.tracks[0].get(&db.chrom_sym) {
            q_ord > db_ord
        } else {
            if self.lexico_disproven {
                return false;
            }
            let greater = interner.name(q.chrom_sym) > interner.name(db.chrom_sym);
            if !self.lexico_assumed && greater {
                self.lexico_assumed = true;
            }
            greater
        }
    }

    fn verify_all_db_chroms_in_query(&self, interner: &ChromInterner) -> FastPathResult<()> {
        if self.has_genome || !self.lexico_disproven {
            return Ok(());
        }
        for &chrom_sym in self.tracks[1].keys() {
            let name = interner.name(chrom_sym);
            if !name.is_empty() && !self.tracks[0].contains_key(&chrom_sym) {
                eprintln!(
                    "ERROR: Database file {} contains chromosome {}, but the query file does not.",
                    self.b_filename,
                    String::from_utf8_lossy(name)
                );
                eprintln!("       Please rerun with the -g option for a genome file.\n       See documentation for details.");
                return Err(FastPathError::Fatal(1));
            }
        }
        Ok(())
    }
}

/// Streaming two-pointer sorted chrom-sweep matching `NewChromSweep`.
pub struct SortedSweep {
    a_stream: BedLineStream,
    b_stream: BedLineStream,
    a_path: String,
    b_path: String,
    a_header: Vec<u8>,
    a_in_header: bool,
    b_in_header: bool,
    store_b_lines: bool,
    run_to_query_end: bool,
    interner: ChromInterner,
    genome_map: Option<FxHashMap<Vec<u8>, u32>>,
    a_validator: FileSortValidator,
    b_validator: FileSortValidator,
    order_tracker: ChromOrderTracker,
    name_checker: NameConventionChecker,
    curr_db: Option<SweepDbRec>,
    curr_db_line: Vec<u8>,
    cache: Vec<SweepDbRec>,
    line_pool: SweepLinePool,
    prev_query_chrom_sym: u32,
    first_query: bool,
    a_eof: bool,
    b_eof: bool,
    test_last_query: bool,
}

impl SortedSweep {
    pub fn open(
        a_path: &str,
        b_path: &str,
        genome_path: Option<&str>,
        store_b_lines: bool,
        run_to_query_end: bool,
        no_name_check: bool,
    ) -> FastPathResult<Self> {
        let genome_map = match genome_path {
            Some(gp) => Some(load_genome_order(gp)?.0),
            None => None,
        };
        let a_stream = BedLineStream::open(a_path)?;
        let b_stream = BedLineStream::open(b_path)?;

        let mut sweep = Self {
            a_stream,
            b_stream,
            a_path: a_path.to_string(),
            b_path: b_path.to_string(),
            a_header: Vec::new(),
            a_in_header: true,
            b_in_header: true,
            store_b_lines,
            run_to_query_end,
            interner: ChromInterner::default(),
            genome_map,
            a_validator: FileSortValidator::new(a_path, genome_path),
            b_validator: FileSortValidator::new(b_path, genome_path),
            order_tracker: ChromOrderTracker::new(genome_path.is_some(), a_path, b_path),
            name_checker: NameConventionChecker::new(no_name_check),
            curr_db: None,
            curr_db_line: Vec::with_capacity(256),
            cache: Vec::with_capacity(64),
            line_pool: SweepLinePool::default(),
            prev_query_chrom_sym: u32::MAX,
            first_query: true,
            a_eof: false,
            b_eof: false,
            test_last_query: false,
        };

        sweep.advance_db()?;
        if let Some(db) = sweep.curr_db {
            sweep.order_tracker.test_chrom_order(
                1,
                db.chrom_sym,
                &sweep.curr_db_line,
                &sweep.interner,
            )?;
        }
        Ok(sweep)
    }

    pub fn take_header(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.a_header)
    }

    fn advance_db(&mut self) -> FastPathResult<bool> {
        if let Some(old) = self.curr_db.take() {
            self.line_pool.release(old.line_slot);
        }
        if self.b_eof {
            return Ok(false);
        }
        while let Some(line) = self.b_stream.next_line()? {
            if line.is_empty() {
                continue;
            }
            if self.b_in_header && is_header_line(line) {
                continue;
            }
            self.b_in_header = false;
            let parsed = parse_bed_line(line).ok_or_else(|| {
                eprintln!("Error: malformed BED line in {}", self.b_path);
                FastPathError::Fatal(1)
            })?;
            let (chrom_sym, chrom_id, chrom_changed) = self.b_validator.validate(
                parsed.chrom,
                parsed.orig_start,
                line,
                &mut self.interner,
                self.genome_map.as_ref(),
            )?;
            let line_slot = if self.store_b_lines {
                self.line_pool.alloc(line)
            } else {
                u32::MAX
            };
            if chrom_changed {
                self.curr_db_line.clear();
                self.curr_db_line.extend_from_slice(line);
            }
            self.curr_db = Some(SweepDbRec {
                adj_start: parsed.adj_start,
                adj_end: parsed.adj_end,
                chrom_sym,
                chrom_id,
                line_slot,
                strand: parsed.strand,
                zero_len: parsed.zero_len,
            });
            return Ok(true);
        }
        self.b_eof = true;
        Ok(false)
    }

    fn next_query_into(&mut self, q: &mut SweepQueryRec) -> FastPathResult<bool> {
        if self.a_eof {
            return Ok(false);
        }
        while let Some(line) = self.a_stream.next_line()? {
            if line.is_empty() {
                continue;
            }
            if self.a_in_header && is_header_line(line) {
                self.a_header.extend_from_slice(line);
                self.a_header.push(b'\n');
                continue;
            }
            self.a_in_header = false;
            let parsed = parse_bed_line(line).ok_or_else(|| {
                eprintln!("Error: malformed BED line in {}", self.a_path);
                FastPathError::Fatal(1)
            })?;
            let (chrom_sym, chrom_id, chrom_changed) = self.a_validator.validate(
                parsed.chrom,
                parsed.orig_start,
                line,
                &mut self.interner,
                self.genome_map.as_ref(),
            )?;
            if chrom_changed {
                q.chrom.clear();
                q.chrom.extend_from_slice(parsed.chrom);
            }
            q.chrom_sym = chrom_sym;
            q.chrom_id = chrom_id;
            q.orig_start = parsed.orig_start;
            q.orig_end = parsed.orig_end;
            q.adj_start = parsed.adj_start;
            q.adj_end = parsed.adj_end;
            q.zero_len = parsed.zero_len;
            q.strand = parsed.strand;
            q.rest_offset = parsed.rest_offset;
            q.raw_line.clear();
            q.raw_line.extend_from_slice(line);
            return Ok(true);
        }
        self.a_eof = true;
        Ok(false)
    }

    #[inline]
    fn same_chrom(q: &SweepQueryRec, db: &SweepDbRec) -> bool {
        if q.chrom_id != -1 && db.chrom_id != -1 {
            q.chrom_id == db.chrom_id
        } else {
            q.chrom_sym == db.chrom_sym
        }
    }

    /// Stream through all query records, invoking `on_query(query, &cache, &line_pool, &hit_indices, &header)`.
    pub fn run<F>(&mut self, params: OverlapParams, mut on_query: F) -> FastPathResult<()>
    where
        F: FnMut(
            &SweepQueryRec,
            &[SweepDbRec],
            &SweepLinePool,
            &[usize],
            &mut Vec<u8>,
        ) -> FastPathResult<()>,
    {
        let mut q = SweepQueryRec {
            chrom: Vec::with_capacity(64),
            chrom_sym: u32::MAX,
            chrom_id: -1,
            orig_start: 0,
            orig_end: 0,
            adj_start: 0,
            adj_end: 0,
            zero_len: false,
            strand: Strand::Unknown,
            rest_offset: 0,
            raw_line: Vec::with_capacity(256),
        };
        let mut hit_indices: Vec<usize> = Vec::with_capacity(64);
        let mut header_to_emit = Vec::new();
        let mut header_taken = false;
        let simple_overlap = !params.same_strand
            && !params.diff_strand
            && params.frac_a == 0.0
            && params.effective_frac_b() == 0.0;
        let mut last_checked_db_sym: u32 = u32::MAX;

        while self.next_query_into(&mut q)? {
            if !header_taken {
                header_to_emit = self.take_header();
                header_taken = true;
            }
            if self.first_query {
                self.order_tracker.test_chrom_order(
                    0,
                    q.chrom_sym,
                    &q.raw_line,
                    &self.interner,
                )?;
                self.first_query = false;
            }
            if self.curr_db.is_none() && self.cache.is_empty() && !self.run_to_query_end {
                self.test_last_query = true;
                break;
            }

            hit_indices.clear();

            if !(self.curr_db.is_none() && self.cache.is_empty()) {
                if q.chrom_sym != self.prev_query_chrom_sym {
                    self.name_checker.check(&q.chrom, &self.a_path, &q.raw_line);
                    self.order_tracker.test_chrom_order(
                        0,
                        q.chrom_sym,
                        &q.raw_line,
                        &self.interner,
                    )?;
                }
                if let Some(db) = self.curr_db {
                    if db.chrom_sym != last_checked_db_sym {
                        let dname = self.interner.name(db.chrom_sym);
                        self.name_checker.check(dname, &self.b_path, &self.curr_db_line);
                        self.order_tracker.test_chrom_order(
                            1,
                            db.chrom_sym,
                            &self.curr_db_line,
                            &self.interner,
                        )?;
                        last_checked_db_sym = db.chrom_sym;
                    }
                }

                let mut db_ahead = false;
                if let Some(db) = self.curr_db {
                    if !Self::same_chrom(&q, &db) {
                        if self.order_tracker.query_chrom_after_db(&q, &db, &self.interner) {
                            let mut old_db_sym = db.chrom_sym;
                            loop {
                                if !self.advance_db()? {
                                    break;
                                }
                                let next_db = self.curr_db.unwrap();
                                if next_db.chrom_sym != old_db_sym {
                                    self.order_tracker.test_chrom_order(
                                        1,
                                        next_db.chrom_sym,
                                        &self.curr_db_line,
                                        &self.interner,
                                    )?;
                                    old_db_sym = next_db.chrom_sym;
                                    last_checked_db_sym = next_db.chrom_sym;
                                }
                                if Self::same_chrom(&q, &next_db)
                                    || !self.order_tracker.query_chrom_after_db(
                                        &q,
                                        &next_db,
                                        &self.interner,
                                    )
                                {
                                    break;
                                }
                            }
                            if self.store_b_lines {
                                for c in &self.cache {
                                    self.line_pool.release(c.line_slot);
                                }
                            }
                            self.cache.clear();
                        } else {
                            self.scan_cache(&q, params, simple_overlap, &mut hit_indices);
                            db_ahead = true;
                        }
                    }
                }

                if !db_ahead {
                    self.scan_cache(&q, params, simple_overlap, &mut hit_indices);
                    while let Some(db) = self.curr_db {
                        if Self::same_chrom(&q, &db) && db.adj_start < q.adj_end {
                            if q.adj_start >= db.adj_end {
                                // Expired before query: release slot in advance_db().
                                self.advance_db()?;
                            } else {
                                // Move ownership out of self.curr_db into cache without releasing line_slot.
                                self.curr_db = None;
                                let idx = self.cache.len();
                                self.cache.push(db);
                                if simple_overlap
                                    || params.matches(
                                        q.adj_start,
                                        q.adj_end,
                                        q.strand,
                                        db.adj_start,
                                        db.adj_end,
                                        db.strand,
                                    )
                                {
                                    hit_indices.push(idx);
                                }
                                self.advance_db()?;
                            }
                        } else {
                            break;
                        }
                    }
                }
            }

            on_query(&q, &self.cache, &self.line_pool, &hit_indices, &mut header_to_emit)?;
            self.prev_query_chrom_sym = q.chrom_sym;
        }

        if self.genome_map.is_none() {
            if self.test_last_query {
                self.order_tracker
                    .test_chrom_order(0, q.chrom_sym, &q.raw_line, &self.interner)?;
            }
            while self.next_query_into(&mut q)? {
                self.order_tracker
                    .test_chrom_order(0, q.chrom_sym, &q.raw_line, &self.interner)?;
            }
            if !self.name_checker.is_disabled() {
                while let Some(db) = self.curr_db {
                    self.order_tracker.test_chrom_order(
                        1,
                        db.chrom_sym,
                        &self.curr_db_line,
                        &self.interner,
                    )?;
                    self.advance_db()?;
                }
            }
            self.order_tracker.verify_all_db_chroms_in_query(&self.interner)?;
        }

        Ok(())
    }

    /// Compact expired entries from `self.cache` using tight Copy moves and collect hit indices.
    #[inline]
    fn scan_cache(
        &mut self,
        q: &SweepQueryRec,
        params: OverlapParams,
        simple_overlap: bool,
        hit_indices: &mut Vec<usize>,
    ) {
        let len = self.cache.len();
        if len == 0 {
            return;
        }
        let q_sym = q.chrom_sym;
        let q_cid = q.chrom_id;
        let q_s = q.adj_start;
        let q_e = q.adj_end;
        let q_str = q.strand;
        let store_lines = self.store_b_lines;

        let mut r = 0usize;
        let mut w = 0usize;
        while r < len {
            let rec = self.cache[r];
            let same_chr = if q_cid != -1 && rec.chrom_id != -1 {
                q_cid == rec.chrom_id
            } else {
                q_sym == rec.chrom_sym
            };
            if same_chr && q_s < rec.adj_end {
                if w != r {
                    self.cache[w] = rec;
                }
                if rec.adj_start >= q_e {
                    w += 1;
                    r += 1;
                    if w != r && r < len {
                        self.cache.copy_within(r..len, w);
                    }
                    w += len - r;
                    break;
                }
                if simple_overlap
                    || params.matches(q_s, q_e, q_str, rec.adj_start, rec.adj_end, rec.strand)
                {
                    hit_indices.push(w);
                }
                w += 1;
            } else if store_lines {
                self.line_pool.release(rec.line_slot);
            }
            r += 1;
        }
        self.cache.truncate(w);
    }
}
