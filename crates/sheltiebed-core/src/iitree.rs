//! Flat implicit augmented interval tree (cgranges / IITree algorithm).
//!
//! Stores intervals sorted by `start` in a single contiguous `Vec`, augmented with
//! implicit binary subtree `max_end` values computed in O(N) bottom-up. Queries run
//! in O(log N + k) using a fixed-size CPU stack buffer with zero heap allocations.

use crate::bed::Strand;

/// Compact interval record stored in an IITree (24 bytes when raw lines are not needed,
/// or paired with an auxiliary line-slice array when `-wb`/`-wo`/`-wao` is active).
#[derive(Copy, Clone, Debug)]
pub struct IvNode {
    pub adj_start: i64,
    pub adj_end: i64,
    /// Implicit binary subtree maximum `adj_end`.
    pub max_end: i64,
    /// Packed `(bin_level, bin_id, orig_idx)` reproducing bedtools `BinTree::getHits` order.
    pub bin_key: u64,
    /// Original index into B record metadata/raw-line array (if stored).
    pub payload_idx: u32,
    pub strand: Strand,
    pub zero_len: bool,
}

/// Flat implicit augmented interval tree over one chromosome.
#[derive(Default)]
pub struct IITree {
    nodes: Vec<IvNode>,
    max_level: i32,
}

impl IITree {
    pub fn with_capacity(cap: usize) -> Self {
        Self {
            nodes: Vec::with_capacity(cap),
            max_level: 0,
        }
    }

    #[inline]
    pub fn push(&mut self, node: IvNode) {
        self.nodes.push(node);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    #[inline]
    pub fn nodes(&self) -> &[IvNode] {
        &self.nodes
    }

    /// Sort intervals by `(adj_start, bin_key)` and compute implicit binary tree `max_end`.
    pub fn index(&mut self) {
        let n = self.nodes.len();
        if n == 0 {
            self.max_level = -1;
            return;
        }
        self.nodes
            .sort_unstable_by(|a, b| a.adj_start.cmp(&b.adj_start).then(a.bin_key.cmp(&b.bin_key)));

        // Level 0 leaves: even indices (0, 2, 4, ...).
        let mut last_i = 0usize;
        let mut last_max = i64::MIN;
        let mut i = 0usize;
        while i < n {
            let m = self.nodes[i].adj_end;
            self.nodes[i].max_end = m;
            last_i = i;
            last_max = m;
            i += 2;
        }

        // Bottom-up levels k = 1, 2, ...
        let mut k: i32 = 1;
        while (1usize << k) <= n {
            let x = 1usize << (k - 1);
            let i0 = (x << 1) - 1;
            let step = x << 2;
            let mut idx = i0;
            while idx < n {
                let el = self.nodes[idx - x].max_end;
                let er = if idx + x < n {
                    self.nodes[idx + x].max_end
                } else {
                    last_max
                };
                let mut m = self.nodes[idx].adj_end;
                if el > m {
                    m = el;
                }
                if er > m {
                    m = er;
                }
                self.nodes[idx].max_end = m;
                idx += step;
            }
            // Update virtual right-boundary sentinel for incomplete rightmost subtree.
            if (last_i >> k) & 1 != 0 {
                last_i = last_i.saturating_sub(x);
            } else {
                last_i += x;
            }
            if last_i < n && self.nodes[last_i].max_end > last_max {
                last_max = self.nodes[last_i].max_end;
            }
            k += 1;
        }
        self.max_level = k - 1;
    }

    /// Visit every interval with `node.adj_start < q_end && node.adj_end > q_start`.
    /// Stops early if `visitor` returns `false`.
    #[inline]
    pub fn overlap_while<F>(&self, q_start: i64, q_end: i64, mut visitor: F)
    where
        F: FnMut(&IvNode) -> bool,
    {
        let n = self.nodes.len();
        if n == 0 || self.max_level < 0 {
            return;
        }

        // Fixed stack: max depth for 2^60 elements is <= 64.
        let mut stack: [(usize, i32, bool); 64] = [(0, 0, false); 64];
        let mut top = 0usize;
        let root_x = (1usize << self.max_level) - 1;
        stack[top] = (root_x, self.max_level, false);
        top += 1;

        while top > 0 {
            top -= 1;
            let (x, k, visited_left) = stack[top];
            if k <= 3 {
                // Small subtree (at most 15 nodes): linear scan in L1 cache.
                let i0 = x.saturating_sub((1usize << k) - 1);
                let i1 = (x + (1usize << k)).min(n);
                let mut i = i0;
                while i < i1 {
                    let node = unsafe { self.nodes.get_unchecked(i) };
                    if node.adj_start >= q_end {
                        break;
                    }
                    if node.adj_end > q_start {
                        if !visitor(node) {
                            return;
                        }
                    }
                    i += 1;
                }
            } else if !visited_left {
                let left = x - (1usize << (k - 1));
                // Re-push current node marked as left-visited.
                stack[top] = (x, k, true);
                top += 1;
                // Descend left only if left subtree exists and max_end > q_start.
                if left >= n || unsafe { self.nodes.get_unchecked(left).max_end } > q_start {
                    stack[top] = (left, k - 1, false);
                    top += 1;
                }
            } else if x < n {
                let node = unsafe { self.nodes.get_unchecked(x) };
                if node.adj_start < q_end {
                    if node.adj_end > q_start {
                        if !visitor(node) {
                            return;
                        }
                    }
                    let right = x + (1usize << (k - 1));
                    if right < n || (right - (1usize << (k - 1)) + 1) < n {
                        stack[top] = (right, k - 1, false);
                        top += 1;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iitree_matches_bruteforce_with_spanning_intervals() {
        let mut tree = IITree::with_capacity(200);
        let mut raw = Vec::new();
        // Add a giant spanning interval at start plus dense + sparse intervals.
        raw.push((0i64, 1_000_000i64));
        let mut state: u64 = 0x1234_5678_9abc_def0;
        for _ in 0..200 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let s = ((state >> 16) % 5000) as i64;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let len = (((state >> 16) % 400) + 1) as i64;
            raw.push((s, s + len));
        }
        for (idx, &(s, e)) in raw.iter().enumerate() {
            tree.push(IvNode {
                adj_start: s,
                adj_end: e,
                max_end: e,
                bin_key: idx as u64,
                payload_idx: idx as u32,
                strand: Strand::Forward,
                zero_len: false,
            });
        }
        tree.index();

        for q in 0..100 {
            let qs = (q * 53) as i64;
            let qe = qs + 175;
            let mut got = Vec::new();
            tree.overlap_while(qs, qe, |n| {
                got.push(n.payload_idx);
                true
            });
            got.sort_unstable();

            let mut exp: Vec<u32> = raw
                .iter()
                .enumerate()
                .filter(|(_, &(s, e))| s < qe && e > qs)
                .map(|(i, _)| i as u32)
                .collect();
            exp.sort_unstable();
            assert_eq!(got, exp, "mismatch for query [{qs}, {qe})");
        }
    }
}
