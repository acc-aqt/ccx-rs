//! Fill-reducing ordering for the sparse Cholesky factorization: nested dissection by
//! recursive coordinate bisection.
//!
//! Unknowns with identical sparsity (the displacement DOFs of one node) are merged into
//! supervariables first. The supervariable graph is then split recursively along its
//! longest coordinate extent: of 5 candidate cuts (at 40, 45, 50, 55 and 60 % of the
//! sorted vertices) the one with the smallest separator wins. The vertices of the upper
//! half that touch the lower half form the separator, which is eliminated after both
//! halves. On 3D solid meshes
//! this gives far less fill than minimum degree (AMD). The ordering only affects fill and
//! speed, never the solution, so an occasional hash collision in the supervariable
//! detection is harmless.

use std::collections::HashMap;

/// Subgraphs with at most this many supervariables are not split further.
const LEAF_SIZE: usize = 64;

/// Candidate cut positions, as fractions of the vertices sorted along the split axis.
const CUT_FRACTIONS: [f64; 5] = [0.4, 0.45, 0.5, 0.55, 0.6];

/// Elimination order (`order[k]` = unknown eliminated k-th) of the symmetric pattern given
/// by its upper triangle in compressed columns; `positions[i]` locates unknown `i`.
pub fn nested_dissection(
    col_ptr: &[usize],
    row_idx: &[usize],
    positions: &[[f64; 3]],
) -> Vec<usize> {
    let supervariables = Supervariables::new(col_ptr, row_idx);
    let graph = supervariables.graph(col_ptr, row_idx);
    let super_positions: Vec<[f64; 3]> = supervariables
        .members
        .iter()
        .map(|members| positions[members[0]])
        .collect();
    let mut dissection = Dissection {
        graph: &graph,
        positions: &super_positions,
        side: vec![Side::Outside; graph.len()],
        order: Vec::with_capacity(graph.len()),
    };
    dissection.dissect((0..graph.len()).collect());
    dissection
        .order
        .iter()
        .flat_map(|&s| supervariables.members[s].iter().copied())
        .collect()
}

struct Supervariables {
    /// Unknowns of each supervariable, ascending; the first is its representative.
    members: Vec<Vec<usize>>,
    of: Vec<usize>,
}

impl Supervariables {
    /// Groups unknowns by (degree, order-independent hash of their adjacency incl. self).
    fn new(col_ptr: &[usize], row_idx: &[usize]) -> Self {
        let n = col_ptr.len() - 1;
        let mut hash = vec![0u64; n];
        let mut degree = vec![0usize; n];
        for col in 0..n {
            for &row in &row_idx[col_ptr[col]..col_ptr[col + 1]] {
                hash[col] = hash[col].wrapping_add(mix(row as u64));
                degree[col] += 1;
                if row != col {
                    hash[row] = hash[row].wrapping_add(mix(col as u64));
                    degree[row] += 1;
                }
            }
        }
        let mut index = HashMap::new();
        let mut members: Vec<Vec<usize>> = Vec::new();
        let of = (0..n)
            .map(|i| {
                let s = *index.entry((hash[i], degree[i])).or_insert_with(|| {
                    members.push(Vec::new());
                    members.len() - 1
                });
                members[s].push(i);
                s
            })
            .collect();
        Self { members, of }
    }

    /// Adjacency lists of the supervariable graph (no self loops).
    fn graph(&self, col_ptr: &[usize], row_idx: &[usize]) -> Vec<Vec<u32>> {
        let mut graph = vec![Vec::new(); self.members.len()];
        for (t, members) in self.members.iter().enumerate() {
            let col = members[0];
            for &row in &row_idx[col_ptr[col]..col_ptr[col + 1]] {
                let s = self.of[row];
                if s != t && self.members[s][0] == row {
                    graph[s].push(t as u32);
                    graph[t].push(s as u32);
                }
            }
        }
        graph
    }
}

/// splitmix64 finalizer: spreads small integers over 64 bits for additive hashing.
fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Outside,
    Lower,
    Upper,
}

struct Dissection<'a> {
    graph: &'a [Vec<u32>],
    positions: &'a [[f64; 3]],
    /// Scratch marks; `Outside` for every vertex between calls.
    side: Vec<Side>,
    order: Vec<usize>,
}

impl Dissection<'_> {
    fn dissect(&mut self, mut vertices: Vec<usize>) {
        if vertices.len() <= LEAF_SIZE {
            self.order.extend(vertices);
            return;
        }
        let axis = self.longest_axis(&vertices);
        let positions = self.positions;
        let coordinate = |v: usize| positions[v][axis];
        vertices.sort_unstable_by(|&a, &b| coordinate(a).total_cmp(&coordinate(b)));
        let n = vertices.len();
        // Cut before the first vertex at a candidate coordinate; keep the smallest separator.
        let mut best: Option<(usize, usize)> = None;
        for fraction in CUT_FRACTIONS {
            let value = coordinate(vertices[(fraction * n as f64) as usize]);
            let cut = vertices.partition_point(|&v| coordinate(v) < value);
            if cut == 0 || best.is_some_and(|(c, _)| c == cut) {
                continue;
            }
            let size = self.separator(&vertices[..cut], &vertices[cut..]).len();
            if best.is_none_or(|(_, s)| size < s) {
                best = Some((cut, size));
            }
        }
        // All coordinates equal along the axis: split in the middle of the sorted order.
        let cut = best.map_or(n / 2, |(cut, _)| cut);
        let upper = vertices.split_off(cut);
        let lower = vertices;
        let separator = self.separator(&lower, &upper);
        for &v in &separator {
            self.side[v] = Side::Upper;
        }
        let upper = upper
            .into_iter()
            .filter(|&v| self.side[v] != Side::Upper)
            .collect();
        for &v in &separator {
            self.side[v] = Side::Outside;
        }
        self.dissect(lower);
        self.dissect(upper);
        self.order.extend(separator);
    }

    /// The vertices of `upper` adjacent to `lower`.
    fn separator(&mut self, lower: &[usize], upper: &[usize]) -> Vec<usize> {
        for &v in lower {
            self.side[v] = Side::Lower;
        }
        let separator = upper
            .iter()
            .copied()
            .filter(|&v| {
                self.graph[v]
                    .iter()
                    .any(|&w| self.side[w as usize] == Side::Lower)
            })
            .collect();
        for &v in lower {
            self.side[v] = Side::Outside;
        }
        separator
    }

    fn longest_axis(&self, vertices: &[usize]) -> usize {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for &v in vertices {
            for axis in 0..3 {
                low[axis] = low[axis].min(self.positions[v][axis]);
                high[axis] = high[axis].max(self.positions[v][axis]);
            }
        }
        (0..3)
            .max_by(|&a, &b| (high[a] - low[a]).total_cmp(&(high[b] - low[b])))
            .unwrap()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::*;
    use crate::solver::{FaerCholesky, LinearSolver, SymmetricMatrix};
    use crate::timing::PhaseTimes;

    const DOFS: usize = 3;

    /// A structured grid of hexahedra with `nodes[axis]` nodes along each axis at unit
    /// spacing, `DOFS` unknowns per node and the nodes numbered x-fastest.
    struct Grid {
        nodes: [usize; 3],
    }

    impl Grid {
        fn node_count(&self) -> usize {
            self.nodes.iter().product()
        }

        fn size(&self) -> usize {
            DOFS * self.node_count()
        }

        fn coordinates(&self, node: usize) -> [usize; 3] {
            let [nx, ny, _] = self.nodes;
            [node % nx, node / nx % ny, node / (nx * ny)]
        }

        /// The position of every unknown: that of its node.
        fn positions(&self) -> Vec<[f64; 3]> {
            (0..self.size())
                .map(|unknown| self.coordinates(unknown / DOFS).map(|i| i as f64))
                .collect()
        }

        /// The sorted unknowns of every hexahedron.
        fn groups(&self) -> Vec<Vec<usize>> {
            let [nx, ny, nz] = self.nodes;
            let mut groups = Vec::new();
            for k in 0..nz - 1 {
                for j in 0..ny - 1 {
                    for i in 0..nx - 1 {
                        let mut group = Vec::new();
                        for corner in 0..8 {
                            let [di, dj, dk] = [corner & 1, corner >> 1 & 1, corner >> 2];
                            let node = (i + di) + nx * ((j + dj) + ny * (k + dk));
                            group.extend((0..DOFS).map(|dof| DOFS * node + dof));
                        }
                        group.sort_unstable();
                        groups.push(group);
                    }
                }
            }
            groups
        }

        fn pattern(&self) -> (Vec<usize>, Vec<usize>) {
            pattern(self.size(), &self.groups())
        }

        fn order(&self) -> Vec<usize> {
            let (col_ptr, row_idx) = self.pattern();
            nested_dissection(&col_ptr, &row_idx, &self.positions())
        }
    }

    /// The upper triangle, in compressed columns, of the pattern coupling the unknowns of
    /// each group.
    fn pattern(size: usize, groups: &[Vec<usize>]) -> (Vec<usize>, Vec<usize>) {
        let mut columns = vec![BTreeSet::new(); size];
        for group in groups {
            for &col in group {
                columns[col].extend(group.iter().copied().filter(|&row| row <= col));
            }
        }
        let mut col_ptr = vec![0];
        let mut row_idx = Vec::new();
        for column in columns {
            row_idx.extend(column);
            col_ptr.push(row_idx.len());
        }
        (col_ptr, row_idx)
    }

    /// `weight` times the dense matrix with `2 * size` on the diagonal and -1 elsewhere.
    fn positive_definite_block(size: usize, weight: f64) -> Vec<f64> {
        let mut block = vec![-weight; size * size];
        for i in 0..size {
            block[i * size + i] = 2.0 * size as f64 * weight;
        }
        block
    }

    fn assert_is_permutation(order: &[usize], size: usize) {
        let mut sorted = order.to_vec();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..size).collect::<Vec<_>>());
    }

    #[test]
    fn a_hex_grid_is_ordered_as_a_permutation() {
        let grid = Grid { nodes: [6, 5, 4] };
        assert!(grid.node_count() > LEAF_SIZE);
        assert_is_permutation(&grid.order(), grid.size());
    }

    #[test]
    fn a_single_node_is_ordered_as_a_permutation() {
        let (col_ptr, row_idx) = pattern(DOFS, &[vec![0, 1, 2]]);
        let order = nested_dissection(&col_ptr, &row_idx, &[[0.0; 3]; DOFS]);
        assert_is_permutation(&order, DOFS);
    }

    #[test]
    fn a_graph_below_the_leaf_size_is_ordered_as_a_permutation() {
        let grid = Grid { nodes: [3, 3, 3] };
        assert!(grid.node_count() < LEAF_SIZE);
        assert_is_permutation(&grid.order(), grid.size());
    }

    #[test]
    fn a_disconnected_graph_is_ordered_as_a_permutation() {
        let grid = Grid { nodes: [4, 4, 4] };
        let size = 2 * grid.size();
        let mut groups = grid.groups();
        let mut positions = grid.positions();
        for group in grid.groups() {
            groups.push(group.iter().map(|unknown| unknown + grid.size()).collect());
        }
        for [x, y, z] in grid.positions() {
            positions.push([x + 10.0, y, z]);
        }
        let (col_ptr, row_idx) = pattern(size, &groups);
        let order = nested_dissection(&col_ptr, &row_idx, &positions);
        assert_is_permutation(&order, size);
    }

    #[test]
    fn the_unknowns_of_one_node_form_one_supervariable() {
        let grid = Grid { nodes: [6, 5, 4] };
        let (col_ptr, row_idx) = grid.pattern();
        let supervariables = Supervariables::new(&col_ptr, &row_idx);
        let nodes: Vec<Vec<usize>> = (0..grid.node_count())
            .map(|node| (DOFS * node..DOFS * (node + 1)).collect())
            .collect();
        assert_eq!(supervariables.members, nodes);
    }

    #[test]
    fn the_unknowns_of_one_node_are_adjacent_in_the_order() {
        let grid = Grid { nodes: [6, 5, 4] };
        let order = grid.order();
        let mut place = vec![0; grid.size()];
        for (k, &unknown) in order.iter().enumerate() {
            place[unknown] = k;
        }
        for (node, places) in place.chunks(DOFS).enumerate() {
            assert!(
                places.windows(2).all(|pair| pair[1] == pair[0] + 1),
                "node {node} at {places:?}"
            );
        }
    }

    #[test]
    fn a_long_thin_grid_is_split_at_a_cross_section() {
        let grid = Grid { nodes: [11, 3, 3] };
        let cross_section = 9;
        let layer = |node: usize| grid.coordinates(node)[0];
        let nodes: Vec<usize> = grid
            .order()
            .chunks(DOFS)
            .map(|unknowns| unknowns[0] / DOFS)
            .collect();
        let (halves, separator) = nodes.split_at(nodes.len() - cross_section);

        let cut = layer(separator[0]);
        assert!(
            separator.iter().all(|&node| layer(node) == cut),
            "{separator:?}"
        );

        // The halves lie on either side of the layer, so they share no edge, and each is
        // eliminated as one block before it.
        let (lower, upper) = halves.split_at(cut * cross_section);
        assert!(!lower.is_empty() && !upper.is_empty(), "cut at layer {cut}");
        assert!(lower.iter().all(|&node| layer(node) < cut), "{lower:?}");
        assert!(upper.iter().all(|&node| layer(node) > cut), "{upper:?}");
    }

    #[test]
    fn the_solution_does_not_depend_on_the_positions() {
        let grid = Grid { nodes: [6, 5, 4] };
        let groups = grid.groups();
        let collapsed = vec![[0.0; 3]; grid.size()];
        let (col_ptr, row_idx) = pattern(grid.size(), &groups);
        assert_ne!(
            nested_dissection(&col_ptr, &row_idx, &grid.positions()),
            nested_dissection(&col_ptr, &row_idx, &collapsed)
        );

        let rhs: Vec<f64> = (0..grid.size()).map(|i| 1.0 + (i % 7) as f64).collect();
        let solve = |positions: Vec<[f64; 3]>| {
            let mut matrix = SymmetricMatrix::from_groups(&groups, positions);
            for (g, group) in groups.iter().enumerate() {
                matrix.add_block(
                    group,
                    &positive_definite_block(group.len(), 1.0 + (g % 3) as f64),
                );
            }
            FaerCholesky::new(1)
                .solve(matrix, &rhs, &mut PhaseTimes::default())
                .expect("positive definite")
        };
        let expected = solve(grid.positions());
        let actual = solve(collapsed);
        for (unknown, (a, e)) in actual.iter().zip(&expected).enumerate() {
            assert!((a - e).abs() < 1e-12, "unknown {unknown}: {a} vs {e}");
        }
    }
}
