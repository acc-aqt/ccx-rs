//! The master triangle whose centre of gravity is closest to a point, found as ccx finds it
//! (near3d.f, on centres sorted along each axis by dsort.f).
//!
//! On a regular mesh several centres are equally close to a slave node that lies on an edge or
//! on a node of the master surface, and which of them ccx takes decides which master face the
//! contact element is made with. ccx takes the one its search comes by first, so the search
//! is ported step by step, with the sort that orders centres of the same coordinate.

/// ccx dsort.f with `kflag = 2`: sorts `keys` in ascending order and carries `items` along
/// (Singleton's quicksort; not stable). Both slices are 1-based: their entry 0 is not touched.
fn dsort(keys: &mut [f64], items: &mut [usize]) {
    let count = keys.len() - 1;
    if count < 1 {
        return;
    }
    let (mut lower, mut upper) = ([0usize; 32], [0usize; 32]);
    let mut depth = 1;
    let (mut i, mut j) = (1usize, count);
    if i == j {
        return;
    }
    // Where in a segment the pivot is taken; ccx sets it once.
    let ratio = 0.375_f64 + 3.90625e-2;
    // The segment i..=j is split (ccx's label 120) or, once it is down to one entry, the
    // next one is taken from the stack (label 150).
    let mut split = true;
    loop {
        if split {
            let mut k = i;
            let middle = i + ((j - i) as f64 * ratio) as usize;
            let mut pivot = keys[middle];
            let mut pivot_item = items[middle];
            if keys[i] > pivot {
                keys[middle] = keys[i];
                keys[i] = pivot;
                pivot = keys[middle];
                items[middle] = items[i];
                items[i] = pivot_item;
                pivot_item = items[middle];
            }
            let mut l = j;
            if keys[j] < pivot {
                keys[middle] = keys[j];
                keys[j] = pivot;
                pivot = keys[middle];
                items[middle] = items[j];
                items[j] = pivot_item;
                pivot_item = items[middle];
                if keys[i] > pivot {
                    keys[middle] = keys[i];
                    keys[i] = pivot;
                    pivot = keys[middle];
                    items[middle] = items[i];
                    items[i] = pivot_item;
                }
            }
            loop {
                l -= 1;
                while keys[l] > pivot {
                    l -= 1;
                }
                k += 1;
                while keys[k] < pivot {
                    k += 1;
                }
                if k > l {
                    break;
                }
                keys.swap(l, k);
                items.swap(l, k);
            }
            // The longer part waits on the stack.
            if l - i > j - k {
                lower[depth] = i;
                upper[depth] = l;
                i = k;
            } else {
                lower[depth] = k;
                upper[depth] = j;
                j = l;
            }
            depth += 1;
        } else {
            depth -= 1;
            if depth == 0 {
                return;
            }
            i = lower[depth];
            j = upper[depth];
        }
        // ccx's label 160: a segment of one entry is done.
        split = j > i;
    }
}

/// ccx ident.f: the number of entries of the ascending `sorted` (1-based) that are not above
/// `value`.
fn ident(sorted: &[f64], value: f64) -> usize {
    let count = sorted.len() - 1;
    let mut id = 0;
    if count == 0 {
        return id;
    }
    let mut above = count + 1;
    loop {
        let middle = (above + id) / 2;
        if value >= sorted[middle] {
            id = middle;
        } else {
            above = middle;
        }
        if above - id == 1 {
            return id;
        }
    }
}

/// The points along one axis: their coordinates in ascending order, and which point each is.
struct Axis {
    sorted: Vec<f64>,
    order: Vec<usize>,
}

impl Axis {
    fn new(points: &[[f64; 3]], axis: usize) -> Self {
        let mut sorted: Vec<f64> = std::iter::once(0.0)
            .chain(points.iter().map(|point| point[axis]))
            .collect();
        let mut order: Vec<usize> = (0..=points.len()).collect();
        dsort(&mut sorted, &mut order);
        Axis { sorted, order }
    }
}

/// A set of points to look for the nearest one in.
pub(crate) struct Nearest {
    points: Vec<[f64; 3]>,
    axes: [Axis; 3],
}

/// ccx's stand-in for the distance to a side of the box that lies beyond the last point.
const BEYOND: f64 = 1e30;

impl Nearest {
    pub fn new(points: Vec<[f64; 3]>) -> Self {
        let axes = std::array::from_fn(|axis| Axis::new(&points, axis));
        Nearest { points, axes }
    }

    pub fn points(&self) -> &[[f64; 3]] {
        &self.points
    }

    /// The index of the point closest to `target` (ccx near3d.f with one neighbour): the
    /// search starts at the first point and looks, one point further each round, at the next
    /// points below and above `target` along x, y and z, until no point outside the box they
    /// span can be closer. Of points that are equally close it keeps the one it came by
    /// first, and of those of one round the one ccx's sort puts first.
    pub fn nearest(&self, target: [f64; 3]) -> usize {
        let count = self.points.len();
        let distance = |point: usize, along: usize| -> (f64, f64) {
            let apart: [f64; 3] = std::array::from_fn(|i| self.points[point - 1][i] - target[i]);
            let squared = apart[0] * apart[0] + apart[1] * apart[1] + apart[2] * apart[2];
            (squared, apart[along])
        };
        let below: [usize; 3] =
            std::array::from_fn(|axis| ident(&self.axes[axis].sorted, target[axis]));
        let (mut nearest, mut smallest) = (1, distance(1, 0).0);
        // How far the box reaches from the target: per axis below and above it.
        let mut reach = [[0.0_f64; 2]; 3];
        let mut round = 1;
        loop {
            let mut keys = vec![0.0, smallest];
            let mut items = vec![0, nearest];
            for axis in 0..3 {
                for (side, reach) in reach[axis].iter_mut().enumerate() {
                    let id = if side == 0 {
                        (below[axis] + 1).checked_sub(round)
                    } else {
                        Some(below[axis] + round)
                    };
                    match id {
                        Some(id) if (1..=count).contains(&id) => {
                            let point = self.axes[axis].order[id];
                            let (squared, along) = distance(point, axis);
                            *reach = along;
                            if squared < smallest {
                                keys.push(squared);
                                items.push(point);
                            }
                        }
                        Some(id) if id == 0 || id == count + 1 => *reach = BEYOND,
                        _ => {}
                    }
                }
            }
            let corner = |x: usize, y: usize, z: usize| {
                reach[0][x] * reach[0][x] + reach[1][y] * reach[1][y] + reach[2][z] * reach[2][z]
            };
            let mut closest_corner = f64::INFINITY;
            for x in 0..2 {
                for y in 0..2 {
                    for z in 0..2 {
                        closest_corner = closest_corner.min(corner(x, y, z));
                    }
                }
            }
            if keys.len() > 2 {
                dsort(&mut keys, &mut items);
                smallest = keys[1];
                nearest = items[1];
            }
            if closest_corner >= smallest {
                return nearest - 1;
            }
            round += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sorted(keys: &[f64]) -> (Vec<f64>, Vec<usize>) {
        let mut keys: Vec<f64> = std::iter::once(0.0).chain(keys.iter().copied()).collect();
        let mut items: Vec<usize> = (0..keys.len()).collect();
        dsort(&mut keys, &mut items);
        (keys[1..].to_vec(), items[1..].to_vec())
    }

    #[test]
    fn dsort_sorts_keys_in_ascending_order_and_carries_the_items_along() {
        // A pseudo-random sequence with repeated keys.
        let keys: Vec<f64> = (0..200).map(|i| ((i * 37 + 11) % 23) as f64).collect();

        let (ordered, items) = sorted(&keys);

        assert!(ordered.windows(2).all(|pair| pair[0] <= pair[1]));
        let mut seen = items.clone();
        seen.sort_unstable();
        assert_eq!(seen, (1..=200).collect::<Vec<_>>());
        for (key, item) in ordered.iter().zip(&items) {
            assert_eq!(*key, keys[item - 1]);
        }
    }

    /// The order dsort.f leaves equal keys in is not that of their input: worked through the
    /// routine by hand.
    #[test]
    fn dsort_orders_equal_keys_as_ccx_does() {
        assert_eq!(sorted(&[1.0, 1.0, 1.0]).1, [1, 2, 3]);
        assert_eq!(sorted(&[2.0, 1.0, 1.0]).1, [3, 2, 1]);
        assert_eq!(sorted(&[1.0, 1.0, 1.0, 1.0]).1, [1, 3, 2, 4]);
    }

    /// The search starts with the first point as the nearest and replaces it only by a
    /// closer one.
    #[test]
    fn the_first_point_stays_the_nearest_among_equally_close_ones() {
        let square = vec![
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
        ];
        assert_eq!(Nearest::new(square).nearest([0.0; 3]), 0);
    }

    #[test]
    fn ident_counts_the_entries_not_above_a_value() {
        let sorted = [0.0, 1.0, 2.0, 2.0, 5.0];
        for (value, expected) in [(0.5, 0), (1.0, 1), (2.0, 3), (3.0, 3), (9.0, 4)] {
            assert_eq!(ident(&sorted, value), expected, "{value}");
        }
    }

    #[test]
    fn the_nearest_point_is_the_closest_one() {
        // A 7 x 5 x 3 grid of points, stretched and sheared so that no two are equally close.
        let mut points = Vec::new();
        for i in 0..7 {
            for j in 0..5 {
                for k in 0..3 {
                    let (x, y, z) = (i as f64, j as f64, k as f64);
                    points.push([x + 0.13 * y, 1.7 * y - 0.21 * z, 0.9 * z + 0.07 * x]);
                }
            }
        }
        let search = Nearest::new(points.clone());
        for target in [
            [0.3, 0.2, 0.1],
            [5.6, 7.9, 1.4],
            [-3.0, 2.0, 9.0],
            [3.3, 3.1, 0.6],
            [8.0, -2.0, -1.0],
        ] {
            let squared =
                |point: &[f64; 3]| -> f64 { (0..3).map(|i| (point[i] - target[i]).powi(2)).sum() };
            let closest = (0..points.len())
                .min_by(|&a, &b| squared(&points[a]).total_cmp(&squared(&points[b])))
                .unwrap();
            assert_eq!(search.nearest(target), closest, "{target:?}");
        }
    }
}
