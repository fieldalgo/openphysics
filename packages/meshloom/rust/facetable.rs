//! The faces of a tetrahedralization by sorting: one array, no allocation per face.
//!
//! Face slot `4 t + i` of tetrahedron `t` is the face opposite its vertex `i` (the
//! vertices of `INWARD[i]` in `mesh` and `facetrec`). Each face is keyed by its sorted
//! vertex triple and packed, with its slot, into one `u128`, so that sorting the array
//! groups the slots of each face, in increasing slot order (the order in which a map
//! filled tetrahedron by tetrahedron would list them).

/// No tetrahedron (a hull face's other side).
pub const NONE: u32 = u32::MAX;

/// The sorted vertex triple of face slot `i` of `t`.
#[inline]
pub fn key_of(t: &[u32; 4], i: usize) -> [u32; 3] {
    let mut k = [t[(i + 1) % 4], t[(i + 2) % 4], t[(i + 3) % 4]];
    k.sort_unstable();
    k
}

#[inline]
fn pack(k: [u32; 3], slot: u32) -> u128 {
    (k[0] as u128) << 96 | (k[1] as u128) << 64 | (k[2] as u128) << 32 | slot as u128
}

/// The face key of a packed entry.
#[inline]
pub fn key(e: u128) -> [u32; 3] {
    [(e >> 96) as u32, (e >> 64) as u32, (e >> 32) as u32]
}

/// The slot (`4 t + i`) of a packed entry.
#[inline]
pub fn slot(e: u128) -> u32 {
    e as u32
}

/// Every face slot of `tets`, packed and sorted: the slots of one face are adjacent,
/// in increasing slot order.
pub fn sorted(tets: &[[u32; 4]]) -> Vec<u128> {
    assert!(tets.len() < (u32::MAX / 4) as usize, "too many tetrahedra for face slots");
    let mut f: Vec<u128> = Vec::with_capacity(4 * tets.len());
    for (t, v) in tets.iter().enumerate() {
        for i in 0..4 {
            f.push(pack(key_of(v, i), 4 * t as u32 + i as u32));
        }
    }
    f.sort_unstable();
    f
}

/// The runs of `sorted(..)`: the entries of one face each.
pub fn runs(sorted: &[u128]) -> impl Iterator<Item = &[u128]> {
    sorted.chunk_by(|a, b| key(*a) == key(*b))
}

/// The entries of face `k` in `sorted(..)` (empty when `k` is not a face).
pub fn find<'a>(sorted: &'a [u128], k: &[u32; 3]) -> &'a [u128] {
    let lo = sorted.partition_point(|&e| key(e) < *k);
    let hi = lo + sorted[lo..].partition_point(|&e| key(e) == *k);
    &sorted[lo..hi]
}

/// For each key of `keys`, whether it is a face in `sorted(..)`: `find(..)` non-empty, by
/// one merge of the sorted keys with the table instead of a binary search each.
pub fn faces_present(sorted: &[u128], keys: &[[u32; 3]]) -> Vec<bool> {
    let mut order: Vec<u32> = (0..keys.len() as u32).collect();
    order.sort_unstable_by_key(|&i| keys[i as usize]);
    let mut out = vec![false; keys.len()];
    let mut j = 0;
    for i in order {
        let k = keys[i as usize];
        while j < sorted.len() && key(sorted[j]) < k {
            j += 1;
        }
        out[i as usize] = j < sorted.len() && key(sorted[j]) == k;
    }
    out
}

/// Whether `sorted` is `sorted(tets)` (a table kept from before, checked in one pass
/// instead of sorting again): one entry per slot, in increasing order, each with its
/// slot's face.
pub fn is_sorted_of(sorted: &[u128], tets: &[[u32; 4]]) -> bool {
    sorted.len() == 4 * tets.len()
        && sorted.windows(2).all(|w| w[0] < w[1])
        && sorted.iter().all(|&e| {
            let s = slot(e) as usize;
            s < sorted.len() && key(e) == key_of(&tets[s / 4], s % 4)
        })
}

/// The tetrahedron across each face slot, `NONE` on the hull; `None` when a face is in
/// more than two tetrahedra.
pub fn neighbours(tets: &[[u32; 4]], sorted: &[u128]) -> Option<Vec<u32>> {
    let mut nbr = vec![NONE; 4 * tets.len()];
    for run in runs(sorted) {
        match *run {
            [_] => {}
            [a, b] => {
                nbr[slot(a) as usize] = slot(b) / 4;
                nbr[slot(b) as usize] = slot(a) / 4;
            }
            _ => return None,
        }
    }
    Some(nbr)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// faces_present agrees with find on faces, non-faces and repeated keys.
    #[test]
    fn faces_present_is_find_for_every_key() {
        let mut s = 9u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let pts: Vec<[f64; 3]> = (0..300).map(|_| [rnd(), rnd(), rnd()]).collect();
        let tets = crate::delaunay::tetrahedralize(&pts, None).unwrap().tets;
        let table = sorted(&tets);
        let mut keys: Vec<[u32; 3]> = Vec::new();
        for (k, t) in tets.iter().enumerate().step_by(3) {
            keys.push(key_of(t, k % 4));
            let mut x = [t[0], t[1], (t[2] + 1 + k as u32) % 300];
            x.sort_unstable();
            keys.push(x);
        }
        keys.extend(keys.clone().iter().rev().step_by(5));
        let got = faces_present(&table, &keys);
        for (k, &g) in keys.iter().zip(&got) {
            assert_eq!(g, !find(&table, k).is_empty(), "{k:?}");
        }
        assert!(got.iter().any(|&g| g) && got.iter().any(|&g| !g));
    }

    #[test]
    fn two_tetrahedra_share_one_face() {
        let tets = [[0, 1, 2, 3], [1, 2, 3, 4]];
        let s = sorted(&tets);
        assert_eq!(s.len(), 8);
        assert_eq!(runs(&s).count(), 7);
        let shared = find(&s, &[1, 2, 3]);
        assert_eq!(shared.iter().map(|&e| slot(e)).collect::<Vec<_>>(), vec![0, 7]);
        assert!(find(&s, &[0, 1, 4]).is_empty());
        let nbr = neighbours(&tets, &s).unwrap();
        assert_eq!(nbr[0], 1);
        assert_eq!(nbr[7], 0);
        assert_eq!(nbr.iter().filter(|&&x| x == NONE).count(), 6);
        // a third tetrahedron on the shared face
        let three = [[0, 1, 2, 3], [1, 2, 3, 4], [5, 1, 2, 3]];
        assert!(neighbours(&three, &sorted(&three)).is_none());
    }

    #[test]
    fn a_kept_table_is_recognised_only_for_its_tetrahedra() {
        let tets = [[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5]];
        let s = sorted(&tets);
        assert!(is_sorted_of(&s, &tets));
        // another vertex order of one tetrahedron moves its slots
        assert!(!is_sorted_of(&s, &[[0, 1, 2, 3], [2, 1, 3, 4], [2, 3, 4, 5]]));
        assert!(!is_sorted_of(&s, &[[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 6]]));
        assert!(!is_sorted_of(&s, &tets[..2]));
        assert!(!is_sorted_of(&s[..11], &tets));
        let mut dup = s.clone();
        dup[1] = dup[0];
        assert!(!is_sorted_of(&dup, &tets));
    }
}
