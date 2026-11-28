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
}
