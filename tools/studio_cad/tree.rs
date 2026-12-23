//! The listing's `tree` (cad_document_v16.md section 4.2.1): the products of a STEP assembly and every occurrence of
//! one, with the placement the file composes from the root to it, in version 13's form.

use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// A column-major 4×4 transform (columns 0 to 2 the images of x, y and z, column 3 the translation), millimetres.
pub type M4 = [[f64; 4]; 4];

pub const IDENTITY: M4 = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];

/// How close an entry of the rotation must be to 0 or ±1 for the rotation to be written exactly (a quarter turn, or
/// the identity, which is then omitted).
const EXACT: f64 = 1e-12;

/// `a · b`: the transform that applies `b`, then `a` (a parent's placement, then its child's within it).
fn compose(a: &M4, b: &M4) -> M4 {
    let mut out = [[0.0; 4]; 4];
    for (col, out_col) in out.iter_mut().enumerate() {
        for (row, cell) in out_col.iter_mut().enumerate() {
            *cell = (0..4).map(|k| a[k][row] * b[col][k]).sum();
        }
    }
    out
}

/// A number to 1e-12, as the listing gives `determinant` and `scale`.
fn to_12(x: f64) -> f64 {
    (x * 1e12).round() / 1e12
}

fn determinant(m: &M4) -> f64 {
    let c = |i: usize, j: usize| m[j][i];
    c(0, 0) * (c(1, 1) * c(2, 2) - c(1, 2) * c(2, 1)) - c(0, 1) * (c(1, 0) * c(2, 2) - c(1, 2) * c(2, 0))
        + c(0, 2) * (c(1, 0) * c(2, 1) - c(1, 1) * c(2, 0))
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The rotation of `m` as version 13 writes it, `{"axis", "angle"}` (a unit axis, the angle in degrees in
/// (0, 180]), or `None` for the identity. A rotation whose entries are all within [`EXACT`] of 0 or ±1 is taken as
/// exact: the identity is omitted and a quarter or half turn about x, y or z has an axis of 0 and ±1 and the angle 90
/// or 180. Otherwise the angle is atan2(s, c), with c = (trace − 1) / 2 and s half the length of the axial vector of
/// R − Rᵀ, which is well conditioned everywhere, and the axis is that vector made unit. Near half a turn, where it
/// vanishes, the axis is the longest column of (R + Rᵀ) / 2 − c I, which is (1 − c) a aᵀ, turned toward that vector.
/// At exactly half a turn the axis's first nonzero entry is positive (an axis and its opposite are then the same
/// rotation; version 13's readers require it).
fn rotation(m: &M4) -> Option<Value> {
    let mut r = [[0.0; 3]; 3]; // r[col][row]
    for (col, out) in r.iter_mut().enumerate() {
        out.copy_from_slice(&m[col][..3]);
    }
    let exact = r.iter().flatten().all(|&x| x.abs() <= EXACT || (x.abs() - 1.).abs() <= EXACT);
    if exact {
        for x in r.iter_mut().flatten() {
            *x = if x.abs() <= EXACT { 0. } else { x.signum() };
        }
        if (0..3).all(|i| (0..3).all(|j| r[i][j] == if i == j { 1. } else { 0. })) {
            return None;
        }
    } else if (0..3).all(|i| (0..3).all(|j| (r[i][j] - if i == j { 1. } else { 0. }).abs() <= EXACT)) {
        return None;
    }
    let vee = [r[1][2] - r[2][1], r[2][0] - r[0][2], r[0][1] - r[1][0]];
    let s = norm(vee) / 2.;
    let c = (r[0][0] + r[1][1] + r[2][2] - 1.) / 2.;
    // no turn above 1e-12 rad (a rotation within the kernel's tolerance of the identity, its deviation symmetric)
    if c > 0. && s <= EXACT {
        return None;
    }
    let mut axis = if c > 0. || s >= 1e-6 {
        let n = norm(vee);
        [vee[0] / n, vee[1] / n, vee[2] / n]
    } else {
        // near half a turn: the symmetric part less c I is (1 − c) a aᵀ, its longest column a multiple of the axis
        let sym = |i: usize, j: usize| (r[i][j] + r[j][i]) / 2. - if i == j { c } else { 0. };
        let cols: Vec<[f64; 3]> = (0..3).map(|k| [sym(k, 0), sym(k, 1), sym(k, 2)]).collect();
        let longest = cols.iter().copied().max_by(|a, b| norm(*a).total_cmp(&norm(*b))).expect("three columns");
        let n = norm(longest);
        let mut a = [longest[0] / n, longest[1] / n, longest[2] / n];
        if a[0] * vee[0] + a[1] * vee[1] + a[2] * vee[2] < 0. {
            a = [-a[0], -a[1], -a[2]];
        }
        a
    };
    let mut angle = s.atan2(c).to_degrees();
    if exact {
        // an axis along x, y or z and a quarter or half turn, written exactly
        if let Some(k) = (0..3).find(|&k| (axis[k].abs() - 1.).abs() <= 1e-9) {
            for (i, x) in axis.iter_mut().enumerate() {
                *x = if i == k { x.signum() } else { 0. };
            }
            for whole in [90., 180.] {
                if (angle - whole).abs() <= 1e-9 {
                    angle = whole;
                }
            }
        }
    }
    // a negative zero is written as 0 (adding 0 turns -0.0 into 0.0); at half a turn, where an axis and its opposite
    // are one rotation, the first nonzero entry is positive, as version 13's readers require
    let mut axis = axis.map(|x| x + 0.);
    if angle == 180. && axis.iter().find(|&&x| x != 0.).is_some_and(|&x| x < 0.) {
        axis = axis.map(|x| -x + 0.);
    }
    Some(json!({"axis": axis, "angle": angle}))
}

/// The determinant of `m` and the lengths of its three columns, each to 1e-12: the listing's `determinant` and `scale`,
/// and the params of an unplaced import's `placement` refusal, so the two give the same numbers.
pub fn shape(m: &M4) -> (f64, Vec<f64>) {
    (to_12(determinant(m)), (0..3).map(|k| to_12(norm([m[k][0], m[k][1], m[k][2]]))).collect())
}

/// How far a rigid placement's rotation may be from orthonormal (each entry of RᵀR − I) and its determinant from 1: the
/// kernel's own test of a rigid motion (`placement::Rigid::of_matrix`), so the listing and the import agree.
const ORTHONORMAL: f64 = 1e-9;

/// Whether `m` is a rigid motion: its rotation orthonormal and of determinant 1, within [`ORTHONORMAL`].
pub fn rigid(m: &M4) -> bool {
    let dot = |a: usize, b: usize| (0..3).map(|k| m[a][k] * m[b][k]).sum::<f64>();
    (0..3).all(|a| (0..3).all(|b| (dot(a, b) - if a == b { 1. } else { 0. }).abs() <= ORTHONORMAL))
        && (determinant(m) - 1.).abs() <= ORTHONORMAL
}

/// The inverse of rigid motion `m`: the transposed rotation, and its translation turned back.
pub fn inverse(m: &M4) -> M4 {
    let mut out = IDENTITY;
    for col in 0..3 {
        for row in 0..3 {
            out[col][row] = m[row][col];
        }
    }
    for row in 0..3 {
        out[3][row] = -(0..3).map(|k| out[k][row] * m[3][k]).sum::<f64>();
    }
    out
}

/// The transform the reader's product tree composes from its root to the node holding body `index` of `imp`; the
/// identity for a body no node holds (a solid outside every product).
pub fn body_transform(imp: &kernel::StepImport, index: usize) -> M4 {
    fn find(nodes: &[kernel::StepNode], parent: &M4, index: usize) -> Option<M4> {
        nodes.iter().find_map(|node| {
            let placed = compose(parent, &node.transform);
            if node.bodies.contains(&index) { Some(placed) } else { find(&node.children, &placed, index) }
        })
    }
    if imp.bodies.get(index).is_some_and(|b| b.path.is_empty()) {
        return IDENTITY;
    }
    find(&imp.tree, &IDENTITY, index).unwrap_or(IDENTITY)
}

/// The placement `m` composes, as version 13's `{"translation", "rotation"}` in mm: `translation` omitted when its
/// three numbers are 0, `rotation` omitted for the identity; `{}` for the identity; `null` for a transform that is not
/// rigid (it mirrors or scales: version 13 has no such placement, and `determinant` and `scale` say which).
fn placement(m: &M4) -> Value {
    if !rigid(m) {
        return Value::Null;
    }
    let mut out = serde_json::Map::new();
    let t = [m[3][0] + 0., m[3][1] + 0., m[3][2] + 0.];
    if t.iter().any(|&x| x != 0.) {
        out.insert("translation".into(), json!(t));
    }
    if let Some(r) = rotation(m) {
        out.insert("rotation".into(), r);
    }
    Value::Object(out)
}

/// The listing's `tree` of `imp` (read from `text`): `null` for a file without `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, else
/// `{"products", "occurrences"}`. A node of the product tree that holds solids is an occurrence, with the path of
/// child positions `solids` gives it (`step::placements`) and the placement composed from the root to it; nodes that
/// hold none are kept only through the placements they compose. A node's product is its own solids' items, in reader
/// order: two nodes are one product when their items are the same. A solid outside every product is in no occurrence.
pub fn tree(imp: &kernel::StepImport, text: &str) -> Value {
    // The kernel's StepImport keeps no entity list to ask, and parsing the text again for it would cost a second
    // read: the words are looked for in the text, so a comment or a quoted name holding them gives a tree of roots.
    if !text.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        return Value::Null;
    }
    struct Walk<'a> {
        imp: &'a kernel::StepImport,
        products: Vec<(String, Vec<u64>)>,
        occurrences: Vec<Value>,
    }
    fn walk(w: &mut Walk, nodes: &[kernel::StepNode], parent: &M4, path: &mut Vec<usize>) {
        for (i, node) in nodes.iter().enumerate() {
            path.push(i);
            let placed = compose(parent, &node.transform);
            // the node's own solids that the reader placed in a product (a solid outside every product has no path)
            let own: Vec<usize> = node.bodies.iter().copied().filter(|&b| w.imp.bodies.get(b).is_some_and(|x| !x.path.is_empty())).collect();
            if !own.is_empty() {
                let items: Vec<u64> = if node.items.len() == node.bodies.len() {
                    node.bodies.iter().zip(&node.items).filter(|(b, _)| own.contains(b)).map(|(_, &item)| item).collect()
                } else {
                    own.iter().map(|&b| w.imp.bodies[b].source_item).collect()
                };
                let product = match w.products.iter().position(|(_, it)| *it == items) {
                    Some(k) => k,
                    None => {
                        w.products.push((node.name.clone(), items));
                        w.products.len() - 1
                    }
                };
                let name = w.imp.bodies[own[0]].instance.clone().filter(|n| !n.is_empty()).unwrap_or_else(|| node.name.clone());
                let (det, scale) = shape(&placed);
                w.occurrences.push(json!({
                    "occurrence": path.clone(),
                    "product": product,
                    "root": path.len() == 1,
                    "name": name,
                    "placement": placement(&placed),
                    "determinant": det,
                    "scale": scale,
                }));
            }
            walk(w, &node.children, &placed, path);
            path.pop();
        }
    }
    let mut w = Walk { imp, products: Vec::new(), occurrences: Vec::new() };
    walk(&mut w, &imp.tree, &IDENTITY, &mut Vec::new());
    let products: Vec<Value> = w.products.iter().map(|(name, items)| json!({"name": name, "items": items})).collect();
    json!({"products": products, "occurrences": w.occurrences})
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rotation by `deg` about the unit axis `a` (Rodrigues, as version 13 builds it), then `t`.
    fn rodrigues(a: [f64; 3], deg: f64, t: [f64; 3]) -> M4 {
        let (s, c) = deg.to_radians().sin_cos();
        let k = 1. - c;
        let [x, y, z] = a;
        [
            [k * x * x + c, k * x * y + s * z, k * x * z - s * y, 0.],
            [k * x * y - s * z, k * y * y + c, k * y * z + s * x, 0.],
            [k * x * z + s * y, k * y * z - s * x, k * z * z + c, 0.],
            [t[0], t[1], t[2], 1.],
        ]
    }

    fn read(p: &Value) -> ([f64; 3], f64) {
        let r = &p["rotation"];
        let a: Vec<f64> = r["axis"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
        ([a[0], a[1], a[2]], r["angle"].as_f64().unwrap())
    }

    #[test]
    fn the_identity_is_an_empty_placement_and_a_translation_alone_has_no_rotation() {
        assert_eq!(placement(&IDENTITY), json!({}));
        let mut m = IDENTITY;
        m[3] = [10., 0., -2.5, 1.];
        assert_eq!(placement(&m), json!({"translation": [10., 0., -2.5]}));
    }

    #[test]
    fn quarter_and_half_turns_about_an_axis_are_written_exactly() {
        // a quarter turn about z as a file writes it, its cosine a rounding away from 0
        let m = [[6.123233995736766e-17, 1., 0., 0.], [-1., 6.123233995736766e-17, 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];
        assert_eq!(placement(&m), json!({"rotation": {"axis": [0., 0., 1.], "angle": 90.}}));
        // the other way round about x
        let m = [[1., 0., 0., 0.], [0., 0., -1., 0.], [0., 1., 0., 0.], [0., 0., 0., 1.]];
        assert_eq!(placement(&m), json!({"rotation": {"axis": [-1., 0., 0.], "angle": 90.}}));
        // half a turn about y: the axis positive
        let m = [[-1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., -1., 0.], [0., 0., 0., 1.]];
        assert_eq!(placement(&m), json!({"rotation": {"axis": [0., 1., 0.], "angle": 180.}}));
    }

    #[test]
    fn any_rotation_reads_back_as_itself_also_near_half_a_turn() {
        let axes = [[0.6, 0.0, 0.8], [0.0, -0.6, 0.8], [1. / 3f64.sqrt(), -1. / 3f64.sqrt(), 1. / 3f64.sqrt()]];
        for a in axes {
            for deg in [0.001, 1., 37., 90., 179.9, 179.999999, 180. - 1e-9] {
                let m = rodrigues(a, deg, [1., 2., 3.]);
                let (axis, angle) = read(&placement(&m));
                let back = rodrigues(axis, angle, [1., 2., 3.]);
                let worst = (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| (back[i][j] - m[i][j]).abs()).fold(0., f64::max);
                assert!(worst < 1e-9, "axis {a:?} angle {deg}: read back as {axis:?} {angle}, off by {worst}");
                assert!(angle > 0. && angle <= 180.);
            }
        }
        // exactly half a turn about a slanted axis: the first nonzero entry positive, whichever sign it came with
        for a in [[0., -0.6, 0.8], [0., 0.6, -0.8], [-0.6, 0.8, 0.], [0.6, -0.8, 0.]] {
            let m = rodrigues(a, 180., [0., 0., 0.]);
            let (axis, angle) = read(&placement(&m));
            let first = axis.iter().copied().find(|&x| x != 0.).expect("a nonzero entry");
            assert!(angle == 180. && first > 0., "{a:?}: {axis:?} {angle}");
        }
        // half a turn about the diagonal (1, -1, 0) / √2, as NIST-like AS1 places its bolts: no negative zero written
        let m = rodrigues([0.5f64.sqrt(), -(0.5f64.sqrt()), 0.], 180., [25., 75., -0.]);
        let p = placement(&m);
        let text = p.to_string();
        assert!(!text.contains("-0.0") && !text.contains("-0,") && !text.contains("-0]"), "{text}");
    }

    #[test]
    fn a_mirrored_or_scaled_placement_is_null() {
        let mut mirror = IDENTITY;
        mirror[0][0] = -1.;
        assert_eq!(placement(&mirror), Value::Null);
        assert_eq!(determinant(&mirror), -1.);
        let mut scaled = IDENTITY;
        scaled[2][2] = 2.;
        assert_eq!(placement(&scaled), Value::Null);
        // within the kernel's 1e-9 a placement is rigid
        let mut nearly = IDENTITY;
        nearly[1][1] = 1. + 4e-10;
        assert_eq!(placement(&nearly), json!({}));
    }

    #[test]
    fn a_rigid_motion_and_its_inverse_compose_to_the_identity() {
        let m = rodrigues([0.6, 0.0, 0.8], 37., [5., -2., 9.]);
        let back = compose(&inverse(&m), &m);
        assert!((0..4).all(|c| (0..4).all(|r| (back[c][r] - IDENTITY[c][r]).abs() < 1e-14)), "{back:?}");
    }

    #[test]
    fn a_parent_placement_applies_after_the_child_s() {
        // a child shifted 10 along x inside a parent turned a quarter about z: the child ends at y = 10
        let parent = [[0., 1., 0., 0.], [-1., 0., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];
        let mut child = IDENTITY;
        child[3] = [10., 0., 0., 1.];
        let placed = compose(&parent, &child);
        assert_eq!(placement(&placed), json!({"translation": [0., 10., 0.], "rotation": {"axis": [0., 0., 1.], "angle": 90.}}));
        assert_eq!(determinant(&placed), 1.);
    }
}
