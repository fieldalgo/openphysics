// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Instances of a version 13 assembly in Studio (cad_document_v13.md sections 1, 4 and 7), the pure part:
// the rigid motion of a placement for display and for drags (a turn about an axis through the part
// definition's origin, then the translation; exact 0, 1 and -1 for whole quarter turns about x, y or z),
// a placement written in its one form (angle in (0, 180], the first nonzero axis component positive at
// 180°, no rotation for a turn of 0, no translation for [0, 0, 0]), turns composed for a drag, and the
// rows of the instance tree. The document edits and the constraint solve are the document module's.

const EPS = 1e-12;
const norm = v => Math.hypot(v[0], v[1], v[2]);
const unit = v => { const n = norm(v); return n > 0 ? [v[0] / n, v[1] / n, v[2] / n] : null; };
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

/** sin and cos of an angle in degrees, exact at whole multiples of 90°. */
function sinCos(deg) {
  const q = deg / 90;
  if (Number.isInteger(q)) return [[0, 1, 0, -1][((q % 4) + 4) % 4], [1, 0, -1, 0][((q % 4) + 4) % 4]];
  const r = deg * Math.PI / 180;
  return [Math.sin(r), Math.cos(r)];
}

/**
 * The 3 × 3 rotation of {axis, angle} (degrees, right-handed), row-major, the axis normalized first.
 * For an axis along x, y or z and a whole multiple of 90° the entries are exactly 0, 1 or -1 (section 4).
 */
export function rotationMatrix(rotation) {
  if (!rotation) return [1, 0, 0, 0, 1, 0, 0, 0, 1];
  const a = unit(rotation.axis), [s, c] = sinCos(rotation.angle), t = 1 - c;
  if (!a) return [1, 0, 0, 0, 1, 0, 0, 0, 1];
  const [x, y, z] = a;
  return [t * x * x + c, t * x * y - s * z, t * x * z + s * y,
    t * x * y + s * z, t * y * y + c, t * y * z - s * x,
    t * x * z - s * y, t * y * z + s * x, t * z * z + c];
}

/** A point of the part definition placed: R p + t. */
export function placePoint(placement, p) {
  const m = rotationMatrix(placement?.rotation), t = placement?.translation ?? [0, 0, 0];
  return [m[0] * p[0] + m[1] * p[1] + m[2] * p[2] + t[0], m[3] * p[0] + m[4] * p[1] + m[5] * p[2] + t[1], m[6] * p[0] + m[7] * p[1] + m[8] * p[2] + t[2]];
}
/** A direction of the part definition placed: R d. */
export function placeDirection(placement, d) {
  const m = rotationMatrix(placement?.rotation);
  return [m[0] * d[0] + m[1] * d[1] + m[2] * d[2], m[3] * d[0] + m[4] * d[1] + m[5] * d[2], m[6] * d[0] + m[7] * d[1] + m[8] * d[2]];
}

/**
 * A rotation in its one written form (section 4), or null for no turn: a turn of more than 180° becomes
 * the opposite axis with 360° minus the angle; at exactly 180° the first nonzero axis component is
 * positive; the axis keeps the length it was given (writers do not normalize it).
 */
export function canonicalRotation(axis, angle) {
  if (!Array.isArray(axis) || !norm(axis) || !Number.isFinite(angle)) return null;
  let a = ((angle % 360) + 360) % 360, v = [...axis];
  if (a === 0) return null;
  if (a > 180) { a = 360 - a; v = v.map(x => -x); }
  if (a === 180) { const first = v.find(x => x !== 0); if (first < 0) v = v.map(x => -x); }
  return {axis: v.map(x => x === 0 ? 0 : x), angle: a};
}

/** A placement in its written form: {translation?, rotation?}, the identity as {}. */
export function placementOf(translation, rotation) {
  const out = {};
  if (Array.isArray(translation) && translation.some(x => x !== 0)) out.translation = translation.map(x => x === 0 ? 0 : x);
  const r = rotation ? canonicalRotation(rotation.axis, rotation.angle) : null;
  if (r) out.rotation = r;
  return out;
}

/** The axis and angle of a rotation matrix (row-major), {axis (unit), angle (degrees)} or null for none. */
export function axisAngleOf(m) {
  const c = Math.min(1, Math.max(-1, (m[0] + m[4] + m[8] - 1) / 2)), angle = Math.acos(c) * 180 / Math.PI;
  if (angle < 1e-12) return null;
  if (180 - angle < 1e-9) {
    // a half turn: the axis from the largest diagonal entry of (R + I) / 2
    const d = [(m[0] + 1) / 2, (m[4] + 1) / 2, (m[8] + 1) / 2], i = d.indexOf(Math.max(...d)), v = [0, 0, 0];
    v[i] = Math.sqrt(d[i]);
    for (const j of [0, 1, 2]) if (j !== i) v[j] = (m[3 * i + j] + m[3 * j + i]) / 4 / v[i];
    return {axis: unit(v), angle: 180};
  }
  const v = [m[7] - m[5], m[2] - m[6], m[3] - m[1]];
  return {axis: unit(v), angle};
}
const multiply = (a, b) => Array.from({length: 9}, (_, k) => { const r = Math.floor(k / 3), c = k % 3; return a[3 * r] * b[c] + a[3 * r + 1] * b[3 + c] + a[3 * r + 2] * b[6 + c]; });

/**
 * The placement after a drag (section 4): a turn of `angle` degrees about the axis through `pivot` (model
 * coordinates, mm) and then a move by `move`, applied to the instance as it stands. Returns the written
 * form; the constraint solve then puts back what the constraints hold.
 */
export function dragPlacement(placement, {axis = null, angle = 0, pivot = [0, 0, 0], move = [0, 0, 0]} = {}) {
  const R0 = rotationMatrix(placement?.rotation), t0 = placement?.translation ?? [0, 0, 0];
  if (!axis || !angle) return placementOf([t0[0] + move[0], t0[1] + move[1], t0[2] + move[2]], placement?.rotation);
  const D = rotationMatrix({axis, angle}), R = multiply(D, R0);
  // x -> D (R0 x + t0 - pivot) + pivot + move
  const q = [t0[0] - pivot[0], t0[1] - pivot[1], t0[2] - pivot[2]];
  const Dq = [D[0] * q[0] + D[1] * q[1] + D[2] * q[2], D[3] * q[0] + D[4] * q[1] + D[5] * q[2], D[6] * q[0] + D[7] * q[1] + D[8] * q[2]];
  const t = [Dq[0] + pivot[0] + move[0], Dq[1] + pivot[1] + move[1], Dq[2] + pivot[2] + move[2]];
  const aa = axisAngleOf(R);
  return placementOf(t, aa);
}

/** A placement in words: "at (5, 5, 10) mm, turned 90° about (0, 0, 1)", "where the part is". */
export function placementText(placement, unitName = 'mm') {
  const g = x => String(Number(Number(x).toPrecision(6))).replace('-', '−');
  const t = placement?.translation, r = placement?.rotation;
  if (!t && !r) return {en: 'where the part is', ko: '부품 그대로의 자리'};
  const at = t ? [`at (${t.map(g).join(', ')}) ${unitName}`, `(${t.map(g).join(', ')}) ${unitName} 위치`] : null;
  const turn = r ? [`turned ${g(r.angle)}° about (${r.axis.map(g).join(', ')})`, `(${r.axis.map(g).join(', ')}) 축으로 ${g(r.angle)}° 회전`] : null;
  return {en: [at?.[0], turn?.[0]].filter(Boolean).join(', '), ko: [at?.[1], turn?.[1]].filter(Boolean).join(', ')};
}

/**
 * The rows of the instance tree (section 4): per instance {id, name, part, partName, placement, words,
 * constraints (the IDs that name it), shared (the other instances of its part definition)}, in instance
 * order.
 */
export function instanceRows(doc) {
  const parts = new Map((doc?.parts ?? []).map(p => [p.id, p]));
  const named = inst => (doc?.constraints ?? []).filter(c => c.instance === inst || (c.faces ?? []).some(f => String(f).split(':')[0] === inst)).map(c => c.id);
  return (doc?.instances ?? []).map(i => ({id: i.id, name: i.name ?? null, part: i.part, partName: parts.get(i.part)?.name ?? null,
    placement: i.placement ?? {}, words: placementText(i.placement, doc?.unit), constraints: named(i.id),
    shared: (doc.instances ?? []).filter(x => x.part === i.part && x.id !== i.id).map(x => x.id)}));
}

/** The instance and the part reference of an instance-qualified ID or reference (section 2): {instance, ref}. */
export function splitQualified(text) {
  const s = String(text ?? ''), lead = s.startsWith('?') ? '?' : '', body = lead ? s.slice(1) : s, k = body.indexOf(':');
  return k < 0 ? {instance: null, ref: s} : {instance: body.slice(0, k), ref: lead + body.slice(k + 1)};
}
/** An instance-qualified reference: "<instance>:<reference>", a leading ? kept first (section 2). */
export const qualify = (instance, ref) => String(ref).startsWith('?') ? `?${instance}:${String(ref).slice(1)}` : `${instance}:${ref}`;


