// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's reading of the version 8 face references (cad_document_v8.md sections 3 and 5): which
// faces are pattern copies, shell inner walls or drafted faces. The second part of a reference names
// the command that made the face; Studio dispatches on that command's op, never on an ID's shape.

/** The command of a document with this ID, or null. */
export const commandById = (doc, id) => (doc?.commands ?? []).find(c => c.id === id) ?? null;

/**
 * The parts of a face reference read by the op of its second part:
 * {body, feature, op, copy (k ≥ 1 of a pattern), inner (true for a shell's inner wall), tail
 * (the reference without its body and the pattern or shell parts)}. Null for a reference that does
 * not have a body part and a command part.
 */
export function referenceParts(doc, ref) {
  const parts = String(ref ?? '').split('/');
  if (parts.length < 2 || !parts[0] || !parts[1]) return null;
  const [body, feature] = parts, c = commandById(doc, feature), op = c?.op ?? null;
  if (op === 'pattern' && /^[1-9]\d*$/.test(parts[2] ?? '') && parts.length > 3)
    return {body, feature, op, copy: Number(parts[2]), inner: false, tail: parts.slice(3).join('/')};
  if (op === 'shell' && parts[2] === 'inner' && parts.length > 3)
    return {body, feature, op, copy: 0, inner: true, tail: parts.slice(3).join('/')};
  return {body, feature, op, copy: 0, inner: false, tail: parts.slice(1).join('/')};
}

/** The drafts of a document that tilt this face, in command order. */
export const draftsOf = (doc, ref) => (doc?.commands ?? []).filter(c => c.op === 'draft' && (c.faces ?? []).includes(ref));

/**
 * The version 8 role of a face that keeps it from naming a direction, an axis or a workplane's face
 * (section 3): 'copy', 'inner' or 'drafted', and in version 9 'wall' or 'swept_end', else null.
 */
export function faceRole(doc, ref) {
  const r = referenceParts(doc, ref);
  if (r?.copy) return 'copy';
  if (r?.inner) return 'inner';
  if (draftsOf(doc, ref).length) return 'drafted';
  // version 9 (cad_document_v9.md section 5): sweep and loft walls, and a sweep's end cap
  if (r?.op === 'sweep' || r?.op === 'loft') {
    const role = String(ref).split('/')[3];
    if (role === 'side') return 'wall';
    if (role === 'end' && r.op === 'sweep') return 'swept_end';
  }
  return null;
}

// the count of feature applications of a pattern (section 4): count − 1 per feature, 1 for a mirror
export const patternApplications = c => (c.kind === 'mirror' ? 1 : Math.max(0, (c.count ?? 2) - 1)) * (c.features ?? []).length;
export const PATTERN_LIMIT = 256;

/**
 * The words of a drag on a pattern copy's face or a shell's inner wall (section 5, "Dragging faces"):
 * such a face is not dragged, and its drag names the dimension to edit, {en, ko}. Null for any other
 * face; a drafted face keeps the drag of its source.
 */
export function copyDragText(doc, ref) {
  const r = referenceParts(doc, ref);
  if (!r?.copy && !r?.inner) return null;
  const c = commandById(doc, r.feature), u = doc?.unit ?? 'mm', made = r.tail.split('/')[0];
  if (r.inner) return {
    en: `This is an inner wall of ${c.id}; it follows the wall thickness (${c.thickness} ${u}). Edit the thickness in the row of ${c.id} in the feature tree.`,
    ko: `${c.id}의 안쪽 벽이며 벽 두께(${c.thickness} ${u})를 따릅니다. 형상 트리의 ${c.id} 행에서 두께를 고치세요.`};
  const [en, ko] = c.kind === 'mirror' ? [`the mirror plane (${c.plane})`, `대칭 평면(${c.plane})`]
    : c.kind === 'circular' ? [`the angle (${c.angle}°)`, `각도(${c.angle}°)`] : [`the spacing (${c.spacing} ${u})`, `간격(${c.spacing} ${u})`];
  return {
    en: `This is a face of copy ${r.copy} of ${made}, made by ${c.id}; its place follows ${en}. Edit it in the row of ${c.id} in the feature tree, or drag the face of ${made} itself.`,
    ko: `${c.id}이(가) 만든 ${made}의 복사본 ${r.copy}의 면이며, 위치는 ${ko}을(를) 따릅니다. 형상 트리의 ${c.id} 행에서 고치거나 ${made} 자체의 면을 끄세요.`};
}
