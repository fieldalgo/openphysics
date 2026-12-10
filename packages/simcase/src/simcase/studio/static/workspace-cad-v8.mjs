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
 * (section 3): 'copy', 'inner' or 'drafted', else null.
 */
export function faceRole(doc, ref) {
  const r = referenceParts(doc, ref);
  if (r?.copy) return 'copy';
  if (r?.inner) return 'inner';
  return draftsOf(doc, ref).length ? 'drafted' : null;
}

// the count of feature applications of a pattern (section 4): count − 1 per feature, 1 for a mirror
export const patternApplications = c => (c.kind === 'mirror' ? 1 : Math.max(0, (c.count ?? 2) - 1)) * (c.features ?? []).length;
export const PATTERN_LIMIT = 256;
