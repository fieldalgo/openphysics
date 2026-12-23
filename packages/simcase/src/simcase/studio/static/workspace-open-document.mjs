// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Open of a bare document (a format 0.3 file, as simcase run reads it and as the shipped examples are): the
// page that shows it, by the types of its physics entries. A document of a type that has its own page opens there. The
// multiphysics page takes the others that have a 2D geometry to draw, and says itself what it does not run. A 3D
// document of a type without a page is refused in words before anything in the tab is replaced.
import {MODEL3D_KINDS} from './workspace-model3d-session.mjs';
import {TYPES as SHELL_TYPES} from './workspace-shell.mjs';
import {TYPES as MAGNETICS_TYPES} from './workspace-magnetics2d.mjs';
import {typesOf} from './workspace-physics2d.mjs';                 // the adapters its page registered

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
/** The types of the document's physics entries, each once, in the order written. */
export const typesOfDocument=doc=>isObject(doc?.physics)
 ?[...new Set(Object.values(doc.physics).map(p=>p?.type).filter(t=>typeof t==='string'))]:[];
/** Whether a version 1 geometry block holds a component of dimension 3d. */
const is3d=doc=>isObject(doc?.geometry?.components)&&Object.values(doc.geometry.components).some(c=>c?.dimension==='3d');

/** {page: 'model3d' | 'shell' | 'magnetics2d' | 'physics2d' | 'multiphysics'}, or {refusal} for a document no page shows. */
export function pageOfDocument(doc){
 const types=typesOfDocument(doc),single=types.length===1&&Object.keys(doc.physics).length===1?types[0]:null;
 if(single){
  if(MODEL3D_KINDS.includes(single))return {page:'model3d'};
  if(SHELL_TYPES.includes(single))return {page:'shell'};
  if(MAGNETICS_TYPES.includes(single))return {page:'magnetics2d'};
  if(typesOf().includes(single))return {page:'physics2d'};
 }
 if(is3d(doc))return types.length
  ?{refusal:`Studio has no page for ${types.join(', ')} documents; run the file with simcase run.`}
  :{page:'model3d'};                                     // a mesh-only document, as the 3D page takes it
 return {page:'multiphysics'};
}
