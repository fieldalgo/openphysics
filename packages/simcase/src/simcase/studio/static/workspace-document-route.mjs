// Which page of the workspace opens a bare format 0.3 document (File › Open, Open file…).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A document with one physics entry goes to the page that runs its type: the 3D model, Transient magnetics,
// Plates and shells, 2D physics or 3D frames. Everything else (several physics, a coupled document, heat and optical modes on
// regions, a type no page runs) opens in the multiphysics view, whose Run says when Studio does not run the model.
import {MODEL3D_KINDS} from './workspace-model3d-session.mjs';
import {TYPES as MAGNETIC_TYPES} from './workspace-magnetics2d.mjs';
import {TYPES as SHELL_TYPES} from './workspace-shell.mjs';
import {TYPES as TRACING_TYPES} from './workspace-tracing.mjs';
import {typesOf} from './workspace-physics2d.mjs';
import {TYPES as FRAME_TYPES} from './workspace-frame.mjs';

const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
/** The heat kinds, whose editors on the 3D page read the entry at physics.heat. */
const HEAT_KINDS=Object.freeze(['thermal.steady3d','thermal.transient3d','joule.steady3d','mechanics.thermoelastic3d']);

/** 'model3d', 'transient-magnetics', 'plates-shells', 'physics2d', 'frames', 'tracing' or null (the multiphysics view). */
export function documentRoute(doc){
 if(!isObject(doc)||doc.openphysics!=='0.3'||isObject(doc.couplings)||!(doc.physics===undefined||isObject(doc.physics)))return null;
 const entries=Object.values(doc.physics??{}),components=doc.geometry?.version===1&&isObject(doc.geometry.components)?Object.values(doc.geometry.components):[];
 const solid=components.some(c=>c?.dimension==='3d');
 if(!entries.length)return solid?'model3d':null;                     // a mesh-only document, as the 3D page takes it
 if(entries.length!==1||!isObject(entries[0]))return null;
 const type=entries[0].type;
 if(MODEL3D_KINDS.includes(type))return solid?'model3d':null;
 if(MAGNETIC_TYPES.includes(type))return entries[0].circuit===undefined?'transient-magnetics':null;   // it runs no circuit yet
 if(SHELL_TYPES.includes(type))return 'plates-shells';
 if(FRAME_TYPES.includes(type))return isObject(doc.geometry?.frame)?'frames':null;   // the page draws the frame block
 if(TRACING_TYPES.includes(type))return 'tracing';
 return typesOf().includes(type)?'physics2d':null;
}

/** The document as the 3D page edits it: {doc, renamed}. A heat entry of another name becomes physics.heat (renamed
 * is its old name, else null); its values, and every other document, are as they were. */
export function model3dDocument(doc){
 const [name]=Object.keys(doc.physics??{}),entry=doc.physics?.[name];
 if(!entry||name==='heat'||!HEAT_KINDS.includes(entry.type))return {doc,renamed:null};
 return {doc:{...doc,physics:{heat:entry}},renamed:name};
}
