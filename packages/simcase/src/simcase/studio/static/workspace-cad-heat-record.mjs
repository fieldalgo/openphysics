// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {isCadDocument} from './workspace-cad-document.mjs';
import {validateCadDocument} from './workspace-cad-schema.mjs';

export const isCadHeatType=type=>type==='cad-steady-heat-v1'||type==='cad-steady-heat-v2';
const positive=x=>Number.isFinite(x)&&x>0;
const count=x=>Number.isSafeInteger(x)&&x>0;
const triple=a=>Array.isArray(a)&&a.length===3&&a.every(Number.isFinite);
/** A face reference: four or more IDs joined by '/' (version 4 section 5, version 5 section 7). */
const FACE_REFERENCE=/^[A-Za-z0-9_.-]{1,64}(\/[A-Za-z0-9_.-]{1,64}){3,}$/;
function packed(s,bytes){
 if(typeof s!=='string'||s.length!==4*Math.ceil(bytes/3)||!/^[A-Za-z0-9+/]*={0,2}$/.test(s))return false;
 const padding=s.endsWith('==')?2:s.endsWith('=')?1:0;
 return s.length/4*3-padding===bytes;
}
/**
 * The fixed faces of the document a run was made from, kept at its version: 2 or 3 (before
 * version 4), 4 or 5. Null for any other document, or one with an unresolved condition.
 */
function embeddedFaces(d){
 if(!isCadDocument(d)||!Array.isArray(d.commands))return null;
 if(d.version===4||d.version===5){
  try{validateCadDocument(d,d.version);}catch{return null;}
  if(d.conditions.some(c=>c.unresolved.length)||!d.commands.some(c=>c.op==='extrude'))return null;
  return d.conditions.flatMap(c=>c.faces.map(face=>({face,kelvin:c.kelvin})));
 }
 if(d.pending_temperatures?.length)return null;
 const version=d.commands.some(c=>c?.op==='split_side')?3:2;
 if(d.version!==version||!['mm','m'].includes(d.unit)
    ||!d.commands.every(c=>c&&typeof c.op==='string')||!d.commands.some(c=>c.op==='extrude'&&positive(c.depth))
    ||!Array.isArray(d.fixed_temperatures))return null;
 return d.fixed_temperatures;
}
export function isCadHeatRecord(r){
 if(!isCadHeatType(r?.result)||typeof r.run!=='string'||!r.run||!/^[a-f0-9]{64}$/.test(r.mesh_key))return false;
 const d=r.document,s=r.settings,m=r.mesh,v=r.values;
 if(r.result==='cad-steady-heat-v2'){
  if(!positive(s?.heat_source_density)||!Number.isFinite(v?.generated_w)||v.generated_w<0)return false;
 }else if(s?.heat_source_density!==undefined&&s.heat_source_density!==0)return false;
 const fixed=embeddedFaces(d);
 if(!fixed||!fixed.length||!positive(s?.conductivity)||!positive(s?.h_mm))return false;
 if(!count(m?.nodes)||!count(m?.tetrahedra)||!triple(v?.centre_mm)||!(v.centre_k===null||Number.isFinite(v.centre_k))
    ||![v.minimum_k,v.maximum_k,v.balance_w].every(Number.isFinite)||v.minimum_k>v.maximum_k
    ||!v.outward_w||Object.keys(v.outward_w).length!==fixed.length
    ||!fixed.every(c=>c&&typeof c.face==='string'&&positive(c.kelvin)&&Number.isFinite(v.outward_w[c.face])))return false;
 if(r.maps==='not kept')return !r.field&&!r.surface;
 const f=r.field,surf=r.surface;
 if(r.maps!=='kept'||!packed(f?.temperature_k,m.nodes*8)||!packed(f.nodes_m,m.nodes*24)
    ||!packed(f.tetrahedra,m.tetrahedra*16)||!packed(f.regions,m.tetrahedra*4)||!f.boundary_faces
    ||!Array.isArray(f.region_names)||f.region_names.length!==1||typeof f.region_names[0]!=='string')return false;
 if(!triple(surf?.origin_m)||surf.unit!=='mm'||!Array.isArray(surf.faces)||!surf.faces.length
    ||!Array.isArray(surf.regions)||!surf.regions.length||surf.regions[0]?.name!==f.region_names[0]
    ||!Number.isFinite(surf.temperature_min?.value)||!Number.isFinite(surf.temperature_max?.value))return false;
 const n=surf.counts?.vertices,t=surf.counts?.triangles;
 // A face with a reference has one name and its boundary triangles; a face without one (a merged
 // face or a piece of a split face, cad_document_v5.md section 10) has no name and no entry: its
 // internal tag is never written. A name is a face reference of the run's document
 // (<body>/<feature>/<sketch>/..., whose feature is one of its commands), never a tag, and every
 // boundary entry belongs to a named face.
 const named=surf.faces.flatMap(face=>Array.isArray(face?.names)?face.names:[]);
 const features=new Set(d.commands.map(c=>c?.id).filter(id=>typeof id==='string'));
 const reference=name=>typeof name==='string'&&FACE_REFERENCE.test(name)&&features.has(name.split('/')[1]);
 if(!named.every(reference))return false;
 return count(n)&&count(t)&&n<=m.nodes&&packed(surf.positions,n*12)&&packed(surf.temperature,n*4)
    &&packed(surf.indices,t*12)&&packed(surf.triangle_faces,t*4)
    &&new Set(named).size===named.length&&Object.keys(f.boundary_faces).every(k=>named.includes(k))
    &&surf.faces.every((face,i)=>face?.id===i&&Array.isArray(face.names)&&face.names.length<=1
       &&Array.isArray(face.minus)&&Array.isArray(face.plus)&&count(face.triangle_count)
       &&(face.names.length===0||typeof face.names[0]==='string'&&packed(f.boundary_faces[face.names[0]],face.triangle_count*12)));
}
