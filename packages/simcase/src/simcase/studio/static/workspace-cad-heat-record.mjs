// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {isCadDocument} from './workspace-cad-document.mjs';
import {readCadDocument,validateCadDocument,conditionCategory,CAD_DOCUMENT_VERSION,CAD_THERMAL_KINDS} from './workspace-cad-schema.mjs';
import {liveBodies} from './workspace-cad-physics.mjs';

/** The condition categories and material properties each run reads (cad_document_v10.md section 10);
 * a run without a study is the steady heat of version 6. */
const READS={steady_heat:{categories:['thermal','mesh_size'],unused:['density','specific_heat','electrical_conductivity']},
 transient_heat:{categories:['thermal','mesh_size'],unused:['electrical_conductivity']},
 electric:{categories:['electric','mesh_size'],unused:['density','specific_heat']},
 joule:{categories:['thermal','electric','mesh_size'],unused:[]},
 transient_joule:{categories:['thermal','electric','mesh_size'],unused:[]}};
/**
 * The part of a document that a run of `study` (an ID, or null for the steady heat route) reads, for
 * deciding whether a saved run is current (cad_document_v10.md section 10): the document without the
 * model `name`, every material and study `name`, `next_id`, every other study, the conditions of
 * categories the run does not read, and the material properties it does not use. A record is current
 * when this view of its document equals this view of the current document (and its settings equal the
 * run settings shown). A document of an older version is read as the current version first (an
 * upgrade adds nothing a run reads), so a run saved before an upgrade compares as it was. The input is
 * left unchanged.
 */
export function cadRecordView(doc,study=null){
 let d;
 try{d=doc?.version<CAD_DOCUMENT_VERSION?readCadDocument(doc):structuredClone(doc);}catch{d=structuredClone(doc);}
 delete d.name;delete d.next_id;
 const run=study===null?null:(d.studies??[]).find(x=>x.id===study)??null;
 const kind=study===null?'steady_heat':!run?null:run.kind==='joule'&&Object.hasOwn(run,'time')?'transient_joule':run.kind;
 const reads=READS[kind]??{categories:['thermal','electric','mesh_size'],unused:[]};
 for(const m of d.materials??[]){delete m.name;for(const k of reads.unused)delete m[k];}
 if(Array.isArray(d.conditions))d.conditions=d.conditions.filter(c=>reads.categories.includes(conditionCategory(c.kind)));
 if(Array.isArray(d.studies)){
  d.studies=d.studies.filter(x=>x.id===study).map(({name,...x})=>x);
  if(study===null)delete d.studies;
 }
 return d;
}

export const isCadHeatType=type=>type==='cad-steady-heat-v1'||type==='cad-steady-heat-v2'||type==='cad-steady-heat-v3';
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
 if(r.result==='cad-steady-heat-v3')return isV3(r);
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

// ---- cad-steady-heat-v3 (cad_document_v6.md section 9) ----------------------------------------------
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
/** Whether an object has exactly these keys, in any order. */
const exactly=(o,keys)=>isObject(o)&&Object.keys(o).length===keys.length&&keys.every(k=>Object.hasOwn(o,k));
const finite=Number.isFinite;
/** The bytes of a base64 text, or -1 when it is not one. */
function bytesOf(s){
 if(typeof s!=='string'||s.length%4||!/^[A-Za-z0-9+/]*={0,2}$/.test(s))return -1;
 return s.length/4*3-(s.endsWith('==')?2:s.endsWith('=')?1:0);
}
/** Two sums that should be equal up to rounding: within 1e-9 of the magnitude of their terms. */
const agrees=(a,b,scale)=>Math.abs(a-b)<=1e-9*scale+Number.MIN_VALUE;
const sum=list=>list.reduce((a,b)=>a+b,0);
/** The versions of a -v3 record: those of the mesh key, the solver and the heat adapter (section 9). */
export const CAD_HEAT_V3_VERSIONS=Object.freeze(['cad_kernel','cad_protocol','plc','adapter','meshloom','meshloom_kernel','galerkin','heat_adapter']);
const TOP_V3=['result','run','document','settings','mesh_key','mesh','versions','values','maps'];
const SURFACE_V3=['origin_m','unit','faces','regions','counts','positions','indices','triangle_faces','temperature','temperature_min','temperature_max'];

/**
 * A cad-steady-heat-v3 record (section 9): the fields the section lists and no other at the top
 * level, in `settings`, in `values` and in each entry of `values`, with exactly the versions of the
 * mesh key, `galerkin` and `heat_adapter` 3. Its document, of version 6 to 10 and checked by that
 * version's rules (cad_document_v7.md section 11), is valid, has no unresolved item
 * and gives every body a material; the values name the document's faces, thermal conditions, contact
 * pairs and bodies, and the sums the section defines agree with their terms.
 */
function isV3(r){
 if(!exactly(r,r.maps==='not kept'?TOP_V3:[...TOP_V3,'field','surface']))return false;
 const d=r.document;
 if(!isCadDocument(d)||![6,7,8,9,10].includes(d.version))return false;
 try{validateCadDocument(d,d.version);}catch{return false;}
 const bodies=liveBodies(d),material=new Map(d.bodies.map(b=>[b.body,b]));
 if(!bodies.length||d.conditions.some(c=>c.unresolved.length)||!bodies.every(b=>material.get(b)?.material!==undefined))return false;
 const s=r.settings;
 if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!positive(s.h_mm)
    ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(positive(s.curve_tolerance_mm)&&s.curve_tolerance_mm<=s.h_mm)))return false;
 const ver=r.versions;
 if(!exactly(ver,CAD_HEAT_V3_VERSIONS)||ver.heat_adapter!==3||!Number.isSafeInteger(ver.plc)||ver.plc<1
    ||!Object.values(ver).every(x=>typeof x==='string'||Number.isSafeInteger(x)))return false;
 const m=r.mesh;
 if(!count(m?.nodes)||!count(m?.tetrahedra))return false;
 // values: exactly the five fields, each entry exactly its fields
 const v=r.values;
 if(!exactly(v,['outward_w','conditions_w','interfaces','bodies','balance_w'])||!finite(v.balance_w))return false;
 const features=new Set(d.commands.map(c=>c.id));
 const reference=name=>FACE_REFERENCE.test(name)&&features.has(name.split('/')[1]);
 const out=v.outward_w;
 if(!isObject(out)||!Object.entries(out).every(([k,w])=>reference(k)&&finite(w)))return false;
 const thermal=d.conditions.filter(c=>CAD_THERMAL_KINDS.includes(c.kind));
 if(!thermal.every(c=>c.faces.every(f=>Object.hasOwn(out,f))))return false;
 if(!exactly(v.conditions_w,thermal.map(c=>c.id))||!thermal.every(c=>{
  const w=v.conditions_w[c.id],terms=c.faces.map(f=>out[f]);
  return finite(w)&&agrees(w,sum(terms),sum(terms.map(Math.abs)));}))return false;
 // a contact tag ~<a>|<b> joins two bodies in the order of their new features; separated as written
 const live=new Set(bodies),separated=x=>d.interfaces.some(i=>i.bodies.includes(x[0])&&i.bodies.includes(x[1]));
 if(!isObject(v.interfaces)||!Object.entries(v.interfaces).every(([tag,x])=>{
  const pair=/^~([A-Za-z0-9_.-]{1,64})\|([A-Za-z0-9_.-]{1,64})$/.exec(tag)?.slice(1);
  return pair&&pair[0]!==pair[1]&&pair.every(b=>live.has(b))&&bodies.indexOf(pair[0])<bodies.indexOf(pair[1])
   &&exactly(x,['w','area_mm2','state'])&&finite(x.w)&&positive(x.area_mm2)
   &&x.state===(separated(pair)?'separated':'bonded')&&(x.state==='bonded'||x.w===0);}))return false;
 if(!exactly(v.bodies,bodies)||!bodies.every(b=>{
  const x=v.bodies[b],q=material.get(b).heat_source_density??0;
  return exactly(x,['generated_w','volume_mm3','minimum_k','maximum_k'])&&finite(x.generated_w)&&x.generated_w>=0
   &&(q!==0||x.generated_w===0)&&positive(x.volume_mm3)&&finite(x.minimum_k)&&finite(x.maximum_k)&&x.minimum_k<=x.maximum_k;}))return false;
 const outs=Object.values(out),made=bodies.map(b=>v.bodies[b].generated_w);
 if(!agrees(v.balance_w,sum(outs)-sum(made),sum(outs.map(Math.abs))+sum(made)))return false;
 if(r.maps==='not kept')return true;
 if(r.maps!=='kept')return false;
 // field: nodes after the node split, one region per body in the order of their new features, and
 // a boundary entry for exactly the faces of outward_w
 const f=r.field,nodes=bytesOf(f?.nodes_m)/24;
 if(!exactly(f,['nodes_m','tetrahedra','regions','region_names','boundary_faces','temperature_k'])||!count(nodes)
    ||bytesOf(f.temperature_k)!==nodes*8||bytesOf(f.tetrahedra)!==m.tetrahedra*16||bytesOf(f.regions)!==m.tetrahedra*4
    ||JSON.stringify(f.region_names)!==JSON.stringify(bodies)||!exactly(f.boundary_faces,Object.keys(out)))return false;
 const surf=r.surface,n=surf?.counts?.vertices,t=surf?.counts?.triangles;
 if(!exactly(surf,SURFACE_V3)||!triple(surf.origin_m)||surf.unit!=='mm'||!count(n)||!count(t)||n>nodes
    ||bytesOf(surf.positions)!==n*12||bytesOf(surf.temperature)!==n*4||bytesOf(surf.indices)!==t*12||bytesOf(surf.triangle_faces)!==t*4
    ||!Array.isArray(surf.regions)||JSON.stringify(surf.regions.map(x=>x?.name))!==JSON.stringify(bodies)
    ||!finite(surf.temperature_min?.value)||!finite(surf.temperature_max?.value)
    ||!Array.isArray(surf.faces)||!surf.faces.length)return false;
 const named=surf.faces.flatMap(x=>Array.isArray(x?.names)?x.names:[]);
 return new Set(named).size===named.length&&named.every(name=>Object.hasOwn(out,name))
  &&surf.faces.every((x,i)=>x?.id===i&&Array.isArray(x.names)&&x.names.length<=1&&count(x.triangle_count)
   &&Array.isArray(x.minus)&&x.minus.length===1&&live.has(x.minus[0])&&Array.isArray(x.plus)&&!x.plus.length
   &&(x.names.length===0||bytesOf(f.boundary_faces[x.names[0]])===x.triangle_count*12))
  &&Object.keys(f.boundary_faces).every(k=>named.includes(k));
}
