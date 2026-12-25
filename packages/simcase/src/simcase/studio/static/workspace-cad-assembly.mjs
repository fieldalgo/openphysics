// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Editing operations of a version 13 assembly (docs/packages/simcase/cad_document_v13.md section 8).
// Every operation is pure: it returns a new document, or {doc, id} when it makes something with a new
// ID, and leaves its input unchanged, or throws a refusal and changes nothing. Each result is checked
// by the reader (workspace-cad-schema.mjs). A face reaches a condition or a constraint only through an
// explicit user operation or through the change records of section 6; nothing else assigns one.

import {validateCadDocument,readCadDocument,cadQualified,cadPartDocument,cadPartBodies,cadAssemblyBodies,
 CadDocumentError} from './workspace-cad-schema.mjs';
import {changeCadUnit} from './workspace-cad-document.mjs';
import {transferConditions,CadRefusal} from './workspace-cad-selection.mjs';
import {cadOperationNotice,markCadOperationNotice,keepStudyBodies} from './workspace-cad-physics.mjs';
import {replaceCadFile,cadRemapEffects} from './workspace-cad-features.mjs';

// ---- what an operation returns besides its document ------------------------------------------------
// kept with cadOperationNotice's, so Studio reads one notice whichever module made the document
const withNotice=(doc,notice)=>{
 const kept=Object.fromEntries(Object.entries(notice).filter(([,v])=>Array.isArray(v)?v.length:v));
 return Object.keys(kept).length?markCadOperationNotice(doc,kept):doc;
};
/**
 * What the assembly operation that returned `doc` changed besides its own edit (section 8), or null:
 * `instances` (those a part edit changed), `bodies` and `interfaces` (entries dropped), `unresolved` (the
 * qualified references that became unresolved). Studio shows it with the history entry.
 */
export const cadAssemblyNotice=doc=>cadOperationNotice(doc);

const isAssembly=doc=>doc?.kind==='assembly';
function assembly(doc){
 if(!isAssembly(doc))throw new CadRefusal('CAD_SCHEMA','This operation takes an assembly.',{});
 return doc;
}
const refuseUnknown=(what,id)=>{throw new CadRefusal('CAD_ID_UNKNOWN',`No ${what} ${JSON.stringify(id)}.`,{[what]:id});};
const partOf=(doc,id)=>doc.parts.find(p=>p.id===id)??refuseUnknown('part',id);
const instanceOf=(doc,id)=>doc.instances.find(x=>x.id===id)??refuseUnknown('instance',id);

/** The IDs of an assembly's own namespace (section 2). */
function assemblyIds(doc){
 return new Set(['parts','instances','constraints','materials','conditions','studies'].flatMap(k=>(doc[k]??[]).map(x=>x.id)));
}
/** A new ID <prefix><n> from the assembly's next_id, never reusing one (version 4 section 2). */
function allocate(doc,prefix){
 const taken=assemblyIds(doc);let n=doc.next_id;
 while(taken.has(prefix+n))n++;
 return {doc:{...doc,next_id:n+1},id:prefix+n};
}
const qualify=(instance,ref)=>`${instance}:${ref}`;
const ownerOf=ref=>cadQualified(ref)[0];

/** The writers' key order of a sweep parameter in an assembly: kind, part, then the version 12 keys. */
const PARAMETER_ORDER=['kind','part','sketch','constraint','feature','material','condition','body','key'];
const ordered=(o,order)=>Object.fromEntries(order.filter(k=>Object.hasOwn(o,k)).map(k=>[k,o[k]]));

// ---- making and filling an assembly ------------------------------------------------------------------
/**
 * A new model (section 8): an assembly holding the part document's geometry as one part definition and
 * one instance at the identity with a fixed constraint; its materials, body entries, interfaces,
 * conditions and studies are kept with every body and face qualified by that instance. The part
 * document is not changed.
 */
export function makeCadAssembly(partDocument){
 const part=readCadDocument(partDocument);
 if(isAssembly(part))throw new CadRefusal('CAD_SCHEMA','This document is already an assembly.',{});
 let doc={format:'openphysics-cad',version:part.version,kind:'assembly',name:part.name,unit:part.unit,next_id:part.next_id,
  parts:[],instances:[],constraints:[],materials:part.materials,bodies:[],interfaces:[],conditions:[],studies:[]};
 let pid,iid,cid;
 ({doc,id:pid}=allocate(doc,'partdef'));({doc,id:iid}=allocate(doc,'inst'));({doc,id:cid}=allocate(doc,'ac'));
 const q=ref=>qualify(iid,ref);
 doc={...doc,
  parts:[{id:pid,name:part.name,next_id:part.next_id,files:part.files,workplanes:part.workplanes,commands:part.commands}],
  instances:[{id:iid,part:pid}],
  constraints:[{id:cid,kind:'fixed',instance:iid}],
  bodies:part.bodies.map(b=>({...b,body:q(b.body)})),
  interfaces:part.interfaces.map(x=>({...x,bodies:x.bodies.map(q)})),
  conditions:part.conditions.map(c=>({...c,faces:c.faces.map(q),
   unresolved:c.unresolved.map(u=>({...u,face:q(u.face),candidates:u.candidates.map(q)}))})),
  studies:part.studies.map(x=>{
   // version 16 section 18.1: a structural study's bodies are body references, qualified like the others
   if(Object.hasOwn(x,'bodies'))x={...x,bodies:x.bodies.map(q)};
   if(x.kind!=='sweep')return x;
   const r=x.parameter;
   const parameter=r.kind==='dimension'||r.kind==='feature'?ordered({...r,part:pid},PARAMETER_ORDER)
    :r.kind==='body'?{...r,body:q(r.body)}:r;
   return {...x,parameter};
  })};
 return validateCadDocument(doc);
}

/**
 * A new part definition from a part document of version 1 to 13 (section 8): read, upgraded and
 * converted to the assembly's unit first; its physics is not taken. Returns {doc, id}.
 */
export function insertCadPart(doc,partDocument){
 assembly(doc);
 let part=readCadDocument(partDocument);
 if(isAssembly(part))throw new CadRefusal('CAD_SCHEMA','An assembly cannot be inserted as a part definition.',{});
 part=changeCadUnit(part,doc.unit);
 const {doc:next,id}=allocate(doc,'partdef');
 const out={...next,parts:[...doc.parts,{id,name:part.name,next_id:part.next_id,files:part.files,workplanes:part.workplanes,commands:part.commands}]};
 return {doc:validateCadDocument(out),id};
}

/** A copy of a part definition under a new ID, to edit one instance's part apart from the others
 * (section 8). Returns {doc, id}. */
export function duplicateCadPart(doc,part){
 assembly(doc);
 const p=partOf(doc,part);
 const {doc:next,id}=allocate(doc,'partdef');
 const at=doc.parts.indexOf(p)+1;
 const parts=[...doc.parts.slice(0,at),{...structuredClone(p),id},...doc.parts.slice(at)];
 return {doc:validateCadDocument({...next,parts}),id};
}

// ---- instances ---------------------------------------------------------------------------------------
/** A new instance of a part definition, at the given placement or the identity (section 8). Returns
 * {doc, id}. Its name and placement are written only when given. */
export function addCadInstance(doc,{part,name,placement}={}){
 assembly(doc);
 partOf(doc,part);
 const {doc:next,id}=allocate(doc,'inst');
 const x={id,...(name===undefined?{}:{name}),part,...(placement===undefined?{}:{placement:structuredClone(placement)})};
 return {doc:validateCadDocument({...next,instances:[...doc.instances,x]}),id};
}

/**
 * The direct referrers of an instance (section 6), in document order: constraints and conditions by
 * their IDs, body entries by their body text, interfaces by their contact tag (the pair in body
 * order), studies (sweeps of an instance body's entry) by their IDs.
 */
function instanceDependents(doc,id){
 const mine=ref=>ownerOf(ref)===id,order=cadAssemblyBodies(doc);
 const tag=pair=>'~'+[...pair].sort((a,b)=>order.indexOf(a)-order.indexOf(b)).join('|');
 return [
  ...doc.constraints.filter(c=>c.kind==='fixed'?c.instance===id:c.faces.some(mine)).map(c=>c.id),
  ...doc.bodies.filter(b=>mine(b.body)).map(b=>b.body),
  ...doc.interfaces.filter(x=>x.bodies.some(mine)).map(x=>tag(x.bodies)),
  ...doc.conditions.filter(c=>c.faces.some(mine)||c.unresolved.some(u=>mine(u.face))).map(c=>c.id),
  ...doc.studies.filter(x=>x.kind==='sweep'&&x.parameter.kind==='body'&&mine(x.parameter.body)).map(x=>x.id),
 ];
}
/** `out`, an assembly edit's result, with each study's `bodies` kept to its instance bodies (version 16 section
 * 18.1, keepStudyBodies): {doc, studies}, `studies` the notice entries ([] when no study lost an entry). */
function keptStudies(out){
 const kept=keepStudyBodies(out.studies,new Set(cadAssemblyBodies(out)));
 return {doc:kept.studies===out.studies?out:{...out,studies:kept.studies},studies:kept.removed};
}
/** Delete an instance; refused while anything names it (section 6). A study's `bodies` does not hold it: its entries
 * of the instance are dropped, and a list left empty goes, with the notice (version 16 section 18.1). */
export function deleteCadInstance(doc,id){
 assembly(doc);
 const i=doc.instances.indexOf(instanceOf(doc,id));
 const dependents=instanceDependents(doc,id);
 if(dependents.length)throw new CadRefusal('CAD_FEATURE_IN_USE',`${id} is used by ${dependents.join(', ')}.`,{instance:id,dependents});
 const {doc:out,studies}=keptStudies({...doc,instances:doc.instances.filter((_,k)=>k!==i)});
 return studies.length?withNotice(validateCadDocument(out),{studies}):validateCadDocument(out);
}

/** Delete a part definition; refused while an instance or a body entry names it (section 6). */
export function deleteCadPart(doc,part){
 assembly(doc);
 partOf(doc,part);
 const dependents=[...doc.instances.filter(x=>x.part===part).map(x=>x.id),...doc.bodies.filter(b=>ownerOf(b.body)===part).map(b=>b.body)];
 if(dependents.length)throw new CadRefusal('CAD_FEATURE_IN_USE',`${part} is used by ${dependents.join(', ')}.`,{part,dependents});
 return validateCadDocument({...doc,parts:doc.parts.filter(p=>p.id!==part)});
}

/**
 * Give an instance another part definition (section 6). The kernel gives no history between two part
 * definitions, so every reference of the instance in conditions and constraints becomes unresolved with
 * the reason `replaced` and `part` the old part definition; its candidate is the same reference text
 * when `references` (the new part definition's resolved face references, from the worker's reply) holds
 * it, else none. Nothing is put on a face of the new part without the user's choice. Body entries and
 * interfaces of the instance, and the entries of study `bodies` lists (version 16 section 18.1), stay when the new part definition has a body of the same ID and are dropped
 * otherwise, in the same step; the notice lists them and the unresolved references.
 * The instance's `source` (version 16 section 4.2.4) is removed: it no longer reads the file's occurrence.
 */
// version 16 section 4.2.4: an instance given another part definition is no longer the file's occurrence
const withoutSource=({source,...x})=>x;
export function replaceCadInstancePart(doc,id,part,references=null){
 assembly(doc);
 const x=instanceOf(doc,id);partOf(doc,part);
 if(x.part===part)return doc;
 const old=x.part,known=new Set(references??[]);
 const bodies=new Set(cadPartBodies(cadPartDocument(doc,partOf(doc,part))));
 const mine=ref=>ownerOf(ref)===id;
 const item=face=>{const rest=cadQualified(face)[1];return {face,reason:'replaced',candidates:known.has(rest)?[face]:[],part:old};};
 const unresolved=[];
 const conditions=doc.conditions.map(c=>{
  if(!c.faces.some(mine)&&!c.unresolved.some(u=>mine(u.face)))return c;
  const moved=c.faces.filter(mine);unresolved.push(...moved);
  return {...c,faces:c.faces.filter(f=>!mine(f)),unresolved:[...c.unresolved.filter(u=>!mine(u.face)),
   ...c.unresolved.filter(u=>mine(u.face)).map(u=>item(u.face)),...moved.map(item)]};
 });
 const constraints=doc.constraints.map(c=>{
  if(c.kind==='fixed'||!c.faces.some(mine))return c;
  const items=[...(c.unresolved??[]).filter(u=>!mine(u.face)),...c.faces.filter(mine).map(item)];
  unresolved.push(...c.faces.filter(mine));
  return {...c,unresolved:items};
 });
 const keeps=ref=>!mine(ref)||bodies.has(cadQualified(ref)[1]);
 const droppedBodies=doc.bodies.filter(b=>!keeps(b.body)).map(b=>b.body);
 const droppedInterfaces=doc.interfaces.filter(i=>!i.bodies.every(keeps)).map(i=>i.bodies);
 const {doc:out,studies}=keptStudies({...doc,instances:doc.instances.map(y=>y.id===id?withoutSource({...y,part}):y),constraints,conditions,
  bodies:doc.bodies.filter(b=>keeps(b.body)),interfaces:doc.interfaces.filter(i=>i.bodies.every(keeps))});
 return withNotice(validateCadDocument(out),{unresolved,bodies:droppedBodies,interfaces:droppedInterfaces,...(studies.length?{studies}:{})});
}

/**
 * Replace the text of a part definition's STEP file (stage 7c section 1.4): the part edit
 * `editCadPart(doc, part, d => replaceCadFile(d, file, entry))`, `file` the ID within that part
 * definition. When the new text renumbers a solid and an import is remapped, every condition and
 * constraint face of that import on each instance of the part (`<instance>:<body>/<import>/face/<n>`)
 * becomes unresolved (`deleted`), and the notice lists `remapped` [{import, from, to}] beside the part
 * edit's own keys.
 */
export function replaceCadPartFile(doc,part,file,entry){
 assembly(doc);
 let inner=null;
 const next=editCadPart(doc,part,d=>(inner=replaceCadFile(d,file,entry)));
 const remapped=cadOperationNotice(inner)?.remapped??[];
 // version 16 section 4.3: the names and colours the part's replacement kept or filled, beside the part edit's own keys
 const shown=Object.fromEntries(['appearance','filled'].filter(k=>cadOperationNotice(inner)?.[k]).map(k=>[k,cadOperationNotice(inner)[k]]));
 if(!remapped.length)return Object.keys(shown).length?markCadOperationNotice(next,{...(cadOperationNotice(next)??{}),...shown}):next;
 const ids=new Set(remapped.map(r=>r.import));
 const commands=partOf(doc,part).commands.filter(c=>ids.has(c.id)).map(c=>({id:c.id,body:c.body}));
 const owners=doc.instances.filter(x=>x.part===part).map(x=>x.id);
 const out=validateCadDocument(cadRemapEffects(next,commands,{owners}));
 return markCadOperationNotice(out,{...(cadOperationNotice(next)??{}),...shown,remapped});
}

// ---- constraints that need no solve --------------------------------------------------------------------
/** Delete an assembly constraint (section 8). Nothing moves: the stored placements stay. */
export function deleteCadConstraint(doc,id){
 assembly(doc);
 if(!doc.constraints.some(c=>c.id===id))refuseUnknown('constraint',id);
 return validateCadDocument({...doc,constraints:doc.constraints.filter(c=>c.id!==id)});
}

/**
 * Put item `index` of a constraint's `unresolved` list on `face` (section 8), as resolveItem does for a
 * condition: the reference the item names is replaced in place by `face`, a face of the same instance,
 * and the item is removed. An empty list is not written.
 */
export function resolveCadConstraintItem(doc,id,index,face){
 assembly(doc);
 const c=doc.constraints.find(x=>x.id===id)??refuseUnknown('constraint',id);
 const item=(c.unresolved??[])[index];
 if(!item)throw new CadRefusal('CAD_ID_UNKNOWN',`Constraint ${id} has no unresolved item ${index}.`,{id,index});
 if(typeof face!=='string'||ownerOf(face)!==ownerOf(item.face))
  throw new CadRefusal('CAD_REF_UNRESOLVED','Choose a face of the same instance.',{id,index,face});
 const rest=c.unresolved.filter((_,k)=>k!==index);
 const {unresolved,...bare}=c;
 const next={...bare,faces:c.faces.map(f=>f===item.face?face:f),...(rest.length?{unresolved:rest}:{})};
 return validateCadDocument({...doc,constraints:doc.constraints.map(x=>x.id===id?next:x)});
}

// ---- editing a part definition -------------------------------------------------------------------------
/**
 * Apply `operation`, a function from a part document to a part document (an editing operation of
 * versions 4 to 12), to a part definition (section 8): its geometry changes in place, so every instance
 * of it changes. Body entries, interfaces and study `bodies` entries (version 16 section 18.1) of bodies the part no longer makes are dropped in the same
 * step, on the part definition and on every instance; the notice lists them and the instances. The
 * conditions and constraint faces follow when the worker's change record arrives
 * (applyCadPartChangeRecord).
 */
export function editCadPart(doc,part,operation){
 assembly(doc);
 const p=partOf(doc,part);
 const before=cadPartDocument(doc,p);
 const after=operation(structuredClone(before));
 if(!after||isAssembly(after))throw new CadRefusal('CAD_SCHEMA','A part edit returns a part document.',{part});
 validateCadDocument(after);
 if(after.unit!==doc.unit)throw new CadRefusal('CAD_UNIT','A part edit keeps the assembly unit; change the unit of the assembly.',{part});
 const next={...p,name:after.name,next_id:after.next_id,files:after.files,workplanes:after.workplanes,commands:after.commands};
 const live=new Set(cadPartBodies(after));
 const instances=doc.instances.filter(x=>x.part===part).map(x=>x.id);
 const ofPart=ref=>{const [o,b]=cadQualified(ref);return (o===part||instances.includes(o))&&!live.has(b);};
 const droppedBodies=doc.bodies.filter(b=>ofPart(b.body)).map(b=>b.body);
 const droppedInterfaces=doc.interfaces.filter(i=>i.bodies.some(ofPart)).map(i=>i.bodies);
 const {doc:out,studies}=keptStudies({...doc,parts:doc.parts.map(x=>x.id===part?next:x),bodies:doc.bodies.filter(b=>!ofPart(b.body)),
  interfaces:doc.interfaces.filter(i=>!i.bodies.some(ofPart))});
 return withNotice(validateCadDocument(out),{instances,bodies:droppedBodies,interfaces:droppedInterfaces,...(studies.length?{studies}:{})});
}

/**
 * The document after a part definition's topology change (section 6): `after` with the conditions and
 * constraint faces of `before` carried through `changes`, the change record of the part definition
 * (version 5 section 7), applied to every instance of it with each reference qualified by that instance.
 * Conditions follow the transfer rule of version 4 section 6 (transferConditions); a constraint keeps its
 * two faces in place: a face with one successor whose parents are all that face takes it, any other
 * changed face becomes an item of `unresolved` (deleted, split or merge with its candidates). This is the
 * one path that moves a condition or a constraint onto a face of an assembly.
 */
export function applyCadPartChangeRecord(before,after,part,changes){
 assembly(after);
 const instances=after.instances.filter(x=>x.part===part).map(x=>x.id);
 const qualified=instances.flatMap(i=>changes.map(({from,to})=>({from:from.map(r=>qualify(i,r)),to:to.map(r=>qualify(i,r))})));
 const conditions=transferConditions(before.conditions,qualified);
 const successors=new Map(),parents=new Map();
 for(const {from,to} of qualified)for(const old of from){
  if(!successors.has(old))successors.set(old,new Set());
  for(const name of to){successors.get(old).add(name);if(!parents.has(name))parents.set(name,new Set());parents.get(name).add(old);}
 }
 const unnamed=ref=>cadQualified(ref)[1].startsWith('?');
 const constraints=before.constraints.map(c=>{
  if(c.kind==='fixed')return c;
  const faces=[],items=[];
  for(const f of c.faces){
   if(!successors.has(f)){faces.push(f);continue;}
   const next=[...successors.get(f)];
   if(next.length===1&&!unnamed(next[0])&&[...parents.get(next[0])].every(p=>p===f)){faces.push(next[0]);continue;}
   faces.push(f);
   items.push({face:f,reason:!next.length?'deleted':next.length>1?'split':'merge',candidates:next.filter(r=>!unnamed(r))});
  }
  const carried=(c.unresolved??[]).map(u=>({...u,candidates:[...new Set(u.candidates.flatMap(r=>successors.has(r)?[...successors.get(r)]:[r]))].filter(r=>!unnamed(r))}));
  const all=[...carried,...items];
  const {unresolved,...bare}=c;
  return {...bare,faces,...(all.length?{unresolved:all}:{})};
 });
 return validateCadDocument({...after,conditions,constraints});
}

// ---- placements and the constraint solve (section 5) ----------------------------------------------------
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const scale=(a,k)=>[a[0]*k,a[1]*k,a[2]*k];
const norm=a=>Math.sqrt(dot(a,a));
const unit=a=>scale(a,1/norm(a));
const apply=(R,v)=>[dot(R[0],v),dot(R[1],v),dot(R[2],v)];
const compose=(A,B)=>A.map(row=>[0,1,2].map(j=>row[0]*B[0][j]+row[1]*B[1][j]+row[2]*B[2][j]));
const IDENTITY=[[1,0,0],[0,1,0],[0,0,1]];
const DEG=Math.PI/180;
/**
 * The rotation matrix of a turn by `deg` degrees about `axis` (right-handed). A whole multiple of 90°
 * about x, y or z gives entries of exactly 0, 1 or -1, as the worker builds them (section 4).
 */
function rotation(axis,deg){
 const [x,y,z]=unit(axis);
 const quarter=deg%90===0&&[x,y,z].filter(v=>v===0).length===2;
 const c=quarter?[1,0,-1,0][(deg/90)%4]:Math.cos(deg*DEG),s=quarter?[0,1,0,-1][(deg/90)%4]:Math.sin(deg*DEG),C=1-c;
 return [[c+x*x*C,x*y*C-z*s,x*z*C+y*s],[y*x*C+z*s,c+y*y*C,y*z*C-x*s],[z*x*C-y*s,z*y*C+x*s,c+z*z*C]];
}
/** {R, t} of a stored placement (section 4). */
function transformOf(x){
 const pl=x.placement??{};
 return {R:pl.rotation?rotation(pl.rotation.axis,pl.rotation.angle):IDENTITY,t:pl.translation?[...pl.translation]:[0,0,0]};
}
/** The placement written for {R, t}: the identity's fields left out, the angle in (0, 180], at 180 the
 * axis's first nonzero component positive (section 4). */
function placementOf({R,t}){
 const out={};
 if(t.some(v=>v!==0))out.translation=t.map(v=>v===0?0:v);
 // angle from both the skew part (2 sin θ · axis) and the trace (1 + 2 cos θ), stable at 0 and at 180°
 const w=[R[2][1]-R[1][2],R[0][2]-R[2][0],R[1][0]-R[0][1]];
 const c=(R[0][0]+R[1][1]+R[2][2]-1)/2,s=norm(w)/2,theta=Math.atan2(s,c);
 // within 1e-9 rad of the identity: no rotation is written (section 15)
 if(!(theta>1e-9))return out;
 let axis;
 // the skew part gives the axis except near a half turn, where it vanishes with sin θ
 if(c>=0||s>1e-6)axis=unit(w);
 else{
  // near a half turn the skew part vanishes: R + Rᵀ = 2 cos θ I + 2 (1 − cos θ) n nᵀ, so n is a column of
  // (R + Rᵀ − 2 cos θ I) / (2 (1 − cos θ)), taken at its largest diagonal entry; its sign follows the skew part
  const M=[0,1,2].map(i=>[0,1,2].map(j=>((R[i][j]+R[j][i])/2-(i===j?c:0))/(1-c)));
  const k=[0,1,2].reduce((m,j)=>M[j][j]>M[m][m]?j:m,0);
  axis=unit([0,1,2].map(j=>M[j][k]/Math.sqrt(M[k][k])));
  if(dot(axis,w)<0)axis=scale(axis,-1);
 }
 let angle=theta/DEG;
 // within 1e-9 rad of a half turn: 180°, the axis's first nonzero component positive (section 4)
 if(Math.PI-theta<=1e-9){angle=180;if(!(axis.find(v=>v!==0)>0))axis=scale(axis,-1);}
 out.rotation={axis:axis.map(v=>v===0?0:v),angle};
 return out;
}
/** The placement written for a rigid motion {R (3×3 rows), t (mm)}: the identity's fields left out, a turn
 * within 1e-9 rad of none written as none and one within 1e-9 rad of a half turn as 180° (sections 4 and 15).
 * Exported for the tests. */
export const cadPlacementOfMotion=(R,t)=>placementOf({R,t});
/** The smallest rotation taking unit `a` to unit `b`; at exactly 180° about normalize(a × e), e the
 * coordinate axis least aligned with a (the first on a tie). */
function turnBetween(a,b){
 const c=dot(a,b),w=cross(a,b);
 if(norm(w)===0&&c>0)return IDENTITY;
 if(norm(w)===0){
  const k=[0,1,2].reduce((m,j)=>Math.abs(a[j])<Math.abs(a[m])?j:m,0),e=[0,0,0];e[k]=1;
  return rotation(unit(cross(a,e)),180);
 }
 return rotation(w,Math.atan2(norm(w),c)/DEG);
}
/** A turn {R, t} of a placement about a fixed point p. */
const turnAbout=({R,t},Q,p)=>({R:compose(Q,R),t:add(apply(Q,sub(t,p)),p)});

/**
 * The face tables a solve reads: from a protocol 9 reply (or its `bodies`), each face with a plane's or
 * axis's `geometry` in its part definition's coordinates, by qualified reference.
 */
function faceGeometry(faceTables){
 const bodies=Array.isArray(faceTables)?faceTables:faceTables?.bodies;
 if(!Array.isArray(bodies))throw new CadRefusal('CAD_SCHEMA','The constraint solve needs the worker\'s face tables.',{});
 const out=new Map();
 for(const b of bodies)for(const f of b.face_table??[]){
  if(!f.geometry||typeof f.reference!=='string')continue;
  const ref=cadQualified(f.reference)[0]?f.reference:`${b.instance}:${f.reference}`;
  out.set(ref,{surface:f.surface,...f.geometry});
 }
 return out;
}
/** The geometry of a constraint face, refused when its surface does not suit the kind (section 5). */
function faceOf(geometry,c,face){
 const g=geometry.get(face);
 const fits=c.kind==='mate'?g?.surface==='plane'&&g.normal:(g?.surface==='cylinder'||g?.surface==='cone')&&g.axis;
 if(!fits)throw new CadRefusal('CAD_ASSEMBLY_FACE',`Face ${face} of ${c.id} does not suit a ${c.kind} constraint.`,
  {constraint:c.id,face,surface:g?.surface??'other'});
 return g;
}
/** A face's plane or axis placed by {R, t}. */
const placed=(g,T)=>g.normal?{point:add(apply(T.R,g.point_mm),T.t),normal:apply(T.R,g.normal)}
 :{point:add(apply(T.R,g.axis_point_mm),T.t),axis:apply(T.R,g.axis)};

/** The residuals of a constraint for given transforms (section 5): {mm, deg}. */
function residual(c,ga,gb,Ta,Tb){
 const a=placed(ga,Ta),b=placed(gb,Tb);
 if(c.kind==='mate'){
  const angle=Math.acos(Math.max(-1,Math.min(1,-dot(unit(b.normal),unit(a.normal)))))/DEG;
  return {mm:Math.abs(dot(sub(b.point,a.point),unit(a.normal))-(c.offset??0)),deg:angle};
 }
 const d=unit(a.axis),w=sub(b.point,a.point),off=sub(w,scale(d,dot(w,d)));
 const angle=Math.acos(Math.min(1,Math.abs(dot(unit(b.axis),d))))/DEG;
 return {mm:norm(off),deg:angle};
}
/** Move the instance of `moving` (side 0 or 1 of the constraint) so that the constraint holds, by the
 * closed forms of section 5. */
function place(c,ga,gb,Ta,Tb,moving){
 const [g,T,gr,Tr]=moving===1?[gb,Tb,ga,Ta]:[ga,Ta,gb,Tb];
 const m=placed(g,T),r=placed(gr,Tr);
 if(c.kind==='mate'){
  const Q=turnBetween(unit(m.normal),scale(unit(r.normal),-1));
  let next=turnAbout(T,Q,m.point);
  const pm=placed(g,next).point,offset=c.offset??0;
  // faces [a, b]: (p_b - p_a)·n_a = offset
  if(moving===1){const n=unit(r.normal);next={...next,t:add(next.t,scale(n,offset-dot(sub(pm,r.point),n)))};}
  else{const n=unit(r.normal);next={...next,t:add(next.t,scale(n,dot(r.point,n)+offset-dot(pm,n)))};}
  return next;
 }
 const d=unit(r.axis),dm=unit(m.axis),target=dot(dm,d)>=0?d:scale(d,-1);
 let next=turnAbout(T,turnBetween(dm,target),m.point);
 const w=sub(placed(g,next).point,r.point);
 return {...next,t:sub(next.t,sub(w,scale(d,dot(w,d))))};
}
/** The rows a constraint puts on the twist [v, ω] of its moving instance about the point o (section 5). */
function rows(c,g,T,o){
 if(c.kind==='fixed')return [[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]];
 const m=placed(g,T);
 const n=unit(m.normal??m.axis),k=[0,1,2].reduce((q,j)=>Math.abs(n[j])<Math.abs(n[q])?j:q,0),e=[0,0,0];e[k]=1;
 const e1=unit(cross(n,e)),e2=cross(n,e1),arm=sub(m.point,o);
 const point=d=>[...d,...cross(arm,d)],turn=d=>[0,0,0,...d];
 return c.kind==='mate'?[point(n),turn(e1),turn(e2)]:[point(e1),point(e2),turn(e1),turn(e2)];
}
/** The rank of a set of 6-vectors, by elimination with a tolerance relative to the largest entry. */
function reduce(list){
 const m=list.map(r=>[...r]),out=[];
 const tol=1e-9*Math.max(1,...m.flat().map(Math.abs));
 let row=0;
 for(let col=0;col<6&&row<m.length;col++){
  let p=row;for(let i=row+1;i<m.length;i++)if(Math.abs(m[i][col])>Math.abs(m[p][col]))p=i;
  if(Math.abs(m[p][col])<=tol)continue;
  [m[row],m[p]]=[m[p],m[row]];
  const piv=m[row][col];for(let j=0;j<6;j++)m[row][j]/=piv;
  for(let i=0;i<m.length;i++)if(i!==row&&m[i][col]!==0){const f=m[i][col];for(let j=0;j<6;j++)m[i][j]-=f*m[row][j];}
  out.push(col);row++;
 }
 return {rank:row,rref:m.slice(0,row),pivots:out};
}
/**
 * The free motions of an instance: a basis of the null space of its rows, in the form of version 11
 * section 9 (translations along x, y or z, rotations about a line through point_mm, else other). The
 * basis is in row echelon form with the turns first (rx, ry, rz, then tx, ty, tz), so that each free
 * turn is one motion about its own line; a motion with a turn is scaled to a unit turn, one without to a
 * unit translation. `o` is the point the twists are taken about; point_mm is the point of a line nearest
 * to it. The motions are listed translations first, then turns, then any other, each group in basis order.
 */
function freeMotions(list,o){
 const {rref,pivots}=reduce(list),free=[0,1,2,3,4,5].filter(j=>!pivots.includes(j));
 const basis=free.map(f=>{const v=[0,0,0,0,0,0];v[f]=1;rref.forEach((r,i)=>{v[pivots[i]]=-r[f];});return v;});
 const turnsFirst=v=>[...v.slice(3),...v.slice(0,3)];
 const canon=reduce(basis.map(turnsFirst)).rref.map(turnsFirst).map(v=>{
  const w=norm(v.slice(3)),len=w>1e-12?w:norm(v.slice(0,3));return v.map(x=>x/len);});
 const axes=['x','y','z'],clean=v=>v.map(x=>Math.abs(x)<1e-12?0:x);
 const rank={translation:0,rotation:1,other:2};
 return canon.map(v=>{
  const lin=clean(v.slice(0,3)),ang=clean(v.slice(3));
  const which=d=>{const k=d.findIndex(x=>x!==0);return d.filter(x=>x!==0).length===1&&Math.abs(d[k])===1?k:-1;};
  if(norm(ang)===0&&which(lin)>=0)return {kind:'translation',axis:axes[which(lin)]};
  // v = ω × (o - q) for a turn about the line through q: q = o + ω × v / |ω|²
  if(norm(ang)>0&&Math.abs(dot(lin,ang))<=1e-12&&which(ang)>=0)
   return {kind:'rotation',axis:axes[which(ang)],point_mm:add(o,scale(cross(ang,lin),1/dot(ang,ang))).map(x=>x===0?0:x)};
  return {kind:'other',rotation:ang,translation_mm:lin};
 }).map((m,i)=>[m,i]).sort((p,q)=>rank[p[0].kind]-rank[q[0].kind]||p[1]-q[1]).map(([m])=>m);
}

/**
 * Solve the kept constraints in document order (section 5): `fixed` grounds an instance; a `mate` or
 * `concentric` moves the instance not yet placed onto the one already placed by the closed forms above,
 * passes repeating until no constraint is left that ties a placed instance to one not placed (an island
 * without a placed instance takes its first instance as placed where it stands). A constraint whose rows
 * add no rank is redundant when it holds and conflicting when not; a move that breaks a kept constraint
 * of the moved instance is conflicting and is not made; a constraint that already holds moves nothing. Returns {transforms, diagnostics}.
 */
function solve(doc,faceTables){
 const geometry=faceGeometry(faceTables);
 const T=new Map(doc.instances.map(x=>[x.id,transformOf(x)]));
 const placedIds=new Set(),kept=new Map(doc.instances.map(x=>[x.id,[]])),conflicting=[],redundant=[];
 const pending=doc.constraints.filter(c=>!(c.unresolved??[]).length);
 const sizes=[1,...doc.instances.flatMap(x=>T.get(x.id).t.map(Math.abs))];
 for(const g of geometry.values())sizes.push(...(g.point_mm??g.axis_point_mm??[]).map(Math.abs));
 const size=Math.max(...sizes),tolMm=1e-9*size,tolDeg=1e-9/DEG;
 const holds=(c,ids)=>{
  if(c.kind==='fixed')return true;
  const ga=faceOf(geometry,c,c.faces[0]),gb=faceOf(geometry,c,c.faces[1]);
  const r=residual(c,ga,gb,T.get(ids[0]),T.get(ids[1]));
  return r.mm<=tolMm&&r.deg<=tolDeg;
 };
 const ownersOf=c=>c.kind==='fixed'?[c.instance]:c.faces.map(ownerOf);
 const rowsFor=(c,id)=>{
  const o=T.get(id).t;
  if(c.kind==='fixed')return rows(c,null,null,o);
  const k=ownersOf(c).indexOf(id);
  return rows(c,faceOf(geometry,c,c.faces[k]),T.get(id),o);
 };
 const rankOf=id=>reduce(kept.get(id).flatMap(([c])=>rowsFor(c,id))).rank;
 const keep=(c,id)=>kept.get(id).push([c]);
 let left=[...pending];
 while(left.length){
  let progress=false;
  for(const c of [...left]){
   const ids=ownersOf(c);
   if(c.kind==='fixed'){
    left=left.filter(x=>x!==c);progress=true;
    if(rankOf(ids[0])===6)redundant.push(c.id);else{keep(c,ids[0]);placedIds.add(ids[0]);}
    continue;
   }
   const [a,b]=ids,pa=placedIds.has(a),pb=placedIds.has(b);
   if(!pa&&!pb)continue;
   left=left.filter(x=>x!==c);progress=true;
   const moving=pa&&pb?(rankOf(b)<6?1:rankOf(a)<6?0:1):pb?0:1,id=ids[moving];
   const before=rankOf(id),grows=reduce([...kept.get(id).flatMap(([x])=>rowsFor(x,id)),...rowsFor(c,id)]).rank>before;
   if(!grows){(holds(c,ids)?redundant:conflicting).push(c.id);continue;}
   const ga=faceOf(geometry,c,c.faces[0]),gb=faceOf(geometry,c,c.faces[1]);
   const previous=T.get(id);
   // a constraint that already holds leaves its instance where it is, so a solved document solves to itself
   if(!holds(c,ids))T.set(id,place(c,ga,gb,T.get(a),T.get(b),moving));
   if(!kept.get(id).every(([x])=>holds(x,ownersOf(x)))){T.set(id,previous);conflicting.push(c.id);continue;}
   keep(c,id);placedIds.add(a);placedIds.add(b);
  }
  if(!progress){
   const c=left[0];
   placedIds.add(ownersOf(c)[0]);
  }
 }
 const free=[];let dof=0;
 for(const x of [...doc.instances].sort((p,q)=>p.id<q.id?-1:p.id>q.id?1:0)){
  const list=kept.get(x.id).flatMap(([c])=>rowsFor(c,x.id)),n=6-reduce(list).rank;
  dof+=n;
  if(n)free.push({instance:x.id,degrees_of_freedom:n,motions:freeMotions(list,T.get(x.id).t)});
 }
 const order=id=>doc.constraints.findIndex(c=>c.id===id),sorted=l=>[...l].sort((p,q)=>order(p)-order(q));
 return {transforms:T,diagnostics:{degrees_of_freedom:dof,free,conflicting:sorted(conflicting),redundant:sorted(redundant)}};
}

/** The diagnostics of the constraints with the stored placements as the start (section 5), without
 * changing the document: {degrees_of_freedom, free, conflicting, redundant}. */
export function cadAssemblyDiagnostics(doc,faceTables){
 assembly(doc);
 return solve(doc,faceTables).diagnostics;
}
/** Solve the constraints and write the placements found (section 5). Instances the solve does not move
 * keep their placement as written. */
export function solveCadAssembly(doc,faceTables){
 assembly(doc);
 const {transforms}=solve(doc,faceTables);
 const instances=doc.instances.map(x=>{
  const was=transformOf(x),now=transforms.get(x.id);
  if(JSON.stringify(was)===JSON.stringify(now))return x;
  const pl=placementOf(now),{placement,...bare}=x;
  return Object.keys(pl).length?{...bare,placement:pl}:bare;
 });
 return validateCadDocument({...doc,instances});
}
/** Set an instance's placement and solve in the same step (section 8): the degrees of freedom its
 * constraints hold are put back and only free motions keep the new value. */
export function setCadPlacement(doc,id,placement,faceTables){
 assembly(doc);
 const x=instanceOf(doc,id),{placement:_,...bare}=x;
 const next=placement&&Object.keys(placement).length?{...bare,placement:structuredClone(placement)}:bare;
 const moved=validateCadDocument({...doc,instances:doc.instances.map(y=>y.id===id?next:y)});
 return solveCadAssembly(moved,faceTables);
}
const CONSTRAINT_ORDER=['id','kind','instance','faces','offset','unresolved'];
/** A new constraint, solved at once (section 8). Returns {doc, id}. */
export function addCadConstraint(doc,fields,faceTables){
 assembly(doc);
 const {doc:next,id}=allocate(doc,'ac');
 const c=ordered({...fields,id},CONSTRAINT_ORDER);
 const added=validateCadDocument({...next,constraints:[...doc.constraints,c]});
 return {doc:solveCadAssembly(added,faceTables),id};
}
/** Change a mate's offset (section 8), solved at once; an offset of 0 is not written. */
export function editCadConstraint(doc,id,{offset},faceTables){
 assembly(doc);
 const c=doc.constraints.find(x=>x.id===id)??refuseUnknown('constraint',id);
 if(c.kind!=='mate')throw new CadRefusal('CAD_SCHEMA','Only a mate has an offset.',{constraint:id});
 const {offset:_,...bare}=c;
 const next=ordered(offset===0||offset===undefined?bare:{...bare,offset},CONSTRAINT_ORDER);
 const edited=validateCadDocument({...doc,constraints:doc.constraints.map(x=>x.id===id?next:x)});
 return solveCadAssembly(edited,faceTables);
}

// ---- contacts ------------------------------------------------------------------------------------------
/**
 * The tolerances of stage 7c section 1.2 (docs/packages/simcase/cad_stage7c.md): a patch after a change
 * matches a patch before when its centroid lies within max(centroid_rel × d, centroid_mm) (d the larger
 * bounding-box diagonal of its two bodies after the change), its normal within normal_rad (opposite
 * when the body order flipped) and its area within a factor area_ratio. Starting values: a value moves
 * only in a change of its own, with its reason.
 */
export const CAD_CONTACT_MATCH=Object.freeze({centroid_rel:1e-3,centroid_mm:1e-3,normal_rad:1e-3,area_ratio:2});

const contactTag=(a,b)=>`~${a}|${b}`;
const vsub=(p,q)=>p.map((v,i)=>v-q[i]);
const vdot=(p,q)=>p[0]*q[0]+p[1]*q[1]+p[2]*q[2];
const vcross=(p,q)=>[p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]];
const vnorm=p=>Math.hypot(p[0],p[1],p[2]);
/** The angle between two directions, accurate near 0 and near π (atan2 of |u×v| and u·v). */
const angleOf=(u,v)=>Math.atan2(vnorm(vcross(u,v)),vdot(u,v));
const finite3=v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite);

/** The bounding-box diagonal of each body of a reply, by its ID (`measure.bbox`). */
function diagonals(reply){
 const out=new Map();
 for(const b of reply?.bodies??[]){const box=b?.measure?.bbox;
  if(finite3(box?.min)&&finite3(box?.max))out.set(b.id,vnorm(vsub(box.max,box.min)));}
 return out;
}
/**
 * The patches of a reply's touching pairs (section 1.1): one per entry of a pair's `patches` (protocol
 * 10), each {pair, bodies, owners, area, centroid, normal, surface}; a pair of an earlier protocol has
 * one patch with no geometry, matched by its body IDs alone (version 13).
 */
function patchesOf(reply){
 const out=[];
 (reply?.contacts??[]).forEach((c,k)=>{
  const bodies=[...c.bodies],owners=bodies.map(b=>cadQualified(b)[0]??'');
  const ps=Array.isArray(c.patches)?c.patches:null;
  if(!ps){out.push({pair:k,bodies,owners,area:c.area_mm2,geometry:false});return;}
  for(const p of ps)out.push({pair:k,bodies,owners,area:p.area_mm2,centroid:p.centroid_mm,normal:p.normal,surface:p.surface,geometry:true});
 });
 return out;
}
/**
 * Whether patch q (after) matches patch p (before) under section 1.2, the diagonals of the bodies after
 * the change in `d`. A cylinder's normal is its axis and matches up to sign; a patch with no normal (a
 * closed curved patch) skips criterion 4, and matches only another with none. Patches without geometry
 * (an earlier protocol) match when their body IDs are the same pair.
 */
export function cadContactPatchesMatch(p,q,d,tol=CAD_CONTACT_MATCH){
 if(!p.geometry||!q.geometry)return p.bodies[0]===q.bodies[0]&&p.bodies[1]===q.bodies[1];
 const same=p.owners[0]===q.owners[0]&&p.owners[1]===q.owners[1];
 const flipped=p.owners[0]===q.owners[1]&&p.owners[1]===q.owners[0];
 if(!same&&!flipped)return false;
 if(p.surface!==q.surface)return false;
 if(![p.centroid,q.centroid].every(finite3))return false;
 if(!(p.area>0&&q.area>0))return false;
 const size=Math.max(d.get(q.bodies[0])??0,d.get(q.bodies[1])??0);
 if(!(vnorm(vsub(q.centroid,p.centroid))<=Math.max(tol.centroid_rel*size,tol.centroid_mm)))return false;
 const ratio=q.area/p.area;
 if(!(ratio>=1/tol.area_ratio&&ratio<=tol.area_ratio))return false;
 // a curved patch whose mean normal cancels has none (section 1.1): criterion 4 does not apply to it
 if(p.normal===null||q.normal===null)return p.normal===q.normal;
 if(!finite3(p.normal)||!finite3(q.normal))return false;
 const t=angleOf(p.normal,q.normal);
 // a cylinder's normal is its axis, of either sign
 if(p.surface==='cylinder')return Math.min(t,Math.PI-t)<=tol.normal_rad;
 // within one instance both orders are possible: either reading may hold
 return (same&&t<=tol.normal_rad)||(flipped&&Math.PI-t<=tol.normal_rad);
}

/**
 * The contact pairs before and after a change (stage 7c sections 1.2 and 1.3), from the worker's replies
 * before and after it. `scope` is the set of instances (assembly) the change concerns, or null for every
 * pair (a part document, or a file every instance reads). Returns one row per pair after the change and
 * per pair before that has none, in body order (after first, then before):
 * {before, after, bodies_before, bodies_after, status, area_before_mm2, area_after_mm2}; `before`/`after`
 * are contact tags or null. Statuses: kept, remapped, changed, ambiguous, gone, appeared.
 */
export function cadContactMatch(before,after,{scope=null,tolerances=CAD_CONTACT_MATCH}={}){
 const inScope=p=>scope===null||p.owners.some(o=>scope.has(o));
 const P=patchesOf(before).filter(inScope),Q=patchesOf(after).filter(inScope);
 const pairsBefore=before?.contacts??[],pairsAfter=after?.contacts??[];
 const d=diagonals(after);
 const cand=P.map(p=>Q.flatMap((q,j)=>cadContactPatchesMatch(p,q,d,tolerances)?[j]:[]));
 const back=Q.map(()=>[]);
 cand.forEach((js,i)=>js.forEach(j=>back[j].push(i)));
 // a patch is matched when it and its one candidate have exactly one candidate each
 const partner=cand.map(js=>js.length===1&&back[js[0]].length===1?js[0]:null);
 const ambiguousQ=back.map(is=>is.length>1||is.some(i=>cand[i].length>1));
 // the same two body IDs whichever comes first
 const key=b=>[...b].sort().join('|');
 const area=(list,k)=>{const c=list[k];return Number.isFinite(c?.area_mm2)?c.area_mm2:null;};
 const groups=patches=>{const m=new Map();patches.forEach((p,i)=>{if(!m.has(p.pair))m.set(p.pair,[]);m.get(p.pair).push(i);});
  return [...m].sort((x,y)=>x[0]-y[0]);};
 const byIdsBefore=new Map(pairsBefore.map((c,k)=>[key(c.bodies),k]));
 const rows=[],usedBefore=new Set();
 for(const [k,qs] of groups(Q)){
  const bodies=[...pairsAfter[k].bodies],same=byIdsBefore.get(key(bodies));
  const sources=[...new Set(qs.flatMap(j=>back[j].map(i=>P[i].pair)))].sort((x,y)=>x-y);
  let status,from=null;
  if(qs.some(j=>ambiguousQ[j])){status='ambiguous';from=same??sources[0]??null;}
  else if(sources.length===1&&qs.every(j=>back[j].length===1)
   &&P.every((p,i)=>p.pair!==sources[0]||(partner[i]!==null&&Q[partner[i]].pair===k))){
   from=sources[0];status=key(pairsBefore[from].bodies)===key(bodies)?'kept':'remapped';
  }
  else if(same!==undefined){status='changed';from=same;}
  // part of the pair matches a pair of other IDs: no single carry-over, the user chooses
  else if(sources.length){status='ambiguous';from=sources[0];}
  else status='appeared';
  if(from!==null)usedBefore.add(from);
  rows.push({before:from===null?null:contactTag(...pairsBefore[from].bodies),after:contactTag(...bodies),
   bodies_before:from===null?null:[...pairsBefore[from].bodies],bodies_after:bodies,status,
   area_before_mm2:from===null?null:area(pairsBefore,from),area_after_mm2:area(pairsAfter,k)});
 }
 for(const [k,ps] of groups(P)){
  if(usedBefore.has(k))continue;
  const status=ps.some(i=>cand[i].length)?'ambiguous':'gone';
  rows.push({before:contactTag(...pairsBefore[k].bodies),after:null,bodies_before:[...pairsBefore[k].bodies],bodies_after:null,
   status,area_before_mm2:area(pairsBefore,k),area_after_mm2:null});
 }
 return rows;
}

const samePair=(i,a,b)=>(i.bodies[0]===a&&i.bodies[1]===b)||(i.bodies[0]===b&&i.bodies[1]===a);
/**
 * Apply section 1.3 to `doc` (the document after the change) from the document before it and the two
 * replies: a `separated` entry of a remapped pair is rewritten to the new IDs; every other entry stays as
 * the change left it. Returns {doc, contacts}: the notice's list (section 1.5), each row with `state`, the
 * state the next run will use (`none` for a pair that no longer touches).
 */
export function applyCadContactMatch(docBefore,doc,replyBefore,replyAfter,options={}){
 const rows=cadContactMatch(replyBefore,replyAfter,options);
 let out=doc;
 for(const r of rows){
  if(r.status!=='remapped')continue;
  const was=docBefore.interfaces.some(i=>samePair(i,...r.bodies_before));
  if(!was)continue;
  const interfaces=out.interfaces.filter(i=>!samePair(i,...r.bodies_before));
  const next={...out,interfaces};
  out=interfaces.some(i=>samePair(i,...r.bodies_after))?next
   :{...next,interfaces:[...interfaces,{bodies:[...r.bodies_after],state:'separated'}]};
 }
 if(out!==doc)out=validateCadDocument(out);
 const state=r=>r.after===null?'none':out.interfaces.some(i=>samePair(i,...r.bodies_after))?'separated':'bonded';
 const contacts=rows.map(r=>({before:r.before,after:r.after,status:r.status,state:state(r),
  area_before_mm2:r.area_before_mm2,area_after_mm2:r.area_after_mm2}));
 // section 1.3: `interfaces` lists only the entries dropped for good; one carried to a remapped pair's new
 // IDs is not dropped, so the change's own notice (version 13's drop) no longer lists it
 const carried=new Set(rows.filter(r=>r.status==='remapped').map(r=>[...r.bodies_before].sort().join('|')));
 const notice={...(cadOperationNotice(doc)??{})};
 if(Array.isArray(notice.interfaces)){
  notice.interfaces=notice.interfaces.filter(b=>!carried.has([...b].sort().join('|')));
  if(!notice.interfaces.length)delete notice.interfaces;
 }
 return {doc:out===doc&&!contacts.length?doc:markCadOperationNotice(out===doc?{...doc}:out,{...notice,contacts}),contacts};
}

/**
 * The flags a document carries after a change or a reopen (section 1.5): the notice's `changed` and
 * `ambiguous` rows, and on a reopen (rows null) every `interfaces` entry whose two bodies do not touch in
 * `reply`, as `inert` with state `none`. Each flag is {contact, status, state, bodies}.
 */
export function cadContactFlags(doc,reply,rows=null){
 const flags=[];
 for(const r of rows??[])if(r.status==='changed'||r.status==='ambiguous')
  flags.push({contact:r.after??r.before,status:r.status,state:r.state});
 const touching=new Set((reply?.contacts??[]).map(c=>[...c.bodies].sort().join('|')));
 for(const i of doc.interfaces??[]){
  if(touching.has([...i.bodies].sort().join('|')))continue;
  const tag=contactTag(...i.bodies);
  if(!flags.some(f=>f.contact===tag))flags.push({contact:tag,status:'inert',state:'none'});
 }
 return flags;
}

/**
 * Version 13's view of two replies (section 7), kept for callers that read it: the touching pairs that
 * appeared and those lost, each a pair of qualified body IDs in body order.
 */
export function cadContactNotice(before,after){
 const pairs=reply=>new Map((reply?.contacts??[]).map(c=>{const b=[...c.bodies];return [b.join('|'),b];}));
 const a=pairs(before),b=pairs(after);
 return {appeared:[...b].filter(([k])=>!a.has(k)).map(([,v])=>v),lost:[...a].filter(([k])=>!b.has(k)).map(([,v])=>v)};
}

export {CadDocumentError};
// version 16 section 4.3: replacing the file of an assembly built from it
export {replaceCadAssemblyFile} from './workspace-cad-step-replace.mjs';
