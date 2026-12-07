// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Face selections and fixed-temperature conditions of a version 4 CAD document
// (docs/packages/simcase/cad_document_v4.md, section 6). Every function is pure: it returns a new
// document or throws a CadRefusal and leaves its input untouched. A condition reaches a face only
// through an explicit user operation here or through transferConditions; nothing else assigns one.

/** A refusal with the stable code of contract section 8. Studio words it from code and params. */
export class CadRefusal extends Error{
 constructor(code,message,params={}){super(message);this.name='CadRefusal';this.code=code;this.params=params;}
}

const unique=list=>[...new Set(list)];
const conditionsOf=doc=>doc.conditions||[];

// ---- selection ---------------------------------------------------------------------------------

/** The next face selection after a click. A plain click selects only that face (or clears on
 * empty space); a click with Shift, Ctrl or Cmd adds the face or removes it if already selected. */
export function clickSelection(selection,ref,extend=false){
 if(!extend)return ref?[ref]:[];
 if(!ref)return selection.slice();
 return selection.includes(ref)?selection.filter(r=>r!==ref):[...selection,ref];
}

/** The fixed-temperature condition that holds this face, or null. */
export const conditionOfFace=(doc,ref)=>conditionsOf(doc).find(c=>c.faces.includes(ref))??null;

/** The conditions that block meshing and solving: those with a nonempty unresolved list. */
export const unresolvedConditions=doc=>conditionsOf(doc).filter(c=>c.unresolved.length);

/** Why meshing or solving the current model is blocked before any request: a CadRefusal with
 * CAD_UNRESOLVED (version 4) or a version 1–3 pending temperature, else null. */
export function meshBlock(doc){
 if(doc.version!==4)return doc.pending_temperatures?.length?new CadRefusal('CAD_BOUNDARY_RESELECT','Reselect every unresolved temperature face before solving.'):null;
 try{assertResolved(doc);return null;}catch(e){return e;}
}

/** Whether the model has a face with a fixed temperature (one is needed to solve). */
export const hasFixedTemperature=doc=>doc.version===4?conditionsOf(doc).some(c=>c.faces.length):!!doc.fixed_temperatures?.length;

/** Each face with a fixed temperature, as {face, kelvin}: the faces of every version 4 condition,
 * or the version 1–3 list. */
export const fixedFaces=doc=>doc.version===4?conditionsOf(doc).flatMap(c=>c.faces.map(face=>({face,kelvin:c.kelvin})))
 :doc.fixed_temperatures||[];

/** Throw CAD_UNRESOLVED when any condition is unresolved (meshing, solving and recomputing from the
 * current model). The message names the first such condition and its first unresolved face. */
export function assertResolved(doc){
 const blocked=unresolvedConditions(doc);
 if(!blocked.length)return;
 const c=blocked[0];
 throw new CadRefusal('CAD_UNRESOLVED',
  `Condition ${c.id} (${c.kelvin} K) has an unresolved face ${c.unresolved[0].face}; resolve or delete it before meshing or solving.`,
  {condition:c.id,kelvin:c.kelvin,face:c.unresolved[0].face,count:blocked.length});
}

// ---- identifiers (contract section 2) -----------------------------------------------------------

/** Take `<prefix><next_id>` and advance next_id; an imported ID of that name is skipped, never reused. */
export function takeId(doc,prefix,taken=documentIds(doc)){
 let n=doc.next_id;
 while(taken.has(prefix+n))n++;
 doc.next_id=n+1;taken.add(prefix+n);
 return prefix+n;
}

function documentIds(doc){
 const ids=new Set();
 for(const c of doc.commands){
  ids.add(c.id);if(c.body)ids.add(c.body);
  for(const key of ['points','lines','constraints'])for(const x of c[key]||[])ids.add(x.id);
  for(const child of c.children||[])ids.add(child);
 }
 for(const w of doc.workplanes||[])ids.add(w.id);
 for(const c of conditionsOf(doc))ids.add(c.id);
 return ids;
}

// ---- the transfer rule (contract section 6) -----------------------------------------------------

function changeMaps(changes){
 const successors=new Map(),parents=new Map();
 for(const {from,to} of changes){
  for(const old of from){
   if(!successors.has(old))successors.set(old,new Set());
   for(const name of to){
    successors.get(old).add(name);
    if(!parents.has(name))parents.set(name,new Set());
    parents.get(name).add(old);
   }
  }
 }
 return {successors,parents};
}

/** Apply one change record to a list of conditions with rules 1–5 of section 6. `exists`, when
 * given, says whether a reference is a current resolved face; unresolved candidates for which it
 * returns false are dropped. Returns new condition objects; the input is not modified. */
export function transferConditions(conditions,changes,{exists=null}={}){
 const {successors,parents}=changeMaps(changes);
 const live=ref=>!exists||exists(ref);
 return conditions.map(c=>{
  const own=new Set(c.faces),faces=[],moved=[];
  for(const r of c.faces){
   if(!successors.has(r)){faces.push(r);continue;}                                       // rule 1
   const next=[...successors.get(r)];
   if(!next.length)moved.push({face:r,reason:'deleted',candidates:[]});                     // rule 2
   else if(next.length>1)moved.push({face:r,reason:'split',candidates:next.filter(live)});  // rule 5
   else if([...parents.get(next[0])].every(p=>own.has(p)))faces.push(next[0]);              // rule 3
   else moved.push({face:r,reason:'merge',candidates:next.filter(live)});                   // rule 4
  }
  const carried=c.unresolved.map(item=>({...item,
   candidates:unique(item.candidates.flatMap(r=>successors.has(r)?[...successors.get(r)]:[r])).filter(live)}));
  return {...c,faces:unique(faces),unresolved:[...carried,...moved]};
 });
}

/** The document after a topology change: `after` with the conditions of `before` transferred
 * through the change record. This is the one entry point for change records, whether they come
 * from an editing operation (split, merge) or from the worker's face sources. */
export function applyChangeRecord(before,after,changes,options){
 return {...after,conditions:transferConditions(conditionsOf(before),changes,options)};
}

// ---- user operations on conditions ---------------------------------------------------------------

function checkKelvin(kelvin){
 if(typeof kelvin!=='number'||!Number.isFinite(kelvin)||kelvin<1||kelvin>2000)
  throw new CadRefusal('CAD_RANGE','Fixed temperature must be between 1 and 2000 K.',{kelvin});
}

function checkOverlap(doc,id,faces){
 for(const ref of faces){
  const owner=conditionOfFace(doc,ref);
  if(owner&&owner.id!==id)throw new CadRefusal('CAD_CONDITION_OVERLAP',
   `Face ${ref} already belongs to condition ${owner.id}; remove it there first.`,{face:ref,condition:owner.id});
 }
}

function findCondition(doc,id){
 const c=conditionsOf(doc).find(x=>x.id===id);
 if(!c)throw new CadRefusal('CAD_ID_UNKNOWN',`No condition ${id}.`,{id});
 return c;
}

const replaceCondition=(doc,id,next)=>({...doc,conditions:conditionsOf(doc).flatMap(c=>c.id!==id?[c]:next?[next]:[])});

/** Apply one fixed temperature to a selection of faces in one step (contract section 6):
 * - no selected face has a condition: a new condition holds them all;
 * - the selection equals one condition's faces: that condition takes the new value;
 * - the selection is one condition's faces plus unconditioned faces: that condition is extended;
 * - a proper subset of a condition, or faces of two conditions: CAD_CONDITION_OVERLAP, no change. */
export function applyTemperature(doc,selection,kelvin){
 checkKelvin(kelvin);
 const faces=unique(selection);
 if(!faces.length)throw new CadRefusal('CAD_REF_UNRESOLVED','Select at least one face.');
 const owners=unique(faces.map(r=>conditionOfFace(doc,r)).filter(Boolean));
 if(!owners.length){
  const next=structuredClone(doc);
  next.conditions=[...conditionsOf(next),{id:takeId(next,'bc'),kind:'fixed_temperature',kelvin,faces,unresolved:[]}];
  return next;
 }
 const owner=owners[0];
 if(owners.length>1||!owner.faces.every(r=>faces.includes(r))){
  const other=owners.length>1?owners[1]:owner,face=faces.find(r=>other.faces.includes(r));
  throw new CadRefusal('CAD_CONDITION_OVERLAP',
   `Face ${face} belongs to condition ${other.id}; edit the whole condition or remove these faces from it first.`,
   {face,condition:other.id});
 }
 if(owner.kelvin===kelvin&&owner.faces.length===faces.length)return doc;
 return replaceCondition(doc,owner.id,{...owner,kelvin,faces:[...owner.faces,...faces.filter(r=>!owner.faces.includes(r))]});
}

/** Remove the selected faces from whatever conditions hold them. A condition left with no faces
 * and no unresolved item is deleted; one with unresolved items stays (it still blocks solving). */
export function removeFaces(doc,selection){
 const drop=new Set(selection);
 if(!conditionsOf(doc).some(c=>c.faces.some(r=>drop.has(r))))return doc;
 return {...doc,conditions:conditionsOf(doc).flatMap(c=>{
  if(!c.faces.some(r=>drop.has(r)))return [c];
  const faces=c.faces.filter(r=>!drop.has(r));
  return faces.length||c.unresolved.length?[{...c,faces}]:[];
 })};
}

/** Delete a condition with its unresolved items. Always allowed. */
export function deleteCondition(doc,id){
 findCondition(doc,id);
 return replaceCondition(doc,id,null);
}

/** Resolve unresolved item `index` of condition `id` onto the faces the user chose: they join the
 * condition's faces (overlap refused) and the item is removed. Any current face may be chosen; the
 * replay refuses a reference that does not resolve. */
export function resolveItem(doc,id,index,chosen){
 const c=findCondition(doc,id),item=c.unresolved[index];
 if(!item)throw new CadRefusal('CAD_ID_UNKNOWN',`Condition ${id} has no unresolved item ${index}.`,{id,index});
 const faces=unique(chosen);
 if(!faces.length)throw new CadRefusal('CAD_REF_UNRESOLVED','Choose at least one face.');
 checkOverlap(doc,id,faces);
 return replaceCondition(doc,id,{...c,faces:unique([...c.faces,...faces]),unresolved:c.unresolved.filter((_,i)=>i!==index)});
}

/** The explicit "use all candidates" choice. It is only ever called from a user action. */
export function useAllCandidates(doc,id,index){
 const item=findCondition(doc,id).unresolved[index];
 if(!item?.candidates.length)throw new CadRefusal('CAD_REF_UNRESOLVED','This item has no candidate faces; choose a face.',{id,index});
 return resolveItem(doc,id,index,item.candidates);
}
