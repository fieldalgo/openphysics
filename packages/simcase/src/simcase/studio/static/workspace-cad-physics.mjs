// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of CAD physics (docs/packages/simcase/cad_document_v6.md sections 4-7 and 9, and
// cad_document_v10.md sections 4-7): materials and their properties, body entries, interface states,
// the condition kinds of every category, and studies, as editing operations. Each
// operation maps one valid version 6 document to another and leaves its input unchanged, or throws
// a CadDocumentError with a code, a JSON pointer and, where the contract names them, params. An
// operation that changes nothing returns its input, so it records no history entry. What an
// operation removed or moved besides its own edit is returned with its document by
// cadOperationNotice. The replay and the history are composed by the caller, as for feature edits.
import {allocateIds,cadSweepsNaming,conditionCategory,CAD_SWEEP_PARAMETERS,conditionValueFields,readCadDocument,reserveIds,validateCadDocument,CadDocumentError,
 CAD_CONDITION_FIELDS,CAD_CONDITION_OPTIONAL,cadCreatesBody,CAD_ELASTIC_PROPERTIES,CAD_MATERIAL_PROPERTIES,CAD_STUDY_KEYS,
 CAD_STUDY_OPTIONAL,cadAssemblyBodies,cadPartBodies,cadPartDocument,CAD_COUPLING_KEYS,CAD_COUPLING_DEFAULTS,cadIsTable,
 CAD_STUDY_MESH_KEYS,CAD_MESH_SETTING_KEYS,CAD_ELEMENT_ORDER_KINDS} from './workspace-cad-schema.mjs';

const fail=(code,path,message,params)=>{throw new CadDocumentError(code,path,message,params);};
/** Refuse deleting what a sweep names (version 12 section 7): CAD_FEATURE_IN_USE at `path`, params
 * {<kind>: id, dependents}, the sweeps in document order. */
function inUse(doc,kind,id,path){
 const dependents=cadSweepsNaming(doc,kind,id);
 if(dependents.length)fail('CAD_FEATURE_IN_USE',path,`${id} is swept by ${dependents.join(', ')}. Change the sweep first.`,{[kind]:id,dependents});
}
const unique=list=>[...new Set(list)];
/** The optional fields of a body entry in the order writers use (section 4). */
export const CAD_BODY_FIELDS=Object.freeze(['material','heat_source_density','mesh_size']);
/** The default of an optional body field; a field equal to it is not written (section 1). */
const DEFAULTS={heat_source_density:0};

// ---- what an operation returns besides its document ------------------------------------------------
const notices=new WeakMap();
const withNotice=(doc,notice)=>{notices.set(doc,notice);return doc;};
/**
 * What the operation that returned `doc` removed or moved besides its own edit, or null: the body
 * entries and interfaces a feature edit removed (section 7) as {bodies, interfaces}, or the
 * conditions a replacement took faces from (section 6) as {left}. Studio shows it as a notice with
 * the history entry, not as a refusal.
 */
export const cadOperationNotice=doc=>notices.get(doc)??null;
/** Mark `doc` with the notice of the operation that returned it (for the operations of other modules,
 * such as the assembly operations of version 13 section 8); returns `doc`. */
export const markCadOperationNotice=(doc,notice)=>withNotice(doc,notice);

// ---- bodies ----------------------------------------------------------------------------------------
/** A command that makes a new body: an extrusion, revolve, sweep or loft with operation new, or an import (versions 5, 7 and 9). */
const createsBody=cadCreatesBody;
/**
 * The bodies of the model: made by a `new` feature and not consumed by a boolean, in the order of their
 * `new` features. Of an assembly (version 13 section 7): every instance's bodies, qualified
 * (`<instance>:<body>`), in instance order and within an instance in its part definition's order.
 */
export function liveBodies(doc){
 if(doc.kind==='assembly')return cadAssemblyBodies(doc);
 const consumed=new Set(doc.commands.filter(c=>c.op==='boolean').flatMap(c=>c.tools));
 return unique(doc.commands.filter(createsBody).map(c=>c.body)).filter(b=>!consumed.has(b));
}
/**
 * What a body entry may name, in the order new entries take: of a part document its bodies; of an
 * assembly first each part definition's bodies as part-level defaults (`<part definition>:<body>`, in
 * part order), then the instance bodies (version 13 section 7).
 */
function entryBodies(doc){
 if(doc.kind!=='assembly')return liveBodies(doc);
 return [...doc.parts.flatMap(p=>cadPartBodies(cadPartDocument(doc,p)).map(b=>`${p.id}:${b}`)),...cadAssemblyBodies(doc)];
}
/** A pair of bodies in body order (section 5; of an assembly, version 13 section 7); a body made nowhere goes last. */
function ordered(doc,a,b){
 const order=liveBodies(doc),at=body=>{const i=order.indexOf(body);return i<0?Infinity:i;};
 return at(b)<at(a)?[b,a]:[a,b];
}
const samePair=(x,a,b)=>(x.bodies[0]===a&&x.bodies[1]===b)||(x.bodies[0]===b&&x.bodies[1]===a);

/**
 * `studies` with each study's `bodies` (version 16 section 18.1) kept to the bodies of `live` (a Set): a body
 * renamed by the edit (`rename` {from, to}, or a Map from old to new) is renamed in place; an entry whose body is
 * gone is dropped; a list left empty is removed, so the study takes every body again. Returns {studies, removed},
 * removed = [{study, name, bodies, emptied}] per study that lost entries (its ID and name), `bodies` the entries dropped and `emptied`
 * true where the key went; `studies` is the input itself when nothing changed.
 */
export function keepStudyBodies(studies,live,rename=null){
 const map=rename instanceof Map?rename:new Map(rename&&rename.from!==rename.to?[[rename.from,rename.to]]:[]);
 const removed=[];let changed=false;
 const out=(studies??[]).map(x=>{
  if(!Array.isArray(x.bodies))return x;
  const renamed=x.bodies.map(b=>map.get(b)??b),kept=renamed.filter(b=>live.has(b)),gone=renamed.filter(b=>!live.has(b));
  if(!gone.length&&renamed.every((b,k)=>b===x.bodies[k]))return x;
  changed=true;
  if(gone.length)removed.push({study:x.id,name:x.name,bodies:gone,emptied:!kept.length});
  if(kept.length)return {...x,bodies:kept};
  const {bodies:_,...rest}=x;return rest;
 });
 return {studies:changed?out:studies,removed};
}

/**
 * `after`, a feature edit of `before`, with `bodies`, `interfaces` and the studies' `bodies` kept consistent
 * (section 7, version 16 section 18.1): a body renamed by the edit (`rename` old -> new) is renamed in its entry,
 * its interfaces and every study that names it; the entry, interfaces and study entries of a body that is no
 * longer made, or is consumed, are removed, and a study list left empty goes. Returns {doc, removed}, removed =
 * {bodies, interfaces, studies}: the first two as they were in `before`, `studies` as keepStudyBodies gives it.
 */
export function keepBodiesConsistent(before,after,rename=null){
 let bodies=after.bodies??[],interfaces=after.interfaces??[];
 if(rename&&rename.from!==rename.to){
  const to=body=>body===rename.from?rename.to:body;
  bodies=bodies.map(b=>b.body===rename.from?{...b,body:rename.to}:b);
  interfaces=interfaces.map(x=>x.bodies.includes(rename.from)?{...x,bodies:x.bodies.map(to)}:x);
 }
 const live=new Set(liveBodies(after)),named=new Set(entryBodies(after));
 const study=keepStudyBodies(after.studies,live,rename);
 const removed={bodies:bodies.filter(b=>!named.has(b.body)),interfaces:interfaces.filter(x=>!x.bodies.every(b=>live.has(b))),studies:study.removed};
 if(!removed.bodies.length&&!removed.interfaces.length&&bodies===(after.bodies??[])&&interfaces===(after.interfaces??[])&&study.studies===after.studies)
  return {doc:after,removed};
 return {doc:{...after,bodies:bodies.filter(b=>named.has(b.body)),interfaces:interfaces.filter(x=>x.bodies.every(b=>live.has(b))),
  ...(after.studies?{studies:study.studies}:{})},removed:structuredClone(removed)};
}
/** Mark a feature edit's result with what it removed, when it removed anything: {bodies, interfaces} and, where a
 * study lost entries (version 16 section 18.1), `studies`. */
export function noteRemovals(doc,removed){
 const studies=removed.studies??[];
 if(!removed.bodies.length&&!removed.interfaces.length&&!studies.length)return doc;
 return withNotice(doc,{bodies:removed.bodies,interfaces:removed.interfaces,...(studies.length?{studies}:{})});
}

// ---- materials -------------------------------------------------------------------------------------
function materialIndex(doc,id){
 const i=doc.materials.findIndex(m=>m.id===id);
 if(i<0)fail('CAD_ID_UNKNOWN','',`No material ${JSON.stringify(id)}.`,{material:id});
 return i;
}
/**
 * Add a material {name, thermal_conductivity} (section 4). Its ID comes from next_id (prefix mat)
 * unless `id` gives one. The values are checked by the reader. Returns {doc, id}.
 */
export function addMaterial(doc,{id:given,name,thermal_conductivity}){
 let next=reserveIds(doc,[given]),id=given;
 if(id===undefined){const made=allocateIds(next,['mat']);next=made.doc;id=made.ids[0];}
 return {doc:validateCadDocument({...next,materials:[...next.materials,{id,name,thermal_conductivity}]}),id};
}
function changeMaterial(doc,id,key,value){
 const i=materialIndex(doc,id);
 if(doc.materials[i][key]===value)return doc;
 const materials=[...doc.materials];materials[i]={...materials[i],[key]:value};
 return validateCadDocument({...doc,materials});
}
/** Rename a material; names need not be unique (section 4). */
export const renameMaterial=(doc,id,name)=>changeMaterial(doc,id,'name',name);
/** Change the thermal conductivity of a material, in W/(m·K). */
export const setMaterialConductivity=(doc,id,k)=>changeMaterial(doc,id,'thermal_conductivity',k);
/** The optional material properties in the writers' order: version 10's, then the elastic ones of
 * version 11 section 4. */
const PROPERTIES=Object.freeze([...CAD_MATERIAL_PROPERTIES,...CAD_ELASTIC_PROPERTIES]);
const isPlain=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
/** A table as writers write it (version 14 section 4): `kelvin`, then `values`, then any other key
 * (which the reader refuses), the lists copied. */
function tableOf(value){
 if(!isPlain(value))return value;
 const out={};
 for(const k of ['kelvin','values'])if(Object.hasOwn(value,k))out[k]=Array.isArray(value[k])?[...value[k]]:value[k];
 for(const [k,v] of Object.entries(value))if(!Object.hasOwn(out,k))out[k]=v;
 return out;
}
/**
 * Set or clear (`value` null) a version 10 property of a material (section 4): `density` in kg/m³,
 * `specific_heat` in J/(kg·K) or `electrical_conductivity` in S/m, or an elastic one of version 11.
 * Since version 14 (section 7) `electrical_conductivity`, `young_modulus` and `thermal_expansion` also
 * take a table {kelvin, values}, which replaces the number, or a number replaces the table. The
 * material's keys are written in the writers' order; the value is checked by the reader. An unknown
 * property is CAD_SCHEMA with params {key}.
 */
export function setMaterialProperty(doc,id,key,value){
 if(!PROPERTIES.includes(key))fail('CAD_SCHEMA','',`A material has no property ${JSON.stringify(key)}.`,{key});
 const i=materialIndex(doc,id),m=doc.materials[i];
 value=tableOf(value);
 if(value===null?!Object.hasOwn(m,key):JSON.stringify(m[key])===JSON.stringify(value))return doc;
 const out={id:m.id,name:m.name,thermal_conductivity:m.thermal_conductivity};
 for(const k of PROPERTIES){
  const v=k===key?value:m[k];
  if(v!==undefined&&v!==null)out[k]=v;
 }
 const materials=[...doc.materials];materials[i]=out;
 return validateCadDocument({...doc,materials});
}
/**
 * The temperature table of a material property (version 14 section 7): a copy of {kelvin, values}, or
 * null when the property is a number or not set. An unknown material is CAD_ID_UNKNOWN.
 */
export function materialTable(doc,id,key){
 const v=doc.materials[materialIndex(doc,id)][key];
 return cadIsTable(v,key,doc.version)?tableOf(v):null;
}
/**
 * Delete a material (section 7). A material that a body entry names is refused with
 * CAD_FEATURE_IN_USE at /materials/<i>, params {material, dependents}: the bodies, in document order.
 */
export function deleteMaterial(doc,id){
 const i=materialIndex(doc,id),dependents=doc.bodies.filter(b=>b.material===id).map(b=>b.body);
 if(dependents.length)fail('CAD_FEATURE_IN_USE','/materials/'+i,
  `Material ${id} is assigned to ${dependents.join(', ')}. Assign another material first.`,{material:id,dependents});
 inUse(doc,'material',id,'/materials/'+i);
 return validateCadDocument({...doc,materials:doc.materials.filter(m=>m.id!==id)});
}

// ---- body settings ---------------------------------------------------------------------------------
/**
 * Set or clear the material, heat source density or mesh size of a selection of bodies (section 7):
 * `set` maps a field of CAD_BODY_FIELDS to its value, or to null to clear it. An entry is created
 * when missing, after the existing entries and in the order of the bodies' `new` features; an entry
 * left with `body` alone is removed. A value equal to its default is not written. The values and the
 * bodies are checked by the reader.
 */
export function setBodySettings(doc,selection,set){
 const bodies=unique(selection);
 if(!bodies.length)fail('CAD_SCHEMA','','Select at least one body.');
 for(const key of Object.keys(set))if(!CAD_BODY_FIELDS.includes(key))fail('CAD_SCHEMA','',`A body has no setting ${JSON.stringify(key)}.`,{key});
 const apply=entry=>{
  const out={body:entry.body};
  for(const key of CAD_BODY_FIELDS){
   const value=Object.hasOwn(set,key)?set[key]:entry[key];
   if(value!==undefined&&value!==null&&!(Object.hasOwn(set,key)&&value===DEFAULTS[key]))out[key]=value;
  }
  return out;
 };
 const known=new Set(doc.bodies.map(b=>b.body)),order=entryBodies(doc);
 const fresh=bodies.filter(b=>!known.has(b)).sort((a,b)=>{const i=order.indexOf(a),j=order.indexOf(b);return (i<0?Infinity:i)-(j<0?Infinity:j);});
 const entries=[...doc.bodies.map(b=>bodies.includes(b.body)?apply(b):b),...fresh.map(body=>apply({body}))]
  .filter(b=>CAD_BODY_FIELDS.some(k=>Object.hasOwn(b,k)));
 if(JSON.stringify(entries)===JSON.stringify(doc.bodies))return doc;
 doc.bodies.forEach((b,i)=>{if(!entries.some(e=>e.body===b.body))inUse(doc,'body',b.body,'/bodies/'+i);});
 return validateCadDocument({...doc,bodies:entries});
}

// ---- interfaces ------------------------------------------------------------------------------------
/**
 * Set the state of a pair of bodies (section 7): `separated`, or `contact` in a version 17 document (version 17
 * section 11), adds an entry with the bodies in the order of their `new` features, or changes the state of the
 * pair's entry in place, its bodies kept as written; `bonded` removes the entry in either order. Any two distinct
 * bodies of the model are accepted; Studio offers the pairs the worker reports as touching. `contact` in an earlier
 * document is refused by the reader (CAD_SCHEMA at the entry's state).
 */
export function setInterfaceState(doc,a,b,state){
 if(state!=='separated'&&state!=='bonded'&&state!=='contact')
  fail('CAD_SCHEMA','',`An interface is bonded, separated or in contact, not ${JSON.stringify(state)}.`,{state});
 if(a===b)fail('CAD_SCHEMA','','An interface joins two different bodies.',{bodies:[a,b]});
 const at=doc.interfaces.findIndex(x=>samePair(x,a,b));
 if(state==='bonded')return at>=0?validateCadDocument({...doc,interfaces:doc.interfaces.filter(x=>!samePair(x,a,b))}):doc;
 if(at>=0)return doc.interfaces[at].state===state?doc
  :validateCadDocument({...doc,interfaces:doc.interfaces.map((x,i)=>i===at?{...x,state}:x)});
 return validateCadDocument({...doc,interfaces:[...doc.interfaces,{bodies:ordered(doc,a,b),state}]});
}

// ---- conditions ------------------------------------------------------------------------------------
/** A condition with the kind's value fields from `values`; an optional field (the components of a
 * version 11 displacement) is written only when given, an undefined or null one is left out. */
function conditionOf(kind,id,values,faces){
 if(!Object.hasOwn(CAD_CONDITION_FIELDS,kind))fail('CAD_SCHEMA','',`Unknown CAD condition ${JSON.stringify(kind)}.`,{kind});
 const optional=CAD_CONDITION_OPTIONAL[kind]??[],out={id,kind};
 for(const key of Object.keys(values??{}))if(!CAD_CONDITION_FIELDS[kind].includes(key)&&!optional.includes(key))
  fail('CAD_SCHEMA','',`A ${kind} condition has no value ${JSON.stringify(key)}.`,{key});
 for(const key of CAD_CONDITION_FIELDS[kind])out[key]=values?.[key];
 for(const key of optional)if(values?.[key]!==undefined&&values[key]!==null)out[key]=values[key];
 return {...out,faces,unresolved:[]};
}
const valuesOf=c=>Object.fromEntries(conditionValueFields(c).map(k=>[k,c[k]]));
const sameValues=(c,values)=>{
 const a=conditionValueFields(c),b=Object.keys(values);
 return a.length===b.length&&a.every(k=>c[k]===values[k]);
};
/** A condition holding new values: the fields of its kind in the writers' order before `faces`. */
const withValues=(c,values,faces)=>({id:c.id,kind:c.kind,...values,faces,unresolved:c.unresolved});
const overlap=(face,c)=>fail('CAD_CONDITION_OVERLAP','',
 `Face ${face} belongs to ${c.kind} condition ${c.id}. Edit the whole condition, or remove the face from it first.`,
 {face,condition:c.id,kind:c.kind});

/**
 * Apply a value of one kind to a selection of faces in one step (section 6, after version 4 section
 * 6 with "a condition" read as "a condition of the same kind"):
 * - no selected face has a condition of the kind: a new condition holds them all;
 * - the selection equals one condition's faces: that condition takes the new value;
 * - the selection is one condition's faces plus faces without a condition of the kind: that
 *   condition is extended and takes the value;
 * - a proper subset of a condition, faces of two conditions, or a face of a condition of another
 *   kind in the same category: CAD_CONDITION_OVERLAP with params {face, condition, kind}, no change.
 * `values` holds the kind's value fields; they are checked by the reader.
 */
export function applyCondition(doc,selection,kind,values){
 const faces=unique(selection);
 if(!faces.length)fail('CAD_REF_UNRESOLVED','','Select at least one face.');
 const category=conditionCategory(kind),draft=conditionOf(kind,'',values,faces);
 const inCategory=doc.conditions.filter(c=>conditionCategory(c.kind)===category);
 const holder=face=>inCategory.find(c=>c.faces.includes(face));
 for(const face of faces){const c=holder(face);if(c&&c.kind!==kind)overlap(face,c);}
 const owners=unique(faces.map(holder).filter(Boolean));
 if(!owners.length){
  const {doc:next,ids:[id]}=allocateIds(doc,['bc']);
  return validateCadDocument({...next,conditions:[...doc.conditions,{...draft,id}]});
 }
 const owner=owners[0];
 if(owners.length>1)overlap(faces.find(f=>owners[1].faces.includes(f)),owners[1]);
 if(!owner.faces.every(f=>faces.includes(f)))overlap(faces.find(f=>owner.faces.includes(f)),owner);
 const value=valuesOf(draft);
 if(sameValues(owner,value)&&owner.faces.length===faces.length)return doc;
 const next=withValues(owner,value,[...owner.faces,...faces.filter(f=>!owner.faces.includes(f))]);
 return validateCadDocument({...doc,conditions:doc.conditions.map(c=>c===owner?next:c)});
}

/** The document with the faces removed from the conditions of `category` that hold them; a condition
 * left with no faces and no unresolved item is deleted unless a sweep names it (version 12 section 7).
 * Returns {conditions, left}. */
function withoutFaces(doc,faces,category,keep=()=>false){
 const drop=new Set(faces),left=[];
 const conditions=doc.conditions.flatMap(c=>{
  if(conditionCategory(c.kind)!==category||keep(c)||!c.faces.some(f=>drop.has(f)))return [c];
  left.push(c.id);
  const rest=c.faces.filter(f=>!drop.has(f));
  return rest.length||c.unresolved.length||cadSweepsNaming(doc,'condition',c.id).length?[{...c,faces:rest}]:[];
 });
 return {conditions,left};
}

/**
 * Replace a kind (section 6): the selected faces leave their conditions of the other kinds in the
 * kind's category, as removing would, then take the new value as applyCondition does. One history
 * entry; cadOperationNotice gives {left}, the conditions the faces left, in document order.
 */
export function replaceCondition(doc,selection,kind,values){
 const faces=unique(selection),category=conditionCategory(kind);
 const {conditions,left}=withoutFaces(doc,faces,category,c=>c.kind===kind);
 const out=applyCondition(left.length?{...doc,conditions}:doc,faces,kind,values);
 return left.length?withNotice(out,{left}):out;
}

/**
 * Remove the selected faces from their condition of one category, 'thermal', 'electric' (version 10),
 * 'structural' (version 11) or 'mesh_size' (section 6); their conditions of the other categories are
 * unchanged. A condition left
 * with no faces and no unresolved item is deleted; one with unresolved items stays (it still blocks
 * meshing).
 */
export function removeConditionFaces(doc,selection,category){
 if(!['thermal','electric','structural','mesh_size'].includes(category))
  fail('CAD_SCHEMA','',`A condition category is thermal, electric, structural or mesh_size, not ${JSON.stringify(category)}.`,{category});
 const {conditions,left}=withoutFaces(doc,unique(selection),category);
 return left.length?validateCadDocument({...doc,conditions}):doc;
}

/**
 * Resolve unresolved item `index` of condition `id` onto the faces the user chose (version 4 section
 * 6): they join the condition's faces and the item is removed. A chosen face that is in another
 * condition of the same category is refused with CAD_CONDITION_OVERLAP; a condition of the other
 * category does not count.
 */
export function resolveConditionItem(doc,id,index,chosen){
 const c=doc.conditions.find(x=>x.id===id);
 if(!c)fail('CAD_ID_UNKNOWN','',`No condition ${id}.`,{id});
 if(!c.unresolved[index])fail('CAD_ID_UNKNOWN','',`Condition ${id} has no unresolved item ${index}.`,{id,index});
 const faces=unique(chosen);
 if(!faces.length)fail('CAD_REF_UNRESOLVED','','Choose at least one face.');
 const category=conditionCategory(c.kind);
 for(const face of faces){
  const other=doc.conditions.find(x=>x!==c&&conditionCategory(x.kind)===category&&x.faces.includes(face));
  if(other)overlap(face,other);
 }
 const next={...c,faces:unique([...c.faces,...faces]),unresolved:c.unresolved.filter((_,i)=>i!==index)};
 return validateCadDocument({...doc,conditions:doc.conditions.map(x=>x===c?next:x)});
}

// ---- studies (version 10 section 5) -----------------------------------------------------------------
/** The keys a study may hold, in the writers' order, and those of its time grid. */
const STUDY_ORDER=['id','name','kind','initial_kelvin','time','reference_kelvin','heat','study','parameter','values','count',
 'element_order','element_shape','bodies','acceleration_m_s2','mesh','electric_mesh','heat_mesh','coupling'],TIME_ORDER=['end_s','steps','save_every'];
/** A study's fields in the writers' order; a `save_every` of 1, its default, set by an operation is not
 * written (version 6 section 1), nor a coupling field set to its default, nor a coupling left empty
 * (version 14 section 7), nor empty mesh settings (version 15 section 7), nor an `element_order` of 1, its
 * default, set by an operation (version 16 section 15.1). */
function studyOf(fields,setEvery,setCoupling=false,setOrder=false){
 const out={};
 for(const k of STUDY_ORDER)if(fields[k]!==undefined&&fields[k]!==null)out[k]=fields[k];
 if(setOrder&&out.element_order===1)delete out.element_order;
 // version 16 section 19.1: a zero acceleration is written as no key
 if(Array.isArray(out.acceleration_m_s2)&&out.acceleration_m_s2.length===3&&out.acceleration_m_s2.every(v=>v===0))delete out.acceleration_m_s2;
 // a sweep's parameter: `kind`, then the keys of its kind (version 12 section 5)
 const r=out.parameter;
 if(r&&typeof r==='object'&&!Array.isArray(r)&&Object.hasOwn(CAD_SWEEP_PARAMETERS,r.kind)){
  const order=['kind',...CAD_SWEEP_PARAMETERS[r.kind]];
  out.parameter=Object.fromEntries([...order.filter(k=>Object.hasOwn(r,k)).map(k=>[k,r[k]]),...Object.entries(r).filter(([k])=>!order.includes(k))]);
 }
 if(out.time&&typeof out.time==='object'&&!Array.isArray(out.time)){
  const time={};
  for(const k of TIME_ORDER)if(out.time[k]!==undefined&&out.time[k]!==null&&!(k==='save_every'&&setEvery&&out.time[k]===1))time[k]=out.time[k];
  for(const k of Object.keys(out.time))if(!TIME_ORDER.includes(k))time[k]=out.time[k];
  out.time=time;
 }
 // a coupling: the keys of its kind in their order, then any other (which the reader refuses)
 const c=out.coupling,order=CAD_COUPLING_KEYS[out.kind];
 if(isPlain(c)&&order){
  const coupling={};
  for(const k of order)if(c[k]!==undefined&&c[k]!==null&&!(setCoupling&&c[k]===CAD_COUPLING_DEFAULTS[k]))coupling[k]=c[k];
  for(const k of Object.keys(c))if(!order.includes(k)&&c[k]!==undefined)coupling[k]=c[k];
  if(setCoupling&&!Object.keys(coupling).length)delete out.coupling;else out.coupling=coupling;
 }
 // mesh settings: h_mm, then curve_tolerance_mm, then any other (which the reader refuses); a field set
 // to null is cleared, and settings left empty are not written (version 15 section 7)
 for(const key of ['mesh','electric_mesh','heat_mesh']){
  const m=out[key];
  if(!isPlain(m))continue;
  const settings={};
  for(const k of CAD_MESH_SETTING_KEYS)if(m[k]!==undefined&&m[k]!==null)settings[k]=m[k];
  for(const k of Object.keys(m))if(!CAD_MESH_SETTING_KEYS.includes(k)&&m[k]!==undefined)settings[k]=m[k];
  if(Object.keys(settings).length)out[key]=settings;else delete out[key];
 }
 for(const k of Object.keys(fields))if(!STUDY_ORDER.includes(k)&&fields[k]!==undefined)out[k]=fields[k];
 return out;
}
function studyIndex(doc,id){
 const i=doc.studies.findIndex(x=>x.id===id);
 if(i<0)fail('CAD_ID_UNKNOWN','',`No study ${JSON.stringify(id)}.`,{study:id});
 return i;
}
/**
 * Add a study {name, kind, initial_kelvin?, time?, reference_kelvin?, heat?, count?, element_order?, element_shape?, bodies?,
 * mesh?, electric_mesh?, heat_mesh?, coupling?} (section 5; `reference_kelvin` and `heat` of version 11 section 5,
 * `count` of a `modes` study (version 17 section 2), `element_order` of version 16 section 15.1, not written at 1,
 * `element_shape` of section 17.1, `bodies` of section 18.1, the mesh
 * settings of version 15 section 5, written even when equal to a run's and not at all when empty,
 * `coupling` of version 14 section 5, whose fields set to their defaults are not written). Its ID comes from next_id (prefix
 * study) unless `id` gives one; it goes last. The fields are checked by the reader (a field of another
 * kind, or a Joule study with one of initial_kelvin and time, is refused there). Returns {doc, id}.
 */
export function addStudy(doc,{id:given,...fields}){
 let next=reserveIds(doc,[given]),id=given;
 if(id===undefined){const made=allocateIds(next,['study']);next=made.doc;id=made.ids[0];}
 const study=studyOf({...fields,id},Object.hasOwn(fields.time??{},'save_every'),Object.hasOwn(fields,'coupling'),Object.hasOwn(fields,'element_order'));
 return {doc:validateCadDocument({...next,studies:[...next.studies,study]}),id};
}
/**
 * Edit a study (section 7): `changes` maps `name`, `kind`, `initial_kelvin`, `time`, `reference_kelvin`,
 * `heat`, `count` (a `modes` study's, version 17 section 2), `element_order` (version 16 section 15.1), `element_shape`
 * (version 16 section 17.1), `bodies`
 * (version 16 section 18.1), `mesh`,
 * `electric_mesh`, `heat_mesh` (version 15) or `coupling` (version 14) to a value, or any but the first two to
 * null to clear them; an `element_order` of 1 given here removes the key, and an `element_order` of 1 or null
 * also clears `element_shape` unless `changes` gives it a value (one left beside an order other than 2 is
 * refused by the reader), and a kind change keeps both, and `bodies`, on the structural kinds, and keeps
 * `element_order` and `bodies` but drops `element_shape` and `acceleration_m_s2` between `structural` and `modes`
 * (version 17 section 2: a `modes` study needs its `count`, which a change to it must give), and keeps `element_order`,
 * `bodies` and `acceleration_m_s2` but drops `element_shape` between `structural` and `buckling` (version 17 section 16.2); a coupling given here is written without its fields set to
 * their defaults, and not at all when none is left; mesh settings left empty are not written. Changing
 * the kind keeps `id` and `name` and drops the fields the new kind does not take (and the coupling fields
 * it does not take; `mesh` stays unless the new kind is a sweep); setting `heat` drops `heat_mesh` unless
 * `changes` gives it too (version 15 section 7). The new kind's fields come from `changes` or the study.
 * Any other key is CAD_SCHEMA with params {key}. The result is checked by the reader.
 */
export function editStudy(doc,id,changes){
 const i=studyIndex(doc,id),old=doc.studies[i];
 for(const key of Object.keys(changes))if(!STUDY_ORDER.includes(key)||key==='id')
  fail('CAD_SCHEMA','',`A study has no field ${JSON.stringify(key)}.`,{key});
 let fields={...old,...changes,id};
 const kind=fields.kind;
 if(Object.hasOwn(CAD_STUDY_KEYS,kind)&&kind!==old.kind){
  // version 17 section 2: a modes study takes the order, bodies and mesh of a structural one, not its shape or acceleration
  // version 17 section 16.2: a buckling study takes them and the acceleration, whose weight is part of its prestress
  const takes=[...CAD_STUDY_KEYS[kind],...(CAD_STUDY_OPTIONAL[kind]??[]),...(CAD_ELEMENT_ORDER_KINDS.includes(kind)?['element_order','element_shape','bodies','acceleration_m_s2']:kind==='modes'?['element_order','bodies']:kind==='buckling'?['element_order','bodies','acceleration_m_s2']:[]),
   ...CAD_STUDY_MESH_KEYS[kind],...(CAD_COUPLING_KEYS[kind]?['coupling']:[])];
  fields=Object.fromEntries(Object.entries(fields).filter(([k])=>takes.includes(k)));
  if(isPlain(fields.coupling)&&!Object.hasOwn(changes,'coupling')){
   const kept=Object.entries(fields.coupling).filter(([k])=>CAD_COUPLING_KEYS[kind].includes(k));
   fields.coupling=kept.length?Object.fromEntries(kept):undefined;
  }
 }
 if(changes.heat!==undefined&&changes.heat!==null&&!Object.hasOwn(changes,'heat_mesh'))delete fields.heat_mesh;
 // version 16 section 15.1: an element_order set to 1 or cleared clears element_shape, unless this edit gives it
 if(Object.hasOwn(changes,'element_order')&&changes.element_order!==2&&(changes.element_shape===undefined||changes.element_shape===null))
  delete fields.element_shape;
 const study=studyOf(fields,Object.hasOwn(changes.time??{},'save_every'),Object.hasOwn(changes,'coupling'),Object.hasOwn(changes,'element_order'));
 if(JSON.stringify(study)===JSON.stringify(old))return doc;
 const studies=[...doc.studies];studies[i]=study;
 return validateCadDocument({...doc,studies});
}
/**
 * The resolved mesh settings of each part a run of study `studyId` solves (version 15 sections 5 and 8),
 * in the order electric, heat, structure: [{part, study, h_mm, curve_tolerance_mm, from}], `study` the
 * study whose field applies (the named heat study for a thermo_structural study's heat, a joule study
 * for its electric part), each value that study's field where given and else the run's (`run` is
 * {h_mm, curve_tolerance_mm?}; a tolerance neither gives is null), and `from` {h_mm, curve_tolerance_mm}
 * telling which ('study' or 'run'). A sweep resolves as the study it runs; without one, or with no
 * study, the run is version 6's steady heat run on the run's settings. A study that does not exist is
 * CAD_ID_UNKNOWN.
 */
export function cadResolvedMeshSettings(doc,studyId,run){
 const entry=(part,study,key)=>{
  const given=study?.[key]??{},out={part,study:study?.id??null};
  const from={};
  for(const k of ['h_mm','curve_tolerance_mm']){
   const own=given[k]!==undefined&&given[k]!==null;
   out[k]=own?given[k]:(run?.[k]??null);from[k]=own?'study':'run';
  }
  return {...out,from};
 };
 const find=id=>doc.studies[studyIndex(doc,id)];
 if(studyId===undefined||studyId===null)return [entry('heat',null,'mesh')];
 let x=find(studyId);
 if(x.kind==='sweep'){
  if(x.study===undefined)return [entry('heat',null,'mesh')];
  x=find(x.study);
 }
 const heatParts=h=>h.kind==='joule'?[entry('electric',h,'electric_mesh'),entry('heat',h,'mesh')]:[entry('heat',h,'mesh')];
 switch(x.kind){
  case 'electric':return [entry('electric',x,'mesh')];
  case 'transient_heat':case 'joule':return heatParts(x);
  case 'structural':return [entry('structure',x,'mesh')];
  case 'thermo_structural':
   return [...(x.heat!==undefined?heatParts(find(x.heat)):[entry('heat',x,'heat_mesh')]),entry('structure',x,'mesh')];
  default:return [];
 }
}
/** Rename a study; names need not be unique (section 5). */
export const renameStudy=(doc,id,name)=>editStudy(doc,id,{name});
/** Delete a study (section 7); its saved runs become history (section 10). A study that the `heat` of
 * a thermo_structural study (version 11 section 5) or a sweep's `study` (version 12 section 7) names is
 * refused with CAD_FEATURE_IN_USE at /studies/<i>, params {study, dependents}: those studies, in
 * document order. */
export function deleteStudy(doc,id){
 const i=studyIndex(doc,id),dependents=doc.studies.filter(x=>x.heat===id||(x.kind==='sweep'&&x.study===id)).map(x=>x.id);
 if(dependents.length)fail('CAD_FEATURE_IN_USE','/studies/'+i,
  `Study ${id} is the heat solve of ${dependents.join(', ')}. Change their heat study first.`,{study:id,dependents});
 return validateCadDocument({...doc,studies:doc.studies.filter(x=>x.id!==id)});
}

// ---- the run material ------------------------------------------------------------------------------
/**
 * The run material of section 9: a version 1-5 document upgraded in memory to the current version (12
 * since cad_document_v12.md), with one
 * material {"id": "mat<n>", "name": "Material", "thermal_conductivity": k}, n the document's next_id,
 * which then increases by 1, and one body entry per body of the model, in the order of their `new`
 * features, {"body", "material": "mat<n>"} plus `heat_source_density` only when it is not 0. The heat
 * route writes the same bytes (cad_heat.py); this is the reference. The input is left unchanged.
 */
export function assignRunMaterial(doc,conductivity,heatSourceDensity=0){
 if(doc?.version>=6)fail('CAD_VERSION','/version','A version 6 to 12 document takes its materials from the document, not from the run.');
 const v6=readCadDocument(doc),id='mat'+v6.next_id;
 const entry=body=>heatSourceDensity===0?{body,material:id}:{body,material:id,heat_source_density:heatSourceDensity};
 return validateCadDocument({...v6,next_id:v6.next_id+1,
  materials:[{id,name:'Material',thermal_conductivity:conductivity}],bodies:liveBodies(v6).map(entry)});
}
