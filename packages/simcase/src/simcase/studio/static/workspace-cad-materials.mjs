// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Materials, body settings, interfaces between bodies, condition kinds and steady heat results of a
// version 6 CAD document (docs/packages/simcase/cad_document_v6.md sections 4-7 and 9). This part is
// pure: what Studio shows and offers is read from the document and the worker's protocol 5 reply
// (contacts, exposed_area_mm2). The document edits are track A's operations, passed in by the panel.

// ---- bodies -----------------------------------------------------------------------------------------

const MAKES_BODY=c=>(c.op==='extrude'||c.op==='revolve')&&(c.operation??'new')==='new';

/**
 * The bodies of the model in the order of their `new` features, without those a boolean consumed:
 * [{body, feature}] (section 4; version 5 section 6).
 */
export function modelBodies(doc){
 const consumed=new Set();
 for(const c of doc.commands??[])if(c.op==='boolean')for(const t of c.tools??[])consumed.add(t);
 return (doc.commands??[]).filter(MAKES_BODY).filter(c=>!consumed.has(c.body)).map(c=>({body:c.body,feature:c.id}));
}

/** A body's entry of `bodies`, or null. */
export const bodyEntry=(doc,body)=>(doc.bodies??[]).find(e=>e.body===body)??null;
/** A material by ID, or null. */
export const materialOf=(doc,id)=>(doc.materials??[]).find(m=>m.id===id)??null;

/** The bodies whose entries name a material, in document order (the dependents of its deletion). */
export const materialUsers=(doc,id)=>(doc.bodies??[]).filter(e=>e.material===id).map(e=>e.body);

/** The rows of the body list: each model body with its material and settings ({body, feature, material, name, heat_source_density, mesh_size}). */
export function bodyRows(doc){
 return modelBodies(doc).map(({body,feature})=>{
  const e=bodyEntry(doc,body)??{},m=e.material?materialOf(doc,e.material):null;
  return {body,feature,material:e.material??null,name:m?.name??null,heat_source_density:e.heat_source_density??0,mesh_size:e.mesh_size??null};
 });
}

/** The body a face reference lies on: its first part (version 5 section 7). */
export const bodyOfFace=ref=>typeof ref==='string'&&!ref.startsWith('?')&&!ref.startsWith('~')?ref.split('/')[0]:null;

// ---- interfaces -------------------------------------------------------------------------------------

const pairKey=([a,b])=>[a,b].sort().join('|');

/**
 * The pairs Studio shows (section 5): every touching pair the worker reports in `contacts`, with its
 * state from `interfaces` (bonded when absent), and every `interfaces` entry of bodies that do not
 * touch now (kept, without effect). [{bodies, tag, area_mm2, faces, state, touching}], touching
 * pairs first in the worker's order.
 */
export function pairRows(doc,reply){
 const stored=new Map((doc.interfaces??[]).map(e=>[pairKey(e.bodies),e]));
 const rows=(reply?.contacts??[]).map(c=>({bodies:[...c.bodies],tag:c.tag,area_mm2:c.area_mm2,faces:c.faces??[],
  state:stored.get(pairKey(c.bodies))?.state??'bonded',touching:true}));
 const shown=new Set(rows.map(r=>pairKey(r.bodies)));
 for(const e of doc.interfaces??[])if(!shown.has(pairKey(e.bodies)))
  rows.push({bodies:[...e.bodies],tag:null,area_mm2:0,faces:[],state:e.state,touching:false});
 return rows;
}

// ---- covered faces ----------------------------------------------------------------------------------

/** Every face entry of a protocol 4 or 5 reply. */
export const replyFaces=reply=>(reply?.bodies??[]).flatMap(b=>b.face_table??[]);

/**
 * How much of a face lies outside contact areas (section 5, protocol 5): 'exposed' (no
 * exposed_area_mm2), 'partly' (some exposed area) or 'covered' (none).
 */
export function faceCover(entry){
 if(entry?.exposed_area_mm2===undefined)return {state:'exposed',exposed_mm2:entry?.area_mm2??null};
 return {state:entry.exposed_area_mm2>0?'partly':'covered',exposed_mm2:entry.exposed_area_mm2};
}

/** The covered faces among references, by the reply's face table. */
export function coveredFaces(reply,refs){
 const by=new Map(replyFaces(reply).filter(f=>f.reference).map(f=>[f.reference,f]));
 return refs.filter(r=>by.has(r)&&faceCover(by.get(r)).state==='covered');
}

// ---- condition kinds --------------------------------------------------------------------------------

/** The kinds of section 6, their value fields and category. */
export const KINDS=Object.freeze({
 fixed_temperature:{fields:['kelvin'],category:'thermal'},
 convection:{fields:['coefficient','ambient_kelvin'],category:'thermal'},
 heat_flux:{fields:['flux'],category:'thermal'},
 mesh_size:{fields:['size'],category:'mesh_size'},
});
export const categoryOf=kind=>KINDS[kind]?.category??null;
/** A condition's kind; a version 4 condition without one is a fixed temperature. */
export const kindOf=c=>c.kind??'fixed_temperature';

/** The conditions holding a face, by category: {thermal, mesh_size} (each a condition or null). */
export function faceConditions(doc,ref){
 const held=(doc.conditions??[]).filter(c=>c.faces.includes(ref));
 return {thermal:held.find(c=>categoryOf(kindOf(c))==='thermal')??null,mesh_size:held.find(c=>categoryOf(kindOf(c))==='mesh_size')??null};
}

/**
 * What applying a kind to a selection meets (section 6): the faces whose condition in the same
 * category has another kind, with that condition ({face, condition, kind}); Studio then offers
 * Replace. And, for a thermal kind, the selected faces that are covered, which Studio refuses in its
 * own words.
 */
export function applyPlan(doc,reply,faces,kind){
 const category=categoryOf(kind),others=[];
 for(const face of faces){
  const c=faceConditions(doc,face)[category];
  if(c&&kindOf(c)!==kind)others.push({face,condition:c.id,kind:kindOf(c)});
 }
 return {others,covered:category==='thermal'?coveredFaces(reply,faces):[]};
}

/** A condition's value in words of its kind: "400 K", "10 W/(m²·K), 300 K", "−50 W/m²", "0.5 mm". */
export function conditionValue(c,unit='mm'){
 switch(kindOf(c)){
  case 'fixed_temperature':return `${c.kelvin} K`;
  case 'convection':return `${c.coefficient} W/(m²·K), ${c.ambient_kelvin} K`;
  case 'heat_flux':return `${String(c.flux).replace('-','−')} W/m²`;
  case 'mesh_size':return `${c.size} ${unit}`;
  default:return '';
 }
}

// ---- results ------------------------------------------------------------------------------------------

const withoutNames=doc=>{
 const d=structuredClone(doc);delete d.name;
 for(const m of d.materials??[])delete m.name;
 return d;
};
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const pick=(d,keys)=>Object.fromEntries(keys.map(k=>[k,d?.[k]]));
const meshOnly=doc=>({bodies:(doc.bodies??[]).map(e=>pick(e,['body','mesh_size'])),
 sizes:(doc.conditions??[]).filter(c=>kindOf(c)==='mesh_size').map(c=>pick(c,['size','faces']))});
const physicsOnly=doc=>({materials:(doc.materials??[]).map(m=>pick(m,['id','thermal_conductivity'])),
 bodies:(doc.bodies??[]).map(e=>pick(e,['body','material','heat_source_density'])),interfaces:doc.interfaces??[],
 conditions:(doc.conditions??[]).filter(c=>categoryOf(kindOf(c))!=='mesh_size')});

/**
 * Whether a saved run is the current result (section 9): its document equals the current one with
 * the model name and every material name removed, and its settings equal the run settings shown.
 * Otherwise it is an earlier run, and `differs` says what changed: geometry (commands, workplanes,
 * unit), mesh (settings, body and face mesh sizes) and physics (materials, body materials and
 * sources, interfaces, thermal conditions).
 */
export function runStatus(record,doc,settings){
 const a=withoutNames(record.document),b=withoutNames(doc);
 const settingsSame=same(normalSettings(record.settings),normalSettings(settings));
 if(same(a,b)&&settingsSame)return {current:true,differs:[]};
 const differs=[];
 if(!same(pick(a,['unit','workplanes','commands']),pick(b,['unit','workplanes','commands'])))differs.push('geometry');
 if(!settingsSame||!same(meshOnly(a),meshOnly(b)))differs.push('mesh');
 if(!same(physicsOnly(a),physicsOnly(b)))differs.push('physics');
 if(!differs.length)differs.push('physics');      // a difference outside the three (e.g. next_id): never shown as current
 return {current:false,differs};
}
function normalSettings(s){
 const out={h_mm:s?.h_mm};
 if(s?.curve_tolerance_mm!==undefined&&s?.curve_tolerance_mm!==null)out.curve_tolerance_mm=s.curve_tolerance_mm;
 return out;
}

/**
 * The rows of a version 6 result (section 9 values): faces (reference, heat rate out, the thermal
 * condition holding it), conditions, interfaces (bodies, rate from a to b, area, mean flux, state),
 * bodies (generated heat, volume, temperature range) and the balance.
 */
export function resultRows(record){
 const v=record.values??{},doc=record.document;
 const faces=Object.entries(v.outward_w??{}).map(([face,w])=>({face,w,condition:faceConditions(doc,face).thermal?.id??null}));
 const conditions=Object.entries(v.conditions_w??{}).map(([id,w])=>{
  const c=(doc.conditions??[]).find(x=>x.id===id);
  return {condition:id,kind:c?kindOf(c):null,value:c?conditionValue(c,doc.unit):'',w};
 });
 const interfaces=Object.entries(v.interfaces??{}).map(([tag,x])=>{
  const [a,b]=tag.replace(/^~/,'').split('|');
  return {tag,bodies:[a,b],w:x.w,area_mm2:x.area_mm2,flux_w_m2:x.area_mm2>0?x.w/(x.area_mm2*1e-6):null,state:x.state};
 });
 const bodies=Object.entries(v.bodies??{}).map(([body,x])=>({body,...x}));
 return {faces,conditions,interfaces,bodies,balance_w:v.balance_w??null};
}
