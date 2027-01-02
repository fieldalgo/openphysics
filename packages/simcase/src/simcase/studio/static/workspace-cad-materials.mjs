// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Materials, body settings, interfaces between bodies, condition kinds and steady heat results of a
// version 6 CAD document (docs/packages/simcase/cad_document_v6.md sections 4-7 and 9). This part is
// pure: what Studio shows and offers is read from the document and the worker's protocol 5 reply
// (contacts, exposed_area_mm2). The document edits are the document operations, passed in by the panel.
import {isModesRecord,modesMaterialNeeds} from './workspace-cad-modes.mjs';
import {mountModesResults} from './workspace-cad-modes-view.mjs';
import {bucklingMaterialNeeds,isBucklingRecord} from './workspace-cad-buckling.mjs';
import {mountBucklingResults} from './workspace-cad-buckling-view.mjs';
import {cadLabel} from './workspace-cad-history.mjs';
import {cadRefusal,cadReplaceNotice,cadText,CONDITION_KINDS,ELECTRIC_KINDS,STRUCTURAL_KINDS} from './workspace-cad-ko.mjs';
import {cadCreatesBody,cadAssemblyBodies} from './workspace-cad-schema.mjs';
import {cadRecordView,cadResultName} from './workspace-cad-heat-record.mjs';
import {mountStudyResults} from './workspace-cad-study-results.mjs';
import {contactAreaText} from './workspace-cad-touching.mjs';
import {staleResultText} from './workspace-cad-result-view.mjs';
import {mountStructureResults,isStructuralRecord} from './workspace-cad-structure-results.mjs';
import {mountFlatSize} from './workspace-cad-flat-size.mjs';
import {mountSweepResults} from './workspace-cad-sweep-results.mjs';
import {mountCompare} from './workspace-cad-compare.mjs';
import {mountExportMenu} from './workspace-cad-export.mjs';
import {measuredText,cadResultFamily} from './workspace-cad-run.mjs';
import {mountReuse} from './workspace-cad-reuse.mjs';
import {mountCoupledResults} from './workspace-cad-coupled-results.mjs';
import {mountTransfers} from './workspace-cad-transfers.mjs';
import {isTable,mountTableEditor,TABLE_UNITS} from './workspace-cad-tables.mjs';
import {unconfirmedRunText} from './workspace-cad-contacts.mjs';
import {interfaceStateOptions,interfaceLabelWords,notTouchingWords,separatedCoarseWords} from './workspace-cad-contact.mjs';
import {acceptedWarning} from './workspace-cad-accept.mjs';
import {cadBodyName,cadFaceLabel} from './workspace-cad-boundaries.mjs';
import {mountLibraryPicker,libraryProperties} from './workspace-cad-library.mjs';
import {mountAmounts} from './workspace-cad-amounts.mjs';
import {keepCurrentMesh,mountCurrentMesh} from './workspace-cad-current.mjs';
import {releaseCentre} from './workspace-cad-centre.mjs';

// ---- bodies -----------------------------------------------------------------------------------------

// the reader's rule of a body-making command: an import, or a new extrusion, revolve, sweep or loft
const MAKES_BODY=cadCreatesBody;

/**
 * The bodies of the model in the order of their `new` features, without those a boolean consumed:
 * [{body, feature}] (section 4; version 5 section 6).
 */
/** The bodies of a document's enclosures (stage 8: the air or fluid box around the parts). */
export function enclosureBodies(doc){
 return [...new Set((doc?.commands??[]).filter(c=>c?.op==='enclosure'&&typeof c.body==='string').map(c=>c.body))];
}

export function modelBodies(doc){
 // version 13: an assembly's bodies are its instances' bodies, qualified, in instance order (section 7)
 if(doc?.kind==='assembly')return cadAssemblyBodies(doc).map(body=>({body,feature:null}));
 const consumed=new Set();
 for(const c of doc.commands??[])if(c.op==='boolean')for(const t of c.tools??[])consumed.add(t);
 return (doc.commands??[]).filter(MAKES_BODY).filter(c=>!consumed.has(c.body)).map(c=>({body:c.body,feature:c.id}));
}

/** A body's entry of `bodies`, or null. In an assembly (version 13 section 7) an instance body's entry
 * is its part definition's entry overridden field by field by its own. */
export function bodyEntry(doc,body){
 const own=(doc.bodies??[]).find(e=>e.body===body)??null;
 if(doc?.kind!=='assembly')return own;
 const [inst,b]=[body.slice(0,body.indexOf(':')),body.slice(body.indexOf(':')+1)];
 const part=(doc.instances??[]).find(i=>i.id===inst)?.part,dflt=part?(doc.bodies??[]).find(e=>e.body===`${part}:${b}`)??null:null;
 return dflt||own?{...(dflt??{}),...(own??{}),body}:null;
}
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
 // a pair whose contact the worker could not compute has area_mm2 null and no faces: contact unknown
 const rows=(reply?.contacts??[]).map(c=>({bodies:[...c.bodies],tag:c.tag,area_mm2:c.area_mm2,faces:c.faces??[],
  state:stored.get(pairKey(c.bodies))?.state??'bonded',touching:true,unknown:c.area_mm2===null}));
 const shown=new Set(rows.map(r=>pairKey(r.bodies)));
 for(const e of doc.interfaces??[])if(!shown.has(pairKey(e.bodies)))
  rows.push({bodies:[...e.bodies],tag:null,area_mm2:0,faces:[],state:e.state,touching:false,unknown:false});
 return rows;
}

/** The bodies of the pairs whose contact is unknown: their faces' cover is unknown too (section 5). */
export const unknownCoverBodies=reply=>new Set((reply?.contacts??[]).filter(c=>c.area_mm2===null).flatMap(c=>c.bodies));

export const replyFaces=reply=>(reply?.bodies??[]).flatMap(b=>b.face_table??[]);
/**
 * Whether the bodies a run solved have a face that is not a plane, by the reply's face table: true or false when the run
 * is of the current shape and the reply lists its bodies, null when the page cannot know (an earlier shape, no reply).
 */
export function solvedCurved(record,reply,status){
 if(!reply||!status||(!status.current&&(status.differs??[]).includes('geometry')))return null;
 const solved=Object.keys(record?.values?.bodies??{}),by=new Map((reply.bodies??[]).map(b=>[b.id,b]));
 const faces=solved.flatMap(b=>by.get(b)?.face_table??[null]);
 if(!faces.length||faces.some(f=>typeof f?.surface!=='string'))return null;
 return faces.some(f=>f.surface!=='plane');
}

/**
 * How much of a face lies outside contact areas (section 5, protocol 5): 'exposed' (no
 * exposed_area_mm2), 'partly' (some exposed area) or 'covered' (none).
 */
export function faceCover(entry,unknown=new Set()){
 if(entry?.exposed_area_mm2===undefined)return unknown.has(bodyOfFace(entry?.reference))?{state:'unknown',exposed_mm2:null}:{state:'exposed',exposed_mm2:entry?.area_mm2??null};
 return {state:entry.exposed_area_mm2>0?'partly':'covered',exposed_mm2:entry.exposed_area_mm2};
}

/** The covered faces among references, by the reply's face table. */
export function coveredFaces(reply,refs,state='covered'){
 const by=new Map(replyFaces(reply).filter(f=>f.reference).map(f=>[f.reference,f])),unknown=unknownCoverBodies(reply);
 return refs.filter(r=>by.has(r)&&faceCover(by.get(r),unknown).state===state);
}

// ---- condition kinds --------------------------------------------------------------------------------

/** The kinds of section 6, their value fields and category. */
export const KINDS=Object.freeze({
 fixed_temperature:{fields:['kelvin'],category:'thermal'},
 convection:{fields:['coefficient','ambient_kelvin'],category:'thermal'},
 heat_flux:{fields:['flux'],category:'thermal'},
 mesh_size:{fields:['size'],category:'mesh_size'},
 // version 10 (cad_document_v10.md section 6): the electric category
 potential:{fields:['volts'],category:'electric'},
 // version 11 (cad_document_v11.md section 6): the structural category, supports then loads; a
 // displacement takes one to three of its components (optional: an empty one is free)
 fixed:{fields:[],category:'structural'},
 displacement:{fields:[],optional:['dx','dy','dz'],category:'structural'},
 symmetry:{fields:[],category:'structural'},
 pressure:{fields:['pa'],category:'structural'},
 force:{fields:['fx','fy','fz'],category:'structural'},
});
// a kind's words, of any table
const kindWords=kind=>CONDITION_KINDS[kind]??ELECTRIC_KINDS[kind]??STRUCTURAL_KINDS[kind]??[kind,kind];
export const categoryOf=kind=>KINDS[kind]?.category??null;
/** A condition's kind; a version 4 condition without one is a fixed temperature. */
export const kindOf=c=>c.kind??'fixed_temperature';

/** The conditions holding a face, by category: {thermal, mesh_size}, in version 10 electric and in
 * version 11 structural (each a condition or null). */
export function faceConditions(doc,ref){
 const held=(doc.conditions??[]).filter(c=>c.faces.includes(ref)),of=cat=>held.find(c=>categoryOf(kindOf(c))===cat)??null;
 const out={thermal:of('thermal'),mesh_size:of('mesh_size')};
 if(doc.version>=10)out.electric=of('electric');
 if(doc.version>=11)out.structural=of('structural');
 return out;
}

/**
 * What applying a kind to a selection meets (section 6): the faces whose condition in the same
 * category has another kind, with that condition ({face, condition, kind}); Studio then offers
 * Replace. And, for a thermal or a structural kind (cad_document_v11.md section 6), the selected
 * faces that are covered, which Studio refuses in its own words; the faces whose cover is unknown are
 * listed apart (the worker decides those).
 */
export function applyPlan(doc,reply,faces,kind){
 const category=categoryOf(kind),others=[];
 for(const face of faces){
  const c=faceConditions(doc,face)[category];
  if(c&&kindOf(c)!==kind)others.push({face,condition:c.id,kind:kindOf(c)});
 }
 const exposed=category==='thermal'||category==='structural';
 return {others,covered:exposed?coveredFaces(reply,faces):[],unknown:exposed?coveredFaces(reply,faces,'unknown'):[]};
}

const signed=x=>String(x).replace('-','−');
/** A condition's value in words of its kind: "400 K", "10 W/(m²·K), 300 K", "−50 W/m²", "0.5 mm". */
export function conditionValue(c,unit='mm'){
 switch(kindOf(c)){
  case 'fixed_temperature':return `${c.kelvin} K`;
  case 'convection':return `${c.coefficient} W/(m²·K), ${c.ambient_kelvin} K`;
  case 'heat_flux':return `${String(c.flux).replace('-','−')} W/m²`;
  case 'mesh_size':return `${c.size} ${unit}`;
  case 'potential':return `${String(c.volts).replace('-','−')} V`;
  // version 11: the components a displacement prescribes (the others are free), a pressure, a force
  case 'displacement':return ['dx','dy','dz'].filter(k=>Object.hasOwn(c,k)).map(k=>`${k[1]} ${signed(c[k])} ${unit}`).join(', ');
  case 'pressure':return `${signed(c.pa)} Pa`;
  case 'force':return `(${[c.fx,c.fy,c.fz].map(signed).join(', ')}) N`;
  default:return '';
 }
}

// ---- results ------------------------------------------------------------------------------------------

const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const pick=(d,keys)=>Object.fromEntries(keys.map(k=>[k,d?.[k]]));
const meshOnly=doc=>({bodies:(doc.bodies??[]).map(e=>pick(e,['body','mesh_size'])),
 sizes:(doc.conditions??[]).filter(c=>kindOf(c)==='mesh_size').map(c=>pick(c,['size','faces']))});
// the materials as the record view keeps them (the properties the run uses; version 10 section 10)
const physicsOnly=doc=>({materials:doc.materials??[],
 bodies:(doc.bodies??[]).map(e=>pick(e,['body','material','heat_source_density'])),interfaces:doc.interfaces??[],
 conditions:(doc.conditions??[]).filter(c=>categoryOf(kindOf(c))!=='mesh_size')});

/**
 * Whether a saved run is the current result (section 9; cad_document_v10.md section 10): the record
 * view of its document (cadRecordView: without names, next_id, other studies, the
 * conditions of categories the run does not read and the material properties it does not use, an
 * older version read as the current one) equals that view of the current document, and its settings
 * equal the run settings shown. Otherwise it is an earlier run, and `differs` says what changed:
 * geometry (commands, workplanes, unit), mesh (settings, body and face mesh sizes), physics
 * (materials, body materials and sources, interfaces, conditions) and study (the run's study, gone or
 * changed).
 */
export function runStatus(record,doc,settings){
 const study=record.study??null;
 let a=cadRecordView(record.document,study),b=cadRecordView(doc,study);
 // version 16 section 28: a steady heat run (no study) is also of its element order, which its record's mesh gives
 const orderSame=record.study!=null||(record.mesh?.element_order===2?2:1)===(settings?.element_order===2?2:1);
 // version 15 section 5: a study's run is of the meshes its parts resolve to (the study's own fields, else the run's
 // settings), so it is compared part by part with what the current document and the settings shown resolve to; the
 // study's mesh fields are then compared through them and not again as the study. A run whose parts cannot all be
 // told (a study gone, a part missing from `meshes`) is compared with the settings shown, as any other run.
 const parts=study===null?null:partSettings(record,doc,settings);
 if(parts){a=withoutStudyMeshes(a);b=withoutStudyMeshes(b);}
 const settingsSame=orderSame&&(parts?same(parts.ran,parts.now):same(normalSettings(record.settings),normalSettings(settings)));
 if(same(a,b)&&settingsSame)return {current:true,differs:[]};
 const differs=[];
 if(!same(pick(a,['unit','workplanes','commands']),pick(b,['unit','workplanes','commands'])))differs.push('geometry');
 if(!settingsSame||!same(meshOnly(a),meshOnly(b)))differs.push('mesh');
 if(!same(physicsOnly(a),physicsOnly(b)))differs.push('physics');
 if(study!==null&&!same(a.studies??[],b.studies??[]))differs.push('study');
 if(!differs.length)differs.push('physics');      // a difference outside the three (e.g. next_id): never shown as current
 return {current:false,differs};
}
const STUDY_MESH_KEYS=['mesh','electric_mesh','heat_mesh'];
const withoutStudyMeshes=view=>Array.isArray(view.studies)
 ?{...view,studies:view.studies.map(x=>Object.fromEntries(Object.entries(x).filter(([k])=>!STUDY_MESH_KEYS.includes(k))))}:view;
/**
 * The document field each of a study's parts resolves from (version 15 section 5), [[part, study index, key]] in the
 * order electric, heat, structure, as the server's parts_of: a `thermo_structural` study's heat part is its `heat`
 * study's parts, or without `heat` its own `heat_mesh`. Null when the study, or the heat study it names, is not there,
 * or its kind has no parts (a sweep).
 */
export function studyParts(doc,id){
 const studies=doc?.studies??[],i=studies.findIndex(x=>x?.id===id),s=studies[i];
 if(!s)return null;
 switch(s.kind){
  case 'electric':return [['electric',i,'mesh']];
  case 'transient_heat':case 'steady_heat':return [['heat',i,'mesh']];
  case 'joule':return [['electric',i,'electric_mesh'],['heat',i,'mesh']];
  case 'structural':return [['structure',i,'mesh']];
  case 'thermo_structural':{
   const heat=s.heat!=null?(s.heat===id?null:studyParts(doc,s.heat)):[['heat',i,'heat_mesh']];
   return heat?[...heat,['structure',i,'mesh']]:null;
  }
  default:return null;
 }
}
// each part's resolved settings: the study's field where given, else the run's (version 15 section 5)
function resolvedParts(doc,id,run){
 const parts=studyParts(doc,id);
 if(!parts)return null;
 return parts.map(([part,i,key])=>{const given=doc.studies[i]?.[key]??{};
  return [part,normalSettings({h_mm:given.h_mm??run?.h_mm,curve_tolerance_mm:given.curve_tolerance_mm??run?.curve_tolerance_mm})];});
}
/**
 * A study run's parts with the settings it was meshed with (`ran`) and those the current document and the settings
 * shown resolve to (`now`), each [[part, {h_mm, curve_tolerance_mm?}]]; null when either cannot be told. The record
 * keeps the resolved settings: its top-level `settings` are its study's own part's, and with several meshes each
 * `meshes` entry names its parts and settings (version 15 section 10). A sweep's record keeps the run's settings, which
 * its swept study resolves from (version 12).
 */
export function partSettings(record,doc,settings){
 const id=record.study,rd=record.document;
 if(cadResultFamily(record.result)==='cad-sweep'){
  const swept=x=>(x?.studies??[]).find(s=>s?.id===id)?.study;
  const ran=resolvedParts(rd,swept(rd),record.settings),now=resolvedParts(doc,swept(doc),settings);
  return ran&&now?{ran,now}:null;
 }
 const parts=studyParts(rd,id),now=resolvedParts(doc,id,settings);
 if(!parts||!now)return null;
 let ran;
 if(Array.isArray(record.meshes)){
  ran=parts.map(([part])=>{const m=record.meshes.find(e=>Array.isArray(e?.parts)&&e.parts.includes(part));return m?[part,normalSettings(m.settings)]:null;});
  if(ran.includes(null))return null;
 }else ran=parts.map(([part])=>[part,normalSettings(record.settings)]);
 return {ran,now};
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

// ---- the panels ---------------------------------------------------------------------------------------
// Each edit is one history entry through the panel's apply(next, label) (Studio's runCadEdit path);
// a refused operation changes nothing and is worded from its code, params and path.

const TABLE_WORDS={electrical_conductivity:['electrical conductivity','전기 전도율'],young_modulus:["Young's modulus",'영률'],thermal_expansion:['thermal expansion','열팽창 계수']};
export const PHYSICS_LABELS=Object.freeze({
 addMaterial:name=>cadLabel(`Add material ${name}`,`재료 ${name} 추가`),
 renameMaterial:id=>cadLabel(`Rename material ${id}`,`재료 ${id} 이름 변경`),
 conductivity:id=>cadLabel(`Change conductivity of ${id}`,`${id} 열전도율 변경`),
 deleteMaterial:id=>cadLabel(`Delete material ${id}`,`재료 ${id} 삭제`),
 bodies:(n,what)=>cadLabel(`Set ${what.en} of ${n} ${n===1?'body':'bodies'}`,`바디 ${n}개의 ${what.ko} 설정`),
 condition:(kind,n,replace)=>{const [en,ko]=kindWords(kind);return cadLabel(`${replace?'Replace with':'Apply'} ${en} on ${n} ${n===1?'face':'faces'}`,`면 ${n}개에 ${ko} ${replace?'바꿔 적용':'적용'}`);},
 removeFaces:(category,n)=>{const [en,ko]={thermal:['thermal','열'],electric:['electric','전기'],structural:['structural','구조'],mesh_size:['mesh size','메시 크기']}[category];return cadLabel(`Remove ${n} ${n===1?'face':'faces'} from ${en} conditions`,`면 ${n}개를 ${ko} 조건에서 빼기`);},
 // version 10: one Apply on a material's properties is one entry
 properties:id=>cadLabel(`Change properties of ${id}`,`${id} 속성 변경`),
 // version 14: a property's temperature table, set or replaced by a number
 table:(id,key)=>{const [en,ko]=TABLE_WORDS[key]??[key,key];return cadLabel(`Set the ${en} table of ${id}`,`${id}의 ${ko} 표 설정`);},
 untable:(id,key)=>{const [en,ko]=TABLE_WORDS[key]??[key,key];return cadLabel(`Use a number for the ${en} of ${id}`,`${id}의 ${ko}에 수 사용`);},
 // version 17 section 11: a pair put in contact says so; bonded and separated read as before
 interface:(pair,state)=>{const w=interfaceLabelWords(pair,state);return cadLabel(w.en,w.ko);},
});
const WHAT={material:{en:'material',ko:'재료'},heat_source_density:{en:'heat source',ko:'열원'},mesh_size:{en:'mesh size',ko:'메시 크기'}};

const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n&&k!=='list')n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
const numberInput=(value,label)=>el('input',{type:'number',step:'any',value:value===null||value===undefined?'':String(value),'aria-label':label,placeholder:label});
const idText=text=>el('span',{translate:false},text);

/**
 * Mount the physics panels of a version 6 document in host. options: word(en, ko), apply(next,
 * label), ops (the workspace-cad-physics.mjs module; null: read-only), state (kept across renders:
 * {bodies: Set of selected bodies}), records (saved runs), settings (the run settings shown),
 * notice ({en, ko} of the last edit, or null), onNotice(notice, next) (kept by the caller for the
 * render of next), selection ({faces}: the face selection of the boundary editor), library (the
 * physmat picker's loader, t => reply of GET /api/model3d/cad/materials; fetch by default), amounts (record => the
 * reply of POST /api/model3d/cad/amounts, for a run whose amounts were not answered with it; null: not asked).
 */
/** The study edit that sets a too-stiff run's study to second order (version 16 section 20), as a click handler, or
 * null: without the physics operations, without stiff_cells, or when the model's study is gone, not structural or
 * thermo-structural, or already at second order. */
function secondOrderOf(doc,r,ops,apply){
 const s=(doc?.studies??[]).find(x=>x.id===r?.study);
 if(!r?.stiff_cells||!ops?.editStudy||!s||!['structural','thermo_structural'].includes(s.kind)||s.element_order===2)return null;
 return ()=>{let next;try{next=ops.editStudy(doc,s.id,{element_order:2});}catch{return;}
  apply(next,{en:`Solve study ${s.name} at second order`,ko:`스터디 ${s.name}을(를) 2차로 풀기`});};
}
export function mountPhysicsPanels(host,doc,reply,{word,apply,ops=null,state,records=[],settings={},notice=null,onNotice=()=>{},selection={faces:[]},runPoint=null,runFresh=null,running=()=>false,library=undefined,amounts=null,count=null,render=()=>{}}){
 state.bodies??=new Set();
 const root=el('div',{className:'cad-physics',id:'cad-physics'});
 const note=el('p',{role:'status',id:'cad-physics-note'});
 if(notice)cadText(note,notice);
 const refuse=e=>{const t=cadRefusal({code:e.code,params:e.params,path:e.path},doc);if(t)cadText(note,t);else note.textContent=e.message;note.dataset.code=e.code??'';};
 const run=(make,label,after=null)=>{
  let next;
  try{next=make();}catch(e){refuse(e);return;}
  if(next===doc)return; // A's operations return their input when nothing changes: no history entry
  onNotice(typeof after==='function'?after(next):after,next);apply(next,label);
 };
 state.tables??=new Set();
 root.append(materialsSection(doc,{word,run,ops,state,say:t=>cadText(note,t),library}),bodiesSection(doc,{word,run,ops,state}),interfacesSection(doc,reply,{word,run,ops}),
  conditionsSection(doc,reply,{word,run,ops,refuse,selection,note}),coveredSection(reply,{word}),resultsSection(doc,{word,records,settings,state,runPoint,runFresh,running,amounts,render,selection,reply,secondOrder:r=>secondOrderOf(doc,r,ops,apply),
   // version 16 section 22.4: a mesh size on the faces at a largest stress in a nearly flat element, counted first
   flatSize:count?(r,current)=>div=>mountFlatSize(div,r,doc,{word,count,apply,state:state.flatSize??={},render,current}):()=>null}),note);
 if(!ops)for(const c of root.querySelectorAll('button,input,select'))if(!c.closest('#cad-results'))c.disabled=true;
 host.append(root);
 return root;
}

const PROPERTY_FIELDS=[['density','Density','밀도','kg/m³'],['specific_heat','Specific heat','비열','J/(kg·K)'],['electrical_conductivity','Electrical conductivity','전기 전도율','S/m']];
// version 11 (cad_document_v11.md section 4): the elastic properties, after those of version 10
const ELASTIC_FIELDS=[['young_modulus',"Young's modulus",'영률','Pa'],['poisson_ratio',"Poisson's ratio",'푸아송 비',''],['thermal_expansion','Thermal expansion coefficient','열팽창 계수','1/K']];
// version 17 (cad_document_v17.md section 17.6): the yield strength, optional, read by a buckling study only
const YIELD_FIELDS=[['yield_strength','Yield strength','항복 강도','Pa']];
function materialsSection(doc,{word,run,ops,state={tables:new Set()},say=()=>{},library}){
 const box=el('section',{id:'cad-materials'},el('h3',{},word('Materials','재료')));
 // version 17 section 3: the properties a modes study needs of the materials of the bodies it solves, by material
 const needs=modesMaterialNeeds(doc);
 // and those a buckling study needs (version 17 section 17.3), where no modes study names them first
 for(const [m,keys] of bucklingMaterialNeeds(doc)){if(!needs.has(m))needs.set(m,new Map());for(const [k,s] of keys)if(!needs.get(m).has(k))needs.get(m).set(k,s);}
 const list=el('ul',{'aria-label':word('Materials','재료')});
 for(const m of doc.materials??[]){
  const name=el('input',{type:'text',value:m.name,'aria-label':word(`Name of ${m.id}`,`${m.id} 이름`),maxLength:80});
  const k=numberInput(m.thermal_conductivity,word(`Thermal conductivity of ${m.id} (W/(m·K))`,`${m.id} 열전도율 (W/(m·K))`));
  const save=el('button',{type:'button',dataset:{action:'apply-material'}},word('Apply','적용'));
  // version 10 (cad_document_v10.md section 4): density, specific heat and electrical conductivity,
  // optional; an empty field clears the property
  const shown=[...doc.version>=10?PROPERTY_FIELDS:[],...doc.version>=11?ELASTIC_FIELDS:[],...doc.version>=17?YIELD_FIELDS:[]];
  // version 14 (cad_document_v14.md section 4): a property held as a temperature table shows no number;
  // its field is disabled and left out of Apply, and the table is edited in its own editor
  const props=shown.map(([key,en,ko,unit])=>{const u=unit?` (${unit})`:'';const tabled=isTable(m[key]);
   const i=numberInput(tabled?null:m[key],word(`${en} of ${m.id}${u}`,`${m.id} ${ko}${u}`));i.dataset.property=key;
   if(tabled){i.disabled=true;i.placeholder=word('table','표');i.dataset.table='true';}
   // an empty field a modes study needs says so, by the study's name, and is marked for assistive technology
   const need=needs.get(m.id)?.get(key);
   if(need&&!tabled&&(m[key]===undefined||m[key]===null)){i.placeholder=word(`needed by ${need}`,`${need}에 필요`);i.setAttribute('aria-invalid','true');i.classList.add('cad-needed');}
   // the yield strength is optional: only a buckling study reads it, to say where a body yields before it buckles
   if(key==='yield_strength'){i.placeholder=word('optional','선택');i.title=word('Optional. A buckling study compares each body\'s stress at the first buckling load with its material\'s yield strength, and warns where it is above.','선택 사항입니다. 좌굴 스터디는 첫 좌굴 하중에서 각 바디의 응력을 그 재료의 항복 강도와 비교하고, 넘으면 경고합니다.');}
   return [key,i,unit];});
  save.onclick=()=>{
   const changed=props.filter(([key,i])=>i.dataset.table!=='true'&&(i.value===''?undefined:i.valueAsNumber)!==m[key]);
   if(changed.length){
    // every property changed (and a new name or conductivity with them) is one history entry
    run(()=>{let d=doc;
     if(name.value!==m.name)d=ops.renameMaterial(d,m.id,name.value);
     if(k.valueAsNumber!==m.thermal_conductivity)d=ops.setMaterialConductivity(d,m.id,k.valueAsNumber);
     for(const [key,i] of changed)d=ops.setMaterialProperty(d,m.id,key,i.value===''?null:i.valueAsNumber);
     return d;},PHYSICS_LABELS.properties(m.id));
   }
   else if(name.value!==m.name)run(()=>ops.renameMaterial(doc,m.id,name.value),PHYSICS_LABELS.renameMaterial(m.id));
   else if(k.valueAsNumber!==m.thermal_conductivity)run(()=>ops.setMaterialConductivity(doc,m.id,k.valueAsNumber),PHYSICS_LABELS.conductivity(m.id));
  };
  const editors=el('div',{className:'cad-table-editors'});
  const tableButton=key=>{
   if(doc.version<14||!(key in TABLE_UNITS))return [];
   const open=state.tables.has(`${m.id}/${key}`),b=el('button',{type:'button','aria-expanded':String(open),dataset:{tableFor:key},
    'aria-label':word(`Temperature table of the ${TABLE_WORDS[key][0]} of ${m.id}`,`${m.id} ${TABLE_WORDS[key][1]} 온도 표`)},isTable(m[key])?word('Edit table','표 편집'):word('Table…','표…'));
   b.onclick=()=>{const k=`${m.id}/${key}`;if(state.tables.has(k))state.tables.delete(k);else state.tables.add(k);
    editors.replaceChildren();drawEditors();b.setAttribute('aria-expanded',String(state.tables.has(k)));};
   return [' ',b];
  };
  const drawEditors=()=>{for(const key of Object.keys(TABLE_UNITS))if(state.tables.has(`${m.id}/${key}`)&&shown.some(([k])=>k===key))
   mountTableEditor(editors,{material:m.id,key,value:m[key],word,say,disabled:!ops?.setMaterialProperty,
    apply:value=>run(()=>ops.setMaterialProperty(doc,m.id,key,value),isTable(value)?PHYSICS_LABELS.table(m.id,key):PHYSICS_LABELS.untable(m.id,key))});};
  if(doc.version>=14)drawEditors();
  const propNodes=props.flatMap(([key,i,unit])=>[...(unit?[' ',i,' '+unit]:[' ',i]),...tableButton(key)]);
  const del=el('button',{type:'button','aria-label':word(`Delete material ${m.id}`,`재료 ${m.id} 삭제`)},word('Delete','삭제'));
  del.onclick=()=>run(()=>ops.deleteMaterial(doc,m.id),PHYSICS_LABELS.deleteMaterial(m.id));
  const used=materialUsers(doc,m.id);
  list.append(el('li',{dataset:{material:m.id}},idText(m.id),' ',name,' ',k,' W/(m·K)',...propNodes,' ',save,' ',del,
   used.length?el('span',{},' · '+word('used by ','사용: '),idText(used.join(', '))):'',editors));
 }
 const add=el('form',{id:'cad-material-add',className:'cad-dimensions'});
 const name=el('input',{type:'text',required:true,maxLength:80,'aria-label':word('New material name','새 재료 이름'),placeholder:word('New material name','새 재료 이름')});
 const k=numberInput('',word('Thermal conductivity (W/(m·K))','열전도율 (W/(m·K))'));k.required=true;
 const fromLibrary=el('div',{className:'cad-library'});
 add.append(name,' ',k,' W/(m·K) ',el('button',{},word('Add material','재료 추가')));
 // a physmat material fills the name and conductivity (both still editable) and adds the other values
 // it lists in the same history entry; the document keeps the numbers, not their source
 // a picked material is added in one click beside the picker, with the same form and history entry as Add material
 const addPicked=el('button',{type:'button',id:'cad-material-library-add',hidden:true,disabled:!ops});
 const picker=mountLibraryPicker(fromLibrary,{word,state,version:doc.version,load:library,disabled:!ops,
  pick:m=>{addPicked.hidden=!m;if(!m)return;const bare=m.name.replace(/^physmat:/,'');name.value=bare;k.value=String(m.properties.thermal_conductivity.value);
   addPicked.textContent=word(`Add ${bare}`,`${bare} 추가`);}});
 addPicked.onclick=()=>add.requestSubmit();
 fromLibrary.querySelector('#cad-material-library label')?.after(' ',addPicked);
 add.onsubmit=e=>{e.preventDefault();const m=picker.picked();
  run(()=>{const made=ops.addMaterial(doc,{name:name.value,thermal_conductivity:k.valueAsNumber});let d=made.doc;
   if(m)for(const [key,value] of libraryProperties(m,doc.version).set)d=ops.setMaterialProperty(d,made.id,key,value);
   state.library.name='';return d;},PHYSICS_LABELS.addMaterial(name.value));};
 box.append(list,fromLibrary,add);
 return box;
}

function bodiesSection(doc,{word,run,ops,state}){
 const box=el('section',{id:'cad-bodies'},el('h3',{},word('Bodies','바디')));
 const rows=bodyRows(doc);
 for(const b of [...state.bodies])if(!rows.some(r=>r.body===b))state.bodies.delete(b);
 const list=el('ul',{'aria-label':word('Bodies (select to set)','바디 (골라서 설정)')});
 for(const r of rows){
  const pick=el('input',{type:'checkbox',checked:state.bodies.has(r.body),'aria-label':word(`Select ${cadBodyName(doc,r.body)}`,`${cadBodyName(doc,r.body)} 선택`)});
  pick.onchange=()=>{if(pick.checked)state.bodies.add(r.body);else state.bodies.delete(r.body);};
  const material=r.material?`${r.name??''} (${r.material})`:word('no material','재료 없음');
  list.append(el('li',{dataset:{body:r.body,missing:r.material?'':'material'}},pick,' ',idText(cadBodyName(doc,r.body)),' · ',material,
   ' · ',`${r.heat_source_density} W/m³`,r.mesh_size!==null?` · ${word('mesh','메시')} ${r.mesh_size} ${doc.unit}`:''));
 }
 const form=el('form',{id:'cad-body-settings',className:'cad-dimensions'});
 const material=el('select',{'aria-label':word('Material','재료'),translate:false});
 material.add(new Option(word('(keep)','(유지)'),''));material.add(new Option(word('(none)','(없음)'),'-'));
 for(const m of doc.materials??[])material.add(new Option(`${m.name} (${m.id})`,m.id));
 const source=numberInput('',word('Heat source density (W/m³), empty to keep','열원 밀도 (W/m³), 비우면 유지'));
 const size=numberInput('',word(`Body mesh size (${doc.unit}), empty to keep`,`바디 메시 크기 (${doc.unit}), 비우면 유지`));
 const clearSize=el('input',{type:'checkbox','aria-label':word('Clear the body mesh size','바디 메시 크기 지우기')});
 form.append(material,' ',source,' W/m³ ',size,' ',doc.unit,' ',el('label',{},clearSize,word(' clear mesh size',' 메시 크기 지우기')),' ',el('button',{},word('Set for selected bodies','고른 바디에 설정')));
 form.onsubmit=e=>{e.preventDefault();
  const bodies=rows.map(r=>r.body).filter(b=>state.bodies.has(b));
  if(!bodies.length){form.dataset.empty='1';return;}
  const set={},what=[];
  if(material.value){set.material=material.value==='-'?null:material.value;what.push('material');}
  if(source.value!==''){set.heat_source_density=source.valueAsNumber;what.push('heat_source_density');}
  if(clearSize.checked){set.mesh_size=null;what.push('mesh_size');}else if(size.value!==''){set.mesh_size=size.valueAsNumber;what.push('mesh_size');}
  if(!what.length)return;
  const words={en:what.map(w=>WHAT[w].en).join(', '),ko:what.map(w=>WHAT[w].ko).join(', ')};
  run(()=>ops.setBodySettings(doc,bodies,set),PHYSICS_LABELS.bodies(bodies.length,words));
 };
 box.append(list,form);
 return box;
}

function interfacesSection(doc,reply,{word,run,ops}){
 const box=el('section',{id:'cad-interfaces'},el('h3',{},word('Touching bodies','맞닿은 바디')));
 const rows=pairRows(doc,reply);
 if(!rows.length){box.append(el('p',{},word('No bodies touch.','맞닿은 바디가 없습니다.')));return box;}
 const list=el('ul',{'aria-label':word('Touching bodies','맞닿은 바디')});
 for(const r of rows){
  const item=el('li',{dataset:{pair:r.bodies.join('|'),state:r.state}},idText(r.bodies.map(b=>cadBodyName(doc,b)).join(' · ')),' ');
  if(r.touching){
   item.dataset.contact=r.unknown?'unknown':'known';
   item.append(r.unknown?el('span',{},word('contact unknown: the worker could not compute it',
    '접촉 알 수 없음: 작업기가 계산하지 못함'),' · '):`${Number(r.area_mm2.toPrecision(6))} mm² · `);
   const choice=el('select',{'aria-label':word(`State of ${r.bodies.join(' and ')}`,`${r.bodies.join('·')} 상태`)});
   // version 17 section 11.2: contact is offered for a touching pair from version 17; the two others as before
   for(const o of interfaceStateOptions(doc.version))choice.add(new Option(word(o.en,o.ko),o.value));
   choice.value=r.state;
   choice.onchange=()=>run(()=>ops.setInterfaceState(doc,r.bodies[0],r.bodies[1],choice.value),PHYSICS_LABELS.interface(r.bodies,choice.value));
   item.append(choice);
  }else{const w=notTouchingWords(r.state);item.append(el('span',{},word(w.en,w.ko)));}
  list.append(item);
 }
 box.append(list);
 return box;
}

const FIELD_WORDS=unit=>({
 // version 11: a displacement component left empty is free
 dx:[`x displacement (${unit}), empty: free`,`x 변위 (${unit}), 비우면 자유`],dy:[`y displacement (${unit}), empty: free`,`y 변위 (${unit}), 비우면 자유`],
 dz:[`z displacement (${unit}), empty: free`,`z 변위 (${unit}), 비우면 자유`],pa:['Pressure into the solid (Pa)','입체로 누르는 압력 (Pa)'],
 fx:['Total force x (N)','전체 힘 x (N)'],fy:['Total force y (N)','전체 힘 y (N)'],fz:['Total force z (N)','전체 힘 z (N)'],
 volts:['Potential (V)','전위 (V)'],kelvin:['Temperature (K)','온도 (K)'],coefficient:['Heat transfer coefficient (W/(m²·K))','열전달 계수 (W/(m²·K))'],
 ambient_kelvin:['Ambient temperature (K)','주변 온도 (K)'],flux:['Heat flux into the solid (W/m²)','입체로 들어가는 열유속 (W/m²)'],size:[`Mesh size (${unit})`,`메시 크기 (${unit})`]});

/** The most faces one condition lists (cad_document_v4 section 6, the reader's 1-128). */
export const CAD_CONDITION_FACES=128;
/**
 * The words for more selected faces than one condition takes, or null (the walk of batch 13). A condition given per
 * area (a temperature, a convection, a flux, a pressure, a support, a potential, a mesh size) is the same in parts, so
 * the words say to apply it in parts; a force is a total over its faces, and two parts would each carry it whole, so
 * the words say to choose fewer faces. Nothing is split for the user.
 */
export function conditionFacesText(kind,n){
 if(!(n>CAD_CONDITION_FACES))return null;
 const parts=Math.ceil(n/CAD_CONDITION_FACES),max=CAD_CONDITION_FACES;
 if(kind==='force')return {en:`A condition takes at most ${max} faces; ${n} are selected. A force is the total over its faces, so splitting it into two conditions would apply the whole force twice: select at most ${max} faces for this force. Nothing was changed.`,
  ko:`조건 하나에는 면이 ${max}개까지 들어갑니다. 지금 ${n}개를 골랐습니다. 힘은 그 면들 전체에 걸리는 합이라 조건 둘로 나누면 힘 전체가 두 번 걸립니다. 이 힘에는 면을 ${max}개 이하로 고르세요. 아무것도 바꾸지 않았습니다.`};
 return {en:`A condition takes at most ${max} faces; ${n} are selected. Apply it in ${parts} parts: select up to ${max} of these faces, apply, then select the rest and apply again with the same values. Nothing was changed.`,
  ko:`조건 하나에는 면이 ${max}개까지 들어갑니다. 지금 ${n}개를 골랐습니다. ${parts}번에 나눠 적용하세요: 이 면 중 ${max}개까지 골라 적용한 뒤, 나머지를 골라 같은 값으로 다시 적용하세요. 아무것도 바꾸지 않았습니다.`};
}

/**
 * Conditions on the selected faces (section 6): a kind and its values, Apply (Replace when the faces
 * hold another kind of the same category) and Remove by category. Studio refuses covered faces under
 * a thermal kind and an overlap without Replace in its own words before calling the operation.
 */
function conditionsSection(doc,reply,{word,run,ops,refuse,selection,note}){
 const box=el('section',{id:'cad-conditions'},el('h3',{},word('Conditions on selected faces','고른 면의 조건')));
 const form=el('form',{id:'cad-condition-form',className:'cad-dimensions'});
 const kind=el('select',{'aria-label':word('Condition kind','조건 종류')});
 for(const [k,[en,ko]] of Object.entries(CONDITION_KINDS))kind.add(new Option(word(en,ko),k));
 // version 10: the electric kinds (a potential; ground is 0 V), offered for version 10 models only
 if(doc.version>=10)for(const [k,[en,ko]] of Object.entries(ELECTRIC_KINDS))kind.add(new Option(word(en==='potential'?'potential (ground is 0 V)':en,ko==='전위'?'전위(접지는 0 V)':ko),k));
 // version 11: the structural kinds (supports, then loads)
 if(doc.version>=11)for(const [k,[en,ko]] of Object.entries(STRUCTURAL_KINDS))kind.add(new Option(word(en,ko),k));
 const fields=el('span',{id:'cad-condition-fields'}),words=FIELD_WORDS(doc.unit);
 const inputs={};
 // a displacement whose three components are all 0 is a fixed support: Studio offers that kind
 const zero=el('span',{id:'cad-condition-fixed-hint',hidden:true});
 const useFixed=el('button',{type:'button'},word('Use fixed support','고정 지지로 바꾸기'));
 useFixed.onclick=()=>{kind.value='fixed';drawFields();};
 zero.append(word('All three components are 0: a fixed support says the same.','세 성분이 모두 0이면 고정 지지와 같습니다.'),' ',useFixed,' ');
 const allZero=()=>kind.value==='displacement'&&['dx','dy','dz'].every(f=>inputs[f]?.value!==''&&inputs[f]?.valueAsNumber===0);
 const drawFields=()=>{
  fields.replaceChildren();for(const k of Object.keys(inputs))delete inputs[k];
  const kd=KINDS[kind.value];
  for(const f of kd.fields){inputs[f]=numberInput('',word(...words[f]));inputs[f].required=true;inputs[f].dataset.field=f;fields.append(inputs[f],' ');}
  for(const f of kd.optional??[]){inputs[f]=numberInput('',word(...words[f]));inputs[f].dataset.field=f;inputs[f].oninput=()=>{zero.hidden=!allZero();};fields.append(inputs[f],' ');}
  if(!kd.fields.length&&!(kd.optional??[]).length&&kd.category==='structural')
   fields.append(el('span',{},kind.value==='fixed'?word('every displacement component 0','모든 변위 성분 0'):word('no displacement normal to the face','면에 수직인 변위 0')),' ');
  zero.hidden=!allZero();fields.append(zero);
 };
 kind.onchange=drawFields;drawFields();
 const replace=el('input',{type:'checkbox','aria-label':word('Replace conditions of another kind','다른 종류의 조건 바꾸기')});
 form.append(kind,' ',fields,el('label',{},replace,word(' Replace',' 바꾸기')),' ',el('button',{},word('Apply to selected faces','고른 면에 적용')));
 const faces=()=>[...(selection.faces??[])].filter(r=>typeof r==='string'&&!r.startsWith('?'));
 const empty=()=>cadText(note,{en:'Select faces in the view or the face list first.',ko:'먼저 보기나 면 목록에서 면을 고르세요.'});
 form.onsubmit=e=>{e.preventDefault();
  const chosen=faces();if(!chosen.length)return empty();
  // the walk of batch 13: a condition lists at most CAD_CONDITION_FACES faces; more is said here, before the document
  // is touched, instead of the reader's "wrongly typed entry"
  const over=conditionFacesText(kind.value,chosen.length);if(over)return cadText(note,over);
  const k=kind.value,plan=applyPlan(doc,reply,chosen,k);
  if(plan.covered.length)return refuse({code:'CAD_CONDITION_INTERFACE',params:{face:plan.covered[0]}});
  // overlaps (another kind in the category, part of a condition, two conditions) are refused by the
  // category-aware operation itself (CAD_CONDITION_OVERLAP {face, condition, kind})
  const values=Object.fromEntries(KINDS[k].fields.map(f=>[f,inputs[f].valueAsNumber]));
  // a displacement writes only the components given; none is refused by the reader in its words
  for(const f of KINDS[k].optional??[])if(inputs[f].value!=='')values[f]=inputs[f].valueAsNumber;
  const use=replace.checked;
  // Replace names the conditions the faces left: the operation's notice gives their IDs, the plan
  // the faces and kinds
  const left=next=>{const ids=new Set(ops.cadOperationNotice?.(next)?.left??plan.others.map(o=>o.condition));
   return cadReplaceNotice(plan.others.filter(o=>ids.has(o.condition)));};
  run(()=>use?ops.replaceCondition(doc,chosen,k,values):ops.applyCondition(doc,chosen,k,values),
   PHYSICS_LABELS.condition(k,chosen.length,use&&plan.others.length>0),use?left:null);
 };
 const removers=el('p',{});
 const categories=[['thermal','Remove selected faces from thermal conditions','고른 면을 열 조건에서 빼기'],['mesh_size','Remove selected faces from mesh sizes','고른 면을 메시 크기에서 빼기']];
 if(doc.version>=10)categories.splice(1,0,['electric','Remove selected faces from electric conditions','고른 면을 전기 조건에서 빼기']);
 if(doc.version>=11)categories.splice(categories.length-1,0,['structural','Remove selected faces from structural conditions','고른 면을 구조 조건에서 빼기']);
 for(const [category,en,ko] of categories){
  const b=el('button',{type:'button',dataset:{category}},word(en,ko));
  b.onclick=()=>{const chosen=faces();if(!chosen.length)return empty();
   run(()=>ops.removeConditionFaces(doc,chosen,category),PHYSICS_LABELS.removeFaces(category,chosen.length));};
  removers.append(b,' ');
 }
 box.append(form,removers);
 return box;
}

function coveredSection(reply,{word}){
 const box=el('section',{id:'cad-covered'},el('h3',{},word('Covered faces','덮인 면')));
 const unknown=unknownCoverBodies(reply);
 const rows=replyFaces(reply).filter(f=>f.reference&&faceCover(f,unknown).state!=='exposed');
 if(!rows.length){box.hidden=true;return box;}
 const list=el('ul',{'aria-label':word('Covered faces','덮인 면')});
 for(const f of rows){
  const c=faceCover(f,unknown);
  list.append(el('li',{dataset:{face:f.reference,cover:c.state}},idText(f.reference),' · ',
   c.state==='covered'?word('covered: no thermal condition can apply','덮임: 열 조건을 둘 수 없음')
    :c.state==='unknown'?word('cover unknown: the contact of its body could not be computed','덮임 알 수 없음: 이 바디의 접촉을 계산하지 못함')
    :word(`partly covered: ${Number(c.exposed_mm2.toPrecision(6))} mm² exposed`,`일부 덮임: ${Number(c.exposed_mm2.toPrecision(6))} mm² 드러남`)));
 }
 box.append(list);
 return box;
}

const DIFFERS={geometry:['geometry','형상'],mesh:['mesh','메시'],physics:['physics','물리'],study:['study','스터디']};
function resultsSection(doc,{word,records,settings,state={},runPoint=null,runFresh=null,running=()=>false,amounts=null,render=()=>{},selection=null,reply=null,secondOrder=()=>null,flatSize=()=>null}){
 const box=el('section',{id:'cad-results'},el('h3',{},word('Results','결과')));
 const v6=records.filter(r=>cadResultName(r.result)==='cad-steady-heat-v4');
 const status=v6.map(r=>({record:r,...runStatus(r,doc,settings)}));
 const current=status.find(s=>s.current);
 // the line says the current model has no result only when no run of it is listed at all: a finished study run
 // below would otherwise read as nothing having been made (stage 8, the structural walk)
 const studyFamilies=['cad-transient-heat','cad-electric','cad-joule','cad-structural','cad-sweep','cad-modes','cad-buckling'];
 const currentStudy=records.some(r=>studyFamilies.includes(cadResultFamily(r.result))&&runStatus(r,doc,settings).current);
 if(!current){if(!currentStudy)box.append(el('p',{id:'cad-results-none'},word('No result of the current model yet.','현재 모델의 결과가 아직 없습니다.')));}
 else{
  const rows=resultRows(current.record),w=x=>`${Number(x.toPrecision(6))} W`;
  // version 16 section 4.9: a run that used a body accepted although the kernel's strict check fails it says so first
  const accepted=acceptedWarning(current.record);
  if(accepted){const p=el('p',{className:'cad-run-accepted',role:'note'});cadText(p,accepted);box.append(p);}
  const table=(caption,head,body,keys=null)=>{const t=el('table',{},el('caption',{},caption));const h=el('tr');for(const x of head)h.append(el('th',{},x));t.append(h);
   body.forEach((r,i)=>{const tr=el('tr',keys?{dataset:keys[i]}:{});for(const x of r)tr.append(el('td',{},x));t.append(tr);});return t;};
  // a face by its body and the words the face list uses (an enclosure's "Enclosure · z high"), its reference as the
  // cell's title; a reference without words is shown as it is
  const faceCell=ref=>{const words=cadFaceLabel(ref,word,current.record.document??doc);
   return words===ref?idText(ref):el('span',{translate:false,title:ref},`${String(ref).split('/')[0]} · ${words}`);};
  // the faces with a condition, then the insulated ones in one row (their count and summed rate, 0 W but for rounding);
  // each insulated face stays listed under the table, folded (batch 13: a part's hundreds of insulated rows came first)
  const held=rows.faces.filter(r=>r.condition),open=rows.faces.filter(r=>!r.condition);
  const sum=open.reduce((a,r)=>a+r.w,0);
  // the walk of batch 13: a condition by its kind first, its id after it ("convection (bc8)"), not the id alone
  const kindById=new Map(rows.conditions.map(c=>[c.condition,c.kind]));
  const conditionCell=id=>{const found=((current.record.document??doc).conditions??[]).find(c=>c.id===id);
   const k=kindById.get(id)??(found?kindOf(found):null);const [en,ko]=k?kindWords(k):[null,null];
   return en?el('span',{},word(en,ko),' (',idText(id),')'):idText(id);};
  const faceRows=[...held.map(r=>[faceCell(r.face),conditionCell(r.condition),w(r.w)]),
   ...(open.length?[[word(`${open.length} insulated face${open.length===1?'':'s'}`,`단열 면 ${open.length}개`),word('insulated','단열'),w(sum)]]:[])];
  const faceKeys=[...held.map(r=>({face:r.face})),...(open.length?[{insulated:String(open.length)}]:[])];
  const openList=open.length?el('details',{id:'cad-results-insulated'},el('summary',{},word(`The ${open.length} insulated face${open.length===1?'':'s'}`,`단열 면 ${open.length}개`)),
   el('ul',{},...open.map(r=>el('li',{dataset:{face:r.face}},faceCell(r.face),` · ${w(r.w)}`)))):null;
  box.append(
   table(word('Faces: heat out of the model','면: 모델 밖으로 나가는 열'),[word('Face','면'),word('Condition','조건'),word('Heat rate','열유량')],faceRows,faceKeys),
   ...(openList?[openList]:[]),
   table(word('Conditions','조건'),[word('Condition','조건'),word('Kind','종류'),word('Value','값'),word('Heat rate','열유량')],
    rows.conditions.map(r=>{const [en,ko]=kindWords(r.kind);return [idText(r.condition),word(en,ko),r.value,w(r.w)];})),
   table(word('Touching bodies: heat from the first body into the second','맞닿은 바디: 첫 바디에서 둘째 바디로 가는 열'),[word('Bodies','바디'),word('State','상태'),word('Heat rate','열유량'),word('Area','면적'),word('Mean flux','평균 열유속')],
    rows.interfaces.map(r=>[idText(r.bodies.map(b=>cadBodyName(current.record.document??doc,b)).join(' → ')),r.state==='separated'?word('separated','분리'):word('bonded','접합'),w(r.w),r.area_mm2===null?'—':`${Number(r.area_mm2.toPrecision(6))} mm²`,
     r.flux_w_m2===null?'—':`${Number(r.flux_w_m2.toPrecision(6))} W/m²`])),
   table(word('Bodies','바디'),[word('Body','바디'),word('Generated','발생 열'),word('Volume','부피'),word('Temperature','온도')],
    rows.bodies.map(r=>[idText(cadBodyName(current.record.document??doc,r.body)),w(r.generated_w),`${Number(r.volume_mm3.toPrecision(6))} mm³`,`${Number(r.minimum_k.toPrecision(6))}–${Number(r.maximum_k.toPrecision(6))} K`])),
   el('p',{id:'cad-results-balance'},word('Balance','수지')+` ${Number((rows.balance_w??0).toPrecision(3))} W`));
  // version 17 section 16: a separated pair the mesh does not part on more than 10 % of its touching area
  for(const w of separatedCoarseWords(current.record,b=>cadBodyName(current.record.document??doc,b))){
   const p=el('p',{className:'cad-run-separated-coarse validation-warning',role:'note',dataset:{pair:w.pair}});cadText(p,w);box.append(p);}
  // version 16 section 16: the conditions whose meshed amount differs from the asked one by more than 1 %
  mountAmounts(box,current.record,{word,ask:amounts});
  // stage 7c section 1.6: a run started with unconfirmed contact pairs says so
  const unconfirmed=unconfirmedRunText(current.record);
  if(unconfirmed){const p=el('p',{className:'cad-run-unconfirmed'});cadText(p,unconfirmed);box.append(p);}
  // version 12: the current steady run's exports
  if(doc.version>=12)mountExportMenu(box,current.record,{word});
 }
 const earlier=status.filter(s=>!s.current);
 if(earlier.length){
  const list=el('ul',{id:'cad-earlier-runs','aria-label':word('Earlier runs','이전 결과')});
  for(const s of earlier){
   const what=s.differs.map(d=>word(...DIFFERS[d])).join(', ');
   // numbered as in the Steady heat list; the run ID is the item's title
   const n=records.indexOf(s.record)+1;
   list.append(el('li',{dataset:{run:s.record.run??''},title:String(s.record.run??'')},word(`Run ${n}`,`결과 ${n}`),' · ',
    word(`computed from an earlier model (changed: ${what})`,`이전 모델로 계산함 (바뀐 것: ${what})`)));
  }
  box.append(el('h4',{},word('Earlier runs','이전 결과')),list);
 }
 // version 10 (cad_document_v10.md section 10): each study run, the newest open, current or earlier
 // version 11: a structural run is listed with them and shows its own results
 // version 12: a sweep run too, with its points
 // version 17: a modes run too, with its table and shapes
 const studies=records.filter(r=>['cad-transient-heat','cad-electric','cad-joule','cad-structural','cad-sweep','cad-modes','cad-buckling'].includes(cadResultFamily(r.result)));
 if(studies.length){
  state.studyResults??={};
  box.append(el('h4',{},word('Study runs','스터디 실행')));
  studies.forEach((r,k)=>{
   const st=runStatus(r,doc,settings),n=records.indexOf(r)+1,study=(r.document?.studies??[]).find(x=>x.id===r.study);
   const what=st.differs.map(d=>word(...DIFFERS[d])).join(', ');
   const head=el('summary',{},word(`Run ${n}`,`결과 ${n}`),' · ',idText(study?.name??r.study??''),' · ',
    st.current?word('current model','현재 모델'):word(`earlier model (changed: ${what})`,`이전 모델 (바뀐 것: ${what})`));
   const d=el('details',{dataset:{run:r.run??'',current:String(st.current)}},head);d.open=k===studies.length-1;
   // version 16 section 4.9: a body accepted although the kernel's strict check fails it, said first
   const accepted=acceptedWarning(r);if(accepted){const p=el('p',{className:'cad-run-accepted',role:'note'});cadText(p,accepted);d.append(p);}
   // version 12: the measured cost, shown only (it is not part of what the run means)
   const cost=measuredText(r);if(cost){const p=el('p',{className:'cad-run-measured'});cadText(p,cost);d.append(p);}
   // stage 7d-2 sections 5 and 6: what the run reused and why the rest was recomputed, beside its time; a run of
   // the current model that reused something may be run again with nothing reused
   if(cadResultName(r.result)!=='cad-sweep-v2')state.reuse??={};mountReuse(d,r,{word,state:state.reuse,again:runFresh&&st.current&&study&&!running()?()=>runFresh(study):null});
   // stage 7c section 1.6: the unconfirmed contact pairs the run used
   const unconfirmed=unconfirmedRunText(r);if(unconfirmed){const p=el('p',{className:'cad-run-unconfirmed'});cadText(p,unconfirmed);d.append(p);}
   // version 17 section 13: a current that passes where two conductors have no area in common
   const area=contactAreaText(r,b=>cadBodyName(r.document,b));
   if(area){const p=el('p',{className:'cad-run-contact-area validation-warning',role:'note'});cadText(p,area);d.append(p);}
   // version 17 section 16: a separated pair the mesh does not part on more than 10 % of its touching area
   for(const w of separatedCoarseWords(r,b=>cadBodyName(r.document,b))){
    const p=el('p',{className:'cad-run-separated-coarse validation-warning',role:'note',dataset:{pair:w.pair}});cadText(p,w);d.append(p);}
   // version 17 section 15: a mesh too coarse for the current; of a run opened from a file it comes with the amounts
   if(['cad-electric','cad-joule'].includes(cadResultFamily(r.result)))mountCurrentMesh(d,r,{word,name:b=>cadBodyName(r.document,b)});
   // version 16 section 16: what its conditions asked for and what the mesh gave them, where they differ
   mountAmounts(d,r,{word,ask:amounts&&(async x=>{const a=await amounts(x);keepCurrentMesh(x,a?.current_mesh);return a;})});
   // version 12 (cad_document_v12.md sections 9 and 10): the exports and the comparison with an
   // earlier run of the same study come first, so that the run's maps stay last
   if(doc.version>=12&&cadResultName(r.result)!=='cad-sweep-v2'){mountExportMenu(d,r,{word});state.compare??={};mountCompare(d,records,r,state.compare,{word,render,title:word(`Run ${n}`,`결과 ${n}`)});}
   if(cadResultName(r.result)==='cad-sweep-v2'){state.sweepResults??={};mountSweepResults(d,r,state.sweepResults,{word,runPoint,running});}
   // version 17 section 7: the modes table and the chosen mode's shape, drawn in the centre view
   else if(isModesRecord(r)){state.modesResults??={};mountModesResults(d,r,state.modesResults,{word,render,title:`${word(`Run ${n}`,`결과 ${n}`)} · ${study?.name??r.study??''}`,stale:staleResultText(st)});}
   // version 17 section 17.7: a buckling run's factors, shapes and prestress
   else if(isBucklingRecord(r)){state.bucklingResults??={};mountBucklingResults(d,r,state.bucklingResults,{word,render,title:`${word(`Run ${n}`,`결과 ${n}`)} · ${study?.name??r.study??''}`,stale:staleResultText(st),curved:solvedCurved(r,reply,st)});}
   else if(isStructuralRecord(r)){state.structureResults??={};mountStructureResults(d,r,state.structureResults,{word,render,title:`${word(`Run ${n}`,`결과 ${n}`)} · ${study?.name??r.study??''}`,stale:staleResultText(st),
    // version 16 section 18.2: the model's contact pairs, while the run's geometry is the current model's
    contacts:st.differs.includes('geometry')?null:reply?.contacts??null,
    // version 16 section 17: a face left straight is shown in the model, which takes the Graphics view back
    onFaces:selection?faces=>{selection.faces=faces;releaseCentre('structure');render();}:null,
    // version 16 section 20: a run too stiff at first order offers its study, while still at first order, second order
    toSecondOrder:secondOrder(r),
    flatSize:flatSize(r,st.current)});}
   // stage 8 (item 9): a map is drawn in the centre view, under a header naming the run
   else mountStudyResults(d,r,state.studyResults,{word,render,title:`${word(`Run ${n}`,`결과 ${n}`)} · ${study?.name??r.study??''}`,stale:staleResultText(st)});
   // version 14: the coupled solve's history, the thermoelastic heat and the thermal strain
   if(doc.version>=14||/-v3$/.test(r.result??''))mountCoupledResults(d,r,{word});
   // version 15: the meshes of a run on several meshes, the transfers between them and their maps
   state.transfers??={};mountTransfers(d,r,state.transfers,{word,render,title:`${word(`Run ${n}`,`결과 ${n}`)} · ${study?.name??r.study??''}`,stale:staleResultText(st)});
   box.append(d);
  });
 }
 return box;
}
