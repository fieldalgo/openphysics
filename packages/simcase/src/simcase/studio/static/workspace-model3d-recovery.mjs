// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Browser recovery of the 3D model (decision 2026-11-29, option C1; docs/packages/simcase/workspace.md,
// "3D models in browser recovery"): the 3D session text exactly as Save writes it
// (writeModel3dSession(document, null, records), format F2 unchanged) in the notebook recovery
// database (openphysics-studio-notebook version 1, store snapshots, no upgrade) under keys of its
// own: model3d (the latest record) and model3d-earlier (at most three, newest first). The optical
// and multiphysics recovery never reads these keys and this module never touches latest/earlier.
// The record is version 1 with today's keys (version, savedAt, session, savedFile?, openedFile?,
// openedCurrent?, project?, revision); 16 MiB per record. Over the limit the maps of some runs are
// left out (F3's values-only form of thermal-steady3d-run-v1); this module holds the store, the
// capture and the reader. R2: the tab writes the record (model3dRecoveryWanted, model3dStamp,
// model3dRecordExtra) through a second NotebookAutosave, says so in the footer (model3dFooter) and
// restores it from Workspace tools (restoredModel3dText).
import {isCadHeatType,isCadStudyType,isCadStructureType} from './workspace-cad-heat-record.mjs';
import {indexedNotebookStore} from './workspace-notebook-recovery.mjs';
import {writeModel3dSession,readModel3dSession,isModel3dSession,sessionParts,RUN_RECORD,TRANSIENT_RECORD,JOULE_RECORD,STRESS_RECORD,
 ELASTIC_RECORD,MODES_RECORD,CONTACT_RECORD,PLASTIC_RECORD,HYPER_RECORD,FRICTION_RECORD,FINITE_RECORD,DRIVEN_RECORD,INDUCTION_RECORD,PRESSURE_RECORD,
 AMODES_RECORD,MAGNETOSTATICS_RECORD,EDDY_RECORD,PIEZO_MODES_RECORD,PIEZO_HARMONIC_RECORD,TOPOLOGY_RECORD,CONJUGATE_RECORD,EXPLICIT_RECORD,MOVING_RECORD,
 MOISTURE_RECORD,HYGROTHERMAL_RECORD,PRESTRESSED_RECORD,CELL_STIFFNESS_RECORD,CELL_CONDUCTIVITY_RECORD,THERMO_STEADY_RECORD,THERMO_TRANSIENT_RECORD,ROTATING_RECORD} from './workspace-model3d-session.mjs';
import {recordKind} from './workspace-model3d-cells.mjs';
import {isModesRecord} from './workspace-cad-modes.mjs';
import {sessionJson,byteLength,sizeText} from './workspace-multiphysics-session.mjs';

/** The store keys of the 3D model's recovery records. */
export const MODEL3D_RECOVERY_KEYS=Object.freeze({latest:'model3d',earlier:'model3d-earlier'});
/** The largest recovery record text (the 16 MiB session limit). */
export const MAX_RECOVERY_BYTES=16*1024*1024;
/** The notebook recovery store on the 3D keys (same database, store and version). */
export const model3dRecoveryStore=(factory=globalThis.indexedDB)=>indexedNotebookStore(factory,{keys:MODEL3D_RECOVERY_KEYS});

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
// the decoded byte count of a base64 text (without decoding it)
const base64Bytes=text=>{const s=String(text).replace(/\s+/g,'');return Math.floor(s.length*3/4)-(s.endsWith('==')?2:s.endsWith('=')?1:0);};

/** F3's values-only form of a thermal-steady3d-run-v1 record, as the run route's
 * /record?maps=not%20kept writes it: maps "not kept" and the counts of its map (surface_nodes: the
 * surface temperature values, float32; surface_triangles: the indices, uint32, over three) in place
 * of the surface; document, document_sha256, values, mesh and the run's warnings unchanged. A values-only record is
 * returned as it is. T1 (H5): a thermal-transient3d-run-v1 record as its route writes it too, with
 * frames [] (its surface temperature is frames x surface nodes). S1: a mechanics-thermoelastic3d-run-v1
 * record as well (its counts from the temperature, one per surface node). */
export function valuesOnlyRecord(record){
 if(record?.maps==='not kept')return record;
 // a CAD steady heat, study (transient heat, electric, Joule) or structural run (order 1 or 2): its values without
 // the field and surface, its own and those of the other meshes of a run on several meshes (version 15 section 10),
 // and analysis_adapter 3, which only a record holding its split surface writes, back to 2
 // (and a natural-frequency run, version 17 section 4, and a buckling run, section 17.7: their values without their
 // shapes and maps)
 if(isCadHeatType(record?.result)||isCadStudyType(record?.result)||isCadStructureType(record?.result)||isModesRecord(record)||record?.result==='cad-buckling-v1'){
  const {field,surface,...summary}=record,out={...summary,maps:'not kept'};
  if(Array.isArray(out.meshes))out.meshes=out.meshes.map(m=>{const {field:f,surface:x,...rest}=m??{};return rest;});
  if(out.versions?.analysis_adapter===3)out.versions={...out.versions,analysis_adapter:2};
  return out;
 }
 const s=record?.surface,transient=record?.result===TRANSIENT_RECORD||record?.result===THERMO_TRANSIENT_RECORD;
 const warned=record?.warnings===undefined?{}:{warnings:record.warnings};   // what is wrong with the values stays with them
 if([ELASTIC_RECORD,MODES_RECORD,CONTACT_RECORD,PLASTIC_RECORD,HYPER_RECORD,FRICTION_RECORD,FINITE_RECORD,DRIVEN_RECORD,PRESSURE_RECORD,AMODES_RECORD,
  MAGNETOSTATICS_RECORD,EDDY_RECORD,PIEZO_MODES_RECORD,PIEZO_HARMONIC_RECORD,TOPOLOGY_RECORD,CONJUGATE_RECORD,EXPLICIT_RECORD,MOVING_RECORD,MOISTURE_RECORD,HYGROTHERMAL_RECORD,PRESTRESSED_RECORD,CELL_STIFFNESS_RECORD,CELL_CONDUCTIVITY_RECORD,ROTATING_RECORD].includes(recordKind(record?.result))&&isObject(s)&&typeof s.positions==='string'&&typeof s.indices==='string')
  return {result:record.result,run:record.run,document:record.document,document_sha256:record.document_sha256,values:record.values,mesh:record.mesh,
   ...(record.status==='stopped'?{status:record.status,error:record.error}:{}),   // a stopped path stays stopped
   maps:'not kept',...warned,counts:{surface_nodes:base64Bytes(s.positions)/12,surface_triangles:base64Bytes(s.indices)/12}};   // E1, M1, N1, W1, M2: no temperature
 if((record?.result!==RUN_RECORD&&!transient&&record?.result!==JOULE_RECORD&&record?.result!==STRESS_RECORD&&record?.result!==INDUCTION_RECORD&&record?.result!==THERMO_STEADY_RECORD)||!isObject(s)||typeof s.temperature!=='string'||typeof s.indices!=='string')throw new Error('Not a thermal-steady3d-run-v1 record with its map.');
 const frames=transient?record.frames.length:1;
 return {result:record.result,run:record.run,document:record.document,document_sha256:record.document_sha256,values:record.values,mesh:record.mesh,maps:'not kept',...warned,
  ...(transient?{frames:[]}:{}),counts:{surface_nodes:base64Bytes(s.temperature)/4/frames,surface_triangles:base64Bytes(s.indices)/12}};
}

const runName=i=>`Run ${i+1}`;
const andList=items=>items.length<2?items.join(''):items.slice(0,-1).join(', ')+' and '+items.at(-1);
/** The words a header adds when maps were left out: names, e.g. ['Run 1', 'Run 2']. */
export const notKeptText=names=>names.length?`kept for recovery in this browser without the maps of ${andList(names)}`:'kept for recovery in this browser';
/** The words of a run whose map is not kept (recovered without it, or opened values-only). */
export const NO_MAP_TEXT='Recompute this run to show its surface map.';

/**
 * The recovery text of the 3D model: Save's text (writeModel3dSession(document, null, records))
 * when it is at most 16 MiB. Over it, maps are kept while the text fits, the run shown in Results
 * first (shown: its index, or null), then the others newest first (the last run first); the first
 * that does not fit and every one after it is written values-only (valuesOnlyRecord). Returns
 * {ok: true, text, bytes, notKept} (notKept: the names of the runs written without their maps, in
 * run order) or, when even every run values-only is over the limit, {ok: false, code:
 * 'recovery-over-limit', bytes, message} and nothing is to be written.
 */
export function model3dRecoveryText(document,records=[],{shown=null,limit=MAX_RECOVERY_BYTES}={}){
 // a STEP file text counts once (session version 3): each run is measured without its texts
 const lent=sessionParts(document,records).runs,sizes=lent.map(r=>byteLength(sessionJson(r)));
 const bare=records.map(r=>r.maps==='kept'?valuesOnlyRecord(r):r),bareSizes=bare.map((r,i)=>r===records[i]?sizes[i]:byteLength(sessionJson(sessionParts(null,[r]).runs[0])));
 const fullBytes=byteLength(sessionJson(sessionOf(document,records)));
 if(fullBytes<=limit)return {ok:true,text:writeModel3dSession(document,null,records),bytes:fullBytes,notKept:[]};
 // every run values-only, then a map back for each run of the order while the text fits; the
 // length of the compact text is the sum of its runs' lengths and a fixed rest
 let bytes=byteLength(sessionJson(sessionOf(document,bare)));
 if(bytes>limit)return {ok:false,code:'recovery-over-limit',bytes,message:`The 3D model is ${sizeText(bytes)} without its maps, over the 16 MiB recovery limit. File › Save keeps it in a file.`};
 const order=[...(Number.isInteger(shown)&&records[shown]?[shown]:[]),...records.map((_,i)=>i).reverse().filter(i=>i!==shown)];
 const keep=new Set();
 for(const i of order){if(records[i].maps!=='kept')continue;const next=bytes+sizes[i]-bareSizes[i];if(next>limit)break;bytes=next;keep.add(i);}
 const chosen=records.map((r,i)=>keep.has(i)?r:bare[i]);
 const text=writeModel3dSession(document,null,chosen);
 return {ok:true,text,bytes:byteLength(text),notKept:records.map((r,i)=>r.maps==='kept'&&!keep.has(i)?runName(i):null).filter(Boolean)};
}
/** R2c (4.3): Messages, once, when the record leaves out maps: one plain line, the same whichever runs it leaves out,
 * so that it is said once and not again after each run ('' when none is left out). */
export const NOT_KEPT_MESSAGE='Save the project to keep the result maps: browser recovery keeps only the runs\' values.';
export const notKeptMessage=names=>names.length?NOT_KEPT_MESSAGE:'';
/** R2c: the tab's capture for NotebookAutosave: a function giving model3dRecoveryText's text (or throwing
 * its refusal with its code); once called it carries dropped (the runs written without their maps) and
 * note (notKeptMessage), which the autosave hands to its 'saved' state as it does for 2D. */
export function model3dRecoveryMake(document,records,{shown=null,limit=MAX_RECOVERY_BYTES}={}){
 const make=()=>{const out=model3dRecoveryText(document,records,{shown,limit});
  if(!out.ok)throw Object.assign(new Error(out.message),{code:out.code});
  make.dropped=out.notKept;make.note=notKeptMessage(out.notKept);return out.text;};
 return make;
}
// the session object writeModel3dSession writes (for its length only)
const sessionOf=(document,records)=>{const {document:d,runs,texts}=sessionParts(document,records);
 return {format:'openphysics-studio-session',version:1,application:'model3d',document:d,...(runs.length?{runs}:{}),...(texts?{texts}:{})};};

/** A stored 3D recovery record read for the Library: {offer, review, message}. offer: {savedAt,
 * session (readModel3dSession's), savedFile, openedFile, openedCurrent, project} as stored, or
 * null. review: true when a record is stored but cannot be offered (a newer session version, or
 * a record this Studio does not read): the page then does not adopt it, so no automatic save
 * replaces it until the user reviews it (NotebookAutosave.replaceReviewed). */
export function readModel3dRecovery(record){
 if(record==null)return {offer:null,review:false,message:''};
 try{
  if(record.version!==1||typeof record.savedAt!=='string'||!Number.isFinite(Date.parse(record.savedAt))||typeof record.session!=='string')throw new Error('Invalid 3D recovery record.');
  const doc=JSON.parse(record.session);
  if(!isModel3dSession(doc))throw new Error('The 3D recovery record holds no 3D model.');
  const session=readModel3dSession(doc);
  return {offer:{savedAt:record.savedAt,session,savedFile:record.savedFile??null,openedFile:record.openedFile??null,openedCurrent:typeof record.openedCurrent==='boolean'?record.openedCurrent:null,project:record.project??null},review:false,message:''};
 }catch(error){return {offer:null,review:true,message:error.message};}
}
/** Reads the latest 3D record and adopts it unless it needs review: {record, offer, review, message}. */
export async function loadModel3dRecovery(store){
 const record=await store.load(),read=readModel3dRecovery(record);
 if(!read.review)store.adopt(record);
 return {record:record??null,...read};
}

/** The length unit a run's positions are in: its map's, else its document's component's (a
 * values-only run has no map), else metres (the geometry document's default). */
export function runLengthUnit(record){
 if(typeof record?.surface?.unit==='string')return record.surface.unit;
 const comps=record?.document?.geometry?.components,name=record?.values?.component;
 const comp=isObject(comps)?(name in comps?comps[name]:Object.values(comps)[0]):null;
 return typeof comp?.length_unit==='string'?comp.length_unit:'m';
}

// ---- R2: the tab's writes ----
/** R2 (4.2): whether the tab keeps a 3D record: while the project holds a 3D model that has a run or a
 * committed edit since it was opened (a card just opened, or a file opened without runs, writes
 * nothing); never in a ?fresh=1 tab. */
export const model3dRecoveryWanted=({inProject,runs,committedSinceOpen,fresh})=>!!inProject&&!fresh&&(runs>0||!!committedSinceOpen);
/** R2 (4.2): the autosave stamp: the view's content stamp with the saved file, the opened file's match
 * and the project, so a save, a rename or a file change writes the record again. */
export const model3dStamp=(content,{savedFile=null,openedCurrent=null,project=null}={})=>JSON.stringify([content,savedFile,openedCurrent,project]);
/** R2: the record's file fields from the project file ({name, how: 'saved'|'opened', savedAt?}) and
 * whether the project still matches it. */
export function model3dRecordExtra({file,current,project}){
 // rememberFile's how: picker/download are saves; a file brought back by a restore (R3) is the record's saved
 // file while it has its save time, else the file the record was opened from
 const read=file&&(file.how==='opened'||(file.how==='recovered'&&!file.savedAt));
 const saved=file&&!read?{name:file.name,savedAt:file.savedAt??null,current:!!current}:null;
 const opened=read?file.name:null;
 return {savedFile:saved,openedFile:opened,openedCurrent:opened?!!current:null,project:project??null};
}
const RECOVERY_WORDS=Object.freeze({kept:'kept for recovery in this browser',updating:'updating browser recovery',unavailable:'browser recovery unavailable',
 conflict:'browser recovery changed in another tab'});
/** R2 (4.7): the footer while the 3D model is shown: saved in the project file as before; unsaved, with
 * what browser recovery holds (recovery: 'kept', 'updating', 'unavailable' or null, or the words). */
export function model3dFooter({saved,recovery}){
 if(saved)return '3D model saved in the project file';
 const words=RECOVERY_WORDS[recovery]??(typeof recovery==='string'&&recovery?recovery:null);
 return '3D model · not saved to a file'+(words?' · '+words:'');
}
const runsWords=n=>n?`${n} ${n===1?'run':'runs'}`:'no runs';
/** R3 (4.6): a stored 3D record as the Library offers it: {title, runs, names, savedAt, file, fileCurrent,
 * fileSavedAt} (the file fields as the 2D offers read them: the saved file with its time and match, else
 * the opened file and its match). offer: readModel3dRecovery's; title: the model's heading. */
export function model3dOfferItem(offer,title){
 const runs=offer.session.runs.length,saved=offer.savedFile;
 return {title,runs,names:offer.session.runs.map((_,i)=>runName(i)),savedAt:offer.savedAt,
  file:saved?.name??offer.openedFile??null,fileCurrent:saved?(typeof saved.current==='boolean'?saved.current:null):offer.openedCurrent??null,fileSavedAt:saved?.savedAt??null};
}
/** R2 (4.6): Messages after a restore. */
export const restoredModel3dText=(title,runs)=>`Restored ${title} (${runsWords(runs)}) from this browser, not recomputed.`;

// ---- R2b: several tabs (4.4) ----
/** R2b: the review before this tab's 3D model replaces the stored one: the 2D replace-review dialog's
 * words, with "3D model" for "notebook". prior: the stored record's line (runs and time), or null. */
export function model3dReviewWords({prior,runs,title}){
 return {title:'Replace browser recovery?',
  description:'This replaces the shared 3D recovery snapshot for this browser and server address. Save either 3D model to a session file first if you need both. Current inputs, results and Undo stay in this tab.',
  rows:[['Stored recovery',prior??'No stored 3D model'],['Replace with',`${runsWords(runs)} · ${title}`],['Current inputs and Undo','Kept'],['Other tabs','Their next automatic save will detect this replacement']],
  keep:'Keep stored recovery',replace:'Replace browser recovery',cancelled:'Browser recovery replacement cancelled. Both 3D models kept.'};
}
