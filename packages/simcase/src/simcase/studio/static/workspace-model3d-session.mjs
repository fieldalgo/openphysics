// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's session file (decision F2; docs/packages/simcase/workspace.md, "3D models"):
//   {"format":"openphysics-studio-session","version":1,"application":"model3d","document":{…},"view":{…}}
// version 1 holds the format 0.3 document of the model (a version 1 geometry block), the view it was
// saved with if any, and, when the model keeps runs, "runs": up to 10 thermal-steady3d-run-v1 records
// (the run route's /record, decision of 2026-11-28: an optional key of version 1, so a file without
// runs is byte for byte what it was). It is written compactly, keys in this order, and read back with
// every check before anything is used. The 16 MiB session limit applies.
// version 2 (T1, approved 2026-11-29): the document may be thermal.transient3d and runs may be
// thermal-transient3d-run-v1 records. A model is written as version 2 only when its document or a
// run is transient; otherwise as version 1, byte for byte. Version 1 holds steady documents and
// records only. Studio before T1 refuses version 2 in its own words (newer than it reads).
// S1: a mechanics.thermoelastic3d document and mechanics-thermoelastic3d-run-v1 records are version 2 too.
// version 3 (CAD stage 5a, cad_document_v7.md section 3): a CAD session whose document or runs hold
// STEP file texts writes each text once, in "texts" ({sha256: text}, in the order the texts first
// appear: the document, then the runs), and the document and each run hold their file entries
// without "text"; reading restores every document and record exactly. A session without file texts
// is written as before, byte for byte. Studio before stage 5a refuses version 3 (newer than it reads).
// parseSession (workspace-notebook.mjs) sends a file with application "model3d" here before its own
// version rules, so the other session files read exactly as before.
import {isWarnings} from './workspace-warnings.mjs';
import {sessionJson,sha256Hex,byteLength,sizeText} from './workspace-multiphysics-session.mjs';

import {isCadHeatRecord,isCadStudyRecord,isCadStructuralRecord} from './workspace-cad-heat-record.mjs';
import {isCadSweepRecord} from './workspace-cad-summary.mjs';
import {isCadModesRecord} from './workspace-cad-modes.mjs';
import {isCadBucklingRecord} from './workspace-cad-buckling.mjs';
// a CAD run: a steady heat record or, from version 10, a study run's record, or from version 11 a
// structural run's record (the readers)
// version 12: a sweep run's record (the reader)
const isCadRunRecord=r=>isCadHeatRecord(r)||isCadStudyRecord(r)||isCadStructuralRecord(r)||isCadSweepRecord(r)||isCadModesRecord(r)||isCadBucklingRecord(r);
import {HEX_ELASTIC_RECORD,HEX_MODES_RECORD,cellCount} from './workspace-model3d-cells.mjs';
import {isCadDocument} from './workspace-cad-document.mjs';
import {readCadDocument,validateCadDocument,CadDocumentError} from './workspace-cad-schema.mjs';

export const MODEL3D_APPLICATION='model3d';
/** The newest model3d session version this Studio reads and writes. */
export const MODEL3D_SESSION_VERSION=3;
const MAX_BYTES=16*1024*1024;
const KEYS=Object.freeze(['format','version','application','document','view','runs','texts']);
export const RUN_RECORD='thermal-steady3d-run-v1';
export const TRANSIENT_RECORD='thermal-transient3d-run-v1';
export const TRANSIENT_KIND='thermal.transient3d';
export const JOULE_RECORD='joule-steady3d-run-v1';
export const JOULE_KIND='joule.steady3d';
export const STRESS_RECORD='mechanics-thermoelastic3d-run-v1';
export const STRESS_KIND='mechanics.thermoelastic3d';
export const ELASTIC_RECORD='mechanics-elasticity3d-run-v1';
export const ELASTIC_KIND='mechanics.elasticity3d';
export const MODES_RECORD='mechanics-modes3d-run-v1';
export const MODES_KIND='mechanics.modes3d';
export const CONTACT_RECORD='mechanics-contact3d-run-v1';
export const CONTACT_KIND='mechanics.contact3d';
export const PLASTIC_RECORD='mechanics-plasticity3d-run-v1';
export const PLASTIC_KIND='mechanics.plasticity3d';
export const HYPER_RECORD='mechanics-hyperelasticity3d-run-v1';
export const HYPER_KIND='mechanics.hyperelasticity3d';
export const FRICTION_RECORD='mechanics-contact3d-friction-run-v1';   // F1: a contact document with friction
export const FINITE_RECORD='mechanics-finite-strain-plasticity3d-run-v1';   // large-strain plasticity
export const FINITE_KIND='mechanics.finite_strain_plasticity3d';
export const EXPLICIT_RECORD='mechanics-explicit-dynamics3d-run-v1';   // X1: explicit dynamics, one output time at a time
export const EXPLICIT_KIND='mechanics.explicit_dynamics3d';
// W1: the electromagnetic and acoustic kinds
export const DRIVEN_RECORD='em-driven3d-run-v1';
export const DRIVEN_KIND='em.driven3d';
export const INDUCTION_RECORD='em-induction-heating3d-run-v1';
export const INDUCTION_KIND='em.induction_heating3d';
export const PRESSURE_RECORD='acoustics-pressure3d-run-v1';
export const PRESSURE_KIND='acoustics.pressure3d';
export const AMODES_RECORD='acoustics-modes3d-run-v1';
export const AMODES_KIND='acoustics.modes3d';
// M2: magnetostatics, eddy currents and the piezoelectric modes and response
export const MAGNETOSTATICS_RECORD='em-magnetostatics3d-run-v1';
export const MAGNETOSTATICS_KIND='em.magnetostatics3d';
export const EDDY_RECORD='em-eddy-current3d-run-v1';
export const EDDY_KIND='em.eddy_current3d';
export const PIEZO_MODES_RECORD='piezoelectric-modes3d-run-v1';
export const PIEZO_MODES_KIND='piezoelectric.modes3d';
export const PIEZO_HARMONIC_RECORD='piezoelectric-harmonic3d-run-v1';
export const PIEZO_HARMONIC_KIND='piezoelectric.harmonic3d';
// R12: topology optimization
export const TOPOLOGY_RECORD='mechanics-topology3d-run-v1';
export const TOPOLOGY_KIND='mechanics.topology3d';
// C1: conjugate heat
export const CONJUGATE_RECORD='thermal-conjugate3d-run-v1';
export const CONJUGATE_KIND='thermal.conjugate3d';
// moving conductors
export const MOVING_RECORD='em-moving-conductor3d-run-v1';
export const MOVING_KIND='em.moving_conductor3d';
// 3D flow: Stokes and Navier–Stokes
export const STOKES3D_RECORD='flow-stokes3d-run-v1';
export const STOKES3D_KIND='flow.stokes3d';
export const NAVIER_STOKES3D_RECORD='flow-navier-stokes3d-run-v1';
export const NAVIER_STOKES3D_KIND='flow.navier_stokes3d';
const FLOW_FIELDS=Object.freeze(['speed','velocity_x','velocity_y','velocity_z','pressure']);
// moisture diffusion and swelling stress
export const MOISTURE_RECORD='moisture-transient3d-run-v1';
export const MOISTURE_KIND='moisture.transient3d';
export const HYGROTHERMAL_RECORD='mechanics-hygrothermal3d-run-v1';
export const HYGROTHERMAL_KIND='mechanics.hygrothermal3d';
// natural frequencies under a static load
export const PRESTRESSED_RECORD='mechanics-prestressed-modes3d-run-v1';
export const PRESTRESSED_KIND='mechanics.prestressed_modes3d';
// a periodic cell's effective stiffness and conductivity
export const CELL_STIFFNESS_RECORD='mechanics-homogenization3d-run-v1';
export const CELL_STIFFNESS_KIND='mechanics.homogenization3d';
export const CELL_CONDUCTIVITY_RECORD='thermal-homogenization3d-run-v1';
export const CELL_CONDUCTIVITY_KIND='thermal.homogenization3d';
// thermoelectric devices
export const THERMO_STEADY_RECORD='thermoelectric-steady3d-run-v1';
export const THERMO_STEADY_KIND='thermoelectric.steady3d';
export const THERMO_TRANSIENT_RECORD='thermoelectric-transient3d-run-v1';
export const THERMO_TRANSIENT_KIND='thermoelectric.transient3d';
// a spinning component
export const ROTATING_RECORD='mechanics-rotating-modes3d-run-v1';
export const ROTATING_KIND='mechanics.rotating_modes3d';
const STEADY_KIND='thermal.steady3d';
/**
 * The kinds this Studio runs, one row per row of the server's kind table (studio/run_kinds.py): its run
 * record, the session version that first holds it, and the surface fields its record keeps beside the
 * temperature. A session of any version whose document is of another kind is refused before anything
 * opens. A new kind is one row here. E1, M1: a kind without a temperature (heat: false) keeps its fields
 * in place of the temperature.
 */
const KIND_TABLE=Object.freeze([
 {kind:STEADY_KIND,record:RUN_RECORD,version:1,fields:[]},
 {kind:TRANSIENT_KIND,record:TRANSIENT_RECORD,version:2,fields:[]},
 {kind:JOULE_KIND,record:JOULE_RECORD,version:2,fields:['electric_potential','current_density_magnitude']},
 {kind:STRESS_KIND,record:STRESS_RECORD,version:2,fields:['displacement','von_mises_stress']},
 {kind:ELASTIC_KIND,record:ELASTIC_RECORD,version:2,fields:['displacement','von_mises_stress'],heat:false},
 {kind:MODES_KIND,record:MODES_RECORD,version:2,fields:['mode_shapes'],heat:false},
 // on hexahedra: records of their own, which an earlier Studio refuses by name
 {kind:ELASTIC_KIND,record:HEX_ELASTIC_RECORD,version:2,fields:['displacement','von_mises_stress'],heat:false},
 {kind:MODES_KIND,record:HEX_MODES_RECORD,version:2,fields:['mode_shapes'],heat:false},
 {kind:CONTACT_KIND,record:CONTACT_RECORD,version:2,fields:['displacement','von_mises_stress','contact_pressure'],heat:false},   // N1
 {kind:PLASTIC_KIND,record:PLASTIC_RECORD,version:2,fields:['displacement','von_mises_stress','equivalent_plastic_strain'],heat:false},
 {kind:HYPER_KIND,record:HYPER_RECORD,version:2,fields:['displacement','von_mises_stress','stretch'],heat:false},
 {kind:CONTACT_KIND,record:FRICTION_RECORD,version:2,fields:['displacement','von_mises_stress','contact_pressure','contact_state'],heat:false},{kind:FINITE_KIND,record:FINITE_RECORD,version:2,fields:['displacement','von_mises_stress','equivalent_plastic_strain','volume_ratio'],heat:false},   // F1
 // W1: a driven run that saved no fields keeps its surface without port_fields, so the driven row names none
 {kind:DRIVEN_KIND,record:DRIVEN_RECORD,version:2,fields:[],heat:false},
 {kind:INDUCTION_KIND,record:INDUCTION_RECORD,version:2,fields:['magnetic_flux_density_magnitude','loss_density','heat_flux_magnitude']},
 {kind:PRESSURE_KIND,record:PRESSURE_RECORD,version:2,fields:['frequency_fields'],heat:false},
 {kind:AMODES_KIND,record:AMODES_RECORD,version:2,fields:['mode_pressures'],heat:false},
 // M2: each magnetic field per surface triangle; a piezoelectric mode's shape, a frequency's |u|, |φ| and arg φ per node
 {kind:MAGNETOSTATICS_KIND,record:MAGNETOSTATICS_RECORD,version:2,fields:['magnetic_flux_density_magnitude','magnetic_flux_density_x','magnetic_flux_density_y','magnetic_flux_density_z','magnetic_field_magnitude','relative_permeability','current_density_magnitude'],heat:false},
 {kind:EDDY_KIND,record:EDDY_RECORD,version:2,fields:['magnetic_flux_density_magnitude','current_density_magnitude','joule_power_density'],heat:false},
 {kind:PIEZO_MODES_KIND,record:PIEZO_MODES_RECORD,version:2,fields:['mode_shapes'],heat:false},
 {kind:PIEZO_HARMONIC_KIND,record:PIEZO_HARMONIC_RECORD,version:2,fields:['frequency_fields'],heat:false},
 // R12: the densities per surface triangle, |u| of the final design per surface node
 {kind:TOPOLOGY_KIND,record:TOPOLOGY_RECORD,version:2,fields:['filtered_density','design_density','displacement_magnitude'],heat:false},
 // C1: the temperature (as a heat record keeps it) and the flow speed per surface node
 {kind:CONJUGATE_KIND,record:CONJUGATE_RECORD,version:2,fields:['velocity_magnitude']},
 // 3D flow: |u|, u_x, u_y, u_z and p per surface node
 {kind:STOKES3D_KIND,record:STOKES3D_RECORD,version:2,fields:FLOW_FIELDS,heat:false},
 {kind:NAVIER_STOKES3D_KIND,record:NAVIER_STOKES3D_RECORD,version:2,fields:FLOW_FIELDS,heat:false},
 // moving conductors: |B|, |J|, the Joule power density, |v| and the magnetic Péclet number per surface triangle
 {kind:MOVING_KIND,record:MOVING_RECORD,version:2,fields:['magnetic_flux_density_magnitude','current_density_magnitude','joule_power_density','speed','magnetic_peclet_number'],heat:false},
 // X1: u and |u| per surface node at the last output time; the kept instants are in steps
 {kind:EXPLICIT_KIND,record:EXPLICIT_RECORD,version:2,fields:['displacement','displacement_magnitude'],heat:false},
 // every kept stored time's fields, per surface node and per surface triangle
 {kind:MOISTURE_KIND,record:MOISTURE_RECORD,version:2,fields:['time_node_fields','time_triangle_fields'],heat:false},
 {kind:HYGROTHERMAL_KIND,record:HYGROTHERMAL_RECORD,version:2,fields:['time_node_fields','time_triangle_fields'],heat:false},
 // every mode's shape per surface node, and the static state: u per surface node, the stresses per surface triangle
 {kind:PRESTRESSED_KIND,record:PRESTRESSED_RECORD,version:2,fields:['mode_shapes','static_displacement','static_von_mises_stress',...['xx','yy','zz','xy','yz','xz'].map(c=>`static_stress_${c}`)],heat:false},
 // every unit load's fields, per surface node and per surface triangle
 {kind:CELL_STIFFNESS_KIND,record:CELL_STIFFNESS_RECORD,version:2,fields:['case_node_fields','case_triangle_fields'],heat:false},
 {kind:CELL_CONDUCTIVITY_KIND,record:CELL_CONDUCTIVITY_RECORD,version:2,fields:['case_node_fields','case_triangle_fields'],heat:false},
 // thermoelectric: V per surface node, |J| and |q| per surface triangle; a transient record keeps T at its frames
 {kind:THERMO_STEADY_KIND,record:THERMO_STEADY_RECORD,version:2,fields:['electric_potential','current_density_magnitude','heat_flux_magnitude']},
 {kind:THERMO_TRANSIENT_KIND,record:THERMO_TRANSIENT_RECORD,version:2,fields:[],timed:true},
 // a run without mode_shape_speed keeps its surface without shapes, so the row names none
 {kind:ROTATING_KIND,record:ROTATING_RECORD,version:2,fields:[],heat:false}]);
export const MODEL3D_KINDS=Object.freeze([...new Set(KIND_TABLE.map(k=>k.kind))]);   // F1: a kind may have two records
const rowOfKind=kind=>KIND_TABLE.find(k=>k.kind===kind)||null;
const rowOfRecord=result=>KIND_TABLE.find(k=>k.record===result)||null;
const andList=items=>items.length<2?items.join(''):`${items.slice(0,-1).join(', ')} and ${items.at(-1)}`;
const orList=items=>items.length<2?items.join(''):`${items.slice(0,-1).join(', ')} or ${items.at(-1)}`;
/** The refusal of a document of a kind this Studio does not run (null when it runs it, or has no physics). */
function unknownKind(document){
 const kind=documentKind(document);
 return kind===null||rowOfKind(kind)?null:`This model3d session holds a ${kind} document, which this Studio does not run; it runs ${andList(MODEL3D_KINDS)} documents.`;
}
export const MAX_RUNS=10;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const fail=message=>{throw new Error(message);};

/** Whether a parsed session file holds a 3D model (it is then read here, whatever its version). */
export const isModel3dSession=doc=>isObject(doc)&&doc.format==='openphysics-studio-session'&&doc.application===MODEL3D_APPLICATION;

/** The document's digest: SHA-256 of its compact JSON text, keys in the order the document holds them. */
export const documentDigest=doc=>sha256Hex(sessionJson(doc));

/** JSON with every object's keys sorted: the same text for equal values, whatever their key order. */
export function canonicalJson(value){
 if(Array.isArray(value))return `[${value.map(canonicalJson).join(',')}]`;
 if(isObject(value))return `{${Object.keys(value).sort().map(k=>`${JSON.stringify(k)}:${canonicalJson(value[k])}`).join(',')}}`;
 return JSON.stringify(value);
}
/** SHA-256 of canonicalJson: a digest that ignores key order (values, maps, documents of runs). */
export const canonicalDigest=value=>sha256Hex(canonicalJson(value));
/** Whether the kept mesh view is of the current model: the current document's check meshes the same key. */
export function meshIsCurrent(view,check){return !!view&&!!check?.mesh?.ok&&check.mesh.key===view.key;}
/** Whether a run is of the current geometry: its document's geometry equals the model's, compared canonically. */
export function runIsCurrent(record,doc){return !!record&&!!doc&&canonicalDigest(record.document?.geometry??null)===canonicalDigest(doc.geometry);}

/** The type of the document's one physics entry, or null. */
export function documentKind(document){
 const physics=isObject(document)&&isObject(document.physics)?Object.values(document.physics).filter(isObject):[];
 return physics.length===1&&typeof physics[0].type==='string'?physics[0].type:null;
}
/** The version a model is written as: 2 when its document or a run is of a kind after steady heat
 * (thermal.transient3d, and since J1 joule.steady3d, since S1 mechanics.thermoelastic3d), else 1. */
export const sessionVersion=(document,runs=[])=>
 (rowOfKind(documentKind(document))?.version??1)>1||runs.some(r=>isObject(r)&&r.result!==RUN_RECORD)?2:1;
const recordWords=version=>orList(KIND_TABLE.filter(k=>k.version<=version).map(k=>k.record));

// ---- one copy of each STEP file text (version 3) ----------------------------------------------------
const hasTexts=doc=>isObject(doc)&&Array.isArray(doc.files)&&doc.files.some(f=>isObject(f)&&typeof f.text==='string');
/** A CAD document with its file entries' texts moved into `table` (Map sha256 -> text, first
 * appearance first); the document itself is not changed. Two texts under one sha256 are refused. */
function lendTexts(doc,table){
 if(!hasTexts(doc))return doc;
 return {...doc,files:doc.files.map(f=>{
  if(!isObject(f)||typeof f.text!=='string')return f;
  const held=table.get(f.sha256);
  if(held!==undefined&&held!==f.text)fail(`Two file texts of the 3D model have the same SHA-256 ${f.sha256}.`);
  table.set(f.sha256,f.text);
  const {text,...entry}=f;return entry;
 })};
}
const lendRecord=(r,table)=>isObject(r)&&hasTexts(r.document)?{...r,document:lendTexts(r.document,table)}:r;
/**
 * The parts a session writes for a document and its runs: {document, runs, texts} with every file
 * text held once in `texts` ({sha256: text}, or null when there is none). Recovery and Save measure
 * their sizes on these parts, so a text counts once.
 */
export function sessionParts(document,runs=[]){
 const table=new Map(),d=lendTexts(document,table),rs=runs.map(r=>lendRecord(r,table));
 return {document:d,runs:rs,texts:table.size?Object.fromEntries(table):null};
}
/** The texts table of a read session restored into a document: every entry without text gets its
 * text from the table by sha256 (refused when the table has none). `used` collects the keys used. */
function restoreTexts(doc,table,used){
 if(!isObject(doc)||!Array.isArray(doc.files))return doc;
 return {...doc,files:doc.files.map(f=>{
  if(!isObject(f)||Object.hasOwn(f,'text'))return f;
  if(!Object.hasOwn(table,f.sha256))fail(`The model3d session has no text for file ${f.id ?? ''} (SHA-256 ${f.sha256}).`);
  used.add(f.sha256);
  const {id,name,sha256,bytes,...rest}=f;return {id,name,sha256,bytes,text:table[f.sha256],...rest};
 })};
}

/** The session text of a 3D model: its document, its view when given (not part of Undo), and its
 * kept runs when there are any; version 3 holds each STEP file text once. */
export function writeModel3dSession(document,view=null,runs=[]){
 checkDocument(document);
 const cad=isCadDocument(document);
 if(cad&&runs.some(r=>!isCadRunRecord(r)))fail('CAD sessions cannot contain incompatible solver runs.');
 const parts=cad?sessionParts(document,runs):{document,runs,texts:null};
 const version=parts.texts?3:sessionVersion(document,runs);
 const out={format:'openphysics-studio-session',version,application:MODEL3D_APPLICATION,document:parts.document};
 if(view!==null&&view!==undefined){if(!isObject(view))fail('The model3d session has an invalid view.');out.view=view;}
 if(runs.length>MAX_RUNS)fail(`The 3D model keeps at most ${MAX_RUNS} runs.`);
 runs.forEach((r,i)=>{if(!cad&&!isRecord(r,version))fail(`Run ${i+1} of the 3D model is not a ${recordWords(version)} record.`);});
 if(runs.length)out.runs=parts.runs;
 if(parts.texts)out.texts=parts.texts;
 const text=sessionJson(out),bytes=byteLength(text);
 if(bytes>MAX_BYTES)fail(`The 3D model is ${sizeText(bytes)}, over the 16 MiB session limit.`);
 return text;
}

/** A CAD document is checked as version 4 when written; a read one of version 1-4 comes back as version 4. */
function cadDocument(document,read){
 try{return read?readCadDocument(document):validateCadDocument(document);}
 catch(e){
  if(!(e instanceof CadDocumentError))throw e;
  const out=new Error(e.code==='CAD_VERSION_NEWER'?e.message:`Invalid or unsupported CAD document (${e.code}${e.path?' at '+e.path:''}): ${e.message}`);
  out.code=e.code;out.path=e.path;throw out;
 }
}

function checkDocument(document,read=false){
 if(!isObject(document))fail('The model3d session holds no document.');
 if(isCadDocument(document))return cadDocument(document,read);
 if(document.openphysics!=='0.3')fail('The model3d session holds a document that is not format 0.3.');
 if(!isObject(document.geometry)||document.geometry.version!==1)fail('The model3d session holds a document without a version 1 geometry block.');
 const unknown=unknownKind(document);if(unknown)fail(unknown);
 return document;
}

const HEX64=/^[0-9a-f]{64}$/;
// the mesh counts are written into the run page, so a record holds them as numbers only
const isCount=n=>Number.isSafeInteger(n)&&n>=0;
const isFrames=f=>Array.isArray(f)&&f.every((v,i)=>Number.isInteger(v)&&v>=0&&(i===0||v>f[i-1]));
/** A run record as the run route's /record answers it, with its surface map when maps are kept, its
 * counts otherwise: thermal-steady3d-run-v1, and in a version 2 session also
 * thermal-transient3d-run-v1 (its kept frames: the surface temperature is frames x nodes) and (J1)
 * joule-steady3d-run-v1 (its map also keeps V per node and |J| per triangle) and (S1)
 * mechanics-thermoelastic3d-run-v1 (its map also keeps u per node and the von Mises stress per triangle). */
export function isRecord(r,version=1){
 const row=isObject(r)?rowOfRecord(r.result):null;
 if(!row||row.version>version||typeof r.run!=='string'||!HEX64.test(r.document_sha256??''))return false;
 const transient=row.record===TRANSIENT_RECORD||row.timed===true,times=row.timed?r.values?.study?.time:r.values?.time;
 if(!isObject(r.document)||r.document.openphysics!=='0.3'||!isObject(r.values)||!isObject(r.mesh))return false;
 if(!isCount(r.mesh.nodes)||!isCount(cellCount(r.mesh)))return false;
 const hex=r.result===HEX_ELASTIC_RECORD||r.result===HEX_MODES_RECORD;
 if(hex!==(r.mesh.hexahedra!==undefined)||(hex&&![8,27].includes(r.mesh.nodes_per_cell)))return false;
 if(Object.hasOwn(r,'warnings')&&!isWarnings(r.warnings))return false;
 if(transient&&(!isFrames(r.frames)||!isObject(times)||!Array.isArray(times.values)))return false;
 if(r.maps==='kept')return isObject(r.surface)&&['positions','indices',...(row.heat===false?[]:['temperature']),...row.fields].every(k=>typeof r.surface[k]==='string')
  &&(!transient||(r.frames.length>=1&&isFrames(r.surface.frames)&&r.surface.frames.join()===r.frames.join()));
 return r.maps==='not kept'&&isObject(r.counts)&&(!transient||r.frames.length===0);
}

/** A version 3 session with its texts restored into the document and the runs (then read as a
 * CAD session of version 1 or 2 is): the table must be an object of SHA-256 keys to texts whose
 * SHA-256 they are, every key used, and only a CAD session holds it. */
function readTexts(doc){
 const table=doc.texts;
 if(doc.version!==3||!isObject(table)||!Object.keys(table).length)fail('Only a version 3 model3d session holds file texts, and it holds at least one.');
 if(!isCadDocument(doc.document))fail('Only a CAD model3d session holds file texts.');
 for(const [key,text] of Object.entries(table))
  if(!HEX64.test(key)||typeof text!=='string'||sha256Hex(text)!==key)fail(`The model3d session holds a file text whose SHA-256 is not ${key}.`);
 const used=new Set(),document=restoreTexts(doc.document,table,used);
 const runs=Array.isArray(doc.runs)?doc.runs.map(r=>isObject(r)&&isObject(r.document)?{...r,document:restoreTexts(r.document,table,used)}:r):doc.runs;
 const unused=Object.keys(table).find(k=>!used.has(k));
 if(unused)fail(`The model3d session holds a file text that no document uses (SHA-256 ${unused}).`);
 const {texts,...rest}=doc;
 return {...rest,document,...(runs===undefined?{}:{runs})};
}

/** A parsed model3d session file checked: {application, version, document, view, runs}. */
export function readModel3dSession(doc){
 if(Number.isInteger(doc.version)&&doc.version>MODEL3D_SESSION_VERSION)
  fail(`This model3d session is version ${doc.version}, newer than this Studio reads (version ${MODEL3D_SESSION_VERSION}). Open it in a newer Studio.`);
 if(![1,2,3].includes(doc.version))fail('Unsupported model3d session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the model3d session.`);
 if(doc.version===3||Object.hasOwn(doc,'texts'))doc=readTexts(doc);
 const document=checkDocument(doc.document,true);
 if(Object.hasOwn(doc,'view')&&!isObject(doc.view))fail('The model3d session has an invalid view.');
 const runs=doc.runs??[];
 const cad=isCadDocument(doc.document);
 if(cad&&Array.isArray(runs)&&doc.version!==3&&doc.version!==(runs.length?2:1))fail('Expected version 2 for a CAD session with heat runs and version 1 without runs.');
 if(doc.version===3&&!cad)fail('Only a CAD model3d session is version 3.');
 if(!Array.isArray(runs))fail('The model3d session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The model3d session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 if(doc.version===1&&documentKind(doc.document)!==null&&documentKind(doc.document)!==STEADY_KIND)fail(`A version 1 model3d session holds no ${documentKind(doc.document)} document.`);
 runs.forEach((r,i)=>{if(cad&&!isCadRunRecord(r))fail(`Invalid CAD heat record in Run ${i+1}.`);
  if(!cad&&!isRecord(r,doc.version))fail(`Run ${i+1} of the model3d session is not a ${recordWords(doc.version)} record.`);});
 return {application:MODEL3D_APPLICATION,version:doc.version,document,view:doc.view??null,runs};
}
