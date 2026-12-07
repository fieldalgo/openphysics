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
// parseSession (workspace-notebook.mjs) sends a file with application "model3d" here before its own
// version rules, so the other session files read exactly as before.
import {sessionJson,sha256Hex,byteLength,sizeText} from './workspace-multiphysics-session.mjs';

import {isCadHeatRecord} from './workspace-cad-heat-record.mjs';
import {isCadDocument} from './workspace-cad-document.mjs';
import {readCadDocument,validateCadDocument,CadDocumentError} from './workspace-cad-schema.mjs';

export const MODEL3D_APPLICATION='model3d';
/** The newest model3d session version this Studio reads and writes. */
export const MODEL3D_SESSION_VERSION=2;
const MAX_BYTES=16*1024*1024;
const KEYS=Object.freeze(['format','version','application','document','view','runs']);
export const RUN_RECORD='thermal-steady3d-run-v1';
export const TRANSIENT_RECORD='thermal-transient3d-run-v1';
export const TRANSIENT_KIND='thermal.transient3d';
export const JOULE_RECORD='joule-steady3d-run-v1';
export const JOULE_KIND='joule.steady3d';
export const STRESS_RECORD='mechanics-thermoelastic3d-run-v1';
export const STRESS_KIND='mechanics.thermoelastic3d';
const STEADY_KIND='thermal.steady3d';
/**
 * The kinds this Studio runs, one row per row of the server's kind table (studio/run_kinds.py): its run
 * record, the session version that first holds it, and the surface fields its record keeps beside the
 * temperature. A session of any version whose document is of another kind is refused before anything
 * opens. A new kind is one row here.
 */
const KIND_TABLE=Object.freeze([
 {kind:STEADY_KIND,record:RUN_RECORD,version:1,fields:[]},
 {kind:TRANSIENT_KIND,record:TRANSIENT_RECORD,version:2,fields:[]},
 {kind:JOULE_KIND,record:JOULE_RECORD,version:2,fields:['electric_potential','current_density_magnitude']},
 {kind:STRESS_KIND,record:STRESS_RECORD,version:2,fields:['displacement','von_mises_stress']}]);
export const MODEL3D_KINDS=Object.freeze(KIND_TABLE.map(k=>k.kind));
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

/** The session text of a 3D model: its document, its view when given (not part of Undo), and its
 * kept runs when there are any. */
export function writeModel3dSession(document,view=null,runs=[]){
 checkDocument(document);
 const cad=isCadDocument(document);
 if(cad&&runs.some(r=>!isCadHeatRecord(r)))fail('CAD sessions cannot contain incompatible solver runs.');
 const version=sessionVersion(document,runs);
 const out={format:'openphysics-studio-session',version,application:MODEL3D_APPLICATION,document};
 if(view!==null&&view!==undefined){if(!isObject(view))fail('The model3d session has an invalid view.');out.view=view;}
 if(runs.length>MAX_RUNS)fail(`The 3D model keeps at most ${MAX_RUNS} runs.`);
 runs.forEach((r,i)=>{if(!cad&&!isRecord(r,version))fail(`Run ${i+1} of the 3D model is not a ${recordWords(version)} record.`);});
 if(runs.length)out.runs=runs;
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
 const transient=row.record===TRANSIENT_RECORD;
 if(!isObject(r.document)||r.document.openphysics!=='0.3'||!isObject(r.values)||!isObject(r.mesh))return false;
 if(!isCount(r.mesh.nodes)||!isCount(r.mesh.tetrahedra))return false;
 if(transient&&(!isFrames(r.frames)||!isObject(r.values.time)||!Array.isArray(r.values.time.values)))return false;
 if(r.maps==='kept')return isObject(r.surface)&&['positions','indices','temperature',...row.fields].every(k=>typeof r.surface[k]==='string')
  &&(!transient||(r.frames.length>=1&&isFrames(r.surface.frames)&&r.surface.frames.join()===r.frames.join()));
 return r.maps==='not kept'&&isObject(r.counts)&&(!transient||r.frames.length===0);
}

/** A parsed model3d session file checked: {application, version, document, view, runs}. */
export function readModel3dSession(doc){
 if(Number.isInteger(doc.version)&&doc.version>MODEL3D_SESSION_VERSION)
  fail(`This model3d session is version ${doc.version}, newer than this Studio reads (version ${MODEL3D_SESSION_VERSION}). Open it in a newer Studio.`);
 if(doc.version!==1&&doc.version!==2)fail('Unsupported model3d session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the model3d session.`);
 const document=checkDocument(doc.document,true);
 if(Object.hasOwn(doc,'view')&&!isObject(doc.view))fail('The model3d session has an invalid view.');
 const runs=doc.runs??[];
 const cad=isCadDocument(doc.document);
 if(cad&&Array.isArray(runs)&&doc.version!==(runs.length?2:1))fail('Expected version 2 for a CAD session with heat runs and version 1 without runs.');
 if(!Array.isArray(runs))fail('The model3d session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The model3d session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 if(doc.version===1&&documentKind(doc.document)!==null&&documentKind(doc.document)!==STEADY_KIND)fail(`A version 1 model3d session holds no ${documentKind(doc.document)} document.`);
 runs.forEach((r,i)=>{if(cad&&!isCadHeatRecord(r))fail(`Invalid CAD heat record in Run ${i+1}.`);
  if(!cad&&!isRecord(r,doc.version))fail(`Run ${i+1} of the model3d session is not a ${recordWords(doc.version)} record.`);});
 return {application:MODEL3D_APPLICATION,version:doc.version,document,view:doc.view??null,runs};
}
