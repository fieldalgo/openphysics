// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D magnetics sessions: {format: 'openphysics-studio-session', version: 2, application: 'magnetics2d',
// document, runs: [studio-magnetics2d-run-v1 record]} (K5). Each record is checked against its kind's row of
// KIND_TABLE; a session holding a kind this Studio does not run is refused in its own words.
import {sessionJson,sha256Hex,byteLength,sizeText} from './workspace-multiphysics-session.mjs';
import {RECORD,EDDY,MACHINE,STATIC,HARMONIC,HEATING,isRecord,W} from './workspace-magnetics2d.mjs';
import {isWarnings} from './workspace-warnings.mjs';

export const MAGNETICS2D_APPLICATION='magnetics2d';
export const MAGNETICS2D_SESSION_VERSION=2;
export const MAX_RUNS=4;
export const MAX_BYTES=40*1024*1024;
const KEYS=['format','version','application','document','runs'];
//: kind, its fields, whether a rotor is drawn turned. A record of the core loss has core_loss_density besides
export const KIND_TABLE=Object.freeze([
 {kind:EDDY,fields:['magnetic_flux_density_magnitude','magnetic_flux_density_x','magnetic_flux_density_y','magnetic_vector_potential','current_density'],rotor:false},
 {kind:MACHINE,fields:['magnetic_flux_density_magnitude','magnetic_flux_density_x','magnetic_flux_density_y','magnetic_vector_potential','current_density'],rotor:true},
 {kind:STATIC,fields:['magnetic_flux_density_magnitude','magnetic_flux_density_x','magnetic_flux_density_y','magnetic_vector_potential','current_density'],rotor:true},
 {kind:HARMONIC,fields:['magnetic_flux_density_magnitude','magnetic_vector_potential','current_density'],rotor:false},
 {kind:HEATING,fields:['magnetic_flux_density_magnitude','magnetic_vector_potential','current_density','joule_power_density','temperature'],rotor:false},
]);
export const MAGNETICS2D_KINDS=KIND_TABLE.map(r=>r.kind);
const fail=m=>{throw new Error(m);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
export function canonicalJson(value){
 if(Array.isArray(value))return `[${value.map(canonicalJson).join(',')}]`;
 if(isObject(value))return `{${Object.keys(value).sort().map(k=>`${JSON.stringify(k)}:${canonicalJson(value[k])}`).join(',')}}`;
 return JSON.stringify(value);
}
export const canonicalDigest=value=>sha256Hex(canonicalJson(value));
const kindOfDocument=doc=>{const p=doc?.physics;return isObject(p)&&Object.keys(p).length===1?Object.values(p)[0]?.type??null:null;};
function checkKind(kind){
 if(!MAGNETICS2D_KINDS.includes(kind))fail(W.older_session.replace('{kind}',String(kind)).replace('{kinds}',MAGNETICS2D_KINDS.join(', ')));
 return KIND_TABLE.find(r=>r.kind===kind);
}
function checkRecord(r,i){
 if(!isRecord(r))fail(`Run ${i+1} of the magnetics2d session is not a ${RECORD} record.`);
 const row=checkKind(r.kind);
 for(const f of row.fields)if(!Array.isArray(r.frames[f])||r.frames[f].length!==r.kept.length)fail(`Run ${i+1} lacks the ${f} maps of its kept instants.`);
 for(const [f,spec] of Object.entries(r.fields??{}))if(r.frames[f]?.length!==(spec?.frames===1?1:r.kept.length))fail(`Run ${i+1} lacks the ${f} maps of its kept instants.`);
 if('warnings' in r&&!isWarnings(r.warnings))fail(`Run ${i+1} has warnings that are not a list of them.`);
 if(row.rotor&&!Number.isInteger(r.mesh.rotor_nodes))fail(`Run ${i+1} lacks its rotor node count.`);
}
export function writeMagnetics2dSession(document,runs=[]){
 if(!isObject(document))fail('The magnetics2d session has no document.');
 checkKind(kindOfDocument(document));
 if(runs.length>MAX_RUNS)fail(`2D magnetics keeps at most ${MAX_RUNS} runs.`);
 runs.forEach(checkRecord);
 const out={format:'openphysics-studio-session',version:MAGNETICS2D_SESSION_VERSION,application:MAGNETICS2D_APPLICATION,document};
 if(runs.length)out.runs=runs;
 const text=sessionJson(out),bytes=byteLength(text);
 if(bytes>MAX_BYTES)fail(`The 2D magnetics session is ${sizeText(bytes)}, over its ${sizeText(MAX_BYTES)} limit.`);
 return text;
}
export const isMagnetics2dSession=doc=>isObject(doc)&&doc.format==='openphysics-studio-session'&&doc.application===MAGNETICS2D_APPLICATION;
export function readMagnetics2dSession(doc){
 if(!isMagnetics2dSession(doc))fail('This file is not a 2D magnetics session. Open a model document with Open document.');
 if(Number.isInteger(doc.version)&&doc.version>MAGNETICS2D_SESSION_VERSION)
  fail(`This magnetics2d session is version ${doc.version}, newer than this Studio reads (version ${MAGNETICS2D_SESSION_VERSION}). Open it in a newer Studio.`);
 if(doc.version!==MAGNETICS2D_SESSION_VERSION)fail('Unsupported magnetics2d session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the magnetics2d session.`);
 if(!isObject(doc.document))fail('The magnetics2d session has no document.');
 checkKind(kindOfDocument(doc.document));
 const runs=doc.runs??[];
 if(!Array.isArray(runs))fail('The magnetics2d session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The magnetics2d session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 runs.forEach(checkRecord);
 return {application:MAGNETICS2D_APPLICATION,version:doc.version,document:doc.document,runs};
}
export const sessionFileName=(title,when=new Date())=>`${String(title||'magnetics').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'magnetics'}-session-${when.toISOString().slice(0,16).replace(/[-:T]/g,'').replace(/^(\d{8})(\d{4})$/,'$1-$2')}.json`;
export {sha256Hex};
