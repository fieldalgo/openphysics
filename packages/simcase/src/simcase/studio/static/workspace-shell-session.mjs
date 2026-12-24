// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Plates-and-shells sessions: {format: 'openphysics-studio-session', version: 1, application: 'plates-shells',
// document, runs: [studio-shell-run-v1 record]} (K5). A session holding a kind this Studio does not run is refused in
// its own words. A load path's record carries how it ended (status, path.stopped_by, values.complete): a record whose parts
// disagree on it is refused, so that a stopped path is never read as a finished one.
import {sessionJson,sha256Hex,byteLength,sizeText} from './workspace-multiphysics-session.mjs';
import {RECORD,TYPES,PATH,isRecord,W} from './workspace-shell.mjs';
import {decodePath,endAgrees} from './workspace-shell-path.mjs';
import {isWarnings} from './workspace-warnings.mjs';

export const SHELL_APPLICATION='plates-shells';
export const SHELL_SESSION_VERSION=1;
export const MAX_RUNS=4;
export const MAX_BYTES=40*1024*1024;
const KEYS=['format','version','application','document','runs'];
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
 if(!TYPES.includes(kind))fail(W.older_session.replace('{kind}',String(kind)).replace('{kinds}',TYPES.join(', ')));
}
function checkRecord(r,i){
 if(!isRecord(r))fail(`Run ${i+1} of the plates-and-shells session is not a ${RECORD} record.`);
 checkKind(r.kind);
 if('warnings' in r&&!isWarnings(r.warnings))fail(`Run ${i+1} has warnings that are not a list of them.`);
 if(r.kind===PATH){
  if(!endAgrees(r))fail(`Run ${i+1} says in one place that its path is complete and in another that it is not.`);
  try{decodePath(r);}catch(e){fail(`Run ${i+1}: ${e.message}`);}
 }
 if(r.kind==='mechanics.shell3d'&&typeof r.frame!=='string')fail(`Run ${i+1} lacks its facet frames.`);
}
const sizes=new WeakMap();
/** About how many bytes a record takes in a session. */
export const recordBytes=r=>{if(!sizes.has(r))sizes.set(r,JSON.stringify(r).length);return sizes.get(r);};
export function writeShellSession(document,runs=[]){
 if(!isObject(document))fail('The plates-and-shells session has no document.');
 checkKind(kindOfDocument(document));
 if(runs.length>MAX_RUNS)fail(`Plates and shells keeps at most ${MAX_RUNS} runs.`);
 runs.forEach(checkRecord);
 const out={format:'openphysics-studio-session',version:SHELL_SESSION_VERSION,application:SHELL_APPLICATION,document};
 if(runs.length)out.runs=runs;
 const text=sessionJson(out),bytes=byteLength(text);
 if(bytes>MAX_BYTES){const big=runs.reduce((m,r,i)=>recordBytes(r)>recordBytes(runs[m])?i:m,0);
  fail(`The plates-and-shells session is ${sizeText(bytes)}, over its ${sizeText(MAX_BYTES)} limit; the largest of its ${runs.length} runs has ${sizeText(recordBytes(runs[big]))}. Nothing was saved. Save the document, or open it again without the runs.`);}
 return text;
}
export const isShellSession=doc=>isObject(doc)&&doc.format==='openphysics-studio-session'&&doc.application===SHELL_APPLICATION;
export function readShellSession(doc){
 if(!isShellSession(doc))fail('This file is not a plates-and-shells session.');
 if(Number.isInteger(doc.version)&&doc.version>SHELL_SESSION_VERSION)
  fail(`This plates-and-shells session is version ${doc.version}, newer than this Studio reads (version ${SHELL_SESSION_VERSION}). Open it in a newer Studio.`);
 if(doc.version!==SHELL_SESSION_VERSION)fail('Unsupported plates-and-shells session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the plates-and-shells session.`);
 if(!isObject(doc.document))fail('The plates-and-shells session has no document.');
 checkKind(kindOfDocument(doc.document));
 const runs=doc.runs??[];
 if(!Array.isArray(runs))fail('The plates-and-shells session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The plates-and-shells session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 runs.forEach(checkRecord);
 return {application:SHELL_APPLICATION,version:doc.version,document:doc.document,runs};
}
export const sessionFileName=(title,when=new Date())=>`${String(title||'plates-shells').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'plates-shells'}-session-${when.toISOString().slice(0,16).replace(/[-:T]/g,'').replace(/^(\d{8})(\d{4})$/,'$1-$2')}.json`;
export {sha256Hex};
