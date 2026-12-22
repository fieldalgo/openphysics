// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics sessions: {format: 'openphysics-studio-session', version: 1, application: 'physics2d', document,
// runs: [studio-physics2d-run-v1 record]} (K5). Each record is checked against the shell's record rules and its
// adapter; a session holding a type this Studio does not run is refused in its own words.
import {sessionJson,sha256Hex,byteLength,sizeText} from './workspace-multiphysics-session.mjs';
import {RECORD,W,checkRecord,adapters,typesOf,entryOf} from './workspace-physics2d.mjs';

export const PHYSICS2D_APPLICATION='physics2d';
export const PHYSICS2D_SESSION_VERSION=1;
export const MAX_RUNS=4;
export const MAX_BYTES=40*1024*1024;
const KEYS=['format','version','application','document','runs'];
const fail=m=>{throw new Error(m);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const older=kind=>fail(W.older_session.replace('{kind}',String(kind)).replace('{kinds}',typesOf().join(', ')));
function checkKind(kind){if(!typesOf().includes(kind))older(kind);}
function checkDocument(doc){
 if(!isObject(doc))fail('The 2D physics session has no document.');
 let kind=null;try{kind=entryOf(doc).e.type;}catch{kind=null;}
 checkKind(kind);
}
function checkRun(r,i){
 checkRecord(r,`Run ${i+1} of the 2D physics session`);
 const a=adapters().find(x=>x.id===r.adapter);
 if(!a||!a.types.includes(r.kind))older(r.kind);
}
export function writePhysics2dSession(document,runs=[]){
 checkDocument(document);
 if(runs.length>MAX_RUNS)fail(`2D physics keeps at most ${MAX_RUNS} runs.`);
 runs.forEach(checkRun);
 const out={format:'openphysics-studio-session',version:PHYSICS2D_SESSION_VERSION,application:PHYSICS2D_APPLICATION,document};
 if(runs.length)out.runs=runs;
 const text=sessionJson(out),bytes=byteLength(text);
 if(bytes>MAX_BYTES)fail(`The 2D physics session is ${sizeText(bytes)}, over its ${sizeText(MAX_BYTES)} limit.`);
 return text;
}
export const isPhysics2dSession=doc=>isObject(doc)&&doc.format==='openphysics-studio-session'&&doc.application===PHYSICS2D_APPLICATION;
export function readPhysics2dSession(doc){
 if(!isPhysics2dSession(doc))fail('This file is not a 2D physics session.');
 if(Number.isInteger(doc.version)&&doc.version>PHYSICS2D_SESSION_VERSION)
  fail(`This 2D physics session is version ${doc.version}, newer than this Studio reads (version ${PHYSICS2D_SESSION_VERSION}). Open it in a newer Studio.`);
 if(doc.version!==PHYSICS2D_SESSION_VERSION)fail('Unsupported 2D physics session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the 2D physics session.`);
 checkDocument(doc.document);
 const runs=doc.runs??[];
 if(!Array.isArray(runs))fail('The 2D physics session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The 2D physics session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 runs.forEach(checkRun);
 return {application:PHYSICS2D_APPLICATION,version:doc.version,document:doc.document,runs};
}
export const sessionFileName=(title,when=new Date())=>`${String(title||'physics2d').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'physics2d'}-session-${when.toISOString().slice(0,16).replace(/[-:T]/g,'').replace(/^(\d{8})(\d{4})$/,'$1-$2')}.json`;
export {RECORD,sha256Hex};
