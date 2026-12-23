// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 3D frames sessions: {format: 'openphysics-studio-session', version: 1, application: 'frames', document,
// source (the opened file's text, or null), runs: [studio-frame-run-v1 record]}. A session holding a kind this Studio
// does not run is refused in its own words.
import {sessionJson,byteLength,sizeText} from './workspace-multiphysics-session.mjs';
import {RECORD,TYPES,isRecord} from './workspace-frame.mjs';
import {isWarnings} from './workspace-warnings.mjs';

export const FRAME_APPLICATION='frames';
export const FRAME_SESSION_VERSION=1;
export const MAX_RUNS=4;
export const MAX_BYTES=256*1024*1024;
const KEYS=['format','version','application','document','source','runs'];
const fail=m=>{throw new Error(m);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const kindOfDocument=doc=>{const p=doc?.physics;return isObject(p)&&Object.keys(p).length===1?Object.values(p)[0]?.type??null:null;};
function checkKind(kind){
 if(!TYPES.includes(kind))fail(`This frames session holds a ${String(kind)} document, which this Studio's frames page does not run; it runs ${TYPES.join(', ')}.`);
}
function checkRecord(r,i){
 if(!isRecord(r))fail(`Run ${i+1} of the frames session is not a ${RECORD} record.`);
 checkKind(r.kind);
 if('warnings' in r&&!isWarnings(r.warnings))fail(`Run ${i+1} has warnings that are not a list of them.`);
}
export function writeFrameSession(document,runs=[],source=null){
 if(!isObject(document))fail('The frames session has no document.');
 checkKind(kindOfDocument(document));
 if(runs.length>MAX_RUNS)fail(`Frames keeps at most ${MAX_RUNS} runs.`);
 runs.forEach(checkRecord);
 const out={format:'openphysics-studio-session',version:FRAME_SESSION_VERSION,application:FRAME_APPLICATION,document,source:typeof source==='string'?source:null};
 if(runs.length)out.runs=runs;
 const text=sessionJson(out),bytes=byteLength(text);
 if(bytes>MAX_BYTES)fail(`The frames session is ${sizeText(bytes)}, over its ${sizeText(MAX_BYTES)} limit.`);
 return text;
}
export const isFrameSession=doc=>isObject(doc)&&doc.format==='openphysics-studio-session'&&doc.application===FRAME_APPLICATION;
export function readFrameSession(doc){
 if(!isFrameSession(doc))fail('This file is not a frames session.');
 if(Number.isInteger(doc.version)&&doc.version>FRAME_SESSION_VERSION)
  fail(`This frames session is version ${doc.version}, newer than this Studio reads (version ${FRAME_SESSION_VERSION}). Open it in a newer Studio.`);
 if(doc.version!==FRAME_SESSION_VERSION)fail('Unsupported frames session version.');
 const unknown=Object.keys(doc).find(k=>!KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the frames session.`);
 if(!isObject(doc.document))fail('The frames session has no document.');
 checkKind(kindOfDocument(doc.document));
 if(doc.source!==undefined&&doc.source!==null&&typeof doc.source!=='string')fail('The frames session\'s source text is not text.');
 const runs=doc.runs??[];
 if(!Array.isArray(runs))fail('The frames session has runs that are not a list.');
 if(runs.length>MAX_RUNS)fail(`The frames session holds ${runs.length} runs; at most ${MAX_RUNS} are kept.`);
 runs.forEach(checkRecord);
 return {application:FRAME_APPLICATION,version:doc.version,document:doc.document,source:doc.source??null,runs};
}
export const sessionFileName=(title,when=new Date())=>`${String(title||'frames').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'frames'}-session-${when.toISOString().slice(0,16).replace(/[-:T]/g,'').replace(/^(\d{8})(\d{4})$/,'$1-$2')}.json`;
