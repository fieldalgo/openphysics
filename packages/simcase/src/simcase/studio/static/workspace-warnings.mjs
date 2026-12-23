// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The warnings of a run, on every page that shows a run: checked, worded and drawn in one place. The server side is
// run_warnings.py; a list holds {code, path, message, acknowledged}. The detailed message is English; the Korean line
// puts the registry's Korean sentence for the code before it.
import {KOREAN} from './workspace-warning-words.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Warnings of this run',at:'at {path}',accepted:'accepted in the document: {reason}',
  earlier:'The last run did not finish. This is the result of Run {n}, from before it.'}),
 ko:Object.freeze({title:'이 실행의 경고',at:'위치 {path}',accepted:'문서에서 받아들임: {reason}',
  earlier:'마지막 실행이 끝나지 못했습니다. 아래는 그 전에 끝난 Run {n}의 결과입니다.'}),
});
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);

/** The workspace's chosen language: ?lang= of the address, else the stored choice, else English. */
export function chosenLanguage(){
 try{
  const asked=new URL(globalThis.location.href).searchParams.get('lang');
  if(asked==='ko'||asked==='en')return asked;
  return globalThis.localStorage.getItem('openphysics-studio-cad-language')==='ko'?'ko':'en';
 }catch{return 'en';}
}
/** Whether a record's `warnings` is one: a non-empty list of whole entries. */
export const isWarnings=v=>Array.isArray(v)&&v.length>0&&v.every(w=>isObject(w)&&['code','path','message'].every(k=>typeof w[k]==='string')
 &&(w.acknowledged===null||typeof w.acknowledged==='string'));
/** The warnings among a summary's `diagnostics`. */
export const warningsAmong=diagnostics=>(Array.isArray(diagnostics)?diagnostics:[]).filter(d=>isObject(d)&&d.severity==='warning')
 .map(d=>({code:d.code,path:d.path??'',message:d.message,acknowledged:d.acknowledged??null}));
// the last sentence of physmat's value warnings: how to accept them
const HOW_TO_ACCEPT=/ If the (?:value is right|load is meant), acknowledge it on the value with a reason(?:: \{.*\})?\.$/;
/** One line per warning: the code, the place, the sentence, the document's reason to accept it.
 * An accepted one is without the sentence that says how to. */
export function warningLines(list,language=chosenLanguage()){
 const W=STRINGS[language];
 return (list??[]).map(w=>`${w.code}${w.path?` ${fill(W.at,{path:w.path})}`:''}: ${warningSentence(w,language)}`);
}
/** A warning's sentence without its code and place: a page that links the place writes those itself. */
export function warningSentence(w,language=chosenLanguage()){
 const korean=language==='ko'&&Object.hasOwn(KOREAN,w.code)?`${KOREAN[w.code]} `:'';
 return `${korean}${w.acknowledged?w.message.replace(HOW_TO_ACCEPT,''):w.message}${w.acknowledged?` (${fill(STRINGS[language].accepted,{reason:w.acknowledged})})`:''}`;
}
/** The line above the result of run n that stays on the page after a later run failed. */
export function earlierRunHtml(n,language=chosenLanguage()){
 return `<p class="note" role="status" data-earlier-run translate="no" lang="${language}">${esc(fill(STRINGS[language].earlier,{n}))}</p>`;
}
/** The section a page puts above its result, '' without a warning. Every text is escaped. */
export function warningsHtml(list,language=chosenLanguage()){
 const lines=warningLines(list,language);if(!lines.length)return '';
 const title=esc(STRINGS[language].title);
 return `<section class="run-warnings" data-run-warnings translate="no" lang="${language}" aria-label="${title}"><h3>${title}</h3><ul>${lines.map(t=>`<li>${esc(t)}</li>`).join('')}</ul></section>`;
}
