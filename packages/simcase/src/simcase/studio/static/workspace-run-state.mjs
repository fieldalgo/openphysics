// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a page says and shows about how a run ended, for any page: "complete" and its green are kept for a run that
// finished with nothing to check. A run that finished with something to check says how many things there are; a run that
// did not finish says why. A page gives the list of things to check; this module gives the words, the class and the
// section. The colours are in workspace.css (.run-state).
import {chosenLanguage} from './workspace-warnings.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({complete:'Run {n} complete',attention_one:'Run {n} finished — 1 thing to check',attention:'Run {n} finished — {count} things to check',
  running:'Run {n} is running',refused:'Run {n} was refused',cancelled:'Run {n} was cancelled; nothing kept',lost:'Run {n}: the connection to the server was lost',
  title:'Things to check',none:'Nothing to check.'}),
 ko:Object.freeze({complete:'해석 {n} 완료',attention_one:'해석 {n} 끝남 — 확인할 것 1개',attention:'해석 {n} 끝남 — 확인할 것 {count}개',
  running:'해석 {n} 진행 중',refused:'해석 {n} 거부됨',cancelled:'해석 {n} 취소됨. 남긴 결과 없음',lost:'해석 {n}: 서버와 연결이 끊김',
  title:'확인할 것',none:'확인할 것이 없습니다.'}),
});
/** The states a run can be in; only 'complete' is drawn green. */
export const STATES=Object.freeze(['complete','attention','running','refused','cancelled','lost']);
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);

/** The state of a finished run with the things to check `list` (any array). */
export const finishedState=list=>list.length?'attention':'complete';
/** The sentence of a state: run number `n` (1-based), `count` things to check. */
export function stateText(state,{n,count=0},language=chosenLanguage()){
 if(!STATES.includes(state))throw new Error(`Not a run state: ${state}`);
 return fill(STRINGS[language][state==='attention'&&count===1?'attention_one':state],{n,count});
}
/** The line of a state, with its class. */
export const stateHtml=(state,vars,language=chosenLanguage())=>
 `<p class="run-state ${state}" data-run-state="${state}" translate="no" lang="${language}">${esc(stateText(state,vars,language))}</p>`;
/** The section with the things to check, each a text; it says so when there are none. */
export function attentionHtml(list,language=chosenLanguage()){
 const W=STRINGS[language];
 return `<section class="run-attention" data-run-attention="${list.length}" translate="no" lang="${language}" aria-label="${esc(W.title)}"><h4>${esc(W.title)}</h4>`+
  (list.length?`<ul>${list.map(t=>`<li>${esc(t)}</li>`).join('')}</ul>`:`<p>${esc(W.none)}</p>`)+`</section>`;
}
