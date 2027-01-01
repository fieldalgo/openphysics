// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// "How far can I trust this answer?": one closed fold on a page that shows a run. It asks GET /api/evidence when it is first
// opened and keeps the answer for the page, so drawing the page again asks nothing. Its content is what `simcase evidence`
// says of the document's types; the run's own warnings and values are on the page already. Nothing is added to a record.
import {chosenLanguage} from './workspace-warnings.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'How far can I trust this answer?',here:'The warnings of this run, if any, and its values are on this page.',
  checks:'What it was checked against',notMet:'Recorded as not met or not decidable',failed:'Recorded as failed',
  engine:'The solver behind it',none:'No evidence data yet. This says nothing for or against the type.',nothing:'None recorded.',
  left:'{n} about hexahedral elements are left out, because this was solved on tetrahedra.',read:'To read',
  loading:'Loading…',error:'This could not be loaded: {why} Close and open to try again.'}),
 ko:Object.freeze({title:'이 답을 어디까지 믿어도 되나?',here:'이 실행의 경고(있으면)와 값은 이 화면에 있습니다.',
  checks:'무엇과 견주어 검사했나',notMet:'미충족이거나 판정하지 못한 것으로 기록된 것',failed:'실패라고 기록된 것',
  engine:'뒤에서 푸는 엔진',none:'아직 근거 자료 없음. 이 종류가 맞다는 뜻도 틀리다는 뜻도 아닙니다.',nothing:'기록된 것 없음.',
  left:'육면체 요소에 대한 {n}개는 이 실행이 사면체로 풀려 줄였습니다.',read:'더 읽을 쪽',
  loading:'불러오는 중…',error:'불러오지 못했습니다: {why} 닫았다 열면 다시 불러옵니다.'}),
});
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const link=(url,text)=>/^https:\/\//.test(url)?`<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(text)}</a>`:esc(text);

/** The request for a document: its types, the connections between them, and the element shape when the document says it
 * (without mesh.element_type a 3D document is solved on tetrahedra). Null for a document without a physics type. */
export function evidenceQuery(document,language=chosenLanguage()){
 const entries=Object.entries(document?.physics||{}).filter(([,p])=>typeof p?.type==='string');if(!entries.length)return null;
 const q=new URLSearchParams(entries.map(([name,p])=>['entry',`${name}:${p.type}`]));
 for(const c of Object.values(document.couplings||{}))q.append('coupling',[c?.from,c?.to].map(port=>String(port).split('.')[0]).join(':'));
 const asked=document.mesh?.element_type,shape=asked===undefined||asked==='tetrahedron'?'tetrahedra':asked==='hexahedron'?'hexahedra':null;
 if(shape)q.append('shape',shape);
 q.append('language',language);return String(q);
}
const passages=list=>`<ul>${list.map(x=>`<li>${link(x.url,x.text)}</li>`).join('')}</ul>`;
/** The content of the fold from the server's answer: the summary first, then the checks, what was missed, and the pages. */
export function answerHtml(a){
 const W=STRINGS[a.language],parts=[`<ul data-evidence-summary>${[...a.summary,W.here].map(t=>`<li>${esc(t)}</li>`).join('')}</ul>`];
 parts.push(`<h4>${esc(W.checks)}</h4>`);
 for(const g of a.groups){
  parts.push(`<p><b>${esc(g.title)}</b>${g.has_evidence?` (${g.count})`:`: ${esc(W.none)}`}</p>`);
  if(g.without_evidence?.length&&g.has_evidence)parts.push(`<p>${esc(g.without_evidence.join(', '))}: ${esc(W.none)}</p>`);
  for(const t of g.checks)parts.push(`<p>${link(t.url,t.section)}</p><ul>${t.rows.map(r=>`<li data-evidence-check>${esc(r)}</li>`).join('')}</ul>`);
 }
 const known=a.groups.filter(g=>g.has_evidence);
 if(known.length)parts.push(`<h4>${esc(W.notMet)}</h4>`);
 for(const g of known){
  parts.push(`<p><b>${esc(g.title)}</b> (${g.not_met_count})${g.not_met.length?'':`: ${esc(W.nothing)}`}</p>`,g.not_met.length?passages(g.not_met):'');
  if(g.recorded_as_failed.length)parts.push(`<p><b>${esc(g.title)}</b> · ${esc(W.failed)} (${g.recorded_as_failed.length})</p>`,passages(g.recorded_as_failed));
 }
 for(const e of a.engine)parts.push(`<p><b>${esc(W.engine)}: ${link(e.url,e.name)}</b> (${e.not_met_count})${e.not_met?'':`: ${esc(W.left.replace('{n}',e.not_met_count))}`}</p>`,e.not_met?passages(e.not_met):'');
 parts.push(`<h4>${esc(W.read)}</h4><ul>${a.read.map(r=>`<li>${link(r.url,r.about)}</li>`).join('')}</ul>`);
 return parts.join('');
}

// what this page has asked: query -> {open, answer, asking, error}
const asked=new Map();
const stateOf=q=>{if(!asked.has(q))asked.set(q,{open:false,answer:null,asking:null,error:null});return asked.get(q);};
function bodyHtml(state,language){
 const W=STRINGS[language];
 return state.answer?answerHtml(state.answer):`<p role="status">${esc(state.error===null?W.loading:W.error.replace('{why}',state.error))}</p>`;
}
/** The fold for the document of a run, '' for one without a physics type; open again when the page is drawn again. */
export function evidenceHtml(document,language=chosenLanguage()){
 const q=evidenceQuery(document,language);if(q===null)return '';
 const state=stateOf(q);
 return `<details class="run-evidence" data-run-evidence="${esc(q)}" translate="no" lang="${language}"${state.open?' open':''}><summary>${esc(STRINGS[language].title)}</summary><div>${state.open?bodyHtml(state,language):''}</div></details>`;
}
async function ask(q,state,get){
 state.error=null;
 try{
  const r=await get(`/api/evidence?${q}`),body=await r.json().catch(()=>null);
  if(!r.ok||!body)throw new Error(typeof body?.detail==='string'?body.detail:`HTTP ${r.status}.`);
  state.answer=body;
 }catch(e){state.error=e?.message||String(e);}
 state.asking=null;
}
/** A fold was opened or closed. Opened without an answer, it asks once, however often it is drawn or opened meanwhile. */
export async function toggled(fold,{get=(...a)=>fetch(...a),root=globalThis.document}={}){
 const q=fold.dataset.runEvidence,state=stateOf(q),language=fold.lang;state.open=fold.open;
 if(!fold.open)return;
 const fill=()=>root.querySelectorAll('[data-run-evidence]').forEach(f=>{if(f.dataset.runEvidence===q&&f.open)f.querySelector('div').innerHTML=bodyHtml(state,language);});
 if(!state.answer&&!state.asking)state.asking=ask(q,state,get);
 fill();
 if(state.asking){await state.asking;fill();}
}
// toggle does not bubble: one listener for the page takes it on the way down
globalThis.document?.addEventListener?.('toggle',e=>{if(e.target?.dataset?.runEvidence!==undefined)toggled(e.target);},true);
