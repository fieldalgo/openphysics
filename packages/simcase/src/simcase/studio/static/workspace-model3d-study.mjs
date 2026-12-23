// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The Study step of the 3D page: what Run solves and what the document still lacks, for every 3D kind alike.
// Both come from the kind's own rows of the model tree (treeRows without a check): the names of its physics, and the
// rows that have no value yet. No kind has a sentence of its own here, so a new kind needs none.
//
// The sentences are written in the chosen language (STRINGS, English and Korean, equal keys) and marked translate="no". The
// names and notes of the rows are English; their Korean is that of the kinds' own word tables, or of the page's catalogue.
import {chosenLanguage} from './workspace-warnings.mjs';
import {korean} from './workspace-cad-ko.mjs';
import {STRINGS as STRUCTURE} from './workspace-model3d-structure.mjs';
import {STRINGS as NONLINEAR} from './workspace-model3d-nonlinear.mjs';
import {STRINGS as WAVE} from './workspace-model3d-wave.mjs';
import {STRINGS as MOISTURE} from './workspace-model3d-moisture.mjs';
import {STRINGS as CELL} from './workspace-model3d-cell.mjs';
import {STRINGS as ROTATING} from './workspace-model3d-rotating.mjs';
import {STRINGS as PRESTRESSED} from './workspace-model3d-prestressed.mjs';
import {STRINGS as EXPLICIT} from './workspace-model3d-explicit.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({solves:'Run meshes the component (Mesh 1, reused when unchanged) and solves {names}.',
  sequence:'{study}: Run meshes the component and solves {names}.',sequence_times:'{study}: Run meshes the component and solves {names} at every study time.',
  missing:'Still missing:',not_set:'not set',not_set_for:'not set for {materials}',and:' and '}),
 ko:Object.freeze({solves:'실행을 누르면 메시 1을 만들고(모델이 같으면 있던 메시를 씁니다) 다음을 계산합니다: {names}.',
  sequence:'{study}. 실행을 누르면 메시를 만들고 다음을 계산합니다: {names}.',sequence_times:'{study}. 실행을 누르면 메시를 만들고 해석 시각마다 다음을 계산합니다: {names}.',
  missing:'아직 없는 것:',not_set:'미설정',not_set_for:'미설정: {materials}',and:', '}),
});
const KOREAN=new Map();
for(const table of [STRUCTURE,NONLINEAR,WAVE,MOISTURE,CELL,ROTATING,PRESTRESSED,EXPLICIT])
 for(const [k,en] of Object.entries(table.en))if(typeof en==='string'&&typeof table.ko[k]==='string'&&!KOREAN.has(en))KOREAN.set(en,table.ko[k]);
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
/** A row's English label or note in the language. */
export const rowWords=(text,language=chosenLanguage())=>language==='ko'?KOREAN.get(text)??korean(text):text;

/** A row's label in the language: its own Korean where the kind gives one (labelKo). */
const labelOf=(row,language)=>language==='ko'?row.labelKo??rowWords(row.label,language):row.label;

/** The physics rows among all rows of the tree: those between Materials and Mesh 1. */
const physicsRows=rows=>rows.slice(rows.findIndex(r=>r.key==='materials')+1,rows.findIndex(r=>r.key==='mesh'));
/** The names of what Run solves, in English: the rows that head a physics (a coupling is no physics). */
export const physicsNames=(rows,language='en')=>physicsRows(rows).filter(r=>r.level===2&&r.key!=='mph').map(r=>labelOf(r,language));
const BLANK=/^(|—|\(\)|undefined)$/;
/** What the document still lacks: [{key, label, note, materials}] of the rows without a value. `rows` are those of treeRows with no
 * check, so that a value the server refused is not called missing. A kind may write its rows in the page's language. */
export function missingRows(rows){
 return physicsRows(rows).flatMap(r=>{
  const of=/; (?:not set for ([^;]+?)|([^;]+?)에 값 없음)(?: · |$)/.exec(r.note),materials=of?of[1]??of[2]:null;
  if(materials)return [{key:r.key,label:r.label,note:null,materials}];
  if(/^(not set|미설정)/.test(r.note))return [{key:r.key,label:r.label,note:r.note,materials:null}];
  return r.problem||(r.level===3&&r.labelKo===undefined&&BLANK.test(String(r.note).trim()))?[{key:r.key,label:r.label,note:null,materials:null}]:[];
 });
}
const names=(rows,language,T)=>physicsNames(rows,language).join(T.and);
/** The Study step's sentence and, when something is missing, the list of it. */
export function studyPlanHtml(rows,language=chosenLanguage()){
 const T=STRINGS[language],missing=missingRows(rows);
 return `<div translate="no" lang="${language}" id="m3-study-plan"><p>${esc(fill(T.solves,{names:names(rows,language,T)}))}</p>`+
  (missing.length?`<p>${esc(T.missing)}</p><ul id="m3-study-missing">${missing.map(m=>`<li>${esc(rowWords(m.label,language))}: ${
   esc(m.materials?fill(T.not_set_for,{materials:m.materials}):m.note?rowWords(m.note,language):T.not_set)}</li>`).join('')}</ul>`:'')+`</div>`;
}
/** The line of the study sequence; `study` is the tree's English label of the step, `times` whether it has study times. */
export function sequenceText(rows,times=false,language=chosenLanguage()){
 const T=STRINGS[language],study=labelOf(rows.find(r=>r.key==='study'),language);
 return fill(times?T.sequence_times:T.sequence,{study,names:names(rows,language,T)});
}
