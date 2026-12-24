// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The forms of the CAD feature list have an Apply of their own: what is typed in one is in no document before that.

const CONTROLS='input,select,textarea';
const shows=el=>el.type==='checkbox'||el.type==='radio'?el.checked:el.value;
const drawn=new WeakMap();                      // form → what its controls showed when it was made
/** Takes what a form shows now as the document's values. */
export function rememberForm(form){drawn.set(form,[...form.querySelectorAll(CONTROLS)].map(el=>[el,shows(el)]));return form;}
/** The controls of the remembered forms among ``forms`` that show another value. */
export const typedIn=forms=>[...forms].flatMap(form=>(drawn.get(form)??[]).filter(([el,was])=>shows(el)!==was).map(([el])=>el));
const label=el=>(el.getAttribute?.('aria-label')||el.closest?.('label')?.firstChild?.textContent||el.name||'').replace(/\s+/g,' ').trim();
/** Why Save writes nothing: {en, ko}. */
export function typedText(fields){
 const names=[...new Set(fields.map(label))].map(n=>`“${n}”`).join(', ');
 return {en:`${names} in the feature list ${fields.length>1?'are':'is'} changed but not applied. Press its Apply button, then try again.`,
  ko:`피처 목록에서 고친 ${names} 값이 아직 적용되지 않았습니다. 그 칸의 적용 단추를 누른 뒤 다시 하십시오.`};
}
