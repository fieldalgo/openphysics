// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The settings of the 3D model page that have a button of their own ("Set times", "Set", ...): what is typed in one is in
// no document before that button is pressed. Every other field of the page is written as it is left. The "Add ..." forms
// add a condition and show no value of the model, so text in them stops nothing.
import {pendingForms,controlsOf} from './workspace-pending-edits.mjs';

const TIMES={en:'Study times',ko:'해석 시각'},BODY={en:'Body force',ko:'체적력'},STORED={en:'Stored times',ko:'저장 시각'};
const AXES={en:'Material axes',ko:'재료 축'};
/** [selector, {en, ko}] of each value form of the page. */
export const VALUE_FORMS=[
 ['form[data-m3-times]',TIMES],['form[data-m3-ex-times]',TIMES],
 ['form[data-m3-window]',{en:'Source time window',ko:'원천의 시간 창'}],
 ['form[data-m3-body]',BODY],['form[data-m3-ex-form="bf"]',BODY],
 ['form[data-m3-ex-form="iv"]',{en:'Initial velocity',ko:'초기 속도'}],
 ['form[data-m3-ex-form="id"]',{en:'Initial displacement',ko:'초기 변위'}],
 ['form[data-m3-axes]',AXES],['form[data-m3-turn]',{en:'Turn of the material axes',ko:'재료 축의 회전'}],
 ['form[data-m3-moisture-temperatures]',{en:'Temperatures',ko:'온도'}],
 ['form[data-m3-moisture-times]',STORED],['form[data-m3-moisture-list]',STORED]];
export const VALUE_FORM=VALUE_FORMS.map(([s])=>s).join(',');

const lang=()=>globalThis.document?.documentElement?.lang==='ko'?'ko':'en';
const unlike=e=>e.type==='checkbox'||e.type==='radio'?e.checked!==e.defaultChecked:e.tagName==='SELECT'?false:e.value!==e.defaultValue;
/** The name of a value form in the page's language; the axes of one region are named with it. */
export function valueFormName(form,language=lang()){
 const name=VALUE_FORMS.find(([s])=>form.matches(s))?.[1]?.[language]??'',region=form.getAttribute('data-m3-axes');
 return region?`${name} (${region})`:name;
}
/** The names of the value forms of ``host`` that hold text not applied, each once. */
export const typedNames=host=>[...new Set(pendingForms(host,VALUE_FORM).map(f=>valueFormName(f)))];
/** Gives the focus to the first field of ``host`` that holds such text. */
export function focusTyped(host){const f=pendingForms(host,VALUE_FORM)[0],e=f&&(controlsOf(f).find(unlike)??controlsOf(f)[0]);e?.focus();}
/** What Save and Run say of such fields, in the page's language. */
export function typedWords(names,language=lang()){
 const what=names.join(', ');
 return language==='ko'?`${what}에 적용하지 않은 글이 있습니다. 그 칸의 단추를 눌러 적용하거나 값을 되돌린 뒤 다시 하십시오.`:
  `${what} ${names.length>1?'hold':'holds'} text that is not applied. Press the button beside it to apply it, or put the value back, then try again.`;
}
