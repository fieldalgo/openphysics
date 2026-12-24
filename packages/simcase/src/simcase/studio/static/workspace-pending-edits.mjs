// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Text typed into a page's settings and not applied yet ("pending"), shared by the pages whose settings are forms with
// an Apply button (2D physics, plates and shells, transient magnetics, 3D frames, the 3D model):
// - pendingForms(host): the forms whose controls differ from what the page wrote into them;
// - applyPending(host, failed): Run applies them first, form by form (each form's own submit, so the page's own
//   rules and the reader judge them as an Apply would), and stops at the first the page refuses;
// - keepTyped(host, redraw): a redraw of the settings (a run ending, a check answering, a refusal) keeps the text typed
//   into a form whose field still holds the value it held, so nothing typed is lost without a word.
const SKIP=new Set(['submit','button','file','reset','image']);
export const controlsOf=form=>[...form.elements].filter(e=>e.name&&!SKIP.has(e.type));
const isChoice=e=>e.type==='checkbox'||e.type==='radio';
// a single menu with no option written as selected shows its first one, as the browser does: that is its default, not
// a choice made
const defaultsOf=e=>{const d=[...e.options].filter(o=>o.defaultSelected);return d.length||e.multiple||!e.options.length?d:[e.options[0]];};
const changed=e=>isChoice(e)?e.checked!==e.defaultChecked:e.tagName==='SELECT'?(d=>[...e.options].some(o=>o.selected!==d.has(o)))(new Set(defaultsOf(e))):e.value!==e.defaultValue;
const defaultOf=e=>isChoice(e)?e.defaultChecked:e.tagName==='SELECT'?defaultsOf(e).map(o=>o.value).join('\n'):e.defaultValue;
const valueOf=e=>isChoice(e)?e.checked:e.tagName==='SELECT'?[...e.options].filter(o=>o.selected).map(o=>o.value).join('\n'):e.value;
const setValue=(e,v)=>{if(isChoice(e))e.checked=v;else if(e.tagName==='SELECT'){const s=new Set(String(v).split('\n'));for(const o of e.options)o.selected=s.has(o.value);}else e.value=v;};
/** A form's key: its data attributes (the page names a form by what it edits), then its place among forms so named. */
const baseKey=form=>[...form.attributes].filter(a=>a.name.startsWith('data-')).map(a=>`${a.name}=${a.value}`).join(' ')||form.id||'';
function keys(host){const seen=new Map();return [...host.querySelectorAll('form')].map(f=>{const b=baseKey(f),n=seen.get(b)??0;seen.set(b,n+1);return [f,`${b}#${n}`];});}
const controlKey=e=>isChoice(e)?`${e.name}=${e.value}`:e.name;

/** The forms of host with text typed (or a choice made) and not applied, in page order. */
export const pendingForms=(host,only='form')=>host?[...host.querySelectorAll(only)].filter(f=>f.tagName==='FORM'&&controlsOf(f).some(changed)):[];
/** A pending form's words: its legend, else its first label. */
export const formLabel=form=>(form.querySelector('legend')?.textContent||form.querySelector('label')?.textContent||'').trim();

/** What is typed in host's forms ({key: {control: [default, value]}}), to be put back after a redraw. */
export function typedIn(host){
 const out={};if(!host)return out;
 for(const [f,k] of keys(host)){const c=controlsOf(f).filter(changed);if(c.length)out[k]=Object.fromEntries(c.map(e=>[controlKey(e),[defaultOf(e),valueOf(e)]]));}
 return out;
}
/** Puts typed text back into host's redrawn forms where the field still holds the value it held when the text was
 * typed (an Apply that wrote it, or another document, leaves the new value). */
export function restoreTyped(host,typed){
 if(!host)return;
 for(const [f,k] of keys(host)){const t=typed[k];if(!t)continue;
  for(const e of controlsOf(f)){const v=t[controlKey(e)];if(v&&defaultOf(e)===v[0])setValue(e,v[1]);}}
}
/** redraw() with what is typed in host kept. */
export function keepTyped(host,redraw){const typed=typedIn(host);redraw();restoreTyped(host,typed);}

/** Applies host's pending forms (those `only` selects: a page's value forms, not its "add" forms) in page order with
 * their own submit. failed() says whether the last submit was
 * refused by the page (its setter threw or the page said so); then {form, label} of the refused form is returned and
 * nothing after it is applied. {applied: [labels]} otherwise. */
export function applyPending(host,failed,only='form'){
 const forms=pendingForms(host,only),applied=[];
 for(const f of forms){
  if(!f.isConnected)continue;      // redrawn by an earlier Apply: its own text was kept and is found again below
  const label=formLabel(f);
  if(typeof f.requestSubmit==='function')f.requestSubmit();else f.dispatchEvent(new Event('submit',{cancelable:true}));
  if(failed())return {refused:{label},applied};
  applied.push(label);
 }
 // a redraw between two Applies: the later forms are found again in the new settings, with their text kept
 const again=pendingForms(host,only).filter(f=>!forms.includes(f));
 for(const f of again){const label=formLabel(f);f.requestSubmit?.();if(failed())return {refused:{label},applied};applied.push(label);}
 return {applied};
}

const WORDS={en:{not_run:(what,detail)=>`Not run: ${what} holds a value that is not applied and is refused: ${detail}`,
  applied:what=>`Applied first: ${what} (typed and not applied before Run).`,
  pending:what=>`Not run: ${what} holds text that is not applied. Press its Apply, or put the value back, then Run.`},
 ko:{not_run:(what,detail)=>`실행하지 않음: ${what}에 적용하지 않은 값이 있고 거부되었습니다: ${detail}`,
  applied:what=>`먼저 적용함: ${what}(실행 전에 적고 적용하지 않음).`,
  pending:what=>`실행하지 않음: ${what}에 적용하지 않은 글이 있습니다. 그 Apply를 누르거나 값을 되돌린 뒤 실행하세요.`}};
const lang=()=>globalThis.document?.documentElement?.lang==='ko'?'ko':'en';
/** The words of a run stopped by a refused pending value, and of values applied first, in the page's language. */
export const notRunWords=(what,detail)=>WORDS[lang()].not_run(what,detail);
export const appliedWords=list=>WORDS[lang()].applied(list.join(', '));
/** The words of a run stopped because forms hold text that is not applied (a page that names them instead of applying). */
export const pendingWords=labels=>WORDS[lang()].pending(labels.join(', '));
