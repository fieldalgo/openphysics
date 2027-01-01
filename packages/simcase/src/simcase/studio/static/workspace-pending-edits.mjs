// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Text typed into a page's settings and not applied yet ("pending"), shared by the pages whose settings are forms with
// an Apply button (2D physics, plates and shells, transient magnetics, 3D frames, the 3D model):
// - pendingForms(host): the forms whose controls differ from what the page wrote into them;
// - applyPending(host, failed): Run applies them first, form by form (each form's own submit, so the page's own
//   rules and the reader judge them as an Apply would), and stops at the first the page refuses;
// - keepTyped(host, redraw, rows, row): a redraw of the settings (a run ending, a check answering, a refusal) keeps the
//   text typed into a form whose field still holds the value it held, and the focus and caret of the field typed in;
//   with rowsTyped(), the text of a row of the tree left for another is set aside, marked (markRows) and put back;
// - applyAll(host, rows, failed, only, visit): what is shown is what is used. Run, Save and Export apply the settings
//   shown and every row set aside, and stop at the first refused value on its row.
// A form marked data-adds (an "Add" form) is never pending.
/** The event (not bubbling) of a form that typed text was put back into. */
export const RESTORED='typed-restored';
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
// a form marked data-adds adds something (a point force, a boundary condition): its text is not a value of the model,
// so it is never pending (Run does not add it, and a half-filled one stops nothing)
// a form marked data-applies-at-once (a units menu) writes as it changes: what it shows is applied, never typed
const notValues=f=>f.hasAttribute('data-adds')||f.hasAttribute('data-applies-at-once');
export const pendingForms=(host,only='form')=>host?[...host.querySelectorAll(only)].filter(f=>f.tagName==='FORM'&&!notValues(f)&&controlsOf(f).some(changed)):[];
/** A pending form's words: its own label (aria-label), else its legend, else its first label. */
export const formLabel=form=>(form.getAttribute('aria-label')||form.querySelector('legend')?.textContent||form.querySelector('label')?.textContent||'').trim();

/** What is typed in host's forms ({key: {control: [default, value]}}), to be put back after a redraw. */
export function typedIn(host){
 const out={};if(!host)return out;
 for(const [f,k] of keys(host)){if(f.hasAttribute('data-applies-at-once'))continue;const c=controlsOf(f).filter(changed);if(c.length)out[k]=Object.fromEntries(c.map(e=>[controlKey(e),[defaultOf(e),valueOf(e)]]));}
 return out;
}
/** Puts typed text back into host's redrawn forms where the field still holds the value it held when the text was
 * typed (an Apply that wrote it, or another document, leaves the new value). */
export function restoreTyped(host,typed,{always=false}={}){
 if(!host)return;
 // always: the text a row set aside goes back even where its value changed meanwhile (a unit menu wrote the thickness
 // in m): the text is what the user wrote and has not applied
 for(const [f,k] of keys(host)){const t=typed[k];if(!t)continue;
  for(const e of controlsOf(f)){const v=t[controlKey(e)];if(v&&(always||defaultOf(e)===v[0]))setValue(e,v[1]);}
  f.dispatchEvent?.(new Event(RESTORED));}   // no change event: nobody chose; a form whose fields follow a choice listens
}
/** A form whose Apply was taken: what it shows is now its value (it is typed no more). */
function settle(form){
 for(const e of controlsOf(form)){if(isChoice(e))e.defaultChecked=e.checked;else if(e.tagName==='SELECT')for(const o of e.options)o.defaultSelected=o.selected;else e.defaultValue=e.value;}
}
/** The field being typed in (its form's key, its name, the caret), to give back after a redraw of the same forms. */
function focusOf(host){
 const e=globalThis.document?.activeElement;if(!host||!e||!host.contains(e)||!e.form||!e.name)return null;
 const k=keys(host).find(([f])=>f===e.form)?.[1];
 let start=null,end=null;try{start=e.selectionStart;end=e.selectionEnd;}catch{/* a control without a caret */}
 return k?{key:k,name:e.name,start,end}:null;
}
function giveFocus(host,at){
 if(!at)return;const f=keys(host).find(([,k])=>k===at.key)?.[0],e=f&&[...f.elements].find(x=>x.name===at.name);if(!e)return;
 e.focus({preventScroll:true});try{if(at.start!==null)e.setSelectionRange(at.start,at.end);}catch{/* no caret */}
}
/** redraw() with what is typed in host kept, and the field typed in keeps the focus and the caret. With `rows`
 * (rowsTyped()) and `row` (the row of the tree the settings show), the text of a row left is set aside under it,
 * put back when that row is shown again, and applied by Run, Save and Export (applyAll). */
export function keepTyped(host,redraw,rows=null,row=null){
 const typed=typedIn(host),focus=focusOf(host),moved=rows&&rows.shown!==null&&rows.shown!==row;
 if(moved)onlyOf(host,rows,typed);
 // the text is kept per form, not per row: one form can show on several rows (a laminate's plies on Section and on
 // each Ply row). The text of the row left is set aside under it, and replaces older text set aside for the same forms
 if(moved){for(const [r,t] of rows.typed){for(const k of Object.keys(typed))delete t[k];if(!Object.keys(t).length)rows.typed.delete(r);}
  if(Object.keys(typed).length)rows.typed.set(rows.shown,typed);else rows.typed.delete(rows.shown);}
 redraw();
 if(moved){
  // every form now shown takes back the text set aside for it, from whichever row it was left on, and that text is
  // set aside no more (it is on the screen: what is typed or applied there is what counts from now on)
  const shown=new Set(keys(host).map(([,k])=>k));
  for(const [r,t] of [...rows.typed]){const back=Object.fromEntries(Object.entries(t).filter(([k])=>shown.has(k)));
   if(!Object.keys(back).length)continue;restoreTyped(host,back,{always:true});
   for(const k of Object.keys(back))delete t[k];if(!Object.keys(t).length)rows.typed.delete(r);}}
 else{restoreTyped(host,typed);giveFocus(host,focus);}
 if(rows)rows.shown=row;
}
/** Leaves in ``typed`` the forms that ``rows`` sets aside: all, or those its selector ``only`` names. */
function onlyOf(host,rows,typed){if(rows.only)for(const [f,k] of keys(host))if(!f.matches(rows.only))delete typed[k];}
/** The text typed on rows of the tree that are not shown: {typed: Map(row -> typed), shown}; forget() when another
 * document opens; only: the selector of the forms whose text is set aside, or null for all. */
export function rowsTyped(only=null){const r={typed:new Map(),shown:null,only,forget(){r.typed.clear();r.shown=null;}};return r;}
/** Sets aside what is typed in host's forms, whose page is left; it comes back when its row is shown again. */
export function setAside(host,rows){
 if(!host||!rows||rows.shown===null||rows.shown==='')return;
 const typed=typedIn(host);onlyOf(host,rows,typed);if(Object.keys(typed).length)rows.typed.set(rows.shown,typed);
 rows.shown='';                                             // no row: the next drawing takes the text back
}
/** Marks the rows of the tree (their elements by `attr`, data-…-select) that hold text typed and not applied. */
export function markRows(tree,rows,attr){
 if(!tree?.querySelectorAll||!rows)return;
 for(const el of tree.querySelectorAll(`[${attr}]`)){if(typeof el.getAttribute!=='function'||typeof el.toggleAttribute!=='function')continue;   // a page drawn without a document (a test's stand-in)
  const on=rows.typed.has(el.getAttribute(attr));
  el.toggleAttribute('data-typed',on);el.querySelector('.typed-mark')?.remove();
  if(on){const m=globalThis.document.createElement('span');m.className='typed-mark';m.textContent=' ✎';m.setAttribute('aria-label',WORDS[lang()].mark);m.title=WORDS[lang()].mark;el.append(m);}}
}
/** What is shown is what is used: the forms shown, then every row that holds text set aside (visit(row) shows it, the
 * page drawing its settings at once), each applied as its Apply would; the first refused stops, on its row, with
 * {refused: {label, row}, applied}; else the row shown before comes back and {applied} is returned. */
export function applyAll(host,rows,failed,only='form',visit=null){
 const applied=[];let r=applyPending(host,failed,only);applied.push(...r.applied);if(r.refused)return {refused:r.refused,applied};
 if(!rows||!visit)return {applied};
 const back=rows.shown;
 for(const row of [...rows.typed.keys()]){visit(row);r=applyPending(host,failed,only);applied.push(...r.applied);
  if(r.refused)return {refused:{...r.refused,row},applied};rows.typed.delete(row);}   // applied: the row is marked no more
 if(rows.shown!==back)visit(back);
 return {applied};
}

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
  settle(f);applied.push(label);
 }
 // a redraw between two Applies: the later forms are found again in the new settings, with their text kept
 const again=pendingForms(host,only).filter(f=>!forms.includes(f));
 for(const f of again){const label=formLabel(f);f.requestSubmit?.();if(failed())return {refused:{label},applied};settle(f);applied.push(label);}
 return {applied};
}

const WORDS={en:{mark:'typed, not applied',not_saved:(what,detail)=>`Not saved: ${what} holds a value that is not applied and is refused: ${detail} Nothing was written.`,
  not_run:(what,detail)=>`Not run: ${what} holds a value that is not applied and is refused: ${detail}`,
  applied:what=>`Applied first: ${what} (typed and not applied before Run).`},
 ko:{mark:'적고 적용하지 않음',not_saved:(what,detail)=>`저장하지 않음: ${what}에 적용하지 않은 값이 있고 거부되었습니다: ${detail} 아무것도 쓰지 않았습니다.`,
  not_run:(what,detail)=>`실행하지 않음: ${what}에 적용하지 않은 값이 있고 거부되었습니다: ${detail}`,
  applied:what=>`먼저 적용함: ${what}(실행 전에 적고 적용하지 않음).`}};
const lang=()=>globalThis.document?.documentElement?.lang==='ko'?'ko':'en';
/** The words of a run stopped by a refused pending value, and of values applied first, in the page's language. */
export const notRunWords=(what,detail)=>WORDS[lang()].not_run(what,detail);
/** The words of a Save or Export stopped by a refused pending value: nothing was written. */
export const notSavedWords=(what,detail)=>WORDS[lang()].not_saved(what,detail);
export const appliedWords=list=>WORDS[lang()].applied(list.join(', '));
