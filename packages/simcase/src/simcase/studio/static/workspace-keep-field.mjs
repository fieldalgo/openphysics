// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A settings panel drawn again while the user is in it. Filling the panel anew removes the field in use: the browser
// then reports the half-typed text as a change, the keys that follow go nowhere, and Tab has no next field to go to.
// updatePanel changes the elements that are there instead, so the fields stay the same elements.

/** What makes two nodes the same one: the tag, the id and the names of the data attributes (its handlers follow them). */
const signature=n=>n.nodeType===1?[n.nodeName,n.id,...[...n.attributes].map(a=>a.name).filter(a=>a.startsWith('data-')).sort()].join(' '):String(n.nodeType);

/** The pairs [i, j] of a longest common subsequence of two lists. */
export function commonPairs(a,b){
 const n=a.length,m=b.length,L=Array.from({length:n+1},()=>new Uint32Array(m+1)),out=[];
 for(let i=n-1;i>=0;i--)for(let j=m-1;j>=0;j--)L[i][j]=a[i]===b[j]?L[i+1][j+1]+1:Math.max(L[i+1][j],L[i][j+1]);
 for(let i=0,j=0;i<n&&j<m;){if(a[i]===b[j])out.push([i++,j++]);else if(L[i+1][j]>=L[i][j+1])i++;else j++;}
 return out;
}

function update(old,next,typed){
 if(old.nodeType!==1){if(old.data!==next.data)old.data=next.data;return;}
 const control=old.matches('input,select,textarea'),shown=control?{value:next.value,checked:next.checked}:null;
 for(const {name} of [...old.attributes])if(!next.hasAttribute(name)&&!(name==='open'&&old.nodeName==='DETAILS'))old.removeAttribute(name);
 for(const {name,value} of [...next.attributes])if(old.getAttribute(name)!==value)old.setAttribute(name,value);
 if(old===typed)return;                                    // its text, or its open list, is the user's until it is left
 updateChildren(old,next,typed);
 if(control)for(const k of ['value','checked'])if(old[k]!==shown[k])old[k]=shown[k];
}
function updateChildren(old,next,typed){
 const mine=[...old.childNodes],theirs=[...next.childNodes],pairs=new Map(commonPairs(mine.map(signature),theirs.map(signature)).map(([i,j])=>[j,mine[i]]));
 const staying=new Set(pairs.values());let after=null;
 for(let j=theirs.length-1;j>=0;j--){
  const kept=pairs.get(j);if(kept)update(kept,theirs[j],typed);else old.insertBefore(theirs[j],after);
  after=kept??theirs[j];
 }
 for(const n of mine)if(!staying.has(n))n.remove();
}

/**
 * Draws ``html`` in ``host``. same: the panel shows the same thing as before, so its elements are updated in place;
 * otherwise it is filled anew, and half-typed text in it is not a value. typing: the control with the focus keeps what
 * is typed in it (an answer arrived meanwhile); without it every control shows the new HTML's value.
 */
export function updatePanel(host,html,{same,typing}){
 const active=host.ownerDocument.activeElement,field=active&&host.contains(active)&&active.matches('input,select,textarea')?active:null;
 if(!same){if(field)field.onchange=null;host.innerHTML=html;return;}
 const next=host.cloneNode(false);next.innerHTML=html;updateChildren(host,next,typing?field:null);
}

// -- pages that fill their panel anew at every drawing: an answer that arrives while a field is in use waits
/** A field that text is typed in: a list, a slider or a box has its value at once, and its answer is to be shown. */
const TEXT='textarea,input:not([type=range]):not([type=checkbox]):not([type=radio]):not([type=button]):not([type=submit]):not([type=file])';
let step=null;                                  // the user's step being handled: {field: the one changed}, or null while an answer is
let tab=0;                                      // the Tab being handled: 1, -1 with Shift, else 0
let applied=null;                               // the field or form whose text was last applied, until it is typed in again
let typed=null;                                 // the field that was typed in last, until its text is applied
const sent=new WeakSet();                       // every field whose text was applied, until it is typed in again
/** Coming to a text field and typing in it change nothing yet: an answer that comes at that moment is still an answer. */
const onlyTyping=ev=>(ev.type==='click'||ev.type==='keydown'&&ev.key!=='Enter')&&!!ev.target.matches?.(TEXT);
function follow(ev){
 if(ev.type==='input'){if(applied?.contains(ev.target))applied=null;sent.delete(ev.target);typed=ev.target;
  for(let host=ev.target;host;host=host.parentElement)if(keeps.has(host)){record(host);break;}
  return;}
 if(ev.type==='change'||ev.type==='submit'||ev.type==='keydown'&&ev.key==='Enter'&&!ev.isComposing)if(ev.target===typed||ev.target.contains?.(typed))typed=null;
 if(ev.type==='submit')for(const field of ev.target.elements??[])sent.add(field);
 if(ev.type==='change'||ev.type==='submit')applied=ev.target;
 if(ev.type==='keydown'&&ev.key==='Tab'){const mine=tab=ev.shiftKey?-1:1;setTimeout(()=>{if(tab===mine)tab=0;},0);return;}
 if(ev.type==='click')for(const field of ev.target.closest?.('[data-shell-ply-apply]')?.closest('[data-shell-ply]')?.querySelectorAll('input,select')??[])sent.add(field);
 if(onlyTyping(ev))return;
 const mine=step={field:ev.type==='change'?ev.target:step?.field??null};setTimeout(()=>{if(step===mine)step=null;},0);
}
if(globalThis.document?.addEventListener)for(const kind of ['click','keydown','input','change','submit'])document.addEventListener(kind,follow,true);
const FOCUSABLE='input,select,textarea,button,a[href],summary';
const focusables=host=>[...host.querySelectorAll(FOCUSABLE)].filter(e=>!e.disabled&&e.tabIndex>=0&&e.getClientRects().length>0);
/** The host has the focus in a text field whose text is not applied yet, or that was only just come to. */
const inUse=host=>{const el=host.ownerDocument?.activeElement;return !!el&&host.contains(el)&&el.matches(TEXT)&&!applied?.contains(el);};
/** Gives an element the focus after an answer, unless the user went on to a text field meanwhile. */
export const focusAfterAnswer=el=>{if(!el?.ownerDocument.activeElement?.matches(TEXT))el?.focus();};
const drawn=new WeakMap();                      // host → [the document, what its panel shows]
const waiting=new WeakMap();                    // host → the drawing that waits, or null

/**
 * Whether the drawing of a panel is to wait: an answer arrived while a text field of it is in use. ``later`` is then
 * called once the field was left. false: draw now.
 */
export function waits(host,later){
 if(step||!inUse(host))return false;
 if(waiting.has(host)){waiting.set(host,later);return true;}
 waiting.set(host,later);
 const left=()=>setTimeout(()=>{                // after the click that took the focus, if one did
  if(inUse(host))return;
  host.removeEventListener('focusout',left);const go=waiting.get(host);waiting.delete(host);go?.();},150);
 host.addEventListener('focusout',left);return true;
}

/**
 * Draws a whole page with ``draw``, which fills ``host`` by its id. While an answer finds a text field of ``host`` half typed,
 * a stand-in with that id takes what is drawn, so the field stays with its text, its cursor and its handlers;
 * ``later`` draws the panel once the field was left.
 */
export function drawAround(host,draw,later){
 if(host.ownerDocument.activeElement!==typed||!waits(host,later)){if(waiting.has(host))waiting.set(host,null);draw();return;}
 const id=host.id,stand=host.cloneNode(false);stand.hidden=true;host.before(stand);host.removeAttribute('id');
 try{draw();}finally{stand.remove();host.id=id;}
}

// -- text of a form that no Apply or Enter has sent
/** What has an Apply of its own: a form, or a ply of a laminate. */
const APPLIED_WHOLE='form,[data-shell-ply]';
/** The fields of those: [form, field, its key in the panel]. */
function formFields(host){
 const seen=new Map(),out=[];
 for(const form of host?.querySelectorAll?.(APPLIED_WHOLE)??[])for(const field of form.querySelectorAll('input[name],select[name],textarea[name]')){
  const name=[...form.attributes].filter(a=>a.name.startsWith('data-')).map(a=>a.name+'='+a.value).join(' ')+' '+field.name,n=seen.get(name)??0;
  seen.set(name,n+1);out.push([form,field,name+' '+n]);}
 return out;
}
const boxed=el=>el.type==='checkbox'||el.type==='radio',shows=el=>boxed(el)?el.checked:el.value;
const drawnWith=new WeakMap();                  // field → what it showed when the panel was drawn
const changed=el=>drawnWith.has(el)&&drawnWith.get(el)!==shows(el);
/** Forms that add a new thing: what is typed in them is in no model yet, and nobody takes it for the model's. */
const ADDS='[data-frame-op],[data-frame-add-key]';
/**
 * What is typed on one page and not applied: kept while another row, tab or page is shown, until it is applied, set back
 * or ``clear`` is called (another document is opened). row(): the row its panel shows; show(row): shows another one;
 * over(text): what notApplied said does not hold any longer.
 */
export function keptTexts({row,show,over}){
 return {rows:new Map(),opening:0,told:null,row,show,over,
  clear(){this.rows.clear();this.opening++;this.quiet();},
  /** The page is left, or what was asked for is no longer asked. */
  quiet(){const told=this.told;this.told=null;if(told)over(told.text);},
  any(){return [...this.rows.values()].some(texts=>[...texts.values()].some(t=>!t.adds));}};
}
const keeps=new WeakMap();                      // host → [the keptTexts of the page drawn in it, the row, its opening]
const plies=host=>host.querySelectorAll('[data-shell-ply]').length;
/** Takes down what is typed in the panel of ``host`` and not applied. */
function record(host){
 const [kept,row,opening]=keeps.get(host)??[];if(!kept||opening!==kept.opening)return;
 const texts=kept.rows.get(row)??new Map();
 for(const [form,el,key] of formFields(host)){
  if(!drawnWith.has(el))continue;                          // of another page, drawn since
  if(changed(el)&&!sent.has(el))texts.set(key,{was:drawnWith.get(el),now:shows(el),adds:form.matches(ADDS),plies:form.nodeName==='FORM'?null:plies(host)});
  else texts.delete(key);
 }
 if(texts.size)kept.rows.set(row,texts);else kept.rows.delete(row);
 const told=kept.told;
 if(told&&!(kept.row()===told.row&&told.keys.some(k=>kept.rows.get(told.row)?.has(k)))){
  kept.quiet();for(const p of host.querySelectorAll('[role=status]'))if(p.textContent===told.text)p.remove();}
}
/** Draws, and puts what was typed at this row and not applied in its fields again, where the model's value is as it was. */
function drawKept(host,draw,kept){
 record(host);keeps.delete(host);draw();
 const row=kept.row(),texts=kept.rows.get(row),seen=new Set(),count=plies(host);
 for(const [,el,key] of formFields(host)){
  drawnWith.set(el,shows(el));const t=texts?.get(key);
  // a ply goes by its place: with a ply more or less another one may have come there
  if(!t||t.was!==shows(el)||t.plies!==null&&t.plies!==count)continue;
  seen.add(key);if(boxed(el))el.checked=t.now;else el.value=t.now;}
 for(const key of [...texts?.keys()??[]])if(!seen.has(key))texts.delete(key);
 if(texts&&!texts.size)kept.rows.delete(row);
 keeps.set(host,[kept,row,kept.opening]);
}
/** Draws; keep: the fields typed in and not applied get their text again, where the model's value is as it was. */
function drawForms(host,draw,keep,kept){
 if(kept)return drawKept(host,draw,kept);
 keeps.delete(host);
 // a ply goes by its place, and another ply may have come there
 const typed=new Map(keep?formFields(host).filter(([form,el])=>form.nodeName==='FORM'&&!sent.has(el)&&changed(el)).map(([,el,key])=>[key,[drawnWith.get(el),shows(el)]]):[]);
 draw();
 for(const [,el,key] of formFields(host)){
  drawnWith.set(el,shows(el));const was=typed.get(key);if(!was||was[0]!==shows(el))continue;
  if(boxed(el))el.checked=was[1];else el.value=was[1];}
}
const NOT_APPLIED={en:(does,names)=>`${does}: ${names} on this page ${names.includes(', ')?'are':'is'} changed but not applied. Press its Apply button, then try again.`,
 ko:(does,names)=>`${does}: 이 화면에서 고친 ${names} 값이 아직 적용되지 않았습니다. 그 칸의 Apply(적용) 단추를 누른 뒤 다시 하십시오.`};
const DOES={save:{en:'Nothing was saved',ko:'저장하지 않았습니다'},run:{en:'Not run',ko:'실행하지 않았습니다'},plies:{en:'The plies are as they were',ko:'층을 그대로 두었습니다'}};
/**
 * What the page says instead of saving or running while a form of its panel shows a value the model does not have, or
 * null. The first such field gets the focus. kept: the page's keptTexts; its other rows are looked at too, and the first
 * one with such a value is shown.
 */
export function notApplied(host,does,kept=null){
 if(!host)return null;
 const asStep=f=>{const mine=step=step??{field:null};try{f();}finally{if(step===mine)step=null;}};
 const go=waiting.get(host);if(go){waiting.set(host,null);asStep(go);}
 // a text that was applied is the model's, though its panel is drawn anew only with the server's answer
 const ofPlies=does==='plies';                     // moving, adding or removing a ply: only the plies' own fields are in the way
 // a text that was applied is the model's already, though its panel is drawn anew only with the server's answer
 const find=()=>formFields(host).filter(([form,el])=>!form.matches(ADDS)&&changed(el)&&!sent.has(el)&&!(ofPlies&&form.nodeName==='FORM'));
 let found=find();
 if(kept){
  record(host);const here=kept.row();
  if(!ofPlies)for(const [row,texts] of [...kept.rows]){
   if(found.length)break;
   if(row===here||![...texts.values()].some(t=>!t.adds))continue;
   try{asStep(()=>kept.show(row));}catch{kept.rows.delete(row);}        // a row that the model no longer has
   found=find();
  }
  if(!found.length&&kept.row()!==here)asStep(()=>kept.show(here));
 }
 if(!found.length)return null;
 found[0][1].focus();
 if(kept&&host.ownerDocument.activeElement!==found[0][1]){asStep(()=>kept.show(kept.row()));found=find();found[0]?.[1].focus();}   // its page is not shown
 const fields=found.map(([,el])=>el);
 const lang=globalThis.document?.documentElement?.lang==='ko'?'ko':'en';
 const label=el=>(el.getAttribute('aria-label')||el.labels?.[0]?.textContent||el.name).replace(/\s+/g,' ').trim();
 const text=NOT_APPLIED[lang](DOES[does][lang],[...new Set(fields.map(label))].map(n=>`“${n}”`).join(', '));
 if(kept)kept.told={text,row:kept.row(),keys:found.map(([,,key])=>key)};
 return text;
}

/**
 * Draws a panel with ``draw``. of: the document it is of; what: a text naming what it shows. An answer of the server
 * that arrives while a text field of the panel is in use does not draw it: the field, its text and the focus stay, and
 * ``later`` is called once the field was left. A step of the user draws at once; when it was Tab out of a changed
 * field, the focus goes on to the next field of the new panel. Text typed in a form and not applied stays in it;
 * kept: the page's keptTexts, which hold it while another row, tab or page is shown.
 */
export function drawPanel(host,of,what,draw,later,kept=null){
 const was=drawn.get(host);if(was&&was[0]===of&&waits(host,later))return false;
 const from=tab&&step?.field&&host.contains(step.field)?{at:focusables(host).indexOf(step.field),by:tab}:null;
 if(waiting.has(host))waiting.set(host,null);drawForms(host,draw,!!was&&was[0]===of&&was[1]===what,kept);drawn.set(host,[of,what]);
 if(from&&from.at>=0)setTimeout(()=>{const active=host.ownerDocument.activeElement;if(active&&active!==host.ownerDocument.body&&active.isConnected)return;
  const next=focusables(host)[from.at+from.by];next?.focus();if(next?.matches('input'))next.select?.();},0);
 return true;
}
