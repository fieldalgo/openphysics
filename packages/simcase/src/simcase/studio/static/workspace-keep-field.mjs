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
let step=null;                                  // the user's step being handled: {tab, field}, or null while an answer is
if(globalThis.document?.addEventListener)for(const kind of ['click','keydown','change','submit'])document.addEventListener(kind,ev=>{
 step={tab:ev.type==='keydown'?(ev.key==='Tab'?(ev.shiftKey?-1:1):0):step?.tab??0,field:ev.type==='change'?ev.target:step?.field??null};
 const mine=step;setTimeout(()=>{if(step===mine)step=null;},0);},true);
const FIELDS='input,select,textarea',FOCUSABLE=FIELDS+',button,a[href],summary';
const focusables=host=>[...host.querySelectorAll(FOCUSABLE)].filter(e=>!e.disabled&&e.tabIndex>=0&&e.getClientRects().length>0);
const inUse=host=>{const el=host.ownerDocument.activeElement;return !!el&&host.contains(el)&&el.matches(FIELDS);};
const drawn=new WeakMap();                      // host → what its panel shows; host → the drawing that waits
const waiting=new WeakMap();

/**
 * Draws a panel with ``draw``. what: a text naming what the panel shows. An answer of the server that arrives while a
 * field of the same panel is in use does not draw it: the field, its text and the focus stay, and ``later`` is called
 * once the field was left. A step of the user draws at once; when it was Tab out of a changed field, the focus goes on
 * to the next field of the new panel.
 */
export function drawPanel(host,what,draw,later){
 if(!step&&drawn.get(host)===what&&inUse(host)){
  if(waiting.has(host)){waiting.set(host,later);return false;}
  waiting.set(host,later);
  const left=()=>setTimeout(()=>{                // after the click that took the focus, if one did
   if(inUse(host))return;
   host.removeEventListener('focusout',left);const go=waiting.get(host);waiting.delete(host);go?.();},150);
  host.addEventListener('focusout',left);return false;
 }
 const from=step?.tab&&step.field&&host.contains(step.field)?{at:focusables(host).indexOf(step.field),by:step.tab}:null;
 if(waiting.has(host))waiting.set(host,null);draw();drawn.set(host,what);
 if(from&&from.at>=0)setTimeout(()=>{const active=host.ownerDocument.activeElement;if(active&&active!==host.ownerDocument.body&&active.isConnected)return;
  const next=focusables(host)[from.at+from.by];next?.focus();if(next?.matches('input'))next.select?.();},0);
 return true;
}
