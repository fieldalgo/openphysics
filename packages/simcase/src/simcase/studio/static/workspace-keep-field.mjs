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
