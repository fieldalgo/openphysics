// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What Results says of a current that turns or crowds faster than the elements can follow (cad_document_v17.md section 15).
// The judgement is not part of a record: a finished run answers `current_mesh` beside it, and POST /cad/amounts answers it for a
// record opened from a file.

// each record's note, or null when there is none, and the paragraphs that wait for it
const kept=new WeakMap();
const of=record=>{if(!kept.has(record))kept.set(record,{note:undefined,fill:[]});return kept.get(record);};
/** Keep what was answered beside `record` (undefined or null: nothing to say), and show it where it is waited for. */
export function keepCurrentMesh(record,note){
 if(!record||typeof record!=='object')return;
 const k=of(record);k.note=note??null;for(const fill of k.fill.splice(0))fill(k.note);
}

const number=(x,digits)=>String(Number(Number(x).toPrecision(digits))+0);
// rounded down, so that the advised size is never larger than the one that was worked out
const size=x=>{const step=10**(Math.floor(Math.log10(x))-1);return number(Math.floor(x/step+1e-9)*step,2);};
/** A note {error, body, at_mm, size_mm} in words, {en, ko}, or null for none. `name(body)` gives a body's shown name. */
export function currentMeshText(note,name=b=>b){
 if(!note)return null;
 const at=`(${note.at_mm.map(x=>number(x,4)).join(', ')}) mm`,body=name(note.body),pct=number(note.error*100,2);
 return {en:`The mesh is too coarse for this current: near ${at} in ${body} it turns or crowds faster than the elements can follow. The resistance, and with it the currents and the heat of this run, is off by ${note.error<1?`an estimated ${pct} %`:'more than 100 % by estimate'}. Give the mesh a size of at most ${size(note.size_mm)} mm there and run again.`,
  ko:`이 전류에는 메시가 거칩니다. ${body}의 ${at} 근처에서 전류가 메시의 요소로는 따라가지 못할 만큼 급히 꺾이거나 몰립니다. 저항이, 따라서 이 실행의 전류와 열이 ${note.error<1?`약 ${pct} %`:'100 %가 넘게'} 어긋난 것으로 추정됩니다. 그곳의 메시 크기를 ${size(note.size_mm)} mm 이하로 하여 다시 실행하세요.`};
}
/** Mount a record's note in `host` as p.cad-run-current-mesh, hidden while there is nothing to say; it appears when the answer comes. */
export function mountCurrentMesh(host,record,{word,name}){
 const p=document.createElement('p');p.className='cad-run-current-mesh validation-warning';p.setAttribute('role','note');
 const fill=note=>{const t=currentMeshText(note,name);p.hidden=!t;p.textContent=t?word(t.en,t.ko):'';};
 const k=of(record);fill(k.note);if(k.note===undefined)k.fill.push(fill);
 host.append(p);
 return p;
}
