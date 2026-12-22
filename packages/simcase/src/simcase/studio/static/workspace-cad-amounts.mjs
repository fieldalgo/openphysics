// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a run's conditions asked for and what its mesh gave them (cad_document_v16.md section 16, track H): a round face is
// meshed as flat triangles inside it, so a heat flux or pressure given per area, a convection's area and a body's heat
// source given per volume come out smaller in total. A finished run answers `amounts` beside its record (GET
// /cad/runs/<id>, POST /cad/heat); a record opened from a file is asked with POST /cad/amounts. Studio says so only where
// the two differ by more than 1 % (`differs`), beside the run's results, and stays silent otherwise.

export const CAD_AMOUNTS='/api/model3d/cad/amounts';
// the amounts of each record, kept beside it (records are saved as they are; the table is not part of them)
const kept=new WeakMap();
/** Keep a run's `amounts` (null: the run answered none, it has nothing to compare). */
export function keepAmounts(record,amounts){if(record&&typeof record==='object')kept.set(record,amounts??null);}
/** The amounts kept for a record: an object, null (none), a promise (being asked), or undefined (not known yet). */
export const amountsOf=record=>record&&typeof record==='object'?kept.get(record):undefined;

const g=x=>Number(x).toLocaleString('en-US',{maximumSignificantDigits:4,minimumSignificantDigits:Math.abs(x)>=1?3:1});
const gk=x=>Number(x).toLocaleString('ko-KR',{maximumSignificantDigits:4,minimumSignificantDigits:Math.abs(x)>=1?3:1});
const KIND={heat_flux:['heat flux','열유속'],convection:['convection','대류'],pressure:['pressure','압력']};
const UNIT={heat_w:'W',area_mm2:'mm²',force_n:'N'};

/**
 * The lines to show, [{kind: 'condition'|'body', id, quantity, asked, applied, en, ko}], for the entries whose amounts
 * differ by more than 1 % (`differs` true); an entry the contract could not ask (a face partly covered, `asked` null)
 * and one within 1 % give none. `doc`: the run's document, for each condition's kind.
 */
export function amountLines(amounts,doc){
 if(!amounts||typeof amounts!=='object')return [];
 const kinds=new Map((doc?.conditions??[]).map(c=>[c.id,c.kind]));
 const out=[];
 for(const [id,e] of Object.entries(amounts.conditions??{})){
  if(e?.differs!==true||!Number.isFinite(e.asked)||!Number.isFinite(e.applied))continue;
  const [en,ko]=KIND[kinds.get(id)]??[kinds.get(id)??'condition','조건'],u=UNIT[e.quantity]??'';
  const a=`${g(e.asked)} ${u}`,p=`${g(e.applied)} ${u}`,ak=`${gk(e.asked)} ${u}`,pk=`${gk(e.applied)} ${u}`;
  const why={en:'round faces are meshed as polygons',ko:'둥근 면이 다각형으로 메시됨'};
  const said=e.quantity==='area_mm2'
   ?{en:`${id} (${en}): its faces are meshed with ${p} of the ${a} they have: ${why.en}, so it moves that much less heat.`,
     ko:`${id}(${ko}): 면의 ${ak} 중 ${pk}만 메시됨: ${why.ko}. 그만큼 열을 덜 옮깁니다.`}
   :e.quantity==='force_n'
   ?{en:`${id} (${en}): ${p} of the ${a} asked pushes on the mesh: ${why.en}.`,ko:`${id}(${ko}): ${ak} 중 ${pk}가 메시에 작용함: ${why.ko}.`}
   :{en:`${id} (${en}): ${p} of the ${a} asked went in: ${why.en}.`,ko:`${id}(${ko}): ${ak} 중 ${pk}가 들어감: ${why.ko}.`};
  out.push({kind:'condition',id,quantity:e.quantity,asked:e.asked,applied:e.applied,...said,...(Array.isArray(e.faces)?{faces:[...e.faces]}:{})});
 }
 for(const [id,e] of Object.entries(amounts.bodies??{})){
  if(e?.differs!==true||!Number.isFinite(e.asked)||!Number.isFinite(e.applied))continue;
  out.push({kind:'body',id,quantity:e.quantity,asked:e.asked,applied:e.applied,
   en:`${id} (heat source): ${g(e.applied)} W of the ${g(e.asked)} W asked is generated: round faces are meshed as polygons, so the meshed volume is smaller.`,
   ko:`${id}(열원): ${gk(e.asked)} W 중 ${gk(e.applied)} W가 발생함: 둥근 면이 다각형으로 메시되어 메시 부피가 작습니다.`});
 }
 return out;
}

const el=(tag,props={},...kids)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else n[k]=v;}n.append(...kids);return n;};

/**
 * Mount the lines of a record in `host` (a list .cad-amounts with li[data-condition] or li[data-body]); nothing when
 * no amount differs. A record whose amounts are not known yet is asked with ask(record) (POST /cad/amounts, its answer
 * {ok, amounts}) once; the list fills in when it answers. A refusal or an answer without amounts shows nothing.
 */
export function mountAmounts(host,record,{word,ask=null}){
 const list=el('ul',{className:'cad-amounts'});list.hidden=true;
 const fill=a=>{
  const lines=amountLines(a,record?.document);
  list.replaceChildren(...lines.map(l=>{const li=el('li',{dataset:l.kind==='body'?{body:l.id}:{condition:l.id}});li.textContent=word(l.en,l.ko);return li;}));
  list.hidden=!lines.length;
 };
 const known=amountsOf(record);
 if(known instanceof Promise)known.then(fill);
 else if(known!==undefined)fill(known);
 else if(ask&&record?.field){
  // asked once per record; a render before the answer fills its own list from the same promise
  const asked=Promise.resolve().then(()=>ask(record)).then(r=>r?.ok?r.amounts??null:null,()=>null);
  kept.set(record,asked);
  asked.then(a=>{keepAmounts(record,a);fill(a);});
 }
 host.append(list);
 return list;
}
