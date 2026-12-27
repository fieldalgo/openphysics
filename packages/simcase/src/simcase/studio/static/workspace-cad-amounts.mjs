// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a run's conditions asked for and what its mesh gave them (cad_document_v16.md section 16): a round face is
// meshed as flat triangles inside it, so a heat flux or pressure given per area, a convection's area and a body's heat
// source given per volume come out smaller in total, or larger where a hole's circle, meshed inside, leaves more face or
// volume around it. A finished run answers `amounts` beside its record (GET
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
/** The difference in per cent, signed, and what lowers it ({en, ko}): appended to every line (the run's curve tolerance
 * sets how far the mesh's polygons lie inside the round faces). */
function difference(asked,applied){
 const pct=(applied-asked)/asked*100,sign=pct<0?'−':'+',size=Math.abs(pct).toFixed(1);
 return {en:` The difference is ${sign}${size} %; a smaller curve tolerance for the mesh makes it smaller.`,
  ko:` 차이는 ${sign}${size} %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다.`};
}
const KIND={heat_flux:['heat flux','열유속'],convection:['convection','대류'],pressure:['pressure','압력']};
const UNIT={heat_w:'W',area_mm2:'mm²',force_n:'N'};

const v3=v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite);
/** The angle in degrees between two force vectors; null when either is zero. */
function angle(a,b){
 const na=Math.hypot(...a),nb=Math.hypot(...b);
 if(!(na>0)||!(nb>0))return null;
 return Math.acos(Math.min(1,Math.max(-1,(a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/(na*nb))))*180/Math.PI;
}
// a per cent as written: one decimal from 0.1 %, one significant digit below (0.05 %), so a small share still reads
const pct=x=>x>=0.1||x===0?x.toFixed(1):String(Number(x.toPrecision(1)));
/**
 * The line of a pressure's net force on its round faces (`amounts.net_force`, version 16 section 16): the force the
 * mesh's flat triangles push with against the force meant on the exact faces, how far it turned, and the two forces'
 * difference (direction included) as a share of the force meant (`off_of` "asked") or of the pressure times the exact
 * area (`off_of` "gross"). Null where it does not differ, or the force meant is not known (`reason`). `curved`: the run
 * already has curved element edges, so only the smaller curve tolerance is offered.
 */
function netForceLine(id,e,kind,curved){
 if(e?.differs!==true||!['asked','applied','off','gross'].every(k=>Number.isFinite(e[k]))||!['asked','gross'].includes(e.off_of))return null;
 const [en,ko]=KIND[kind]??KIND.pressure;
 const deg=v3(e.asked_vector)&&v3(e.applied_vector)&&e.asked>0?angle(e.asked_vector,e.applied_vector):null,turned=deg!==null&&deg>=0.05;
 const share=e.off/(e.off_of==='asked'?e.asked:e.gross)*100;
 const a=`${g(e.asked)} N`,p=`${g(e.applied)} N`,o=`${g(e.off)} N`,ak=`${gk(e.asked)} N`,pk=`${gk(e.applied)} N`,ok=`${gk(e.off)} N`;
 const of=e.off_of==='asked'?{en:`${pct(share)} % of the force meant`,ko:`뜻한 힘의 ${pct(share)} %`}
  :{en:`${pct(share)} % of the pressure times the area`,ko:`압력×넓이의 ${pct(share)} %`};
 const remedy=curved?{en:' A smaller curve tolerance for the mesh makes it smaller.',ko:' 메시의 곡선 허용 오차를 줄이면 줄어듭니다.'}
  :{en:' A smaller curve tolerance for the mesh, or curved elements, make it smaller.',ko:' 메시의 곡선 허용 오차를 줄이거나 곡선 요소를 쓰면 줄어듭니다.'};
 return {kind:'net_force',id,quantity:'force_n',asked:e.asked,applied:e.applied,off:e.off,off_of:e.off_of,angle:deg,
  en:`${id} (${en}): on its round faces the mesh pushes with a net ${p} where ${a} was meant${turned?`, turned by ${deg.toFixed(1)}°`:''}; the two forces differ by ${o} (${of.en}).${remedy.en}`,
  ko:`${id}(${ko}): 둥근 면에서 메시가 미는 합력은 ${pk}, 뜻한 합력은 ${ak}${turned?`이고 방향이 ${deg.toFixed(1)}° 틀어졌습니다`:'입니다'}. 두 힘의 차이는 ${ok}(${of.ko})입니다.${remedy.ko}`,
  ...(Array.isArray(e.faces)?{faces:[...e.faces]}:{})};
}

/**
 * The lines to show, [{kind: 'condition'|'net_force'|'body', id, quantity, asked, applied, en, ko}], for the entries whose amounts
 * differ by more than 1 % (`differs` true), each ending with the signed difference in per cent and that a smaller curve
 * tolerance makes it smaller; an entry the contract could not ask (a face partly covered, `asked` null)
 * and one within 1 % give none. `doc`: the run's document, for each condition's kind.
 */
export function amountLines(amounts,doc,{curved=false}={}){
 if(!amounts||typeof amounts!=='object')return [];
 const kinds=new Map((doc?.conditions??[]).map(c=>[c.id,c.kind]));
 const out=[],net=amounts.net_force&&typeof amounts.net_force==='object'?amounts.net_force:{},done=new Set();
 // a pressure's net force on its round faces follows the condition's own line (a pressure on plane and round faces);
 // a pressure on round faces only has no condition entry, and its net force line comes after the conditions
 const netLine=id=>{done.add(id);const l=netForceLine(id,net[id],kinds.get(id),curved);if(l)out.push(l);};
 for(const [id,e] of Object.entries(amounts.conditions??{})){conditionLine(id,e);if(Object.hasOwn(net,id))netLine(id);}
 for(const id of Object.keys(net))if(!done.has(id))netLine(id);
 function conditionLine(id,e){
  if(e?.differs!==true||!Number.isFinite(e.asked)||!Number.isFinite(e.applied))return;
  const [en,ko]=KIND[kinds.get(id)]??[kinds.get(id)??'condition','조건'],u=UNIT[e.quantity]??'';
  const a=`${g(e.asked)} ${u}`,p=`${g(e.applied)} ${u}`,ak=`${gk(e.asked)} ${u}`,pk=`${gk(e.applied)} ${u}`;
  const why={en:'round faces are meshed as polygons',ko:'둥근 면이 다각형으로 메시됨'};
  // more than asked: a hole's round edge is meshed as a polygon inside its circle, so the face around it grows
  const more={en:'a hole\'s round edge is meshed as a polygon inside the circle, so the face around it is larger',
   ko:'구멍의 둥근 변이 원 안쪽의 다각형으로 메시되어 그 둘레의 면이 넓어짐'};
  const said=e.applied>e.asked?(e.quantity==='area_mm2'
   ?{en:`${id} (${en}): its faces are meshed with ${p}, more than the ${a} they have: ${more.en}, so it moves that much more heat.`,
     ko:`${id}(${ko}): 면의 ${ak}보다 많은 ${pk}가 메시됨: ${more.ko}. 그만큼 열을 더 옮깁니다.`}
   :e.quantity==='force_n'
   ?{en:`${id} (${en}): ${p} pushes on the mesh, more than the ${a} asked: ${more.en}.`,ko:`${id}(${ko}): ${ak}보다 많은 ${pk}가 메시에 작용함: ${more.ko}.`}
   :{en:`${id} (${en}): ${p} went in, more than the ${a} asked: ${more.en}.`,ko:`${id}(${ko}): ${ak}보다 많은 ${pk}가 들어감: ${more.ko}.`})
   :e.quantity==='area_mm2'
   ?{en:`${id} (${en}): its faces are meshed with ${p} of the ${a} they have: ${why.en}, so it moves that much less heat.`,
     ko:`${id}(${ko}): 면의 ${ak} 중 ${pk}만 메시됨: ${why.ko}. 그만큼 열을 덜 옮깁니다.`}
   :e.quantity==='force_n'
   ?{en:`${id} (${en}): ${p} of the ${a} asked pushes on the mesh: ${why.en}.`,ko:`${id}(${ko}): ${ak} 중 ${pk}가 메시에 작용함: ${why.ko}.`}
   :{en:`${id} (${en}): ${p} of the ${a} asked went in: ${why.en}.`,ko:`${id}(${ko}): ${ak} 중 ${pk}가 들어감: ${why.ko}.`};
  const d=difference(e.asked,e.applied);
  out.push({kind:'condition',id,quantity:e.quantity,asked:e.asked,applied:e.applied,en:said.en+d.en,ko:said.ko+d.ko,...(Array.isArray(e.faces)?{faces:[...e.faces]}:{})});
 }
 for(const [id,e] of Object.entries(amounts.bodies??{})){
  if(e?.differs!==true||!Number.isFinite(e.asked)||!Number.isFinite(e.applied))continue;
  // a body with holes can gain volume: each hole is meshed as a polygon inside its circle, which leaves it smaller
  const said=e.applied>e.asked
   ?{en:`${id} (heat source): ${g(e.applied)} W is generated, more than the ${g(e.asked)} W asked: its holes are meshed as polygons inside their circles, so the meshed volume is larger.`,
     ko:`${id}(열원): ${gk(e.asked)} W보다 많은 ${gk(e.applied)} W가 발생함: 구멍이 원 안쪽의 다각형으로 메시되어 메시 부피가 큽니다.`}
   :{en:`${id} (heat source): ${g(e.applied)} W of the ${g(e.asked)} W asked is generated: round faces are meshed as polygons, so the meshed volume is smaller.`,
     ko:`${id}(열원): ${gk(e.asked)} W 중 ${gk(e.applied)} W가 발생함: 둥근 면이 다각형으로 메시되어 메시 부피가 작습니다.`};
  const d=difference(e.asked,e.applied);
  out.push({kind:'body',id,quantity:e.quantity,asked:e.asked,applied:e.applied,en:said.en+d.en,ko:said.ko+d.ko});
 }
 return out;
}

const el=(tag,props={},...kids)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else n[k]=v;}n.append(...kids);return n;};

/**
 * Mount the lines of a record in `host` (a list .cad-amounts with li[data-condition], li[data-net-force] or li[data-body]); nothing when
 * no amount differs. A record whose amounts are not known yet is asked with ask(record) (POST /cad/amounts, its answer
 * {ok, amounts}) once; the list fills in when it answers. A refusal or an answer without amounts shows nothing.
 */
export function mountAmounts(host,record,{word,ask=null}){
 const list=el('ul',{className:'cad-amounts'});list.hidden=true;
 const fill=a=>{
  // a run solved with curved element edges (its field keeps `edge_nodes_m`) is offered only the smaller curve tolerance
  const lines=amountLines(a,record?.document,{curved:!!record?.field?.edge_nodes_m});
  list.replaceChildren(...lines.map(l=>{const li=el('li',{dataset:l.kind==='body'?{body:l.id}:l.kind==='net_force'?{netForce:l.id}:{condition:l.id}});li.textContent=word(l.en,l.ko);return li;}));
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
