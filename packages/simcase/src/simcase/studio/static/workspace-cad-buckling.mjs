// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Linear buckling of a CAD part or assembly (cad_document_v17.md section 17): the `buckling` study's words and its notes
// before a run. A buckling study finds the lowest load factors: the numbers the study's loads, all of them together,
// are multiplied by when the part stops being stable and bends away.

import {liveBodies} from './workspace-cad-physics.mjs';
import {bondedGroups} from './workspace-cad-modes.mjs';

export const BUCKLING_KIND='buckling';
/** The document version that takes the kind (section 17.2). */
export const BUCKLING_SINCE=17;
export const BUCKLING_RESULT='cad-buckling-v1';
/** The number of load factors a study finds: a whole number from 1 to 40 (section 17.2). */
export const BUCKLING_COUNT=Object.freeze({min:1,max:40});
// the count a new study starts with (section 17.2: a symmetric part gives its factors in equal pairs)
export const NEW_BUCKLING=Object.freeze({count:4});

/** What buckling is, in one sentence for someone who has not met the word. */
export const BUCKLING_WHAT=Object.freeze({key:'what',
 en:'Buckling: a thin or long part pressed along its length can suddenly bend or wrinkle sideways under a load its material could still carry. This study finds how many times the study\'s loads the part can take before that happens.',
 ko:'좌굴: 길이 방향으로 눌린 얇거나 긴 부품은 재료가 아직 견딜 수 있는 하중에서도 갑자기 옆으로 휘거나 주름질 수 있습니다. 이 스터디는 그런 일이 일어나기 전까지 부품이 스터디 하중의 몇 배를 견디는지 찾습니다.'});
/** The sentence of section 17.1: one factor multiplies every load. */
export const BUCKLING_FACTOR=Object.freeze({key:'factor',
 en:'The factor multiplies every load of the study together, its weight included: the part buckles when all of them reach that many times their values.',
 ko:'배수는 스터디의 모든 하중에 무게까지 함께 곱해집니다. 모든 하중이 그 배수만큼 커졌을 때 부품이 좌굴합니다.'});

/** A buckling study's one line, {en, ko}: "Column · Buckling · 4 lowest load factors · second order". */
export function bucklingText(s){
 const n=s.count,one=n===1;
 return {en:`${s.name} · Buckling · ${one?'the lowest load factor':`${n} lowest load factors`}${s.element_order===2?' · second order':''}`,
  ko:`${s.name} · 좌굴 · ${one?'가장 낮은 하중 배수':`가장 낮은 하중 배수 ${n}개`}${s.element_order===2?' · 2차':''}`};
}

/** Studio's check of a buckling study's count before an edit (section 17.2), as the reader words it, or null. */
export function bucklingCountProblem(study,index){
 const at=`/studies/${index}/count`;
 if(!Number.isInteger(study.count))return {code:'CAD_SCHEMA',path:at,params:{}};
 if(study.count<BUCKLING_COUNT.min||study.count>BUCKLING_COUNT.max)return {code:'CAD_RANGE',path:at,params:{}};
 return null;
}

const faceBody=f=>typeof f==='string'?f.split('/')[0]:null;
const SUPPORTS=Object.freeze(['fixed','symmetry','displacement']);
const isTable=v=>v!==null&&typeof v==='object';
const joinIds=xs=>xs.join(', ');
// a load with a value other than 0 (a pressure's pa, a force's components), as the server's buckling_no_load counts one
const loading=c=>c?.kind==='pressure'?Number(c.pa??0)!==0:c?.kind==='force'?['fx','fy','fz'].some(k=>Number(c[k]??0)!==0):false;
const accelerated=s=>Array.isArray(s?.acceleration_m_s2)&&s.acceleration_m_s2.some(v=>v!==0);

/** The bodies a buckling study solves (version 16 section 18.1: every body when it lists none), in the model's order. */
export function bucklingBodies(doc,study){
 let live=[];try{live=liveBodies(doc);}catch{live=Array.isArray(study?.bodies)?[...study.bodies]:[];}
 return Array.isArray(study?.bodies)?live.filter(b=>study.bodies.includes(b)):live;
}
/** The properties a buckling study needs of each solved body's material (section 17.3 item 3): Young's modulus and
 * Poisson's ratio, [[key, en, ko]]. Density, needed only with an acceleration, is the acceleration's own note. */
export const BUCKLING_NEEDS=Object.freeze([['young_modulus',"Young's modulus",'영률'],['poisson_ratio',"Poisson's ratio",'푸아송 비']]);

/** By material, the properties the buckling studies need and the first study (its name) that needs each, as a Map of Maps:
 * Young's modulus and Poisson's ratio of every material of a body a buckling study solves (section 17.3 item 3). */
export function bucklingMaterialNeeds(doc){
 const out=new Map(),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 for(const s of doc?.studies??[]){
  if(s.kind!==BUCKLING_KIND)continue;
  for(const body of bucklingBodies(doc,s)){const m=entry.get(body);if(!m)continue;
   if(!out.has(m))out.set(m,new Map());
   for(const [key] of BUCKLING_NEEDS)if(!out.get(m).has(key))out.get(m).set(key,s.name);}
 }
 return out;
}

/**
 * The notes of a buckling study before a run (section 17), [{key, en, ko, warn?, ...}], in this order:
 * `what`: what buckling is; `factor`: one factor multiplies every load, the weight included;
 * `properties` (warn): solved bodies whose material lacks a property the run needs, which it refuses;
 * `table` (warn): a Young's modulus given as a temperature table, which this study refuses;
 * `support` (warn): each group of bonded solved bodies with no support: the run is refused;
 * `displacement` (warn): displacement supports on a solved body held at a value other than 0, which the run refuses
 *   (buckling_displacement: the factor would multiply them too), with their `conditions`;
 * `no_load` (warn): no pressure, force or acceleration on the solved bodies: nothing loads the part, the run is refused;
 * `symmetry`: a symmetry plane leaves only the shapes symmetric about it;
 * `separated`: a separated pair transfers nothing, and each side needs its own support.
 * `separated` and `bonded` are the touching pairs of the model by state, [[a, b]].
 */
export function bucklingNotes(doc,study,{separated=[],bonded=[]}={}){
 if(study?.kind!==BUCKLING_KIND)return [];
 const out=[{...BUCKLING_WHAT},{...BUCKLING_FACTOR}],solved=bucklingBodies(doc,study),on=new Set(solved),needed=BUCKLING_NEEDS;
 const mats=new Map((doc?.materials??[]).map(m=>[m.id,m])),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 const missing=[],tabled=[];
 for(const body of solved){
  const id=entry.get(body)??null,m=mats.get(id),name=m?.name??null;
  const lacks=needed.filter(([k])=>!m||m[k]===undefined||m[k]===null);
  if(lacks.length)missing.push({body,material:id,name,property:lacks[0][0],lacks:lacks.map(([k])=>k)});
  else if(isTable(m.young_modulus))tabled.push({body,material:id,name,property:'young_modulus'});
 }
 const shown=b=>b.name?`${b.body} (${b.name})`:b.body;
 if(missing.length){
  const what=(b,i)=>needed.filter(([k])=>b.lacks.includes(k)).map(x=>x[i]).join(', ');
  out.push({key:'properties',warn:true,bodies:missing.map(({lacks,...b})=>b),
   en:`Buckling needs Young's modulus and Poisson's ratio for every body the study solves, and the run is refused without them. Missing: ${missing.map(b=>`${shown(b)}: ${what(b,1)}`).join('; ')}.`,
   ko:`좌굴에는 스터디가 푸는 모든 바디의 영률과 푸아송 비가 필요하며, 없으면 실행이 거부됩니다. 없는 것: ${missing.map(b=>`${shown(b)}: ${what(b,2)}`).join('; ')}.`});
 }
 if(tabled.length){const list=joinIds(tabled.map(shown));
  out.push({key:'table',warn:true,bodies:tabled,en:`The Young's modulus of ${list} is a temperature table: buckling takes no temperature, and the run is refused. Give it one value.`,
   ko:`${list}의 영률은 온도 표입니다. 좌굴은 온도를 쓰지 않으므로 실행이 거부됩니다. 값 하나를 주세요.`});}
 const conds=(doc?.conditions??[]).filter(c=>Array.isArray(c.faces)&&c.faces.some(f=>on.has(faceBody(f))));
 const held=new Set(conds.filter(c=>SUPPORTS.includes(c.kind)).flatMap(c=>c.faces.map(faceBody)).filter(b=>on.has(b)));
 const free=bondedGroups(solved,bonded).filter(g=>!g.some(b=>held.has(b)));
 if(free.length){const list=free.map(g=>g.length>1?`${joinIds(g)} (bonded together)`:g[0]).join('; '),lk=free.map(g=>g.length>1?`${joinIds(g)}(서로 접합)`:g[0]).join('; ');
  out.push({key:'support',warn:true,groups:free,en:`Every body needs a support (fixed, symmetry or displacement), alone or through bodies bonded to it: ${list} ${free.length===1&&free[0].length===1?'has':'have'} none, so the run is refused.`,
   ko:`모든 바디는 직접 또는 접합된 바디를 거쳐 지지(고정, 대칭, 변위)를 가져야 합니다. ${lk}에는 지지가 없어 실행이 거부됩니다.`});}
 const moved=conds.filter(c=>c.kind==='displacement'&&['dx','dy','dz'].some(k=>Number.isFinite(c[k])&&c[k]!==0)).map(c=>c.id);
 if(moved.length)out.push({key:'displacement',warn:true,conditions:moved,en:`A buckling study multiplies every load by its factor, and a displacement held at a value other than 0 would be multiplied too (${joinIds(moved)}): the run is refused. Hold it at 0, or use a force or a pressure.`,
  ko:`좌굴 스터디는 모든 하중에 배수를 곱하므로, 0이 아닌 값으로 붙잡은 변위도 함께 곱해집니다(${joinIds(moved)}). 실행이 거부됩니다. 0으로 붙잡거나 힘이나 압력을 쓰세요.`});
 if(!conds.some(loading)&&!accelerated(study))
  out.push({key:'no_load',warn:true,en:'Nothing loads the bodies this study solves: it has no pressure or force other than 0 on them and no acceleration. Buckling is found as a factor on the loads, so the run is refused without one. Add the load the part carries.',
   ko:'이 스터디가 푸는 바디에 하중이 없습니다. 0이 아닌 압력이나 힘도, 가속도도 없습니다. 좌굴은 하중에 곱하는 배수로 찾으므로, 하중이 없으면 실행이 거부됩니다. 부품이 받는 하중을 더하세요.'});
 const sym=conds.filter(c=>c.kind==='symmetry').map(c=>c.id);
 if(sym.length)out.push({key:'symmetry',conditions:sym,en:`A symmetry plane (${joinIds(sym)}) leaves only the buckling shapes that are symmetric about it: the whole part may buckle in another shape at a lower factor, which is then not found.`,
  ko:`대칭면(${joinIds(sym)})은 그 면에 대칭인 좌굴 모양만 남깁니다. 부품 전체는 다른 모양으로 더 낮은 배수에서 좌굴할 수 있으며, 그 배수는 찾지 못합니다.`});
 const sep=separated.filter(([a,b])=>on.has(a)||on.has(b));
 if(sep.length){const pairs=sep.map(p=>p.join(' · ')).join(', ');
  out.push({key:'separated',pairs:sep,en:`A separated pair transfers nothing (${pairs}), neither under the loads nor as the part buckles, and each side needs its own support.`,
   ko:`분리된 쌍은 아무것도 전하지 않습니다(${pairs}). 하중을 받을 때도, 부품이 좌굴할 때도 마찬가지이며, 각 쪽에 지지가 따로 있어야 합니다.`});}
 return out;
}

// ---- the record (section 17.7) -----------------------------------------------------------------------------------

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const finite=Number.isFinite;
function bytesOf(text){try{return typeof text==='string'?atob(text).length:-1;}catch{return -1;}}
const exactly=(o,keys)=>isObject(o)&&Object.keys(o).length===keys.length&&keys.every((k,i)=>Object.keys(o)[i]===k);
const inOrder=(o,keys,needed)=>{const ks=Object.keys(o);return needed.every(k=>ks.includes(k))&&ks.every(k=>keys.includes(k))
 &&ks.every((k,i)=>!i||keys.indexOf(k)>keys.indexOf(ks[i-1]));};
const triple=v=>Array.isArray(v)&&v.length===3&&v.every(finite);
/** The record's field and surface keys, in the writers' order (section 17.7). */
export const BUCKLING_FIELD_KEYS=Object.freeze(['nodes_m','tetrahedra','regions','region_names','boundary_faces','displacement_m',
 'von_mises_pa','principal_stress_pa','nodal_stress','buckling_shapes','quadratic_edges']);
export const BUCKLING_SURFACE_KEYS=Object.freeze(['origin_m','unit','faces','regions','counts','positions','indices','triangle_faces',
 'displacement','stress_reading','von_mises','principal_max','principal_min','von_mises_min','von_mises_max','principal_min_min',
 'principal_max_max','buckling_shapes']);
const VALUES=Object.freeze(['factors','bodies','prestress','unused_conditions','warnings']);
export const BELOW_LOAD='W-BUCKLING-BELOW-LOAD',ABOVE_YIELD='W-BUCKLING-ABOVE-YIELD';
/** The largest relative residual of a factor the record holds (section 17.7: at most 10⁻⁶, the engine's acceptance). One
 * named place, as the contract may change it for thin parts. */
export const BUCKLING_RESIDUAL_LIMIT=1e-6;
export const isBucklingRecord=r=>r?.result===BUCKLING_RESULT;

/** Whether an entry of W-BUCKLING-ABOVE-YIELD's `bodies` reads (section 17.6): a solved body once, its material, its
 * stress above its yield strength, the place of its largest stress, and `held_by` only as a list of condition IDs. */
function yieldEntry(x,bodies){
 const keys=['body','material','stress_pa','yield_strength_pa','at_mm',...(isObject(x)&&Object.hasOwn(x,'held_by')?['held_by']:[])];
 return exactly(x,keys)&&Object.hasOwn(bodies,x.body)&&typeof x.material==='string'&&finite(x.stress_pa)&&finite(x.yield_strength_pa)
  &&x.yield_strength_pa>0&&x.stress_pa>x.yield_strength_pa&&triple(x.at_mm)
  &&(!Object.hasOwn(x,'held_by')||(Array.isArray(x.held_by)&&x.held_by.length>0&&x.held_by.every(c=>typeof c==='string')));
}

/**
 * Whether a record reads as a buckling run (section 17.7): `cad-buckling-v1` of a version 17 document whose study is a
 * buckling study at element order 2 with `count` factors; `values.factors` one entry per factor, rising and positive,
 * each residual at most BUCKLING_RESIDUAL_LIMIT and its stress finite; `values.bodies` per solved body; the prestress's values; the two
 * warnings of section 17.6 with their params, and the structural record's after them; with maps, the field and surface
 * keys of section 17.7 in their order, each shape an array of three numbers per node (every ten-node node) and per
 * surface vertex.
 */
export function isCadBucklingRecord(r){
 if(!isObject(r)||r.result!==BUCKLING_RESULT||typeof r.run!=='string'||!r.run)return false;
 const d=r.document,study=(d?.studies??[]).find(x=>x?.id===r.study);
 if(!isObject(d)||d.version<BUCKLING_SINCE||study?.kind!==BUCKLING_KIND||!Number.isInteger(study.count)||study.element_order!==2)return false;
 const v=r.values;
 if(!isObject(v)||!inOrder(v,VALUES,['factors','bodies','prestress']))return false;
 const f=v.factors;
 if(!Array.isArray(f)||f.length!==study.count)return false;
 let last=0;
 for(const x of f){
  if(!exactly(x,['load_factor','relative_residual','stress_at_factor_pa']))return false;
  if(!(finite(x.load_factor)&&x.load_factor>0&&x.load_factor>=last)||!(finite(x.relative_residual)&&x.relative_residual>=0&&x.relative_residual<=BUCKLING_RESIDUAL_LIMIT)
     ||!(finite(x.stress_at_factor_pa)&&x.stress_at_factor_pa>=0))return false;
  last=x.load_factor;
 }
 const bodies=v.bodies;
 if(!isObject(bodies)||!Object.keys(bodies).length)return false;
 for(const b of Object.values(bodies))
  if(!exactly(b,['volume_mm3','material','max_von_mises_pa','stress_at_factor_1_pa','yield_strength_pa'])||!(finite(b.volume_mm3)&&b.volume_mm3>0)
     ||typeof b.material!=='string'||!(finite(b.max_von_mises_pa)&&b.max_von_mises_pa>=0)||!(finite(b.stress_at_factor_1_pa)&&b.stress_at_factor_1_pa>=0)
     ||!(b.yield_strength_pa===null||(finite(b.yield_strength_pa)&&b.yield_strength_pa>0)))return false;
 if(!isObject(v.prestress)||!isObject(v.prestress.bodies))return false;
 if(Object.hasOwn(v,'unused_conditions')&&!(Array.isArray(v.unused_conditions)&&v.unused_conditions.every(x=>typeof x==='string')))return false;
 if(Object.hasOwn(v,'warnings')){
  const w=v.warnings;
  if(!Array.isArray(w)||!w.length||!w.every(x=>isObject(x)&&typeof x.code==='string'&&typeof x.message==='string'))return false;
  // section 17.7: W-BUCKLING-BELOW-LOAD, then W-BUCKLING-ABOVE-YIELD, then the structural record's, each once
  const at=code=>w.findIndex(x=>x.code===code),below=at(BELOW_LOAD),above=at(ABOVE_YIELD);
  if(w.filter(x=>x.code===BELOW_LOAD).length>1||w.filter(x=>x.code===ABOVE_YIELD).length>1)return false;
  if(below>0||(above>=0&&above!==(below>=0?1:0)))return false;
  if(below>=0){const x=w[below];if(!exactly(x,['code','message','params'])||!exactly(x.params,['factor'])||x.params.factor!==f[0].load_factor||!(x.params.factor<1))return false;}
  else if(f[0].load_factor<1)return false;
  if(above>=0){const x=w[above],list=x.params?.bodies;
   if(!exactly(x,['code','message','params'])||!exactly(x.params,['bodies'])||!Array.isArray(list)||!list.length||!list.every(e=>yieldEntry(e,bodies))
      ||new Set(list.map(e=>e.body)).size!==list.length)return false;}
 }else if(f[0].load_factor<1)return false;
 if(r.maps==='not kept')return !Object.hasOwn(r,'field')&&!Object.hasOwn(r,'surface');
 if(r.maps!=='kept')return false;
 const fd=r.field,s=r.surface;
 if(!exactly(fd,BUCKLING_FIELD_KEYS)||!exactly(s,BUCKLING_SURFACE_KEYS))return false;
 const nodes=bytesOf(fd.nodes_m)/24,edges=bytesOf(fd.quadratic_edges)/8,all=nodes+edges;
 if(!Number.isSafeInteger(nodes)||nodes<=0||!Number.isSafeInteger(edges)||edges<0)return false;
 if(!Array.isArray(fd.buckling_shapes)||fd.buckling_shapes.length!==study.count||!fd.buckling_shapes.every(x=>bytesOf(x)===all*24))return false;
 const n=s.counts?.vertices;
 if(!Number.isSafeInteger(n)||n<=0||bytesOf(s.positions)!==n*12)return false;
 return Array.isArray(s.buckling_shapes)&&s.buckling_shapes.length===study.count&&s.buckling_shapes.every(x=>bytesOf(x)===n*12);
}

// ---- the words of a record (section 17.6) ------------------------------------------------------------------------

const sig=(x,lang='en',d=3)=>Number(Number(x).toPrecision(d)).toLocaleString(lang==='ko'?'ko-KR':'en-US',{maximumFractionDigits:12});
/** A stress in the unit that reads best, three significant digits (or `digits`): "105 MPa". */
export function stressWords(pa,lang='en',digits=3){
 const a=Math.abs(pa),[s,u]=a>=1e9?[1e-9,'GPa']:a>=1e6?[1e-6,'MPa']:a>=1e3?[1e-3,'kPa']:[1,'Pa'];
 return `${sig(pa*s,lang,digits)} ${u}`;
}
/** A stress and the yield strength it is compared with, with as many digits (3 to 8) as it takes for a stress above the
 * yield not to read as equal to it: [stress, yield]. */
export function stressAgainstYield(pa,yieldPa,lang='en'){
 let d=3;while(d<8&&stressWords(pa,'en',d)===stressWords(yieldPa,'en',d))d++;
 return [stressWords(pa,lang,d),stressWords(yieldPa,lang,d)];
}
/** A load factor with three significant digits, more (up to 8) where three would round it to 1 (or a factor below 1 up
 * to 1), so that a factor near the loads given never reads as 1, nor one under them as at them, beside the warning. */
export function factorNumber(x,lang='en'){
 let d=3;const r=k=>Number(Number(x).toPrecision(k));
 while(d<8&&((x<1&&r(d)>=1)||(x!==1&&r(d)===1)))d++;
 return sig(x,lang,d);
}
/** What a load factor means, in plain words {en, ko}: "Buckles at 103 times the loads given." Below 1: "Buckles under
 * the loads given, at 0.103 times them." */
export function factorMeaning(x){
 if(x<1)return {en:`Buckles under the loads given, at ${factorNumber(x)} times them.`,ko:`주어진 하중에 못 미치는, 그 ${factorNumber(x,'ko')}배의 하중에서 좌굴합니다.`};
 return {en:`Buckles at ${factorNumber(x)} times the loads given.`,ko:`주어진 하중의 ${factorNumber(x,'ko')}배에서 좌굴합니다.`};
}
/** The rows of the table: [{n, factor, stress_pa, residual}]. */
export function bucklingRows(record){
 return (record?.values?.factors??[]).map((f,i)=>({n:i+1,factor:f.load_factor,stress_pa:f.stress_at_factor_pa,residual:f.relative_residual}));
}
const mm=(v,lang)=>`(${v.map(x=>sig(x,lang,4)).join(', ')}) mm`;
/**
 * Where the largest stress of each solved body stands (section 17.6), [{body, at_mm, held_by}]: the prestress's
 * `max_von_mises_nodal_at_mm`, and the supports of `held_edge_maxima` where that note names the body.
 */
export function stressPlaces(record){
 const p=record?.values?.prestress?.bodies??{},held=record?.held_edge_maxima?.bodies??{};
 return Object.keys(record?.values?.bodies??{}).filter(b=>triple(p[b]?.max_von_mises_nodal_at_mm))
  .map(b=>({body:b,at_mm:p[b].max_von_mises_nodal_at_mm,held_by:Array.isArray(held[b]?.conditions)?held[b].conditions:null}));
}
/** Factors within a relative 10⁻⁴ of the next (a symmetric part's two directions), as lists of their numbers. */
export function equalFactors(record,rel=1e-4){
 const f=(record?.values?.factors??[]).map(x=>x.load_factor),out=[];let g=[];
 f.forEach((x,i)=>{if(i&&Math.abs(x-f[i-1])<=rel*Math.abs(x)){if(!g.length)g=[i];g.push(i+1);}else{if(g.length)out.push(g);g=[];}});
 if(g.length)out.push(g);
 return out;
}
/**
 * The words under the table, [{key, en, ko, warn?}]: what a factor is; W-BUCKLING-BELOW-LOAD and W-BUCKLING-ABOVE-YIELD
 * in the page's words; where the stress beside the factors stands and how far it can be trusted; equal factors; the
 * straight edges of section 17.4; the structural record's warnings as the engine words them; conditions that took no part.
 * `name(body)` gives a body's name as the page shows it.
 */
export function bucklingResultNotes(record,name=b=>String(b),{curved=null}={}){
 const v=record?.values??{},out=[],w=v.warnings??[];
 // one note of what a factor is (it used to stand beside a second, nearly the same)
 out.push({key:'factor',en:'A load factor multiplies every load of the study together, its weight included: the part buckles when all of them reach that many times their values. The lowest is the one that matters: the others are other shapes at higher loads.',
  ko:'하중 배수는 스터디의 모든 하중에 무게까지 함께 곱해집니다. 모든 하중이 그 배수만큼 커졌을 때 부품이 좌굴합니다. 가장 낮은 것이 중요하며, 나머지는 더 높은 하중에서의 다른 모양입니다.'});
 const below=w.find(x=>x.code===BELOW_LOAD);
 if(below){const f=below.params.factor;
  out.push({key:'below_load',warn:true,en:`The part buckles under less than the loads given: the first factor is ${factorNumber(f)}, so it buckles when the loads reach ${factorNumber(f)} times their values. The answer is still the answer: reduce the loads or stiffen the part.`,
   ko:`부품은 주어진 하중보다 작은 하중에서 좌굴합니다. 첫 배수가 ${factorNumber(f,'ko')}이므로 하중이 그 값의 ${factorNumber(f,'ko')}배에 이르면 좌굴합니다. 결과는 그대로 유효합니다. 하중을 줄이거나 부품을 더 단단하게 하세요.`});}
 const above=w.find(x=>x.code===ABOVE_YIELD);
 for(const e of above?.params?.bodies??[]){
  const held=e.held_by?.length?{en:` That place is at the edge of the face that ${e.held_by.join(', ')} ${e.held_by.length===1?'holds':'hold'}, where the stress may have no final value: look at the stress a little away from it.`,
   ko:` 그곳은 ${e.held_by.join(', ')}이(가) 붙잡는 면의 가장자리이며, 그곳의 응력은 최종값이 없을 수 있습니다. 조금 떨어진 곳의 응력을 보세요.`}:{en:'',ko:''};
  const [se,ye]=stressAgainstYield(e.stress_pa,e.yield_strength_pa,'en'),[sk,yk]=stressAgainstYield(e.stress_pa,e.yield_strength_pa,'ko');
  out.push({key:'above_yield',warn:true,body:e.body,en:`At the first buckling load ${name(e.body)} is stressed above its material's yield strength: its largest stress, which may sit at a sharp corner or a clamped edge, is ${se} against ${ye}, near ${mm(e.at_mm,'en')}. ${e.held_by?.length?'It may yield before it buckles':'It yields before it buckles'}, and the buckling factor is not its strength.${held.en}`,
   ko:`첫 좌굴 하중에서 ${name(e.body)}의 응력이 재료의 항복 강도를 넘습니다. 날카로운 모서리나 고정된 가장자리에 있을 수 있는 가장 큰 응력이 ${sk}로 ${yk}보다 크며, ${mm(e.at_mm,'ko')} 근처입니다. ${e.held_by?.length?'좌굴하기 전에 항복할 수 있으므로':'좌굴하기 전에 항복하므로'} 좌굴 배수는 부품의 강도가 아닙니다.${held.ko}`});
 }
 // section 17.6: the stress beside each factor is the largest of the part, and can depend much on the mesh where it stands
 const places=stressPlaces(record),judged=new Set((above?.params?.bodies??[]).map(e=>e.body));
 const shown=places.filter(p=>!judged.has(p.body));
 if(shown.length){
  const en=shown.map(p=>`${name(p.body)}: near ${mm(p.at_mm,'en')}${p.held_by?`, at the edge of the face that ${p.held_by.join(', ')} ${p.held_by.length===1?'holds':'hold'}`:''}`).join('; ');
  const ko=shown.map(p=>`${name(p.body)}: ${mm(p.at_mm,'ko')} 근처${p.held_by?`, ${p.held_by.join(', ')}이(가) 붙잡는 면의 가장자리`:''}`).join('; ');
  const edge=shown.some(p=>p.held_by);
  out.push({key:'stress_place',en:`The stress beside each factor is the largest in the part at that load (${en}). ${edge?'At a held edge it may have no final value and can change much with the mesh size while the factor hardly moves, so read it as a hint, not as the part\'s strength.':'It can change with the mesh size more than the factor does, so read it as a hint, not as the part\'s strength.'}`,
   ko:`각 배수 옆의 응력은 그 하중에서 부품의 가장 큰 응력입니다(${ko}). ${edge?'붙잡힌 가장자리에서는 최종값이 없을 수 있어, 배수가 거의 변하지 않아도 메시 크기에 따라 크게 달라지므로 부품의 강도가 아니라 참고로 읽으세요.':'배수보다 메시 크기에 따라 더 달라질 수 있으므로 부품의 강도가 아니라 참고로 읽으세요.'}`});
 }
 for(const g of equalFactors(record))out.push({key:'equal',factors:g,en:`Factors ${g.join(' and ')} are nearly equal: the part can buckle in either direction at the same load (a symmetric part), and any mix of their shapes is as good.`,
  ko:`배수 ${g.join(', ')}은(는) 거의 같습니다. 부품이 같은 하중에서 어느 쪽으로든 좌굴할 수 있으며(대칭인 부품), 그 모양을 어떻게 섞어도 똑같이 맞습니다.`});
 // shown unless the page knows the solved bodies have no curved face (curved false: the current shape's faces are all planes)
 if(curved!==false)out.push({key:'straight',en:'The edges stay straight: a round face is the mesh\'s polygon, so a round part\'s factor comes out a little low (0.8 % on a thin tube at the usual sizes).',
  ko:'모서리는 곧습니다. 둥근 면은 메시의 다각형이므로 둥근 부품의 배수가 조금 낮게 나옵니다(보통 크기에서 얇은 관은 0.8 %).'});
 for(const x of w)if(x.code!==BELOW_LOAD&&x.code!==ABOVE_YIELD)out.push({key:`warning:${x.code}`,warn:true,en:`The solver warns (${x.code}): ${x.message}`,ko:`풀이기 경고(${x.code}): ${x.message}`});
 if(v.unused_conditions?.length)out.push({key:'unused',en:`Took no part: ${v.unused_conditions.join(', ')} (on bodies the study leaves out).`,ko:`쓰이지 않음: ${v.unused_conditions.join(', ')}(스터디가 빼낸 바디에 있음).`});
 return out;
}
/** The table as CSV: factor number, load factor, stress at that load in Pa, residual. */
export function bucklingCsv(record){
 const lines=['factor,load_factor,stress_at_factor_pa,relative_residual'];
 for(const r of bucklingRows(record))lines.push([r.n,r.factor,r.stress_pa,r.residual].join(','));
 return lines.join('\r\n')+'\r\n';
}
