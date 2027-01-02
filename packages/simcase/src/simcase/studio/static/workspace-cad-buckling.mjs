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
const LOADS=Object.freeze(['pressure','force']);
const isTable=v=>v!==null&&typeof v==='object';
const joinIds=xs=>xs.join(', ');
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
 if(!conds.some(c=>LOADS.includes(c.kind))&&!accelerated(study))
  out.push({key:'no_load',warn:true,en:'Nothing loads the bodies this study solves: it has no pressure or force on them and no acceleration. Buckling is found as a factor on the loads, so the run is refused without one. Add the load the part carries.',
   ko:'이 스터디가 푸는 바디에 하중이 없습니다. 압력이나 힘도, 가속도도 없습니다. 좌굴은 하중에 곱하는 배수로 찾으므로, 하중이 없으면 실행이 거부됩니다. 부품이 받는 하중을 더하세요.'});
 const sym=conds.filter(c=>c.kind==='symmetry').map(c=>c.id);
 if(sym.length)out.push({key:'symmetry',conditions:sym,en:`A symmetry plane (${joinIds(sym)}) leaves only the buckling shapes that are symmetric about it: the whole part may buckle in another shape at a lower factor, which is then not found.`,
  ko:`대칭면(${joinIds(sym)})은 그 면에 대칭인 좌굴 모양만 남깁니다. 부품 전체는 다른 모양으로 더 낮은 배수에서 좌굴할 수 있으며, 그 배수는 찾지 못합니다.`});
 const sep=separated.filter(([a,b])=>on.has(a)||on.has(b));
 if(sep.length){const pairs=sep.map(p=>p.join(' · ')).join(', ');
  out.push({key:'separated',pairs:sep,en:`A separated pair transfers nothing (${pairs}), neither under the loads nor as the part buckles, and each side needs its own support.`,
   ko:`분리된 쌍은 아무것도 전하지 않습니다(${pairs}). 하중을 받을 때도, 부품이 좌굴할 때도 마찬가지이며, 각 쪽에 지지가 따로 있어야 합니다.`});}
 return out;
}
