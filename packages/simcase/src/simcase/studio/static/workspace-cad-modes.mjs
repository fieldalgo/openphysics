// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The natural frequencies of a CAD part or assembly (cad_document_v17.md): the `modes` study's words and its notes
// before a run (sections 2 and 3), the reader of its record `cad-modes-v1` (section 4), the table of the modes, the
// shape of a chosen mode drawn on the part, still or moving, and the table's CSV and a mode's VTU and XDMF (section 7).
// A mode has no size of its own: the record scales each shape so that its largest displacement is 1, and Studio draws
// and colours that relative shape only.

import {CAD_STRUCTURAL_KINDS} from './workspace-cad-schema.mjs';
import {liveBodies} from './workspace-cad-physics.mjs';

export const MODES_KIND='modes';
/** The document version that takes the kind (section 1). */
export const MODES_SINCE=17;
export const MODES_RESULT='cad-modes-v1';
/** The number of modes a study finds: a whole number from 1 to 40 (section 2). */
export const MODES_COUNT=Object.freeze({min:1,max:40});
// the count a new study starts with (the contract's example)
export const NEW_MODES=Object.freeze({count:6});
export const isModesRecord=r=>r?.result===MODES_RESULT;

/** A modes study's one line, {en, ko}: "Frequencies · Natural frequencies · 6 lowest modes". */
export function modesText(s){
 const n=s.count,one=n===1;
 return {en:`${s.name} · Natural frequencies · ${one?'the lowest mode':`${n} lowest modes`}${s.element_order===2?' · second order':''}`,
  ko:`${s.name} · 고유 진동수 · ${one?'가장 낮은 모드':`가장 낮은 모드 ${n}개`}${s.element_order===2?' · 2차':''}`};
}

/** Studio's check of a modes study's count before an edit (section 2), as the reader words it, or null. */
export function modesCountProblem(study,index){
 const at=`/studies/${index}/count`;
 if(!Number.isInteger(study.count))return {code:'CAD_SCHEMA',path:at,params:{}};
 if(study.count<MODES_COUNT.min||study.count>MODES_COUNT.max)return {code:'CAD_RANGE',path:at,params:{}};
 return null;
}

const faceBody=f=>typeof f==='string'?f.split('/')[0]:null;
const SUPPORTS=Object.freeze(['fixed','symmetry','displacement']);
const LOADS=Object.freeze(['pressure','force']);
// the properties every solved body needs, in the order the run checks them (section 3)
const NEEDED=Object.freeze([['young_modulus',"Young's modulus",'영률'],['poisson_ratio',"Poisson's ratio",'푸아송 비'],['density','density','밀도']]);
const isTable=v=>v!==null&&typeof v==='object';
const joinIds=xs=>xs.join(', ');

/**
 * The bodies a modes study solves (version 16 section 18.1: every body when it lists none), in the model's order.
 * A model whose bodies cannot be listed gives the study's own list, or none.
 */
export function modesBodies(doc,study){
 let live=[];try{live=liveBodies(doc);}catch{live=Array.isArray(study?.bodies)?[...study.bodies]:[];}
 return Array.isArray(study?.bodies)?live.filter(b=>study.bodies.includes(b)):live;
}

/** By material, the properties the modes studies need and the first study (its name) that needs each, as a Map of Maps:
 * Young's modulus, Poisson's ratio and density of every material of a body a modes study solves (version 17 section 3). */
export function modesMaterialNeeds(doc){
 const out=new Map(),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 for(const s of doc?.studies??[]){
  if(s.kind!==MODES_KIND)continue;
  for(const body of modesBodies(doc,s)){const m=entry.get(body);if(!m)continue;
   if(!out.has(m))out.set(m,new Map());
   for(const key of ['young_modulus','poisson_ratio','density'])if(!out.get(m).has(key))out.get(m).set(key,s.name);}
 }
 return out;
}
/**
 * The groups of solved bodies that move together (bonded touching pairs, section 3), each a list of bodies in the
 * model's order. `bonded`: the touching pairs left bonded, [[a, b]].
 */
export function bondedGroups(bodies,bonded=[]){
 const parent=new Map(bodies.map(b=>[b,b]));
 const find=b=>{let r=b;while(parent.get(r)!==r)r=parent.get(r);return r;};
 for(const [a,b] of bonded)if(parent.has(a)&&parent.has(b))parent.set(find(a),find(b));
 const groups=new Map();
 for(const b of bodies){const r=find(b);if(!groups.has(r))groups.set(r,[]);groups.get(r).push(b);}
 return [...groups.values()];
}

/**
 * The notes of a modes study before a run (section 3), [{key, en, ko, warn?, bodies?}], in this order:
 * `properties` (warn): the solved bodies whose material lacks Young's modulus, Poisson's ratio or density, which the
 *   run refuses, each {body, material, name, property} (the first missing property, the field Studio opens);
 * `table` (warn): a Young's modulus given as a temperature table, which this study refuses;
 * `support` (warn): each group of bonded solved bodies with no support on any of its faces: the run is refused;
 * `loads`: the pressure and force conditions on a solved body take no part;
 * `symmetry`: a symmetry plane leaves only the modes symmetric about it;
 * `separated`: a separated contact transfers nothing, and each side needs its own support.
 * `separated` and `bonded` are the touching pairs of the model by state, [[a, b]] (an unknown pair is in neither).
 */
export function modesNotes(doc,study,{separated=[],bonded=[]}={}){
 if(study?.kind!==MODES_KIND)return [];
 const out=[],solved=modesBodies(doc,study),on=new Set(solved);
 const mats=new Map((doc?.materials??[]).map(m=>[m.id,m])),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 const missing=[],tabled=[];
 for(const body of solved){
  const id=entry.get(body)??null,m=mats.get(id),name=m?.name??null;
  const lacks=NEEDED.filter(([k])=>!m||m[k]===undefined||m[k]===null);
  if(lacks.length)missing.push({body,material:id,name,property:lacks[0][0],lacks:lacks.map(([k])=>k)});
  else if(isTable(m.young_modulus))tabled.push({body,material:id,name,property:'young_modulus'});
 }
 if(missing.length){
  const what=b=>{const w=NEEDED.filter(([k])=>b.lacks.includes(k));return [w.map(x=>x[1]).join(', '),w.map(x=>x[2]).join(', ')];};
  const en=missing.map(b=>`${b.name?`${b.body} (${b.name})`:b.body}: ${what(b)[0]}`).join('; ');
  const ko=missing.map(b=>`${b.name?`${b.body} (${b.name})`:b.body}: ${what(b)[1]}`).join('; ');
  out.push({key:'properties',warn:true,bodies:missing.map(({lacks,...b})=>b),
   en:`Natural frequencies need Young's modulus, Poisson's ratio and density for every body the study solves, and the run is refused without them. Missing: ${en}.`,
   ko:`고유 진동수에는 스터디가 푸는 모든 바디의 영률, 푸아송 비, 밀도가 필요하며, 없으면 실행이 거부됩니다. 없는 것: ${ko}.`});
 }
 if(tabled.length){const list=joinIds(tabled.map(b=>b.name?`${b.body} (${b.name})`:b.body));
  out.push({key:'table',warn:true,bodies:tabled,en:`The Young's modulus of ${list} is a temperature table: natural frequencies take no temperature, and the run is refused. Give it one value.`,
   ko:`${list}의 영률은 온도 표입니다. 고유 진동수는 온도를 쓰지 않으므로 실행이 거부됩니다. 값 하나를 주세요.`});}
 const conds=(doc?.conditions??[]).filter(c=>Array.isArray(c.faces)&&c.faces.some(f=>on.has(faceBody(f))));
 const held=new Set(conds.filter(c=>SUPPORTS.includes(c.kind)).flatMap(c=>c.faces.map(faceBody)).filter(b=>on.has(b)));
 const free=bondedGroups(solved,bonded).filter(g=>!g.some(b=>held.has(b)));
 if(free.length){const list=free.map(g=>g.length>1?`${joinIds(g)} (bonded together)`:g[0]).join('; '),lk=free.map(g=>g.length>1?`${joinIds(g)}(서로 접합)`:g[0]).join('; ');
  out.push({key:'support',warn:true,groups:free,en:`Every body needs a support (fixed, symmetry or displacement), alone or through bodies bonded to it: ${list} ${free.length===1&&free[0].length===1?'has':'have'} none, so the run is refused. A free body's frequencies are not in this version.`,
   ko:`모든 바디는 직접 또는 접합된 바디를 거쳐 지지(고정, 대칭, 변위)를 가져야 합니다. ${lk}에는 지지가 없어 실행이 거부됩니다. 자유 물체의 진동수는 이 버전에 없습니다.`});}
 const loads=conds.filter(c=>LOADS.includes(c.kind)).map(c=>c.id);
 if(loads.length)out.push({key:'loads',conditions:loads,en:`Pressure and force conditions take no part in natural frequencies: ${joinIds(loads)}. A load would change the frequencies only through the stress it makes, which this study does not model. They stay in the model for other studies.`,
  ko:`압력과 힘 조건은 고유 진동수에 쓰이지 않습니다: ${joinIds(loads)}. 하중은 그것이 만드는 응력을 통해서만 진동수를 바꾸는데, 이 스터디는 그것을 다루지 않습니다. 다른 스터디를 위해 모델에 남습니다.`});
 const sym=conds.filter(c=>c.kind==='symmetry').map(c=>c.id);
 if(sym.length)out.push({key:'symmetry',conditions:sym,en:`A symmetry plane (${joinIds(sym)}) leaves only the modes that are symmetric about it: the whole part's other modes are missing from the list, so its lowest frequencies may not be among those found.`,
  ko:`대칭면(${joinIds(sym)})은 그 면에 대칭인 모드만 남깁니다. 부품 전체의 다른 모드는 목록에 없으므로, 가장 낮은 진동수가 찾은 것 가운데 없을 수 있습니다.`});
 const sep=separated.filter(([a,b])=>on.has(a)||on.has(b));
 if(sep.length){const pairs=sep.map(p=>p.join(' · ')).join(', ');
  out.push({key:'separated',pairs:sep,en:`A separated contact transfers nothing (${pairs}): its two sides vibrate freely, also through each other, and each side needs its own support.`,
   ko:`분리된 접촉은 아무것도 전하지 않습니다(${pairs}). 두 쪽이 서로를 지나서까지 자유롭게 진동하며, 각 쪽에 지지가 따로 있어야 합니다.`});}
 return out;
}
// the structural condition kinds the notes read, for a reader that adds kinds later
export const MODES_CONDITION_KINDS=Object.freeze([...SUPPORTS,...LOADS].filter(k=>CAD_STRUCTURAL_KINDS.includes(k)));

// ---- the record (section 4) --------------------------------------------------------------------------------------

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const finite=Number.isFinite;
function bytesOf(text){try{return typeof text==='string'?atob(text).length:-1;}catch{return -1;}}
/** The little-endian numbers of a packed array: 'f8', 'f4' or 'u4'. */
export function unpack(text,type){
 const bin=atob(text),bytes=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);
 const size=type==='f8'?8:4,n=bytes.length/size,view=new DataView(bytes.buffer),out=type==='f8'?new Float64Array(n):type==='f4'?new Float32Array(n):new Uint32Array(n);
 for(let i=0;i<n;i++)out[i]=type==='f8'?view.getFloat64(i*8,true):type==='f4'?view.getFloat32(i*4,true):view.getUint32(i*4,true);
 return out;
}
/** A packed little-endian array of float32 numbers, base64. */
export function packF4(values){
 const view=new DataView(new ArrayBuffer(values.length*4));values.forEach((v,i)=>view.setFloat32(i*4,v,true));
 const bytes=new Uint8Array(view.buffer);let s='';for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}
const SURFACE_BASE=['origin_m','unit','faces','regions','counts','positions','indices','triangle_faces'];

/**
 * Whether a record reads as a modes run (section 4): `cad-modes-v1` of a version 17 document whose study is a modes
 * study; `values.modes` with `count` entries by rising, finite and positive frequency, each with its residual, rounding
 * and an effective mass along x, y and z between 0 and the mass; `values.mass_kg` positive; and, where the record keeps
 * its maps, `count` shapes on the field's nodes (every node of the ten-node mesh at order 2) and on the surface's
 * vertices. The server checks the residuals and the masses' sums before it writes a record; Studio reads, it does not
 * judge the solve again.
 */
export function isCadModesRecord(r){
 if(!isObject(r)||r.result!==MODES_RESULT||typeof r.run!=='string'||!r.run)return false;
 const d=r.document,study=(d?.studies??[]).find(x=>x?.id===r.study);
 if(!isObject(d)||d.version!==MODES_SINCE||study?.kind!==MODES_KIND||!Number.isInteger(study.count))return false;
 const v=r.values,modes=v?.modes;
 if(!isObject(v)||!Array.isArray(modes)||modes.length!==study.count||!(finite(v.mass_kg)&&v.mass_kg>0))return false;
 let last=0;
 for(const m of modes){
  if(!isObject(m)||!(finite(m.frequency_hz)&&m.frequency_hz>0&&m.frequency_hz>=last))return false;
  if(!finite(m.relative_residual)||!finite(m.relative_rounding)||!Array.isArray(m.effective_mass_kg)||m.effective_mass_kg.length!==3)return false;
  if(!m.effective_mass_kg.every(x=>finite(x)&&x>=-1e-12*v.mass_kg&&x<=v.mass_kg*(1+1e-9)))return false;
  last=m.frequency_hz;
 }
 if(Object.hasOwn(v,'bodies')&&!isObject(v.bodies))return false;
 for(const k of ['unused_loads','unused_conditions'])if(Object.hasOwn(v,k)&&!(Array.isArray(v[k])&&v[k].every(x=>typeof x==='string')))return false;
 if(Object.hasOwn(v,'warnings')&&!(Array.isArray(v.warnings)&&v.warnings.every(w=>isObject(w)&&typeof w.code==='string'&&typeof w.message==='string')))return false;
 if(r.maps==='not kept')return true;
 const f=r.field,s=r.surface;
 if(!isObject(f)&&!isObject(s))return true;
 const nodes=bytesOf(f?.nodes_m)/24,edges=f?.quadratic_edges?bytesOf(f.quadratic_edges)/8:0,all=nodes+edges;
 if(!Number.isSafeInteger(nodes)||nodes<=0||!Array.isArray(f.mode_shapes)||f.mode_shapes.length!==study.count||!f.mode_shapes.every(x=>bytesOf(x)===all*24))return false;
 const n=s?.counts?.vertices;
 if(!SURFACE_BASE.every(k=>Object.hasOwn(s??{},k))||!Number.isSafeInteger(n)||n<=0||bytesOf(s.positions)!==n*12)return false;
 return Array.isArray(s.mode_shapes)&&s.mode_shapes.length===study.count&&s.mode_shapes.every(x=>bytesOf(x)===n*12);
}

// ---- the table -----------------------------------------------------------------------------------------------------

const sig=(x,p=5)=>Number(x.toPrecision(p));
const en=x=>sig(x).toLocaleString('en-US',{maximumSignificantDigits:5}),ko=x=>sig(x).toLocaleString('ko-KR',{maximumSignificantDigits:5});
/** A frequency as the table writes it, with five significant digits: "123.46 Hz", "1.2346 kHz" stays in Hz. */
export const frequencyText=(hz,lang='en')=>`${(lang==='ko'?ko:en)(hz)} Hz`;
/** A mass in kg with four significant digits, and its share of the mass in per cent: "0.1234 kg (61.2 %)". */
export function massText(kg,total,lang='en'){
 const share=total>0?100*kg/total:0,f=lang==='ko'?'ko-KR':'en-US';
 return `${sig(kg,4).toLocaleString(f,{maximumSignificantDigits:4})} kg (${share.toLocaleString(f,{minimumFractionDigits:1,maximumFractionDigits:1})} %)`;
}

/** A share of the mass in per cent, one decimal: "61.3 %". */
export function shareText(kg,total,lang='en'){
 const share=total>0?100*kg/total:0,f=lang==='ko'?'ko-KR':'en-US';
 return `${share.toLocaleString(f,{minimumFractionDigits:1,maximumFractionDigits:1})} %`;
}
/**
 * The table of a modes record, {rows, sums, mass}: each row {mode (from 1), frequency_hz, effective_mass_kg [x, y, z],
 * share [x, y, z] (fractions of the mass), relative_residual, relative_rounding}; `sums` the effective masses of the
 * modes found along each axis and their shares, which tell how much of the mass these modes move.
 */
export function modesTable(record){
 const v=record?.values,mass=v?.mass_kg??0;
 const rows=(v?.modes??[]).map((m,i)=>({mode:i+1,frequency_hz:m.frequency_hz,effective_mass_kg:[...m.effective_mass_kg],
  share:m.effective_mass_kg.map(x=>mass>0?x/mass:0),relative_residual:m.relative_residual,relative_rounding:m.relative_rounding}));
 const sums=[0,1,2].map(a=>rows.reduce((t,r)=>t+r.effective_mass_kg[a],0));
 return {rows,sums,shares:sums.map(x=>mass>0?x/mass:0),mass};
}

/** The groups of modes whose frequencies lie within `within` (relative) of each other: [[1, 2], [4, 5]], from 1. */
export function closeModes(record,within=1e-3){
 const f=(record?.values?.modes??[]).map(m=>m.frequency_hz),out=[];
 for(let i=1;i<f.length;i++){
  if(Math.abs(f[i]-f[i-1])<=within*Math.max(f[i],f[i-1])){
   const last=out.at(-1);if(last&&last.at(-1)===i)last.push(i+1);else out.push([i,i+1]);
  }
 }
 return out;
}

/** The table as CSV (section 7): one row per mode; the effective masses in kg and as shares of the mass. */
export function modesCsv(record){
 const t=modesTable(record),q=x=>String(x);
 const head=['mode','frequency_hz','effective_mass_x_kg','effective_mass_y_kg','effective_mass_z_kg','share_x','share_y','share_z','relative_residual','relative_rounding'];
 const lines=[head.join(',')];
 for(const r of t.rows)lines.push([r.mode,r.frequency_hz,...r.effective_mass_kg,...r.share,r.relative_residual,r.relative_rounding].map(q).join(','));
 lines.push(['sum','',...t.sums,...t.shares,'',''].map(q).join(','));
 lines.push(['mass_kg',t.mass,'','','','','','','',''].map(q).join(','));
 return lines.join('\r\n')+'\r\n';
}

/** The words under the table, [{key, en, ko, warn?}]: the record's engine warnings, the loads that took no part, the
 * bodies a study that lists them solved, modes of nearly the same frequency, and what the shares mean. */
export function modesResultNotes(record){
 const v=record?.values??{},out=[],study=(record?.document?.studies??[]).find(x=>x.id===record?.study);
 for(const w of v.warnings??[])out.push({key:`warning:${w.code}`,warn:true,en:`The solver warns (${w.code}): ${w.message}`,ko:`풀이기 경고(${w.code}): ${w.message}`});
 if(study?.element_order!==2)out.push({key:'first_order',warn:true,en:'Solved at first order: first-order elements are much too stiff in bending, so the frequencies of bending modes are too high. Solve at second order to check them.',
  ko:'1차로 풀었습니다. 1차 요소는 굽힘에서 크게 뻣뻣하므로 굽힘 모드의 진동수가 높게 나옵니다. 2차로 풀어 확인하세요.'});
 if(v.unused_loads?.length)out.push({key:'unused_loads',en:`Took no part: ${v.unused_loads.join(', ')}. Pressure and force do not change natural frequencies in this study.`,
  ko:`쓰이지 않음: ${v.unused_loads.join(', ')}. 이 스터디에서 압력과 힘은 고유 진동수를 바꾸지 않습니다.`});
 if(Array.isArray(study?.bodies)){const list=study.bodies.join(', '),unused=v.unused_conditions??[];
  out.push({key:'bodies',en:`Solved on the bodies the study lists: ${list}.${unused.length?` Conditions on bodies it leaves out took no part: ${unused.join(', ')}.`:''}`,
   ko:`스터디가 나열한 바디에서 풀었습니다: ${list}.${unused.length?` 빼낸 바디에 있는 조건은 쓰이지 않았습니다: ${unused.join(', ')}.`:''}`});}
 for(const g of closeModes(record)){const list=g.join(', ');
  out.push({key:'close',modes:g,en:`Modes ${list} have nearly the same frequency (within 0.1 %): any mix of their shapes is as good, so each shape drawn is one choice of many.`,
   ko:`모드 ${list}은(는) 진동수가 거의 같습니다(0.1 % 이내). 그 모양을 어떻게 섞어도 똑같이 맞으므로, 그린 모양은 여러 선택 가운데 하나입니다.`});}
 out.push({key:'shares',en:'The effective mass along an axis is the mass that takes part in a mode when the supports shake along that axis; the sums say how much of the mass the modes found move.',
  ko:'한 축의 유효 질량은 지지가 그 축으로 흔들릴 때 모드에 참여하는 질량입니다. 합은 찾은 모드가 질량의 얼마를 움직이는지 보여 줍니다.'});
 return out;
}

// ---- the shape of a mode on the part (section 7) --------------------------------------------------------------------

/** The share of the model's diagonal the largest displacement of a mode is drawn as, by default. */
export const SHAPE_FRACTION=0.1;
/** What the drawing means: a mode has no size of its own. {en, ko} for a size drawn as `percent` % of the model. */
export function shapeSizeText(percent){
 const p=Number(percent).toLocaleString('en-US',{maximumFractionDigits:2}),pk=Number(percent).toLocaleString('ko-KR',{maximumFractionDigits:2});
 return {en:`The size of the motion is not a result: a mode has a shape and a frequency but no size of its own. The shape is drawn with its largest displacement at ${p} % of the model; the colours are the displacement relative to that largest one, from 0 to 1.`,
  ko:`움직임의 크기는 결과가 아닙니다. 모드에는 모양과 진동수가 있을 뿐 크기가 없습니다. 가장 큰 변위를 모델의 ${pk} %로 그렸으며, 색은 그 가장 큰 변위에 대한 상대 변위(0~1)입니다.`};
}

/**
 * The surface the viewer loads for mode `index` (from 0): positions moved by `phase` × (fraction × the model's
 * diagonal) × the shape, the undeformed ones as rest_positions, and the shape's relative size at each vertex, 0 to 1, as
 * the coloured value. Null for a record without the surface's shapes.
 */
export function modeSurface(record,index,{fraction=SHAPE_FRACTION,phase=1}={}){
 const s=record?.surface,shape=s?.mode_shapes?.[index];if(typeof shape!=='string')return null;
 const rest=unpack(s.positions,'f4'),u=unpack(shape,'f4'),n=rest.length/3;
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<rest.length;i+=3)for(let a=0;a<3;a++){if(rest[i+a]<lo[a])lo[a]=rest[i+a];if(rest[i+a]>hi[a])hi[a]=rest[i+a];}
 const diagonal=Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]),k=fraction*diagonal*phase;
 const positions=new Float32Array(rest.length),size=new Float32Array(n);
 for(let i=0;i<n;i++){
  size[i]=Math.min(1,Math.hypot(u[3*i],u[3*i+1],u[3*i+2]));
  for(let a=0;a<3;a++)positions[3*i+a]=rest[3*i+a]+k*u[3*i+a];
 }
 const out={...s,positions:packF4(positions),rest_positions:s.positions,temperature:packF4(size),
  temperature_min:{value:0,unit:''},temperature_max:{value:1,unit:''},field:`mode_${index+1}`};
 delete out.mode_shapes;
 return {surface:out,rest,shape:u,scale:fraction*diagonal};
}
/** The positions of a mode at a phase, into `out` (the rest positions plus phase × scale × shape). */
export function modePositions(rest,shape,scale,phase,out=new Float32Array(rest.length)){
 const k=scale*phase;for(let i=0;i<rest.length;i++)out[i]=rest[i]+k*shape[i];return out;
}

// the motion: one cycle in this many milliseconds, a sine between −1 and 1 (a rate to read the shape by, not the mode's)
export const CYCLE_MS=1600;
/** The phase of the drawn motion at a time in milliseconds: sin(2π t / CYCLE_MS). */
export const motionPhase=t=>Math.sin(2*Math.PI*t/CYCLE_MS);
/** Whether the page asks for reduced motion (prefers-reduced-motion: reduce). */
export const reducedMotion=(win=globalThis)=>!!win?.matchMedia?.('(prefers-reduced-motion: reduce)')?.matches;

// ---- a mode's VTU and XDMF (section 7) ----------------------------------------------------------------------------

// VTK's quadratic tetrahedron takes the edges in this order after the four vertices
const TET10_EDGES=[[0,1],[1,2],[0,2],[0,3],[1,3],[2,3]];
/**
 * The mesh of a record's field with mode `index`'s shape, {points (m, xyz per node), cells (node lists), type ('tet4'
 * or 'tet10'), regions, shape (xyz per node), size (relative, per node)}; at order 2 the ten-node tetrahedra of the
 * field's quadratic edges, their edge nodes after the vertices (galerkin's order: N + k for edge k). Null without the
 * field's shapes.
 */
export function modeMesh(record,index){
 const f=record?.field,shape=f?.mode_shapes?.[index];if(typeof shape!=='string'||typeof f?.nodes_m!=='string')return null;
 const xyz=unpack(f.nodes_m,'f8'),tets=unpack(f.tetrahedra,'u4'),regions=f.regions?unpack(f.regions,'u4'):new Uint32Array(tets.length/4);
 const u=unpack(shape,'f8'),nodes=xyz.length/3,total=u.length/3;
 let points=xyz,cells=[],type='tet4';
 if(f.quadratic_edges&&total>nodes){
  const pairs=unpack(f.quadratic_edges,'u4'),edges=pairs.length/2,at=new Map(),mid=new Float64Array(3*edges);
  for(let k=0;k<edges;k++){const a=pairs[2*k],b=pairs[2*k+1];at.set(Math.min(a,b)*nodes+Math.max(a,b),nodes+k);
   for(let c=0;c<3;c++)mid[3*k+c]=f.edge_nodes_m?NaN:(xyz[3*a+c]+xyz[3*b+c])/2;}
  if(f.edge_nodes_m){const e=unpack(f.edge_nodes_m,'f8');mid.set(e);}
  points=new Float64Array(3*total);points.set(xyz);points.set(mid,3*nodes);type='tet10';
  for(let t=0;t<tets.length/4;t++){const v=[0,1,2,3].map(j=>tets[4*t+j]);
   cells.push([...v,...TET10_EDGES.map(([i,j])=>at.get(Math.min(v[i],v[j])*nodes+Math.max(v[i],v[j])))]);}
 }else for(let t=0;t<tets.length/4;t++)cells.push([0,1,2,3].map(j=>tets[4*t+j]));
 const size=new Float64Array(total);for(let i=0;i<total;i++)size[i]=Math.hypot(u[3*i],u[3*i+1],u[3*i+2]);
 return {points,cells,type,regions:[...regions],regionNames:Array.isArray(f.region_names)?[...f.region_names]:[],shape:u,size};
}
const num=x=>Number.isInteger(x)?String(x):String(x);
const rowsOf=(a,width)=>{const out=[];for(let i=0;i<a.length;i+=width)out.push(Array.from(a.subarray?a.subarray(i,i+width):a.slice(i,i+width),num).join(' '));return out.join('\n');};

/** Mode `index` as a VTK XML unstructured grid (ASCII): the field's mesh in metres, the shape and its relative size per
 * node, the body per cell. Null without the field's shapes. */
export function modeVtu(record,index){
 const m=modeMesh(record,index);if(!m)return null;
 const f=record.values.modes[index].frequency_hz,width=m.type==='tet10'?10:4,vtkType=m.type==='tet10'?24:10;
 const conn=m.cells.map(c=>c.join(' ')).join('\n'),offsets=m.cells.map((_,i)=>(i+1)*width).join(' '),types=m.cells.map(()=>vtkType).join(' ');
 return `<?xml version="1.0"?>
<!-- mode ${index+1} of run ${record.run}: ${f} Hz; the shape is scaled so that its largest displacement is 1: it has no size of its own -->
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">
<UnstructuredGrid>
<FieldData><DataArray type="Float64" Name="frequency_hz" NumberOfTuples="1" format="ascii">${f}</DataArray></FieldData>
<Piece NumberOfPoints="${m.points.length/3}" NumberOfCells="${m.cells.length}">
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">
${rowsOf(m.points,3)}
</DataArray></Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">
${conn}
</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">${offsets}</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">${types}</DataArray>
</Cells>
<PointData Vectors="mode_shape" Scalars="relative_displacement">
<DataArray type="Float64" Name="mode_shape" NumberOfComponents="3" format="ascii">
${rowsOf(m.shape,3)}
</DataArray>
<DataArray type="Float64" Name="relative_displacement" format="ascii">
${rowsOf(m.size,1)}
</DataArray>
</PointData>
<CellData Scalars="body"><DataArray type="Int32" Name="body" format="ascii">${m.regions.join(' ')}</DataArray></CellData>
</Piece>
</UnstructuredGrid>
</VTKFile>
`;
}

/** Mode `index` as XDMF 3 with its data inline (XML), the same mesh and arrays as the VTU. Null without the shapes. */
export function modeXdmf(record,index){
 const m=modeMesh(record,index);if(!m)return null;
 const f=record.values.modes[index].frequency_hz,width=m.type==='tet10'?10:4,n=m.points.length/3,c=m.cells.length;
 return `<?xml version="1.0"?>
<!-- mode ${index+1} of run ${record.run}: ${f} Hz; the shape is scaled so that its largest displacement is 1: it has no size of its own -->
<Xdmf Version="3.0">
<Domain>
<Grid Name="mode_${index+1}" GridType="Uniform">
<Information Name="frequency_hz" Value="${f}"/>
<Topology TopologyType="${m.type==='tet10'?'Tetrahedron_10':'Tetrahedron'}" NumberOfElements="${c}">
<DataItem Dimensions="${c} ${width}" NumberType="Int" Format="XML">
${m.cells.map(x=>x.join(' ')).join('\n')}
</DataItem>
</Topology>
<Geometry GeometryType="XYZ">
<DataItem Dimensions="${n} 3" NumberType="Float" Precision="8" Format="XML">
${rowsOf(m.points,3)}
</DataItem>
</Geometry>
<Attribute Name="mode_shape" AttributeType="Vector" Center="Node">
<DataItem Dimensions="${n} 3" NumberType="Float" Precision="8" Format="XML">
${rowsOf(m.shape,3)}
</DataItem>
</Attribute>
<Attribute Name="relative_displacement" AttributeType="Scalar" Center="Node">
<DataItem Dimensions="${n}" NumberType="Float" Precision="8" Format="XML">
${rowsOf(m.size,1)}
</DataItem>
</Attribute>
<Attribute Name="body" AttributeType="Scalar" Center="Cell">
<DataItem Dimensions="${c}" NumberType="Int" Format="XML">
${m.regions.join(' ')}
</DataItem>
</Attribute>
</Grid>
</Domain>
</Xdmf>
`;
}
