// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the flow adapter (server side physics2d_flow.py): flow.stokes2d and flow.navier_stokes2d. Its
// setters change values only (shapes are edited in the document) and refuse in named words before the document
// changes: viscosity and density per material, the prescribed velocity or the traction per boundary (a boundary
// has one of them, or neither: stress-free) and their order, the body force, the element size, the type.
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).

import {writtenNumber,componentsOf,listedTimes} from './workspace-number.mjs';
import {unchangedForm} from './workspace-form.mjs';
import {unitsOf} from './workspace-units.mjs';
import {addWords} from './workspace-cad-ko.mjs';
export const ID='flow2d';
export const STOKES='flow.stokes2d',NAVIER_STOKES='flow.navier_stokes2d',TRANSIENT='flow.transient_navier_stokes2d';
export const TYPES=Object.freeze([STOKES,NAVIER_STOKES,TRANSIENT]);
/** the engine's most instants (study times) and the study grid a new transient document starts with */
export const MAX_INSTANTS=20001,DEFAULT_GRID=Object.freeze({start:0,step:0.1,count:20});
export const EXAMPLES_URL='/static/physics2d-examples.json';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Steady flow (Stokes, Navier–Stokes)',kind_stokes:'Stokes flow',kind_navier_stokes:'Navier–Stokes flow',
  type:'Type',materials:'Materials',boundaries:'Boundaries',body_force:'Body force',element_size:'Element size',
  dynamic_viscosity:'Dynamic viscosity μ',mass_density:'Mass density ρ',velocity:'Prescribed velocity',traction:'Traction',
  stress_free:'Stress-free (traction 0)',condition:'Condition',component_x:'x',component_y:'y',component_r:'r',component_z:'z',
  move_up:'Move up',move_down:'Move down',none:'none',reynolds:'Reynolds number (estimate)',
  ns_needs_density:'Navier–Stokes reads each fluid\'s mass density; set it in Materials.',
  developed:'fully developed, mean',developed_in_time:'fully developed, its mean a table in time',table:'a table of {n} points',
  profile_note:'A velocity profile. Change it in the document; a velocity entered here replaces it.',
  gauge:'Pressure gauge',apply:'Apply',
  kind_transient:'Navier–Stokes flow in time',instant_streamlines:'instantaneous streamlines',
  initial_velocity:'Initial velocity',at_rest:'at rest (0 m/s)',study_times:'Study times',start:'Start',step:'Step',count:'Steps',
  grid_text:'from {start} s, step {step} s, {count} steps (to {end} s)',uneven:'uneven times ({n}), kept as written; edit them in the document',
  time_table:'a time table ({n} points), kept as written; edit it in the document',
  no_axisymmetric:'Navier–Stokes flow in time is planar; this document is axisymmetric.',
  step_positive:'The step must be above 0 s.',start_nonnegative:'The start must be 0 s or later.',
  count_range:'The steps are a whole number from 1 to {max}.',
  axis:'Symmetry axis r = 0',axis_text:'no condition (the axis of the revolution)',
  on_axis:'{name} is the symmetry axis r = 0 of this axisymmetric component, not one of its boundary names: it takes no velocity or traction. Give the condition to another boundary.'}),
 ko:Object.freeze({title:'정상 유동(스토크스, 나비에–스토크스)',kind_stokes:'스토크스 유동',kind_navier_stokes:'나비에–스토크스 유동',
  type:'종류',materials:'재료',boundaries:'경계',body_force:'체적력',element_size:'요소 크기',
  dynamic_viscosity:'점성 계수 μ',mass_density:'밀도 ρ',velocity:'지정 속도',traction:'견인력',
  stress_free:'응력 없음(견인력 0)',condition:'조건',component_x:'x',component_y:'y',component_r:'r',component_z:'z',
  move_up:'위로',move_down:'아래로',none:'없음',reynolds:'레이놀즈 수(추정)',
  ns_needs_density:'나비에–스토크스는 각 유체의 밀도를 읽습니다. 재료에서 정하세요.',
  developed:'다 발달한 유동, 평균',developed_in_time:'다 발달한 유동, 평균은 시간표',table:'점 {n}개의 표',
  profile_note:'속도 분포입니다. 문서에서 고치세요. 여기에 속도를 넣으면 분포를 대신합니다.',
  gauge:'압력 기준',apply:'적용',
  kind_transient:'시간에 따른 나비에–스토크스 유동',instant_streamlines:'순간 유선',
  initial_velocity:'초기 속도',at_rest:'정지(0 m/s)',study_times:'연구 시각',start:'시작',step:'간격',count:'단계 수',
  grid_text:'{start} s부터 {step} s 간격으로 {count}단계({end} s까지)',uneven:'고르지 않은 시각({n}개), 적힌 그대로 둡니다. 문서에서 고치세요',
  time_table:'시간 표({n}점), 적힌 그대로 둡니다. 문서에서 고치세요',
  no_axisymmetric:'시간에 따른 나비에–스토크스 유동은 평면입니다. 이 문서는 축대칭입니다.',
  step_positive:'간격은 0 s보다 커야 합니다.',start_nonnegative:'시작은 0 s이거나 그 뒤여야 합니다.',
  count_range:'단계 수는 1부터 {max}까지의 정수입니다.',
  axis:'대칭축 r = 0',axis_text:'조건 없음(회전의 축)',
  on_axis:'{name}은(는) 이 축대칭 성분의 대칭축 r = 0이라 경계 이름이 아닙니다. 속도도 견인력도 받지 않습니다. 조건은 다른 경계에 주세요.'}),
});
export const W=STRINGS.en;
// the words with a name in them, and the axis row's: the language switch is taught their Korean on this page
const TAUGHT=['on_axis','axis','axis_text'];
const pick=(keys,o)=>Object.fromEntries(keys.map(k=>[k,o[k]]));
addWords(pick(TAUGHT,STRINGS.en),pick(TAUGHT,STRINGS.ko),'physics2d');
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A flow document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The flow adapter runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>({[STOKES]:W.kind_stokes,[NAVIER_STOKES]:W.kind_navier_stokes,[TRANSIENT]:W.kind_transient})[kind]??kind;
const say=(text,vars={})=>String(text).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
/** A time table of a component ({waveform: 'table', time, values}), which the page shows and keeps, not edits. */
export const isTable=v=>isObject(v)&&v.waveform==='table';
const tablePoints=v=>{const list=Array.isArray(v?.values)?v.values:Array.isArray(v?.values?.values)?v.values.values:Array.isArray(v?.time?.values)?v.time.values:[];return list.length;};
const shownComponent=v=>isTable(v)?say(W.time_table,{n:tablePoints(v)}):String(v);
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components||{});if(c.length!==1)fail('A 2D flow document has one geometry component.');return c[0];};
export const isAxisymmetric=doc=>componentOf(doc).dimension==='axisymmetric';
export const componentNames=doc=>isAxisymmetric(doc)?['r','z']:['x','y'];
/** Whether a boundary name is the symmetry axis of an axisymmetric component: the left side of a domain that starts at
 * r = 0 (the mesh tags it axis), which is no boundary name of the component and takes no condition. */
export const isAxis=(doc,name)=>isAxisymmetric(doc)&&(name==='axis'||name==='left'&&Number(componentOf(doc).domain?.xmin)===0);

// the reader's spellings, the first the default
export const UNITS=Object.freeze({
 viscosity:{...unitsOf(['dynamic_viscosity'],['Pa s']),'Pa*s':1},density:unitsOf(['mass_density'],['kg/m^3','g/cm^3']),velocity:unitsOf(['prescribed_velocity'],['m/s','mm/s']),
 stress:unitsOf(['traction'],['Pa','kPa','MPa']),body:unitsOf(['body_force_density'],['N/m^3','kN/m^3']),length:unitsOf(['element_size'],['m','mm','cm'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 if(sign==='positive'&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si:v*units[u]};
}
/** A vector's two texts, from a list of quantities or {unit, values}. */
export const shownPair=v=>Array.isArray(v)?v.map(String):isObject(v)&&Array.isArray(v.values)?v.values.map(x=>`${x} ${v.unit}`):['',''];
/** The typed vector; the document's own `was` when its two texts were not changed. */
const vector=(raw,kind,what,was)=>{
 if(!Array.isArray(raw)||raw.length!==2)fail(`${what[0].toUpperCase()+what.slice(1)} has two components.`);
 if(was!==undefined&&shownPair(was).every((t,i)=>t===String(raw[i]??'').trim()))return was;
 return raw.map((c,i)=>quantity(c,kind,`${what}'s ${i?'second':'first'} component`).text);
};

export function setViscosity(doc,material,raw){
 const out=copy(doc),m=out.materials?.[material];if(!isObject(m))fail(`No material named ${material}.`);
 m.dynamic_viscosity=quantity(raw,'viscosity','the dynamic viscosity',{sign:'positive'}).text;return out;
}
export function setDensity(doc,material,raw){
 const out=copy(doc),m=out.materials?.[material];if(!isObject(m))fail(`No material named ${material}.`);
 if(raw===''||raw===null||raw===undefined){
  if(entryOf(out).e.type===NAVIER_STOKES)fail(W.ns_needs_density);
  delete m.mass_density;return out;}
 m.mass_density=quantity(raw,'density','the mass density',{sign:'positive'}).text;return out;
}
const BOUNDARY_KEYS=['prescribed_velocity','traction'];
function dropBoundary(e,name){for(const k of BOUNDARY_KEYS)if(e[k]&&name in e[k]){delete e[k][name];if(!Object.keys(e[k]).length)delete e[k];}}
/** A boundary's condition: {condition: 'velocity'|'traction'|'free', value: [c1, c2]}. The boundary leaves its
 * other key; one that already has this key keeps its place in the key's order. */
export function setBoundary(doc,name,{condition,value}){
 if(typeof name!=='string'||!name)fail('Name the boundary.');
 const out=copy(doc),{e}=entryOf(out);
 const list=v=>Array.isArray(v)?v:[],held=[...list(e.prescribed_velocity?.[name]),...list(e.traction?.[name])];   // a profile is no table of components
 if(held.some(isTable))fail(say(W.time_table,{n:tablePoints(held.find(isTable))}));
 if(condition==='free'){dropBoundary(e,name);return out;}
 if(isAxis(out,name))fail(say(W.on_axis,{name}));
 const key=condition==='velocity'?'prescribed_velocity':condition==='traction'?'traction':fail('A boundary has a prescribed velocity, a traction or neither (stress-free).');
 if(condition==='velocity'&&isProfile(e[key]?.[name])&&value.every(c=>String(c??'').trim()===''))return out;   // the form as it was shown
 const v=vector(value,condition==='velocity'?'velocity':'stress',condition==='velocity'?'the velocity':'the traction',e[key]?.[name]);
 const other=BOUNDARY_KEYS.find(k=>k!==key);
 if(e[other]&&name in e[other]){delete e[other][name];if(!Object.keys(e[other]).length)delete e[other];}
 (e[key]??={})[name]=v;
 return out;
}
/** Move a boundary one place up (-1) or down (+1) in its key's order (the document's text; no physics). */
export function moveBoundary(doc,name,delta){
 const out=copy(doc),{e}=entryOf(out),key=BOUNDARY_KEYS.find(k=>e[k]&&name in e[k]);
 if(!key)fail(`${name} has no prescribed velocity or traction to order.`);
 const names=Object.keys(e[key]),i=names.indexOf(name),j=i+delta;
 if(j<0||j>=names.length)fail(`${name} is already ${delta<0?'first':'last'} in ${key}.`);
 [names[i],names[j]]=[names[j],names[i]];e[key]=Object.fromEntries(names.map(n=>[n,e[key][n]]));
 return out;
}
export function setBodyForce(doc,value){
 const out=copy(doc),{e}=entryOf(out);
 if(value===null||value===undefined||(Array.isArray(value)&&value.every(v=>String(v).trim()===''))){delete e.body_force_density;return out;}
 e.body_force_density=vector(value,'body','the body force',e.body_force_density);return out;
}
export function setElementSize(doc,raw){
 const out=copy(doc);(out.mesh??={}).element_size=quantity(raw,'length','the element size',{sign:'positive'}).text;return out;
}
export function setType(doc,type){
 if(!TYPES.includes(type))fail(`The flow types are ${TYPES.slice(0,-1).join(', ')} and ${TYPES.at(-1)}.`);
 const out=copy(doc),{e}=entryOf(out),was=e.type;
 if(type===TRANSIENT&&isAxisymmetric(out))fail(W.no_axisymmetric);
 e.type=type;
 // the conditions stay; the study follows the type: a transient one keeps its times, a new one starts on the default
 // grid; a steady one is single (its times and initial velocity are the transient kind's)
 if(type===TRANSIENT&&was!==TRANSIENT){
  if(out.study?.type!=='transient')out.study={type:'transient',time:{unit:'s',values:gridValues(DEFAULT_GRID)}};
 }else if(type!==TRANSIENT&&was===TRANSIENT){out.study={type:'single'};delete e.initial_velocity;}
 return out;
}
const sig12=x=>Number(Number(x).toPrecision(12));
/** The study times of a uniform grid: start + i step, i = 0 … count, each written to 12 significant digits. */
export function gridValues({start,step,count}){return Array.from({length:count+1},(_,i)=>sig12(start+i*step));}
/** The study grid of the document's times: {start, step, count, uniform}; uniform within 1e-9 of the step. */
export function gridOf(doc){
 const t=listedTimes(doc.study?.time);if(t.length<2)return null;
 const v=t.map(Number),step=sig12(v[1]-v[0]),uniform=v.every((x,i)=>Math.abs(x-(v[0]+i*step))<=1e-9*Math.max(Math.abs(step),1e-300)*Math.max(1,i));
 return {start:v[0],step,count:v.length-1,end:v.at(-1),uniform,unit:doc.study.time.unit??'s'};
}
/** Set the study times as a uniform grid (the engine's rule), in seconds: refused in named words. */
export function setStudyGrid(doc,{start,step,count}){
 const s=Number(start),d=Number(step),n=Number(count);
 if(!Number.isFinite(s)||s<0)fail(W.start_nonnegative);
 if(!Number.isFinite(d)||!(d>0))fail(W.step_positive);
 if(!Number.isInteger(n)||n<1||n>MAX_INSTANTS-1)fail(say(W.count_range,{max:MAX_INSTANTS-1}));
 const out=copy(doc);if(entryOf(out).e.type!==TRANSIENT)fail(`Study times belong to ${W.kind_transient}.`);
 out.study={...(out.study||{}),type:'transient',time:{unit:'s',values:gridValues({start:s,step:d,count:n})}};return out;
}
/** The initial velocity [c1, c2] (velocity units), or none (at rest). */
export function setInitialVelocity(doc,value){
 const out=copy(doc),{e}=entryOf(out);
 if(e.type!==TRANSIENT)fail(`An initial velocity belongs to ${W.kind_transient}.`);
 if(value===null||value===undefined||(Array.isArray(value)&&value.every(v=>String(v).trim()===''))){delete e.initial_velocity;return out;}
 e.initial_velocity=vector(value,'velocity','the initial velocity');return out;
}
/** The boundary names the page offers: those of the document, the domain's sides and a run's mesh. */
export function boundaryNames(doc,record=null){
 const {e}=entryOf(doc),names=new Set();
 for(const k of BOUNDARY_KEYS)for(const n of Object.keys(e[k]||{}))names.add(n);
 for(const n of Object.keys(record?.mesh?.boundary||{}))names.add(n);
 if(!record)for(const n of ['left','right','bottom','top'])names.add(n);
 return [...names];
}
export function conditionOf(doc,name){
 const {e}=entryOf(doc);
 // a profile, or a pair with a time table, is shown as written (its rows say so); a plain pair as its two texts
 const shown=v=>isProfile(v)||(Array.isArray(v)&&v.some(isTable))?v:shownPair(v);
 if(e.prescribed_velocity&&name in e.prescribed_velocity)return {condition:'velocity',value:shown(e.prescribed_velocity[name])};
 if(e.traction&&name in e.traction)return {condition:'traction',value:shown(e.traction[name])};
 return {condition:'free',value:null};
}

/** A boundary value that is a velocity profile (an object of the document), or a vector. */
export const isProfile=v=>isObject(v)&&'profile' in v;
/** The words of a velocity profile. */
export function profileText(v){
 if(v.profile!=='fully_developed')return W.table.replace('{n}',String((v.values||[]).length));
 const m=v.mean_velocity;
 return isObject(m)&&!Array.isArray(m.values)?W.developed_in_time:`${W.developed} (${Array.isArray(m)?m.join(', '):`${(m?.values||[]).join(', ')} ${m?.unit??''}`.trim()})`;
}
const valueText=(v,c)=>isProfile(v)?`(${profileText(v)})`:`(${c[0]} ${v[0]}, ${c[1]} ${v[1]})`;

/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null,record=null){
 const {name,e}=entryOf(doc),c=componentNames(doc),rows=[['type',W.type,kindWords(e.type)]];
 const mark=path=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
 for(const [m,v] of Object.entries(doc.materials||{}))rows.push([`materials.${m}`,`${W.materials}: ${m}`,
  `μ ${v.dynamic_viscosity??'—'}${v.mass_density?`, ρ ${v.mass_density}`:''}`+mark(`materials.${m}`)]);
 for(const b of boundaryNames(doc,record)){const s=conditionOf(doc,b);
  if(isAxis(doc,b)&&s.condition==='free'){rows.push([`boundaries.${b}`,`${W.axis}: ${b}`,W.axis_text]);continue;}
  rows.push([`boundaries.${b}`,`${W.boundaries}: ${b}`,(s.condition==='free'?W.stress_free:
   `${s.condition==='velocity'?W.velocity:W.traction} ${isProfile(s.value)?valueText(s.value,c):`(${c[0]} ${shownComponent(s.value[0])}, ${c[1]} ${shownComponent(s.value[1])})`}`)+
   mark(`physics.${name}.prescribed_velocity.${b}`)+mark(`physics.${name}.traction.${b}`)]);}
 rows.push(['body_force',W.body_force,e.body_force_density?`(${shownPair(e.body_force_density).join(', ')})`:W.none]);
 rows.push(['element_size',W.element_size,String(doc.mesh?.element_size??'—')+mark('mesh')]);
 if(e.type===TRANSIENT){
  rows.push(['initial_velocity',W.initial_velocity,e.initial_velocity?`(${componentsOf(e.initial_velocity).join(', ')})`:W.at_rest]);
  const g=gridOf(doc);
  rows.push(['study',W.study_times,(g?(g.uniform?say(W.grid_text,{start:g.start,step:g.step,count:g.count,end:g.end}):say(W.uneven,{n:g.count+1})):'—')+mark('study')]);
 }
 return rows;
}

/** The tree row a refusal's path names (F5: the refusal is shown at that row's settings). */
export function rowOfPath(doc,path){
 const p=String(path??''),parts=p.split('.');
 if(parts[0]==='materials'&&parts[1])return `materials.${parts[1].replace(/\[.*$/,'')}`;
 if(parts[0]==='mesh')return 'element_size';
 if(parts[0]==='physics'){
  const key=(parts[2]??'').replace(/\[.*$/,'');
  if((key==='prescribed_velocity'||key==='traction')&&parts[3])return `boundaries.${parts[3].replace(/\[.*$/,'')}`;
  if(key==='body_force_density')return 'body_force';
  if(key==='initial_velocity')return 'initial_velocity';
 }
 if(parts[0]==='study')return entryOf(doc).e.type===TRANSIENT?'study':'type';
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h,record=null){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),c=componentNames(doc),out=[];
 if(group==='type')out.push(h.form('data-flow-type',W.type,h.select('type',W.type,TYPES.map(t=>[t,kindWords(t)]),e.type))+h.refusedAt('type'));
 else if(group==='materials'){const m=doc.materials?.[key]??{};
  out.push(h.form(`data-flow-material="${h.esc(key)}"`,`${W.materials}: ${key}`,h.input('dynamic_viscosity',W.dynamic_viscosity,m.dynamic_viscosity)+
   h.input('mass_density',W.mass_density,m.mass_density??''))+h.refusedAt(`materials.${key}`));}
 else if(group==='boundaries'&&Array.isArray(conditionOf(doc,key).value)&&conditionOf(doc,key).value.some(isTable)){const s=conditionOf(doc,key);
  out.push(`<p data-flow-table="${h.esc(key)}">${h.esc(`${s.condition==='velocity'?W.velocity:W.traction}: ${s.value.map(shownComponent).join('; ')}`)}</p>`+h.refusedAt(`boundaries.${key}`));}
 else if(group==='boundaries'){const s=conditionOf(doc,key),given=isProfile(s.value),v=given?['','']:s.value??['',''];
  if(isAxis(doc,key))out.push(`<p class="note" data-flow-axis="${h.esc(key)}">${h.esc(`${W.axis}: ${say(W.on_axis,{name:key})}`)}</p>`);
  if(given)out.push(`<p>${h.esc(profileText(s.value))}. ${h.esc(W.profile_note)}</p>`);
  out.push(h.form(`data-flow-boundary="${h.esc(key)}"`,`${W.boundaries}: ${key}`,h.select('condition',W.condition,
   [['velocity',W.velocity],['traction',W.traction],['free',W.stress_free]],s.condition)+h.input('c0',`${c[0]}`,v[0])+h.input('c1',`${c[1]}`,v[1]))+
   (s.condition==='free'?'':`<p><button type="button" data-flow-move="${h.esc(key)}" data-delta="-1">${h.esc(W.move_up)}</button> <button type="button" data-flow-move="${h.esc(key)}" data-delta="1">${h.esc(W.move_down)}</button></p>`)+
   h.refusedAt(`boundaries.${key}`));}
 else if(group==='body_force'){const b=shownPair(e.body_force_density);
  out.push(h.form('data-flow-body',W.body_force,h.input('c0',c[0],b[0])+h.input('c1',c[1],b[1]))+h.refusedAt('body_force'));}
 else if(group==='element_size')out.push(h.form('data-flow-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('element_size'));
 else if(group==='initial_velocity'){const v=e.initial_velocity?componentsOf(e.initial_velocity):['',''];
  out.push(h.form('data-flow-initial',W.initial_velocity,h.input('c0',c[0],v[0])+h.input('c1',c[1],v[1]))+h.refusedAt('initial_velocity'));}
 else if(group==='study'){const g=gridOf(doc)??{...DEFAULT_GRID,uniform:true};
  out.push((g.uniform?'':`<p class="note">${h.esc(say(W.uneven,{n:g.count+1}))}</p>`)+
   h.form('data-flow-study',W.study_times,h.input('start',`${W.start} (s)`,g.start)+h.input('step',`${W.step} (s)`,g.step)+h.input('count',W.count,g.count))+h.refusedAt('study'));}
 return out.join('');
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();if(!unchangedForm(f))fn(f,new FormData(f));});
 on('[data-flow-type]',(f,d)=>edit(x=>setType(x,d.get('type'))));
 on('[data-flow-material]',(f,d)=>{const n=f.dataset.flowMaterial;edit(x=>setDensity(setViscosity(x,n,d.get('dynamic_viscosity')),n,d.get('mass_density')));});
 on('[data-flow-boundary]',(f,d)=>edit(x=>setBoundary(x,f.dataset.flowBoundary,{condition:d.get('condition'),value:[d.get('c0'),d.get('c1')]})));
 on('[data-flow-body]',(f,d)=>edit(x=>setBodyForce(x,[d.get('c0'),d.get('c1')])));
 on('[data-flow-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
 on('[data-flow-initial]',(f,d)=>edit(x=>setInitialVelocity(x,[d.get('c0'),d.get('c1')])));
 on('[data-flow-study]',(f,d)=>edit(x=>setStudyGrid(x,{start:String(d.get('start')).trim(),step:String(d.get('step')).trim(),count:String(d.get('count')).trim()})));
 host.querySelectorAll('[data-flow-move]').forEach(b=>b.onclick=()=>edit(x=>moveBoundary(x,b.dataset.flowMove,Number(b.dataset.delta))));
}
/** The check's extra lines (the estimated Reynolds number). */
export const checkLines=checked=>checked?.reynolds_note?[`${W.reynolds}: ${checked.reynolds===null||checked.reynolds===undefined?'—':Number(Number(checked.reynolds).toPrecision(3))} (${checked.reynolds_note})`]:[];

/** The adapter as the shell registers it. */
export const FLOW_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,
 collapsedHistory:h=>h.log===true,   // flow in time: the Newton residual history starts closed
 streamlineLabel:doc=>{try{return entryOf(doc).e.type===TRANSIENT?W.instant_streamlines:null;}catch{return null;}}});   // lines of one instant's velocity
