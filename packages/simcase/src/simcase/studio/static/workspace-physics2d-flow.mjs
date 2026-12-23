// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the flow adapter (server side physics2d_flow.py): flow.stokes2d and flow.navier_stokes2d. Its
// setters change values only (shapes are edited in the document) and refuse in named words before the document
// changes: viscosity and density per material, the prescribed velocity or the traction per boundary (a boundary
// has one of them, or neither: stress-free) and their order, the body force, the element size, the type.
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).

import {unchangedForm} from './workspace-form.mjs';
import {unitsOf} from './workspace-units.mjs';
import {writtenNumber} from './workspace-number.mjs';
export const ID='flow2d';
export const STOKES='flow.stokes2d',NAVIER_STOKES='flow.navier_stokes2d';
export const TYPES=Object.freeze([STOKES,NAVIER_STOKES]);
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
  gauge:'Pressure gauge',apply:'Apply'}),
 ko:Object.freeze({title:'정상 유동(스토크스, 나비에–스토크스)',kind_stokes:'스토크스 유동',kind_navier_stokes:'나비에–스토크스 유동',
  type:'종류',materials:'재료',boundaries:'경계',body_force:'체적력',element_size:'요소 크기',
  dynamic_viscosity:'점성 계수 μ',mass_density:'밀도 ρ',velocity:'지정 속도',traction:'견인력',
  stress_free:'응력 없음(견인력 0)',condition:'조건',component_x:'x',component_y:'y',component_r:'r',component_z:'z',
  move_up:'위로',move_down:'아래로',none:'없음',reynolds:'레이놀즈 수(추정)',
  ns_needs_density:'나비에–스토크스는 각 유체의 밀도를 읽습니다. 재료에서 정하세요.',
  developed:'다 발달한 유동, 평균',developed_in_time:'다 발달한 유동, 평균은 시간표',table:'점 {n}개의 표',
  profile_note:'속도 분포입니다. 문서에서 고치세요. 여기에 속도를 넣으면 분포를 대신합니다.',
  gauge:'압력 기준',apply:'적용'}),
});
export const W=STRINGS.en;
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
export const kindWords=kind=>({[STOKES]:W.kind_stokes,[NAVIER_STOKES]:W.kind_navier_stokes})[kind]??kind;
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components||{});if(c.length!==1)fail('A 2D flow document has one geometry component.');return c[0];};
export const isAxisymmetric=doc=>componentOf(doc).dimension==='axisymmetric';
export const componentNames=doc=>isAxisymmetric(doc)?['r','z']:['x','y'];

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
 if(condition==='free'){dropBoundary(e,name);return out;}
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
 if(!TYPES.includes(type))fail(`The flow types are ${TYPES.join(' and ')}.`);
 const out=copy(doc),{e}=entryOf(out);e.type=type;return out;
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
 if(e.prescribed_velocity&&name in e.prescribed_velocity)return {condition:'velocity',value:isProfile(e.prescribed_velocity[name])?e.prescribed_velocity[name]:shownPair(e.prescribed_velocity[name])};
 if(e.traction&&name in e.traction)return {condition:'traction',value:shownPair(e.traction[name])};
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
  rows.push([`boundaries.${b}`,`${W.boundaries}: ${b}`,(s.condition==='free'?W.stress_free:
   `${s.condition==='velocity'?W.velocity:W.traction} ${valueText(s.value,c)}`)+
   mark(`physics.${name}.prescribed_velocity.${b}`)+mark(`physics.${name}.traction.${b}`)]);}
 rows.push(['body_force',W.body_force,e.body_force_density?`(${shownPair(e.body_force_density).join(', ')})`:W.none]);
 rows.push(['element_size',W.element_size,String(doc.mesh?.element_size??'—')+mark('mesh')]);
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
 }
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h,record=null){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),c=componentNames(doc),out=[];
 if(group==='type')out.push(h.form('data-flow-type',W.type,h.select('type',W.type,TYPES.map(t=>[t,kindWords(t)]),e.type))+h.refusedAt('type'));
 else if(group==='materials'){const m=doc.materials?.[key]??{};
  out.push(h.form(`data-flow-material="${h.esc(key)}"`,`${W.materials}: ${key}`,h.input('dynamic_viscosity',W.dynamic_viscosity,m.dynamic_viscosity)+
   h.input('mass_density',W.mass_density,m.mass_density??''))+h.refusedAt(`materials.${key}`));}
 else if(group==='boundaries'){const s=conditionOf(doc,key),given=isProfile(s.value),v=given?['','']:s.value??['',''];
  if(given)out.push(`<p>${h.esc(profileText(s.value))}. ${h.esc(W.profile_note)}</p>`);
  out.push(h.form(`data-flow-boundary="${h.esc(key)}"`,`${W.boundaries}: ${key}`,h.select('condition',W.condition,
   [['velocity',W.velocity],['traction',W.traction],['free',W.stress_free]],s.condition)+h.input('c0',`${c[0]}`,v[0])+h.input('c1',`${c[1]}`,v[1]))+
   (s.condition==='free'?'':`<p><button type="button" data-flow-move="${h.esc(key)}" data-delta="-1">${h.esc(W.move_up)}</button> <button type="button" data-flow-move="${h.esc(key)}" data-delta="1">${h.esc(W.move_down)}</button></p>`)+
   h.refusedAt(`boundaries.${key}`));}
 else if(group==='body_force'){const b=shownPair(e.body_force_density);
  out.push(h.form('data-flow-body',W.body_force,h.input('c0',c[0],b[0])+h.input('c1',c[1],b[1]))+h.refusedAt('body_force'));}
 else if(group==='element_size')out.push(h.form('data-flow-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('element_size'));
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
 host.querySelectorAll('[data-flow-move]').forEach(b=>b.onclick=()=>edit(x=>moveBoundary(x,b.dataset.flowMove,Number(b.dataset.delta))));
}
/** The check's extra lines (the estimated Reynolds number). */
export const checkLines=checked=>checked?.reynolds_note?[`${W.reynolds}: ${checked.reynolds===null||checked.reynolds===undefined?'—':Number(Number(checked.reynolds).toPrecision(3))} (${checked.reynolds_note})`]:[];

/** The adapter as the shell registers it. */
export const FLOW_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType});
