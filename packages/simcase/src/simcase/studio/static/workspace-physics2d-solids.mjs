// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the topology adapter (server side physics2d_topology.py: mechanics.topology2d) and the homogenization
// adapter (physics2d_homogenization.py: mechanics.homogenization2d, thermal.homogenization2d). Their setters change
// values only (shapes are edited in the document) and refuse in named words before the document changes; what a kind
// allows beyond a number and its unit is said by the check, at the row its path names.
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).

import {writtenNumber} from './workspace-number.mjs';
import {unchangedForm} from './workspace-form.mjs';
import {unitsOf} from './workspace-units.mjs';
export const TOPOLOGY='mechanics.topology2d',ELASTIC='mechanics.homogenization2d',HEAT='thermal.homogenization2d';

export const STRINGS=Object.freeze({
 en:Object.freeze({topology_title:'Topology optimization',homogenization_title:'Effective properties of a periodic cell',
  kind_topology:'Topology optimization',kind_elastic:'Effective stiffness of a cell',kind_heat:'Effective conductivity of a cell',
  type:'Type',materials:'Materials',boundaries:'Boundaries',body_force:'Body force',element_size:'Element size',design:'Optimization',cell:'Cell',
  youngs_modulus:'Young\'s modulus E',poisson_ratio:'Poisson\'s ratio ν',thermal_conductivity:'Thermal conductivity k',
  not_given:'not given',plane:'Plane',plane_stress:'Plane stress',plane_strain:'Plane strain',
  volume_fraction:'Volume fraction to keep',filter_radius:'Filter radius',iteration_limit:'Largest number of updates',
  move_limit:'Largest design change per update',relative_tolerance:'Stop when the design changes by at most',
  penalization_exponent:'Penalization exponent',minimum_stiffness_ratio:'Stiffness of empty material, relative',
  default_value:'default {value}',support:'Held',held_none:'free',held_x:'x',held_y:'y',held_xy:'x and y',
  traction_x:'Traction x',traction_y:'Traction y',component_x:'x',component_y:'y',none:'none',
  cell_whole:'the whole cell',cell_mirrored_quarter:'its lower-left quarter, mirrored',
  shape_note:'The shape and the type are those of the document.'}),
 ko:Object.freeze({topology_title:'위상 최적화',homogenization_title:'주기 셀의 유효 물성',
  kind_topology:'위상 최적화',kind_elastic:'셀의 유효 강성',kind_heat:'셀의 유효 열전도도',
  type:'종류',materials:'재료',boundaries:'경계',body_force:'체적력',element_size:'요소 크기',design:'최적화',cell:'셀',
  youngs_modulus:'영률 E',poisson_ratio:'푸아송 비 ν',thermal_conductivity:'열전도도 k',
  not_given:'주지 않음',plane:'평면 조건',plane_stress:'평면 응력',plane_strain:'평면 변형률',
  volume_fraction:'남길 부피 비',filter_radius:'필터 반지름',iteration_limit:'최대 갱신 횟수',
  move_limit:'갱신마다 최대 설계 변화',relative_tolerance:'설계 변화가 이 값 이하면 멈춤',
  penalization_exponent:'벌점 지수',minimum_stiffness_ratio:'빈 재료의 상대 강성',
  default_value:'기본값 {value}',support:'고정',held_none:'자유',held_x:'x 방향',held_y:'y 방향',held_xy:'x와 y 방향',
  traction_x:'견인력 x',traction_y:'견인력 y',component_x:'x',component_y:'y',none:'없음',
  cell_whole:'셀 전체',cell_mirrored_quarter:'왼쪽 아래 4분의 1을 거울 반사',
  shape_note:'모양과 종류는 문서에 있는 그대로입니다.'}),
});
export const W=STRINGS.en;
const words=(key,vars)=>W[key].replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));

// -- values: the reader's spellings, the first the default
export const UNITS=Object.freeze({
 youngs_modulus:unitsOf(['youngs_modulus'],['GPa','MPa','kPa','Pa']),thermal_conductivity:unitsOf(['thermal_conductivity'],['W/(m K)']),traction:unitsOf(['traction'],['MPa','kPa','Pa']),
 body_force_density:unitsOf(['body_force_density'],['N/m^3','kN/m^3']),length:unitsOf(['element_size','filter_radius'],['mm','um','nm','cm','m'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" as the document writes it; refused in named words. */
export function quantity(raw,units,what,{positive=false}={}){
 const m=QNUM.exec(String(raw??'')),names=Object.keys(units);
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${names[0]}.`);
 if(!Number.isFinite(Number(m[1])))fail(`${m[1]} is not a finite number.`);
 const unit=(m[2]??'').trim();
 if(!unit)fail(`Give ${what} a unit (${names.join(', ')}).`);
 if(!(unit in units))fail(`${unit} is not a unit of ${what} (${names.join(', ')}).`);
 if(positive&&!(Number(m[1])>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);
 return `${writtenNumber(m[1])} ${unit}`;
}
/** A plain number without a unit (whole: an integer). */
export function number(raw,what,{whole=false}={}){
 const text=String(raw??'').trim(),m=QNUM.exec(text);
 if(!m||m[2]||!Number.isFinite(Number(m[1])))fail(`Enter ${what} as a number without a unit.`);
 if(whole&&!Number.isInteger(Number(m[1])))fail(`Enter ${what} as a whole number.`);
 return Number(m[1]);
}
/** A document's value as its input shows it: "70 GPa" for "70 GPa" and for {value: 70, unit: "GPa"}. */
export const shownValue=v=>v===undefined||v===null?'':isObject(v)&&'value' in v?`${v.value}${v.unit?` ${v.unit}`:''}`:isObject(v)?JSON.stringify(v):String(v);
/** A vector's two inputs, from a list of quantities or {unit, values}. */
export const shownPair=v=>Array.isArray(v)?v.map(shownValue):isObject(v)&&Array.isArray(v.values)?v.values.map(x=>`${x} ${v.unit}`):['',''];
/** The document's own value where its input was not changed (an accepted warning or {value, unit} stays), else the new one. */
const kept=(was,raw,make)=>was!==undefined&&shownValue(was)===String(raw??'').trim()?was:make();
const pair=(was,raw,units,what)=>was!==undefined&&shownPair(was).every((c,i)=>c===String(raw[i]??'').trim())?was
 :raw.map((c,i)=>quantity(c,units,`${what}'s ${'xy'[i]} component`));
const isEmpty=v=>v.every(c=>String(c??'').trim()==='');

// -- both kinds
export function entryOf(doc,types){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('This document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!types.includes(e.type))fail(`This adapter runs ${types.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
const TOPOLOGY_TYPES=Object.freeze([TOPOLOGY]),CELL_TYPES=Object.freeze([ELASTIC,HEAT]),ALL=[...TOPOLOGY_TYPES,...CELL_TYPES];
export const kindWords=kind=>({[TOPOLOGY]:W.kind_topology,[ELASTIC]:W.kind_elastic,[HEAT]:W.kind_heat})[kind]??kind;
const materialKeys=type=>type===HEAT?['thermal_conductivity']:['youngs_modulus','poisson_ratio'];
/** A material's constants: {key: text} for the keys the type reads. */
export function setMaterial(doc,material,values){
 const out=copy(doc),m=out.materials?.[material],keys=materialKeys(entryOf(out,ALL).e.type);
 if(!isObject(m))fail(`No material named ${material}.`);
 for(const k of keys)if(k in values)m[k]=kept(m[k],values[k],()=>k==='poisson_ratio'?number(values[k],'Poisson\'s ratio')
  :quantity(values[k],UNITS[k],k==='youngs_modulus'?'Young\'s modulus':'the thermal conductivity',{positive:true}));
 return out;
}
export function setElementSize(doc,raw){const out=copy(doc),mesh=out.mesh??={};
 mesh.element_size=kept(mesh.element_size,raw,()=>quantity(raw,UNITS.length,'the element size',{positive:true}));return out;
}

/** A menu's choice; the empty one, offered where the document gives no value, leaves the key out. */
const setChoice=(e,key,value)=>{if(value)e[key]=value;};

// -- topology
/** The optimization's numbers and the engine's default of each (null: the document must give it). */
export const DESIGN=Object.freeze({volume_fraction:null,filter_radius:null,iteration_limit:200,move_limit:0.2,relative_tolerance:0.01,
 penalization_exponent:3,minimum_stiffness_ratio:1e-9});
export function setDesign(doc,values){
 const out=copy(doc),{e}=entryOf(out,TOPOLOGY_TYPES);
 for(const [k,preset] of Object.entries(DESIGN)){
  if(!(k in values))continue;
  if(String(values[k]).trim()===''){if(preset===null)fail(`Enter the ${k.replaceAll('_',' ')}.`);delete e[k];continue;}
  e[k]=kept(e[k],values[k],()=>k==='filter_radius'?quantity(values[k],UNITS.length,'the filter radius',{positive:true}):number(values[k],`the ${k.replaceAll('_',' ')}`,{whole:k==='iteration_limit'}));
 }
 setChoice(e,'plane',values.plane);
 return out;
}
/** A boundary's support and traction: {held: '' | 'x' | 'y' | 'xy', traction: [x, y] (both empty: none)}. */
export function setBoundary(doc,name,{held,traction}){
 if(typeof name!=='string'||!name)fail('Name the boundary.');
 if(!['','x','y','xy'].includes(held))fail('A boundary is free or held in x, in y or in both.');
 const out=copy(doc),{e}=entryOf(out,TOPOLOGY_TYPES),place=(key,value)=>{
  if(value===null){if(e[key]){delete e[key][name];if(key!=='prescribed_displacement'&&!Object.keys(e[key]).length)delete e[key];}}
  else (e[key]??={})[name]=value;};
 const was=e.prescribed_displacement?.[name]??{};
 place('prescribed_displacement',held?Object.fromEntries([...held].map(c=>[c,was[c]??'0 mm'])):null);
 place('traction',isEmpty(traction)?null:pair(e.traction?.[name],traction,UNITS.traction,'the traction'));
 return out;
}
export function setBodyForce(doc,value){
 const out=copy(doc),{e}=entryOf(out,TOPOLOGY_TYPES);
 if(isEmpty(value))delete e.body_force_density;else e.body_force_density=pair(e.body_force_density,value,UNITS.body_force_density,'the body force');
 return out;
}
/** The boundary names the page offers: those of the document and the domain's sides. */
export const boundaryNames=doc=>{const {e}=entryOf(doc,TOPOLOGY_TYPES);
 return [...new Set([...Object.keys(e.prescribed_displacement||{}),...Object.keys(e.traction||{}),'left','right','bottom','top'])];};
export function conditionOf(doc,name){
 const {e}=entryOf(doc,TOPOLOGY_TYPES);
 return {held:['x','y'].filter(c=>c in (e.prescribed_displacement?.[name]??{})).join(''),traction:shownPair(e.traction?.[name])};
}

// -- cells
export function setCell(doc,{cell,plane}){
 const out=copy(doc),{e}=entryOf(out,CELL_TYPES);
 setChoice(e,'cell',cell);setChoice(e,'plane',plane);
 return out;
}

// -- the tree and the settings
const marker=refusal=>path=>refusal?.path&&(`${refusal.path}.`).startsWith(`${path}.`)?' ⚠':'';
const materialRows=(doc,type,mark)=>Object.entries(doc.materials||{}).map(([m,v])=>[`materials.${m}`,`${W.materials}: ${m}`,
 (type===HEAT?`k ${shownValue(v.thermal_conductivity)||'—'}`:`E ${shownValue(v.youngs_modulus)||'—'}, ν ${shownValue(v.poisson_ratio)||'—'}`)+mark(`materials.${m}`)]);
const sizeRow=(doc,mark)=>['element_size',W.element_size,(shownValue(doc.mesh?.element_size)||'—')+mark('mesh')];
export function topologyRows(doc,refusal=null){
 const {name,e}=entryOf(doc,TOPOLOGY_TYPES),mark=marker(refusal),rows=[['type',W.type,kindWords(e.type)],...materialRows(doc,e.type,mark)];
 rows.push(['design',W.design,`${W.volume_fraction} ${shownValue(e.volume_fraction)||'—'}, ${W.filter_radius} ${shownValue(e.filter_radius)||'—'}`+
  [...Object.keys(DESIGN),'plane'].map(k=>mark(`physics.${name}.${k}`)).join('')]);
 for(const b of boundaryNames(doc)){const s=conditionOf(doc,b),t=s.traction.some(Boolean);
  rows.push([`boundaries.${b}`,`${W.boundaries}: ${b}`,(s.held?`${W.support} ${W[`held_${s.held}`]}`:W.held_none)+(t?`, (${s.traction.join(', ')})`:'')+
   mark(`physics.${name}.prescribed_displacement.${b}`)+mark(`physics.${name}.traction.${b}`)]);}
 rows.push(['body_force',W.body_force,(e.body_force_density?`(${shownPair(e.body_force_density).join(', ')})`:W.none)+mark(`physics.${name}.body_force_density`)]);
 rows.push(sizeRow(doc,mark));return rows;
}
export function cellRows(doc,refusal=null){
 const {name,e}=entryOf(doc,CELL_TYPES),mark=marker(refusal);
 return [['type',W.type,kindWords(e.type)],['cell',W.cell,(W[`cell_${e.cell}`]??(shownValue(e.cell)||'—'))+(e.type===ELASTIC?`, ${W[`plane_${e.plane}`]??(shownValue(e.plane)||'—')}`:'')+
  mark(`physics.${name}.cell`)+mark(`physics.${name}.plane`)],...materialRows(doc,e.type,mark),sizeRow(doc,mark)];
}
/** The tree row a refusal's path names. */
export function rowOfPath(doc,path){
 const [root,second,third,fourth]=String(path??'').split('.').map(p=>p.replace(/\[.*$/,''));
 if(root==='materials'&&second)return `materials.${second}`;
 if(root==='mesh')return 'element_size';
 if(root==='physics'){
  if((third==='prescribed_displacement'||third==='traction')&&fourth)return `boundaries.${fourth}`;
  if(third==='body_force_density')return 'body_force';
  const type=doc?.physics?.[second]?.type;
  if(third in DESIGN||third==='plane'&&type===TOPOLOGY)return 'design';
  if(third==='cell'||third==='plane')return 'cell';
 }
 return 'type';
}
const materialForm=(doc,type,key,h)=>h.form(`data-solid-material="${h.esc(key)}"`,`${W.materials}: ${key}`,
 materialKeys(type).map(k=>h.input(k,W[k],shownValue(doc.materials?.[key]?.[k]))).join(''))+h.refusedAt(`materials.${key}`);
const sizeForm=(doc,h)=>h.form('data-solid-size',W.element_size,h.input('element_size',W.element_size,shownValue(doc.mesh?.element_size)))+h.refusedAt('element_size');
/** A menu of a key's values, led by the document's own value where it is none of them (absent: an empty choice). */
const choice=(h,key,label,options,value)=>h.select(key,label,options.some(([v])=>v===value)?options:[['',value===undefined?W.not_given:shownValue(value)],...options],value??'');
const planeSelect=(e,h)=>choice(h,'plane',W.plane,[['stress',W.plane_stress],['strain',W.plane_strain]],e.plane);
const typeNote=h=>`<p class="note">${h.esc(W.shape_note)}</p>`+h.refusedAt('type');
export function topologySettings(doc,selection,h){
 const {e}=entryOf(doc,TOPOLOGY_TYPES),[group,...rest]=selection.split('.'),key=rest.join('.');
 if(group==='materials')return materialForm(doc,e.type,key,h);
 if(group==='design')return h.form('data-solid-design',W.design,Object.entries(DESIGN).map(([k,preset])=>h.input(k,W[k],shownValue(e[k]),
  preset===null?'':` placeholder="${h.esc(words('default_value',{value:preset}))}"`)).join('')+planeSelect(e,h))+h.refusedAt('design');
 if(group==='boundaries'){const s=conditionOf(doc,key);
  return h.form(`data-solid-boundary="${h.esc(key)}"`,`${W.boundaries}: ${key}`,h.select('held',W.support,[['',W.held_none],['x',W.held_x],['y',W.held_y],['xy',W.held_xy]],s.held)+
   h.input('t0',W.traction_x,s.traction[0])+h.input('t1',W.traction_y,s.traction[1]))+h.refusedAt(`boundaries.${key}`);}
 if(group==='body_force'){const b=shownPair(e.body_force_density);
  return h.form('data-solid-body',W.body_force,h.input('c0',W.component_x,b[0])+h.input('c1',W.component_y,b[1]))+h.refusedAt('body_force');}
 return group==='element_size'?sizeForm(doc,h):typeNote(h);
}
export function cellSettings(doc,selection,h){
 const {e}=entryOf(doc,CELL_TYPES),[group,...rest]=selection.split('.');
 if(group==='materials')return materialForm(doc,e.type,rest.join('.'),h);
 if(group==='cell')return h.form('data-solid-cell',W.cell,choice(h,'cell',W.cell,[['whole',W.cell_whole],['mirrored_quarter',W.cell_mirrored_quarter]],e.cell)+
  (e.type===ELASTIC?planeSelect(e,h):''))+h.refusedAt('cell');
 return group==='element_size'?sizeForm(doc,h):typeNote(h);
}
/** Bind the settings forms: edit(fn) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();if(!unchangedForm(f))fn(f,Object.fromEntries(new FormData(f)));});
 on('[data-solid-material]',(f,d)=>edit(x=>setMaterial(x,f.dataset.solidMaterial,d)));
 on('[data-solid-design]',(f,d)=>edit(x=>setDesign(x,d)));
 on('[data-solid-boundary]',(f,d)=>edit(x=>setBoundary(x,f.dataset.solidBoundary,{held:d.held,traction:[d.t0,d.t1]})));
 on('[data-solid-body]',(f,d)=>edit(x=>setBodyForce(x,[d.c0,d.c1])));
 on('[data-solid-cell]',(f,d)=>edit(x=>setCell(x,d)));
 on('[data-solid-size]',(f,d)=>edit(x=>setElementSize(x,d.element_size)));
}

/** The adapters as the shell registers them. */
const common={words:STRINGS,kindWords,rowOfPath,bindSettingsOf,checkLines:()=>[]};
export const TOPOLOGY_ADAPTER=Object.freeze({...common,meshLines:'off',id:'topology2d',title:W.topology_title,types:TOPOLOGY_TYPES,examplesUrl:'/static/physics2d-topology-examples.json',
 entryOf:doc=>entryOf(doc,TOPOLOGY_TYPES),treeRows:topologyRows,settingsOf:topologySettings});
export const HOMOGENIZATION_ADAPTER=Object.freeze({...common,meshLines:'on',id:'homogenization2d',title:W.homogenization_title,types:CELL_TYPES,examplesUrl:'/static/physics2d-homogenization-examples.json',
 entryOf:doc=>entryOf(doc,CELL_TYPES),treeRows:cellRows,settingsOf:cellSettings});
