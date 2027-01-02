// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the conjugate heat adapter (server side physics2d_conjugate.py): thermal.conjugate2d, heat in solids
// cooled by a fluid whose flow the same document solves. Its setters change values only (shapes are edited in the
// document) and refuse in named words before the document changes: each material's conductivity and, for a fluid,
// its viscosity, density and volumetric heat capacity; per boundary its flow condition (a prescribed velocity, a
// traction or neither) and its heat condition (a temperature, an inward flux, convection or insulated); the heat
// source of each region; the flow model, the temperature's element order and stabilization; the element size.
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).
import {writtenNumber} from './workspace-number.mjs';
import {inSi,unitsOf} from './workspace-units.mjs';
import {addWords} from './workspace-cad-ko.mjs';

import {W as FLOW_WORDS,isProfile,profileText,shownPair} from './workspace-physics2d-flow.mjs';
export const ID='conjugate2d';
export const CONJUGATE='thermal.conjugate2d';
export const TYPES=Object.freeze([CONJUGATE]);
export const EXAMPLES_URL='/static/physics2d-conjugate-examples.json';
export const FLOW_MODELS=Object.freeze(['flow.navier_stokes2d','flow.stokes2d']);
export const INTERFACE='interface';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Conjugate heat (solid and fluid)',kind:'Conjugate heat transfer',
  flow_model:'Flow model',navier_stokes:'Navier–Stokes',stokes:'Stokes',materials:'Materials',fluid:'fluid',solid:'solid',
  thermal_conductivity:'Thermal conductivity k',dynamic_viscosity:'Dynamic viscosity μ',mass_density:'Mass density ρ',
  volumetric_heat_capacity:'Volumetric heat capacity ρc',flow_boundaries:'Flow',heat_boundaries:'Heat',source:'Heat source',
  velocity:'Prescribed velocity',traction:'Traction',free:'Stress-free (traction 0)',wall_default:'no condition',
  temperature:'Temperature',flux:'Inward heat flux',convection:'Convection',insulated:'Insulated (no flux)',
  heat_transfer_coefficient:'h',ambient_temperature:'Ambient T',condition:'Condition',none:'none',
  element_order:'Temperature element order',stabilization:'Stabilization',supg:'SUPG',no_stabilization:'none',
  element_size:'Element size',component_x:'x',component_y:'y',
  fluid_needs:'A fluid (a material with dynamic viscosity) also gives its volumetric heat capacity.',
  ns_needs_density:'Navier–Stokes reads each fluid\'s mass density; set it in Materials.',
  no_inlet:'Name at least one boundary with a prescribed velocity (a wall is 0, 0 m/s).',
  interface_name:'interface is the fluid–solid wall the kind adds; it has no conditions of its own.',
  order_values:'The element order is 1 or 2.',stabilization_values:'The stabilization is none or supg.',
  model_values:'The flow model is flow.navier_stokes2d or flow.stokes2d.',
  only_fluid:'{material} is the only fluid the regions use: thermal.conjugate2d needs a fluid region (a material with dynamic viscosity). Give another region\'s material a dynamic viscosity first, or keep the dynamic viscosity of {material}.',
  only_anchor:'{boundary} holds the only prescribed temperature or positive convection: a steady conjugate heat document needs one somewhere, and where fluid enters, that inlet needs its temperature. Give another boundary a temperature or a convection first, or keep the condition of {boundary}.'}),
 ko:Object.freeze({title:'고체·유체 열전달',kind:'고체·유체 열전달',
  flow_model:'유동 모델',navier_stokes:'나비에–스토크스',stokes:'스토크스',materials:'재료',fluid:'유체',solid:'고체',
  thermal_conductivity:'열전도율 k',dynamic_viscosity:'점성 계수 μ',mass_density:'밀도 ρ',
  volumetric_heat_capacity:'체적 열용량 ρc',flow_boundaries:'유동',heat_boundaries:'열',source:'발열',
  velocity:'지정 속도',traction:'견인력',free:'응력 없음(견인력 0)',wall_default:'조건 없음',
  temperature:'온도',flux:'들어오는 열유속',convection:'대류',insulated:'단열(열유속 없음)',
  heat_transfer_coefficient:'h',ambient_temperature:'주위 온도',condition:'조건',none:'없음',
  element_order:'온도 요소 차수',stabilization:'안정화',supg:'SUPG',no_stabilization:'없음',
  element_size:'요소 크기',component_x:'x',component_y:'y',
  fluid_needs:'유체(점성 계수가 있는 재료)는 체적 열용량도 줍니다.',
  ns_needs_density:'나비에–스토크스는 각 유체의 밀도를 읽습니다. 재료에서 정하세요.',
  no_inlet:'속도를 지정한 경계를 하나 이상 정하세요(벽은 0, 0 m/s).',
  interface_name:'interface는 이 종류가 더하는 유체–고체 벽이라 조건을 따로 갖지 않습니다.',
  order_values:'요소 차수는 1 또는 2입니다.',stabilization_values:'안정화는 none 또는 supg입니다.',
  model_values:'유동 모델은 flow.navier_stokes2d 또는 flow.stokes2d입니다.',
  only_fluid:'{material}은(는) 영역이 쓰는 유일한 유체입니다. thermal.conjugate2d에는 유체 영역(점성 계수가 있는 재료)이 필요합니다. 먼저 다른 영역의 재료에 점성 계수를 주거나, {material}의 점성 계수를 그대로 두세요.',
  only_anchor:'{boundary}에만 지정 온도나 양의 대류가 있습니다. 정상 공액 열전달 문서에는 어딘가에 그것이 하나 있어야 하고, 유체가 들어오는 곳에서는 그 입구의 온도가 필요합니다. 먼저 다른 경계에 온도나 대류를 주거나, {boundary}의 조건을 그대로 두세요.'}),
});
export const W=STRINGS.en;
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
// the refusals with a name in them: the language switch is taught their Korean on this page
const TAUGHT=['only_fluid','only_anchor'];
const pick=(keys,o)=>Object.fromEntries(keys.map(k=>[k,o[k]]));
addWords(pick(TAUGHT,STRINGS.en),pick(TAUGHT,STRINGS.ko),'physics2d');
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A conjugate heat document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The conjugate heat adapter runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>kind===CONJUGATE?W.kind:kind;
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components||{});if(c.length!==1)fail('A 2D conjugate heat document has one geometry component.');return c[0];};
export const modelWords=m=>m==='flow.stokes2d'?W.stokes:W.navier_stokes;
const flowOf=e=>isObject(e.flow)?e.flow:fail('The conjugate heat entry has a flow block.');
export const modelOf=e=>flowOf(e).model??FLOW_MODELS[0];
export const isFluid=m=>isObject(m)&&m.dynamic_viscosity!==undefined;

// the reader's spellings, the first the default
export const UNITS=Object.freeze({
 conductivity:unitsOf(['thermal_conductivity'],['W/(m K)']),heat_capacity:unitsOf(['volumetric_heat_capacity'],['J/(m^3 K)']),
 viscosity:{...unitsOf(['dynamic_viscosity'],['Pa s']),'Pa*s':1},density:unitsOf(['mass_density'],['kg/m^3','g/cm^3']),velocity:unitsOf(['prescribed_velocity'],['m/s','mm/s']),
 stress:unitsOf(['traction'],['Pa','kPa','MPa']),temperature:unitsOf(['temperature'],['K']),heat_flux:unitsOf(['inward_heat_flux'],['W/m^2']),
 film:unitsOf(['heat_transfer_coefficient'],['W/(m^2 K)']),source:unitsOf(['heat_source_density'],['W/m^3']),length:unitsOf(['element_size'],['m','mm','cm'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 const si=u==='degC'?inSi(v,u):v*units[u];
 if(sign==='positive'&&!(si>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);
 if(sign==='nonnegative'&&!(si>=0))fail(`${what[0].toUpperCase()+what.slice(1)} must be 0 or above.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si};
}
/** The typed vector; the document's own `was` when its two texts were not changed. */
const vector=(raw,kind,what,was)=>{
 if(!Array.isArray(raw)||raw.length!==2)fail(`${what[0].toUpperCase()+what.slice(1)} has two components.`);
 if(was!==undefined&&JSON.stringify(raw.map(String))===JSON.stringify(shownPair(was)))return was;
 return raw.map((c,i)=>quantity(c,kind,`${what}'s ${i?'second':'first'} component`).text);
};
const blank=v=>v===null||v===undefined||String(v).trim()==='';

/** The materials the regions use: the background's and each feature's. */
const usedMaterials=doc=>{const c=componentOf(doc);return [...new Set([c.background?.material,...(c.features||[]).map(f=>f?.material)].filter(m=>typeof m==='string'&&m))];};
/** A material's values: k always; for a fluid (one with dynamic viscosity) μ, ρ (Navier–Stokes needs it) and ρc. A
 * blank viscosity makes the material a solid (its fluid values are dropped); not the last fluid the regions use (the
 * kind needs a fluid region). */
export function setMaterial(doc,material,{thermal_conductivity,dynamic_viscosity=undefined,mass_density=undefined,volumetric_heat_capacity=undefined}){
 const out=copy(doc),m=out.materials?.[material];if(!isObject(m))fail(`No material named ${material}.`);
 m.thermal_conductivity=quantity(thermal_conductivity,'conductivity','the thermal conductivity',{sign:'positive'}).text;
 if(dynamic_viscosity===undefined)return out;
 if(blank(dynamic_viscosity)){
  const used=usedMaterials(out);
  if(isFluid(m)&&used.includes(material)&&!used.some(n=>n!==material&&isFluid(out.materials?.[n])))fail(words('only_fluid',{material}));
  for(const k of ['dynamic_viscosity','mass_density','volumetric_heat_capacity'])delete m[k];return out;}
 m.dynamic_viscosity=quantity(dynamic_viscosity,'viscosity','the dynamic viscosity',{sign:'positive'}).text;
 if(blank(volumetric_heat_capacity))fail(W.fluid_needs);
 m.volumetric_heat_capacity=quantity(volumetric_heat_capacity,'heat_capacity','the volumetric heat capacity',{sign:'positive'}).text;
 if(blank(mass_density)){if(modelOf(entryOf(out).e)==='flow.navier_stokes2d')fail(W.ns_needs_density);delete m.mass_density;}
 else m.mass_density=quantity(mass_density,'density','the mass density',{sign:'positive'}).text;
 return out;
}
const FLOW_KEYS=['prescribed_velocity','traction'];
const HEAT_KEYS=['prescribed_temperature','inward_heat_flux','convection'];
const dropKey=(o,k,name)=>{if(o[k]&&name in o[k]){delete o[k][name];if(!Object.keys(o[k]).length)delete o[k];}};
const checkName=name=>{if(typeof name!=='string'||!name)fail('Name the boundary.');if(name===INTERFACE)fail(W.interface_name);};
/** A boundary's flow condition: {condition: 'velocity'|'traction'|'free', value: [c1, c2]}; the name leaves its other
 * flow key. The last prescribed velocity cannot be removed (the kind needs one). */
export function setFlowBoundary(doc,name,{condition,value}){
 checkName(name);
 const out=copy(doc),{e}=entryOf(out),f=flowOf(e);
 if(condition==='free'){dropKey(f,'traction',name);
  if(f.prescribed_velocity&&name in f.prescribed_velocity&&Object.keys(f.prescribed_velocity).length===1)fail(W.no_inlet);
  dropKey(f,'prescribed_velocity',name);return out;}
 const key=condition==='velocity'?'prescribed_velocity':condition==='traction'?'traction':fail('A boundary\'s flow has a prescribed velocity, a traction or neither (stress-free).');
 if(condition==='velocity'&&isProfile(f[key]?.[name])&&value.every(c=>String(c??'').trim()===''))return out;   // the form as it was shown
 const v=vector(value,condition==='velocity'?'velocity':'stress',condition==='velocity'?'the velocity':'the traction',f[key]?.[name]);
 const other=FLOW_KEYS.find(k=>k!==key);
 if(other==='prescribed_velocity'&&f.prescribed_velocity&&name in f.prescribed_velocity&&Object.keys(f.prescribed_velocity).length===1)fail(W.no_inlet);
 dropKey(f,other,name);
 (f[key]??={})[name]=v;
 return out;
}
/** The boundaries that anchor the temperature of a steady document: a prescribed temperature, or a convection whose
 * coefficient is above 0 (one that cannot be read counts, so as not to refuse what the reader may take); a radiation
 * or natural convection key the page does not edit counts as well. */
const OTHER_ANCHORS=['radiation','natural_convection','enclosure_radiation'];
const anchorsOf=e=>[...Object.keys(isObject(e.prescribed_temperature)?e.prescribed_temperature:{}),
 ...OTHER_ANCHORS.flatMap(k=>isObject(e[k])?Object.keys(e[k]).map(n=>`${k}.${n}`):[]),
 ...Object.entries(isObject(e.convection)?e.convection:{}).filter(([,c])=>{const m=QNUM.exec(String(c?.heat_transfer_coefficient??''));return !m||Number(m[1])>0;}).map(([n])=>n)];
/** A boundary's heat condition: {condition: 'temperature'|'flux'|'convection'|'insulated', value, h, ambient}. The
 * only temperature anchor (a prescribed temperature or a positive convection) cannot be taken away. */
export function setHeatBoundary(doc,name,{condition,value=null,h=null,ambient=null}){
 const out=heatBoundary(doc,name,{condition,value,h,ambient}),was=entryOf(doc).e,now=entryOf(out).e;
 // the same condition, written as the document wrote it: the document as it is (its key order too)
 const same=HEAT_KEYS.every(k=>JSON.stringify(was[k]?.[name])===JSON.stringify(now[k]?.[name]));
 if(same)return copy(doc);
 const anchors=anchorsOf(was);
 if(anchors.length&&anchors.every(n=>n===name)&&!anchorsOf(now).length){
  fail(words('only_anchor',{boundary:name}));}
 return out;
}
function heatBoundary(doc,name,{condition,value,h,ambient}){
 checkName(name);
 const out=copy(doc),{e}=entryOf(out);
 for(const k of HEAT_KEYS)dropKey(e,k,name);
 if(condition==='insulated')return out;
 if(condition==='temperature')(e.prescribed_temperature??={})[name]=quantity(value,'temperature','the temperature',{sign:'positive'}).text;
 else if(condition==='flux')(e.inward_heat_flux??={})[name]=quantity(value,'heat_flux','the inward heat flux').text;
 else if(condition==='convection')(e.convection??={})[name]={heat_transfer_coefficient:quantity(h,'film','the heat transfer coefficient',{sign:'positive'}).text,
  ambient_temperature:quantity(ambient,'temperature','the ambient temperature',{sign:'positive'}).text};
 else fail('A boundary\'s heat condition is a temperature, an inward flux, convection or insulated.');
 return out;
}
/** A region's heat source density; blank removes it. */
export function setSource(doc,region,raw){
 if(typeof region!=='string'||!region)fail('Name the region.');
 const out=copy(doc),{e}=entryOf(out);
 if(!isObject(e.heat_source_density)&&e.heat_source_density!==undefined){
  const all=e.heat_source_density;e.heat_source_density=Object.fromEntries(regionNames(out).map(r=>[r,all]));}
 if(blank(raw)){if(e.heat_source_density)delete e.heat_source_density[region];if(e.heat_source_density&&!Object.keys(e.heat_source_density).length)delete e.heat_source_density;return out;}
 (e.heat_source_density??={})[region]=quantity(raw,'source','the heat source density').text;
 return out;
}
export function setFlowModel(doc,model){
 if(!FLOW_MODELS.includes(model))fail(W.model_values);
 const out=copy(doc),{e}=entryOf(out),f=flowOf(e);
 if(model==='flow.navier_stokes2d')for(const [n,m] of Object.entries(out.materials||{}))if(isFluid(m)&&m.mass_density===undefined)fail(`${W.ns_needs_density} (${n})`);
 f.model=model;return out;
}
export function setElementOrder(doc,order){
 const k=Number(order);if(k!==1&&k!==2)fail(W.order_values);
 if(entryOf(doc).e.element_order===undefined&&k===2)return copy(doc);   // the default the form showed: nothing written
 const out=copy(doc),{e}=entryOf(out);e.element_order=k;return out;
}
export function setStabilization(doc,value){
 if(!['none','supg'].includes(value))fail(W.stabilization_values);
 if(entryOf(doc).e.stabilization===undefined&&value==='supg')return copy(doc);   // the default the form showed
 const out=copy(doc),{e}=entryOf(out);e.stabilization=value;return out;
}
export function setElementSize(doc,raw){
 const out=copy(doc);(out.mesh??={}).element_size=quantity(raw,'length','the element size',{sign:'positive'}).text;return out;
}
export const setType=(doc,type)=>{if(!TYPES.includes(type))fail(`The conjugate heat type is ${CONJUGATE}.`);return copy(doc);};

/** The region names: the background and each named feature with a material. */
export function regionNames(doc){
 const c=componentOf(doc),out=[];
 if(c.background?.material)out.push('background');
 for(const f of c.features||[])if(f?.name&&f.material&&!out.includes(f.name))out.push(f.name);
 return out;
}
/** The boundary names the page offers: those of the document, the domain's sides and a run's mesh (not interface). */
export function boundaryNames(doc,record=null){
 const {e}=entryOf(doc),f=flowOf(e),names=new Set();
 for(const k of FLOW_KEYS)for(const n of Object.keys(f[k]||{}))names.add(n);
 for(const k of HEAT_KEYS)for(const n of Object.keys(e[k]||{}))names.add(n);
 for(const n of Object.keys(record?.mesh?.boundary||{}))if(n!==INTERFACE)names.add(n);
 if(!record)for(const n of ['left','right','bottom','top'])names.add(n);
 return [...names];
}
export function flowConditionOf(doc,name){
 const f=flowOf(entryOf(doc).e);
 if(f.prescribed_velocity&&name in f.prescribed_velocity)return {condition:'velocity',value:isProfile(f.prescribed_velocity[name])?f.prescribed_velocity[name]:shownPair(f.prescribed_velocity[name])};
 if(f.traction&&name in f.traction)return {condition:'traction',value:shownPair(f.traction[name])};
 return {condition:'free',value:null};
}
export function heatConditionOf(doc,name){
 const {e}=entryOf(doc);
 if(e.prescribed_temperature&&name in e.prescribed_temperature)return {condition:'temperature',value:e.prescribed_temperature[name]};
 if(e.inward_heat_flux&&name in e.inward_heat_flux)return {condition:'flux',value:e.inward_heat_flux[name]};
 if(e.convection&&name in e.convection)return {condition:'convection',h:e.convection[name].heat_transfer_coefficient,ambient:e.convection[name].ambient_temperature};
 return {condition:'insulated'};
}
const sourceOf=(e,r)=>isObject(e.heat_source_density)?e.heat_source_density[r]:e.heat_source_density;
const heatText=s=>s.condition==='temperature'?`${W.temperature} ${s.value}`:s.condition==='flux'?`${W.flux} ${s.value}`:
 s.condition==='convection'?`${W.convection} (h ${s.h}, T∞ ${s.ambient})`:W.insulated;

/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null,record=null){
 const {name,e}=entryOf(doc),rows=[['flow_model',W.flow_model,modelWords(modelOf(e))]];
 const mark=path=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
 for(const [m,v] of Object.entries(doc.materials||{}))rows.push([`materials.${m}`,`${W.materials}: ${m} (${isFluid(v)?W.fluid:W.solid})`,
  `k ${v.thermal_conductivity??'—'}`+(isFluid(v)?`, μ ${v.dynamic_viscosity}${v.mass_density?`, ρ ${v.mass_density}`:''}, ρc ${v.volumetric_heat_capacity??'—'}`:'')+mark(`materials.${m}`)]);
 for(const b of boundaryNames(doc,record)){
  const s=flowConditionOf(doc,b);
  rows.push([`flow.${b}`,`${W.flow_boundaries}: ${b}`,(s.condition==='free'?W.free:`${s.condition==='velocity'?W.velocity:W.traction} ${isProfile(s.value)?`(${profileText(s.value)})`:`(x ${s.value[0]}, y ${s.value[1]})`}`)+
   mark(`physics.${name}.flow.prescribed_velocity.${b}`)+mark(`physics.${name}.flow.traction.${b}`)]);
  rows.push([`heat.${b}`,`${W.heat_boundaries}: ${b}`,heatText(heatConditionOf(doc,b))+HEAT_KEYS.map(k=>mark(`physics.${name}.${k}.${b}`)).join('')]);
 }
 for(const r of regionNames(doc)){const v=sourceOf(e,r);rows.push([`source.${r}`,`${W.source}: ${r}`,(v??W.none)+mark(`physics.${name}.heat_source_density`)]);}
 rows.push(['element_order',W.element_order,`P${e.element_order??2}`]);
 rows.push(['stabilization',W.stabilization,(e.stabilization??'supg')==='supg'?W.supg:W.no_stabilization]);
 rows.push(['element_size',W.element_size,String(doc.mesh?.element_size??'—')+mark('mesh')]);
 return rows;
}

/** The tree row a refusal's or warning's path names (the refusal is shown at that row's settings). */
export function rowOfPath(doc,path){
 const p=String(path??''),parts=p.split('.').map(x=>x.replace(/\[.*$/,''));
 if(parts[0]==='materials'&&parts[1])return `materials.${parts[1]}`;
 if(parts[0]==='mesh')return 'element_size';
 if(parts[0]==='physics'){
  const key=parts[2]??'';
  if(key==='flow'){
   if((parts[3]==='prescribed_velocity'||parts[3]==='traction')&&parts[4])return `flow.${parts[4]}`;
   if(parts[3]==='prescribed_velocity'){const first=Object.keys(flowOf(entryOf(doc).e).prescribed_velocity||{})[0];if(first)return `flow.${first}`;}
   return 'flow_model';
  }
  if(HEAT_KEYS.includes(key)){
   if(parts[3])return `heat.${parts[3]}`;
   // without a name (an inlet without a temperature): the first prescribed velocity without a prescribed temperature
   const {e}=entryOf(doc),given=e.prescribed_temperature||{};
   const inlet=Object.keys(flowOf(e).prescribed_velocity||{}).find(n=>!(n in given))??boundaryNames(doc)[0];
   return inlet?`heat.${inlet}`:'flow_model';
  }
  if(key==='heat_source_density'){const r=parts[3]??regionNames(doc)[0];return r?`source.${r}`:'flow_model';}
  if(key==='element_order')return 'element_order';
  if(key==='stabilization')return 'stabilization';
 }
 return 'flow_model';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h,record=null){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(group==='flow_model')out.push(h.form('data-cj-model',W.flow_model,h.select('model',W.flow_model,FLOW_MODELS.map(m=>[m,modelWords(m)]),modelOf(e)))+h.refusedAt('flow_model'));
 else if(group==='materials'){const m=doc.materials?.[key]??{},fluid=isFluid(m);
  out.push(h.form(`data-cj-material="${h.esc(key)}"`,`${W.materials}: ${key}`,h.input('thermal_conductivity',W.thermal_conductivity,m.thermal_conductivity)+
   (fluid?h.input('dynamic_viscosity',W.dynamic_viscosity,m.dynamic_viscosity)+h.input('mass_density',W.mass_density,m.mass_density??'')+
    h.input('volumetric_heat_capacity',W.volumetric_heat_capacity,m.volumetric_heat_capacity??''):''))+h.refusedAt(`materials.${key}`));}
 else if(group==='flow'){const s=flowConditionOf(doc,key),given=isProfile(s.value),v=given?['','']:s.value??['',''];
  if(given)out.push(`<p>${h.esc(profileText(s.value))}. ${h.esc(FLOW_WORDS.profile_note)}</p>`);
  out.push(h.form(`data-cj-flow="${h.esc(key)}"`,`${W.flow_boundaries}: ${key}`,h.select('condition',W.condition,
   [['velocity',W.velocity],['traction',W.traction],['free',W.free]],s.condition)+h.input('c0','x',v[0])+h.input('c1','y',v[1]))+h.refusedAt(`flow.${key}`));}
 else if(group==='heat'){const s=heatConditionOf(doc,key);
  out.push(h.form(`data-cj-heat="${h.esc(key)}"`,`${W.heat_boundaries}: ${key}`,h.select('condition',W.condition,
   [['temperature',W.temperature],['flux',W.flux],['convection',W.convection],['insulated',W.insulated]],s.condition)+
   h.input('value',`${W.temperature} / ${W.flux}`,s.value??'')+h.input('h',W.heat_transfer_coefficient,s.h??'')+h.input('ambient',W.ambient_temperature,s.ambient??''))+h.refusedAt(`heat.${key}`));}
 else if(group==='source')out.push(h.form(`data-cj-source="${h.esc(key)}"`,`${W.source}: ${key}`,h.input('source',W.source,sourceOf(e,key)??''))+h.refusedAt(`source.${key}`));
 else if(group==='element_order')out.push(h.form('data-cj-order',W.element_order,h.select('order',W.element_order,[['1','P1'],['2','P2']],String(e.element_order??2)))+h.refusedAt('element_order'));
 else if(group==='stabilization')out.push(h.form('data-cj-stabilization',W.stabilization,h.select('stabilization',W.stabilization,[['supg',W.supg],['none',W.no_stabilization]],e.stabilization??'supg'))+h.refusedAt('stabilization'));
 else if(group==='element_size')out.push(h.form('data-cj-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('element_size'));
 return out.join('');
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-cj-model]',(f,d)=>edit(x=>setFlowModel(x,d.get('model'))));
 on('[data-cj-material]',(f,d)=>edit(x=>setMaterial(x,f.dataset.cjMaterial,{thermal_conductivity:d.get('thermal_conductivity'),
  ...(d.has('dynamic_viscosity')?{dynamic_viscosity:d.get('dynamic_viscosity'),mass_density:d.get('mass_density'),volumetric_heat_capacity:d.get('volumetric_heat_capacity')}:{})})));
 on('[data-cj-flow]',(f,d)=>edit(x=>setFlowBoundary(x,f.dataset.cjFlow,{condition:d.get('condition'),value:[d.get('c0'),d.get('c1')]})));
 on('[data-cj-heat]',(f,d)=>edit(x=>setHeatBoundary(x,f.dataset.cjHeat,{condition:d.get('condition'),value:d.get('value'),h:d.get('h'),ambient:d.get('ambient')})));
 on('[data-cj-source]',(f,d)=>edit(x=>setSource(x,f.dataset.cjSource,d.get('source'))));
 on('[data-cj-order]',(f,d)=>edit(x=>setElementOrder(x,d.get('order'))));
 on('[data-cj-stabilization]',(f,d)=>edit(x=>setStabilization(x,d.get('stabilization'))));
 on('[data-cj-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const CONJUGATE_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType});
