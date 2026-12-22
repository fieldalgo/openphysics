// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the porous-media adapter (server side physics2d_porous.py): flow.darcy2d, steady Darcy flow, and
// flow.darcy_transient2d, Darcy flow with storage in time (its storage coefficient, initial pore pressure, time
// integration and study times; a type is opened from its shipped example, not converted). Its
// setters change values only (shapes are edited in the document) and refuse in named words before the document
// changes. A document has one of two forms: named regions (geometry.components), whose properties are in
// materials.<m>, or a rectangle (geometry.domain with mesh.subdivision_count), whose properties are on the physics
// entry. The setters edit an isotropic permeability and the viscosity where the form keeps them, each boundary's
// condition (a pore pressure, an inward volumetric flux or impermeable), the fluid source of each region, the element
// order, and the element size or the subdivision count. A tensor permeability (a tagged array {unit, values: [k_xx,
// k_yy, k_xy]}), a time table and gravity are shown and kept as written; the page does not edit them. The unit spellings accepted are the reader's
// own (each is checked against Document.validate by the tests).

export const ID='porous2d';
export const DARCY='flow.darcy2d',TRANSIENT='flow.darcy_transient2d';
export const TYPES=Object.freeze([DARCY,TRANSIENT]);
export const SCHEMES=Object.freeze(['bdf2','backward_euler']);
export const EXAMPLES_URL='/static/physics2d-porous-examples.json';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Porous media (Darcy flow)',kind_darcy:'Darcy flow (steady)',kind_transient:'Darcy flow in time (storage)',
  storage:'Storage coefficient S',initial:'Initial pore pressure',integration:'Time integration',bdf2:'BDF2',backward_euler:'Backward Euler',
  times:'Study times',end_time:'End time',time_steps:'Time steps',uneven:'uneven times are edited in the document',
  materials:'Materials',medium:'Medium',permeability:'Permeability k',dynamic_viscosity:'Dynamic viscosity μ',
  boundaries:'Boundaries',condition:'Condition',pressure:'Pore pressure',flux:'Inward volumetric flux',impermeable:'Impermeable (no flow)',
  source:'Fluid source',gravity:'Gravity',none:'none',element_order:'Pressure element order',element_size:'Element size',
  subdivisions:'Subdivisions (nx, ny)',tensor:'a tensor permeability is edited in the document',
  table:'a time table is edited in the document',value:'Value'}),
 ko:Object.freeze({title:'다공성 매질(다르시 유동)',kind_darcy:'다르시 유동(정상)',kind_transient:'시간에 따른 다르시 유동(저류)',
  storage:'저류 계수 S',initial:'초기 간극 수압',integration:'시간 적분',bdf2:'BDF2',backward_euler:'후진 오일러',
  times:'해석 시간',end_time:'끝 시간',time_steps:'시간 걸음 수',uneven:'고르지 않은 시간은 문서에서 고칩니다',
  materials:'재료',medium:'매질',permeability:'투과도 k',dynamic_viscosity:'점성 계수 μ',
  boundaries:'경계',condition:'조건',pressure:'간극 수압',flux:'들어오는 체적 유속',impermeable:'불투수(흐름 없음)',
  source:'유체 원천',gravity:'중력',none:'없음',element_order:'압력 요소 차수',element_size:'요소 크기',
  subdivisions:'분할 수(nx, ny)',tensor:'텐서 투과도는 문서에서 고칩니다',
  table:'시간 표는 문서에서 고칩니다',value:'값'}),
});
export const W=STRINGS.en;
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A porous-media document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The porous-media adapter runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>({[DARCY]:W.kind_darcy,[TRANSIENT]:W.kind_transient})[kind]??kind;
const isTransient=e=>e.type===TRANSIENT;
/** Whether the document is a rectangle (properties on the entry) rather than named regions. */
export const isRectangle=doc=>!isObject(doc?.geometry?.components);
const componentOf=doc=>{const c=Object.values(doc.geometry.components);if(c.length!==1)fail('A 2D porous-media document has one geometry component.');return c[0];};

// the reader's spellings, the first the default
export const UNITS=Object.freeze({
 permeability:{'m^2':1},viscosity:{'Pa s':1,'Pa*s':1},pressure:{Pa:1,kPa:1e3,MPa:1e6},flux:{'m/s':1},
 source:{'1/s':1},length:{m:1,mm:1e-3,cm:1e-2},storage:{'1/Pa':1},time:{s:1}});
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
 return {text:`${m[1]} ${u}`,si:v*units[u]};
}
const blank=v=>v===null||v===undefined||String(v).trim()==='';
const isTensor=v=>isObject(v)&&Array.isArray(v.values)&&v.waveform===undefined;
const shownValue=v=>Array.isArray(v)?`[${v.join(', ')}]`:isTensor(v)?`[${v.values.join(', ')}] ${v.unit??''}`.trim():
 isObject(v)?(v.waveform==='table'?W.table:JSON.stringify(v)):String(v??'—');

/** Where a medium's properties live: the entry (a rectangle) or materials.<m>; the media the page lists. */
export function media(doc){
 if(isRectangle(doc))return [{key:'entry',name:W.medium}];
 return Object.keys(doc.materials||{}).map(m=>({key:m,name:m}));
}
const holderOf=(doc,key)=>key==='entry'?entryOf(doc).e:(isObject(doc.materials?.[key])?doc.materials[key]:fail(`No material named ${key}.`));
/** A medium's isotropic permeability, viscosity and, in time, storage coefficient (a tensor permeability is kept). */
export function setMedium(doc,key,{permeability,dynamic_viscosity,storage_coefficient=undefined}){
 const out=copy(doc),h=holderOf(out,key);
 if(storage_coefficient!==undefined){
  if(!isTransient(entryOf(out).e))fail('A steady Darcy document has no storage coefficient.');
  h.storage_coefficient=quantity(storage_coefficient,'storage','the storage coefficient',{sign:'positive'}).text;}
 if(isTensor(h.permeability)){if(String(permeability)!==shownValue(h.permeability))fail(`The permeability is a tensor: ${W.tensor}.`);}
 else h.permeability=quantity(permeability,'permeability','the permeability',{sign:'positive'}).text;
 h.dynamic_viscosity=quantity(dynamic_viscosity,'viscosity','the dynamic viscosity',{sign:'positive'}).text;
 return out;
}
const BOUNDARY_KEYS=['prescribed_pore_pressure','inward_volumetric_flux'];
const dropKey=(o,k,name)=>{if(o[k]&&name in o[k]){delete o[k][name];if(!Object.keys(o[k]).length)delete o[k];}};
/** A boundary's condition: {condition: 'pressure'|'flux'|'impermeable', value}; a time table stays as written. A name
 * that keeps its key keeps its place in the key's order (where names share a point, the order is the document's). */
export function setBoundary(doc,name,{condition,value=null}){
 if(typeof name!=='string'||!name)fail('Name the boundary.');
 const out=copy(doc),{e}=entryOf(out);
 const key=condition==='pressure'?'prescribed_pore_pressure':condition==='flux'?'inward_volumetric_flux':condition==='impermeable'?null:
  fail('A boundary has a pore pressure, an inward volumetric flux or neither (impermeable).');
 if(key&&e[key]&&isObject(e[key][name]))fail(`${name}: ${W.table}.`);
 const text=key==='prescribed_pore_pressure'?quantity(value,'pressure','the pore pressure').text:
  key==='inward_volumetric_flux'?quantity(value,'flux','the inward volumetric flux').text:null;
 for(const k of BOUNDARY_KEYS)if(k!==key)dropKey(e,k,name);
 if(key)(e[key]??={})[name]=text;
 return out;
}
/** A region's fluid source density (a rectangle has one, named "domain"); blank removes it. */
export function setSource(doc,region,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(isRectangle(out)){if(blank(raw))delete e.fluid_source_density;else e.fluid_source_density=quantity(raw,'source','the fluid source density').text;return out;}
 if(!regionNames(out).includes(region))fail(`No region named ${region}.`);
 if(e.fluid_source_density!==undefined&&!isObject(e.fluid_source_density)){const all=e.fluid_source_density;e.fluid_source_density=Object.fromEntries(regionNames(out).map(r=>[r,all]));}
 if(blank(raw)){dropKey(e,'fluid_source_density',region);return out;}
 (e.fluid_source_density??={})[region]=quantity(raw,'source','the fluid source density').text;
 return out;
}
/** In time: the initial pore pressure (blank: 0 Pa at the first time), the time integration and the study times. */
export function setInitialPressure(doc,raw){
 const out=copy(doc),{e}=entryOf(out);if(!isTransient(e))fail('A steady Darcy document has no initial state.');
 if(blank(raw))delete e.initial_pore_pressure;else e.initial_pore_pressure=quantity(raw,'pressure','the initial pore pressure').text;return out;
}
export function setIntegration(doc,scheme){
 if(!SCHEMES.includes(scheme))fail(`The time integration is ${SCHEMES.join(' or ')}.`);
 const out=copy(doc),{e}=entryOf(out);if(!isTransient(e))fail('A steady Darcy document has no time integration.');e.time_integration=scheme;return out;
}
/** Even study times from 0 to the end time in the given number of steps. */
export function setStudyTimes(doc,end,steps){
 const out=copy(doc);if(!isTransient(entryOf(out).e))fail('A steady Darcy document has no study times.');
 const T=quantity(end,'time','the end time',{sign:'positive'}).si,k=Number(steps);
 if(!Number.isInteger(k)||k<1||k>20000)fail('The time steps are a whole number from 1 to 20000.');
 out.study={type:'transient',time:{unit:'s',values:Array.from({length:k+1},(_,i)=>Number((T*i/k).toPrecision(15)))}};
 return out;
}
/** The study's times when they are even: {end, steps}; otherwise null. */
export function evenTimes(doc){
 const t=doc?.study?.time;if(!t||!Array.isArray(t.values)||t.values.length<2)return null;
 const v=t.values,dt=(v.at(-1)-v[0])/(v.length-1);
 if(v[0]!==0||!v.every((x,i)=>Math.abs(x-i*dt)<=1e-9*Math.abs(v.at(-1))))return null;
 return {end:`${v.at(-1)} ${t.unit}`,steps:v.length-1};
}
export function setElementOrder(doc,order){
 const k=Number(order);if(k!==1&&k!==2)fail('The element order is 1 or 2.');
 const out=copy(doc),{e}=entryOf(out);e.element_order=k;return out;
}
export function setElementSize(doc,raw){
 if(isRectangle(doc))fail('A rectangle is meshed by its subdivision count.');
 const out=copy(doc);(out.mesh??={}).element_size=quantity(raw,'length','the element size',{sign:'positive'}).text;return out;
}
export function setSubdivisions(doc,nx,ny){
 if(!isRectangle(doc))fail('A region document is meshed by its element size.');
 const v=[nx,ny].map(Number);if(!v.every(k=>Number.isInteger(k)&&k>=1))fail('The subdivision counts are whole numbers of at least 1.');
 const out=copy(doc);(out.mesh??={}).subdivision_count=v;return out;
}
export const setType=(doc,type)=>{if(!TYPES.includes(type))fail(`The porous-media types are ${TYPES.join(', ')}.`);
 if(entryOf(doc).e.type!==type)fail(`${kindWords(type)} opens from its shipped example: the two types take different keys.`);return copy(doc);};

/** The region names: the background and each named feature with a material (a rectangle: none). */
export function regionNames(doc){
 if(isRectangle(doc))return [];
 const c=componentOf(doc),out=[];
 if(c.background?.material)out.push('background');
 for(const f of c.features||[])if(f?.name&&f.material&&!out.includes(f.name))out.push(f.name);
 return out;
}
/** The boundary names the page offers: those of the document, its tags, the domain's sides and a run's mesh. */
export function boundaryNames(doc,record=null){
 const {e}=entryOf(doc),names=new Set();
 for(const k of BOUNDARY_KEYS)for(const n of Object.keys(e[k]||{}))names.add(n);
 if(!isRectangle(doc))for(const t of componentOf(doc).boundary_tags||[])if(t?.tag)names.add(t.tag);
 for(const n of Object.keys(record?.mesh?.boundary||{}))names.add(n);
 if(!record)for(const n of ['left','right','bottom','top'])names.add(n);
 return [...names];
}
export function conditionOf(doc,name){
 const {e}=entryOf(doc);
 if(e.prescribed_pore_pressure&&name in e.prescribed_pore_pressure)return {condition:'pressure',value:e.prescribed_pore_pressure[name]};
 if(e.inward_volumetric_flux&&name in e.inward_volumetric_flux)return {condition:'flux',value:e.inward_volumetric_flux[name]};
 return {condition:'impermeable',value:null};
}
const sourceOf=(e,r)=>isObject(e.fluid_source_density)?e.fluid_source_density[r]:e.fluid_source_density;

/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null,record=null){
 const {name,e}=entryOf(doc),rows=[['type',kindWords(e.type),e.type]];
 const mark=path=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
 for(const m of media(doc)){const h=holderOf(doc,m.key);
  rows.push([`media.${m.key}`,m.key==='entry'?W.medium:`${W.materials}: ${m.name}`,
   `k ${shownValue(h.permeability)}, μ ${shownValue(h.dynamic_viscosity)}`+(isTransient(e)?`, S ${shownValue(h.storage_coefficient)}`:'')+mark(m.key==='entry'?`physics.${name}.permeability`:`materials.${m.key}`)+
   (m.key==='entry'?mark(`physics.${name}.dynamic_viscosity`):'')]);}
 for(const b of boundaryNames(doc,record)){const s=conditionOf(doc,b);
  rows.push([`boundaries.${b}`,`${W.boundaries}: ${b}`,(s.condition==='impermeable'?W.impermeable:`${s.condition==='pressure'?W.pressure:W.flux} ${shownValue(s.value)}`)+
   mark(`physics.${name}.prescribed_pore_pressure.${b}`)+mark(`physics.${name}.inward_volumetric_flux.${b}`)]);}
 if(isRectangle(doc))rows.push(['source.domain',W.source,String(sourceOf(e,null)??W.none)+mark(`physics.${name}.fluid_source_density`)]);
 else for(const r of regionNames(doc))rows.push([`source.${r}`,`${W.source}: ${r}`,String(sourceOf(e,r)??W.none)+mark(`physics.${name}.fluid_source_density`)]);
 rows.push(['gravity',W.gravity,e.gravitational_acceleration?`(${e.gravitational_acceleration.join(', ')})`:W.none]);
 if(isTransient(e)){
  rows.push(['initial',W.initial,String(e.initial_pore_pressure??'0 Pa')+mark(`physics.${name}.initial_pore_pressure`)]);
  rows.push(['integration',W.integration,W[e.time_integration??'bdf2']??e.time_integration]);
  const t=doc.study?.time?.values??[],even=evenTimes(doc);
  rows.push(['times',W.times,(t.length?`${t.length} times, ${t[0]} to ${t.at(-1)} ${doc.study.time.unit}${even?'':` (${W.uneven})`}`:'—')+mark('study')]);
 }
 rows.push(['element_order',W.element_order,`P${e.element_order??1}`]);
 if(isRectangle(doc))rows.push(['mesh',W.subdivisions,`${(doc.mesh?.subdivision_count??['—','—']).join(' × ')}`+mark('mesh')]);
 else rows.push(['mesh',W.element_size,String(doc.mesh?.element_size??'—')+mark('mesh')]);
 return rows;
}

/** The tree row a refusal's path names (the refusal is shown at that row's settings). */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 if(parts[0]==='materials'&&parts[1])return `media.${parts[1]}`;
 if(parts[0]==='mesh')return 'mesh';
 if(parts[0]==='study')return 'times';
 if(parts[0]==='physics'){
  const key=parts[2]??'';
  if(['permeability','dynamic_viscosity','fluid_mass_density','storage_coefficient'].includes(key))return isRectangle(doc)?'media.entry':'type';
  if(key==='initial_pore_pressure')return 'initial';
  if(key==='time_integration')return 'integration';
  if(BOUNDARY_KEYS.includes(key)&&parts[3])return `boundaries.${parts[3]}`;
  if(key==='fluid_source_density'){if(isRectangle(doc))return 'source.domain';const r=parts[3]??regionNames(doc)[0];return r?`source.${r}`:'type';}
  if(key==='gravitational_acceleration')return 'gravity';
  if(key==='element_order')return 'element_order';
 }
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(group==='media'){const m=holderOf(doc,key),tensor=isTensor(m.permeability);
  out.push(h.form(`data-pm-medium="${h.esc(key)}"`,key==='entry'?W.medium:`${W.materials}: ${key}`,
   h.input('permeability',W.permeability,shownValue(m.permeability),tensor?' readonly':'')+h.input('dynamic_viscosity',W.dynamic_viscosity,m.dynamic_viscosity??'')+
   (isTransient(e)?h.input('storage_coefficient',W.storage,m.storage_coefficient??''):''))+
   (tensor?`<p class="note">${h.esc(W.tensor)}</p>`:'')+h.refusedAt(`media.${key}`));}
 else if(group==='boundaries'){const s=conditionOf(doc,key),table=isObject(s.value);
  out.push(h.form(`data-pm-boundary="${h.esc(key)}"`,`${W.boundaries}: ${key}`,h.select('condition',W.condition,
   [['pressure',W.pressure],['flux',W.flux],['impermeable',W.impermeable]],s.condition)+h.input('value',W.value,table?W.table:s.value??'',table?' readonly':''))+h.refusedAt(`boundaries.${key}`));}
 else if(group==='source')out.push(h.form(`data-pm-source="${h.esc(key)}"`,key==='domain'?W.source:`${W.source}: ${key}`,h.input('source',W.source,sourceOf(e,key==='domain'?null:key)??''))+h.refusedAt(`source.${key}`));
 else if(group==='element_order')out.push(h.form('data-pm-order',W.element_order,h.select('order',W.element_order,[['1','P1'],['2','P2']],String(e.element_order??1)))+h.refusedAt('element_order'));
 else if(group==='mesh'){
  if(isRectangle(doc)){const n=doc.mesh?.subdivision_count??['',''];out.push(h.form('data-pm-subdivisions',W.subdivisions,h.input('nx','nx',n[0])+h.input('ny','ny',n[1]))+h.refusedAt('mesh'));}
  else out.push(h.form('data-pm-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('mesh'));
 }
 else if(group==='initial')out.push(h.form('data-pm-initial',W.initial,h.input('initial',W.initial,e.initial_pore_pressure??''))+h.refusedAt('initial'));
 else if(group==='integration')out.push(h.form('data-pm-integration',W.integration,h.select('scheme',W.integration,SCHEMES.map(s=>[s,W[s]]),e.time_integration??'bdf2'))+h.refusedAt('integration'));
 else if(group==='times'){const even=evenTimes(doc);
  out.push(h.form('data-pm-times',W.times,h.input('end',W.end_time,even?.end??'')+h.input('steps',W.time_steps,even?.steps??''))+(even?'':`<p class="note">${h.esc(W.uneven)}</p>`)+h.refusedAt('times'));}
 else if(group==='gravity')out.push(`<p class="note">${h.esc(W.gravity)}: ${h.esc(e.gravitational_acceleration?e.gravitational_acceleration.join(', '):W.none)}</p>`);
 return out.join('');
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-pm-medium]',(f,d)=>edit(x=>setMedium(x,f.dataset.pmMedium,{permeability:d.get('permeability'),dynamic_viscosity:d.get('dynamic_viscosity'),
  ...(d.has('storage_coefficient')?{storage_coefficient:d.get('storage_coefficient')}:{})})));
 on('[data-pm-initial]',(f,d)=>edit(x=>setInitialPressure(x,d.get('initial'))));
 on('[data-pm-integration]',(f,d)=>edit(x=>setIntegration(x,d.get('scheme'))));
 on('[data-pm-times]',(f,d)=>edit(x=>setStudyTimes(x,d.get('end'),d.get('steps'))));
 on('[data-pm-boundary]',(f,d)=>edit(x=>setBoundary(x,f.dataset.pmBoundary,{condition:d.get('condition'),value:d.get('value')})));
 on('[data-pm-source]',(f,d)=>edit(x=>setSource(x,f.dataset.pmSource,d.get('source'))));
 on('[data-pm-order]',(f,d)=>edit(x=>setElementOrder(x,d.get('order'))));
 on('[data-pm-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
 on('[data-pm-subdivisions]',(f,d)=>edit(x=>setSubdivisions(x,d.get('nx'),d.get('ny'))));
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const POROUS_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true});
