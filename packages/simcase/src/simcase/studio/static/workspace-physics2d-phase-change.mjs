// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the phase-change adapter (server side physics2d_phase_change.py): thermal.phase_change2d, melting and
// freezing by the enthalpy method on a rectangle (geometry.domain with mesh.subdivision_count; the region form runs
// from Python and the command line). Its setters change values only and refuse in named words before the document
// changes: the material's solid and liquid conductivity and volumetric heat capacity, its volumetric latent heat and
// its melting temperature or solidus and liquidus; the initial temperature; per side a constant temperature, a
// constant inward heat flux, convection (h, ambient temperature) or insulated; the heat source density; the mass
// (lumped, the default, or consistent); the subdivision count; the study times as an end and a number of even steps.
// A per-time temperature table on a side, uneven study times, the material's source and the geometry are shown and
// kept as written; a change of the study times that would give a side's table another length than the study times
// is refused. The unit spellings accepted are the reader's own (each is checked against Document.validate by the
// tests). Run asks first when the check's estimate (its slow end) is above two minutes.

export const ID='phase_change2d';
export const PHASE_CHANGE='thermal.phase_change2d';
export const TYPES=Object.freeze([PHASE_CHANGE]);
export const EXAMPLES_URL='/static/physics2d-phase-change-examples.json';
export const SIDES=Object.freeze(['left','right','bottom','top']);
export const PHASES=Object.freeze(['solid','liquid']);
export const CONFIRM_ABOVE_SECONDS=120;

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Phase change (melting and freezing)',kind:'Melting and freezing (enthalpy method)',
  material:'Material',solid:'Solid',liquid:'Liquid',thermal_conductivity:'Thermal conductivity k',
  volumetric_heat_capacity:'Volumetric heat capacity ρc',latent_heat:'Volumetric latent heat L',melting:'Melting',
  isothermal:'At one temperature',mushy:'Over a range (mushy)',melting_temperature:'Melting temperature',
  solidus:'Solidus temperature',liquidus:'Liquidus temperature',initial:'Initial temperature',sides:'Side',
  condition:'Condition',temperature:'Temperature',flux:'Inward heat flux',convection:'Convection',insulated:'Insulated (no flux)',
  heat_transfer_coefficient:'h',ambient_temperature:'Ambient T',source:'Heat source density',none:'none',
  mass:'Mass',lumped:'Lumped (default)',consistent:'Consistent',subdivisions:'Subdivisions (nx, ny)',
  times:'Study times',end_time:'End time',time_steps:'Time steps',uneven:'uneven times are edited in the document',
  table:'a temperature table per study time, edited in the document',table_values:'a table of {n} values, one per study time',
  record_source:'Source of the values',estimate_range:'Estimated solve time: {low} to {high} s (an estimate from runs with one thread on one machine; the Newton iterations per step vary with the front).',
  region_form:'A region document runs from Python and the command line; the page runs the rectangle form.'}),
 ko:Object.freeze({title:'상변화(녹음과 굳음)',kind:'녹음과 굳음(엔탈피 방법)',
  material:'재료',solid:'고체',liquid:'액체',thermal_conductivity:'열전도율 k',
  volumetric_heat_capacity:'체적 열용량 ρc',latent_heat:'체적 잠열 L',melting:'녹는 조건',
  isothermal:'한 온도에서',mushy:'온도 범위에서(머시)',melting_temperature:'녹는 온도',
  solidus:'고상선 온도',liquidus:'액상선 온도',initial:'초기 온도',sides:'변',
  condition:'조건',temperature:'온도',flux:'들어오는 열유속',convection:'대류',insulated:'단열(열유속 없음)',
  heat_transfer_coefficient:'h',ambient_temperature:'주위 온도',source:'발열 밀도',none:'없음',
  mass:'질량 행렬',lumped:'집중(기본)',consistent:'일관',subdivisions:'분할 수(nx, ny)',
  times:'해석 시간',end_time:'끝 시간',time_steps:'시간 걸음 수',uneven:'고르지 않은 시간은 문서에서 고칩니다',
  table:'해석 시간마다 값을 주는 온도 표는 문서에서 고칩니다',table_values:'해석 시간마다 하나씩, 값 {n}개의 표',
  record_source:'값의 출처',estimate_range:'예상 풀이 시간: {low}–{high}초(한 기계에서 스레드 하나로 잰 실행으로 얻은 추정; 걸음마다 뉴턴 반복 수는 녹음 앞면에 따라 달라집니다).',
  region_form:'영역 문서는 Python과 명령줄에서 실행합니다. 이 페이지는 직사각형 형식을 실행합니다.'}),
});
export const W=STRINGS.en;
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
const say=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const sig=(v,n=3)=>Number(Number(v).toPrecision(n));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A phase-change document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The phase-change adapter runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>kind===PHASE_CHANGE?W.kind:kind;
/** Whether the document is the kind's region form (a geometry component with a material or features). */
export const isRegionForm=doc=>isObject(doc?.geometry?.components)&&Object.values(doc.geometry.components).some(c=>isObject(c)&&(c.background?.material||(Array.isArray(c.features)&&c.features.length)));
const materialOf=doc=>{const {e}=entryOf(doc),m=doc.materials?.[e.material];
 if(!isObject(m))fail(`The entry names the material ${JSON.stringify(e.material)}, which the document does not have.`);
 if(!isObject(m.phase_change))m.phase_change={};return m;};

// the reader's spellings, the first the default; a temperature in degC is K - 273.15
export const UNITS=Object.freeze({
 conductivity:{'W/(m K)':1,'W/(cm K)':100},heat_capacity:{'J/(m^3 K)':1,'MJ/(m^3 K)':1e6},latent:{'J/m^3':1,'MJ/m^3':1e6},
 temperature:{K:1,degC:1},heat_flux:{'W/m^2':1,'W/cm^2':1e4},film:{'W/(m^2 K)':1},source:{'W/m^3':1},time:{s:1,ms:1e-3}});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 const si=kind==='temperature'&&u==='degC'?v+273.15:v*units[u];
 const upper=what[0].toUpperCase()+what.slice(1);
 if(sign==='positive'&&!(v>0))fail(`${upper} must be above 0.`);
 if(sign==='nonnegative'&&!(v>=0))fail(`${upper} must not be negative (0 for none).`);
 if(kind==='temperature'&&!(si>0))fail(`${upper} must be above absolute zero.`);
 return {text:`${m[1]} ${u}`,si};
}
const blank=v=>v===null||v===undefined||String(v).trim()==='';
const isTable=v=>isObject(v)&&Array.isArray(v.values);
const shownValue=v=>isTable(v)?say('table_values',{n:v.values.length}):String(v??'—');
const temperatureSi=v=>quantity(v,'temperature','the temperature').si;

/** A document of the kind with its geometry only: the steps the setters fill (the shipped examples are rebuilt so). */
export function newDocument({name,geometry,material,source}){
 if(!isObject(geometry?.domain))fail('A phase-change rectangle gives geometry.domain.');
 return {openphysics:'0.3',name,geometry:copy(geometry),materials:{[material]:{source,phase_change:{}}},
  physics:{pc:{type:PHASE_CHANGE,material}},mesh:{},study:{type:'transient',time:{unit:'s',values:[0,1]}},
  results:{save_fields:true,plots:false}};
}
/** A phase's conductivity and volumetric heat capacity (each above 0). */
export function setPhase(doc,phase,{thermal_conductivity,volumetric_heat_capacity}){
 if(!PHASES.includes(phase))fail('A phase is solid or liquid.');
 const out=copy(doc),pc=materialOf(out).phase_change;
 const k=quantity(thermal_conductivity,'conductivity',`the ${phase} thermal conductivity`,{sign:'positive'}).text;
 const c=quantity(volumetric_heat_capacity,'heat_capacity',`the ${phase} volumetric heat capacity`,{sign:'positive'}).text;
 pc[phase]={...(isObject(pc[phase])?pc[phase]:{}),thermal_conductivity:k,volumetric_heat_capacity:c};
 return out;
}
/** The volumetric latent heat (0 or more). */
export function setLatentHeat(doc,raw){
 const out=copy(doc);materialOf(out).phase_change.volumetric_latent_heat=quantity(raw,'latent','the volumetric latent heat',{sign:'nonnegative'}).text;return out;
}
/** The melting: {mode: 'isothermal', melting_temperature} or {mode: 'mushy', solidus, liquidus} (solidus below
 * liquidus). */
export function setMelting(doc,{mode,melting_temperature='',solidus='',liquidus=''}){
 const out=copy(doc),pc=materialOf(out).phase_change;
 if(mode==='isothermal'){
  const t=quantity(melting_temperature,'temperature','the melting temperature').text;
  delete pc.solidus_temperature;delete pc.liquidus_temperature;pc.melting_temperature=t;return out;}
 if(mode==='mushy'){
  const s=quantity(solidus,'temperature','the solidus temperature'),l=quantity(liquidus,'temperature','the liquidus temperature');
  if(!(s.si<l.si))fail('The solidus temperature must be below the liquidus temperature (for one temperature, melt at one temperature).');
  delete pc.melting_temperature;pc.solidus_temperature=s.text;pc.liquidus_temperature=l.text;return out;}
 fail('The material melts at one temperature or over a range (solidus to liquidus).');
}
export function meltingOf(doc){
 const pc=materialOf(copy(doc)).phase_change;
 if(pc.solidus_temperature!==undefined||pc.liquidus_temperature!==undefined)return {mode:'mushy',solidus:pc.solidus_temperature??'',liquidus:pc.liquidus_temperature??''};
 return {mode:'isothermal',melting_temperature:pc.melting_temperature??''};
}
export function setInitialTemperature(doc,raw){
 const out=copy(doc),{e}=entryOf(out);e.initial_temperature=quantity(raw,'temperature','the initial temperature').text;return out;
}
const SIDE_KEYS=['prescribed_temperature','inward_heat_flux','convection'];
const dropKey=(o,k,name)=>{if(o[k]&&name in o[k]){delete o[k][name];if(!Object.keys(o[k]).length)delete o[k];}};
/** A side's condition: {condition: 'temperature'|'flux'|'convection'|'insulated', value, h, ambient}; a side with a
 * temperature table keeps it (the table is edited in the document): its form applied as shown changes nothing, and
 * another condition is refused. */
export function setSide(doc,side,{condition,value='',h='',ambient=''}){
 if(!SIDES.includes(side))fail(`A rectangle has the sides ${SIDES.join(', ')}.`);
 const out=copy(doc),{e}=entryOf(out);
 if(isTable(e.prescribed_temperature?.[side])){if(condition==='temperature'&&String(value??'').trim()===shownValue(e.prescribed_temperature[side]))return out;fail(`${side}: ${W.table}.`);}   // kept as written
 let set=null;
 if(condition==='temperature')set=['prescribed_temperature',quantity(value,'temperature',`the ${side} temperature`).text];
 else if(condition==='flux')set=['inward_heat_flux',quantity(value,'heat_flux',`the ${side} inward heat flux`).text];
 else if(condition==='convection')set=['convection',{heat_transfer_coefficient:quantity(h,'film','the heat transfer coefficient',{sign:'nonnegative'}).text,
  ambient_temperature:quantity(ambient,'temperature','the ambient temperature').text}];
 else if(condition!=='insulated')fail('A side has a temperature, an inward heat flux, convection or none (insulated).');
 for(const k of SIDE_KEYS)if(!set||k!==set[0])dropKey(e,k,side);
 if(set)(e[set[0]]??={})[side]=set[1];
 return out;
}
export function sideOf(doc,side){
 const {e}=entryOf(doc);
 if(e.prescribed_temperature&&side in e.prescribed_temperature)return {condition:'temperature',value:e.prescribed_temperature[side]};
 if(e.inward_heat_flux&&side in e.inward_heat_flux)return {condition:'flux',value:e.inward_heat_flux[side]};
 if(e.convection&&side in e.convection)return {condition:'convection',h:e.convection[side].heat_transfer_coefficient,ambient:e.convection[side].ambient_temperature};
 return {condition:'insulated'};
}
/** The heat source density; blank removes it. */
export function setSource(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(blank(raw))delete e.heat_source_density;else e.heat_source_density=quantity(raw,'source','the heat source density').text;
 return out;
}
/** The mass: 'consistent', or 'lumped' (the default: the key is removed). */
export function setMass(doc,mass){
 if(mass!=='lumped'&&mass!=='consistent')fail('The mass is lumped or consistent.');
 const out=copy(doc),{e}=entryOf(out);if(mass==='lumped')delete e.mass;else e.mass=mass;return out;
}
export function setSubdivisions(doc,nx,ny){
 const v=[nx,ny].map(x=>Number(String(x??'').trim()===''?NaN:x));
 if(!v.every(k=>Number.isInteger(k)&&k>=1))fail('The subdivision counts are whole numbers of at least 1.');
 const out=copy(doc);(out.mesh??={}).subdivision_count=v;return out;
}
/** Even study times from 0 to the end time in the given number of steps; refused when a side's temperature table would
 * then have another length than the study times. */
export function setStudyTimes(doc,end,steps){
 const out=copy(doc),{e}=entryOf(out);
 const T=quantity(end,'time','the end time',{sign:'positive'}),k=Number(String(steps??'').trim()===''?NaN:steps);
 if(!Number.isInteger(k)||k<1||k>20000)fail('The time steps are a whole number from 1 to 20000.');
 for(const [side,v] of Object.entries(e.prescribed_temperature||{}))if(isTable(v)&&v.values.length!==k+1)
  fail(`${side}: its temperature table has ${v.values.length} values, one per study time; ${k+1} study times would break it (edit the table in the document, or keep ${v.values.length-1} steps).`);
 const unit=T.text.split(' ')[1],value=Number(T.text.split(' ')[0]);
 out.study={type:'transient',time:{unit,values:Array.from({length:k+1},(_,i)=>Number((value*i/k).toPrecision(15)))}};
 return out;
}
/** The study's times when they are even: {end, steps}; otherwise null. */
export function evenTimes(doc){
 const t=doc?.study?.time;if(!t||!Array.isArray(t.values)||t.values.length<2)return null;
 const v=t.values,dt=(v.at(-1)-v[0])/(v.length-1);
 if(v[0]!==0||!v.every((x,i)=>Math.abs(x-i*dt)<=1e-9*Math.abs(v.at(-1))))return null;
 return {end:`${v.at(-1)} ${t.unit}`,steps:v.length-1};
}
export const setType=(doc,type)=>{if(!TYPES.includes(type))fail(`The phase-change type is ${PHASE_CHANGE}.`);return copy(doc);};

const mark=(refusal,path)=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
const sideText=s=>s.condition==='temperature'?`${W.temperature} ${shownValue(s.value)}`:s.condition==='flux'?`${W.flux} ${s.value}`:
 s.condition==='convection'?`${W.convection} (h ${s.h}, T∞ ${s.ambient})`:W.insulated;
const meltText=m=>m.mode==='mushy'?`${m.solidus} to ${m.liquidus}`:`${m.melting_temperature||'—'}`;
/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null){
 const {name,e}=entryOf(doc),rows=[['type',kindWords(e.type),e.type]];
 if(isRegionForm(doc)){rows.push(['region',W.material,W.region_form]);return rows;}
 const mpath=`materials.${e.material}`,m=materialOf(copy(doc)),pc=m.phase_change;
 rows.push(['material',`${W.material}: ${e.material}`,`${W.record_source}: ${m.source??'—'}`+mark(refusal,`${mpath}.source`)]);
 for(const ph of PHASES){const v=pc[ph]??{};
  rows.push([`phase.${ph}`,`${W[ph]}`,`k ${v.thermal_conductivity??'—'}, ρc ${v.volumetric_heat_capacity??'—'}`+mark(refusal,`${mpath}.phase_change.${ph}`)]);}
 rows.push(['latent',W.latent_heat,String(pc.volumetric_latent_heat??'—')+mark(refusal,`${mpath}.phase_change.volumetric_latent_heat`)]);
 rows.push(['melting',W.melting,meltText(meltingOf(doc))+['melting_temperature','solidus_temperature','liquidus_temperature'].map(k=>mark(refusal,`${mpath}.phase_change.${k}`)).join('')]);
 rows.push(['initial',W.initial,String(e.initial_temperature??'—')+mark(refusal,`physics.${name}.initial_temperature`)]);
 for(const s of SIDES)rows.push([`side.${s}`,`${W.sides}: ${s}`,sideText(sideOf(doc,s))+SIDE_KEYS.map(k=>mark(refusal,`physics.${name}.${k}.${s}`)).join('')]);
 rows.push(['source',W.source,String(e.heat_source_density??W.none)+mark(refusal,`physics.${name}.heat_source_density`)]);
 rows.push(['mass',W.mass,e.mass==='consistent'?W.consistent:W.lumped]);
 rows.push(['mesh',W.subdivisions,`${(doc.mesh?.subdivision_count??['—','—']).join(' × ')}`+mark(refusal,'mesh')]);
 const t=doc.study?.time?.values??[],even=evenTimes(doc);
 rows.push(['times',W.times,(t.length?`${t.length} times, ${t[0]} to ${t.at(-1)} ${doc.study.time.unit}${even?'':` (${W.uneven})`}`:'—')+mark(refusal,'study')]);
 return rows;
}

/** The tree row a refusal's or a warning's path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 if(isRegionForm(doc))return parts[0]==='geometry'?'region':'type';
 if(parts[0]==='materials'){
  if(parts[2]!=='phase_change')return 'material';
  const key=parts[3]??'';
  if(PHASES.includes(key))return `phase.${key}`;
  if(key==='volumetric_latent_heat')return 'latent';
  return 'melting';
 }
 if(parts[0]==='mesh')return 'mesh';
 if(parts[0]==='study')return 'times';
 if(parts[0]==='physics'){
  const key=parts[2]??'';
  if(key==='initial_temperature')return 'initial';
  if(SIDE_KEYS.includes(key))return SIDES.includes(parts[3])?`side.${parts[3]}`:'side.left';
  if(key==='heat_source_density')return 'source';
  if(key==='mass')return 'mass';
  if(key==='material')return 'material';
 }
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(isRegionForm(doc)){out.push(`<p class="note">${h.esc(W.region_form)}</p>`);return out.join('');}
 const pc=materialOf(copy(doc)).phase_change;
 if(group==='phase'){const v=pc[key]??{};
  out.push(h.form(`data-pc-phase="${h.esc(key)}"`,W[key],h.input('thermal_conductivity',W.thermal_conductivity,v.thermal_conductivity??'')+
   h.input('volumetric_heat_capacity',W.volumetric_heat_capacity,v.volumetric_heat_capacity??''))+h.refusedAt(`phase.${key}`));}
 else if(group==='latent')out.push(h.form('data-pc-latent',W.latent_heat,h.input('latent',W.latent_heat,pc.volumetric_latent_heat??''))+h.refusedAt('latent'));
 else if(group==='melting'){const m=meltingOf(doc);
  out.push(h.form('data-pc-melting',W.melting,h.select('mode',W.melting,[['isothermal',W.isothermal],['mushy',W.mushy]],m.mode)+
   h.input('melting_temperature',W.melting_temperature,m.melting_temperature??'')+h.input('solidus',W.solidus,m.solidus??'')+h.input('liquidus',W.liquidus,m.liquidus??''))+h.refusedAt('melting'));}
 else if(group==='initial')out.push(h.form('data-pc-initial',W.initial,h.input('initial',W.initial,e.initial_temperature??''))+h.refusedAt('initial'));
 else if(group==='side'){const s=sideOf(doc,key),table=isTable(s.value);
  out.push(h.form(`data-pc-side="${h.esc(key)}"`,`${W.sides}: ${key}`,h.select('condition',W.condition,
   [['temperature',W.temperature],['flux',W.flux],['convection',W.convection],['insulated',W.insulated]],s.condition)+
   h.input('value',`${W.temperature} / ${W.flux}`,table?shownValue(s.value):s.value??'',table?' readonly':'')+
   h.input('h',W.heat_transfer_coefficient,s.h??'')+h.input('ambient',W.ambient_temperature,s.ambient??''))+
   (table?`<p class="note">${h.esc(W.table)}</p>`:'')+h.refusedAt(`side.${key}`));}
 else if(group==='source')out.push(h.form('data-pc-source',W.source,h.input('source',W.source,e.heat_source_density??''))+h.refusedAt('source'));
 else if(group==='mass')out.push(h.form('data-pc-mass',W.mass,h.select('mass',W.mass,[['lumped',W.lumped],['consistent',W.consistent]],e.mass==='consistent'?'consistent':'lumped'))+h.refusedAt('mass'));
 else if(group==='mesh'){const n=doc.mesh?.subdivision_count??['',''];out.push(h.form('data-pc-subdivisions',W.subdivisions,h.input('nx','nx',n[0])+h.input('ny','ny',n[1]))+h.refusedAt('mesh'));}
 else if(group==='times'){const even=evenTimes(doc);
  out.push(h.form('data-pc-times',W.times,h.input('end',W.end_time,even?.end??'')+h.input('steps',W.time_steps,even?.steps??''))+(even?'':`<p class="note">${h.esc(W.uneven)}</p>`)+h.refusedAt('times'));}
 else if(group==='material'){const m=materialOf(copy(doc));out.push(`<p class="note">${h.esc(W.record_source)}: ${h.esc(m.source??'—')}</p>`+h.refusedAt('material'));}
 return out.join('');
}
/** Bind the settings forms: edit(fn) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-pc-phase]',(f,d)=>edit(x=>setPhase(x,f.dataset.pcPhase,{thermal_conductivity:d.get('thermal_conductivity'),volumetric_heat_capacity:d.get('volumetric_heat_capacity')})));
 on('[data-pc-latent]',(f,d)=>edit(x=>setLatentHeat(x,d.get('latent'))));
 on('[data-pc-melting]',(f,d)=>edit(x=>setMelting(x,{mode:d.get('mode'),melting_temperature:d.get('melting_temperature'),solidus:d.get('solidus'),liquidus:d.get('liquidus')})));
 on('[data-pc-initial]',(f,d)=>edit(x=>setInitialTemperature(x,d.get('initial'))));
 on('[data-pc-side]',(f,d)=>edit(x=>setSide(x,f.dataset.pcSide,{condition:d.get('condition'),value:d.get('value'),h:d.get('h'),ambient:d.get('ambient')})));
 on('[data-pc-source]',(f,d)=>edit(x=>setSource(x,d.get('source'))));
 on('[data-pc-mass]',(f,d)=>edit(x=>setMass(x,d.get('mass'))));
 on('[data-pc-subdivisions]',(f,d)=>edit(x=>setSubdivisions(x,d.get('nx'),d.get('ny'))));
 on('[data-pc-times]',(f,d)=>edit(x=>setStudyTimes(x,d.get('end'),d.get('steps'))));
}
/** The check's estimate as a range (the shell's estimate line gives the slow end, which the confirmation reads). */
export const checkLines=checked=>checked?.ok&&Number.isFinite(checked.estimated_seconds_low)&&Number.isFinite(checked.estimated_seconds)?
 [say('estimate_range',{low:sig(checked.estimated_seconds_low,2),high:sig(checked.estimated_seconds,2)})]:[];

/** The adapter as the shell registers it. */
export const PHASE_CHANGE_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS});
