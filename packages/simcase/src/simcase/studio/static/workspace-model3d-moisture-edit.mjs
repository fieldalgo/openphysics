// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The inputs of the 3D model's moisture kinds, Moisture diffusion (moisture.transient3d) and Swelling stress
// (mechanics.hygrothermal3d): pure functions of the document, each edit a new document and one Undo step.
//   - Both: the initial relative humidity, the humidity held on outer faces (above the initial one the solid takes up
//     moisture, below it dries; a face without one is sealed), each material's D, C_sat or impermeable, the stored
//     times and the solver's longest step.
//   - Swelling stress: the supports, the humidity without swelling, a uniform temperature with its stress-free
//     temperature (both or neither), the element order, and each material's β, E, ν and α.
// A setter refuses a value the document reader refuses, in named words, before the document changes, and changes its
// own keys only: orthotropic records, material axes and keys this page does not know stay as the file has them.
// workspace-model3d-wave.mjs adds and removes the kinds. The words are in STRINGS (English and Korean, equal keys).
import {writtenNumber} from './workspace-number.mjs';
import {usedMaterials} from './workspace-model3d-wave.mjs';
import {MOISTURE,HYGROTHERMAL,isMoistureKind,moistureName,axesWords} from './workspace-model3d-moisture.mjs';
import {unitsOf,inSi} from './workspace-units.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({
  uptake:'takes up moisture',drying:'dries',same:'the initial humidity: nothing moves here',
  humidity_hint:'a percentage, or a fraction from 0 to 1',humidity_on:'Relative humidity on',of:'of',add_humidity:'Add humidity',
  support_on:'Support on',as:'as',add_support:'Add support',remove:'Delete',
  sfrh:'Humidity without swelling',sfrh_hint:'empty: 0, the dry state',temperatures:'Uniform temperature and stress-free temperature',
  temperature:'Temperature',stress_free_temperature:'Stress-free temperature',set_temperatures:'Set temperatures',clear_temperatures:'No temperature change',
  order:'Element order (1 or 2; empty: 1)',impermeable:'takes up no moisture (metal, die)',
  from:'from',to:'to',steps_word:'equal steps',in_word:'in',list:'List',set_range:'Set range',set_list:'Set list',times:'Stored times',
  diffusion_coefficient:'diffusion coefficient D (one value, or three along the material axes)',saturated_moisture_concentration:'saturated concentration C_sat',hygroscopic_expansion_coefficient:'swelling coefficient β',
  youngs_modulus:'E',poisson_ratio:'ν',linear_expansion_coefficient:'thermal expansion α',
  times_note:'At most 200 times, in ms, s, min, h or d (days are written as hours). The results are kept at these times.',
  longest_step:'Longest time step of the solver',step_hint:'empty: the stored times are the time steps',
  no_materials:'Give the solids a material first (Geometry).',with_stress:'Add the swelling stress',without_stress:'Moisture only, without the stress',
  axes_note:'The material axes 1, 2, 3 are edited in the file. Without them a region has its axes along x, y, z.',
  impermeable_note:'{name} takes up no moisture now; its D, C_sat and β were removed. Undo restores them.',
  left:'Moisture material values and the stored times removed with it; Undo restores them.',
  records_left:'Orthotropic values removed: this physics does not read them. Give its materials their own values; Undo restores them.',
 }),
 ko:Object.freeze({
  uptake:'흡습',drying:'건조',same:'초기 습도와 같음: 여기서는 이동이 없습니다',
  humidity_hint:'백분율 또는 0–1의 비율',humidity_on:'상대 습도를 줄 면',of:'값',add_humidity:'습도 추가',
  support_on:'지지할 면',as:'종류',add_support:'지지 추가',remove:'삭제',
  sfrh:'팽윤이 없는 습도',sfrh_hint:'비우면 0, 건조 상태',temperatures:'균일한 온도와 무응력 온도',
  temperature:'온도',stress_free_temperature:'무응력 온도',set_temperatures:'온도 설정',clear_temperatures:'온도 변화 없음',
  order:'요소 차수 (1 또는 2, 비우면 1)',impermeable:'수분을 흡수하지 않음 (금속, 다이)',
  from:'시작',to:'끝',steps_word:'등분',in_word:'나눔',list:'목록',set_range:'범위로 설정',set_list:'목록으로 설정',times:'저장 시각',
  diffusion_coefficient:'확산 계수 D (값 하나, 또는 재료 축을 따른 값 셋)',saturated_moisture_concentration:'포화 농도 C_sat',hygroscopic_expansion_coefficient:'팽윤 계수 β',
  youngs_modulus:'E (영률)',poisson_ratio:'ν (푸아송비)',linear_expansion_coefficient:'열팽창 계수 α',
  times_note:'최대 200개. ms, s, min, h, d로 적습니다(일은 시간으로 저장). 결과는 이 시각에 남습니다.',
  longest_step:'풀이의 가장 긴 시간 간격',step_hint:'비우면 저장 시각이 시간 간격입니다',
  no_materials:'먼저 고체에 재료를 주세요(형상).',with_stress:'팽윤 응력 추가',without_stress:'응력 없이 수분만',
  axes_note:'재료 축 1, 2, 3은 파일에서 고칩니다. 축이 없는 영역은 x, y, z를 따릅니다.',
  impermeable_note:'{name}은(는) 이제 수분을 흡수하지 않습니다. D, C_sat, β를 지웠습니다. 실행 취소로 되돌립니다.',
  left:'수분 재료 값과 저장 시각도 함께 지웠습니다. 실행 취소로 되돌립니다.',
  records_left:'이 물리가 읽지 않는 직교이방성 값을 지웠습니다. 재료에 값을 주세요. 실행 취소로 되돌립니다.',
 })});
const W=STRINGS.en;
export const MAXIMUM_TIMES=200;
export const MOISTURE_KEYS=Object.freeze(['diffusion_coefficient','saturated_moisture_concentration','hygroscopic_expansion_coefficient']);
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const keyOf=doc=>{const p=doc?.physics,keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
/** The document's moisture entry, or null. */
export const moistureOf=doc=>{const e=doc?.physics?.[keyOf(doc)];return isObject(e)&&isMoistureKind(e.type)?e:null;};
function withEntry(doc,what,types=[MOISTURE,HYGROTHERMAL]){
 const e=moistureOf(doc);if(!e||!types.includes(e.type))fail(`Add ${types.map(moistureName).join(' or ')} first (${what}).`);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}

// ---- values as the document writes them ------------------------------------------------------------

const NUMBER=String.raw`[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?`;
const QNUM=new RegExp(String.raw`^\s*(${NUMBER})\s*(\S.*)?$`);
const SPELLINGS=Object.freeze({'m²/s':'m^2/s','cm²/s':'cm^2/s','kg/m³':'kg/m^3','m³/kg':'m^3/kg','°C':'degC'});
const finite=t=>{const v=Number(t);if(!Number.isFinite(v))fail(`${t} is not a finite number.`);return v;};
/** "<number> <unit>" with one of `units`, as the document reader asks: {text, value, unit}. */
function quantity(raw,units,what,example){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number and a unit, such as ${example}.`);
 const value=finite(m[1]);if(m[2]===undefined)fail(`Give ${what} its unit (${units.join(', ')}), such as ${example}.`);
 const unit=SPELLINGS[m[2].trim()]??m[2].trim();
 if(!units.includes(unit))fail(`${unit} is not a unit of ${what} (${units.join(', ')}).`);
 return {text:`${writtenNumber(m[1])} ${unit}`,value,unit};
}
/** A relative humidity as the document writes it: "85 %" stays text, a fraction is a number. {value, si} */
function humidity(raw,what){
 const m=QNUM.exec(String(raw??''));if(!m||(m[2]!==undefined&&m[2].trim()!=='%'))fail(`Enter ${what} as ${W.humidity_hint}, such as 85 %.`);
 const v=finite(m[1]),percent=m[2]!==undefined,si=percent?v/100:v;
 if(!(si>=0&&si<=1))fail(percent?`${what} must be from 0 % to 100 %.`:`${what} ${m[1]} is not from 0 to 1; write a percentage with its sign, such as 85 %.`);
 return {value:percent?`${writtenNumber(m[1])} %`:v,si};
}
/** The fraction of a humidity as a document gives it, or null for a form this page does not read. */
export function humidityOf(value){
 if(typeof value==='number')return Number.isFinite(value)?value:null;
 const m=typeof value==='string'?QNUM.exec(value):null;
 return m&&m[2]?.trim()==='%'?Number(m[1])/100:null;
}
const NAMES=/^[A-Za-z_][A-Za-z0-9_.\-]*$/;
function boundaryName(raw){
 const n=String(raw??'').trim();if(!n)fail('Name one boundary.');
 if(!NAMES.test(n))fail(`${n} is not a boundary name.`);
 return n;
}
const empty=raw=>String(raw??'').trim()==='';

// ---- the exposure ----------------------------------------------------------------------------------

/** The initial relative humidity, uniform in the solid. */
export function setInitialHumidity(doc,raw){
 const {out,e}=withEntry(doc,'initial relative humidity');
 e.initial_relative_humidity=humidity(raw,'The initial relative humidity').value;return out;
}
/** The relative humidity held on a boundary from the first time on; empty removes it (the face is sealed). */
export function setHumidity(doc,boundary,raw){
 const {out,e}=withEntry(doc,'relative humidity'),name=boundaryName(boundary),key='prescribed_relative_humidity';
 if(empty(raw)){
  if(e[key]?.[name]===undefined)fail(`No humidity on ${name}.`);
  delete e[key][name];if(!Object.keys(e[key]).length)delete e[key];
  return out;
 }
 const value=humidity(raw,'The relative humidity').value;
 if(!isObject(e[key]))e[key]={};
 e[key][name]=value;return out;
}
/** What a held humidity does to a solid of the initial one: 'uptake', 'drying', 'same' or null (not known). */
export function exposure(initial,held){
 const a=humidityOf(initial),b=humidityOf(held);
 return a===null||b===null?null:b>a?'uptake':b<a?'drying':'same';
}
export const exposureWords=(e,held)=>{const k=exposure(e?.initial_relative_humidity,held);return k?W[k]:'';};

// ---- the materials ---------------------------------------------------------------------------------

const STRESS=[HYGROTHERMAL],BOTH=[MOISTURE,HYGROTHERMAL];
const VALUES=Object.freeze({
 diffusion_coefficient:{kinds:BOTH,units:Object.keys(unitsOf(['diffusion_coefficient'],['m^2/s','cm^2/s'])),what:'the diffusion coefficient',example:'1e-12 m^2/s',positive:true},
 saturated_moisture_concentration:{kinds:BOTH,units:Object.keys(unitsOf(['saturated_moisture_concentration'],[])),what:'the saturated concentration',example:'4 kg/m^3',positive:true},
 hygroscopic_expansion_coefficient:{kinds:STRESS,units:Object.keys(unitsOf(['hygroscopic_expansion_coefficient'],[])),what:'the swelling coefficient',example:'2e-4 m^3/kg'},
 youngs_modulus:{kinds:STRESS,units:Object.keys(unitsOf(['youngs_modulus'],['Pa','kPa','MPa','GPa'])),what:"Young's modulus",example:'24 GPa',positive:true},
 linear_expansion_coefficient:{kinds:STRESS,units:Object.keys(unitsOf(['linear_expansion_coefficient'],['1/K','ppm/K'])),what:'the thermal expansion coefficient',example:'10 ppm/K'}});
export const MATERIAL_LABELS=Object.freeze({diffusion_coefficient:'D',saturated_moisture_concentration:'C_sat',hygroscopic_expansion_coefficient:'β',
 youngs_modulus:'E',poisson_ratio:'ν',linear_expansion_coefficient:'α'});
/** The materials the page shows: the listed ones, then those the geometry names. */
export const materialNames=doc=>[...new Set([...Object.keys(doc?.materials||{}),...usedMaterials(doc)])];
function material(out,name){
 if(!materialNames(out).includes(name))fail(`No material ${name}.`);
 if(!isObject(out.materials))out.materials={};
 if(!isObject(out.materials[name]))out.materials[name]={};
 return out.materials[name];
}
/** The fields a material has on the page: [key], none of them moisture values when it is impermeable, no E, ν and α of
 * an orthotropic record; α only with a temperature change, or when the file gives it. */
export function materialFields(doc,name){
 const e=moistureOf(doc),m=doc.materials?.[name]||{},stress=e?.type===HYGROTHERMAL;
 const keys=m.impermeable?[]:MOISTURE_KEYS.slice(0,stress?3:2);
 if(!stress||isObject(m.orthotropic))return keys;
 const thermal=e.temperature!==undefined||m.linear_expansion_coefficient!==undefined;
 return [...keys,'youngs_modulus','poisson_ratio',...(thermal?['linear_expansion_coefficient']:[])];
}
/** A material's value; empty removes it. */
export function setMoistureMaterial(doc,name,key,raw){
 const spec=key==='poisson_ratio'?{kinds:STRESS,what:'the Poisson ratio'}:VALUES[key];
 if(!spec)fail(`Not a material value of these kinds: ${key}.`);
 const {out}=withEntry(doc,spec.what,spec.kinds),m=material(out,name);
 if(m.impermeable&&MOISTURE_KEYS.includes(key))fail(`${name} takes up no moisture; it has no ${MATERIAL_LABELS[key]}.`);
 if(isObject(m.orthotropic)&&!MOISTURE_KEYS.includes(key))fail(`${name} is orthotropic; its elastic values are edited in the file.`);
 if(empty(raw)){delete m[key];return out;}
 if(key==='poisson_ratio'){
  const t=String(raw).trim();if(!new RegExp(`^${NUMBER}$`).test(t))fail('Enter the Poisson ratio as a number, such as 0.3.');
  const v=Number(t);if(!(v>-1&&v<0.5))fail('Poisson ratio must be between −1 and 0.5.');
  m[key]=v;return out;
 }
 const one=text=>{
  const q=quantity(text,spec.units,spec.what,spec.example);
  if(spec.positive&&!(q.value>0))fail(`Enter ${spec.what} above zero${MOISTURE_KEYS.includes(key)?'; mark a material that takes up no moisture as impermeable':''}.`);
  return q.text;
 };
 if(key!=='diffusion_coefficient'||!String(raw).includes(',')){m[key]=one(raw);return out;}
 // D along the material axes 1, 2, 3; a value without a unit takes the next one given
 const parts=String(raw).split(',').map(s=>s.trim());
 if(parts.length!==3||parts.some(p=>!p))fail(`Enter one diffusion coefficient, or three along the material axes, such as 8e-12, 8e-12, 1e-12 m^2/s.`);
 let unit='';
 m[key]=parts.reverse().map(p=>{const found=QNUM.exec(p)?.[2];if(found)unit=found;return one(found||!unit?p:`${p} ${unit}`);}).reverse();
 return out;
}
/** Mark a material impermeable or not: {doc, notice}. An impermeable one gives no D, C_sat or β (the reader refuses them
 * together), so they are removed with a notice. */
export function setImpermeable(doc,name,on){
 const {out}=withEntry(doc,'impermeable'),m=material(out,name);
 if(!on){delete m.impermeable;return {doc:out,notice:null};}
 const had=MOISTURE_KEYS.filter(k=>m[k]!==undefined);
 for(const k of had)delete m[k];
 m.impermeable=true;
 return {doc:out,notice:had.length?W.impermeable_note.replace('{name}',name):null};
}

/** Remove the material axes of a region (its axes are then x, y, z); this page does not write axes. */
function removeAxes(doc,region,raw){
 const {out,e}=withEntry(doc,'material axes');
 if(!empty(raw))fail('Material axes are edited in the file.');
 if(e.material_axes?.[region]===undefined)fail(`No material axes for ${region}.`);
 delete e.material_axes[region];if(!Object.keys(e.material_axes).length)delete e.material_axes;
 return out;
}

// ---- the times -------------------------------------------------------------------------------------

const TIME_UNITS=Object.freeze({...unitsOf(['time'],['ms','s','min','h']),d:86400});
const clean=v=>Number(v.toPrecision(12));
function time(raw,what,unit=null){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number and a unit, such as 24 h.`);
 const given=m[2]?.trim()??unit;
 if(!given)fail(`Give ${what} a unit (${Object.keys(TIME_UNITS).join(', ')}).`);
 if(!Object.hasOwn(TIME_UNITS,given))fail(`${given} is not a unit of ${what} (${Object.keys(TIME_UNITS).join(', ')}).`);
 return {value:finite(m[1]),unit:given};
}
const written=unit=>unit==='d'?'h':unit;                      // the document has no day
const inUnit=(t,unit)=>t.unit===unit?t.value:clean(t.value*TIME_UNITS[t.unit]/TIME_UNITS[unit]);
/** The study with new stored times; the longest step and every other key of the study stay. */
function withTimes(doc,unit,values){
 if(values.length<2)fail('Enter at least two times.');
 if(values.length>MAXIMUM_TIMES)fail(`${values.length} times; at most ${MAXIMUM_TIMES}.`);
 if(values.some(v=>v<0))fail('A stored time must not be negative.');
 for(let i=1;i<values.length;i++)if(!(values[i]>values[i-1]))fail(`Stored times must increase; ${values[i]} ${unit} comes after ${values[i-1]} ${unit}.`);
 const {out}=withEntry(doc,'stored times');
 const study=isObject(out.study)&&out.study.type==='transient'?out.study:{type:'transient'};
 study.time={...(isObject(study.time)?study.time:{}),unit,values};
 out.study=study;return out;
}
/** Stored times from a range: from, to and a whole number of equal steps. A time without a unit takes the other's. */
export function setStoredRange(doc,fromRaw,toRaw,stepsRaw){
 const to=time(toRaw,'the last time'),from=time(fromRaw,'the first time',to.unit),t=String(stepsRaw??'').trim();
 if(!/^\d+$/.test(t)||Number(t)<1)fail('Steps: a whole number, at least 1.');
 const steps=Number(t);if(steps+1>MAXIMUM_TIMES)fail(`${steps+1} times; at most ${MAXIMUM_TIMES}.`);
 const unit=written(to.unit),a=inUnit(from,unit),b=inUnit(to,unit);
 return withTimes(doc,unit,Array.from({length:steps+1},(_,k)=>k===steps?b:clean(a+(b-a)*k/steps)));
}
/** Stored times from a list, "0, 24, 96, 168 h" or "0 s, 1 h, 2 d": a time without a unit takes the next one given. */
export function setStoredList(doc,raw){
 const parts=String(raw??'').split(',').map(s=>s.trim());
 if(parts.some(p=>!p))fail('Enter the times separated by commas, such as 0, 24, 96, 168 h.');
 const times=[];let unit=null;
 for(const p of parts.reverse()){const t=time(p,'a stored time',unit);unit=t.unit;times.unshift(t);}
 const last=written(times.at(-1).unit);
 return withTimes(doc,last,times.map(t=>inUnit(t,last)));
}
/** The longest step of the solver between stored times; empty removes it. */
export function setLongestStep(doc,raw){
 const {out}=withEntry(doc,'the longest time step');
 if(!isObject(out.study?.time))fail('Set the stored times first.');
 if(empty(raw)){delete out.study.time.maximum_step;return out;}
 const t=time(raw,'the longest time step'),unit=written(t.unit),v=inUnit(t,unit);
 if(!(v>0))fail('The longest time step must be above zero.');
 out.study.time.maximum_step=t.unit==='d'?`${v} ${unit}`:`${writtenNumber(QNUM.exec(String(raw))[1])} ${unit}`;return out;
}

// ---- the swelling stress ---------------------------------------------------------------------------

/** A support on a boundary: fixed or roller; empty removes it. */
export function setMoistureSupport(doc,boundary,raw){
 const {out,e}=withEntry(doc,'support',STRESS),name=boundaryName(boundary),t=String(raw??'').trim().toLowerCase();
 if(!t){
  if(e.supports?.[name]===undefined)fail(`No support on ${name}.`);
  delete e.supports[name];if(!Object.keys(e.supports).length)delete e.supports;
  return out;
 }
 if(t!=='fixed'&&t!=='roller')fail('A support is fixed or roller.');
 if(!isObject(e.supports))e.supports={};
 e.supports[name]=t;return out;
}
/** The humidity at which the solid has no swelling strain; empty removes it (0, the dry state). */
export function setStressFreeHumidity(doc,raw){
 const {out,e}=withEntry(doc,'humidity without swelling',STRESS);
 if(empty(raw))delete e.stress_free_relative_humidity;
 else e.stress_free_relative_humidity=humidity(raw,'The humidity without swelling').value;
 return out;
}
/** The uniform temperature and the stress-free temperature, together; both empty removes both. */
export function setTemperatures(doc,temperature,stressFree){
 const {out,e}=withEntry(doc,'temperature',STRESS);
 if(empty(temperature)&&empty(stressFree)){delete e.temperature;delete e.stress_free_temperature;return out;}
 if(empty(temperature)||empty(stressFree))fail('Give the temperature and the stress-free temperature together.');
 const read=(raw,what)=>{const q=quantity(raw,Object.keys(unitsOf(['temperature','stress_free_temperature'],['K','degC'])),what,'358 K');
  if(!(inSi(q.value,q.unit)>0))fail(`Enter ${what} above absolute zero.`);return q.text;};
 const pair=[read(temperature,'the temperature'),read(stressFree,'the stress-free temperature')];
 [e.temperature,e.stress_free_temperature]=pair;return out;
}
export function setMoistureOrder(doc,raw){
 const {out,e}=withEntry(doc,'element order',STRESS),t=String(raw??'').trim();
 if(t==='')delete e.element_order;
 else if(t==='1'||t==='2')e.element_order=Number(t);
 else fail('The element order is 1 or 2.');
 return out;
}

// ---- leaving the kinds -----------------------------------------------------------------------------

/** After an edit {doc, notice} that took the moisture entry away: the values only these kinds read (each material's D,
 * C_sat, β and impermeable, and the stored times) go too, because every other kind refuses them. */
export function leaveMoisture(before,edit){
 if(!moistureOf(before)||moistureOf(edit.doc))return edit;
 const out=copy(edit.doc);let gone=out.study!==undefined;
 delete out.study;
 for(const m of Object.values(out.materials||{}))if(isObject(m))
  for(const k of [...MOISTURE_KEYS,'impermeable'])if(m[k]!==undefined){delete m[k];gone=true;}
 return {doc:out,notice:gone?[edit.notice,W.left].filter(Boolean).join(' '):edit.notice};
}

/** The kinds of the 3D page that read a material's orthotropic record. */
export const RECORD_KINDS=Object.freeze(['mechanics.elasticity3d','mechanics.thermoelastic3d',HYGROTHERMAL]);
/** After an edit {doc, notice} that changed the physics: what the new kind refuses and this page could not take away
 * later goes too, with a notice: the moisture values (leaveMoisture), the orthotropic records, and material axes that
 * no longer turn anything. A model without physics keeps its records. */
export function changedPhysics(before,edit){
 const left=leaveMoisture(before,edit),type=left.doc?.physics?.[keyOf(left.doc)]?.type;
 if(left.doc===before||type===undefined||RECORD_KINDS.includes(type))return left;
 const had=Object.values(left.doc.materials||{}).some(m=>isObject(m)&&m.orthotropic!==undefined),out=copy(left.doc),e=out.physics[keyOf(out)];
 for(const m of Object.values(out.materials||{}))if(isObject(m))delete m.orthotropic;
 const turned=Object.values(out.materials||{}).some(m=>Array.isArray(m?.diffusion_coefficient)),axes=e.material_axes!==undefined&&!turned;
 if(axes)delete e.material_axes;
 return had||axes?{doc:out,notice:[left.notice,had?W.records_left:null].filter(Boolean).join(' ')||null}:left;
}

// ---- the settings pages ----------------------------------------------------------------------------

/** One field of the pages, by its key: initial, humidity:<boundary>, support:<boundary>, sfrh, order, step or
 * mat:<material>:<value>. */
export function setMoistureField(doc,key,raw){
 if(key==='initial')return setInitialHumidity(doc,raw);
 if(key==='sfrh')return setStressFreeHumidity(doc,raw);
 if(key==='order')return setMoistureOrder(doc,raw);
 if(key==='step')return setLongestStep(doc,raw);
 const at=key.indexOf(':'),what=key.slice(0,at),rest=key.slice(at+1);
 if(what==='humidity')return setHumidity(doc,rest,raw);
 if(what==='support')return setMoistureSupport(doc,rest,raw);
 if(what==='axes')return removeAxes(doc,rest,raw);
 if(what==='mat'){const k=rest.lastIndexOf(':');return setMoistureMaterial(doc,rest.slice(0,k),rest.slice(k+1),raw);}
 return fail(`Not a moisture field: ${key}.`);
}
const text=v=>v===undefined||v===null?'':Array.isArray(v)?v.join(', '):String(v);
/** The page of a moisture model's tree node, or null for a node of another page. `field(key,label,value)` draws one
 * field, `esc` escapes; `words` are the tree's words (workspace-model3d-moisture.mjs); `warnings` are lines of text. */
export function moisturePage(doc,selection,{field,esc,words:T,what='',refused='',warnings=[]}){
 const e=moistureOf(doc);if(!e)return null;
 const stress=e.type===HYGROTHERMAL,held=Object.entries(e.prescribed_relative_humidity||{}),supports=Object.entries(e.supports||{});
 const head=t=>`<h3>${esc(t)}</h3>${refused}`,button=(attr,label)=>`<div class="m3-actions"><button type="button" ${attr}>${esc(label)}</button></div>`;
 const initial=()=>field('initial',`${T.initial} (${W.humidity_hint})`,text(e.initial_relative_humidity));
 const humidityField=([b,v])=>field(`humidity:${b}`,`${T.prescribed}, ${b}`,text(v))+`<p class="muted" data-m3-exposure="${esc(b)}">${esc(b)}: ${esc(exposureWords(e,v))}</p>`;
 const sfrh=()=>field('sfrh',`${W.sfrh} (${W.sfrh_hint})`,text(e.stress_free_relative_humidity));
 const order=()=>field('order',W.order,text(e.element_order));
 const temperatures=()=>`<form class="m3-heat-add" data-m3-moisture-temperatures><fieldset><legend>${esc(W.temperatures)}</legend>`+
  `<label>${esc(W.temperature)} <input name="temperature" value="${esc(text(e.temperature))}" spellcheck="false" placeholder="358 K"></label>`+
  `<label>${esc(W.stress_free_temperature)} <input name="stress_free" value="${esc(text(e.stress_free_temperature))}" spellcheck="false" placeholder="448 K"></label>`+
  `<button type="submit">${esc(W.set_temperatures)}</button></fieldset></form>`+(e.temperature===undefined&&e.stress_free_temperature===undefined?'':button('data-m3-moisture-no-temperature',W.clear_temperatures));
 if(selection==='wave')return `<h3>${esc(moistureName(e.type))}</h3><p class="muted">${esc(what)}</p>${refused}`+initial()+held.map(humidityField).join('')+
  `<form class="m3-heat-add" data-m3-moisture-humidity><label>${esc(W.humidity_on)} <input name="name" value="z1" spellcheck="false" aria-label="humidity boundary name"></label>`+
  `<label>${esc(W.of)} <input name="value" value="" spellcheck="false" placeholder="85 %" aria-label="humidity value"></label><button type="submit">${esc(W.add_humidity)}</button></form>`+
  `<p class="muted">${esc(T.other_faces_sealed)}.</p>`+
  (stress?`<form class="m3-heat-add" data-m3-moisture-support><label>${esc(W.support_on)} <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>${esc(W.as)} <select name="kind" aria-label="support kind"><option value="fixed">${esc(T.fixed)}</option><option value="roller">${esc(T.roller)}</option></select></label><button type="submit">${esc(W.add_support)}</button></form>`+
   sfrh()+temperatures()+order():'')+
  button(`data-m3-wave="${stress?MOISTURE:HYGROTHERMAL}"`,stress?W.without_stress:W.with_stress)+   // the exposure stays
  button('data-m3-wave="remove"',`Remove ${moistureName(e.type)}`);
 if(selection==='wave:initial_relative_humidity')return head(T.initial)+initial();
 if(selection==='wave:stress_free_relative_humidity')return head(W.sfrh)+sfrh();
 if(selection==='wave:temperature')return head(T.temperature)+temperatures();
 if(selection==='wave:element_order')return head(T.element_order)+order();
 let m=/^wave:humidity:(.+)$/.exec(selection);
 if(m&&e.prescribed_relative_humidity?.[m[1]]!==undefined)return head(T.prescribed)+humidityField([m[1],e.prescribed_relative_humidity[m[1]]])+
  button(`data-m3-moisture-remove="humidity:${esc(m[1])}"`,W.remove);
 m=/^wave:support:(.+)$/.exec(selection);
 if(m&&e.supports?.[m[1]]!==undefined)return head(T.support)+field(`support:${m[1]}`,`${T.support}, ${m[1]} (fixed or roller)`,e.supports[m[1]])+
  button(`data-m3-moisture-remove="support:${esc(m[1])}"`,W.remove);
 m=/^wave:axes:(.+)$/.exec(selection);
 if(m&&e.material_axes?.[m[1]]!==undefined)return head(T.axes)+`<p class="muted">${esc(m[1])}: ${esc(axesWords(e.material_axes[m[1]]))}. ${esc(W.axes_note)}</p>`+button(`data-m3-moisture-remove="axes:${esc(m[1])}"`,W.remove);
 if(selection==='wave:material'||selection==='materials'){
  const names=materialNames(doc);
  return head(T.materials)+(names.length?names.map(n=>{const p=doc.materials?.[n]||{};
   return `<fieldset class="m3-material"><legend translate="no">${esc(n)}</legend><label><input type="checkbox" data-m3-moisture-impermeable="${esc(n)}"${p.impermeable?' checked':''}> ${esc(W.impermeable)}</label>`+
    materialFields(doc,n).map(k=>field(`mat:${n}:${k}`,`${n}, ${W[k]}`,text(p[k]))).join('')+
    (stress&&isObject(p.orthotropic)?`<p class="muted">${esc(n)}: ${esc(T.orthotropic_note)}</p>`:'')+`</fieldset>`;}).join(''):`<p>${esc(W.no_materials)}</p>`);
 }
 if(selection==='wave:study'||selection==='study'){
  const t=isObject(doc.study?.time)?doc.study.time:{},v=Array.isArray(t.values)?t.values:[],u=t.unit??'h';
  return head(W.times)+`<form class="m3-heat-add" data-m3-moisture-times><fieldset><legend>${esc(W.times)}</legend>`+
   `<label>${esc(W.from)} <input name="from" value="${esc(v.length?`${v[0]} ${u}`:'0 h')}" spellcheck="false"></label><label>${esc(W.to)} <input name="to" value="${esc(v.length?`${v.at(-1)} ${u}`:'')}" placeholder="168 h" spellcheck="false"></label>`+
   `<label>${esc(W.in_word)} <input name="steps" value="${v.length>1?v.length-1:7}" inputmode="numeric"> ${esc(W.steps_word)}</label><button type="submit">${esc(W.set_range)}</button></fieldset></form>`+
   `<form class="m3-heat-add" data-m3-moisture-list><label>${esc(W.list)} <input name="list" value="${esc(v.length?`${v.join(', ')} ${u}`:'')}" spellcheck="false" placeholder="0, 24, 96, 168 h"></label><button type="submit">${esc(W.set_list)}</button></form>`+
   `<p class="muted" id="m3-moisture-times">${esc(v.length?`${v.slice(0,12).join(', ')}${v.length>12?', …':''} ${u}`:'—')}</p><p class="muted">${esc(W.times_note)}</p>`+
   (v.length?field('step',`${W.longest_step} (${W.step_hint})`,text(t.maximum_step)):'')+
   warnings.map(l=>`<p class="muted" data-m3-moisture-warning>${esc(l)}</p>`).join('');
 }
 return refused;
}
