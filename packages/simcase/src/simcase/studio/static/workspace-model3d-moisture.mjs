// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's moisture kinds: Moisture diffusion (moisture.transient3d) and Swelling stress
// (mechanics.hygrothermal3d), solved by the run route (simcase.studio.moisture3d_runs, hygrothermal3d_runs).
// Their inputs are edited by workspace-model3d-moisture-edit.mjs; here are the names, tree rows, records and results.
// workspace-model3d-wave.mjs hands these kinds' rows, records, values and words here.
// The record keeps every menu entry (a stored time, at most twelve): time_node_fields (entries x fields x surface
// nodes) and time_triangle_fields (entries x fields x surface triangles). A stress component is not in the record.
// Also the words for orthotropic materials, which the Structure and Solid mechanics pages show as the file has them.
// The words of this module are in STRINGS (English and Korean, equal keys).

export const MOISTURE='moisture.transient3d';
export const HYGROTHERMAL='mechanics.hygrothermal3d';
export const MOISTURE_RECORD='moisture-transient3d-run-v1';
export const HYGROTHERMAL_RECORD='mechanics-hygrothermal3d-run-v1';
export const STRINGS=Object.freeze({
 en:Object.freeze({
  moisture:'Moisture diffusion (3D)',hygrothermal:'Swelling stress (3D)',other_faces_sealed:'every other outer face is sealed',
  no_humidity:'not set: give a face its humidity',initial:'Initial relative humidity',prescribed:'Relative humidity',
  support:'Support',fixed:'fixed',roller:'roller',temperature:'Temperature',stress_free:'stress-free',element_order:'Element order',
  axes:'Material axes',materials:'Materials',impermeable:'impermeable',study:'Stored times',step:'longest step',
  no_step:'no maximum_step: the stored times are the time steps',time:'Time',
  humidity_fraction:'Relative humidity (0 to 1)',concentration:'Moisture concentration',displacement:'|u|',von_mises:'von Mises stress',
  run_moisture:'Relative humidity · concentration',run_hygrothermal:'von Mises stress · humidity',
  mass:'Absorbed mass',humidity_range:'Relative humidity, lowest to highest',largest_u:'Largest |u|',largest_vm:'Largest von Mises stress',
  exposure:'Mass stored at the exposure',imbalance:'Largest mass imbalance',mean:'Mean concentration at the last time',
  steps:'Time steps',kept:'shown of the stored times',peak:'Peak von Mises stress',reaction:'Reaction force at the last time',at:'at',
  no_value:'takes up no moisture',grey:'Grey: nodes of materials that take up no moisture.',
  concentration_note:'The mean in each tetrahedron; the concentration jumps between materials.',
  what_moisture:'How the solid takes up moisture (moisture.transient3d): Fick\'s law for the relative humidity in the material, from the humidity held on its outer faces. Impermeable materials take up none.',
  what_hygrothermal:'The same diffusion, then the stress of the swelling at every stored time (mechanics.hygrothermal3d), with a uniform temperature change when one is given.',
  add_moisture:'Add Moisture diffusion',add_hygrothermal:'Add Swelling stress',no_support:'no support yet',stress_free_humidity:'Humidity without swelling',
  orthotropic:'orthotropic, as the file has it',orthotropic_note:'An orthotropic material keeps the values and the material axes the file gives; edit them there.',
  von_mises_note:'von Mises stress is a measure for isotropic materials: it does not judge the failure of the orthotropic materials here.',
 }),
 ko:Object.freeze({
  moisture:'수분 확산 (3D)',hygrothermal:'팽윤 응력 (3D)',other_faces_sealed:'나머지 바깥 면은 밀폐입니다',
  no_humidity:'미설정: 면에 습도를 주세요',initial:'초기 상대 습도',prescribed:'상대 습도',
  support:'지지',fixed:'고정',roller:'롤러',temperature:'온도',stress_free:'무응력',element_order:'요소 차수',
  axes:'재료 축',materials:'재료',impermeable:'불투과',study:'저장 시각',step:'가장 긴 간격',
  no_step:'maximum_step 없음: 저장 시각이 시간 간격입니다',time:'시각',
  humidity_fraction:'상대 습도 (0–1)',concentration:'수분 농도',displacement:'변위 |u|',von_mises:'von Mises 응력',
  run_moisture:'상대 습도 · 농도',run_hygrothermal:'von Mises 응력 · 습도',
  mass:'흡수한 질량',humidity_range:'상대 습도, 최저에서 최고',largest_u:'최대 |u|',largest_vm:'최대 von Mises 응력',
  exposure:'노출 순간 저장된 질량',imbalance:'최대 질량 불균형',mean:'마지막 시각의 평균 농도',
  steps:'시간 간격 수',kept:'저장 시각 중 표시',peak:'von Mises 응력의 최댓값',reaction:'마지막 시각의 반력',at:'시각',
  no_value:'수분을 흡수하지 않음',grey:'회색: 수분을 흡수하지 않는 재료의 절점입니다.',
  concentration_note:'사면체마다의 평균입니다. 농도는 재료 사이에서 뜁니다.',
  what_moisture:'고체가 수분을 흡수하는 과정(moisture.transient3d): 바깥 면에 유지하는 습도에서 재료 속 상대 습도를 Fick 법칙으로 풉니다. 불투과 재료는 흡수하지 않습니다.',
  what_hygrothermal:'같은 확산을 푼 뒤 저장 시각마다 팽윤 응력을 풉니다(mechanics.hygrothermal3d). 온도를 주면 균일한 온도 변화를 함께 넣습니다.',
  add_moisture:'수분 확산 추가',add_hygrothermal:'팽윤 응력 추가',no_support:'지지가 아직 없습니다',stress_free_humidity:'팽윤이 없는 습도',
  orthotropic:'직교이방성, 파일에 적힌 대로',orthotropic_note:'직교이방성 재료는 파일의 값과 재료 축을 그대로 씁니다. 파일에서 고치세요.',
  von_mises_note:'von Mises 응력은 등방 재료의 척도입니다. 여기의 직교이방성 재료가 파손되는지는 판단하지 못합니다.',
 })});
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const fail=m=>{throw new Error(m);};
export const isMoistureKind=type=>type===MOISTURE||type===HYGROTHERMAL;
export const isMoistureRecord=r=>r?.result===MOISTURE_RECORD||r?.result===HYGROTHERMAL_RECORD;
export const moistureName=type=>({[MOISTURE]:W.moisture,[HYGROTHERMAL]:W.hygrothermal})[type]??null;
export const moistureWhat=type=>type===HYGROTHERMAL?W.what_hygrothermal:W.what_moisture;
export const moistureRunWords=r=>r.result===HYGROTHERMAL_RECORD?W.run_hygrothermal:W.run_moisture;
/** The names of the materials given as orthotropic records. */
export const orthotropicMaterials=doc=>Object.entries(doc?.materials||{}).filter(([,m])=>isObject(m)&&isObject(m.orthotropic)).map(([n])=>n);
/** The words a material row adds for them, or ''. */
export const orthotropicWords=doc=>{const n=orthotropicMaterials(doc);return n.length?`; ${n.join(', ')}: ${W.orthotropic}`:'';};
/** The von Mises note of a run with orthotropic materials, or ''. */
export const vonMisesNote=values=>values?.von_mises_note?W.von_mises_note:'';

/** A time for people: seconds, hours from an hour, days from two days. */
export function timeText(s){
 const a=Math.abs(s),[k,u]=a>=172800?[86400,'d']:a>=3600?[3600,'h']:[1,'s'];
 return `${sig(s/k)} ${u}`;
}

// ---- the model tree -------------------------------------------------------------------------------

/** The rows the engine's refusal marks (the keys of moistureRows). */
export function markedMoistureRows(path){
 const marks=new Set();
 let m=/^physics\.[^.]+\.(prescribed_relative_humidity|supports|material_axes)\.([^.\[]+)/.exec(path);
 if(m)marks.add(`wave:${({prescribed_relative_humidity:'humidity',supports:'support',material_axes:'axes'})[m[1]]}:${m[2]}`);
 m=/^physics\.[^.]+\.(initial_relative_humidity|stress_free_relative_humidity|element_order|temperature|stress_free_temperature)$/.exec(path);
 if(m)marks.add(`wave:${m[1]==='stress_free_temperature'?'temperature':m[1]}`);
 if(/^physics\.[^.]+(\.(prescribed_relative_humidity|supports|material_axes))?$/.test(path))marks.add('wave');
 if(/^materials/.test(path))marks.add('wave:material');
 if(/^study/.test(path))marks.add('wave:study');
 return marks;
}
function materialWords(m,stress){
 if(!isObject(m))return '—';
 const words=m.impermeable?[W.impermeable]:[`D ${Array.isArray(m.diffusion_coefficient)?`(${m.diffusion_coefficient.join(', ')})`:m.diffusion_coefficient??'—'}`,`C_sat ${m.saturated_moisture_concentration??'—'}`,...(stress?[`β ${m.hygroscopic_expansion_coefficient??'—'}`]:[])];
 if(stress)words.push(isObject(m.orthotropic)?W.orthotropic:`E ${m.youngs_modulus??'—'}, ν ${m.poisson_ratio??'—'}`);
 return words.join(', ');
}
/** The material axes 1 and 2 of a region, in words. */
export const axesWords=a=>`1 (${(a?.axis_1||[]).join(', ')}), 2 (${(a?.axis_2||[]).join(', ')})`;
/** The stored times and the longest step of a moisture document's study, in words. */
export function storedTimesWords(study){
 const t=study?.time;if(!isObject(t))return '—';
 const n=(t.values||[]).length;
 return `${n} · ${n?`${t.values[0]} to ${t.values[n-1]} ${t.unit??''}`.trim():''} · ${t.maximum_step?`${W.step} ${t.maximum_step}`:W.no_step}`;
}
/** Whether a material the geometry uses lacks a value the kind needs. */
function lacksValues(m,stress){
 if(!isObject(m))return true;
 const need=[...(m.impermeable?[]:['diffusion_coefficient','saturated_moisture_concentration',...(stress?['hygroscopic_expansion_coefficient']:[])]),
  ...(stress&&!isObject(m.orthotropic)?['youngs_modulus','poisson_ratio']:[])];
 return need.some(k=>m[k]===undefined);
}
/** The tree rows of a moisture document, one per value it gives; row(key,label,level,note,problem) adds one. `used`
 * are the materials the geometry names: one without a value the kind needs marks the row. */
export function moistureRows(doc,e,row,used=[]){
 const stress=e.type===HYGROTHERMAL,held=Object.entries(e.prescribed_relative_humidity||{});
 const loose=stress&&!Object.keys(e.supports||{}).length;
 row('wave',moistureName(e.type),2,!held.length?W.no_humidity:loose?W.no_support:W.other_faces_sealed,!held.length||loose);
 row('wave:initial_relative_humidity',W.initial,3,String(e.initial_relative_humidity??'—'),e.initial_relative_humidity===undefined);
 for(const [b,v] of held)row(`wave:humidity:${b}`,W.prescribed,3,`${b} · ${v}`);
 if(stress){
  for(const [b,v] of Object.entries(e.supports||{}))row(`wave:support:${b}`,W.support,3,`${b} · ${W[v]??v}`);
  if(e.stress_free_relative_humidity!==undefined)row('wave:stress_free_relative_humidity',W.stress_free_humidity,3,String(e.stress_free_relative_humidity));
  if(e.temperature!==undefined)row('wave:temperature',W.temperature,3,`${e.temperature} · ${W.stress_free} ${e.stress_free_temperature??'—'}`);
  row('wave:element_order',W.element_order,3,String(e.element_order??1));
 }
 for(const [r,a] of Object.entries(e.material_axes||{}))row(`wave:axes:${r}`,W.axes,3,`${r} · ${axesWords(a)}`);
 row('wave:material',W.materials,3,[...new Set([...Object.keys(doc.materials||{}),...used])].map(n=>`${n} ${materialWords(doc.materials?.[n],stress)}`).join(' · ')||'—',used.some(n=>lacksValues(doc.materials?.[n],stress)));
 row('wave:study',W.study,3,storedTimesWords(doc.study),!((doc.study?.time?.values||[]).length));
}

// ---- results -------------------------------------------------------------------------------------

const q=(field,label,unit,where)=>Object.freeze({field,label,unit,title:label,where});
const HUMIDITY=q('relative_humidity',W.humidity_fraction,'','nodes'),CONCENTRATION=q('moisture_concentration',W.concentration,'kg/m³','triangles');
/** The quantities the record keeps, the default first. */
export const MOISTURE_QUANTITIES=Object.freeze({
 [MOISTURE_RECORD]:Object.freeze([HUMIDITY,CONCENTRATION]),
 [HYGROTHERMAL_RECORD]:Object.freeze([q('von_mises_stress',W.von_mises,'Pa','triangles'),q('displacement_magnitude',W.displacement,'m','nodes'),HUMIDITY,CONCENTRATION])});
export const moistureMenu=r=>(r.values.times||[]).map(t=>({index:t.index,label:`${W.time} ${t.index} · ${timeText(t.time.value)}`}));
export const TIME_WORD=W.time;
/** The entry a run opens at: the last stored time (the first is the state before the exposure). */
export const lastEntry=r=>(r.values.times||[]).length||1;
function decode(b64){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Float32Array(bytes.buffer);
}
/** One field at one stored time from the record: per surface node or per surface triangle; null when it has none. */
export function moistureValues(r,field,entry){
 const s=r.surface,n=(r.values.times||[]).length;
 if(!Number.isInteger(entry)||entry<1||entry>n)fail(`time: 1 to ${n}`);
 for(const [packed,names] of [['time_node_fields',s?.time_node_field_names],['time_triangle_fields',s?.time_triangle_field_names]]){
  const k=(names||[]).indexOf(field);if(k<0||typeof s[packed]!=='string')continue;
  const all=decode(s[packed]),size=all.length/n/names.length,at=((entry-1)*names.length+k)*size;
  return all.subarray(at,at+size);
 }
 return null;
}
/** The record keys a drawn surface does not carry. */
export const PACKED=Object.freeze(['time_node_fields','time_triangle_fields','time_node_field_names','time_triangle_field_names',
 ...['displacement_magnitude','relative_humidity','von_mises_stress','moisture_concentration'].flatMap(f=>[`${f}_min`,`${f}_max`])]);
export const moistureNote=(field,values)=>field==='relative_humidity'?((values?.impermeable_regions||[]).length?W.grey:''):
 field==='moisture_concentration'?W.concentration_note:'';
const vec=(v,unit)=>`(${v.map(x=>sig(x,4)).join(', ')}) ${unit}`;
/** The values table: the shown times, then the run's totals. */
export function moistureValueRows(v){
 const times=v.times||[],last=times[times.length-1],rows=[];
 if(last){
  rows.push([`${W.mass}, ${timeText(last.time.value)}`,`${sig(last.moisture_mass.value)} kg`]);
  if(last.maximum_von_mises_stress)rows.push([`${W.largest_vm}, ${timeText(last.time.value)}`,`${sig(last.maximum_von_mises_stress.value,4)} Pa`],
   [`${W.largest_u}, ${timeText(last.time.value)}`,`${sig(last.maximum_displacement.value,4)} m`]);
 }
 if(v.peak_von_mises_stress)rows.push([W.peak,`${sig(v.peak_von_mises_stress.value.value,4)} Pa ${W.at} ${timeText(v.peak_von_mises_stress.time.value)}, in ${v.peak_von_mises_stress.region}`]);
 for(const [r,c] of Object.entries(v.mean_moisture_concentration_by_region||{}))rows.push([`${W.mean}, ${r}`,(v.impermeable_regions||[]).includes(r)?W.no_value:`${sig(c.value)} kg/m³`]);
 for(const [k,f] of Object.entries(v.reaction_force_by_support||{}))rows.push([`${W.reaction}, ${k}`,vec(f.value,'N')]);
 rows.push([W.exposure,`${sig(v.exposure_mass.value)} kg`],[W.imbalance,`${Number(v.largest_mass_imbalance.value).toExponential(2)} kg`],[W.steps,String(v.time_steps)]);
 if(times.length<v.stored_times)rows.push([W.study,`${times.length} of ${v.stored_times} ${W.kept}`]);
 return rows;
}
/** The table over the shown times: {head, rows}. */
export function moistureTimeTable(v){
 const stress=!!v.times?.[0]?.maximum_von_mises_stress;
 return {head:[W.time,W.mass+' (kg)',W.humidity_range,...(stress?[W.largest_u+' (m)',W.largest_vm+' (Pa)']:[])],
  rows:(v.times||[]).map(t=>[timeText(t.time.value),String(sig(t.moisture_mass.value)),`${sig(t.minimum_relative_humidity.value,4)} to ${sig(t.maximum_relative_humidity.value,4)}`,
   ...(stress?[String(sig(t.maximum_displacement.value,4)),String(sig(t.maximum_von_mises_stress.value,4))]:[])])};
}
/** The probe's line. */
export function moistureProbeText(a,at){
 const wet=a.impermeable?W.no_value:`w = ${sig(a.relative_humidity.value,4)}, C = ${sig(a.moisture_concentration.value,4)} kg/m³`;
 const s=a.stress?.value;
 return `${timeText(a.time.value)}: ${wet}${s?`, |u| = ${sig(a.displacement_magnitude.value,4)} m, von Mises ${sig(a.von_mises_stress.value,4)} Pa, `+
  `σ = (${Object.entries(s).map(([c,x])=>`${c} ${sig(x,4)}`).join(', ')}) Pa`:''} ${at}`;
}
/** Compare: the last times of two runs of one kind; row(label, a, b, unit) makes one. */
export function moistureCompareRows(a,b,row){
 const end=v=>(v.times||[])[(v.times||[]).length-1]||{},x=end(a.values),y=end(b.values);
 return [row(W.mass,x.moisture_mass?.value,y.moisture_mass?.value,' kg'),
  ...(a.result===HYGROTHERMAL_RECORD?[row(W.largest_u,x.maximum_displacement?.value,y.maximum_displacement?.value,' m'),
   row(W.largest_vm,x.maximum_von_mises_stress?.value,y.maximum_von_mises_stress?.value,' Pa')]:[])];
}
