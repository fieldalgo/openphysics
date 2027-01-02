// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's explicit dynamics (mechanics.explicit_dynamics3d), solved by the run route in a spawn child
// that Cancel ends (simcase.studio.explicit3d_runs). No heat: Studio writes the one physics entry at physics.solid.
// Pure functions of the document (each edit a new document, one Undo step):
//   - Add Explicit dynamics writes physics.solid with an initial velocity of 0 in each region and no contact, and
//     a time-dependent study (0 to 1 ms in 20 outputs) unless the document has one; the tree says nothing would
//     move until a velocity, a motion, a load or a moving contact surface is given.
//   - The settings: the material (E, ν ≤ 0.45, ρ per material) and model; supports; prescribed displacement and
//     velocity per boundary and component, each a drive (a constant, a sine or a table); initial displacement and
//     velocity per region; traction per boundary and the body force density, each with an optional factor drive;
//     mass-proportional damping; contact entries (a rigid plane or sphere, μ, a displacement with a factor drive);
//     the penalty factor κ, the step, the safety factor and maximum_element_steps; the output times.
// A drive is written as text: "2 mm" (a constant), "sine 1 mm, 100 Hz, 0.5 rad" (amplitude, frequency, phase) or
// "table 0 s = 0 m/s; 5 ms = -1 m/s" (time = value pairs, one unit each); a factor drive has no value unit.
// The results: the record keeps every output time, the histories of every output, and the surface u (and with
// contact the contact force magnitude) at its kept instants, the last at the top level. The slider runs over the
// output times; an instant the record does not keep comes from a run the server holds (surface?time=k).
// The words of this module are in STRINGS (English and Korean, the same keys).
import {writtenNumber,componentsOf,listedTimes} from './workspace-number.mjs';
import {lineGraph} from './workspace-model3d-time.mjs';
import {parseTime,showTime,displayUnit} from './workspace-model3d-transient.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';

export const EXPLICIT='mechanics.explicit_dynamics3d';
export const EXPLICIT_RECORD='mechanics-explicit-dynamics3d-run-v1';
export const SOLID_KEY='solid';
export const MAX_POISSON=0.45;
export const STUDIO_BOUND=200_000_000;
export const DEFAULT_SCALE=1;

export const STRINGS=Object.freeze({
 en:Object.freeze({
  kind:'Explicit dynamics (3D)',add:'Add Explicit dynamics',remove:'Remove Explicit dynamics',
  removed:'Explicit dynamics settings removed; Undo restores them.',
  what:'Large-deformation dynamics in time by the central difference (mechanics.explicit_dynamics3d): a lumped mass, an automatic stable step, a Neo-Hookean, Mooney-Rivlin or Ogden solid or J2 plasticity; rigid planes and spheres by a penalty. No heat. Every outer face without a support, a motion or a load is free.',
  nothing_moves:'nothing would move: give an initial velocity, a prescribed motion, a load or a moving contact surface',
  material:'Material (E, ν ≤ 0.45, ρ)',material_note:'Each region\'s Young\'s modulus, Poisson ratio (above −1, at most 0.45) and mass density come from its material.',
  model:'Material model',neo_hookean:'Neo-Hookean',mooney_rivlin:'Mooney-Rivlin',ogden:'Ogden',j2_plasticity:'J2 plasticity',hardening:'hardening',
  plasticity:'Plasticity',largest_ep:'Largest equivalent plastic strain',plastic_work:'Plastic work D_p',pressure_range:'Pressure range (tension positive)',
  supports:'Support',prescribed_displacement:'Prescribed displacement',prescribed_velocity:'Prescribed velocity',
  initial_displacement:'Initial displacement',initial_velocity:'Initial velocity',traction:'Traction',body_force:'Body force density',
  damping:'Mass-proportional damping',contact:'Contact',plane:'rigid plane',sphere:'rigid sphere',friction:'μ',
  kappa:'Penalty factor κ',step:'Time step',automatic:'automatic',safety:'Safety factor',limit:'maximum_element_steps',
  cap:'Contact step limit β (ω_c dt ≤ β)',no_cap:'none',viscosity:'Artificial viscosity: C_l, C_q',viscosity_empty:'empty: off; 0.06, 1.2 are the engine\'s factors',step_row:'The step (κ, Δt, s, β)',
  study:'Output times',drive_help:'A drive: 2 mm (constant), sine 1 mm, 100 Hz, 0.5 rad, or table 0 s = 0 m/s; 5 ms = -1 m/s.',
  factor_help:'A factor drive (no unit): 1, sine 1, 100 Hz, or table 0 s = 0; 2 ms = 1. Empty: constant.',
  cost:'Cost before the run',cost_after_mesh:'The cost (the stable step, the steps and the element-steps) is given after the mesh step, before the solve starts; mesh first to see it here.',
  bound:'Studio runs up to 200,000,000 element-steps; a longer run goes through Python (simcase.run) or the command line.',
  run:'Displacement (deformed) · explicit dynamics',time:'Output time',interpolated:'interpolated between two steps',
  not_kept:'This output time is not kept in the record; Recompute the run to see it.',kept:'times kept',
  scale:'Deformation scale',scale_label:'Deformation × {s} (not to scale)',true_scale:'Deformation × 1 (true scale)',
  no_stress:'This kind gives no stress field: its fields are the displacement, the velocity and the contact force.',
  energy:'Energies',balance:'Energy balance error',ratio:'of the energy scale',contact_force:'Total contact force',gap:'Smallest gap',
  chatter:'The sampled contact force on unstructured faces chatters at the penalty frequency; read its effect from the momentum change below, which is the contact\'s impulse only when no other force acts.',
  impulse:'Momentum change over the run (impulse of every force)',other_forces:'Other forces',not_contact:'Not the contact\'s impulse alone: {list} act as well.',force_supports:'supports',force_prescribed_displacement:'prescribed displacements',force_prescribed_velocity:'prescribed velocities',force_traction:'tractions',force_body_force_density:'the body force',force_mass_proportional_damping_coefficient:'damping',warning:'Warning',accepted:'acknowledged',
  absence:'A run without these warnings is not thereby accurate: they check the energy balance, the penetration and how finely the contact is resolved in space and time only.',
  hint:'In a contact run with this warning, lower contact_step_limit to 0.35 or 0.25. The energy is made where face nodes enter and leave contact, and it grows steeply with omega_c dt.',
  steps_taken:'Steps taken',rollbacks:'rollbacks',largest_u:'Largest |u| (every output)',largest_v:'Largest |v| (every output)',ringing:'About the largest |v|',rings:'with the ringing of a step front',ringing_note:'The front of a velocity step rings: in 31 of 32 elastic bars the largest speed was 11 to 53 % above the exact one, whatever the element size, and the mean behind the front was within 5 % in 30. The largest stress and pressure ring alike: 23 to 48 % above in 48 bars. artificial_viscosity lowers the ringing, and a short smooth pulse with it.',
  final_k:'Kinetic energy at the end',outputs:'Outputs',stopped:'The run stopped',stopped_earlier:'An earlier version of this model stopped; the model has been edited since',
  K:'K (kinetic)',W:'W (strain)',D_p:'D_p (plastic work)',D_q:'D_q (artificial viscosity)',W_ext:'W_ext (external work)',D:'D (damping)',E_c:'E_c (contact)',D_f:'D_f (friction)',W_s:'W_s (rigid surfaces)',
  fields:'Colour by',u:'|u|',v:'|v|',fc:'Contact force |f| per node',
  probe_time:'Probe at this time',probe_all:'Probe over time',export_history:'History (CSV)',export_surface:'Surface at this time (CSV)',export_probe:'Probe over time (CSV)'}),
 ko:Object.freeze({
  kind:'양해법 동역학 (3D)',add:'양해법 동역학 추가',remove:'양해법 동역학 제거',
  removed:'양해법 동역학 설정을 제거했습니다. 실행 취소로 되돌립니다.',
  what:'중앙 차분으로 시간을 따라 푸는 대변형 동역학(mechanics.explicit_dynamics3d): 집중 질량, 자동 안정 시간 간격, Neo-Hookean·Mooney-Rivlin·Ogden 고체나 J2 소성, 벌칙법으로 다루는 강체 평면과 구. 열은 없습니다. 지지·운동·하중이 없는 바깥 면은 자유입니다.',
  nothing_moves:'움직이는 것이 없음: 초기 속도, 지정 운동, 하중, 움직이는 접촉면 가운데 하나를 주십시오',
  material:'재료 (E, ν ≤ 0.45, ρ)',material_note:'각 영역의 영률, 푸아송 비(−1 초과, 0.45 이하), 밀도는 그 재료에서 가져옵니다.',
  model:'재료 모델',neo_hookean:'Neo-Hookean',mooney_rivlin:'Mooney-Rivlin',ogden:'Ogden',j2_plasticity:'J2 소성',hardening:'경화',
  plasticity:'소성',largest_ep:'최대 등가 소성 변형률',plastic_work:'소성 일 D_p',pressure_range:'압력 범위 (인장이 양수)',
  supports:'지지',prescribed_displacement:'지정 변위',prescribed_velocity:'지정 속도',
  initial_displacement:'초기 변위',initial_velocity:'초기 속도',traction:'표면력',body_force:'체적력 밀도',
  damping:'질량 비례 감쇠',contact:'접촉',plane:'강체 평면',sphere:'강체 구',friction:'μ',
  kappa:'벌칙 계수 κ',step:'시간 간격',automatic:'자동',safety:'안전 계수',limit:'maximum_element_steps',
  cap:'접촉 간격 상한 β (ω_c dt ≤ β)',no_cap:'없음',viscosity:'인공 점성: C_l, C_q',viscosity_empty:'비우면 꺼짐, 0.06, 1.2가 엔진의 계수',step_row:'시간 간격 (κ, Δt, s, β)',
  study:'출력 시각',drive_help:'구동: 2 mm(상수), sine 1 mm, 100 Hz, 0.5 rad, 또는 table 0 s = 0 m/s; 5 ms = -1 m/s.',
  factor_help:'계수 구동(단위 없음): 1, sine 1, 100 Hz, 또는 table 0 s = 0; 2 ms = 1. 비우면 상수입니다.',
  cost:'실행 전 비용',cost_after_mesh:'비용(안정 시간 간격, 단계 수, 요소-단계 수)은 메시 단계 뒤, 풀이 전에 나옵니다. 여기서 보려면 먼저 메시를 만드십시오.',
  bound:'Studio는 요소-단계 200,000,000까지 실행합니다. 더 긴 실행은 Python(simcase.run)이나 명령줄로 하십시오.',
  run:'변위(변형) · 양해법 동역학',time:'출력 시각',interpolated:'두 단계 사이에서 보간됨',
  not_kept:'이 출력 시각은 기록에 남아 있지 않습니다. 보려면 실행을 다시 계산하십시오.',kept:'개 시각 보관',
  scale:'변형 배율',scale_label:'변형 × {s} (실제 크기 아님)',true_scale:'변형 × 1 (실제 크기)',
  no_stress:'이 종류는 응력장을 주지 않습니다. 장은 변위, 속도, 접촉력입니다.',
  energy:'에너지',balance:'에너지 수지 오차',ratio:'에너지 척도 대비',contact_force:'전체 접촉력',gap:'최소 간극',
  chatter:'비정렬 면에서 샘플링한 접촉력은 벌칙 진동수로 떨립니다. 그 효과는 아래의 운동량 변화로 읽으며, 다른 힘이 없을 때만 그것이 접촉의 충격량입니다.',
  impulse:'실행 동안의 운동량 변화 (모든 힘의 충격량)',other_forces:'다른 힘',not_contact:'접촉만의 충격량이 아닙니다: {list}도 작용합니다.',force_supports:'지지',force_prescribed_displacement:'정해진 변위',force_prescribed_velocity:'정해진 속도',force_traction:'표면력',force_body_force_density:'체적력',force_mass_proportional_damping_coefficient:'감쇠',warning:'경고',accepted:'확인됨',
  absence:'이 경고가 없다고 정확한 실행인 것은 아닙니다. 경고는 에너지 수지, 침투, 접촉의 공간·시간 분해만 확인합니다.',
  hint:'접촉 실행에서 이 경고가 나오면 contact_step_limit를 0.35나 0.25로 낮추세요. 에너지는 면 절점이 접촉에 드나드는 곳에서 생기고, omega_c dt에 따라 가파르게 커집니다.',
  steps_taken:'진행한 단계',rollbacks:'되돌림',largest_u:'최대 |u| (모든 출력)',largest_v:'최대 |v| (모든 출력)',ringing:'최대 |v|에 대해',rings:'계단 앞면의 떨림이 들어 있음',ringing_note:'속도 계단의 앞면은 떨립니다. 탄성 봉 32개 중 31개에서 최대 속도는 요소 크기와 상관없이 정확한 값보다 11~53 % 컸고, 앞면 뒤의 평균은 30개에서 5 % 안이었습니다. 가장 큰 응력과 압력도 같이 떨립니다. 봉 48개에서 23~48 % 컸습니다. artificial_viscosity는 이 떨림을 줄이고, 짧고 매끈한 파도 함께 줄입니다.',
  final_k:'끝의 운동 에너지',outputs:'출력',stopped:'실행이 멈췄습니다',stopped_earlier:'이 모델의 이전 판이 멈췄고, 그 뒤 모델이 고쳐졌습니다',
  K:'K (운동)',W:'W (변형)',D_p:'D_p (소성 일)',D_q:'D_q (인공 점성)',W_ext:'W_ext (외부 일)',D:'D (감쇠)',E_c:'E_c (접촉)',D_f:'D_f (마찰)',W_s:'W_s (강체면)',
  fields:'색 기준',u:'|u|',v:'|v|',fc:'절점별 접촉력 |f|',
  probe_time:'이 시각에서 탐침',probe_all:'시간에 따른 탐침',export_history:'이력 (CSV)',export_surface:'이 시각의 표면 (CSV)',export_probe:'시간에 따른 탐침 (CSV)'})});
const W=STRINGS.en;

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
const keyOf=doc=>{const p=doc?.physics;const keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
/** The explicit dynamics entry of the document, or null. */
export const explicitOf=doc=>{const e=entryOf(doc);return e&&e.type===EXPLICIT?e:null;};
export const isExplicitRecord=r=>r?.result===EXPLICIT_RECORD;

// ---- the document -------------------------------------------------------------------------------

const ZERO=['0 m/s','0 m/s','0 m/s'];
/** Add Explicit dynamics: {doc, notice}; regions: the model's region names (each gets an initial velocity of 0). */
export function addExplicit(doc,regions=[]){
 if(explicitOf(doc))return {doc,notice:null};
 refuseSwitch(doc,EXPLICIT);
 const out=copy(doc),had=entryOf(doc);
 out.physics={[SOLID_KEY]:{type:EXPLICIT,initial_velocity:Object.fromEntries(regions.map(r=>[r,[...ZERO]]))}};
 if(!isObject(out.study)||out.study.type!=='transient'||!listedTimes(out.study.time).length)
  out.study={type:'transient',time:{unit:'ms',values:Array.from({length:21},(_,k)=>Number((k*0.05).toPrecision(12)))}};
 return {doc:out,notice:had?`${had.type} settings removed; Undo restores them.`:null};
}
export function removeExplicit(doc){
 const key=keyOf(doc);if(!explicitOf(doc))return {doc,notice:null};
 const out=copy(doc);delete out.physics[key];if(!Object.keys(out.physics).length)delete out.physics;
 return {doc:out,notice:W.removed};
}
function withEntry(doc){
 if(!explicitOf(doc))fail(`Add ${W.kind} first.`);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}
const NUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
/** A quantity as written ("2 mm"), or a plain number when unit is '' (a factor). */
function quantity(raw,what,{unit=true,positive=false,nonnegative=false}={}){
 const m=NUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number${unit?' and a unit':''}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 if(positive&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be positive.`);
 if(nonnegative&&!(v>=0))fail(`${what[0].toUpperCase()+what.slice(1)} must not be negative.`);
 if(!unit){if(m[2]!==undefined)fail(`${what[0].toUpperCase()+what.slice(1)} has no unit.`);return v;}
 if(m[2]===undefined)fail(`Give ${what} a unit.`);
 return `${writtenNumber(m[1])} ${m[2].trim()}`;
}
const vector=(raw,what)=>{
 const parts=Array.isArray(raw)?raw:String(raw??'').split(',');
 if(parts.length!==3)fail(`${what}: three components, x, y and z, separated by commas.`);
 return parts.map(p=>quantity(p,`a ${what} component`));
};
/**
 * A drive as text, as the document writes it: a constant ("2 mm"; a number for a factor), a sine
 * ("sine 1 mm, 100 Hz, 0.5 rad") or a table ("table 0 s = 0 m/s; 5 ms = -1 m/s"). factor: no value unit.
 */
export function parseDrive(raw,{factor=false,what='the drive'}={}){
 const text=String(raw??'').trim();if(!text)fail(`Enter ${what}.`);
 const sine=/^sine\s+(.+)$/i.exec(text),table=/^table\s+(.+)$/i.exec(text);
 if(sine){
  const parts=sine[1].split(',').map(s=>s.trim());
  if(parts.length<2||parts.length>3)fail('A sine drive gives its amplitude, frequency and optional phase: sine 1 mm, 100 Hz, 0.5 rad.');
  const out={waveform:'sine',amplitude:factor?quantity(parts[0],'the amplitude',{unit:false}):quantity(parts[0],'the amplitude'),
   frequency:quantity(parts[1],'the frequency',{positive:true})};
  if(parts[2]!==undefined)out.phase=quantity(parts[2],'the phase');
  return out;
 }
 if(table){
  const pairs=table[1].split(';').map(s=>s.trim()).filter(Boolean).map(p=>{const [t,v]=p.split('=').map(s=>s?.trim());
   if(t===undefined||v===undefined)fail('A table drive gives time = value pairs separated by semicolons.');return [t,v];});
  if(pairs.length<2)fail('A table drive gives at least two points.');
  const times=pairs.map(([t])=>parseTime(t));
  for(let i=1;i<times.length;i++)if(!(times[i]>times[i-1]))fail('The table\'s times increase strictly.');
  const out={waveform:'table',time:{unit:'s',values:times}};
  if(factor){out.values={values:pairs.map(([,v])=>quantity(v,'a table value',{unit:false}))};return out;}
  const read=pairs.map(([,v])=>{const m=NUM.exec(v);if(!m||m[2]===undefined)fail('Each table value has a number and a unit.');return [Number(m[1]),m[2].trim()];});
  const units=[...new Set(read.map(([,u])=>u))];if(units.length!==1)fail('A table\'s values share one unit.');
  out.values={unit:units[0],values:read.map(([v])=>v)};return out;
 }
 return factor?quantity(text,what,{unit:false}):quantity(text,what);
}
/** The text of a drive as written (the inverse of parseDrive, for the fields). */
export function driveText(d){
 if(!isObject(d))return String(d??'');
 if(d.waveform==='sine')return `sine ${d.amplitude}, ${d.frequency}${d.phase!==undefined?`, ${d.phase}`:''}`;
 const t=Array.isArray(d.time)?d.time:d.time?.values??[],tu=Array.isArray(d.time)?'s':d.time?.unit??'s',v=Array.isArray(d.values)?d.values:d.values?.values??[],vu=Array.isArray(d.values)?'':d.values?.unit??'';
 return `table ${t.map((x,k)=>`${x} ${tu} = ${v[k]}${vu?` ${vu}`:''}`).join('; ')}`;
}
const NAME=/^[A-Za-z_][A-Za-z0-9_.]*$/;
const named=(raw,what)=>{const k=String(raw??'').trim();if(!NAME.test(k))fail(`Enter the ${what} name.`);return k;};
const put=(e,key,name,value)=>{e[key]={...(isObject(e[key])?e[key]:{}),[name]:value};};
const drop=(e,key,name)=>{if(!isObject(e[key]))return;delete e[key][name];if(!Object.keys(e[key]).length)delete e[key];};

/**
 * A form's edit: {doc, selection}. kind: support {name, kind}, pd / pv {name, x, y, z} (each a drive, empty: free),
 * id / iv {region, vector}, tr {name, vector, factor}, bf {vector, factor}, contact {name, boundary, surface ('plane'
 * or 'sphere'), point|center, normal, radius, mu, move, factor}.
 */
export function explicitForm(doc,kind,f){
 const {out,e}=withEntry(doc);
 if(kind==='support'){const name=named(f.name,'boundary');if(!['fixed','roller'].includes(f.kind))fail('A support is Fixed or Roller.');
  put(e,'supports',name,f.kind);return {doc:out,selection:`ex:support:${name}`};}
 if(kind==='pd'||kind==='pv'){
  const key=kind==='pd'?'prescribed_displacement':'prescribed_velocity',other=kind==='pd'?'prescribed_velocity':'prescribed_displacement',name=named(f.name,'boundary');
  const held={};for(const a of ['x','y','z']){const raw=String(f[a]??'').trim();if(raw)held[a]=parseDrive(raw,{what:`the ${a} drive`});}
  if(!Object.keys(held).length)fail('Give at least one of x, y and z.');
  for(const a of Object.keys(held))if(e[other]?.[name]?.[a]!==undefined)fail(`${name} ${a} is prescribed twice (a displacement and a velocity); give each component one motion.`);
  if(e.supports?.[name]!==undefined)fail(`${name} also has a support; give that boundary one entry.`);
  put(e,key,name,held);return {doc:out,selection:`ex:${kind}:${name}`};}
 if(kind==='id'||kind==='iv'){const key=kind==='id'?'initial_displacement':'initial_velocity',region=named(f.region,'region');
  put(e,key,region,vector(f.vector,kind==='id'?'displacement':'velocity'));return {doc:out,selection:`ex:${kind}:${region}`};}
 if(kind==='tr'||kind==='bf'){const value=vector(f.vector,kind==='tr'?'traction':'body force density'),raw=String(f.factor??'').trim();
  const load=raw?{value,factor:parseDrive(raw,{factor:true,what:'the factor'})}:value;
  if(kind==='tr'){const name=named(f.name,'boundary');put(e,'traction',name,load);return {doc:out,selection:`ex:tr:${name}`};}
  e.body_force_density=load;return {doc:out,selection:'ex:bf'};}
 if(kind==='contact'){
  const name=named(f.name,'contact'),entry={boundary:named(f.boundary,'boundary')};
  if(f.surface==='sphere')entry.rigid_sphere={center:vector(f.point,'centre'),radius:quantity(f.radius,'the radius',{positive:true})};
  else{const n=String(f.normal??'').split(',').map(s=>Number(s.trim()));
   if(n.length!==3||n.some(v=>!Number.isFinite(v)))fail('The normal has three numbers, x, y and z.');if(!n.some(v=>v!==0))fail('The normal must not be zero.');
   entry.rigid_plane={point:vector(f.point,'point'),normal:n};}
  if(String(f.mu??'').trim())entry.friction_coefficient=quantity(f.mu,'μ',{unit:false,nonnegative:true});
  if(String(f.move??'').trim()){const value=vector(f.move,'displacement'),raw=String(f.factor??'').trim();
   entry.displacement=raw?{value,factor:parseDrive(raw,{factor:true,what:'the factor'})}:value;}
  const all=isObject(e.contact)?e.contact:{};if(!(name in all)&&Object.keys(all).length>=16)fail('At most 16 contact entries.');
  put(e,'contact',name,entry);return {doc:out,selection:`ex:contact:${name}`};}
 fail(`Unknown edit ${kind}.`);
}
/** Delete an entry named by its tree key (ex:support:z0, ex:pd:x1, ex:iv:steel, ex:tr:right, ex:bf, ex:contact:wall). */
export function deleteExplicit(doc,key){
 const {out,e}=withEntry(doc),m=/^ex:(support|pd|pv|id|iv|tr|contact):(.+)$/.exec(key);
 if(key==='ex:bf'){delete e.body_force_density;return out;}
 if(!m)fail(`Nothing to delete at ${key}.`);
 drop(e,{support:'supports',pd:'prescribed_displacement',pv:'prescribed_velocity',id:'initial_displacement',iv:'initial_velocity',tr:'traction',contact:'contact'}[m[1]],m[2]);
 return out;
}
/** The artificial viscosity of an entry as the field shows it: C_l, C_q with the engine's defaults; empty when off. */
export function viscosityText(e){
 const v=e?.artificial_viscosity;
 return isObject(v)?`${v.linear_bulk_viscosity_coefficient??0.06}, ${v.quadratic_bulk_viscosity_coefficient??1.2}`:'';
}
/**
 * One value field: key E:<material>, nu:<material>, rho:<material>, model, c01, kappa, time_step, safety_factor,
 * maximum_element_steps, damping, viscosity, accept:<code>, times; an empty value removes an optional key.
 */
export function setExplicitValue(doc,key,raw){
 const {out,e}=withEntry(doc),text=String(raw??'').trim(),[k,arg]=key.split(':');
 if(k==='E'||k==='nu'||k==='rho'){const m=out.materials?.[arg];if(!isObject(m))fail(`No material ${arg}.`);
  if(k==='nu'){const v=quantity(text,'the Poisson ratio',{unit:false});if(!(v>-1&&v<=MAX_POISSON))fail(`The Poisson ratio is above −1 and at most ${MAX_POISSON} for explicit dynamics.`);m.poisson_ratio=v;}
  else m[k==='E'?'youngs_modulus':'mass_density']=quantity(text,k==='E'?"Young's modulus":'the mass density',{positive:true});
  return out;}
 if(k==='model'){if(!text||text==='neo_hookean'){delete e.model;return out;}
  if(text==='mooney_rivlin')e.model={type:'mooney_rivlin',c01_fraction:e.model?.c01_fraction??0.3};
  else if(text==='ogden')e.model={type:'ogden',terms:e.model?.terms??[{weight:1,exponent:2}]};
  else fail('The material model is neo_hookean, mooney_rivlin or ogden.');return out;}
 if(k==='c01'){if(e.model?.type!=='mooney_rivlin')fail('Choose Mooney-Rivlin first.');const v=quantity(text,'the C01 fraction',{unit:false});
  if(!(v>=0&&v<1))fail('The C01 fraction is at least 0 and below 1.');e.model.c01_fraction=v;return out;}
 const optional={kappa:'contact_penalty_factor',time_step:'time_step',safety_factor:'safety_factor',
  maximum_element_steps:'maximum_element_steps',damping:'mass_proportional_damping_coefficient'}[k];
 if(optional){if(!text){delete e[optional];return out;}
  if(k==='time_step'||k==='damping')e[optional]=quantity(text,k==='time_step'?'the time step':'the damping coefficient',{positive:k==='time_step',nonnegative:true});
  else if(k==='maximum_element_steps'){const v=Number(text);if(!Number.isInteger(v)||v<1)fail('maximum_element_steps is a whole number, at least 1.');e[optional]=v;}
  else{const v=quantity(text,k==='kappa'?'κ':'the safety factor',{unit:false,positive:true});if(k==='safety_factor'&&v>1)fail('The safety factor is above 0 and at most 1.');e[optional]=v;}
  return out;}
 if(k==='viscosity'){   // empty: off; C_l alone keeps the engine's C_q
  if(!text){delete e.artificial_viscosity;return out;}
  const parts=text.split(/[,;]/).map(s=>s.trim());if(parts.length>2||parts.some(s=>!s))fail('Give the artificial viscosity as C_l or C_l, C_q.');
  const [l,c]=parts.map(s=>{const v=quantity(s,'the artificial viscosity',{unit:false});if(!(v>=0))fail('The artificial viscosity factors are at least 0.');return v;});
  e.artificial_viscosity={linear_bulk_viscosity_coefficient:l,...(c===undefined?{}:{quadratic_bulk_viscosity_coefficient:c})};return out;}
 if(k==='contact_step_limit'){   // empty: the engine's default 0.5; null or none: no cap
  if(!text){delete e.contact_step_limit;return out;}
  if(/^(null|none)$/i.test(text)){e.contact_step_limit=null;return out;}
  const v=quantity(text,'the contact step limit',{unit:false});if(!(v>0&&v<2))fail('The contact step limit is above 0 and below 2, or null for none.');
  e.contact_step_limit=v;return out;}
 if(k==='accept'){if(!text){if(isObject(e.accept)){delete e.accept[arg];if(!Object.keys(e.accept).length)delete e.accept;}return out;}
  e.accept={...(isObject(e.accept)?e.accept:{}),[arg]:text};return out;}
 fail(`Unknown setting ${key}.`);
}
/** The output times from a range (start, stop, outputs) or a list; at least two, increasing. */
export function setExplicitTimes(doc,{start,stop,steps,list}){
 let values;
 if(String(list??'').trim())values=String(list).split(/[,;\s]+(?![a-zµ])/i).map(s=>s.trim()).filter(Boolean).map(parseTime);
 else{const a=parseTime(start),b=parseTime(stop),n=Number(steps);if(!Number.isInteger(n)||n<1)fail('Intervals: a whole number, at least 1.');
  values=Array.from({length:n+1},(_,k)=>Number((a+(b-a)*k/n).toPrecision(12)));}
 if(values.length<2)fail('Enter at least two output times.');
 for(let i=1;i<values.length;i++)if(!(values[i]>values[i-1]))fail('Output times increase.');
 const out=copy(doc);out.study={type:'transient',time:{unit:'s',values}};return out;
}

/** Whether anything would move: a non-zero initial velocity or displacement, a prescribed motion, a load, a moving surface. */
export function somethingMoves(e){
 const nonzero=v=>componentsOf(v).some(x=>Number(NUM.exec(String(x))?.[1])!==0);
 if(Object.values(e.initial_velocity||{}).some(nonzero)||Object.values(e.initial_displacement||{}).some(nonzero))return true;
 if(Object.keys(e.prescribed_displacement||{}).length||Object.keys(e.prescribed_velocity||{}).length)return true;
 if(Object.keys(e.traction||{}).length||e.body_force_density!==undefined)return true;
 return Object.values(e.contact||{}).some(c=>c.displacement!==undefined);
}

// ---- the tree -----------------------------------------------------------------------------------

const isVector=v=>Array.isArray(v)||isObject(v)&&Array.isArray(v.values);
/** A vector as a list of texts, "1 m/s, 0 m/s, 0 m/s", or a vector and its factor in time. */
export const vectorText=v=>isVector(v)?componentsOf(v).join(', '):isObject(v)&&isVector(v.value)?`${componentsOf(v.value).join(', ')} × ${driveText(v.factor)}`:String(v);
const vec=v=>isVector(v)?`(${vectorText(v)})`:isObject(v)&&isVector(v.value)?`(${componentsOf(v.value).join(', ')}) × ${driveText(v.factor)}`:String(v);
/** A contact as the document gives it, its vectors as lists. */
export const contactText=c=>JSON.stringify(c,(k,v)=>['center','point','normal','displacement','value'].includes(k)&&isObject(v)&&Array.isArray(v.values)?componentsOf(v):v);
/** The tree rows (in place of Heat transfer's); run: the kept run's record (its warnings mark the rows). */
export function explicitRows(doc,check=null,run=null){
 const e=explicitOf(doc);if(!e)return [];
 const path=check?.run?.ok===false?check.run.path||'':'',marked=p=>!!path&&path.startsWith(p);
 const warn=code=>(isExplicitRecord(run)?run.values?.warnings||[]:[]).find(w=>w.code===code)||null;
 const energy=warn('W-EXPLICIT-ENERGY-BALANCE'),pen=warn('W-PENETRATION');
 const all=isExplicitRecord(run)?run.values?.warnings||[]:[],at=p=>all.filter(w=>w.code!=='W-PENETRATION'&&(w.path===p||(w.path||'').startsWith(`${p}.`)));
 const words=ws=>ws.map(w=>` · ${W.warning} ${w.code}${w.acknowledged?` (${W.accepted})`:''}`).join('');
 const keys=['youngs_modulus','poisson_ratio','mass_density'];
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&keys.some(k=>p[k]===undefined)).map(([n])=>n);
 const moves=somethingMoves(e);
 const rows=[{key:'ex',label:W.kind,level:2,note:moves?'':W.nothing_moves,problem:!moves||path===`physics.${keyOf(doc)}`},
  {key:'ex:material',label:W.material,level:3,note:`${W[e.model?.type??'neo_hookean']??e.model?.type}${e.model?.type==='j2_plasticity'?` (${e.model.hardening??'linear'} ${W.hardening})`:''}${missing.length?`; not set for ${missing.join(', ')}`:''}`,problem:marked('materials.')||!!missing.length}];
 // each entry's own warnings (W-EXPLICIT-PLASTIC-SHOCK) by their paths
 const each=(key,kind,label,note)=>Object.entries(e[key]||{}).forEach(([n,v])=>{const own=at(`physics.${keyOf(doc)}.${key}.${n}`);
  rows.push({key:`ex:${kind}:${n}`,label:`${label} · ${n}`,level:3,note:note(v)+words(own),warning:own[0]??null,problem:marked(`physics.${keyOf(doc)}.${key}.${n}`)});});
 each('supports','support',W.supports,v=>String(v));
 each('prescribed_displacement','pd',W.prescribed_displacement,v=>Object.entries(v).map(([a,d])=>`${a} ${driveText(d)}`).join(', '));
 each('prescribed_velocity','pv',W.prescribed_velocity,v=>Object.entries(v).map(([a,d])=>`${a} ${driveText(d)}`).join(', '));
 each('initial_displacement','id',W.initial_displacement,vec);
 each('initial_velocity','iv',W.initial_velocity,vec);
 each('traction','tr',W.traction,vec);
 if(e.body_force_density!==undefined)rows.push({key:'ex:bf',label:W.body_force,level:3,note:vec(e.body_force_density),problem:marked(`physics.${keyOf(doc)}.body_force_density`)});
 if(e.mass_proportional_damping_coefficient!==undefined)rows.push({key:'ex:damping',label:W.damping,level:3,note:String(e.mass_proportional_damping_coefficient),problem:false});
 Object.entries(e.contact||{}).forEach(([n,c])=>rows.push({key:`ex:contact:${n}`,label:`${W.contact} · ${n}`,level:3,
  note:`${c.boundary} · ${c.rigid_sphere?W.sphere:W.plane}${c.friction_coefficient!==undefined?` · μ ${c.friction_coefficient}`:''}${c.displacement!==undefined?' · moving':''}`+
   (pen?` · ${W.warning} W-PENETRATION${pen.acknowledged?` (${W.accepted})`:''}`:'')+words(at(`physics.${keyOf(doc)}.contact.${n}`)),   // the contact's own warnings by their paths
  warning:pen??at(`physics.${keyOf(doc)}.contact.${n}`)[0]??null,problem:marked(`physics.${keyOf(doc)}.contact.${n}`)}));
 rows.push({key:'ex:step',label:W.step_row,level:3,
  warning:at(`physics.${keyOf(doc)}.contact_penalty_factor`)[0]??null,
  note:`κ ${e.contact_penalty_factor??'1'} · ${e.time_step??W.automatic} · ${e.safety_factor??'0.9'} · β ${e.contact_step_limit===null?W.no_cap:e.contact_step_limit??'0.5'}${isObject(e.artificial_viscosity)?` · C ${viscosityText(e)}`:''}${e.maximum_element_steps!==undefined?` · ≤ ${e.maximum_element_steps}`:''}`+words(at(`physics.${keyOf(doc)}.contact_penalty_factor`)),
  problem:marked(`physics.${keyOf(doc)}.time_step`)||marked(`physics.${keyOf(doc)}.safety_factor`)||marked(`physics.${keyOf(doc)}.artificial_viscosity`)});
 if(energy)rows.push({key:'ex:study-warning',label:`${W.warning} W-EXPLICIT-ENERGY-BALANCE`,level:3,warning:energy,
  note:energy.acknowledged?`${W.accepted}: ${energy.acknowledged}`:energy.message,problem:false});
 return rows;
}

// ---- the cost before the run --------------------------------------------------------------------

const count=n=>Number(n).toLocaleString('en-US');
/** The cost words of an estimate (the check's run part on a kept mesh, or the run's status), as the kind gives them. */
export function costText(e){
 if(!e||e.element_steps===undefined)return '';
 return `${count(e.element_steps)} element-steps (${count(e.steps)} steps of ${sig(e.time_step,4)} s on ${count(e.tetrahedra)} tetrahedra; `+
  `the stable step ${sig(e.stable_time_step,4)} s${e.automatic?', automatic':''}${e.contact_step_limited?`, set by the contact step cap ${sig(e.contact_step_cap,4)} s`:''}); ${e.words.split('; roughly ')[1]?`roughly ${e.words.split('; roughly ')[1]}`:''}`.replace(/; $/,'');
}

// ---- the record ---------------------------------------------------------------------------------

/** The output times of a record (seconds). */
export const outputTimes=r=>r?.time?.values??r?.values?.history?.x?.values??[];
/** The kept instant of output index k, or null. */
export const keptStep=(r,k)=>(r?.steps||[]).find(s=>s.index===k)||null;
export const lastIndex=r=>outputTimes(r).length-1;
/** The output index run i shows: the one chosen for it when it is one of this run's, else its last. */
export const shownOutput=(chosen,i,r)=>{const k=chosen.get(i),last=lastIndex(r);return Number.isInteger(k)&&k>=0&&k<=last?k:last;};
const interpolatedAt=(r,k)=>!!(r?.values?.history?.interpolated??[])[k];
/** The slider's words at output index k: the time, the index of the count, interpolated when it is. */
export function timeLabel(r,k){
 const t=outputTimes(r);
 return `t = ${showTime(t[k],t)} (${k+1} of ${t.length})${interpolatedAt(r,k)?` · ${W.interpolated}`:''}`;
}
/** The kept-instants line: "M of S times kept". */
export const keptText=r=>r?.kept_instants?.words??'';

function decode(b64,Type){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);
 return new Type(bytes.buffer);
}
function encode(arr){
 const bytes=new Uint8Array(arr.buffer,arr.byteOffset,arr.byteLength);let s='';
 for(let i=0;i<bytes.length;i+=0x8000)s+=String.fromCharCode(...bytes.subarray(i,i+0x8000));
 return btoa(s);
}
const range=values=>{let lo=Infinity,hi=-Infinity;for(const v of values){if(v<lo)lo=v;if(v>hi)hi=v;}return {lo,hi};};
/** The fields the page colours by: |u| (the default) and its components, |v| and its components, the contact force. */
export function quantitiesOf(r){
 const q=(field,label,unit)=>({field,label,unit,title:label});
 const contact=Object.keys(r?.document?.physics?.[Object.keys(r?.document?.physics||{})[0]]?.contact||{}).length>0;
 return [q('displacement_magnitude',W.u,'m'),...['x','y','z'].map(a=>q(`displacement_${a}`,`u_${a}`,'m')),
  q('velocity_magnitude',W.v,'m/s'),...['x','y','z'].map(a=>q(`velocity_${a}`,`v_${a}`,'m/s')),
  ...(contact?[q('contact_force_magnitude',W.fc,'N')]:[])];
}
/** Whether a field at output index k comes from the record (its kept instants keep u and the contact force). */
export const fromRecord=(r,field,k)=>!!keptStep(r,k)&&(field.startsWith('displacement')||field==='contact_force_magnitude');
/**
 * The surface the view loads for output index k: positions moved by scale × u, coloured by the field; from the
 * record's kept instant, or a live answer (surface?time=k&field=f: its values and u). null when neither holds it.
 */
export function explicitSurface(r,field,k,{live=null,scale=DEFAULT_SCALE}={}){
 const s=r.surface,step=keptStep(r,k),own=fromRecord(r,field,k);
 if(!own&&!live)return null;
 const rest=decode(s.positions,Float32Array),n=rest.length/3;
 const u=own?decode(step.displacement,Float32Array):decode(live.displacement,Float32Array);
 const positions=new Float32Array(rest.length);for(let j=0;j<rest.length;j++)positions[j]=rest[j]+scale*u[j];
 let values;
 if(!own)values=decode(live.values,Float32Array);
 else if(field==='contact_force_magnitude')values=decode(step.contact_force_magnitude,Float32Array);
 else{values=new Float32Array(n);const c={displacement_x:0,displacement_y:1,displacement_z:2}[field];
  for(let i=0;i<n;i++)values[i]=c===undefined?Math.hypot(u[3*i],u[3*i+1],u[3*i+2]):u[3*i+c];}
 const {lo,hi}=range(values),unit=quantitiesOf(r).find(q=>q.field===field)?.unit??'m';
 const base={...s,temperature_min:{value:lo,unit},temperature_max:{value:hi,unit},field,time_index:k};
 for(const key of ['displacement','displacement_magnitude','values','minimum','maximum'])delete base[key];
 return {...base,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values)};
}
/** The scale line: 1 is the true scale; any other scale is labelled on the picture. */
export const scaleText=s=>Number(s)===1?W.true_scale:W.scale_label.replace('{s}',String(s));

// ---- values, histories, warnings ----------------------------------------------------------------

const q=(v,u)=>v===undefined||v===null?'—':`${sig(isObject(v)?v.value:v,6)} ${u}`;
/** The document's entries that put a force on the body besides the contact (their impulse is in the momentum change). */
export const OTHER_FORCES=Object.freeze(['supports','prescribed_displacement','prescribed_velocity','traction','body_force_density','mass_proportional_damping_coefficient']);
const given=x=>x!==undefined&&x!==null&&x!==''&&!(isObject(x)&&!Object.keys(x).length)&&!(Array.isArray(x)&&!x.length);
export const otherForces=doc=>{const e=entryOf(doc)||{};return OTHER_FORCES.filter(k=>given(e[k]));};
/** The values table: the cost against the run, the run maxima (every output), the energies, the momentum change. */
export function explicitValueRows(v,doc=null){
 const rows=[];
 if(v.cost)rows.push(['Cost (predicted)',`${count(v.cost.predicted_steps)} steps · ${count(v.cost.element_steps)} element-steps`]);
 if(v.step_count!==undefined)rows.push([W.steps_taken,`${count(v.step_count)} (${v.rollback_count??0} ${W.rollbacks})`]);
 if(v.outputs!==undefined)rows.push([W.outputs,`${v.outputs}${v.interpolated_outputs?` (${v.interpolated_outputs} ${W.interpolated})`:''}`]);
 rows.push([W.largest_u,q(v.maximum_displacement,'m')],[W.largest_v,q(v.maximum_velocity,'m/s')]);
 if(v.maximum_velocity_note)rows.push([W.ringing,W.ringing_note]);
 if(v.energy)rows.push([W.balance,`${q(v.energy.largest_balance_error,'J')} = ${sig(v.energy.ratio,3)} ${W.ratio} ${q(v.energy.scale,'J')}`]);
 if(v.final_energy)rows.push([W.final_k,q(v.final_energy.kinetic_energy,'J')]);
 if(v.contact){rows.push([`${W.contact_force} (peak)`,`(${(v.contact.peak_total_force?.values||[]).map(x=>sig(x,4)).join(', ')}) N`]);
  rows.push([W.gap,q(v.contact.smallest_gap,'m')]);}
 if(v.plasticity){const p=v.plasticity,ep=p.largest_equivalent_plastic_strain;
  rows.push([W.largest_ep,`${sig(ep.value.value,4)} at ${sig(ep.time.value,4)} s, tetrahedron ${ep.tetrahedron} (${ep.region})`],
   [W.plastic_work,`${q(p.final_plastic_work,'J')} = ${sig(p.plastic_work_ratio,3)} ${W.ratio}`],
   [W.pressure_range,`${q(p.pressure_range.minimum,'Pa')} to ${q(p.pressure_range.maximum,'Pa')}${p.pressure_note?` (${W.rings})`:''}`]);}
 if(v.impulse){rows.push([W.impulse,`(${v.impulse.value.map(x=>sig(x,5)).join(', ')}) N s`]);   // B4: what it is, and when it is not the contact's
  const others=doc?otherForces(doc):[];if(others.length)rows.push([W.other_forces,W.not_contact.replace('{list}',others.map(k=>W[`force_${k}`]??k).join(', '))]);}
 return rows;
}
const ENERGY=[['kinetic_energy','K'],['strain_energy','W'],['external_work','W_ext'],['dissipated_energy','D'],['contact_energy','E_c'],
 ['frictional_dissipated_energy','D_f'],['rigid_surface_work','W_s'],['plastic_dissipated_energy','D_p'],['viscous_dissipated_energy','D_q']];
const series=(h,name)=>h.x.values.map((x,k)=>[x,h.series[name]?.values?.[k]??NaN]);
/** The graphs of the histories (every output time): the energies, the balance error, the contact force and gap. */
export function historyGraphs(r,k){
 const h=r?.values?.history;if(!h)return '';
 const t=h.x.values,marker=t[k]??null,opts=(title,yUnit)=>({title,yUnit,times:t,marker,width:360,height:180});
 let out=`<figure id="m3-ex-energy">${lineGraph(Object.fromEntries(ENERGY.filter(([n])=>h.series[n]).map(([n,l])=>[W[l],series(h,n)])),opts(W.energy,'J'))}</figure>`+
  `<figure id="m3-ex-balance">${lineGraph({[W.balance]:series(h,'energy_balance_error')},opts(W.balance,'J'))}`+
  `<figcaption>${esc(`${sig(r.values.energy?.ratio??NaN,3)} ${W.ratio}`)}</figcaption></figure>`;
 if(h.series.contact_force_x){
  const f=t.map((x,j)=>[x,Math.hypot(...['x','y','z'].map(a=>h.series[`contact_force_${a}`].values[j]))]);
  out+=`<figure id="m3-ex-contact">${lineGraph({[W.contact_force]:f},opts(W.contact_force,'N'))}<figcaption id="m3-ex-chatter">${esc(W.chatter)}</figcaption></figure>`+
   `<figure id="m3-ex-gap">${lineGraph({[W.gap]:series(h,'minimum_gap')},opts(W.gap,'m'))}</figure>`;
 }
 return out;
}
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
/** The warning rows of a run, as the kind raised them, with the acknowledgement and (energy, contact) the hint. */
/** The page's element id of each warning the kind raises (one per code). */
export const WARNING_IDS=Object.freeze({'W-EXPLICIT-ENERGY-BALANCE':'energy-warning','W-PENETRATION':'penetration',
 'W-CONTACT-SPHERE-SIZE':'sphere-size','W-CONTACT-RESOLUTION':'contact-resolution','W-CONTACT-STEP':'contact-step',
 'W-EXPLICIT-PLASTIC-SHOCK':'plastic-shock','W-P1-LOCKING':'p1-locking'});
export function warningRows(r){
 const list=r?.values?.warnings||[];
 return list.map(w=>`<p class="m3-warning" id="m3-ex-${WARNING_IDS[w.code]??'energy-warning'}" role="note">${esc(W.warning)} ${esc(w.code)}: ${esc(w.message)}`+
  `${w.acknowledged?` (${esc(W.accepted)}: ${esc(w.acknowledged)})`:''}${w.hint?`<br><span id="m3-ex-hint">${esc(W.hint)}</span>`:''}</p>`).join('')+
  `<p class="muted" id="m3-ex-absence">${esc(W.absence)}</p>`;
}
/** The Messages line of a run that stopped (E-SOLVE-STOPPED): the kind's words, with the time and the element. */
export const stoppedBanner=error=>error?.code==='E-SOLVE-STOPPED'?`${W.stopped}: ${error.message}`:null;
/**
 * B5: a stopped run's words as the page shows them: `current` while the document is the one that ran, else `earlier`,
 * which says that the model has been edited since (the stop no longer describes the model shown).
 */
export function stopNotice(failure,sameDocument){
 if(!stoppedBanner(failure))return {current:null,earlier:null};
 return sameDocument?{current:stoppedBanner(failure),earlier:null}:{current:null,earlier:`${W.stopped_earlier}: ${failure.message}`};
}
/** The Study row: the output times (the kind integrates over study.time). */
export function studyRowOf(doc){
 const t=doc?.study?.time,values=listedTimes(t).map(v=>Number(v)*({ms:1e-3,us:1e-6,'µs':1e-6}[t.unit]??1));
 return {label:`Study 1 · ${W.study}`,note:values.length<2?'no times yet':`${showTime(values[0],values)}–${showTime(values.at(-1),values)} · ${values.length} outputs`};
}
/** The run's row in the tree. */
export const runWords=r=>`${W.run} · ${keptText(r)}`;
/** Compare: the rows of two runs of this kind (A, B, B − A). */
export function explicitCompareRows(a,b){
 const rows=[],fmt=(x,u)=>x===undefined||x===null?'—':`${sig(x,6)} ${u}`;
 const row=(label,x,y,u)=>rows.push([label,fmt(x,u),fmt(y,u),x===undefined||y===undefined||x===null||y===null?'—':fmt(y-x,u)]);
 const va=a.values,vb=b.values;
 row(W.largest_u,va.maximum_displacement?.value,vb.maximum_displacement?.value,'m');
 row(W.largest_v,va.maximum_velocity?.value,vb.maximum_velocity?.value,'m/s');
 row(W.final_k,va.final_energy?.kinetic_energy?.value,vb.final_energy?.kinetic_energy?.value,'J');
 row(`${W.balance} (${W.ratio})`,va.energy?.ratio,vb.energy?.ratio,'');
 row(W.steps_taken,va.step_count,vb.step_count,'');
 if(va.impulse&&vb.impulse)['x','y','z'].forEach((c,j)=>row(`${W.impulse} ${c}`,va.impulse.value[j],vb.impulse.value[j],'N s'));
 return rows;
}
/** The probe's words: u and |v| at the shown output time, or |u| over every output time. */
export function probeText(a,unit,times){
 const at=`(${a.point.map(x=>sig(x,4)).join(', ')}) ${unit}, in ${a.region}`;
 if(a.time_index==='all'){const v=a.displacement_magnitude.values;return `|u|(t) at ${at}: ${sig(v[0],4)} m to ${sig(v[v.length-1],4)} m; max ${sig(Math.max(...v),4)} m over ${v.length} output times.`;}
 return `u = (${a.displacement.value.map(x=>sig(x,4)).join(', ')}) m, |v| = ${sig(a.velocity_magnitude.value,4)} m/s at ${at}, t = ${showTime(a.time.value,times)}${a.interpolated?` (${W.interpolated})`:''}.`;
}
export {displayUnit};
