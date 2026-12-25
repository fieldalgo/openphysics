// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the electrostatic actuation adapter (server side physics2d_actuation.py: em.electrostatic_actuation2d).
// The usable voltage limit comes first, with its reason; the voltage maximum is called no safe limit unless it is that
// limit. A missing number is a dash next to its status. Setters change values only (the shape, the supports and the ground
// are edited in the document) and refuse in named words before the document changes; what the kind allows beyond a number
// and its unit is said by the check, at the row its path names.
// The page's Korean: each sentence here carries its own (data-cad-ko); short words are taught to the language switch.
import {shown,sig,STRINGS as SHELL} from './workspace-physics2d.mjs';
import {addWords} from './workspace-cad-ko.mjs';
import {writtenNumber} from './workspace-number.mjs';
import {unchangedForm} from './workspace-form.mjs';
import {unitsOf} from './workspace-units.mjs';

export const TYPE='em.electrostatic_actuation2d';
export const DEFAULT_TRAVEL=0.6,VACUUM='physmat:vacuum',GAP_MATERIAL='gap_dielectric';
const VOLTAGE='prescribed_electric_potential';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Electrostatic actuation',type:'Type',voltages:'Requested voltages',travel:'End of the curve',modes:'Natural frequencies',gap:'Gap',
  materials:'Materials',shape:'Shape, supports and ground',element_size:'Element size',
  voltages_input:'Voltages, in increasing order (empty: the limit only)',travel_input:'Largest travel, over the gap',modes_input:'Number of modes (empty: none)',
  youngs_modulus:'Young\'s modulus E',poisson_ratio:'Poisson\'s ratio ν',mass_density:'Mass density ρ',relative_permittivity:'Relative permittivity ε_r',
  default_value:'default {value}',none:'none',of_gap:'{value} of the gap',
  shape_note:'The shape, the supports and the grounded electrode are those of the document; edit them there.',
  // the limit
  limit:'Usable voltage limit',limit_volts:'{volts} V',limit_missing:'Not found',
  reason_pull_in:'Pull-in: the voltage has its maximum there.',
  reason_other:'Another motion of the solid, such as a tilt or surface ripples, gives way before the voltage maximum.',
  maximum_unsafe:'The voltage maximum, {volts} V, is not a safe limit: the usable limit is {ratio} of it.',
  maximum_missing:'The curve ended before the voltage maximum.',
  ended_travel:'The solid was stable up to {volts} V, where the curve ended at its largest travel ({travel} of the gap). Its limit lies higher; raise the largest travel to find it.',
  ended_travel_symmetry:'Within this symmetry the solid was stable up to {volts} V, where the curve ended at its largest travel ({travel} of the gap). The limit within this symmetry lies higher; raise the largest travel to find it. A motion without the symmetry, such as a tilt, may give way earlier.',
  ended_solver:'The solid was stable up to {volts} V (travel {travel}), where the solver stopped. Its limit is not known.',
  stopped_after:'The solver could not follow the curve past travel {travel}; the limit was found before that.',
  mesh_lead:'This mesh can put the limit too high, on the unsafe side. In detail:',ripples_lead:'How short ripples were judged:',symmetry_lead:'The model may be cut at planes of symmetry:',solver_lead:'The solver\'s message:',
  // the curve
  legend_solid:'solid line: stable',legend_dashed:'dashed line: not stable',legend_limit:'usable limit',legend_maximum:'voltage maximum',
  legend_requested:'requested voltage',legend_no_stable_equilibrium:'requested voltage without a stable state (on the voltage axis)',
  legend_beyond_the_end_of_the_curve:'requested voltage above the end of the curve, its state not known (on the voltage axis)',
  legend_above:'requested voltages above the curve, only in the table: {count}',legend_travel:'Travel is the largest displacement of the surface over the gap.',
  // the tables
  table:'Requested voltages',column_voltage:'Voltage (V)',column_status:'Status',column_displacement:'Largest displacement (m)',column_travel:'Travel',
  column_ratio:'Voltage over the usable limit',column_sensitivity:'Sensitivity (relative travel per relative voltage)',column_force_x:'Electric force x (N/m)',column_force_y:'Electric force y (N/m)',column_charge:'Charge (C/m)',
  stable:'stable',no_stable_equilibrium:'no stable state: at or above the usable limit',beyond_the_end_of_the_curve:'not known: above the end of the curve',
  frequencies:'Natural frequencies, the voltage held',column_mode:'Mode {n} (Hz)',column_shift:'First frequency over the one at 0 V',column_unresolved:'Largest share of single-element motion',
  computed:'computed',mesh_unstable:'not given: stable, but single elements of this mesh give way',unbiased:'no voltage',no_voltages:'No voltage was requested: the run gives the curve and the limit only.',
  vibration_lead:'What these frequencies are:',
  // the end of a run
  run_pull_in:'Run {n} ended after {seconds} s. Usable limit {volts} V (pull-in).',
  run_other:'Run {n} ended after {seconds} s. Usable limit {volts} V, below the voltage maximum: another motion gives way first.',
  run_none:'Run {n} ended after {seconds} s without finding a usable limit.',
  // what the record names
  mesh:'Mesh',mesh_value:'{nodes} nodes, {triangles} triangles',gap_layers:'Element layers in the gap',solid_layers:'Element layers in the solid',surface_edge:'Longest surface element over the gap',
  all_motions:'Limit of all motions of the mesh',near_corners:'Surface elements near corners',surface_elements:'Surface elements',end_travel:'Travel at the end of the curve',end_voltage:'Voltage at the end of the curve',
  curve_title:'voltage – travel',displacement_note:'Displacement of the solid, drawn on its original shape.',mode_field:'mode {n}: {part}',
  material_row:'Materials: {name}',group_no_stable_equilibrium:'{volts}: no stable state',group_beyond_the_end_of_the_curve:'{volts}: above the end of the curve',group_mesh_unstable:'{volts}: no modes, the mesh gives way',
  mode_note:'A mode shape, scaled by the mass: its size and sign carry no meaning.',region:'region',
  point:'Point {k} of {n}: voltage {volts} V, travel {travel}, electric force x per depth {x} N/m, electric force y per depth {y} N/m, charge per depth {charge} C/m; {state}'}),
 ko:Object.freeze({title:'정전 구동',type:'종류',voltages:'요청 전압',travel:'곡선의 끝',modes:'고유진동수',gap:'간극',
  materials:'재료',shape:'모양, 지지, 접지',element_size:'요소 크기',
  voltages_input:'전압, 작은 값부터(비우면 한계만 찾음)',travel_input:'최대 이동(간극에 대한 비)',modes_input:'모드 수(비우면 없음)',
  youngs_modulus:'영률 E',poisson_ratio:'푸아송 비 ν',mass_density:'질량 밀도 ρ',relative_permittivity:'상대 유전율 ε_r',
  default_value:'기본값 {value}',none:'없음',of_gap:'간극의 {value}배',
  shape_note:'모양, 지지, 접지 전극은 문서에 있는 그대로입니다. 문서에서 고치세요.',
  limit:'쓸 수 있는 전압 한계',limit_volts:'{volts} V',limit_missing:'찾지 못함',
  reason_pull_in:'풀인: 여기에서 전압이 최대입니다.',
  reason_other:'전압이 최대가 되기 전에 기움이나 표면 잔물결 같은 고체의 다른 움직임이 먼저 무너집니다.',
  maximum_unsafe:'전압 최댓값 {volts} V는 안전한 한계가 아닙니다. 쓸 수 있는 한계는 그 {ratio}배입니다.',
  maximum_missing:'전압이 최대가 되기 전에 곡선이 끝났습니다.',
  ended_travel:'고체는 {volts} V까지 안정했고, 거기에서 곡선이 최대 이동(간극의 {travel}배)에 닿아 끝났습니다. 한계는 더 높습니다. 찾으려면 최대 이동을 늘리세요.',
  ended_travel_symmetry:'이 대칭 안에서 고체는 {volts} V까지 안정했고, 거기에서 곡선이 최대 이동(간극의 {travel}배)에 닿아 끝났습니다. 이 대칭 안에서의 한계는 더 높습니다. 찾으려면 최대 이동을 늘리세요. 기움처럼 그 대칭이 없는 움직임은 더 일찍 무너질 수 있습니다.',
  ended_solver:'고체는 {volts} V(이동 {travel})까지 안정했고, 거기에서 풀이가 멈췄습니다. 한계는 알 수 없습니다.',
  stopped_after:'풀이는 이동 {travel} 뒤로 곡선을 따라가지 못했습니다. 한계는 그 전에 찾았습니다.',
  mesh_lead:'이 메시에서는 한계가 실제보다 높게, 곧 위험한 쪽으로 나올 수 있습니다. 자세한 문장(영어):',ripples_lead:'짧은 잔물결을 어떻게 판정했는지(영어):',symmetry_lead:'모형이 대칭면에서 잘린 것일 수 있습니다. 그렇다면 그 대칭이 없는 움직임(기움 등)은 판정하지 않습니다(영어):',solver_lead:'풀이의 문장(영어):',
  legend_solid:'실선: 안정',legend_dashed:'점선: 안정하지 않음',legend_limit:'쓸 수 있는 한계',legend_maximum:'전압 최댓값',
  legend_requested:'요청 전압',legend_no_stable_equilibrium:'안정한 상태가 없는 요청 전압(전압 축 위)',
  legend_beyond_the_end_of_the_curve:'곡선의 끝보다 높아 상태를 알 수 없는 요청 전압(전압 축 위)',
  legend_above:'곡선보다 높아 표에만 있는 요청 전압: {count}개',legend_travel:'이동은 표면의 가장 큰 변위를 간극으로 나눈 값입니다.',
  table:'요청 전압',column_voltage:'전압 (V)',column_status:'상태',column_displacement:'최대 변위 (m)',column_travel:'이동',
  column_ratio:'쓸 수 있는 한계에 대한 비',column_sensitivity:'민감도(전압의 상대 변화당 이동의 상대 변화)',column_force_x:'전기력 x (N/m)',column_force_y:'전기력 y (N/m)',column_charge:'전하 (C/m)',
  stable:'안정',no_stable_equilibrium:'안정한 상태 없음: 쓸 수 있는 한계 이상',beyond_the_end_of_the_curve:'알 수 없음: 곡선의 끝보다 높음',
  frequencies:'고유진동수(전압 고정)',column_mode:'모드 {n} (Hz)',column_shift:'0 V일 때에 대한 첫 진동수의 비',column_unresolved:'요소 하나짜리 움직임의 최대 비중',
  computed:'계산함',mesh_unstable:'주지 않음: 고체는 안정하지만 이 메시의 요소 하나하나가 먼저 무너짐',unbiased:'전압 없음',no_voltages:'요청한 전압이 없습니다. 이 실행은 곡선과 한계만 줍니다.',
  vibration_lead:'이 진동수의 뜻(영어):',
  run_pull_in:'실행 {n}이 {seconds}초 만에 끝났습니다. 쓸 수 있는 한계 {volts} V(풀인).',
  run_other:'실행 {n}이 {seconds}초 만에 끝났습니다. 쓸 수 있는 한계 {volts} V는 전압 최댓값보다 낮습니다. 다른 움직임이 먼저 무너집니다.',
  run_none:'실행 {n}이 {seconds}초 만에 끝났지만 쓸 수 있는 한계를 찾지 못했습니다.',
  mesh:'메시',mesh_value:'절점 {nodes}개, 삼각형 {triangles}개',gap_layers:'간극의 요소 층 수',solid_layers:'고체의 요소 층 수',surface_edge:'가장 긴 표면 요소(간극에 대한 비)',
  all_motions:'메시의 모든 움직임의 한계',near_corners:'모서리 근처의 표면 요소 수',surface_elements:'표면 요소 수',end_travel:'곡선 끝의 이동',end_voltage:'곡선 끝의 전압',
  curve_title:'전압 – 이동',displacement_note:'고체의 변위. 원래 모양 위에 그립니다.',mode_field:'모드 {n}: {part}',
  material_row:'재료: {name}',group_no_stable_equilibrium:'{volts}: 안정한 상태 없음',group_beyond_the_end_of_the_curve:'{volts}: 곡선의 끝보다 높음',group_mesh_unstable:'{volts}: 모드 없음, 메시가 무너짐',
  mode_note:'질량으로 맞춘 모드 모양입니다. 크기와 부호에는 뜻이 없습니다.',region:'영역',
  point:'{n}개 중 {k}번째 점: 전압 {volts} V, 이동 {travel}, 깊이당 전기력 x {x} N/m, 깊이당 전기력 y {y} N/m, 깊이당 전하 {charge} C/m; {state}'}),
});
export const W=STRINGS.en;
// the words the shell, the browser or the record puts on the page: the language switch is taught their Korean
const TAUGHT=['title','type','voltages','travel','modes','gap','shape','element_size','voltages_input','travel_input','modes_input','youngs_modulus','poisson_ratio','mass_density','relative_permittivity',
 'default_value','none','of_gap','shape_note','run_pull_in','run_other','run_none','mesh','mesh_value','gap_layers','solid_layers','surface_edge','all_motions','near_corners','surface_elements','end_travel','end_voltage',
 'curve_title','displacement_note','mode_note','mode_field','region','material_row','group_no_stable_equilibrium','group_beyond_the_end_of_the_curve','group_mesh_unstable','point'];
// the shell's words this adapter's page needs in Korean, besides its own
const SHELL_KEYS=['warnings','warning_at','run_elsewhere','run_refused_edited','flat_part','estimate_triangles','view_help_scalar','run_left','still_running','no_answer','no_value','group','curve_help','curve_stable','curve_unstable',
 'field','probe','outside','values','stale','current','no_run','cancelled','running','open_example','open_file','open_session','save_session','problem_types','page_scope','zoom_in','zoom_out','zoom_reset',
 // the cut line every 2D page has, and the click that draws it
 'cut_title','cut_from','cut_to','cut_draw','cut_clear','cut_click','cut_csv','cut_none','cut_help','click_mode','click_probe',
 // two runs compared
 'compare_title','compare_with','compare_off','compare_mesh_positions','compare_show','compare_values','compare_boundaries','compare_diff','compare_percent'];
const pick=(keys,o)=>Object.fromEntries(keys.map(k=>[k,o[k]]));
addWords(pick(TAUGHT,STRINGS.en),pick(TAUGHT,STRINGS.ko),'physics2d');addWords(pick(SHELL_KEYS,SHELL.en),pick(SHELL_KEYS,SHELL.ko),'physics2d');

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
/** An element whose text is the English sentence and which carries its Korean. */
const say=(tag,key,vars={},attr='')=>`<${tag}${attr} data-cad-ko="${esc(fill(STRINGS.ko[key],vars))}">${esc(fill(W[key],vars))}</${tag}>`;
/** A lead in the page's language and the engine's own English sentence. */
const quoted=(key,text,attr='')=>`<p class="note"${attr}>${say('span',key)} <span translate="no" lang="en">${esc(text)}</span></p>`;
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));

// -- values: the reader's spellings, the first the default
export const UNITS=Object.freeze({youngs_modulus:unitsOf(['youngs_modulus'],['GPa','MPa','kPa','Pa']),mass_density:unitsOf(['mass_density'],['kg/m^3','g/cm^3']),voltage:unitsOf(['electric_potential'],['V','mV','kV','uV']),
 length:unitsOf(['element_size'],['um','nm','mm','cm','m'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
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
export function number(raw,what,{whole=false}={}){
 const m=QNUM.exec(String(raw??'').trim());
 if(!m||m[2]||!Number.isFinite(Number(m[1])))fail(`Enter ${what} as a number without a unit.`);
 if(whole&&!Number.isInteger(Number(m[1])))fail(`Enter ${what} as a whole number.`);
 return Number(m[1]);
}
/** A document's value as its input shows it. */
export const shownValue=v=>v===undefined||v===null?'':isObject(v)&&'value' in v?`${v.value}${v.unit?` ${v.unit}`:''}`:isObject(v)?JSON.stringify(v):String(v);
/** The document's own value where its input was not changed (an accepted warning stays), else the new one. */
const kept=(was,raw,make)=>was!==undefined&&shownValue(was)===String(raw??'').trim()?was:make();
/** The requested voltages as the input shows them: "50, 100, 150 V". */
export function shownVoltages(v){
 if(v===undefined||v===null)return '';
 return isObject(v)&&Array.isArray(v.values)?`${v.values.join(', ')} ${v.unit}`:shownValue(v);
}

// -- the document
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('This document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||e.type!==TYPE)fail(`This adapter runs ${TYPE}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>kind===TYPE?W.title:kind;
/** The places of the shape that name a material: [object, region name]. */
function regionsOf(doc){
 const out=[];
 for(const c of Object.values(doc?.geometry?.components??{})){
  if(isObject(c?.background))out.push([c.background,'background']);
  for(const f of Array.isArray(c?.features)?c.features:[])if(isObject(f)&&typeof f.material==='string')out.push([f,f.name]);
 }
 return out;
}
const isSolid=(e,region)=>Array.isArray(e.solid_regions)&&e.solid_regions.includes(region);
/** The materials of the solid's regions, and those of the gap's. */
export const solidMaterials=doc=>{const {e}=entryOf(doc);return [...new Set(regionsOf(doc).filter(([,n])=>isSolid(e,n)).map(([o])=>o.material))].filter(m=>m in (doc.materials??{}));};
export const gapMaterials=doc=>{const {e}=entryOf(doc);return [...new Set(regionsOf(doc).filter(([o,n])=>typeof o.material==='string'&&!isSolid(e,n)).map(([o])=>o.material))];};
export function gapPermittivity(doc){
 const names=gapMaterials(doc),values=[...new Set(names.map(m=>m===VACUUM?'1':shownValue(doc.materials?.[m]?.relative_permittivity)||'1'))];
 return {text:values.join(', ')};
}

// -- setters
export function setVoltages(doc,raw){
 const out=copy(doc),{e}=entryOf(out),text=String(raw??'').trim();
 if(text===shownVoltages(e[VOLTAGE]))return out;
 if(!text){delete e[VOLTAGE];return out;}
 const parts=text.split(',').map(p=>p.trim()).filter(Boolean),found=parts.map(p=>QNUM.exec(p));
 found.forEach((m,i)=>{if(!m||!Number.isFinite(Number(m[1])))fail(`Enter the voltages as numbers and a unit such as 50, 100 V (${JSON.stringify(parts[i])} is not one).`);});
 const units=found.map(m=>(m[2]??'').trim()),last=units.at(-1);
 if(!last)fail(`Give the voltages a unit (${Object.keys(UNITS.voltage).join(', ')}).`);
 for(const u of units)if(u&&!(u in UNITS.voltage))fail(`${u} is not a unit of the voltages (${Object.keys(UNITS.voltage).join(', ')}).`);
 if(units.some(u=>u&&u!==last))fail('Give every voltage in the same unit.');
 e[VOLTAGE]={unit:last,values:found.map(m=>Number(m[1]))};
 return out;
}
const setPlain=(key,what,options)=>(doc,raw)=>{
 const out=copy(doc),{e}=entryOf(out);
 if(String(raw??'').trim()==='')delete e[key];else e[key]=kept(e[key],raw,()=>number(raw,what,options));
 return out;
};
export const setTravel=setPlain('maximum_travel','the largest travel');
export const setModes=setPlain('mode_count','the number of modes',{whole:true});
export function setMaterial(doc,material,values){
 const out=copy(doc),m=out.materials?.[material];
 if(!isObject(m))fail(`No material named ${material}.`);
 if('youngs_modulus' in values)m.youngs_modulus=kept(m.youngs_modulus,values.youngs_modulus,()=>quantity(values.youngs_modulus,UNITS.youngs_modulus,'Young\'s modulus',{positive:true}));
 if('poisson_ratio' in values)m.poisson_ratio=kept(m.poisson_ratio,values.poisson_ratio,()=>number(values.poisson_ratio,'Poisson\'s ratio'));
 if('mass_density' in values){
  if(String(values.mass_density).trim()==='')delete m.mass_density;
  else m.mass_density=kept(m.mass_density,values.mass_density,()=>quantity(values.mass_density,UNITS.mass_density,'the mass density',{positive:true}));}
 return out;
}
/** The permittivity of every region of the gap. A vacuum gap gets a material of its own. */
export function setGapPermittivity(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(String(raw??'').trim()===gapPermittivity(out).text)return out;
 const value=number(raw,'the relative permittivity'),names=gapMaterials(out);
 if(names.some(m=>solidMaterials(out).includes(m)))fail('The gap and the solid share a material; give the gap its own in the document.');
 let own=null;
 if(names.includes(VACUUM)){
  own=GAP_MATERIAL;for(let k=2;own in (out.materials??{});k++)own=`${GAP_MATERIAL}_${k}`;
  (out.materials??={})[own]={relative_permittivity:value};
  for(const [o,n] of regionsOf(out))if(o.material===VACUUM&&!isSolid(e,n))o.material=own;
 }
 for(const m of names)if(m!==VACUUM){if(!isObject(out.materials?.[m]))fail(`No material named ${m}.`);out.materials[m].relative_permittivity=value;}
 return out;
}
export function setElementSize(doc,raw){const out=copy(doc),mesh=out.mesh??={};
 mesh.element_size=kept(mesh.element_size,raw,()=>quantity(raw,UNITS.length,'the element size',{positive:true}));return out;
}

// -- the tree and the settings
export function rowOfPath(doc,path){
 const [root,second,third]=String(path??'').split('.').map(p=>p.replace(/\[.*$/,''));
 if(root==='materials')return second?(solidMaterials(doc).includes(second)?`materials.${second}`:'gap'):'shape';
 if(root==='mesh')return 'element_size';
 if(root==='geometry')return 'shape';
 if(root==='physics')return ({[VOLTAGE]:'voltages',maximum_travel:'travel',mode_count:'modes',solid_regions:'shape',ground:'shape',sliding_boundary:'shape',prescribed_displacement:'shape'})[third]??'type';
 return 'type';
}
export function treeRows(doc,refusal=null){
 const {e}=entryOf(doc),held=Object.entries(e.prescribed_displacement??{}).map(([n,v])=>`${n} (${Object.keys(v??{}).join(', ')})`),gap=gapPermittivity(doc);
 const rows=[['type',W.type,kindWords(e.type)],['voltages',W.voltages,shownVoltages(e[VOLTAGE])||W.none],
  ['travel',W.travel,fill(W.of_gap,{value:shownValue(e.maximum_travel)||DEFAULT_TRAVEL})],['modes',W.modes,shownValue(e.mode_count)||W.none]];
 for(const m of solidMaterials(doc)){const v=doc.materials[m];
  rows.push([`materials.${m}`,`${W.materials}: ${m}`,`E ${shownValue(v.youngs_modulus)||'—'}, ν ${shownValue(v.poisson_ratio)||'—'}${v.mass_density===undefined?'':`, ρ ${shownValue(v.mass_density)}`}`]);}
 rows.push(['gap',W.gap,`ε_r ${gap.text}`],['shape',W.shape,`${(e.solid_regions??[]).join(', ')}; ${held.join(', ')}; ${(e.ground??[]).join(', ')}`],
  ['element_size',W.element_size,shownValue(doc.mesh?.element_size)||'—']);
 const at=refusal?.path?rowOfPath(doc,refusal.path):null;
 return rows.map(([k,label,text])=>[k,label,k===at?`${text} ⚠`:text]);
}
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.');
 if(group==='voltages')return h.form('data-act-voltages',W.voltages,h.input('voltages',W.voltages_input,shownVoltages(e[VOLTAGE])))+h.refusedAt('voltages');
 if(group==='travel')return h.form('data-act-travel',W.travel,h.input('maximum_travel',W.travel_input,shownValue(e.maximum_travel),` placeholder="${h.esc(fill(W.default_value,{value:DEFAULT_TRAVEL}))}"`))+h.refusedAt('travel');
 if(group==='modes')return h.form('data-act-modes',W.modes,h.input('mode_count',W.modes_input,shownValue(e.mode_count)))+h.refusedAt('modes');
 if(group==='materials'){const m=doc.materials?.[key]??{};
  return h.form(`data-act-material="${h.esc(key)}"`,`${W.materials}: ${key}`,['youngs_modulus','poisson_ratio','mass_density'].map(k=>h.input(k,W[k],shownValue(m[k]))).join(''))+h.refusedAt(`materials.${key}`);}
 if(group==='gap')return h.form('data-act-gap',W.gap,h.input('relative_permittivity',W.relative_permittivity,gapPermittivity(doc).text))+h.refusedAt('gap');
 if(group==='element_size')return h.form('data-act-size',W.element_size,h.input('element_size',W.element_size,shownValue(doc.mesh?.element_size)))+h.refusedAt('element_size');
 return `<p class="note">${h.esc(W.shape_note)}</p>`+h.refusedAt(group);
}
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();if(!unchangedForm(f))fn(f,Object.fromEntries(new FormData(f)));});
 on('[data-act-voltages]',(f,d)=>edit(x=>setVoltages(x,d.voltages)));
 on('[data-act-travel]',(f,d)=>edit(x=>setTravel(x,d.maximum_travel)));
 on('[data-act-modes]',(f,d)=>edit(x=>setModes(x,d.mode_count)));
 on('[data-act-material]',(f,d)=>edit(x=>setMaterial(x,f.dataset.actMaterial,d)));
 on('[data-act-gap]',(f,d)=>edit(x=>setGapPermittivity(x,d.relative_permittivity)));
 on('[data-act-size]',(f,d)=>edit(x=>setElementSize(x,d.element_size)));
}

// -- the record
const VOLT_STATUS=['stable','no_stable_equilibrium','beyond_the_end_of_the_curve'],FREQUENCY_STATUS=['computed','mesh_unstable',...VOLT_STATUS.slice(1)];
/** A record of this adapter names a status for every voltage, and has every number of a stable one. */
export function checkRecord(r,what='The record'){
 const a=r.actuation,st=a?.stability;
 if(!isObject(a)||!isObject(st)||!Array.isArray(a.voltages)||!isObject(st.usable_limit)||!isObject(st.curve_end))fail(`${what} has no limit block.`);
 if((st.usable_limit.electric_potential?.value===null)!==(st.usable_limit.reason===null))fail(`${what} has a limit without its reason.`);
 for(const v of a.voltages){
  const at=`${what}'s voltage ${v?.electric_potential?.value}`;
  if(!VOLT_STATUS.includes(v?.status))fail(`${at} has no known status.`);
  if((v.maximum_displacement?.value===null)===(v.status==='stable'))fail(`${at} is ${v.status} but its displacement says otherwise.`);
  if(a.vibration){if(!FREQUENCY_STATUS.includes(v.frequency_status))fail(`${at} has no known frequency status.`);
   if((v.natural_frequencies===null)===(v.frequency_status==='computed'))fail(`${at}'s frequencies do not match their status.`);}
 }
 return r;
}
/** What the page says about the limit: {volts, reason, unsafe: the voltage maximum when it is no safe limit, ratio, end}. */
export function limitOf(record){
 const st=record.actuation.stability,top=st.voltage_maximum.value,reason=st.usable_limit.reason;
 return {volts:st.usable_limit.electric_potential.value,reason,unsafe:reason!==null&&reason!=='pull_in'?top:null,ratio:st.usable_limit_over_voltage_maximum,
  end:{volts:st.curve_end.electric_potential.value,travel:st.curve_end.travel,reason:st.curve_end.reason,detail:st.curve_end.detail},mesh:st.mesh_note,ripples:st.ripples_note,symmetry:st.symmetry_note??null};
}
/** The block at the top: the usable limit or why there is none, the voltage maximum as no safe limit, the mesh's caveat. */
export function limitHtml(record){
 const l=limitOf(record),found=l.volts!==null,careful=!found||l.reason!=='pull_in'||!!l.mesh||!!l.symmetry,end={volts:shown(l.end.volts),travel:shown(l.end.travel)};
 let html=`<section class="p2d-limit${careful?' p2d-attention':''}" data-p2d-limit="${found?esc(l.reason):'none'}">${say('h3','limit')}`+
  (found?`<p class="p2d-limit-value" data-p2d-limit-value>${esc(fill(W.limit_volts,{volts:shown(l.volts)}))}</p>`:say('p','limit_missing',{},' class="p2d-limit-value" data-p2d-limit-value'));
 if(found){
  html+=say('p',l.reason==='pull_in'?'reason_pull_in':'reason_other',{},' data-p2d-reason');
  if(l.reason!=='pull_in')html+=l.unsafe===null?say('p','maximum_missing',{},' data-p2d-unsafe'):say('p','maximum_unsafe',{volts:shown(l.unsafe),ratio:shown(l.ratio)},' data-p2d-unsafe');
  if(l.end.reason==='solver_stopped')html+=say('p','stopped_after',end);
 }else html+=say('p',l.end.reason==='solver_stopped'?'ended_solver':l.symmetry?'ended_travel_symmetry':'ended_travel',end,' data-p2d-reason');
 if(l.end.detail)html+=quoted('solver_lead',l.end.detail);
 if(l.mesh)html+=quoted('mesh_lead',l.mesh,' data-p2d-mesh-note');
 if(l.symmetry)html+=quoted('symmetry_lead',l.symmetry,' data-p2d-symmetry-note');
 return html+quoted('ripples_lead',l.ripples)+'</section>';
}
/** The signs on the drawing. A requested voltage off the curve says what the table says: no stable state, or not known. */
export function curveLegend(record,above=0){
 const kinds=new Set(record.curve.marks.filter(m=>m.kind!=='requested'||m.x!==null).map(m=>m.kind)),off=new Set(record.actuation.voltages.map(v=>v.status)),item=(sign,key,vars)=>`<li><span aria-hidden="true">${sign}</span> ${say('span',key,vars)}</li>`;
 return `<ul class="p2d-curve-legend" data-p2d-legend>${item('—','legend_solid')}${item('- -','legend_dashed')}${kinds.has('limit')?item('◆','legend_limit'):''}${kinds.has('maximum')?item('○','legend_maximum'):''}`+
  `${kinds.has('requested')?item('■','legend_requested'):''}${VOLT_STATUS.slice(1).filter(s=>off.has(s)).map(s=>item('□',`legend_${s}`)).join('')}${above?item('↑','legend_above',{count:above}):''}</ul>`+say('p','legend_travel',{},' class="note"');
}
/** The voltages as rows of {key: number or null}, each with its status. */
export const voltageRows=record=>record.actuation.voltages.map(v=>({status:v.status,values:[v.electric_potential.value,v.maximum_displacement.value,v.travel,v.voltage_over_usable_limit,
 v.electric_force_per_depth.x.value,v.electric_force_per_depth.y.value,v.charge_per_depth.value,v.travel_sensitivity]}));
/** The frequencies as rows, the first the solid without a voltage; none without mode_count. */
export function frequencyRows(record){
 const vib=record.actuation.vibration;if(!vib)return [];
 const none=Array(vib.mode_count).fill(null);
 return [{status:'unbiased',volts:0,values:[...vib.unbiased_natural_frequencies.map(f=>f.value),1,null]},...record.actuation.voltages.map(v=>({status:v.frequency_status,volts:v.electric_potential.value,
  values:[...(v.natural_frequencies?.map(f=>f.value)??none),v.frequency_over_unbiased,v.unresolved_fraction?Math.max(...v.unresolved_fraction):null]}))];
}
const table=(attr,heads,rows)=>`<div class="p2d-table"><table class="mag-values" ${attr}><thead><tr>${heads.map(([k,v])=>say('th',k,v,' scope="col"')).join('')}</tr></thead><tbody>${rows.map(r=>
 `<tr data-status="${esc(r.status)}"><th scope="row">${esc(shown(r.first))}</th>${say('td',r.status)}${r.rest.map(v=>`<td>${esc(shown(v))}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
export function tablesHtml(record){
 const rows=voltageRows(record);
 let html=say('h3','table')+(rows.length?table('data-p2d-voltages',['voltage','status','displacement','travel','ratio','force_x','force_y','charge','sensitivity'].map(k=>[`column_${k}`]),
  rows.map(r=>({status:r.status,first:r.values[0],rest:r.values.slice(1)}))):say('p','no_voltages',{},' class="note"'));
 const f=frequencyRows(record),vib=record.actuation.vibration;
 if(vib)html+=say('h3','frequencies')+table('data-p2d-frequencies',[['column_voltage'],['column_status'],...Array.from({length:vib.mode_count},(_,i)=>['column_mode',{n:i+1}]),['column_shift'],['column_unresolved']],
  f.map(r=>({status:r.status,first:r.volts,rest:r.values})))+quoted('vibration_lead',vib.note);
 return html;
}
/** The sentence that ends a run: the limit, or that there is none; never that the run is simply complete. */
export function runWords(record,n,seconds){
 const l=limitOf(record);
 return fill(W[l.volts===null?'run_none':l.reason==='pull_in'?'run_pull_in':'run_other'],{n,seconds:sig(seconds,3),volts:shown(l.volts)});
}

/** The adapter as the shell registers it. */
export const ACTUATION_ADAPTER=Object.freeze({id:'actuation2d',title:W.title,types:Object.freeze([TYPE]),words:STRINGS,examplesUrl:'/static/physics2d-actuation-examples.json',
 kindWords,entryOf,treeRows,rowOfPath,settingsOf,bindSettingsOf,checkLines:()=>[],checkRecord,resultsOf:limitHtml,curveLegend,tablesOf:tablesHtml,runWords,korean:true,
 groupTitle:g=>g.status==='stable'?g.title:fill(W[`group_${g.status}`],{volts:g.title})});
