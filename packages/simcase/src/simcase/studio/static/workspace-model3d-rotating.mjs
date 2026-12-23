// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's spinning component (mechanics.rotating_modes3d), solved by the run route (simcase.studio.rotating3d_runs):
// the Campbell diagram, the critical speeds, the table of a speed and the mode shapes at the document's mode_shape_speed.
// workspace-model3d-wave.mjs hands this kind's rows, records, values and words here.
// - Every frequency of a record is measured in the frame that turns with the body. The stationary frame's values are the
//   engine's, for a document that declares axisymmetric_rotor, and null where a mode has no single value there.
// - Each speed is sorted on its own, so the diagram draws points and never joins them.
// - A mode shape is complex, phi exp(-i omega t): at the phase theta the surface moves by Re(phi exp(-i theta)).
// The page's own sections are written in the chosen language (STRINGS, English and Korean, equal keys) and marked
// translate="no"; the shared tree, legend and notices keep English and the page's translator.
import {chosenLanguage} from './workspace-warnings.mjs';
import {KOREAN} from './workspace-warning-words.mjs';
import {componentsOf,writtenQuantity} from './workspace-number.mjs';
import {domainDiagonal} from './workspace-model3d-stress.mjs';

export const ROTATING='mechanics.rotating_modes3d';
export const ROTATING_RECORD='mechanics-rotating-modes3d-run-v1';
/** The phases offered, in degrees. */
export const PHASES=Object.freeze(Array.from({length:24},(_,k)=>15*k));
/** The |whirl| from which a mode is drawn as a whirl with or against the spin. */
export const WHIRL_SHOWN=0.95;
export const STRINGS=Object.freeze({
 en:Object.freeze({
  kind:'Spinning component (3D)',run:'Campbell diagram · critical speeds',study:'Study 1 · Rotation speeds',
  what:'The natural frequencies of a component that spins at each given speed, its critical speeds and its mode shapes at one speed (mechanics.rotating_modes3d). The supports turn with the body.',
  speeds_key:'Rotation speeds',axis:'Rotation axis (direction)',point:'A point on the axis',mode_count:'Mode count',critical_count:'Critical speeds to find',
  shape_speed:'Speed of the mode shapes',static_form:'Static deformation',small:'small',large:'large',axisymmetric:'Axisymmetric rotor',
  element_order:'Element order',support:'Support',static_support:'Support of the static solve',component_support:'Support by component',static_component:'Support by component of the static solve',load:'Static load',materials:'Materials',
  fixed:'fixed',roller:'roller',yes:'declared',no:'not declared',none_asked:'none',not_saved:'not saved',add_one:'not set: add a support',
  read_only:'These are kept as the file has them; edit them there.',
  speeds_hint:'a list with one unit, such as 0, 1000, 2000 rpm (rpm, deg/s or rad/s)',point_hint:'x, y, z with units, such as 5 mm, 5 mm, 0 mm',
  empty_none:'empty: none',form_hint:'large for a body that its spin bends, such as a blade inclined to the axis',
  axisymmetric_hint:'The body and its supports are axisymmetric about the axis, or equally stiff across it. The stationary frame is then shown too.',
  add_support:'Add support',on:'on',as:'as',remove:'Remove',
  frame:'Frame',rotating:'Rotating frame',stationary:'Stationary frame',
  frame_rotating:'Frequencies are measured in the frame that turns with the body: a strain gauge on it sees them.',
  frame_stationary:'Frequencies are those that a probe at rest sees. Modes without a single value there are not shown.',
  frame_undeclared:'The stationary frame is not offered: the document does not declare axisymmetric_rotor, and other bodies have no single frequency there for a mode.',
  unstable_item:'Unstable at {speeds}: the motion grows by itself.',
  coarse:'About {across} elements across the thickness: linear tetrahedra bend too stiffly there, and the frequencies come out too high. Use a mesh element size of at most {size}.',
  range_small:'From {speed} on, the static deformation is larger than the small form assumes; set the static deformation to large.',
  range_large:'From {speed} on, the static strain is larger than the linear stress-strain law assumes.',
  only_listed:'Stability is known at the listed speeds only, not between them.',
  critical:'Critical speeds',critical_meaning:'A frequency in the rotating frame is zero there: a force that turns with the body, such as an unbalance, is in resonance.',
  critical_none:'Not searched for: the document asks for none (critical_speed_count).',
  index:'No.',speed:'Speed',residual:'Relative residual',
  diagram:'Speeds and frequencies',diagram_why:'The points are not joined: each speed is sorted on its own, so the same mode number at two speeds need not be the same mode.',
  forward:'with the spin',backward:'against the spin',plain:'no circular whirl',unstable:'unstable',
  out_of_range:'static deformation out of range',buckled:'static state buckled',buckled_mark:'the static state has buckled: not of a real state',one_per_turn:'f = Ω, once per turn',critical_line:'critical speed',
  absent:'{count} points have no single value in this frame and are not drawn.',
  table:'Modes at',mode:'Mode',frequency:'Frequency',growth:'Growth rate',whirl:'Whirl (rotating frame)',seen:'Stationary frame',stable:'Stable',
  yes_word:'yes',no_word:'no',seen_forward:'forward',seen_backward:'backward',index_note:'The same number at another speed need not be the same mode.',
  shape:'Mode shape',phase:'Phase',shape_at:'Mode {mode} at {speed}, {frequency} in the rotating frame, phase {phase}°. The shape is relative, not a length; drawn × {scale}.',
  static_at:'Static displacement at {speed}, drawn to scale.',shapes_absent:'No mode shapes: the document gives no speed for them (mode_shape_speed).',
  shapes_elsewhere:'Mode shapes were saved at {speed} only. Choose that speed to see them.',
  colour:'Colour by',shape_magnitude:'Mode shape |φ| (relative)',static_magnitude:'Static displacement |u|',
  campbell_csv:'Campbell diagram (CSV)',critical_csv:'Critical speeds (CSV)',shape_csv:'Mode shape (CSV)',
  accepted:'(accepted in the document: {reason})',static_unstable:'The static state has buckled on its own supports ({count} modes).',lowest:'Lowest frequency',
 }),
 ko:Object.freeze({
  kind:'도는 구성 요소 (3D)',run:'캠벨 선도 · 임계 회전수',study:'해석 1 · 회전수',
  what:'준 회전수마다 도는 구성 요소의 고유진동수, 임계 회전수, 한 회전수에서의 모드 모양을 구합니다(mechanics.rotating_modes3d). 지지는 물체와 함께 돕니다.',
  speeds_key:'회전수',axis:'회전축(방향)',point:'축 위의 한 점',mode_count:'모드 개수',critical_count:'구할 임계 회전수 개수',
  shape_speed:'모드 모양을 볼 회전수',static_form:'정적 변형',small:'작음(small)',large:'큼(large)',axisymmetric:'축대칭 회전체',
  element_order:'요소 차수',support:'지지',static_support:'정적 풀이의 지지',component_support:'성분별 지지',static_component:'정적 풀이의 성분별 지지',load:'정적 하중',materials:'재료',
  fixed:'고정',roller:'롤러',yes:'밝힘',no:'밝히지 않음',none_asked:'없음',not_saved:'저장하지 않음',add_one:'미설정: 지지를 추가하세요',
  read_only:'파일에 적힌 대로 둡니다. 파일에서 고치세요.',
  speeds_hint:'단위 하나를 붙인 목록, 예: 0, 1000, 2000 rpm (rpm, deg/s, rad/s)',point_hint:'단위를 붙인 x, y, z, 예: 5 mm, 5 mm, 0 mm',
  empty_none:'비우면 없음',form_hint:'축과 비스듬한 날개처럼 도는 힘에 휘는 물체는 큼(large)',
  axisymmetric_hint:'물체와 지지가 축에 대해 축대칭이거나, 축에 수직인 두 방향의 강성이 같습니다. 밝히면 정지 좌표계도 볼 수 있습니다.',
  add_support:'지지 추가',on:'경계',as:'종류',remove:'제거:',
  frame:'좌표계',rotating:'회전 좌표계',stationary:'정지 좌표계',
  frame_rotating:'진동수는 물체와 함께 도는 좌표계의 값입니다. 물체에 붙인 변형률 게이지가 보는 값입니다.',
  frame_stationary:'진동수는 멈춰 있는 탐침이 보는 값입니다. 여기서 값이 하나로 정해지지 않는 모드는 보이지 않습니다.',
  frame_undeclared:'정지 좌표계는 볼 수 없습니다. 문서가 axisymmetric_rotor를 밝히지 않았고, 그 밖의 물체는 모드 하나의 진동수가 거기서 하나로 정해지지 않습니다.',
  unstable_item:'{speeds}에서 불안정합니다. 운동이 스스로 커집니다.',
  coarse:'두께에 요소가 {across}개쯤 있습니다. 1차 사면체는 이런 메시에서 너무 뻣뻣하게 휘어 진동수가 높게 나옵니다. 메시 요소 크기를 {size} 이하로 하세요.',
  range_small:'{speed}부터 정적 변형이 작은 변형 방식이 가정한 범위보다 큽니다. 정적 변형을 «큼(large)»으로 바꾸세요.',
  range_large:'{speed}부터 정적 변형률이 선형 응력-변형률 법칙이 가정한 범위보다 큽니다.',
  only_listed:'안정한지는 준 회전수에서만 압니다. 그 사이는 모릅니다.',
  critical:'임계 회전수',critical_meaning:'회전 좌표계의 진동수 하나가 0인 회전수입니다. 불평형처럼 물체와 함께 도는 힘이 공진합니다.',
  critical_none:'구하지 않음: 문서가 요청하지 않았습니다(critical_speed_count).',
  index:'번호',speed:'회전수',residual:'상대 잔차',
  diagram:'회전수와 진동수',diagram_why:'점을 잇지 않았습니다. 회전수마다 따로 정렬하므로 번호가 같아도 같은 모드가 아닐 수 있습니다.',
  forward:'회전과 같은 방향',backward:'회전과 반대 방향',plain:'원 선회 아님',unstable:'불안정',
  out_of_range:'정적 변형이 범위를 벗어남',buckled:'정적 상태가 좌굴함',buckled_mark:'정적 상태가 좌굴함: 실제 상태의 값이 아님',one_per_turn:'f = Ω, 한 바퀴에 한 번',critical_line:'임계 회전수',
  absent:'점 {count}개는 이 좌표계에서 값이 하나로 정해지지 않아 그리지 않았습니다.',
  table:'모드 표, 회전수',mode:'모드',frequency:'진동수',growth:'증가율',whirl:'선회(회전 좌표계)',seen:'정지 좌표계',stable:'안정',
  yes_word:'예',no_word:'아니오',seen_forward:'앞으로',seen_backward:'뒤로',index_note:'다른 회전수에서는 번호가 같아도 같은 모드가 아닐 수 있습니다.',
  shape:'모드 모양',phase:'위상',shape_at:'{speed}의 모드 {mode}, 회전 좌표계에서 {frequency}, 위상 {phase}°. 모양은 길이가 아닌 상대값이며 {scale}배로 그렸습니다.',
  static_at:'{speed}의 정적 변위. 실제 크기로 그렸습니다.',shapes_absent:'모드 모양이 없습니다. 문서가 모양을 볼 회전수(mode_shape_speed)를 주지 않았습니다.',
  shapes_elsewhere:'모드 모양은 {speed}에서만 저장됐습니다. 보려면 그 회전수를 고르세요.',
  colour:'색',shape_magnitude:'모드 모양 |φ|(상대값)',static_magnitude:'정적 변위 |u|',
  campbell_csv:'캠벨 선도 (CSV)',critical_csv:'임계 회전수 (CSV)',shape_csv:'모드 모양 (CSV)',
  accepted:'(문서에서 받아들임: {reason})',static_unstable:'정적 상태가 그 지지만으로는 이미 좌굴했습니다(모드 {count}개).',lowest:'가장 낮은 진동수',
 }),
});
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
export const isRotating=type=>type===ROTATING;
/** The settings of the Study step: the speeds. */
export function rotatingStudy(doc,language=chosenLanguage()){
 const T=STRINGS[language],n=speedsWords(rotatingOf(doc)?.angular_velocity)||'—';
 return `<div class="rk" translate="no" lang="${language}"><h3>${esc(T.study)}</h3><p id="rk-study-speeds">${esc(T.speeds_key)}: ${esc(n)}</p></div>`;
}
export const isRotatingRecord=r=>r?.result===ROTATING_RECORD;
const entryKey=doc=>{const keys=isObject(doc?.physics)?Object.keys(doc.physics).filter(k=>isObject(doc.physics[k])):[];return keys.length===1&&doc.physics[keys[0]].type===ROTATING?keys[0]:null;};
/** The document's rotating_modes3d entry, or null. */
export const rotatingOf=doc=>{const k=entryKey(doc);return k===null?null:doc.physics[k];};

// ---- numbers in words ------------------------------------------------------------------------------

export const rpm=omega=>omega*30/Math.PI;
/** A speed (rad/s) in words: rpm, six significant figures. */
export const speedText=omega=>`${sig(rpm(omega))} rpm`;
/** A frequency in Hz, six significant figures (one unit, so that a table can be read down). */
export const hertz=f=>`${sig(f)} Hz`;

// ---- editing ----------------------------------------------------------------------------------------
// A value keeps the form the document writes. What it may be is the engine's to say: the check marks the row.

const NUMBER=String.raw`[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?`;
const NUM=new RegExp(`^${NUMBER}$`),TAIL=new RegExp(`^(${NUMBER})\\s+(\\S.*)$`),QUANTITY=new RegExp(`^${NUMBER}\\s+\\S.*$`);
function withEntry(doc){const k=entryKey(doc);if(k===null)fail(`Not a ${ROTATING} document.`);const out=copy(doc);return {out,e:out.physics[k]};}
/** "0, 1000, 2000 rpm" -> {unit, values}; "3000 rpm" -> the text. */
export function setSpeeds(doc,raw){
 const {out,e}=withEntry(doc),parts=String(raw??'').split(',').map(s=>s.trim()),m=TAIL.exec(parts.at(-1));
 if(!m||!parts.slice(0,-1).every(p=>NUM.test(p)))fail('Write the speeds as numbers separated by commas and one unit, such as 0, 1000, 2000 rpm.');
 e.angular_velocity=parts.length===1?writtenQuantity(parts[0]):{unit:m[2],values:[...parts.slice(0,-1),m[1]].map(Number)};
 return out;
}
export function setAxis(doc,raw){
 const {out,e}=withEntry(doc),parts=String(raw??'').split(',').map(s=>s.trim());
 if(!parts.every(p=>NUM.test(p)))fail('Write the axis as three numbers, such as 0, 0, 1.');
 e.rotation_axis=parts.map(Number);return out;
}
export function setPoint(doc,raw){
 const {out,e}=withEntry(doc),parts=String(raw??'').split(',').map(s=>s.trim());
 if(!parts.every(p=>QUANTITY.test(p)))fail('Write the point as three lengths with units, such as 5 mm, 5 mm, 0 mm.');
 e.position=parts.map(writtenQuantity);return out;
}
const COUNTS=Object.freeze(['mode_count','critical_speed_count','element_order']);
export function setCount(doc,key,raw){
 if(!COUNTS.includes(key))fail(`Not a count: ${key}`);
 const {out,e}=withEntry(doc),text=String(raw??'').trim();
 if(text===''&&key==='critical_speed_count'){delete e[key];return out;}
 if(!/^[+-]?\d+$/.test(text))fail('Write a whole number.');
 e[key]=Number(text);return out;
}
export function setShapeSpeed(doc,raw){
 const {out,e}=withEntry(doc),text=String(raw??'').trim();
 if(text==='')delete e.mode_shape_speed;
 else{if(!QUANTITY.test(text))fail('Write one of the speeds with its unit, such as 3000 rpm, or leave it empty.');e.mode_shape_speed=writtenQuantity(text);}
 return out;
}
export function setStaticForm(doc,value){const {out,e}=withEntry(doc);if(!['small','large'].includes(value))fail('small or large');e.static_deformation=value;return out;}
export function setAxisymmetric(doc,on){const {out,e}=withEntry(doc);if(on)e.axisymmetric_rotor=true;else delete e.axisymmetric_rotor;return out;}
export function setSupport(doc,boundary,kind){
 const {out,e}=withEntry(doc);if(!boundary)fail('Name the boundary, such as z0.');if(!['fixed','roller'].includes(kind))fail('fixed or roller');
 e.supports={...(e.supports||{}),[boundary]:kind};return out;
}
export function removeSupport(doc,boundary){const {out,e}=withEntry(doc);delete e.supports?.[boundary];return out;}

const speedsWords=v=>isObject(v)?`${(v.values||[]).join(', ')} ${v.unit??''}`.trim():String(v??'');
/** The fields of the settings page: [key, label, value, hint]. The key is setValue's. */
export function settingFields(e,language=chosenLanguage()){
 const T=STRINGS[language];
 return [['speeds',T.speeds_key,speedsWords(e.angular_velocity),T.speeds_hint],['axis',T.axis,componentsOf(e.rotation_axis).join(', '),''],
  ['point',T.point,componentsOf(e.position).join(', '),T.point_hint],['mode_count',T.mode_count,String(e.mode_count??''),'1–100'],
  ['critical_speed_count',T.critical_count,String(e.critical_speed_count??''),`0–20; ${T.empty_none}`],
  ['shape_speed',T.shape_speed,String(e.mode_shape_speed??''),T.empty_none],['element_order',T.element_order,String(e.element_order??''),'1, 2']];
}
/** The document with one field of settingFields changed. */
export function setValue(doc,key,raw){
 const setters={speeds:setSpeeds,axis:setAxis,point:setPoint,shape_speed:setShapeSpeed};
 return Object.hasOwn(setters,key)?setters[key](doc,raw):setCount(doc,key,raw);
}

// ---- the model tree ---------------------------------------------------------------------------------

/** The keys of the entry that the page shows and does not edit. */
export const KEPT=Object.freeze(['prescribed_displacement','prestress_supports','prestress_displacement','traction','gauge_pressure','body_force_density']);
/** The components held at zero on each boundary, [boundary, 'y, z'], of prescribed_displacement or prestress_displacement. */
export const heldRows=held=>Object.entries(isObject(held)?held:{}).map(([b,c])=>[b,Object.keys(isObject(c)?c:{}).join(', ')]);
const ROW_OF=Object.freeze({angular_velocity:'speeds',rotation_axis:'axis',position:'point',mode_shape_speed:'shape_speed',static_deformation:'static',axisymmetric_rotor:'axisymmetric'});
/** The rows the engine's refusal marks (the keys of rotatingRows). */
export function markedRotatingRows(path){
 const marks=new Set();
 let m=/^physics\.[^.]+\.(supports|prestress_supports|traction|gauge_pressure)\.(.+?)(?:\[\d+\]|\.values.*|\.unit)?$/.exec(path);
 if(m)marks.add(`wave:${({supports:'support',prestress_supports:'static_support'})[m[1]]??'load'}:${m[2]}`);
 m=/^physics\.[^.]+\.(prescribed_displacement|prestress_displacement)\.(.+?)(?:\.[xyz])?$/.exec(path);
 if(m)marks.add(`wave:${m[1]==='prescribed_displacement'?'component_support':'static_component'}:${m[2]}`);
 m=/^physics\.[^.]+\.([a-z_]+)/.exec(path);
 if(m&&ROW_OF[m[1]])marks.add(`wave:${ROW_OF[m[1]]}`);
 if(m&&COUNTS.includes(m[1]))marks.add(`wave:${m[1]}`);
 if(m&&m[1]==='body_force_density')marks.add('wave:load:body');
 if(/^physics\.[^.]+(\.(supports|prestress_supports|prescribed_displacement|prestress_displacement))?$/.test(path))marks.add('wave');
 if(/^materials/.test(path))marks.add('wave:material');
 return marks;
}
/** The tree rows in the words W of one language: [key, label, level, note, problem]. */
function rowsIn(doc,e,W){
 const rows=[],row=(...r)=>rows.push(r);
 const held=Object.keys({...e.supports,...e.prescribed_displacement}).length;
 row('wave',W.kind,2,held?'':W.add_one,!held);
 row('wave:speeds',W.speeds_key,3,speedsWords(e.angular_velocity)||'—',e.angular_velocity===undefined);
 row('wave:axis',W.axis,3,`(${componentsOf(e.rotation_axis).join(', ')})`,e.rotation_axis===undefined);
 row('wave:point',W.point,3,componentsOf(e.position).join(', ')||'—',e.position===undefined);
 for(const [b,v] of Object.entries(e.supports||{}))row(`wave:support:${b}`,W.support,3,`${b} · ${W[v]??v}`);
 for(const [b,c] of heldRows(e.prescribed_displacement))row(`wave:component_support:${b}`,W.component_support,3,`${b} · ${c}`);
 for(const [b,v] of Object.entries(e.prestress_supports||{}))row(`wave:static_support:${b}`,W.static_support,3,`${b} · ${W[v]??v}`);
 for(const [b,c] of heldRows(e.prestress_displacement))row(`wave:static_component:${b}`,W.static_component,3,`${b} · ${c}`);
 for(const key of ['traction','gauge_pressure'])for(const [b,v] of Object.entries(e[key]||{}))row(`wave:load:${b}`,W.load,3,`${key} ${b} · ${key==='traction'?`(${componentsOf(v).join(', ')})`:v}`);
 if(e.body_force_density)row('wave:load:body',W.load,3,`body_force_density (${componentsOf(e.body_force_density).join(', ')})`);
 row('wave:mode_count',W.mode_count,3,String(e.mode_count??'—'),e.mode_count===undefined);
 row('wave:critical_speed_count',W.critical_count,3,e.critical_speed_count?String(e.critical_speed_count):W.none_asked);
 row('wave:shape_speed',W.shape_speed,3,e.mode_shape_speed===undefined?W.not_saved:String(e.mode_shape_speed));
 row('wave:static',W.static_form,3,W[e.static_deformation??'small']??String(e.static_deformation));
 row('wave:axisymmetric',W.axisymmetric,3,e.axisymmetric_rotor?W.yes:W.no);
 row('wave:element_order',W.element_order,3,String(e.element_order??'—'),e.element_order===undefined);
 row('wave:material',W.materials,3,Object.entries(doc.materials||{}).map(([n,m])=>`${n} E ${m?.youngs_modulus??'—'}, ν ${m?.poisson_ratio??'—'}, ρ ${m?.mass_density??'—'}`).join(' · '));
 return rows;
}
/** The tree rows of the document; row(key,label,level,note,problem,korean) adds one. The tree is written in English;
 * korean {labelKo, noteKo} is what the Korean page shows. */
export function rotatingRows(doc,e,row){
 const korean=rowsIn(doc,e,STRINGS.ko);
 rowsIn(doc,e,STRINGS.en).forEach(([key,label,level,note,problem=false],i)=>row(key,label,level,note,problem,{labelKo:korean[i][1],...(korean[i][3]===note?{}:{noteKo:korean[i][3]})}));
}

// ---- a run --------------------------------------------------------------------------------------------

/** Where the page stands in a run: {speed (row index), frame, phase}; the shapes' speed, else the first, when new. */
export function openState(r){
 const at=r.values.mode_shape_speed?.value,k=r.values.speeds.findIndex(s=>s.angular_velocity===at);
 return {speed:k<0?0:k,frame:'rotating',phase:0};
}
/** Whether the record can show the stationary frame. */
export const hasStationary=r=>r.values.axisymmetric_rotor===true;
export const hasShapes=r=>typeof r.surface?.rotating_mode_shapes==='string';
/** Whether the shapes are those of the chosen speed. */
export const shapesHere=(r,state)=>r.values.speeds[state.speed]?.angular_velocity===r.values.mode_shape_speed?.value;

/** The warning of linear elements too few across the thickness, in short; null for another warning. */
function coarseWords(w,T){
 const m=w.code==='W-P1-LOCKING'?/about ([\d.e+-]+) elements across[^]*element_size of at most ([\d.e+-]+ \w+)/.exec(w.message):null;
 return m?fill(T.coarse,{across:m[1],size:m[2]}).replace(/\b1 elements/,'1 element'):null;
}
/** The things to check before the numbers are used, in the page's language: an unstable speed, and every warning, also one
 * that the document accepts: it still says what the result is (the static deformation in this page's words, any other by its code
 * and place). */
export function attention(r,language=chosenLanguage()){
 const T=STRINGS[language],v=r.values,out=[];
 if(v.unstable_speeds.length)out.push(fill(T.unstable_item,{speeds:v.unstable_speeds.map(speedText).join(', ')}));
 for(const w of r.warnings||[]){
  const say=t=>out.push(w.acknowledged?`${t} ${fill(T.accepted,{reason:w.acknowledged})}`:t);
  const first=v.static_deformation.first_speed_outside_range;
  if(w.code==='W-LARGE-STATIC-DEFORMATION'&&first&&/\.angular_velocity$/.test(w.path))say(fill(v.static_deformation.form==='large'?T.range_large:T.range_small,{speed:speedText(first.value)}));
  else if(w.code==='W-PRESTRESS-UNSTABLE')say(fill(T.static_unstable,{count:Math.max(...v.speeds.map(s=>s.unstable_static_modes))}));
  else say((coarseWords(w,T)??(language==='ko'?KOREAN[w.code]:null))||w.message.split(/(?<=[^\d])\. /)[0]+'.');
 }
 return out;
}

/** The points of the diagram: {speed index k, mode j, omega (rad/s), f (Hz), sense: 'forward'|'backward'|'plain', stable}, and
 * how many modes have no value in the frame. */
export function diagramPoints(v,frame){
 const points=[];let absent=0;
 v.speeds.forEach((s,k)=>s.frequency.forEach((f,j)=>{
  const still=frame==='stationary',value=still?s.stationary_frequency[j]:f;
  if(value===null){absent++;return;}
  const sense=still?s.stationary_direction[j]??'plain':s.whirl[j]>=WHIRL_SHOWN?'forward':s.whirl[j]<=-WHIRL_SHOWN?'backward':'plain';
  points.push({k,j,omega:s.angular_velocity,f:value,sense,stable:s.mode_stable[j]});
 }));
 return {points,absent};
}
/** The outline of a point's mark, centred at (x, y): a triangle up, a triangle down, a circle, or a cross when unstable. */
export function mark(p,x,y,r=4){
 const n=v=>v.toFixed(2);
 if(!p.stable)return `M${n(x-r)} ${n(y-r)}L${n(x+r)} ${n(y+r)}M${n(x-r)} ${n(y+r)}L${n(x+r)} ${n(y-r)}`;
 if(p.sense==='forward')return `M${n(x)} ${n(y-r)}L${n(x+r)} ${n(y+r)}L${n(x-r)} ${n(y+r)}Z`;
 if(p.sense==='backward')return `M${n(x)} ${n(y+r)}L${n(x+r)} ${n(y-r)}L${n(x-r)} ${n(y-r)}Z`;
 return `M${n(x-r)} ${n(y)}A${r} ${r} 0 1 0 ${n(x+r)} ${n(y)}A${r} ${r} 0 1 0 ${n(x-r)} ${n(y)}Z`;
}
const ticks=(lo,hi,count=4)=>{
 const span=hi-lo;if(!(span>0))return [lo];
 const raw=span/count,p=10**Math.floor(Math.log10(raw)),step=[1,2,5,10].map(m=>m*p).find(s=>s>=raw),out=[];
 for(let t=Math.ceil(lo/step-1e-9)*step;t<=hi+1e-9*span;t+=step)out.push(sig(t,12));
 return out;
};
/** The frame of the diagram: its size, margins and the maps X (rad/s) and Y (Hz) to pixels. */
export function diagramScale(v,frame,{width=330,height=300}={}){
 const {points}=diagramPoints(v,frame),speeds=v.speeds.map(s=>s.angular_velocity),critical=v.critical_speeds.map(c=>c.angular_velocity);
 const L=52,R=24,T=14,B=40,x1=Math.max(...speeds,...critical,0)||1,y1=Math.max(...points.map(p=>p.f),0)||1;
 return {width,height,L,R,T,B,x1,y1,X:w=>L+w/x1*(width-L-R),Y:f=>height-B-f/(1.04*y1)*(height-T-B)};
}
/** The diagram as SVG text. It holds no line that joins points: only axes, the critical speeds and f = Ω. */
export function diagramSvg(r,state,language=chosenLanguage(),size={}){
 const Z=STRINGS[language],v=r.values,g=diagramScale(v,state.frame,size),{points}=diagramPoints(v,state.frame),n=x=>x.toFixed(2);
 const {L,R,T,B,width,height,X,Y,x1,y1}=g,speeds=v.speeds.map(s=>s.angular_velocity),sorted=[...speeds].sort((a,b)=>a-b);
 const band=w=>{const i=sorted.indexOf(w),a=i>0?(sorted[i-1]+w)/2:w,b=i<sorted.length-1?(sorted[i+1]+w)/2:w;return [Math.min(X(a),X(w)-3),Math.max(X(b),X(w)+3)];};
 const shade=v.speeds.filter(s=>!s.static_deformation_in_range||isBuckled(s)).map(s=>{const [a,b]=band(s.angular_velocity);return `<rect class="${isBuckled(s)?'rk-buckled':'rk-range'}" x="${n(a)}" y="${T}" width="${n(b-a)}" height="${height-T-B}"/>`;}).join('');
 const grid=ticks(0,rpm(x1)).map(t=>{const x=X(t*Math.PI/30);return `<text x="${n(x)}" y="${height-B+14}" text-anchor="middle">${t}</text><line class="rk-axis" x1="${n(x)}" x2="${n(x)}" y1="${height-B}" y2="${height-B+4}"/>`;}).join('')+
  ticks(0,y1).map(t=>`<text x="${L-6}" y="${n(Y(t)+3)}" text-anchor="end">${t}</text><line class="rk-axis" x1="${L-4}" x2="${L}" y1="${n(Y(t))}" y2="${n(Y(t))}"/>`).join('');
 const lines=v.critical_speeds.map((c,i)=>`<line class="rk-critical" data-rk-critical="${i+1}" x1="${n(X(c.angular_velocity))}" x2="${n(X(c.angular_velocity))}" y1="${T}" y2="${height-B}"><title>${esc(Z.critical_line)} ${i+1}: ${esc(speedText(c.angular_velocity))}</title></line>`).join('');
 // once per turn: f = Omega / (2 pi), up to the edge of the diagram
 const top=Math.min(x1,2*Math.PI*1.04*y1),turn=state.frame==='stationary'?`<line class="rk-turn" x1="${n(X(0))}" y1="${n(Y(0))}" x2="${n(X(top))}" y2="${n(Y(top/2/Math.PI))}"><title>${esc(Z.one_per_turn)}</title></line>`:'';
 const sense={forward:Z.forward,backward:Z.backward,plain:Z.plain};
 const marks=points.map(p=>`<path class="rk-point ${p.stable?p.sense:'unstable'}${p.k===state.speed?' chosen':''}" data-rk-point="${p.k}:${p.j+1}" d="${mark(p,X(p.omega),Y(p.f))}"><title>${esc(`${speedText(p.omega)}, ${Z.mode} ${p.j+1}: ${hertz(p.f)}, ${p.stable?sense[p.sense]:Z.unstable}${isBuckled(v.speeds[p.k])?`, ${Z.buckled_mark}`:''}`)}</title></path>`).join('');
 return `<svg class="rk-diagram" id="rk-diagram" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(`${Z.diagram}, ${Z[state.frame]}: ${points.length}`)}">${shade}`+
  `<line class="rk-axis" x1="${L}" x2="${width-R}" y1="${height-B}" y2="${height-B}"/><line class="rk-axis" x1="${L}" x2="${L}" y1="${T}" y2="${height-B}"/>${grid}${lines}${turn}${marks}`+
  `<text x="${n((L+width-R)/2)}" y="${height-6}" text-anchor="middle">${esc(Z.speed)} (rpm)</text><text x="${-(height-B+T)/2}" y="12" text-anchor="middle" transform="rotate(-90)">${esc(Z.frequency)} (Hz)</text></svg>`;
}
/** The key of the diagram: [mark points, words] of what is drawn. */
function legend(r,state,Z){
 const {points}=diagramPoints(r.values,state.frame),sample=(p,words)=>`<li><svg viewBox="0 0 12 12" width="12" height="12" aria-hidden="true"><path class="rk-point ${p.stable?p.sense:'unstable'}" d="${mark(p,6,6)}"/></svg> ${esc(words)}</li>`;
 const bar=(cls,words)=>`<li><svg viewBox="0 0 12 12" width="12" height="12" aria-hidden="true">${cls==='rk-range'||cls==='rk-buckled'?`<rect class="${cls}" width="12" height="12"/>`:`<line class="${cls}" x1="6" x2="6" y1="0" y2="12"/>`}</svg> ${esc(words)}</li>`;
 return `<ul class="rk-legend">${['forward','backward','plain'].filter(s=>points.some(p=>p.stable&&p.sense===s)).map(s=>sample({stable:true,sense:s},Z[s])).join('')}`+
  `${points.some(p=>!p.stable)?sample({stable:false},Z.unstable):''}${r.values.critical_speeds.length?bar('rk-critical',Z.critical_line):''}`+
  `${state.frame==='stationary'?bar('rk-turn',Z.one_per_turn):''}${r.values.speeds.some(s=>!s.static_deformation_in_range&&!isBuckled(s))?bar('rk-range',Z.out_of_range):''}${r.values.speeds.some(isBuckled)?bar('rk-buckled',Z.buckled_mark):''}</ul>`;
}
/** The critical speeds as rows [number, rpm, rad/s, residual]. */
export const criticalRows=v=>v.critical_speeds.map((c,i)=>[String(i+1),speedText(c.angular_velocity),`${sig(c.angular_velocity)} rad/s`,Number(c.relative_residual).toExponential(2)]);
/** Whether the static state at a speed (a row of values.speeds) has buckled on its supports: no real state has its frequencies. */
export const isBuckled=s=>(s?.unstable_static_modes??0)>0;
/** A frequency (Hz) of a speed in words, marked when its static state has buckled. */
export const frequencyOf=(s,f,language=chosenLanguage())=>hertz(f)+(isBuckled(s)?` (${STRINGS[language].buckled})`:'');
/** The modes of a speed: [mode, frequency, growth rate, whirl, stationary frame, stable]. */
export function modeRows(v,k,language=chosenLanguage()){
 const Z=STRINGS[language],s=v.speeds[k];
 return s.frequency.map((f,j)=>[String(j+1),hertz(f),`${sig(s.growth_rate[j])} 1/s`,(s.whirl[j]<0?'−':'+')+Math.abs(s.whirl[j]).toFixed(3),
  s.stationary_frequency[j]===null?'—':`${hertz(s.stationary_frequency[j])}${s.stationary_direction[j]?`, ${Z[`seen_${s.stationary_direction[j]}`]}`:''}`,isBuckled(s)?Z.buckled:s.mode_stable[j]?Z.yes_word:Z.no_word]);
}
/** Why modes of a speed have no value in the stationary frame: the engine's sentences, each once, with the modes. */
export function absentReasons(v,k){
 const by=new Map();
 v.speeds[k].stationary_absent.forEach((i,j)=>{if(i!==null)by.set(i,[...(by.get(i)||[]),j+1]);});
 return [...by].map(([i,modes])=>({modes,reason:v.stationary_absent_reasons[i]}));
}

// ---- the surface --------------------------------------------------------------------------------------

function decode(b64){const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);return new Float32Array(bytes.buffer);}
function encode(a){const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));return btoa(s);}
/** One mode's complex shape at the surface nodes: Float32Array, nodes x 3 x (re, im). */
export function complexShape(r,mode){
 const n=r.values.mode_count;if(!Number.isInteger(mode)||mode<1||mode>n)fail(`mode: 1 to ${n}`);
 const all=decode(r.surface.rotating_mode_shapes),per=all.length/n;return all.subarray((mode-1)*per,mode*per);
}
/** The drawn scale of a mode: its largest magnitude as 5 % of the domain's diagonal (2 figures). */
export function shapeScale(r,mode){
 const largest=r.surface.rotating_mode_shape_max.values[mode-1];
 let diagonal=domainDiagonal(r.document);
 if(!diagonal){const p=decode(r.surface.positions),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  p.forEach((x,i)=>{lo[i%3]=Math.min(lo[i%3],x);hi[i%3]=Math.max(hi[i%3],x);});diagonal=Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]);}
 return largest>0&&diagonal?Number((0.05*diagonal/largest).toPrecision(2)):0;
}
/** The quantities of the surface, the default first. */
export const ROTATING_QUANTITIES=Object.freeze([
 Object.freeze({field:'mode_shape_magnitude',label:W.shape_magnitude,unit:'relative',title:W.shape_magnitude,titleKo:STRINGS.ko.shape_magnitude,where:'nodes'}),
 Object.freeze({field:'static_displacement_magnitude',label:W.static_magnitude,unit:'m',title:W.static_magnitude,titleKo:STRINGS.ko.static_magnitude,where:'nodes'})]);
/** The surface of a mode at a phase (degrees), moved by scale x Re(phi exp(-i phase)) and coloured by |phi|; or the static
 * displacement, moved by itself and coloured by its size. Null without shapes. */
export function rotatingSurface(r,field,mode,phase=0){
 if(!hasShapes(r))return null;
 const s=r.surface,rest=decode(s.positions),positions=new Float32Array(rest.length),values=new Float32Array(rest.length/3),still=field==='static_displacement_magnitude';
 if(still){
  const u=decode(s.static_displacement);
  for(let i=0;i<values.length;i++){values[i]=Math.hypot(u[3*i],u[3*i+1],u[3*i+2]);for(let c=0;c<3;c++)positions[3*i+c]=rest[3*i+c]+u[3*i+c];}
 }else{
  const phi=complexShape(r,mode),scale=shapeScale(r,mode),a=phase*Math.PI/180,cos=Math.cos(a),sin=Math.sin(a);
  for(let i=0;i<values.length;i++){
   values[i]=Math.hypot(...phi.subarray(6*i,6*i+6));
   for(let c=0;c<3;c++)positions[3*i+c]=rest[3*i+c]+scale*(phi[6*i+2*c]*cos+phi[6*i+2*c+1]*sin);
  }
 }
 let lo=Infinity,hi=-Infinity;for(const x of values){lo=Math.min(lo,x);hi=Math.max(hi,x);}
 const unit=still?'m':'relative',base={...s,temperature_min:{value:lo,unit},temperature_max:{value:hi,unit},field:still?field:'mode_shape_magnitude',entry:mode,phase:still?0:phase};
 for(const k of [...PACKED_ROTATING,'values','minimum','maximum'])delete base[k];
 return {...base,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values)};
}
/** The body at rest, drawn grey: what is shown where the run has no shape, so that no earlier shape is left standing. */
export function restSurface(r){
 const base={...r.surface,temperature_min:{value:0,unit:'relative'},temperature_max:{value:0,unit:'relative'}};
 for(const k of [...PACKED_ROTATING,'values','minimum','maximum'])delete base[k];
 return {...base,temperature:encode(new Float32Array(decode(base.positions).length/3).fill(NaN))};
}
/** The record keys a drawn surface does not carry. */
export const PACKED_ROTATING=Object.freeze(['rotating_mode_shapes','rotating_mode_shape_max','static_displacement','static_displacement_max']);
/** The words under the view, or why no shape is drawn. */
export function shapeWords(r,state,field,mode,language=chosenLanguage()){
 const Z=STRINGS[language],at=r.values.mode_shape_speed;
 if(!at||!hasShapes(r))return Z.shapes_absent;
 const speed=speedText(at.value);
 if(!shapesHere(r,state))return fill(Z.shapes_elsewhere,{speed});
 if(field==='static_displacement_magnitude')return fill(Z.static_at,{speed});
 const scale=shapeScale(r,mode);
 return fill(Z.shape_at,{mode,speed,frequency:frequencyOf(r.values.speeds[state.speed],r.values.speeds[state.speed].frequency[mode-1],language),phase:state.phase,scale:scale>=1e-3&&scale<1e6?scale:scale.toExponential(1)});
}
/** The CSV of a mode's complex shape at the surface nodes. */
export function shapeCsv(r,mode){
 const s=r.surface,phi=complexShape(r,mode),p=decode(s.positions),o=s.origin_m||[0,0,0],at=r.values.mode_shape_speed.value,row=r.values.speeds.find(x=>x.angular_velocity===at);
 const lines=[`# mode ${mode} at ${at} rad/s: ${row.frequency[mode-1]} Hz in the frame that turns with the body`,
  ...(r.warnings||[]).map(w=>`# WARNING ${w.code} at ${w.path}: ${String(w.message).replace(/\s+/g,' ')}`),
  '# complex shape phi exp(-i omega t), relative (mass-normalised); motion at the phase theta: re cos(theta) + im sin(theta)',
  'x_m,y_m,z_m,x_re,x_im,y_re,y_im,z_re,z_im'];
 for(let i=0;i<p.length/3;i++)lines.push([p[3*i]+o[0],p[3*i+1]+o[1],p[3*i+2]+o[2],...phi.subarray(6*i,6*i+6)].join(','));
 return lines.join('\n')+'\n';
}

// ---- the run page --------------------------------------------------------------------------------------

const table=(id,head,rows,current=-1)=>`<div class="rk-scroll"><table class="m3-values" id="${id}"><thead><tr>${head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>`+
 rows.map((row,k)=>`<tr${k===current?' aria-current="true"':''}>${row.map((c,j)=>j===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')+`</tbody></table></div>`;
/** The page's sections for a run: the frame, the critical speeds, the diagram, the table of the chosen speed and the shape
 * controls. `mode` and `field` are the shown ones. */
export function rotatingSections(r,state,{mode,field},language=chosenLanguage()){
 const Z=STRINGS[language],v=r.values,{absent}=diagramPoints(v,state.frame),still=hasStationary(r),chosen=v.speeds[state.speed];
 const frames=`<fieldset class="rk-frame" id="rk-frame"><legend>${esc(Z.frame)}</legend>`+(still?['rotating','stationary'].map(f=>
   `<label><input type="radio" name="rk-frame" value="${f}" data-rk-frame${state.frame===f?' checked':''}> ${esc(Z[f])}</label>`).join(''):`<strong>${esc(Z.rotating)}</strong>`)+
  `<p>${esc(state.frame==='stationary'?Z.frame_stationary:Z.frame_rotating)}</p>${still?'':`<p class="muted" id="rk-frame-why">${esc(Z.frame_undeclared)}</p>`}</fieldset>`;
 const critical=`<h4>${esc(Z.critical)}</h4>`+(v.critical_speed_count?table('rk-critical',[Z.index,Z.speed,'rad/s',Z.residual],criticalRows(v))+`<p class="muted">${esc(Z.critical_meaning)}</p>`:`<p id="rk-critical-none">${esc(Z.critical_none)}</p>`);
 const diagram=`<h4>${esc(Z.diagram)}</h4><figure class="rk-figure">${diagramSvg(r,state,language)}<figcaption>${legend(r,state,Z)}<p class="muted" id="rk-why">${esc(Z.diagram_why)}</p>`+
  `${absent?`<p class="muted" id="rk-absent">${esc(fill(Z.absent,{count:absent}))}</p>`:''}<p class="muted">${esc(Z.only_listed)}</p></figcaption></figure>`;
 const reasons=absentReasons(v,state.speed);
 const modes=`<label class="m3-field">${esc(Z.table)} <select id="rk-speed" data-rk-speed>${v.speeds.map((s,k)=>`<option value="${k}"${k===state.speed?' selected':''}>${esc(speedText(s.angular_velocity))}${isBuckled(s)?` · ${esc(Z.buckled)}`:s.stable?'':` · ${esc(Z.unstable)}`}</option>`).join('')}</select></label>`+
  `<p class="muted">${esc(Z.index_note)}</p>`+table('rk-modes',[Z.index,Z.frequency,Z.growth,Z.whirl,Z.seen,Z.stable],modeRows(v,state.speed,language))+
  (reasons.length?`<ul class="muted" id="rk-reasons">${reasons.map(x=>`<li>— ${esc(Z.mode)} ${x.modes.join(', ')}: ${esc(x.reason)}</li>`).join('')}</ul>`:'')+
  (chosen.unstable_static_modes?`<p class="rk-warn">${esc(fill(Z.static_unstable,{count:chosen.unstable_static_modes}))}</p>`:'');
 const drawn=hasShapes(r)&&shapesHere(r,state),shapeField=field!=='static_displacement_magnitude';
 const shape=`<h4>${esc(Z.shape)}</h4>`+(drawn?`<label class="m3-field">${esc(Z.colour)} <select id="m3-quantity" data-m3-wave-field>${[['mode_shape_magnitude',Z.shape_magnitude],['static_displacement_magnitude',Z.static_magnitude]].map(([f,l])=>
    `<option value="${f}"${f===field?' selected':''}>${esc(l)}</option>`).join('')}</select></label>`+
   (shapeField?`<label class="m3-field">${esc(Z.mode)} <select id="m3-mode" data-m3-wave-entry>${chosen.frequency.map((f,j)=>`<option value="${j+1}"${j+1===mode?' selected':''}>${j+1} · ${esc(frequencyOf(chosen,f,language))}</option>`).join('')}</select></label>`+
    `<label class="m3-field">${esc(Z.phase)} <select id="rk-phase" data-rk-phase>${PHASES.map(p=>`<option value="${p}"${p===state.phase?' selected':''}>${p}°</option>`).join('')}</select></label>`:''):'')+
  `<p id="rk-shape-words" aria-live="polite">${esc(shapeWords(r,state,field,mode,language))}</p>`;
 return `<div class="rk" translate="no" lang="${language}">${frames}${critical}${diagram}${modes}${shape}</div>`;
}

// ---- words the shared 3D page asks for -----------------------------------------------------------------

export const rotatingName=()=>W.kind;
export const rotatingRunWords=(language='en')=>STRINGS[language].run;
/** The menu of the kept modes: none without shapes. */
export const rotatingMenu=r=>{const at=r.values.mode_shape_speed?.value,s=r.values.speeds.find(x=>x.angular_velocity===at);
 return s&&(hasShapes(r)||r.maps!=='kept')?s.frequency.map((f,j)=>({index:j+1,label:`${W.mode} ${j+1} · ${frequencyOf(s,f,'en')}`})):[];};
export const MODE_WORD=W.mode;
/** The first rows of the values, for the run list and the notice. */
export const rotatingValueRows=v=>[...v.critical_speeds.map((c,i)=>[`${W.critical_line} ${i+1}`,speedText(c.angular_velocity)]),
 ...v.speeds.map(s=>[`${W.lowest}, ${speedText(s.angular_velocity)}`,frequencyOf(s,s.frequency[0],'en')])];
export const rotatingProbeText=(a,at)=>`${W.mode} ${a.mode} (${hertz(a.frequency.value)}, ${speedText(a.angular_velocity.value)}): |φ| = ${sig(a.mode_shape_magnitude.value,4)} (relative), `+
 `static u = (${a.static_displacement.value.map(x=>sig(x,4)).join(', ')}) m ${at}`;
/** The same in Korean, with the point and its region in it. */
export const rotatingProbeTextKo=(a,unit)=>`(${a.point.map(x=>sig(x,4)).join(', ')}) ${unit}, ${a.region}: ${STRINGS.ko.mode} ${a.mode}(${hertz(a.frequency.value)}, ${speedText(a.angular_velocity.value)}), |φ| = ${sig(a.mode_shape_magnitude.value,4)}(상대값), `+
 `정적 변위 u = (${a.static_displacement.value.map(x=>sig(x,4)).join(', ')}) m`;
/** Compare: the critical speeds by number, then the lowest frequency at each speed that both runs have. */
export function rotatingCompareRows(a,b,row){
 const va=a.values,vb=b.values,out=[];
 for(let i=0;i<Math.max(va.critical_speeds.length,vb.critical_speeds.length);i++){
  const x=va.critical_speeds[i],y=vb.critical_speeds[i];out.push(row(`${W.critical_line} ${i+1}`,x&&rpm(x.angular_velocity),y&&rpm(y.angular_velocity),' rpm'));}
 for(const s of va.speeds){const t=vb.speeds.find(x=>x.angular_velocity===s.angular_velocity);if(!t)continue;
  const r=row(`${W.lowest}, ${speedText(s.angular_velocity)}`,s.frequency[0],t.frequency[0],' Hz'),marked=[isBuckled(s),isBuckled(t)];
  out.push(marked.some(Boolean)?[r[0],...[1,2].map(k=>marked[k-1]?`${r[k]} (${W.buckled})`:r[k]),'—',...r.slice(4)]:r);}
 return out;
}
