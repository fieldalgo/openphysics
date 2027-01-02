// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's nonlinear solid kinds (N1): Contact (mechanics.contact3d), Plasticity
// (mechanics.plasticity3d) and Large deformation (mechanics.hyperelasticity3d), solved by the run route
// (simcase.studio.contact3d_runs, plasticity3d_runs, hyperelasticity3d_runs). No heat: Studio writes
// the one physics entry at physics.solid, as Structure does (workspace-model3d-structure.mjs).
// Pure functions of the document (each edit a new document, one Undo step):
//   - Adding a kind replaces the model's physics entry (its settings dropped with a note; Undo restores
//     them). Removing it deletes physics.solid (and physics when nothing else is left), so add then
//     remove gives the document back. Supports are Structure's (setSolidSupport works on these kinds).
//   - Every kind: a prescribed displacement on a boundary name (x, y and z, each optional, as a length).
//   - Contact: contact pairs, each a slave boundary against a master boundary of another body or a rigid
//     plane (a point, a normal and an optional displacement). Plasticity: the load factors (required),
//     each material's yield stress and hardening moduli. Large deformation: the load steps or the load
//     factors (increasing from above 0, ending at 1).
// The results reuse the deformed drawing of Structure: the record keeps u per surface node and the von
// Mises stress per surface triangle, and the kind's own field (contact pressure per surface node, the
// equivalent plastic strain or the largest principal stretch per surface triangle) at the end of the
// load path. Another load step or field comes from a run the server holds (surface?step=k).
// Large-strain plasticity (mechanics.finite_strain_plasticity3d, finite_plasticity3d_runs): the load factors, the
// element order (2 by default), the mean dilatation, curved cavity faces and the acknowledgement of W-P1-LOCKING;
// the materials take no kinematic hardening. Its run keeps u, the equivalent plastic strain and det F at every
// converged load factor, the stresses at the last; the force-displacement curve comes from the kind's own table
// (values.table), and a path that stopped is shown stopped with its converged part.
// The words of this module are in STRINGS (English and Korean, the same keys).
import {writtenNumber} from './workspace-number.mjs';
import {QUANTITIES as STRESS_QUANTITIES,lengthText,supportLabels} from './workspace-model3d-stress.mjs';
import {replacePhysics as replaceSolid,SOLID_KEY} from './workspace-model3d-structure.mjs';
import {lineGraph} from './workspace-model3d-time.mjs';
import {unitsOf} from './workspace-units.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';

export const CONTACT='mechanics.contact3d';
export const PLASTIC='mechanics.plasticity3d';
export const HYPER='mechanics.hyperelasticity3d';
export const FINITE='mechanics.finite_strain_plasticity3d';
export const CONTACT_RECORD='mechanics-contact3d-run-v1';
export const PLASTIC_RECORD='mechanics-plasticity3d-run-v1';
export const HYPER_RECORD='mechanics-hyperelasticity3d-run-v1';
export const FINITE_RECORD='mechanics-finite-strain-plasticity3d-run-v1';
/** F1: the record of a contact document with a friction coefficient (a load path; stick and slip). */
export const FRICTION_RECORD='mechanics-contact3d-friction-run-v1';
export const MODEL_TYPES=Object.freeze(['neo_hookean','mooney_rivlin','ogden']);
export const MAXIMUM_OGDEN_TERMS=6;
export const NONLINEAR_KINDS=Object.freeze([CONTACT,PLASTIC,HYPER,FINITE]);
export const NONLINEAR_RECORDS=Object.freeze([CONTACT_RECORD,PLASTIC_RECORD,HYPER_RECORD,FRICTION_RECORD,FINITE_RECORD]);
/** The kind's own record field (beside displacement and von_mises_stress). */
export const KIND_FIELD=Object.freeze({[CONTACT_RECORD]:'contact_pressure',[FRICTION_RECORD]:'contact_pressure',[PLASTIC_RECORD]:'equivalent_plastic_strain',
 [HYPER_RECORD]:'stretch',[FINITE_RECORD]:'equivalent_plastic_strain'});
export const MAXIMUM_LOAD_FACTORS=200;
/** The material keys each plastic model of mechanics.plasticity3d needs beside E and ν, and how the tree names them. */
const MODEL_KEYS=Object.freeze({j2:['yield_stress'],chaboche:['yield_stress','back_stresses'],drucker_prager:['friction_angle','dilation_angle','cohesion']});
/** The model of a mechanics.plasticity3d entry: 'j2' when absent. */
export const plasticModelOf=e=>isObject(e?.model)&&MODEL_KEYS[e.model.type]?e.model.type:'j2';
/** The words of the three kinds, in English and Korean (equal key sets; K9). */
export const STRINGS=Object.freeze({
 en:Object.freeze({
  contact:'Contact (3D)',plasticity:'Plasticity (3D)',hyper:'Large deformation (3D)',
  add_contact:'Add Contact',add_plasticity:'Add Plasticity',add_hyper:'Add Large deformation',
  removed_contact:'Contact settings removed; Undo restores them.',
  removed_plasticity:'Plasticity settings removed; Undo restores them.',
  removed_hyper:'Large deformation settings removed; Undo restores them.',
  elastic_material:'Elastic material',plastic_material:'Elastic-plastic material',
  from_materials_e:'from Materials (E, ν)',from_materials_p:'from Materials (E, ν, σy, hardening)',
  from_materials_chaboche:'from Materials (E, ν, σy, back stresses)',from_materials_drucker_prager:'from Materials (E, ν, friction and dilation angle, cohesion)',
  model_chaboche:'Chaboche (cyclic metal)',model_drucker_prager:'Drucker–Prager (soil, rock, concrete)',load_cases:'Load cases',
  no_form:'Studio has no form for this model or for load cases. Edit the document as JSON and run it with simcase run.',
  prescribed:'Prescribed displacement',pair:'Contact pair',slave:'Slave',master:'Master',rigid_plane:'Rigid plane',
  no_pair:'not set: add a contact pair',load_factors:'Load factors',load_steps:'Load steps',
  yield_stress:'Yield stress',isotropic:'Isotropic hardening modulus',kinematic:'Kinematic hardening modulus',
  hardening_zero:'taken as 0 when not given',
  run_contact:'Displacement (deformed) · contact pressure',run_plasticity:'Displacement (deformed) · equivalent plastic strain',
  run_hyper:'Displacement (deformed) · stretch',
  contact_pressure:'Contact pressure',gap:'Gap',equivalent_plastic_strain:'Equivalent plastic strain',
  stretch:'Largest principal stretch',volume_ratio:'Volume ratio J',plastic_strain:'Plastic strain',
  step:'Load step',load_factor:'Load factor',newton:'Newton updates',contact_force:'Contact force',
  contact_area:'Contact area',active_nodes:'Active nodes',iterations:'Active-set iterations',
  yielded:'Yielded tetrahedra',strain_energy:'Strain energy',force_imbalance:'Force imbalance',
  largest_u:'Largest displacement |u|',largest_vm:'Largest von Mises stress',reaction:'Reaction force',
  end_only:'kept at the end of the load path only',dimensionless:'dimensionless',
  step_note:'Each converged load factor is one step; the record keeps the last one.',
  mixed:'Compare takes two runs of one kind.',
  rigid_sphere:'Rigid sphere',friction:'Friction coefficient',frictionless:'frictionless',pair_friction:'pair friction coefficient',
  run_friction:'Displacement (deformed) · contact pressure, stick and slip',contact_state:'Contact state (0 open, 1 stick, 2 slip)',
  tangential_traction:'Tangential traction |t|',slip:'Slip |s|',stick_slip:'Stick / slip nodes',rigid_translation:'Rigid translation',stick_area:'Stick area',
  newton_iterations:'Newton iterations',model:'Material model',neo_hookean:'Neo-Hookean',mooney_rivlin:'Mooney–Rivlin',ogden:'Ogden',
  c01_fraction:'C01 fraction',ogden_terms:'Ogden terms (weight:exponent)',
  finite:'Large-strain plasticity (3D)',add_finite:'Add Large-strain plasticity',
  removed_finite:'Large-strain plasticity settings removed; Undo restores them.',
  from_materials_f:'from Materials (E, ν, σy, isotropic hardening)',
  run_finite:'Displacement (deformed) · equivalent plastic strain, large strain',
  det_f:'Volume ratio det F',element_order:'Element order',order_default:'2 (default: ten-node tetrahedra)',
  mean_dilatation:'Mean dilatation',curved_faces:'Curved cavity faces',on:'on',off:'off',
  curved_default:'on at element order 2 (default), as the component has spherical cavities',
  accept:'Acknowledge the linear-tetrahedron warning',accepted:'acknowledged',
  last_only:'kept at the last converged load factor only',
  pk1:'First Piola–Kirchhoff stress',deformation_gradient:'Deformation gradient F',cp_inv:'Inverse plastic metric Cp⁻¹',
  curve:'Force–displacement',curve_x:'x',curve_y:'y',
  curve_mean:'A displacement is the arithmetic mean over the name’s nodes (every ten-node dof): not the area mean on unequal spacing, not the work-conjugate displacement under a traction, and the prescribed value exactly on a prescribed face.',
  curve_halved:'Each dot is a converged load factor; halved increments are steps too.',
  curve_pick:'Choose a dot to show that load step.',last_converged:'last converged',
  energy_curve:'Strain energy against the load factor (this kind keeps no reaction per load factor).',
  stopped:'Stopped',stopped_at:'Stopped at load factor {at} of {target}',
  stopped_note:'The path stopped: the tables, the curve and the view are its converged part, not a finished run.',
  compare_stopped:'Compare takes complete runs; run {n} stopped at load factor {at}.',
  warning:'Warning',unknowns:'Unknowns',factors:'Load factors',
  cancel_note:'Cancel marks the run cancelled at once; the solve finishes in the background and its result is discarded.',
  traction_nominal:'Traction is nominal: Pa per reference area, fixed in direction.',
  kinematic_refused:'mechanics.finite_strain_plasticity3d has no kinematic hardening (its finite-strain form is not unique); remove it, or use mechanics.plasticity3d',
  export_curve:'Force–displacement (CSV)',complete:'Complete',curved_cavities:'Curved cavities',
 }),
 ko:Object.freeze({
  contact:'접촉 (3D)',plasticity:'소성 (3D)',hyper:'대변형 (3D)',
  add_contact:'접촉 추가',add_plasticity:'소성 추가',add_hyper:'대변형 추가',
  removed_contact:'접촉 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  removed_plasticity:'소성 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  removed_hyper:'대변형 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  elastic_material:'탄성 재료',plastic_material:'탄소성 재료',
  from_materials_e:'재료에서 (E, ν)',from_materials_p:'재료에서 (E, ν, σy, 경화)',
  from_materials_chaboche:'재료에서 (E, ν, σy, 배응력)',from_materials_drucker_prager:'재료에서 (E, ν, 마찰각, 팽창각, 점착력)',
  model_chaboche:'Chaboche(반복 하중을 받는 금속)',model_drucker_prager:'Drucker–Prager(흙, 암석, 콘크리트)',load_cases:'하중 케이스',
  no_form:'이 모형과 하중 케이스는 스튜디오에 입력 양식이 없습니다. 문서를 JSON으로 고치고 simcase run으로 실행하세요.',
  prescribed:'지정 변위',pair:'접촉 쌍',slave:'종속면',master:'주면',rigid_plane:'강체 평면',
  no_pair:'미설정: 접촉 쌍을 추가하세요',load_factors:'하중 계수',load_steps:'하중 단계 수',
  yield_stress:'항복 응력',isotropic:'등방 경화 계수',kinematic:'이동 경화 계수',
  hardening_zero:'주지 않으면 0으로 봅니다',
  run_contact:'변위(변형) · 접촉 압력',run_plasticity:'변위(변형) · 등가 소성 변형률',
  run_hyper:'변위(변형) · 신장비',
  contact_pressure:'접촉 압력',gap:'틈',equivalent_plastic_strain:'등가 소성 변형률',
  stretch:'최대 주 신장비',volume_ratio:'부피비 J',plastic_strain:'소성 변형률',
  step:'하중 단계',load_factor:'하중 계수',newton:'뉴턴 갱신 수',contact_force:'접촉력',
  contact_area:'접촉 면적',active_nodes:'활성 절점 수',iterations:'활성 집합 반복 수',
  yielded:'항복한 사면체 수',strain_energy:'변형 에너지',force_imbalance:'힘 불균형',
  largest_u:'최대 변위 |u|',largest_vm:'최대 von Mises 응력',reaction:'반력',
  end_only:'하중 경로 끝에서만 남깁니다',dimensionless:'무차원',
  step_note:'수렴한 하중 계수 하나가 한 단계이며, 기록은 마지막 단계를 남깁니다.',
  mixed:'비교는 같은 종류의 실행 둘을 받습니다.',
  rigid_sphere:'강체 구',friction:'마찰 계수',frictionless:'마찰 없음',pair_friction:'쌍의 마찰 계수',
  run_friction:'변위(변형) · 접촉 압력, 고착과 미끄럼',contact_state:'접촉 상태 (0 열림, 1 고착, 2 미끄럼)',
  tangential_traction:'접선 표면력 |t|',slip:'미끄럼 |s|',stick_slip:'고착 / 미끄럼 절점',rigid_translation:'강체 평행 이동',stick_area:'고착 면적',
  newton_iterations:'뉴턴 반복 수',model:'재료 모형',neo_hookean:'네오-후크',mooney_rivlin:'무니–리블린',ogden:'오그던',
  c01_fraction:'C01 비율',ogden_terms:'오그던 항 (가중치:지수)',
  finite:'대변형 소성 (3D)',add_finite:'대변형 소성 추가',
  removed_finite:'대변형 소성 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  from_materials_f:'재료에서 (E, ν, σy, 등방 경화)',
  run_finite:'변위(변형) · 등가 소성 변형률, 대변형',
  det_f:'부피비 det F',element_order:'요소 차수',order_default:'2 (기본: 10절점 사면체)',
  mean_dilatation:'평균 팽창',curved_faces:'곡면 공동 면',on:'켬',off:'끔',
  curved_default:'요소 차수 2에서 켬(기본), 구성 요소에 구형 공동이 있으므로',
  accept:'선형 사면체 경고 인정',accepted:'인정함',
  last_only:'마지막으로 수렴한 하중 계수에서만 남깁니다',
  pk1:'제1 Piola–Kirchhoff 응력',deformation_gradient:'변형 구배 F',cp_inv:'역 소성 계량 Cp⁻¹',
  curve:'힘–변위',curve_x:'가로',curve_y:'세로',
  curve_mean:'변위는 그 이름의 절점(모든 10절점 자유도)에 대한 산술 평균입니다: 간격이 고르지 않으면 면적 평균이 아니고, 견인력 아래에서는 일 공액 변위가 아니며, 지정된 면에서는 지정 값과 정확히 같습니다.',
  curve_halved:'점 하나가 수렴한 하중 계수 하나이며, 반감 증분도 단계입니다.',
  curve_pick:'점을 고르면 그 하중 단계를 보여 줍니다.',last_converged:'마지막 수렴',
  energy_curve:'하중 계수에 대한 변형 에너지(이 종류는 하중 계수마다 반력을 남기지 않습니다).',
  stopped:'멈춤',stopped_at:'하중 계수 {target} 가운데 {at}에서 멈춤',
  stopped_note:'경로가 멈췄습니다: 표, 곡선, 보기는 수렴한 부분이며 끝난 실행이 아닙니다.',
  compare_stopped:'비교는 끝난 실행만 받습니다. 실행 {n}은 하중 계수 {at}에서 멈췄습니다.',
  warning:'경고',unknowns:'미지수',factors:'하중 계수 수',
  cancel_note:'취소하면 실행을 곧바로 취소로 표시하고, 풀이는 뒤에서 끝난 뒤 그 결과를 버립니다.',
  traction_nominal:'견인력은 공칭입니다: 기준 면적당 Pa, 방향 고정.',
  kinematic_refused:'mechanics.finite_strain_plasticity3d에는 이동 경화가 없습니다(대변형 형태가 하나로 정해지지 않음). 지우거나 mechanics.plasticity3d를 쓰세요',
  export_curve:'힘–변위 (CSV)',complete:'완료',curved_cavities:'곡면 공동',
 })});
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
const keyOf=doc=>{const p=doc?.physics;const keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
/** The nonlinear entry of the document (contact, plasticity or large deformation), or null. */
export const nonlinearOf=doc=>{const e=entryOf(doc);return e&&NONLINEAR_KINDS.includes(e.type)?e:null;};
export const kindName=type=>type===CONTACT?W.contact:type===PLASTIC?W.plasticity:type===HYPER?W.hyper:type===FINITE?W.finite:null;
const removedWords=type=>type===CONTACT?W.removed_contact:type===PLASTIC?W.removed_plasticity:type===FINITE?W.removed_finite:W.removed_hyper;

/** Put a new nonlinear entry at physics.solid in place of the model's entry: {doc, notice}. */
function replace(doc,entry){
 const old=entryOf(doc);
 if(old&&NONLINEAR_KINDS.includes(old.type)){const out=copy(doc);out.physics={[SOLID_KEY]:entry};return {doc:out,notice:removedWords(old.type)};}
 return replaceSolid(doc,entry);
}
const adder=(type,entry)=>doc=>{if(entryOf(doc)?.type===type)return {doc,notice:null};refuseSwitch(doc,type);return replace(doc,{type,supports:{},...entry});};
/** Add Contact, Plasticity or Large deformation: {doc, notice}; a document already of the kind is returned as it is. */
export const addContact=adder(CONTACT,{contact:{}});
export const addPlasticity=adder(PLASTIC,{load_factors:[1]});
export const addLargeDeformation=adder(HYPER,{load_steps:10});
export const addFinitePlasticity=adder(FINITE,{load_factors:{values:[1]}});
/** Remove the nonlinear entry: physics.solid goes, and physics when it is empty. */
export function removeNonlinear(doc){
 const key=keyOf(doc),e=nonlinearOf(doc);
 if(!e)return {doc,notice:null};
 const out=copy(doc);delete out.physics[key];
 if(!Object.keys(out.physics).length)delete out.physics;
 return {doc:out,notice:removedWords(e.type)};
}
function withEntry(doc,what,types=NONLINEAR_KINDS){
 const e=nonlinearOf(doc);if(!e||!types.includes(e.type))fail(`Add ${types.map(kindName).join(' or ')} first (${what}).`);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}
const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
const L_UNITS=Object.keys(unitsOf(['prescribed_displacement','position'],['mm','m','um','nm']));
const P_UNITS=Object.keys(unitsOf(['yield_stress','isotropic_hardening_modulus','kinematic_hardening_modulus'],['Pa','kPa','MPa','GPa']));
function quantity(raw,units,what,{positive=false,nonnegative=false}={}){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${units[0]}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 if(positive&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be positive.`);
 if(nonnegative&&!(v>=0))fail(`${what[0].toUpperCase()+what.slice(1)} must not be negative.`);
 const unit=m[2]===undefined?units[0]:m[2].trim().replace('µm','um');
 if(!units.includes(unit))fail(`${unit} is not a unit of ${what} (${units.join(', ')}).`);
 return `${writtenNumber(m[1])} ${unit}`;
}
const boundary=(name,what)=>{const key=String(name??'').trim();if(!key)fail(`Enter the boundary name of the ${what}.`);return key;};

/** Set a prescribed displacement on a boundary name: {x?, y?, z?} lengths (an empty component is not held). */
export function setPrescribedDisplacement(doc,name,components){
 const key=boundary(name,'prescribed displacement'),held={};
 for(const a of ['x','y','z']){const raw=String(components?.[a]??'').trim();if(raw)held[a]=quantity(raw,L_UNITS,`the ${a} displacement`);}
 if(!Object.keys(held).length)fail('Give at least one of x, y and z.');
 const {out,e}=withEntry(doc,'a prescribed displacement');
 if(isObject(e.supports)&&key in e.supports)fail(`${key} also has a support; give that boundary one entry.`);
 e.prescribed_displacement={...(isObject(e.prescribed_displacement)?e.prescribed_displacement:{}),[key]:held};return out;
}
export function removePrescribedDisplacement(doc,name){
 const {out,e}=withEntry(doc,'a prescribed displacement');
 if(isObject(e.prescribed_displacement)){delete e.prescribed_displacement[name];if(!Object.keys(e.prescribed_displacement).length)delete e.prescribed_displacement;}
 return out;
}
/** Set (or change) a support on a boundary name: "fixed" or "roller", as Structure writes it. */
export function setSupport(doc,name,kind){
 const key=boundary(name,'support');
 if(kind!=='fixed'&&kind!=='roller')fail('A support is Fixed or Roller.');
 const {out,e}=withEntry(doc,'a support');
 if(isObject(e.prescribed_displacement)&&key in e.prescribed_displacement)fail(`${key} also has a prescribed displacement; give that boundary one entry.`);
 e.supports={...(isObject(e.supports)?e.supports:{}),[key]:kind};return out;
}
export function removeSupport(doc,name){
 const {out,e}=withEntry(doc,'a support');
 if(isObject(e.supports))delete e.supports[name];return out;
}
const PAIR=/^[A-Za-z_][A-Za-z0-9_]*$/;
const vector=(raw,units,what)=>{
 if(!Array.isArray(raw)||raw.length!==3)fail(`${what} has three components: x, y and z.`);
 return units?raw.map(v=>quantity(v,units,`a ${what} component`)):raw.map(v=>{const n=Number(String(v).trim());if(String(v).trim()===''||!Number.isFinite(n))fail(`${what}: ${v} is not a number.`);return n;});
};
/**
 * Set a contact pair: {slave, master} (a boundary of another body) or {slave, plane: {point, normal,
 * displacement?}} (a rigid plane: point and displacement lengths, normal three numbers, not zero).
 */
export function setContactPair(doc,pair,spec){
 const name=String(pair??'').trim();
 if(!PAIR.test(name))fail('A contact pair is named by a word: letters, digits and _, not starting with a digit.');
 const slave=boundary(spec?.slave,'slave');
 const {out,e}=withEntry(doc,'a contact pair',[CONTACT]);
 let entry;
 if(spec?.plane){
  const normal=vector(spec.plane.normal,null,'The normal');
  if(!normal.some(v=>v!==0))fail('The normal must not be zero.');
  entry={slave,rigid_plane:{point:vector(spec.plane.point,L_UNITS,'The point'),normal}};
  if(Array.isArray(spec.plane.displacement))entry.rigid_plane.displacement=vector(spec.plane.displacement,L_UNITS,'The displacement');
 }else{
  const master=boundary(spec?.master,'master');
  if(master===slave)fail('The master is the slave; self contact is not supported.');
  entry={slave,master};
 }
 const pairs=isObject(e.contact)?e.contact:{};
 if(!(name in pairs)&&Object.keys(pairs).length>=16)fail('At most 16 contact pairs.');
 e.contact={...pairs,[name]:entry};return out;
}
export function removeContactPair(doc,pair){
 const {out,e}=withEntry(doc,'a contact pair',[CONTACT]);
 if(isObject(e.contact))delete e.contact[pair];return out;
}
/** The load factors as written ("0.25, 0.5, 1"): Plasticity takes any finite path; Large deformation an
 * increasing one from above 0 that ends at 1 (and then drops its load steps). */
export function setLoadFactors(doc,text){
 const parts=String(text??'').split(/[,\s]+/).filter(Boolean),values=parts.map(Number);
 const {out,e}=withEntry(doc,'the load factors',[PLASTIC,HYPER,CONTACT,FINITE]);
 if(e.type===CONTACT&&!isFrictional(e))fail('Set a friction coefficient first: a frictionless contact is one solve and takes no load factors.');
 if(!values.length||values.length>MAXIMUM_LOAD_FACTORS)fail(`Give 1 to ${MAXIMUM_LOAD_FACTORS} load factors.`);
 values.forEach((v,i)=>{if(!Number.isFinite(v))fail(`${parts[i]} is not a finite number.`);});
 if(e.type===HYPER){
  if(!(values[0]>0&&values.every((v,i)=>i===0||v>values[i-1])&&values.at(-1)===1))fail('The load factors must increase from above 0 and end at 1.');
  delete e.load_steps;
 }
 // F1 (post hoc fix): a tagged array, as the shipped examples write it; the reader refuses a plain list of more
 // than 3 numbers (E-VALUE-FORM), which this setter wrote before
 e.load_factors={values};return out;
}
/** Remove the load factors (Plasticity needs them; a frictional contact then follows [1]). */
export function removeLoadFactors(doc){
 const {out,e}=withEntry(doc,'the load factors');delete e.load_factors;return out;
}
/** Whether a contact entry gives a friction coefficient, on itself or on a pair (F1). */
export const isFrictional=e=>e?.friction_coefficient!==undefined||Object.values(isObject(e?.contact)?e.contact:{}).some(p=>isObject(p)&&p.friction_coefficient!==undefined);
const coefficient=raw=>{
 const text=String(raw??'').trim(),v=Number(text);
 if(!/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(text)||!Number.isFinite(v))fail(`Enter the friction coefficient as a number, such as 0.3; ${text||'nothing'} is not one.`);
 if(v<0)fail('A friction coefficient must not be negative.');
 return v;
};
/**
 * Contact (F1): the Coulomb friction coefficient of the entry (pair null) or of one pair (an override); an empty
 * value removes it. A friction coefficient makes the contact a load path (load_factors; [1] when absent).
 */
export function setFriction(doc,raw,pair=null){
 const {out,e}=withEntry(doc,'a friction coefficient',[CONTACT]);
 const empty=String(raw??'').trim()==='';
 const target=pair===null?e:e.contact?.[pair];
 if(!isObject(target))fail(`No contact pair ${pair}.`);
 if(empty)delete target.friction_coefficient;else target.friction_coefficient=coefficient(raw);
 return out;
}
/** Large deformation (F1): the material model: neo_hookean (the default: no key), mooney_rivlin (C01 fraction 0,
 * which is Neo-Hookean, until set) or ogden (one term 1:2, which is Neo-Hookean at small strain, until set). */
export function setModel(doc,type){
 if(!MODEL_TYPES.includes(type))fail('A material model is Neo-Hookean, Mooney–Rivlin or Ogden.');
 const {out,e}=withEntry(doc,'the material model',[HYPER]);
 if(type==='neo_hookean'){delete e.model;return out;}
 if(e.model?.type===type)return out;
 e.model=type==='mooney_rivlin'?{type,c01_fraction:0}:{type,terms:[{weight:1,exponent:2}]};return out;
}
/** Mooney–Rivlin: the C01 fraction, 0 to 1. */
export function setC01Fraction(doc,raw){
 const text=String(raw??'').trim(),v=Number(text);
 const {out,e}=withEntry(doc,'the C01 fraction',[HYPER]);
 if(e.model?.type!=='mooney_rivlin')fail('Choose the Mooney–Rivlin model first.');
 if(text===''||!Number.isFinite(v)||v<0||v>1)fail('The C01 fraction is a number from 0 to 1.');
 e.model.c01_fraction=v;return out;
}
/** Ogden: the terms as "weight:exponent" pairs ("1:1.3, 0.0019:5, -0.0159:-2"), 1 to 6, weight × exponent > 0. */
export function setOgdenTerms(doc,text){
 const {out,e}=withEntry(doc,'the Ogden terms',[HYPER]);
 if(e.model?.type!=='ogden')fail('Choose the Ogden model first.');
 const parts=String(text??'').split(/[,\s]+/).filter(Boolean);
 if(!parts.length||parts.length>MAXIMUM_OGDEN_TERMS)fail(`Give 1 to ${MAXIMUM_OGDEN_TERMS} Ogden terms as weight:exponent.`);
 e.model.terms=parts.map(t=>{
  const m=/^([^:]+):([^:]+)$/.exec(t),w=m?Number(m[1]):NaN,a=m?Number(m[2]):NaN;
  if(!m||!Number.isFinite(w)||!Number.isFinite(a))fail(`${t} is not an Ogden term weight:exponent.`);
  if(a===0||!(w*a>0))fail(`${t}: each Ogden term needs a nonzero exponent and weight × exponent > 0.`);
  return {weight:w,exponent:a};
 });
 return out;
}
/** The words of a model entry: "Mooney–Rivlin (C01 fraction 0.3)". */
export function modelWords(model){
 if(!isObject(model)||model.type==='neo_hookean')return W.neo_hookean;
 if(model.type==='mooney_rivlin')return `${W.mooney_rivlin} (${W.c01_fraction} ${model.c01_fraction})`;
 return `${W.ogden} (${(model.terms||[]).map(t=>`${t.weight}:${t.exponent}`).join(', ')})`;
}
/** Large deformation: the number of equal load steps (1 to 200); drops the load factors. */
export function setLoadSteps(doc,raw){
 const text=String(raw??'').trim(),n=Number(text);
 if(!/^[0-9]+$/.test(text)||n<1||n>MAXIMUM_LOAD_FACTORS)fail(`Give 1 to ${MAXIMUM_LOAD_FACTORS} load steps.`);
 const {out,e}=withEntry(doc,'the load steps',[HYPER]);
 delete e.load_factors;e.load_steps=n;return out;
}
const MATERIAL_KEYS={yield_stress:{positive:true},isotropic_hardening_modulus:{nonnegative:true},kinematic_hardening_modulus:{nonnegative:true}};
/** Plasticity: a material's yield stress or hardening modulus (Pa units); an empty hardening modulus removes it (taken as 0).
 * Large-strain plasticity takes no kinematic hardening (the kind's words). */
export function setPlasticProperty(doc,material,key,raw){
 if(!(key in MATERIAL_KEYS))fail('A plastic property is yield_stress, isotropic_hardening_modulus or kinematic_hardening_modulus.');
 if(key==='kinematic_hardening_modulus'&&nonlinearOf(doc)?.type===FINITE&&String(raw??'').trim()!=='')fail(W.kinematic_refused);
 const out=copy(doc),m=out.materials?.[material];
 if(!isObject(m))fail(`No material ${material}.`);
 if(String(raw??'').trim()===''&&key!=='yield_stress'){delete m[key];return out;}
 m[key]=quantity(raw,P_UNITS,key==='yield_stress'?'a yield stress':'a hardening modulus',MATERIAL_KEYS[key]);return out;
}

/** Large-strain plasticity: the element order, "1" or "2"; empty removes the key (2, the kind's default). */
export function setFiniteOrder(doc,raw){
 const text=String(raw??'').trim(),{out,e}=withEntry(doc,'the element order',[FINITE]);
 if(text===''){delete e.element_order;return out;}
 if(text!=='1'&&text!=='2')fail('The element order is 1 or 2.');
 e.element_order=Number(text);return out;
}
const flag=(raw,what)=>{const t=String(raw??'').trim();if(t==='')return null;if(t==='true'||t==='false')return t==='true';fail(`${what} is on (true) or off (false).`);};
/** Large-strain plasticity: the mean dilatation (true, false; empty removes the key: true, the kind's default). */
export function setMeanDilatation(doc,raw){
 const v=flag(raw,'The mean dilatation'),{out,e}=withEntry(doc,'the mean dilatation',[FINITE]);
 if(v===null)delete e.mean_dilatation;else e.mean_dilatation=v;return out;
}
/** Large-strain plasticity: curved cavity faces (true, false; empty removes the key: on at order 2 with cavities). */
export function setCurvedFaces(doc,raw){
 const v=flag(raw,'Curved faces'),{out,e}=withEntry(doc,'curved faces',[FINITE]);
 if(v===null)delete e.curved_faces;else e.curved_faces=v;return out;
}
/** Large-strain plasticity: the reason that acknowledges W-P1-LOCKING (empty removes the acknowledgement). */
export function setLockingAccept(doc,raw){
 const text=String(raw??'').trim(),{out,e}=withEntry(doc,'the acknowledgement',[FINITE]);
 const accept={...(isObject(e.accept)?e.accept:{})};
 if(text==='')delete accept['W-P1-LOCKING'];else accept['W-P1-LOCKING']=text;
 if(Object.keys(accept).length)e.accept=accept;else delete e.accept;return out;
}
/** Whether a document's component has a spherical cavity (a sphere feature with material null). */
export function hasCavity(doc){
 const comps=Object.values(doc?.geometry?.components||{});
 return comps.some(c=>(c?.features||[]).some(f=>f?.type==='sphere'&&f.material===null));
}

// ---- tree ---------------------------------------------------------------------------------------

/** The row keys a refusal marks: the check's run part (its path). */
export function markedNonlinearRows(check){
 const marks=new Set(),path=check?.run?.ok===false?check.run.path||'':'';
 let m=/^physics\.[^.]+\.supports\.(.+)$/.exec(path);if(m)marks.add(`solid:support:${m[1]}`);
 m=/^physics\.[^.]+\.prescribed_displacement\.([^.]+)/.exec(path);if(m)marks.add(`nl:prescribed:${m[1]}`);
 m=/^physics\.[^.]+\.contact\.([^.]+)/.exec(path);if(m)marks.add(`nl:pair:${m[1]}`);
 if(/^physics\.[^.]+\.(load_factors|load_steps)$/.test(path))marks.add('nl:path');
 if(/^physics\.[^.]+\.friction_coefficient$/.test(path))marks.add('nl:friction');
 if(/^physics\.[^.]+\.model(\.|$)/.test(path))marks.add('nl:model');
 if(/^physics\.[^.]+\.element_order$/.test(path))marks.add('nl:order');
 if(/^physics\.[^.]+\.mean_dilatation$/.test(path))marks.add('nl:md');
 if(/^physics\.[^.]+\.curved_faces$/.test(path))marks.add('nl:curved');
 if(/^physics\.[^.]+\.accept(\.|$)/.test(path))marks.add('nl:accept');
 if(/^physics\.[^.]+(\.supports|\.prescribed_displacement|\.contact|\.element_order)?$/.test(path))marks.add('solid');
 if(/^materials\./.test(path))marks.add('solid:material');
 return marks;
}
const shown=v=>Array.isArray(v)?`(${v.join(', ')})`:String(v);
/** The tree rows of Contact, Plasticity or Large deformation (in place of Heat transfer's). */
export function nonlinearRows(doc,check=null,run=null){
 const e=nonlinearOf(doc);if(!e)return [];
 const marks=markedNonlinearRows(check),labels=supportLabels(doc),plastic=e.type===PLASTIC||e.type===FINITE;
 const model=e.type===PLASTIC?plasticModelOf(e):'j2';
 const keys=['youngs_modulus','poisson_ratio',...(plastic?MODEL_KEYS[model]:[])];
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&keys.some(k=>p[k]===undefined)).map(([n])=>n);
 const from=e.type===FINITE?W.from_materials_f:plastic?W[`from_materials_${model==='j2'?'p':model}`]:W.from_materials_e;
 const cases=e.type===PLASTIC&&isObject(e.load_cases)?Object.entries(e.load_cases):null;
 const prescribed=cases?cases.flatMap(([n,c])=>Object.entries(c?.prescribed_displacement||{}).map(([k,v])=>[k,v,n])):Object.entries(e.prescribed_displacement||{});
 const held=Object.keys(labels).length+prescribed.length;
 const rows=[{key:'solid',label:kindName(e.type),level:2,note:held?'':'not set: add a support',problem:marks.has('solid')||!held},
  {key:'solid:material',label:plastic?W.plastic_material:W.elastic_material,level:3,
   note:missing.length?`${from}; not set for ${missing.join(', ')}`:from,problem:marks.has('solid:material')}];
 for(const [key,kind] of Object.entries(e.supports||{}))
  if(labels[key])rows.push({key:`solid:support:${key}`,label:labels[key],level:3,note:`${key} · ${kind}`,problem:marks.has(`solid:support:${key}`)});
 prescribed.forEach(([key,c,name],i)=>rows.push({key:`nl:prescribed:${name?`${name}:`:''}${key}`,label:`${W.prescribed} ${i+1}`,level:3,
  note:`${name?`${name} · `:''}${key} · ${Object.entries(c).map(([a,v])=>`${a} ${v}`).join(', ')}`,problem:marks.has(`nl:prescribed:${key}`)}));
 if(e.type===PLASTIC&&model!=='j2')rows.push({key:'nl:model',label:W.model,level:3,note:W[`model_${model}`],problem:marks.has('nl:model')});
 if(cases){
  rows.push({key:'nl:path',label:W.load_cases,level:3,note:cases.map(([n,c])=>`${n}: ${shown(Array.isArray(c?.load_factors)?c.load_factors:c?.load_factors?.values??[])}`).join('; '),problem:marks.has('nl:path')});
 }else if(e.type===CONTACT){
  const pairs=Object.entries(e.contact||{});
  if(!pairs.length)rows.push({key:'nl:pair',label:W.pair,level:3,note:W.no_pair,problem:true});
  rows.push({key:'nl:friction',label:W.friction,level:3,note:e.friction_coefficient!==undefined?String(e.friction_coefficient):W.frictionless,problem:marks.has('nl:friction')});
  pairs.forEach(([name,p])=>rows.push({key:`nl:pair:${name}`,label:`${W.pair} ${name}`,level:3,
   note:`${p.slave} · ${p.master??(p.rigid_sphere?W.rigid_sphere:W.rigid_plane)}${p.friction_coefficient!==undefined?` · μ ${p.friction_coefficient}`:''}`,problem:marks.has(`nl:pair:${name}`)}));
  if(isFrictional(e)||e.load_factors!==undefined)rows.push({key:'nl:path',label:W.load_factors,level:3,
   note:e.load_factors!==undefined?shown(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??e.load_factors):'[1]',problem:marks.has('nl:path')});
 }else{
  const path=e.load_factors!==undefined?`${W.load_factors} ${shown(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??e.load_factors)}`:`${W.load_steps} ${e.load_steps??10}`;
  rows.push({key:'nl:path',label:e.load_factors!==undefined?W.load_factors:W.load_steps,level:3,note:path,problem:marks.has('nl:path')});
  if(e.type===HYPER)rows.push({key:'nl:model',label:W.model,level:3,note:modelWords(e.model),problem:marks.has('nl:model')});
  if(e.type===FINITE){
   const order=e.element_order??2,cavity=hasCavity(doc);
   const locking=lockingWarning(doc,run),orderNote=e.element_order===undefined?W.order_default:String(e.element_order);
   rows.push({key:'nl:order',label:W.element_order,level:3,warning:locking,problem:marks.has('nl:order'),
    note:locking?`${orderNote} · ${W.warning} W-P1-LOCKING${locking.acknowledged?` (${W.accepted})`:''}`:orderNote});
   const soft=softWarning(doc,run),mdNote=e.mean_dilatation===false?W.off:W.on;
   rows.push({key:'nl:md',label:W.mean_dilatation,level:3,warning:soft,problem:marks.has('nl:md'),
    note:soft?`${mdNote} · ${W.warning} W-MEAN-DILATATION-SOFT${soft.acknowledged?` (${W.accepted})`:''}`:mdNote});
   if(cavity||e.curved_faces!==undefined)rows.push({key:'nl:curved',label:W.curved_faces,level:3,
    note:e.curved_faces===undefined?(order===2&&cavity?W.curved_default:W.off):e.curved_faces?W.on:W.off,problem:marks.has('nl:curved')});
   if(order===1)rows.push({key:'nl:accept',label:W.accept,level:3,note:e.accept?.['W-P1-LOCKING']??'—',problem:marks.has('nl:accept')});
  }
 }
 return rows;
}
/** The W-P1-LOCKING warning of a run of this document (its record's values.warnings), as the tree row shows it:
 * {message, acknowledged} or null. */
export const lockingWarning=(doc,run)=>warningOf(run,'W-P1-LOCKING');
/** The same for W-MEAN-DILATATION-SOFT, at the mean dilatation row. */
export const softWarning=(doc,run)=>warningOf(run,'W-MEAN-DILATATION-SOFT');
function warningOf(run,code){
 const w=(run?.values?.warnings||[]).find(x=>x.code===code);
 return w?{message:w.message,acknowledged:w.acknowledged??null}:null;
}

// ---- results ------------------------------------------------------------------------------------

const DISPLACEMENT_AND_STRESS=STRESS_QUANTITIES.filter(q=>q.field!=='temperature');
const own=(field,label,unit,where)=>({field,label,unit,title:label,where});
const FULL=['xx','xy','xz','yx','yy','yz','zx','zy','zz'];
/** The quantities of each record: Structure's, then the kind's own. */
export const QUANTITIES=Object.freeze({
 [CONTACT_RECORD]:Object.freeze([own('contact_pressure',W.contact_pressure,'Pa','nodes'),own('gap',W.gap,'m','nodes'),...DISPLACEMENT_AND_STRESS]),
 [PLASTIC_RECORD]:Object.freeze([own('equivalent_plastic_strain',W.equivalent_plastic_strain,'1','triangles'),...DISPLACEMENT_AND_STRESS,
  ...['xx','yy','zz','xy','yz','xz'].map(c=>own(`plastic_strain_${c}`,`${W.plastic_strain} ${c}`,'1','triangles'))]),
 [HYPER_RECORD]:Object.freeze([own('stretch',W.stretch,'1','triangles'),own('volume_ratio',W.volume_ratio,'1','triangles'),...DISPLACEMENT_AND_STRESS]),
 [FRICTION_RECORD]:Object.freeze([own('contact_pressure',W.contact_pressure,'Pa','nodes'),own('contact_state',W.contact_state,'1','nodes'),
  own('tangential_traction',W.tangential_traction,'Pa','nodes'),own('slip',W.slip,'m','nodes'),own('gap',W.gap,'m','nodes'),...DISPLACEMENT_AND_STRESS]),
 [FINITE_RECORD]:Object.freeze([own('equivalent_plastic_strain',W.equivalent_plastic_strain,'1','triangles'),own('volume_ratio',W.det_f,'1','triangles'),
  ...DISPLACEMENT_AND_STRESS,
  ...FULL.map(c=>own(`first_piola_kirchhoff_stress_${c}`,`${W.pk1} ${c}`,'Pa','triangles')),
  ...FULL.map(c=>own(`deformation_gradient_${c}`,`${W.deformation_gradient} ${c}`,'1','triangles')),
  ...['xx','yy','zz','xy','yz','xz'].map(c=>own(`inverse_plastic_right_cauchy_green_${c}`,`${W.cp_inv} ${c}`,'1','triangles'))])});
/** The surface fields each record keeps beside u and the von Mises stress (F1: a frictional record also the state). */
const RECORD_OWN=Object.freeze({[CONTACT_RECORD]:['contact_pressure'],[PLASTIC_RECORD]:['equivalent_plastic_strain'],
 [HYPER_RECORD]:['stretch'],[FRICTION_RECORD]:['contact_pressure','contact_state'],
 [FINITE_RECORD]:['equivalent_plastic_strain','volume_ratio']});
export const isNonlinearRecord=r=>NONLINEAR_RECORDS.includes(r?.result);
export const isSteppedRecord=r=>r?.result===PLASTIC_RECORD||r?.result===HYPER_RECORD||r?.result===FRICTION_RECORD||r?.result===FINITE_RECORD;
export const quantitiesOf=r=>QUANTITIES[r?.result]||[];
export const quantityOf=(r,field)=>quantitiesOf(r).find(q=>q.field===field)||quantitiesOf(r)[0];
/** The unit as the colour bar writes it: a dimensionless quantity is "1 (dimensionless)". */
export const unitWords=q=>q.unit==='1'?`1 (${W.dimensionless})`:q.unit;
/** The steps of a stepped record (values.steps), or []. */
export const stepsOf=r=>Array.isArray(r?.values?.steps)?r.values.steps:[];
export const lastStep=r=>stepsOf(r).length||1;
/** A step row's load factor: a number (plasticity, large deformation) or a value object (F1: a frictional run). */
export const stepFactor=s=>Number(s?.load_factor?.value??s?.load_factor);
const STEPPED=new Set(['displacement','displacement_magnitude','displacement_x','displacement_y','displacement_z','equivalent_plastic_strain']);
const STEPPED_FINITE=new Set([...STEPPED,'volume_ratio']);
/** Whether a field of a record is answered at a step (a field the engine keeps at the end only is not). */
export const fieldAtStep=(r,field,step)=>step===lastStep(r)||r?.result===FRICTION_RECORD||
 (r?.result===FINITE_RECORD?STEPPED_FINITE.has(field):STEPPED.has(field)&&!(r?.result===HYPER_RECORD&&field==='equivalent_plastic_strain'));
/** The quantities of a stepped record kept at the last converged factor only (the page names them by the menu). */
export const lastOnlyFields=r=>isSteppedRecord(r)&&r?.result!==FRICTION_RECORD?quantitiesOf(r).filter(q=>!fieldAtStep(r,q.field,0)).map(q=>q.field):[];
/** Whether the record itself draws a field at a step (else a run the server holds must answer it). */
export const inRecord=(r,field,step)=>step===lastStep(r)&&['displacement','displacement_magnitude','displacement_x','displacement_y','displacement_z',
 'von_mises_stress',...(RECORD_OWN[r?.result]||[])].includes(field);
export const recomputeText=(r,field)=>`Recompute this run to show ${quantityOf(r,field).label}${isSteppedRecord(r)?' at this load step':''}.`;

function decode(b64,Type){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Type(bytes.buffer,bytes.byteOffset,bytes.byteLength/Type.BYTES_PER_ELEMENT);
}
function encode(a){
 const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';
 for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}
const range=values=>{let lo=Infinity,hi=-Infinity;for(const v of values){if(v<lo)lo=v;if(v>hi)hi=v;}return {lo,hi};};
function perTriangle(positions,rest,ix,values,counts){
 const n=ix.length/3,pos=new Float32Array(9*n),back=new Float32Array(9*n),idx=new Uint32Array(3*n),val=new Float32Array(3*n);
 for(let t=0;t<n;t++)for(let j=0;j<3;j++){const v=ix[3*t+j],q=3*t+j;
  for(let a=0;a<3;a++){pos[3*q+a]=positions[3*v+a];back[3*q+a]=rest[3*v+a];}idx[q]=q;val[q]=values[t];}
 return {positions:encode(pos),rest_positions:encode(back),indices:encode(idx),temperature:encode(val),counts:{...counts,vertices:3*n}};
}
/**
 * The surface the result view loads for a nonlinear record at a load step: positions moved by scale × u,
 * coloured by a field. At the last step u, |u|, its components, the von Mises stress and the kind's field
 * come from the record; anything else from `live` (the server's surface answer of that field and step,
 * whose u is `liveU`, the displacement answer of that step); null when only the server could answer and
 * it does not hold the run.
 */
export function nonlinearSurface(record,field,{step=lastStep(record),live=null,liveU=null,scale=0}={}){
 const s=record.surface,q=quantityOf(record,field),fromRecord=inRecord(record,field,step);
 if(!fromRecord&&!live)return null;
 const atLast=step===lastStep(record);
 if(!atLast&&!liveU)return null;
 const rest=decode(s.positions,Float32Array),u=atLast?decode(s.displacement,Float32Array):decode(liveU.values,Float32Array),n=rest.length/3;
 const positions=new Float32Array(rest.length);for(let k=0;k<rest.length;k++)positions[k]=rest[k]+scale*u[k];
 let values;
 if(!fromRecord)values=decode(live.values,Float32Array);
 else if(field==='von_mises_stress'||(RECORD_OWN[record.result]||[]).includes(field))values=decode(s[field],Float32Array);
 else{values=new Float32Array(n);const c={displacement_x:0,displacement_y:1,displacement_z:2}[field];
  for(let i=0;i<n;i++)values[i]=c===undefined?Math.hypot(u[3*i],u[3*i+1],u[3*i+2]):u[3*i+c];}
 const {lo,hi}=range(values);
 const base={...s,temperature_min:{value:lo,unit:q.unit},temperature_max:{value:hi,unit:q.unit},field,step};
 for(const k of ['displacement','von_mises_stress',...(RECORD_OWN[record.result]||[])])delete base[k];
 for(const k of Object.keys(base))if(/_(min|max)$/.test(k)&&!k.startsWith('temperature_'))delete base[k];
 if(q.where==='triangles')return {...base,...perTriangle(positions,rest,decode(s.indices,Uint32Array),values,s.counts)};
 return {...base,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values)};
}
/** The cut answer of a field as the view's cut (per point; a per-tetrahedron field expanded per triangle). */
export function nonlinearCut(answer,record){
 const values=decode(answer.values,Float32Array),{lo,hi}=range(values),unit=quantityOf(record,answer.field).unit;
 const out={...answer,temperature_min:{value:lo,unit},temperature_max:{value:hi,unit}};
 if(answer.location!=='triangles')return {...out,temperature:answer.values};
 const p=decode(answer.positions,Float32Array),ix=decode(answer.indices,Uint32Array),n=ix.length/3;
 const pos=new Float32Array(9*n),idx=new Uint32Array(3*n),val=new Float32Array(3*n);
 for(let t=0;t<n;t++)for(let j=0;j<3;j++){const v=ix[3*t+j],q=3*t+j;for(let a=0;a<3;a++)pos[3*q+a]=p[3*v+a];idx[q]=q;val[q]=values[t];}
 return {...out,positions:encode(pos),indices:encode(idx),temperature:encode(val)};
}
const vec=(v,unit,n=4)=>`(${v.map(x=>sig(x,n)).join(', ')}) ${unit}`;
/** The values table of a nonlinear run (Structure's rows, then the kind's). */
export function nonlinearValueRows(values,document,result){
 const rows=[],labels=supportLabels(document),u=values.maximum_displacement;
 if(u)rows.push([W.largest_u,`${lengthText(u.value)} at ${vec(u.position_m,'m')}, in ${u.region}`]);
 for(const [region,v] of Object.entries(values.maximum_von_mises_stress_by_region||{}))rows.push([`${W.largest_vm}, ${region}`,`${sig(v.value,4)} Pa`]);
 for(const [key,f] of Object.entries(values.reaction_force_by_support||{}))rows.push([`${W.reaction}, ${labels[key]||key} (${key})`,vec(f.value,'N')]);
 if(result===CONTACT_RECORD||result===FRICTION_RECORD){
  for(const [pair,c] of Object.entries(values.contact||{})){
   if(c.friction_coefficient)rows.push([`${W.friction}, ${pair}`,String(sig(c.friction_coefficient.value,6))]);
   rows.push([`${W.contact_force}, ${pair}`,vec(c.contact_force.value,'N')]);
   rows.push([`${W.contact_area}, ${pair}`,`${sig(c.contact_area.value,4)} m²`]);
   rows.push([`${W.contact_pressure} (max), ${pair}`,`${sig(c.maximum_contact_pressure.value,4)} Pa`]);
   rows.push([`${W.active_nodes}, ${pair}`,`${c.active_nodes} of ${c.multiplier_nodes}`]);
   if(c.stick_nodes!==undefined){rows.push([`${W.stick_slip}, ${pair}`,`${c.stick_nodes} / ${c.slip_nodes}`]);
    rows.push([`${W.stick_area}, ${pair}`,`${sig(c.stick_area.value,4)} m²`]);
    rows.push([`${W.tangential_traction} (max), ${pair}`,`${sig(c.maximum_tangential_traction.value,4)} Pa`]);}
  }
  if(values.active_set_iterations!==undefined)rows.push([W.iterations,String(values.active_set_iterations)]);
 }
 if(result===PLASTIC_RECORD){
  if(values.maximum_equivalent_plastic_strain)rows.push([`${W.equivalent_plastic_strain} (max)`,String(sig(values.maximum_equivalent_plastic_strain.value,6))]);
  if(values.yielded_tetrahedra!==undefined)rows.push([W.yielded,String(values.yielded_tetrahedra)]);
 }
 if(result===HYPER_RECORD){
  rows.push([W.model,modelWords(values.model)]);
  if(values.maximum_stretch)rows.push([`${W.stretch} (max)`,String(sig(values.maximum_stretch.value,6))]);
  if(values.minimum_volume_ratio)rows.push([W.volume_ratio,`${sig(values.minimum_volume_ratio.value,6)} to ${sig(values.maximum_volume_ratio.value,6)}`]);
  if(values.strain_energy)rows.push([W.strain_energy,`${sig(values.strain_energy.value,6)} J`]);
 }
 if(result===FINITE_RECORD){
  const st=stoppedOf({values});
  rows.push([W.complete,st?stoppedText(st):'yes']);     // after Structure's rows: the run's notice reads its first row
  rows.push([W.element_order,`${values.element_order}${values.element_order===2?`, ${W.mean_dilatation} ${values.mean_dilatation?W.on:W.off}`:''}`]);
  if((values.curved_cavities||[]).length)rows.push([W.curved_cavities,values.curved_cavities.join(', ')]);
  if(values.maximum_equivalent_plastic_strain)rows.push([`${W.equivalent_plastic_strain} (max)`,
   `${sig(values.maximum_equivalent_plastic_strain.value,6)} (tetrahedron ${values.maximum_equivalent_plastic_strain_tetrahedron}, in ${values.maximum_equivalent_plastic_strain_region})`]);
  if(values.minimum_volume_ratio)rows.push([W.det_f,`${sig(values.minimum_volume_ratio.value,6)} to ${sig(values.maximum_volume_ratio.value,6)}`]);
  if(values.yielded_tetrahedra!==undefined)rows.push([W.yielded,String(values.yielded_tetrahedra)]);
  for(const [m,keys] of Object.entries(values.hardening_taken_as_zero||{}))rows.push([`${m}: ${W.hardening_zero}`,keys.join(', ')]);
  for(const w of values.warnings||[])rows.push([`${W.warning} ${w.code}`,w.acknowledged?`${w.message} (${W.accepted}: ${w.acknowledged})`:w.message]);
 }
 if(values.force_imbalance)rows.push([W.force_imbalance,vec(values.force_imbalance.value,'N',3)]);
 return rows;
}
/** The load step table of a stepped run: step, load factor, Newton updates and the step's own value. */
/** Whether a load-path contact run's rows carry the rigid surfaces' translation (a large-sliding run). */
const translated=values=>(values?.steps||[]).some(s=>Object.values(s.contact||{}).some(c=>c.translation!==undefined));
const nodeCounts=c=>c.stick_nodes!==undefined?`${c.stick_nodes} / ${c.slip_nodes}`:String(c.active_nodes);
export function stepRows(values,result){
 if(result===FRICTION_RECORD)return (values.steps||[]).map(s=>{const pairs=Object.entries(s.contact||{});
  const row=[String(s.step),String(sig(s.load_factor.value,6)),String(s.newton_iterations),pairs.map(([,c])=>nodeCounts(c)).join('; ')];
  // a large-sliding row: the force and the rigid translation of each pair (K7)
  if(translated(values))row.push(pairs.map(([p,c])=>`${p} ${vec(c.contact_force.value,'N')}`).join('; '),
   pairs.map(([p,c])=>`${p} ${vec(c.translation.value,'m')}`).join('; '));
  return row;});
 if(result===FINITE_RECORD)return (values.steps||[]).map(s=>[String(s.step),String(sig(s.load_factor.value,6)),String(s.newton_updates),
  String(sig(s.maximum_equivalent_plastic_strain.value,6)),String(sig(s.minimum_volume_ratio.value,6))]);
 return (values.steps||[]).map(s=>[String(s.step),String(sig(s.load_factor,6)),String(s.newton_updates),
  result===PLASTIC_RECORD?String(sig(s.maximum_equivalent_plastic_strain.value,6)):`${sig(s.strain_energy.value,6)} J`]);
}
const frictionless=values=>(values?.steps||[]).some(s=>Object.values(s.contact||{}).some(c=>c.stick_nodes===undefined));
export const stepHeader=(result,values)=>result===FRICTION_RECORD?[W.step,W.load_factor,W.newton_iterations,
  frictionless(values)?W.active_nodes:W.stick_slip,
  ...(translated(values)?[W.contact_force,W.rigid_translation]:[])]:
 result===FINITE_RECORD?[W.step,W.load_factor,W.newton,`${W.equivalent_plastic_strain} (max)`,`${W.det_f} (min)`]:
 [W.step,W.load_factor,W.newton,result===PLASTIC_RECORD?`${W.equivalent_plastic_strain} (max)`:W.strain_energy];
/** The probe's line for a nonlinear run. */
export function nonlinearProbeText(answer,unitShown){
 const u=answer.displacement.value,parts=[`u = ${vec(u,'m')} (|u| = ${sig(answer.displacement_magnitude.value,4)} m)`];
 if(answer.von_mises_stress)parts.push(`von Mises ${sig(answer.von_mises_stress.value,4)} Pa`);
 if(answer.equivalent_plastic_strain)parts.push(`${W.equivalent_plastic_strain} ${sig(answer.equivalent_plastic_strain.value,4)}`);
 if(answer.stretch)parts.push(`${W.stretch} ${sig(answer.stretch.value,6)}, J ${sig(answer.volume_ratio.value,6)}`);
 else if(answer.volume_ratio)parts.push(`det F ${sig(answer.volume_ratio.value,6)}`);
 if(answer.contact_pressure)parts.push(`${W.contact_pressure} ${sig(answer.contact_pressure.value,4)} Pa`);
 if(answer.tangential_traction)parts.push(`${W.tangential_traction} ${sig(answer.tangential_traction.value,4)} Pa, ${W.slip} ${sig(answer.slip.value,4)} m`);
 const step=answer.step?` (${W.step} ${answer.step} of ${answer.steps}, ${W.load_factor} ${sig(answer.load_factor,6)})`:'';
 return `${parts.join(', ')}${step} at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
}
/** Compare: a nonlinear pair of one kind (Structure's rows and the kind's largest value). */
export function nonlinearCompareRows(a,b){
 const rows=[],fmt=(x,u)=>x===undefined?'—':`${Number(Number(x).toPrecision(6))} ${u}`;
 const row=(label,x,y,u)=>rows.push([label,fmt(x,u),fmt(y,u),x===undefined||y===undefined?'—':fmt(y-x,u)]);
 row(W.largest_u,a.values.maximum_displacement?.value,b.values.maximum_displacement?.value,'m');
 const ra=a.values.maximum_von_mises_stress_by_region||{},rb=b.values.maximum_von_mises_stress_by_region||{};
 for(const k of [...new Set([...Object.keys(ra),...Object.keys(rb)])])row(`${W.largest_vm}, ${k}`,ra[k]?.value,rb[k]?.value,'Pa');
 const fa=a.values.reaction_force_by_support||{},fb=b.values.reaction_force_by_support||{};
 for(const k of [...new Set([...Object.keys(fa),...Object.keys(fb)])])['x','y','z'].forEach((c,j)=>row(`${W.reaction} ${c}, ${k}`,fa[k]?.value?.[j],fb[k]?.value?.[j],'N'));
 if(a.result===PLASTIC_RECORD||a.result===FINITE_RECORD)row(`${W.equivalent_plastic_strain} (max)`,a.values.maximum_equivalent_plastic_strain?.value,b.values.maximum_equivalent_plastic_strain?.value,'');
 if(a.result===FINITE_RECORD){row(`${W.det_f} (min)`,a.values.minimum_volume_ratio?.value,b.values.minimum_volume_ratio?.value,'');
  row(`${W.det_f} (max)`,a.values.maximum_volume_ratio?.value,b.values.maximum_volume_ratio?.value,'');}
 if(a.result===HYPER_RECORD){row(`${W.stretch} (max)`,a.values.maximum_stretch?.value,b.values.maximum_stretch?.value,'');row(W.strain_energy,a.values.strain_energy?.value,b.values.strain_energy?.value,'J');}
 if(a.result===CONTACT_RECORD||a.result===FRICTION_RECORD){const pa=a.values.contact||{},pb=b.values.contact||{};
  for(const k of [...new Set([...Object.keys(pa),...Object.keys(pb)])])row(`${W.contact_pressure} (max), ${k}`,pa[k]?.maximum_contact_pressure?.value,pb[k]?.maximum_contact_pressure?.value,'Pa');}
 return rows;
}
/** The run row's words of a nonlinear record. */
export const runWords=r=>r?.result===FRICTION_RECORD?W.run_friction:r?.result===CONTACT_RECORD?W.run_contact:r?.result===PLASTIC_RECORD?W.run_plasticity:
 r?.result===FINITE_RECORD?W.run_finite:W.run_hyper;

// ---- a stopped path ---------------------------------------------------------------------------------

/** The stop of a record ({at, target, reason}) or null: values.stopped of a path that stopped (values.complete false). */
export function stoppedOf(r){
 const s=r?.values?.stopped;
 if(!isObject(s)||r?.values?.complete!==false)return null;
 return {at:Number(s.at_load_factor?.value??s.at_load_factor),target:Number(s.target?.value??s.target),reason:String(s.reason??'')};
}
/** "Stopped at load factor 0.831702 of 1". */
export const stoppedText=st=>W.stopped_at.replace('{at}',String(sig(st.at,6))).replace('{target}',String(sig(st.target,6)));
/** Compare's refusal of a stopped run (n is 1-based), or null when both runs are complete. */
export function compareStopped(a,b,na,nb){
 for(const [r,n] of [[a,na],[b,nb]]){const st=stoppedOf(r);if(st)return W.compare_stopped.replace('{n}',String(n)).replace('{at}',String(sig(st.at,6)));}
 return null;
}

// ---- the load-path curve ----------------------------------------------------------------------------

const LENGTH_M={m:1,mm:1e-3,um:1e-6,'µm':1e-6,nm:1e-9};
/** A length as written in a document ("20 mm", or a number in metres) in metres, or NaN. */
export function metres(raw){
 if(typeof raw==='number')return raw;
 const m=QNUM.exec(String(raw??''));if(!m)return NaN;
 const unit=(m[2]??'m').trim(),f=LENGTH_M[unit];return f===undefined?NaN:Number(m[1])*f;
}
const prescribedOf=doc=>{const e=entryOf(doc);return isObject(e?.prescribed_displacement)?e.prescribed_displacement:{};};
/** The first prescribed name with a nonzero component, and that component ({name, axis, value m}), or null: a name
 * prescribed to zero everywhere acts as a support and is skipped. */
export function drivingName(doc){
 for(const [name,comps] of Object.entries(prescribedOf(doc)))
  for(const a of ['x','y','z'])if(comps?.[a]!==undefined&&metres(comps[a])!==0&&Number.isFinite(metres(comps[a])))return {name,axis:a,value:metres(comps[a])};
 return null;
}
const AXES=['x','y','z'];
/**
 * The curve's columns of a stepped record: [{key, label, unit, values (one per converged factor)}]. Large-strain
 * plasticity: the kind's own table (values.table). Plasticity and frictional contact: the load factor, the
 * reaction of each name and component per factor (values.steps), and each prescribed name's value × factor (on a
 * prescribed face the mean node displacement, exactly). Large deformation: the load factor and the strain energy.
 */
export function curveColumns(r){
 const v=r?.values||{},steps=stepsOf(r),factors=steps.map(stepFactor);
 const cols=[{key:'load_factor',label:W.load_factor,unit:'1',values:factors}];
 if(r?.result===FINITE_RECORD&&v.table){
  v.table.header.forEach((h,j)=>{if(j===0)return;const m=/^(.*) \((m|N)\)$/.exec(h);
   cols.push({key:m?m[1]:h,label:m?m[1]:h,unit:m?m[2]:'',values:v.table.rows.map(row=>row[j])});});
  return cols;
 }
 if(r?.result===HYPER_RECORD){cols.push({key:'strain_energy',label:W.strain_energy,unit:'J',values:steps.map(s=>s.strain_energy.value)});return cols;}
 for(const [name,comps] of Object.entries(prescribedOf(r?.document)))for(const a of AXES)if(comps?.[a]!==undefined)
  cols.push({key:`${name}.prescribed_displacement_${a}`,label:`${name}.prescribed_displacement_${a}`,unit:'m',values:factors.map(f=>metres(comps[a])*f)});
 const names=steps.length?Object.keys(steps[0].reaction_force_by_support||{}):[];
 for(const name of names)AXES.forEach((a,k)=>cols.push({key:`${name}.reaction_force_${a}`,label:`${name}.reaction_force_${a}`,unit:'N',
  values:steps.map(s=>s.reaction_force_by_support?.[name]?.value?.[k])}));
 return cols;
}
/** The default axes {x, y} (column keys) of a record's curve: the driving prescribed name's displacement and
 * reaction in its component; with none, the load factor and the support reaction of largest magnitude at the last
 * factor; a large-deformation run, the strain energy. */
export function defaultCurve(r){
 const cols=curveColumns(r),has=k=>cols.some(c=>c.key===k);
 if(r?.result===HYPER_RECORD)return {x:'load_factor',y:'strain_energy'};
 const d=drivingName(r?.document);
 if(d){const x=r?.result===FINITE_RECORD?`${d.name}.mean_node_displacement_${d.axis}`:`${d.name}.prescribed_displacement_${d.axis}`,
  y=`${d.name}.reaction_force_${d.axis}`;if(has(x)&&has(y))return {x,y};}
 let best=null;
 for(const c of cols)if(c.unit==='N'){const last=Math.abs(Number(c.values.at(-1)));if(Number.isFinite(last)&&(best===null||last>best.m))best={key:c.key,m:last};}
 return {x:'load_factor',y:best?best.key:cols[0].key};
}
/** The curve's points [[x, y], ...] (one per converged factor) for column keys x and y. */
export function curvePoints(r,x,y){
 const cols=curveColumns(r),cx=cols.find(c=>c.key===x),cy=cols.find(c=>c.key===y);
 if(!cx||!cy)return [];
 return cx.values.map((v,i)=>[Number(v),Number(cy.values[i])]);
}
/**
 * The curve as SVG (lineGraph, a dot per converged factor, the marker at the shown step's x). Each dot carries
 * data-m3-curve-step (its 1-based step), so a click on it shows that step; a stopped path's last dot is titled
 * "last converged". '' when the axes name no column.
 */
export function curveSvg(r,{x,y,step=lastStep(r),width=360,height=200}={}){
 const cols=curveColumns(r),cx=cols.find(c=>c.key===x),cy=cols.find(c=>c.key===y),pts=curvePoints(r,x,y);
 if(!cx||!cy||!pts.length)return '';
 const marker=pts[Math.min(Math.max(step,1),pts.length)-1][0];
 let svg=lineGraph({[cy.label]:pts},{title:`${W.curve}: ${cy.label}`,yUnit:cy.unit||'1',times:null,
  x:{name:cx.label,unit:cx.unit||'1'},marker,dots:true,width,height});
 let k=0;
 svg=svg.replace(/<circle class="m3-graph-dot/g,()=>{k+=1;return `<circle data-m3-curve-step="${k}"${k===step?' aria-current="true"':''} class="m3-graph-dot`;});
 if(stoppedOf(r))svg=svg.replace(new RegExp(`(<circle data-m3-curve-step="${pts.length}"[^>]*><title>)`),`$1${W.last_converged}: `);
 return svg;
}
/** The statuses of a 3D run the page knows, and what it does with each (heat3d_runs.RUN_STATUSES, the same keys):
 * poll (keep polling), record (read the run's record), stopped (the record is a stopped path's), failure (keep the
 * inputs and the words as the failure), ask (3D flow: a long solve waits; ask once, the mesh is kept), words (the
 * steps line). */
export const RUN_STATUSES=Object.freeze({
 running:Object.freeze({poll:true,record:false,stopped:false,failure:false,ask:false,words:'Solving'}),
 done:Object.freeze({poll:false,record:true,stopped:false,failure:false,ask:false,words:'Done'}),
 stopped:Object.freeze({poll:false,record:true,stopped:true,failure:false,ask:false,words:'Stopped'}),
 error:Object.freeze({poll:false,record:false,stopped:false,failure:true,ask:false,words:'Failed'}),
 cancelled:Object.freeze({poll:false,record:false,stopped:false,failure:false,ask:false,words:'Cancelled'}),
 confirm:Object.freeze({poll:false,record:false,stopped:false,failure:false,ask:true,words:'Waiting'})});
/** A status's row; a status the page does not know is an error (the ST test drives every status through it). */
export function runStatus(status){
 const row=RUN_STATUSES[status];if(!row)throw new Error(`unknown run status ${status}`);return row;
}
