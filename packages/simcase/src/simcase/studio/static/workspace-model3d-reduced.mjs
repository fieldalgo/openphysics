// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's reduced models (thermal.state_space3d and mechanics.state_space3d), solved by the run route in a spawn
// child that Cancel ends (simcase.studio.state_space3d_runs). One study for both kinds; the form follows the physics.
// Pure functions of the document (each edit a new document, one Undo step):
//   - Add writes the one physics entry with no inputs and no outputs; the tree says what is still missing.
//   - An input, an output or an interface is a row with a name. Its form gives the type, the boundary or region, the
//     direction or the point; the same form changes a row, and its name in place.
//   - Heat: initial temperature, fixed temperatures, constant convection, the time range, the tolerance. Parts: supports,
//     the frequency the model must serve, damping, element order, and the reason that acknowledges a warning.
// The results, in the order of the page: a verdict line with every warning in full; the downloads beside them; the table
// of estimated errors, outputs by inputs, where a cell above 1 % carries a sign as well as a colour; the curve of the
// chosen pair, which ends where the range of the model ends; the field of the chosen input in the view.
// The words of this module are in STRINGS (English and Korean, the same keys).

export const HEAT_MODEL='thermal.state_space3d';
export const PART_MODEL='mechanics.state_space3d';
export const REDUCED_RECORD='state-space3d-run-v1';
export const ERROR_NOTICE=0.01;
export const ACCEPTED_CODES=Object.freeze(['W-P1-LOCKING','W-FREQUENCY-ROUNDING','W-MODEL-ERROR','W-NO-EFFECT']);
const HEAT_KEY='heat',PART_KEY='part';

export const STRINGS=Object.freeze({
 en:Object.freeze({
  heat_kind:'Reduced model (heat)',part_kind:'Reduced model (vibrating part)',add_heat:'Add Reduced model (heat)',add_part:'Add Reduced model (vibrating part)',
  remove:'Remove Reduced model',removed:'Reduced model settings removed; Undo restores them.',
  what_heat:'A small model with named inputs and outputs instead of a temperature field, for control and system tools. Constant properties and linear conditions only.',
  what_part:'A small model of the vibrations of the part with named forces and motions, for control and system tools. Small motions only.',
  missing:'still missing: {list}',an_input:'an input',an_output:'an output',an_anchor:'a fixed temperature or a convection or an ambient temperature input',start_at:'Start value: {v}',a_hold:'a support or an interface',
  inputs:'Input',outputs:'Output',interfaces:'Rigid interface',supports:'Support',fixed_temperature:'Fixed temperature',convection:'Convection (constant)',
  heat_rate:'Heat rate (W)',heat_flux:'Heat flux (W/m²)',heat_source:'Heat source (W/m³)',ambient_temperature:'Ambient temperature (K)',
  temperature:'Temperature at a point (K)',mean_temperature:'Mean temperature (K)',traction:'Traction (Pa)',body_force:'Body force (N/m³)',displacement:'Displacement at a point (m)',
  name:'Name',type:'Type',boundary:'Boundary',region:'Region',whole:'whole body',point:'Point x, y, z',direction:'Direction x, y, z',coefficient:'Heat transfer coefficient',start:'Start value in the exported model',
  reference:'Reference point x, y, z (empty: centre of the face)',use_face:'Use picked face',use_point:'Use probed point',pick_first:'Pick a face in the view first.',add:'Add',save:'Save changes',delete:'Delete',
  interface_note:'The face moves as one rigid body, which stiffens the part. It gives six inputs (forces, moments) and six outputs (displacements, rotations).',
  start_note:'The importing tool uses this temperature until it sets one.',
  settings:'Range and accuracy',material:'Material',initial_temperature:'Initial temperature',time_from:'Shortest time after a change that matters',time_to:'Longest time',tolerance:'Allowed estimated error',
  frequency_limit:'Highest frequency you need',damping_ratio:'Damping ratio of every mode (empty: none)',alpha:'Mass-proportional damping (empty: none)',beta:'Stiffness-proportional damping (empty: none)',
  element_order:'Element order (2, or 1: far too stiff in bending)',accept:'Reason that accepts {code} (empty: not accepted)',
  study:'Reduced model',study_row:'Study 1 · Reduced model',study_note:'one reduction; histories are run on the model afterwards',
  run_heat:'Reduced model (heat)',run_part:'Reduced model (vibrating part)',states:'{n} states',serves_time:'valid from {a} to {b} after a change',serves_frequency:'valid up to {f}',
  largest:'largest estimated error {e}',no_warning:'no warnings',one_warning:'1 warning',warnings:'{n} warnings',warning:'Warning',inside:'Each warning is also inside the three files.',
  downloads:'Download the model',npz:'NumPy (.npz)',mat:'MATLAB (.mat)',fmu:'FMU 3.0, C sources (.fmu)',recompute:'Recompute this run to download the model.',
  errors:'Estimated error of each output (row) for each input (column)',errors_note:'Choose a cell to see its curve. ▲ marks more than 1 %.',above:'above 1 %',
  curve_step:'{o} after a unit step of {i}',curve_size:'{o} per unit of {i}: size',curve_phase:'{o} per unit of {i}: phase',natural:'natural frequencies',
  range_note:'The curve ends where the range of the model ends.',trial_damping:'No damping: the errors were estimated with a trial damping ratio of 2 %.',curve_zero:'The answer is 0 in the whole range.',curve_missing:'This run keeps no curves; recompute it to see them.',
  shown_input:'Input shown in the view',shown_output:'Output of the curve',view_steady:'Steady answer to 1 {u} of {i}. Check that it acts where you meant.',
  view_mode:'This part can move freely, so a steady force has no steady answer. The view shows its lowest elastic mode, scaled to 1.',
  temperature_change:'Temperature change per unit input',displacement_magnitude:'Displacement per unit input',mode_shape_magnitude:'Lowest elastic mode',
  natural_list:'Natural frequencies in the range',mode_count:'Modes kept',served:'Frequency served',done:'done',error:'Estimated error',
  estimate:'about {a} to {b} s for {n} {u} (estimate from runs measured on one machine)',nodes:'nodes',components:'displacement components',run:'Run {n}',done_text:'Run {n} done: {words}.',
  sequence:'Reduced model: Run meshes the component and makes one small model of it.',above_cell:'{o} for {i}: {e}, above 1 %',cell:'{o} for {i}: {e}',
  code_locking:'Linear tetrahedra are too stiff for this part',code_rounding:'Rounding moves the natural frequencies',code_error:'The estimated error is above 1 %',code_effect:'An input or output has no effect',
  e_number_unit:'{what}: enter a number and a unit.',e_number:'{what}: enter a number without a unit.',e_finite:'{what}: the number is not finite.',e_positive:'{what} must be positive.',e_negative:'{what} must not be negative.',
  e_three:'{what}: give three values, separated by commas.',e_direction:'The direction must not be zero.',e_boundary:'Enter the boundary name.',e_name:'Give it a name.',e_point:'A name has no point: it separates an interface from its component.',
  e_time:'time is the clock of the exported model; choose another name.',e_used:'{name} is already used; inputs, outputs and interfaces need different names.',e_type:'Choose the type.',e_both:'Give a boundary or a region, not both.',e_none:'Give a boundary or a region.',
  e_if_support:'{b} has a support; an interface moves with the forces on it.',e_support_if:'{b} is a rigid interface; it cannot have a support.',e_support_kind:'A support is Fixed or Roller.',e_below_one:'{what} is above 0 and below 1 (0.01 is 1 %).',
  e_order:'The element order is 1 or 2.',e_damping:'Give the damping ratio or the proportional coefficients, not both; empty one first.',e_poisson:'The Poisson ratio is above −1 and below 0.5.',
  youngs_modulus:'Young\u2019s modulus',poisson_ratio:'Poisson ratio',mass_density:'Mass density',thermal_conductivity:'Thermal conductivity',volumetric_heat_capacity:'Heat capacity per volume',ambient:'Ambient temperature',value:'Temperature',
  kind:'Kind',fixed:'Fixed',roller:'Roller',new_input:'New input',new_output:'New output',new_interface:'New rigid interface',new_support:'New support',new_fixed:'New fixed temperature',new_convection:'New convection',
  picked:'Filled from the picked face {n}: {name}.',probed:'Filled from the probed point.',no_probe:'Probe a point of a run first.',no_single:'No single name selects face {n} alone.',deleted:'{name} deleted; Undo restores it.',error_pair:'Estimated error: {o} for {i}',removed_other:'{name} settings removed; Undo restores them.',constant_source:'Constant heat source',constant_flux:'Constant heat flux',constant_note:'Studio shows this constant part of the document; change it in the document file.',
  accepted:'Accepted warnings',choose_region:'none',add_help:'Give a boundary or a region. Pick a face in the view to fill in the boundary.',size_check:'The size and touching faces are checked on the mesh.',estimate_later:'Mesh the component to see how long the run takes.',served_units:'lengths with a unit, such as 10 mm'}),
 ko:Object.freeze({
  heat_kind:'축소 모델 (열)',part_kind:'축소 모델 (진동하는 부품)',add_heat:'축소 모델 추가 (열)',add_part:'축소 모델 추가 (진동하는 부품)',
  remove:'축소 모델 제거',removed:'축소 모델 설정을 지웠습니다. 실행 취소로 되돌릴 수 있습니다.',
  what_heat:'온도장 대신 입력과 출력에 이름이 있는 작은 모델을 만듭니다. 제어와 시스템 도구에서 씁니다. 물성이 일정하고 조건이 선형이어야 합니다.',
  what_part:'힘과 변위에 이름이 있는 부품 진동의 작은 모델을 만듭니다. 제어와 시스템 도구에서 씁니다. 작은 변위만 다룹니다.',
  missing:'아직 없음: {list}',an_input:'입력',an_output:'출력',an_anchor:'고정 온도나 대류나 주위 온도 입력',start_at:'시작값: {v}',a_hold:'지지 또는 인터페이스',
  inputs:'입력',outputs:'출력',interfaces:'강체 인터페이스',supports:'지지',fixed_temperature:'고정 온도',convection:'대류 (일정)',
  heat_rate:'열률 (W)',heat_flux:'열유속 (W/m²)',heat_source:'열원 (W/m³)',ambient_temperature:'주위 온도 (K)',
  temperature:'한 점의 온도 (K)',mean_temperature:'평균 온도 (K)',traction:'표면 힘 (Pa)',body_force:'체적력 (N/m³)',displacement:'한 점의 변위 (m)',
  name:'이름',type:'종류',boundary:'경계',region:'영역',whole:'물체 전체',point:'점 x, y, z',direction:'방향 x, y, z',coefficient:'열전달 계수',start:'내보낸 모델의 시작값',
  reference:'기준점 x, y, z (비우면 면의 중심)',use_face:'고른 면 쓰기',use_point:'탐침한 점 쓰기',pick_first:'먼저 보기에서 면을 고르십시오.',add:'추가',save:'변경 저장',delete:'삭제',
  interface_note:'면이 하나의 강체로 움직이므로 부품이 더 뻣뻣해집니다. 입력 6개(힘, 모멘트)와 출력 6개(변위, 회전)가 생깁니다.',
  start_note:'가져온 도구가 값을 주기 전까지 이 온도를 씁니다.',
  settings:'범위와 정확도',material:'재료',initial_temperature:'초기 온도',time_from:'변화 뒤 중요한 가장 짧은 시간',time_to:'가장 긴 시간',tolerance:'허용하는 추정 오차',
  frequency_limit:'필요한 가장 높은 진동수',damping_ratio:'모든 모드의 감쇠비 (비우면 없음)',alpha:'질량 비례 감쇠 (비우면 없음)',beta:'강성 비례 감쇠 (비우면 없음)',
  element_order:'요소 차수 (2, 또는 1: 굽힘에서 지나치게 뻣뻣함)',accept:'{code}을 인정하는 이유 (비우면 인정하지 않음)',
  study:'축소 모델',study_row:'해석 1 · 축소 모델',study_note:'한 번 축소합니다. 이력은 만든 모델로 계산합니다',
  run_heat:'축소 모델 (열)',run_part:'축소 모델 (진동하는 부품)',states:'상태 {n}개',serves_time:'변화 뒤 {a}부터 {b}까지 유효',serves_frequency:'{f}까지 유효',
  largest:'가장 큰 추정 오차 {e}',no_warning:'경고 없음',one_warning:'경고 1개',warnings:'경고 {n}개',warning:'경고',inside:'모든 경고는 세 파일 안에도 들어 있습니다.',
  downloads:'모델 내려받기',npz:'NumPy 파일 (.npz)',mat:'MATLAB 파일 (.mat)',fmu:'FMU 3.0, C 소스 (.fmu)',recompute:'모델을 내려받으려면 이 실행을 다시 계산하십시오.',
  errors:'입력(열)에 대한 출력(행)의 추정 오차',errors_note:'칸을 고르면 곡선을 보여 줍니다. ▲는 1 % 초과입니다.',above:'1 % 초과',
  curve_step:'{i}의 단위 계단 뒤 {o}',curve_size:'{i} 한 단위에 대한 {o}: 크기',curve_phase:'{i} 한 단위에 대한 {o}: 위상',natural:'고유 진동수',
  range_note:'곡선은 모델의 범위가 끝나는 곳에서 끝납니다.',trial_damping:'감쇠가 없어 시험용 감쇠비 2 %로 오차를 추정했습니다.',curve_zero:'범위 전체에서 응답이 0입니다.',curve_missing:'이 실행에는 곡선이 남아 있지 않습니다. 보려면 다시 계산하십시오.',
  shown_input:'보기에 나타낼 입력',shown_output:'곡선의 출력',view_steady:'{i} 1 {u}에 대한 정상 응답입니다. 의도한 곳에 작용하는지 확인하십시오.',
  view_mode:'이 부품은 자유롭게 움직이므로 일정한 힘에 정상 응답이 없습니다. 보기는 1로 맞춘 가장 낮은 탄성 모드입니다.',
  temperature_change:'입력 한 단위당 온도 변화',displacement_magnitude:'입력 한 단위당 변위',mode_shape_magnitude:'가장 낮은 탄성 모드',
  natural_list:'범위 안의 고유 진동수',mode_count:'남긴 모드 수',served:'쓸 수 있는 진동수',done:'완료',error:'추정 오차',
  estimate:'{n} {u}에 약 {a}–{b} s (한 컴퓨터에서 잰 실행으로 추정)',nodes:'절점',components:'변위 성분',run:'해석 {n}',done_text:'해석 {n} 완료: {words}.',
  sequence:'축소 모델: 실행하면 구성 요소의 메시를 만들고 작은 모델 하나를 만듭니다.',above_cell:'{i}에 대한 {o}: {e}, 1 % 초과',cell:'{i}에 대한 {o}: {e}',
  code_locking:'1차 사면체가 이 부품에는 지나치게 뻣뻣합니다',code_rounding:'반올림이 고유 진동수를 바꿉니다',code_error:'추정 오차가 1 %를 넘습니다',code_effect:'효과가 없는 입력이나 출력이 있습니다',
  e_number_unit:'{what}: 숫자와 단위를 넣으십시오.',e_number:'{what}: 단위 없이 숫자만 넣으십시오.',e_finite:'{what}: 유한한 수가 아닙니다.',e_positive:'{what}: 양수여야 합니다.',e_negative:'{what}: 음수일 수 없습니다.',
  e_three:'{what}: 값 세 개를 쉼표로 나누어 넣으십시오.',e_direction:'방향은 0일 수 없습니다.',e_boundary:'경계 이름을 넣으십시오.',e_name:'이름을 넣으십시오.',e_point:'이름에는 점을 쓸 수 없습니다. 점은 인터페이스와 그 성분을 나눕니다.',
  e_time:'time은 내보낸 모델의 시계입니다. 다른 이름을 고르십시오.',e_used:'{name}: 이미 쓴 이름입니다. 입력, 출력, 인터페이스의 이름은 서로 달라야 합니다.',e_type:'종류를 고르십시오.',e_both:'경계와 영역 가운데 하나만 넣으십시오.',e_none:'경계나 영역을 넣으십시오.',
  e_if_support:'{b}: 지지가 있습니다. 인터페이스는 받는 힘에 따라 움직입니다.',e_support_if:'{b}: 강체 인터페이스이므로 지지를 둘 수 없습니다.',e_support_kind:'지지는 고정이나 롤러입니다.',e_below_one:'{what}: 0보다 크고 1보다 작아야 합니다(0.01이 1 %).',
  e_order:'요소 차수는 1이나 2입니다.',e_damping:'감쇠비와 비례 계수 가운데 하나만 쓰십시오. 먼저 한쪽을 비우십시오.',e_poisson:'푸아송 비는 −1보다 크고 0.5보다 작습니다.',
  youngs_modulus:'영률',poisson_ratio:'푸아송 비',mass_density:'질량 밀도',thermal_conductivity:'열전도율',volumetric_heat_capacity:'부피당 열용량',ambient:'주위 온도',value:'온도',
  kind:'종류',fixed:'고정',roller:'롤러',new_input:'새 입력',new_output:'새 출력',new_interface:'새 강체 인터페이스',new_support:'새 지지',new_fixed:'새 고정 온도',new_convection:'새 대류',
  picked:'고른 면 {n}에서 채움: {name}.',probed:'탐침한 점에서 채움.',no_probe:'먼저 실행 결과의 한 점을 탐침하십시오.',no_single:'면 {n}만 고르는 이름이 없습니다.',deleted:'{name}: 삭제했습니다. 실행 취소로 되돌릴 수 있습니다.',error_pair:'추정 오차: {i}에 대한 {o}',removed_other:'{name} 설정을 지웠습니다. 실행 취소로 되돌릴 수 있습니다.',constant_source:'일정한 열원',constant_flux:'일정한 열유속',constant_note:'문서에 있는 일정한 조건을 보여 줍니다. 바꾸려면 문서 파일에서 고치십시오.',
  accepted:'인정한 경고',choose_region:'없음',add_help:'경계나 영역을 넣으십시오. 보기에서 면을 고르면 경계를 채울 수 있습니다.',size_check:'크기와 서로 닿는 면은 메시에서 확인합니다.',estimate_later:'실행 시간을 보려면 구성 요소의 메시를 만드십시오.',served_units:'10 mm처럼 단위를 붙인 길이'})});
const W=STRINGS.en;
const fill=(text,values)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(values[k]));

// The page's language switch translates finished text (workspace-cad-language.mjs): a text of this module, one of its
// {placeholder} patterns, or a row that joins such parts with " · ". What a person typed stays as typed.
const JOINT=' · ',EXACT=new Map(),PATTERNS=[];
for(const [k,en] of Object.entries(STRINGS.en)){
 if(!/\{\w+\}/.test(en)){if(!EXACT.has(en))EXACT.set(en,STRINGS.ko[k]);continue;}
 const keys=[],source=en.split(/\{(\w+)\}/).map((part,i)=>i%2?(keys.push(part),'(.+?)'):part.replace(/[.*+?^${}()|[\]\\]/g,'\\$&')).join('');
 PATTERNS.push([new RegExp(`^${source}$`),keys,STRINGS.ko[k],en.replace(/\{\w+\}/g,'').length]);
}
PATTERNS.sort((a,b)=>b[3]-a[3]);          // the most words first: "Run {n}" also fits "Run {n} done: ..."
// a row is this module's when its first part, or the part after "Run n", is one of these
const HEADS=new Set(['run_heat','run_part','inputs','outputs','interfaces','supports','fixed_temperature','convection','heat_rate','heat_flux','heat_source','ambient_temperature','temperature','mean_temperature','traction','body_force','displacement','study'].map(k=>STRINGS.en[k]));
const NAMED=new Set(['name','o','i','b','n']);          // placeholders that hold a person's own names
function partKorean(text,deep=true){
 if(EXACT.has(text))return EXACT.get(text);
 for(const [pattern,keys,ko] of PATTERNS){
  const m=pattern.exec(text);if(!m)continue;
  const found=Object.fromEntries(keys.map((k,j)=>[k,NAMED.has(k)||!deep?m[j+1]:m[j+1].split(', ').map(x=>EXACT.get(x)??x).join(', ')]));
  if(found.words)found.words=joinedKorean(found.words);
  return fill(ko,found);
 }
 return null;
}
const joinedKorean=text=>text.split(JOINT).map(x=>partKorean(x)??x).join(JOINT);
/** The Korean of a text this module wrote, or null. */
export function reducedKorean(text){
 if(EXACT.has(text))return EXACT.get(text);
 const parts=text.split(JOINT);
 if(parts.length===1||/^Run \d+ done: /.test(text))return partKorean(text);
 const run=/^Run \d+$/.test(parts[0]),head=parts[run?1:0];
 return HEADS.has(head)||/^\d+ states$/.test(head)?joinedKorean(text):partKorean(text);
}

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=v=>JSON.parse(JSON.stringify(v));
const fail=message=>{throw new Error(message);};
const sig=(v,n=4)=>Number(Number(v).toPrecision(n));
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const keyOf=doc=>Object.keys(isObject(doc?.physics)?doc.physics:{}).find(k=>[HEAT_MODEL,PART_MODEL].includes(doc.physics[k]?.type));
/** The document's reduced model entry, or null. */
export const reducedOf=doc=>{const k=keyOf(doc);return k===undefined||Object.keys(doc.physics).length!==1?null:doc.physics[k];};
export const isReducedRecord=r=>isObject(r)&&r.result===REDUCED_RECORD;
export const isHeatModel=x=>(x?.type??reducedOf(x)?.type)===HEAT_MODEL;

// ---- the document -------------------------------------------------------------------------------

export const INPUT_TYPES=Object.freeze({[HEAT_MODEL]:['heat_rate','heat_flux','heat_source','ambient_temperature'],[PART_MODEL]:['traction','body_force']});
export const OUTPUT_TYPES=Object.freeze({[HEAT_MODEL]:['temperature','mean_temperature'],[PART_MODEL]:['displacement']});
/** The fields each type's form shows. place: a boundary or a region. */
export const FIELDS_OF=Object.freeze({heat_rate:['place'],heat_flux:['boundary'],heat_source:['region?'],ambient_temperature:['boundary','coefficient','start'],
 temperature:['point'],mean_temperature:['place'],traction:['boundary','direction'],body_force:['region?','direction'],displacement:['point','direction']});

/** The document with a reduced model as its one physics entry: {doc, notice}. */
export function addReduced(doc,kind){
 if(reducedOf(doc)?.type===kind)return {doc,notice:null};
 const out=copy(doc),had=Object.values(isObject(doc.physics)?doc.physics:{})[0];
 out.physics=kind===HEAT_MODEL?{[HEAT_KEY]:{type:kind,initial_temperature:'300 K',inputs:{},outputs:{},time_range:['1 s','1000 s']}}:
  {[PART_KEY]:{type:kind,supports:{},interfaces:{},inputs:{},outputs:{},frequency_limit:'1 kHz'}};
 out.study={type:'single'};
 if(isObject(out.results))for(const k of ['save_fields','plots'])if(out.results[k])out.results[k]=false;     // a model, no field
 return {doc:out,notice:had?fill(W.removed_other,{name:had.type}):null};
}
export function removeReduced(doc){
 if(!reducedOf(doc))return {doc,notice:null};
 const out=copy(doc);delete out.physics;return {doc:out,notice:W.removed};
}
function withEntry(doc){
 if(!reducedOf(doc))fail('Add a reduced model first.');
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}
const NUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
function quantity(raw,key,{unit=true,positive=false,nonnegative=false}={}){
 const what=W[key],m=NUM.exec(String(raw??''));if(!m||(unit?m[2]===undefined:m[2]!==undefined))fail(fill(unit?W.e_number_unit:W.e_number,{what}));
 const v=Number(m[1]);if(!Number.isFinite(v))fail(fill(W.e_finite,{what}));
 if(positive&&!(v>0))fail(fill(W.e_positive,{what}));if(nonnegative&&!(v>=0))fail(fill(W.e_negative,{what}));
 return unit?`${m[1]} ${m[2].trim()}`:v;
}
const three=(raw,key,options)=>{const parts=Array.isArray(raw)?raw:String(raw??'').split(',');
 if(parts.length!==3)fail(fill(W.e_three,{what:W[key]}));return parts.map(p=>quantity(p,key,options));};
const place=(raw,key)=>three(raw,key);
function direction(raw){const v=three(raw,'direction',{unit:false});if(!v.some(x=>x!==0))fail(W.e_direction);return v;}
const boundaryName=raw=>{const k=String(raw??'').trim();if(!k)fail(W.e_boundary);return k;};

const GROUPS=['interfaces','inputs','outputs'];
/** A name of an input, output or interface: checked as the document reader checks it, before the document changes. */
export function checkName(e,raw,{group=null,old=null}={}){
 const name=String(raw??'').trim();
 if(!name)fail(W.e_name);
 if(name.includes('.'))fail(W.e_point);
 if(name==='time')fail(W.e_time);
 for(const g of GROUPS)if(isObject(e[g])&&Object.hasOwn(e[g],name)&&!(g===group&&name===old))fail(fill(W.e_used,{name}));
 return name;
}
/** Set entry `name` in group `key`; `old` (its earlier name) is replaced in place, so the order of the model stays. */
function setNamed(e,key,name,value,old){
 const had=isObject(e[key])?e[key]:{};
 if(old===null||old===undefined||!Object.hasOwn(had,old)){e[key]={...had,[name]:value};return;}
 e[key]=Object.fromEntries(Object.entries(had).map(([k,v])=>k===old?[name,value]:[k,v]));
}
/**
 * A form's edit: {doc, selection}. kind: in / out {name, type, and the type's fields}, if {name, boundary, reference},
 * support {name, kind}, fixed {name, value}, conv {name, coefficient, value}; old: the name of the row being changed.
 * A place is a boundary when `boundary` is filled, else the region.
 */
export function reducedForm(doc,kind,f,old=null){
 const {out,e}=withEntry(doc);
 if(kind==='in'||kind==='out'){
  const key=kind==='in'?'inputs':'outputs',types=(kind==='in'?INPUT_TYPES:OUTPUT_TYPES)[e.type];if(!types.includes(f.type))fail(W.e_type);
  const name=checkName(e,f.name,{group:key,old}),v={type:f.type};
  for(const field of FIELDS_OF[f.type]){
   if(field==='boundary')v.boundary=boundaryName(f.boundary);
   else if(field==='place'){const b=String(f.boundary??'').trim(),r=String(f.region??'').trim();
    if(b&&r)fail(W.e_both);if(!b&&!r)fail(W.e_none);if(b)v.boundary=b;else v.region=r;}
   else if(field==='region?'){const r=String(f.region??'').trim();if(r)v.region=r;}
   else if(field==='point')v.position=place(f.point,'point');
   else if(field==='direction')v.direction=direction(f.direction);
   else if(field==='coefficient')v.heat_transfer_coefficient=quantity(f.coefficient,'coefficient',{positive:true});
   else if(field==='start')v.start=quantity(f.start,'start');}
  setNamed(e,key,name,v,old);return {doc:out,selection:`rd:${kind}:${name}`};}
 if(kind==='if'){
  if(e.type!==PART_MODEL)fail('Only a vibrating part has interfaces.');
  const name=checkName(e,f.name,{group:'interfaces',old}),v={boundary:boundaryName(f.boundary)};
  if(String(f.reference??'').trim())v.position=place(f.reference,'reference');
  if(e.supports?.[v.boundary]!==undefined)fail(fill(W.e_if_support,{b:v.boundary}));
  setNamed(e,'interfaces',name,v,old);return {doc:out,selection:`rd:if:${name}`};}
 if(kind==='support'){const b=boundaryName(f.name);if(!['fixed','roller'].includes(f.kind))fail(W.e_support_kind);
  if(Object.values(e.interfaces||{}).some(x=>x.boundary===b))fail(fill(W.e_support_if,{b}));
  setNamed(e,'supports',b,f.kind,old);return {doc:out,selection:`rd:support:${b}`};}
 if(kind==='fixed'){const b=boundaryName(f.name);setNamed(e,'prescribed_temperature',b,quantity(f.value,'value'),old);return {doc:out,selection:`rd:fixed:${b}`};}
 if(kind==='conv'){const b=boundaryName(f.name);
  setNamed(e,'convection',b,{heat_transfer_coefficient:quantity(f.coefficient,'coefficient',{nonnegative:true}),ambient_temperature:quantity(f.value,'ambient')},old);
  return {doc:out,selection:`rd:conv:${b}`};}
 fail(`Unknown edit ${kind}.`);
}
const GROUP_OF=Object.freeze({in:'inputs',out:'outputs',if:'interfaces',support:'supports',fixed:'prescribed_temperature',conv:'convection'});
/** {kind, group, name} of a tree key that names one entry (rd:in:power), or null. */
export function entryKey(key){const m=/^rd:(in|out|if|support|fixed|conv):(.+)$/s.exec(key);return m?{kind:m[1],group:GROUP_OF[m[1]],name:m[2]}:null;}
export function deleteReduced(doc,key){
 const at=entryKey(key),{out,e}=withEntry(doc);if(!at||!isObject(e[at.group])||!Object.hasOwn(e[at.group],at.name))fail(`Nothing to delete at ${key}.`);
 delete e[at.group][at.name];
 if(!Object.keys(e[at.group]).length&&['prescribed_temperature','convection'].includes(at.group))delete e[at.group];     // the groups Add writes stay
 return out;
}
/** One value field: T0, t0, t1, tol, f, zeta, alpha, beta, order, accept:<code>, m:<property>:<material>; an empty value removes an optional key. */
export const MATERIAL_KEYS=Object.freeze({[HEAT_MODEL]:['thermal_conductivity','volumetric_heat_capacity'],[PART_MODEL]:['youngs_modulus','poisson_ratio','mass_density']});
export function setReducedValue(doc,key,raw){
 const {out,e}=withEntry(doc),text=String(raw??'').trim(),[k,...rest]=key.split(':');
 const heat=e.type===HEAT_MODEL,only=(want,what)=>{if(heat!==want)fail(`${what} belongs to the other reduced model.`);};
 if(k==='m'){const [prop,...m]=rest,record=out.materials?.[m.join(':')];if(!isObject(record))fail(`No material ${m.join(':')}.`);if(!MATERIAL_KEYS[e.type].includes(prop))fail(`Unknown property ${prop}.`);
  record[prop]=prop==='poisson_ratio'?quantity(text,prop,{unit:false}):quantity(text,prop,{positive:true});
  if(prop==='poisson_ratio'&&!(record[prop]>-1&&record[prop]<0.5))fail(W.e_poisson);return out;}
 if(k==='T0'){only(true,'The initial temperature');e.initial_temperature=quantity(text,'initial_temperature');return out;}
 if(k==='t0'||k==='t1'){only(true,'The time range');const r=[...(e.time_range??['1 s','1000 s'])];r[k==='t0'?0:1]=quantity(text,k==='t0'?'time_from':'time_to',{positive:true});e.time_range=r;return out;}
 if(k==='tol'){only(true,'The tolerance');if(!text){delete e.relative_tolerance;return out;}const v=quantity(text,'tolerance',{unit:false});if(!(v>0&&v<1))fail(fill(W.e_below_one,{what:W.tolerance}));e.relative_tolerance=v;return out;}
 if(k==='f'){only(false,'The highest frequency');e.frequency_limit=quantity(text,'frequency_limit',{positive:true});return out;}
 const damping={zeta:'modal_damping_ratio',alpha:'mass_proportional_damping_coefficient',beta:'stiffness_proportional_damping_coefficient'}[k];
 if(damping){only(false,'Damping');if(!text){delete e[damping];return out;}
  const other=k==='zeta'?['mass_proportional_damping_coefficient','stiffness_proportional_damping_coefficient']:['modal_damping_ratio'];
  if(other.some(x=>e[x]!==undefined))fail(W.e_damping);
  if(k==='zeta'){const v=quantity(text,'damping_ratio',{unit:false});if(!(v>0&&v<1))fail(fill(W.e_below_one,{what:W.damping_ratio}));e[damping]=v;}
  else e[damping]=quantity(text,k,{nonnegative:true});return out;}
 if(k==='order'){only(false,'The element order');if(!text||text==='2'){delete e.element_order;return out;}if(text!=='1')fail(W.e_order);e.element_order=1;return out;}
 if(k==='accept'){const code=rest.join(':');if(!ACCEPTED_CODES.includes(code))fail(`Unknown warning ${code}.`);
  if(!text){if(isObject(e.accept)){delete e.accept[code];if(!Object.keys(e.accept).length)delete e.accept;}return out;}
  e.accept={...(isObject(e.accept)?e.accept:{}),[code]:text};return out;}
 fail(`Unknown setting ${key}.`);
}
/** What the model still needs before it can run, in words. */
export function missingParts(doc){
 const e=reducedOf(doc);if(!e)return [];
 const count=k=>Object.keys(e[k]||{}).length,ports=count('interfaces'),out=[];
 if(!count('inputs')&&!ports)out.push(W.an_input);if(!count('outputs')&&!ports)out.push(W.an_output);
 if(e.type===HEAT_MODEL){if(!count('prescribed_temperature')&&!count('convection')&&!Object.values(e.inputs||{}).some(v=>v?.type==='ambient_temperature'))out.push(W.an_anchor);}
 else if(!count('supports')&&!ports)out.push(W.a_hold);
 return out;
}

// ---- the tree and the study ---------------------------------------------------------------------

const CONSTANT=[['heat_source_density',W.constant_source],['inward_heat_flux',W.constant_flux]];
const list=v=>Array.isArray(v)?`(${v.join(', ')})`:'';
export function entryNote(v){
 if(!isObject(v))return ['fixed','roller'].includes(v)?W[v]:String(v);
 return [v.type?W[v.type]:'',v.boundary??v.region??(['heat_source','body_force'].includes(v.type)?W.whole:''),v.position?list(v.position):'',v.direction?list(v.direction):'',
  v.heat_transfer_coefficient??'',v.ambient_temperature??'',v.start!==undefined?fill(W.start_at,{v:v.start}):''].filter(Boolean).join(' · ');
}
/** The path of a refusal without quoted keys: physics.heat["inputs"]["a b"].type reads physics.heat.inputs.a b.type. */
export const plainPath=p=>String(p||'').replaceAll('["','.').replaceAll('"]','');
export function reducedRows(doc,check=null){
 const e=reducedOf(doc);if(!e)return [];
 const base=`physics.${keyOf(doc)}`,path=check?.run?.ok===false?plainPath(check.run.path):'',marked=p=>path===p||path.startsWith(`${p}.`)||path.startsWith(`${p}[`);
 const heat=e.type===HEAT_MODEL,lacks=missingParts(doc);
 const unset=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&MATERIAL_KEYS[e.type].some(k=>p[k]===undefined)).map(([n])=>n);
 const rows=[{key:'rd',label:heat?W.heat_kind:W.part_kind,level:2,note:lacks.length?fill(W.missing,{list:lacks.join(', ')}):'',problem:!!lacks.length||path===base||['inputs','outputs','supports','interfaces'].some(k=>path===`${base}.${k}`)},
  {key:'rd:material',label:W.material,level:3,note:unset.length?`${fill(W.missing,{list:unset.join(', ')})}`:Object.keys(doc.materials||{}).join(' · '),problem:!!unset.length||marked('materials')}];
 for(const [kind,label] of [['fixed',W.fixed_temperature],['conv',W.convection],['support',W.supports],['if',W.interfaces],['in',W.inputs],['out',W.outputs]])
  for(const [name,v] of Object.entries(e[GROUP_OF[kind]]||{}))rows.push({key:`rd:${kind}:${name}`,label:`${label} · ${name}`,level:3,note:entryNote(v),problem:marked(`${base}.${GROUP_OF[kind]}.${name}`)});
 for(const [k,label] of CONSTANT)if(e[k]!==undefined)rows.push({key:`rd:constant:${k}`,label,level:3,note:Object.entries(e[k]).map(([n,v])=>`${n}: ${v}`).join(' · '),problem:marked(`${base}.${k}`)});
 const settings=['initial_temperature','time_range','relative_tolerance','frequency_limit','element_order','accept','modal_damping_ratio','mass_proportional_damping_coefficient','stiffness_proportional_damping_coefficient'];
 rows.push({key:'rd:settings',label:W.settings,level:3,note:heat?`${(e.time_range||[]).join(' – ')}`:`≤ ${e.frequency_limit??'—'}`,problem:settings.some(k=>marked(`${base}.${k}`))});
 return rows;
}
export const studyRowOf=()=>({label:W.study_row,note:W.study_note});
/** The words of a run's estimate before it solves. */
export const estimateText=e=>e&&e.size_unit?fill(W.estimate,{a:sig(e.seconds_low,2),b:sig(e.seconds_high,2),n:Number(e.size).toLocaleString('en-US'),u:e.size_unit==='nodes'?W.nodes:W.components}):'';

// ---- the settings pages --------------------------------------------------------------------------

const textIn=(name,label,value,{field=name,hint='',shown=true}={})=>`<label data-m3-rd-field="${field}"${shown?'':' hidden'}>${esc(label)} <input name="${name}" value="${esc(value)}" spellcheck="false"${hint?` placeholder="${esc(hint)}"`:''}></label>`;
const shownFields=type=>{const f=FIELDS_OF[type]||[];return {boundary:f.includes('boundary')||f.includes('place'),region:f.includes('place')||f.includes('region?'),point:f.includes('point'),direction:f.includes('direction'),
 coefficient:f.includes('coefficient'),start:f.includes('start')};};
export const formShows=shownFields;
const button=(what,label)=>`<button type="button" data-m3-rd-use="${what}">${esc(label)}</button>`;
/** The form of one entry: a new one, or `old` with its values. */
export function entryForm(doc,kind,{old=null,regions=[],boundary=''}={}){
 const e=reducedOf(doc),v=old===null?null:e[GROUP_OF[kind]]?.[old],heat=e.type===HEAT_MODEL;
 const title={in:W.new_input,out:W.new_output,if:W.new_interface,support:W.new_support,fixed:W.new_fixed,conv:W.new_convection}[kind];
 const submit=`<button type="submit">${esc(old===null?W.add:W.save)}</button>`,note='<small data-m3-rd-why aria-live="polite"></small>';
 const open=`<form class="m3-rd-form" data-m3-rd-form="${kind}"${old===null?'':` data-m3-rd-old="${esc(old)}"`}><fieldset><legend>${esc(old===null?title:old)}</legend>`,close=`<div class="m3-actions">${submit}</div>${note}</fieldset></form>`;
 if(kind==='in'||kind==='out'){
  const types=(kind==='in'?INPUT_TYPES:OUTPUT_TYPES)[e.type],type=v?.type??types[0],shows=shownFields(type),joined=x=>Array.isArray(x)?x.join(', '):'';
  const chosen=v?.region??'',whole=['heat_source','body_force'].includes(type);
  return open+textIn('name',W.name,old??'')+`<label>${esc(W.type)} <select name="type" data-m3-rd-type>${types.map(t=>`<option value="${t}"${t===type?' selected':''}>${esc(W[t])}</option>`).join('')}</select></label>`+
   `<span data-m3-rd-field="boundary"${shows.boundary?'':' hidden'}>${textIn('boundary',W.boundary,v?v.boundary??'':shows.boundary?boundary:'',{field:'in'})}${button('face',W.use_face)}</span>`+
   `<label data-m3-rd-field="region"${shows.region?'':' hidden'}>${esc(W.region)} <select name="region"><option value="" data-m3-rd-none>${esc(whole?W.whole:W.choose_region)}</option>${[...new Set([...regions,...(chosen?[chosen]:[])])].map(r=>`<option value="${esc(r)}" translate="no"${r===chosen?' selected':''}>${esc(r)}</option>`).join('')}</select></label>`+
   `<span data-m3-rd-field="point"${shows.point?'':' hidden'}>${textIn('point',W.point,joined(v?.position),{field:'in',hint:'0 mm, 0 mm, 0 mm'})}${button('point',W.use_point)}</span>`+
   (heat?textIn('coefficient',W.coefficient,v?.heat_transfer_coefficient??'10 W/(m^2 K)',{shown:shows.coefficient})+textIn('start',W.start,v?.start??'300 K',{shown:shows.start})+
     `<small data-m3-rd-field="start"${shows.start?'':' hidden'}>${esc(W.start_note)}</small>`:
    textIn('direction',W.direction,joined(v?.direction)||'0, 0, 1',{shown:shows.direction}))+close;}
 const at=(name,value)=>`<span>${textIn(name,W.boundary,value,{field:'in'})}${button('face',W.use_face)}</span>`;
 if(kind==='if')return open+textIn('name',W.name,old??'')+at('boundary',v?.boundary??boundary)+textIn('reference',W.reference,Array.isArray(v?.position)?v.position.join(', '):'')+`<small>${esc(W.interface_note)}</small>`+close;
 if(kind==='support')return open+at('name',old??boundary)+`<label>${esc(W.kind)} <select name="kind">${['fixed','roller'].map(k=>`<option value="${k}"${v===k?' selected':''}>${esc(W[k])}</option>`).join('')}</select></label>`+close;
 if(kind==='fixed')return open+at('name',old??boundary)+textIn('value',W.value,v??'300 K')+close;
 return open+at('name',old??boundary)+textIn('coefficient',W.coefficient,v?.heat_transfer_coefficient??'10 W/(m^2 K)')+textIn('value',W.ambient,v?.ambient_temperature??'300 K')+close;
}
/**
 * The settings page of a tree selection. field(key,label,value): the page's value field; refused: the check's refusal text
 * or ''; regions; boundary: the picked face's name or ''; codes: the warnings of the kept run; estimate: the run's estimate.
 */
export function settingsHtml(doc,selection,{field,refused='',regions=[],boundary='',codes=[],estimate=null}){
 const e=reducedOf(doc),heat=e.type===HEAT_MODEL,lacks=missingParts(doc),line=refused&&!lacks.length?`<p class="m3-refused" id="m3-rd-refused">${esc(refused)}</p>`:'';          // while parts are missing, the page's own line says which
 const heading=text=>`<h3>${esc(text)}</h3>`+line;
 const at=entryKey(selection);
 if(at&&isObject(e[at.group])&&Object.hasOwn(e[at.group],at.name))
  return heading({in:W.inputs,out:W.outputs,if:W.interfaces,support:W.supports,fixed:W.fixed_temperature,conv:W.convection}[at.kind])+entryForm(doc,at.kind,{old:at.name,regions})+
   `<div class="m3-actions"><button type="button" data-m3-rd-del="${esc(selection)}">${esc(W.delete)}</button></div>`;
 if(selection==='rd:material'||selection==='materials')
  return heading(W.material)+Object.entries(doc.materials||{}).map(([n,p])=>`<h4 translate="no">${esc(n)}</h4>`+MATERIAL_KEYS[e.type].map(k=>field(`m:${k}:${n}`,W[k],p?.[k]??'')).join('')).join('');
 const constant=/^rd:constant:(.+)$/.exec(selection);
 if(constant)return heading(CONSTANT.find(([k])=>k===constant[1])?.[1]??constant[1])+`<ul>${Object.entries(e[constant[1]]||{}).map(([n,v])=>`<li translate="no">${esc(n)}: ${esc(typeof v==='object'?JSON.stringify(v):v)}</li>`).join('')}</ul><p class="muted">${esc(W.constant_note)}</p>`;
 if(selection==='rd:settings'||selection==='study'){
  const asked=[...new Set([...Object.keys(e.accept||{}),...codes])].filter(c=>ACCEPTED_CODES.includes(c));
  return heading(W.settings)+(heat?field('t0',W.time_from,e.time_range?.[0]??'')+field('t1',W.time_to,e.time_range?.[1]??'')+field('tol',W.tolerance,e.relative_tolerance??'')+field('T0',W.initial_temperature,e.initial_temperature??''):
    field('f',W.frequency_limit,e.frequency_limit??'')+field('zeta',W.damping_ratio,e.modal_damping_ratio??'')+field('alpha',W.alpha,e.mass_proportional_damping_coefficient??'')+field('beta',W.beta,e.stiffness_proportional_damping_coefficient??'')+
    field('order',W.element_order,e.element_order??2))+asked.map(c=>field(`accept:${c}`,fill(W.accept,{code:c}),e.accept?.[c]??'')).join('')+
   `<p class="muted" id="m3-rd-estimate">${esc(estimateText(estimate)||W.estimate_later)}</p><p class="muted">${esc(W.size_check)}</p>`;}
 return heading(heat?W.heat_kind:W.part_kind)+`<p class="muted">${esc(heat?W.what_heat:W.what_part)}</p>`+(lacks.length?`<p class="m3-notice" id="m3-rd-missing" role="note">${esc(fill(W.missing,{list:lacks.join(', ')}))}</p>`:'')+
  `<p class="muted">${esc(W.add_help)}</p>`+(heat?['in','out','fixed','conv']:['support','if','in','out']).map(k=>entryForm(doc,k,{regions,boundary})).join('')+
  `<div class="m3-actions"><button type="button" data-m3-rd="remove">${esc(W.remove)}</button></div>`;
}

// ---- the record ---------------------------------------------------------------------------------

const TIMES=[['s',1],['ms',1e-3],['µs',1e-6]];
export function quantityText(v,unit){
 if(unit==='s'){const [u,k]=TIMES.find(([,s])=>Math.abs(v)>=s*0.0999)??TIMES.at(-1);return `${sig(v/k)} ${u}`;}
 if(unit==='Hz'&&v>=1000)return v>=1e6?`${sig(v/1e6)} MHz`:`${sig(v/1e3)} kHz`;
 return `${sig(v)} ${unit}`;
}
export const percent=v=>!Number.isFinite(v)?'—':v===0?'0 %':v<1e-4?'< 0.01 %':`${sig(v*100,2)} %`;
const names=(r,group)=>r.values[group].map(x=>x.name);
export const inputNames=r=>names(r,'inputs');export const outputNames=r=>names(r,'outputs');
export const runWords=r=>r.document?.physics&&isHeatModel(r.document)?W.run_heat:W.run_part;
/** The pair (0-based) run i shows: the chosen one while it is one of this run's, else the first. */
export function shownPair(chosen,i,r){const p=chosen.get(i),no=inputNames(r).length,ny=outputNames(r).length;
 return p&&Number.isInteger(p.input)&&p.input>=0&&p.input<no&&Number.isInteger(p.output)&&p.output>=0&&p.output<ny?p:{input:0,output:0};}
export const warningsOf=r=>r.values.warnings||[];
/** What the model is good for, in one line. */
export function verdictText(r){
 const v=r.values,n=warningsOf(r).length;
 const range=v.time_range?fill(W.serves_time,{a:quantityText(v.time_range.values[0],'s'),b:quantityText(v.time_range.values[1],'s')}):fill(W.serves_frequency,{f:quantityText(v.frequency_limit.served.value,'Hz')});
 return [fill(W.states,{n:v.state_count}),range,fill(W.largest,{e:percent(v.largest_estimated_relative_error)}),n===0?W.no_warning:n===1?W.one_warning:fill(W.warnings,{n})].join(' · ');
}
/** Every warning as text on the page (never only in a tooltip); with one, the line that the files hold it too. */
export function warningRows(r){
 const all=warningsOf(r);
 const lead={'W-P1-LOCKING':W.code_locking,'W-FREQUENCY-ROUNDING':W.code_rounding,'W-MODEL-ERROR':W.code_error,'W-NO-EFFECT':W.code_effect};
 return all.map(t=>`<p class="m3-warning" data-m3-rd-warning role="note"><strong>${esc(lead[t.split(':')[0]]??W.warning)}</strong> <span>${esc(t)}</span></p>`).join('')+(all.length?`<p class="muted" id="m3-rd-inside">${esc(W.inside)}</p>`:'');
}
export function downloadsHtml(r,live){
 const links=live?[['npz',W.npz],['mat',W.mat],['fmu',W.fmu]].map(([k,l])=>`<a id="m3-rd-${k}" href="/api/model3d/runs/${encodeURIComponent(live)}/export/state_space.${k}" download>${esc(l)}</a>`).join(' · '):
  `<span id="m3-rd-recompute">${esc(W.recompute)}</span>`;
 return `<section class="m3-rd-downloads" aria-label="${esc(W.downloads)}"><h4>${esc(W.downloads)}</h4><p>${links}</p></section>`;
}
/** The estimated error of output o for input i. */
export const errorOf=(r,o,i)=>r.values.inputs[i].estimated_relative_error[o];
export function errorTable(r,pair){
 const ins=inputNames(r),outs=outputNames(r);
 const word=n=>esc(n).replace(/\./g,'.<wbr>');       // a long name breaks at its point, not inside a word
 return `<h4 id="m3-rd-errors-title">${esc(W.errors)}</h4><div class="m3-rd-scroll" tabindex="0" role="region" aria-labelledby="m3-rd-errors-title"><table class="m3-values m3-rd-errors" id="m3-rd-errors" aria-labelledby="m3-rd-errors-title"><thead><tr><td></td>${ins.map(n=>`<th scope="col" translate="no">${word(n)}</th>`).join('')}</tr></thead><tbody>`+
  outs.map((n,o)=>`<tr><th scope="row" translate="no">${word(n)}</th>${ins.map((m,i)=>{const e=errorOf(r,o,i),above=e>ERROR_NOTICE,on=pair.input===i&&pair.output===o;
   return `<td><button type="button" data-m3-rd-pair="${o}:${i}" aria-pressed="${on}"${above?' class="above"':''} aria-label="${esc(fill(above?W.above_cell:W.cell,{o:n,i:m,e:percent(e)}))}">${above?'▲ ':''}${esc(percent(e))}</button></td>`;}).join('')}</tr>`).join('')+
  `</tbody></table></div><p class="muted" id="m3-rd-errors-note">${esc(W.errors_note)}</p>`;
}

function decode(b64){const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);return new Float32Array(bytes.buffer);}
function encode(arr){const bytes=new Uint8Array(arr.buffer,arr.byteOffset,arr.byteLength);let s='';for(let i=0;i<bytes.length;i+=0x8000)s+=String.fromCharCode(...bytes.subarray(i,i+0x8000));return btoa(s);}
/** The fields a reduced model's view can show, as the colour bar names them; a record has one of them. */
export const QUANTITIES=Object.freeze([['temperature_change','K'],['displacement_magnitude','m'],['mode_shape_magnitude','(largest = 1)']].map(([field,unit])=>Object.freeze({field,label:W[field],unit,title:W[field]})));
export const quantitiesOf=()=>QUANTITIES;
/** The surface the view loads for one input: its field from the record. */
export function reducedSurface(r,input){
 const s=r.surface,count=inputNames(r).length,all=decode(s.input_fields),n=all.length/count,values=all.slice(input*n,(input+1)*n);
 const {unit}=QUANTITIES.find(q=>q.field===s.input_field_name),base={...s,field:s.input_field_name,temperature:encode(values),temperature_min:{value:s.input_field_min.values[input],unit},temperature_max:{value:s.input_field_max.values[input],unit}};
 for(const k of ['input_fields','curves','values','minimum','maximum'])delete base[k];
 return base;
}
export function viewNote(r,input){const v=r.values.inputs[input];return r.values.view.per_input?fill(W.view_steady,{u:v.unit,i:v.name}):W.view_mode;}
/** The curve of a pair that the record keeps, or null. */
export const keptCurve=(r,pair)=>(r.surface?.curves||[]).find(c=>c.output===outputNames(r)[pair.output]&&c.input===inputNames(r)[pair.input])??null;

// ---- the curve ----------------------------------------------------------------------------------

const SI=[[1e9,'G'],[1e6,'M'],[1e3,'k'],[1,''],[1e-3,'m'],[1e-6,'µ']];
const tick=v=>{if(v===0)return '0';const a=Math.abs(v);return a>=1e4||a<1e-3?sig(v,3).toExponential().replace('e-','e−').replace('e+','e'):String(sig(v,3));};
function steps(lo,hi){const span=hi-lo,raw=span/4,p=10**Math.floor(Math.log10(raw)),k=[1,2,5,10].find(m=>m*p>=raw)*p,out=[];for(let v=Math.ceil(lo/k)*k;v<=hi+k*1e-9;v+=k)out.push(Math.abs(v)<k*1e-9?0:v);return out;}
/** Ticks of a logarithmic axis: decades, or 1-2-5 steps, or its ends when it is short. */
function logTicks(lo,hi){const d=decades(lo,hi);if(d.length>1)return d;
 const fine=[];for(let k=Math.floor(Math.log10(lo));k<=Math.log10(hi);k++)for(const m of [1,2,5])if(m*10**k>=lo&&m*10**k<=hi)fine.push(m*10**k);return fine.length>1?fine:[lo,hi];}
const decades=(lo,hi)=>{const out=[];for(let k=Math.ceil(Math.log10(lo)-1e-9);k<=Math.log10(hi)+1e-9;k++)out.push(10**k);return out;};
/** One graph as SVG text: x logarithmic, y linear or logarithmic; the axis carries the units. x0 and x1 are the ends of the data. */
export function reducedGraph(xs,ys,{label,xUnit,yUnit,logY=false,marks=[],width=300,height=170}){
 const L=58,R=12,T=20,B=34,x0=xs[0],x1=xs.at(-1),good=ys.filter(v=>Number.isFinite(v)&&(!logY||v>0));
 if(!good.length||good.every(v=>v===0))return `<span class="m3-rd-zero">${esc(W.curve_zero)}</span>`;
 let y0=Math.min(...good),y1=Math.max(...good);
 if(!logY){if(y0>0)y0=0;if(y1<0)y1=0;}
 if(y1===y0){y1=logY?y0*10:y0+1;}
 const fx=v=>Math.log(v/x0)/Math.log(x1/x0),fy=logY?v=>Math.log(v/y0)/Math.log(y1/y0):v=>(v-y0)/(y1-y0);
 const X=v=>L+fx(v)*(width-L-R),Y=v=>height-B-fy(v)*(height-T-B);
 const line=xs.map((x,k)=>[x,ys[k]]).filter(([,y])=>Number.isFinite(y)&&(!logY||y>0)).map(([x,y])=>`${X(x).toFixed(1)},${Y(y).toFixed(1)}`).join(' ');
 const xt=logTicks(x0,x1),yt=logY?logTicks(y0,y1):steps(y0,y1);
 return `<svg class="m3-graph m3-rd-graph" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" role="img" aria-labelledby="${label}">`+
  yt.map(v=>`<line class="m3-rd-grid" x1="${L}" x2="${width-R}" y1="${Y(v).toFixed(1)}" y2="${Y(v).toFixed(1)}"/><text x="${L-4}" y="${(Y(v)+3).toFixed(1)}" text-anchor="end">${esc(tick(v))}</text>`).join('')+
  xt.map(v=>`<line class="m3-rd-grid" x1="${X(v).toFixed(1)}" x2="${X(v).toFixed(1)}" y1="${T}" y2="${height-B}"/><text x="${X(v).toFixed(1)}" y="${height-B+12}" text-anchor="${X(v)>width-R-20?'end':'middle'}">${esc(quantityText(v,xUnit))}</text>`).join('')+
  `<text class="m3-rd-unit-y" x="4" y="12">${esc(yUnit)}</text><text class="m3-rd-unit-x" x="${width-R}" y="${height-4}" text-anchor="end">${esc(xUnit)}, ${esc(quantityText(x0,xUnit))} – ${esc(quantityText(x1,xUnit))}</text>`+
  `<line class="m3-graph-axis" x1="${L}" x2="${L}" y1="${T}" y2="${height-B}"/><line class="m3-graph-axis" x1="${L}" x2="${width-R}" y1="${height-B}" y2="${height-B}"/>`+
  marks.filter(v=>v>=x0&&v<=x1).map(v=>`<line class="m3-graph-mark" x1="${X(v).toFixed(1)}" x2="${X(v).toFixed(1)}" y1="${T}" y2="${height-B}"/>`).join('')+
  `<polyline class="m3-graph-line m3-graph-line-1" fill="none" points="${line}"/></svg>`;
}
export function curveHtml(r,c){
 if(!c)return `<p class="muted" id="m3-rd-no-curve">${esc(W.curve_missing)}</p>`;
 const words={o:c.output,i:c.input},x=c.at.values,xUnit=c.at.unit,natural=r.values.natural_frequency?.values??[];
 const body=c.response==='step'?`<figure id="m3-rd-step"><figcaption id="m3-rd-step-words">${esc(fill(W.curve_step,words))}</figcaption>${reducedGraph(x,c.change.values,{label:'m3-rd-step-words',xUnit,yUnit:c.change.unit})}</figure>`:
  `<figure id="m3-rd-size"><figcaption id="m3-rd-size-words">${esc(fill(W.curve_size,words))}</figcaption>${reducedGraph(x,c.magnitude.values,{label:'m3-rd-size-words',xUnit,yUnit:c.magnitude.unit,logY:true,marks:natural})}</figure>`+
  `<figure id="m3-rd-phase"><figcaption id="m3-rd-phase-words">${esc(fill(W.curve_phase,words))}</figcaption>${reducedGraph(x,c.phase.values,{label:'m3-rd-phase-words',xUnit,yUnit:'°',marks:natural})}</figure>`;
 return `<section id="m3-rd-curve" aria-live="polite">${body}<p class="muted">${esc(W.range_note)}</p>${c.response!=='step'&&natural.length?`<p class="muted"><span aria-hidden="true">┆</span> <span>${esc(W.natural)}</span></p>`:''}</section>`;
}
export function valueRows(r){
 const v=r.values,rows=[];
 if(v.frequency_limit){rows.push([W.served,quantityText(v.frequency_limit.served.value,'Hz')],[W.mode_count,String(v.mode_count)]);
  const f=v.natural_frequency?.values??[];if(f.length)rows.push([W.natural_list,f.slice(0,12).map(x=>quantityText(x,'Hz')).join(', ')+(f.length>12?`, … (${f.length})`:'')]);}
 return rows;
}
export const completeText=(i,r)=>fill(W.done_text,{n:i+1,words:verdictText(r)});
export function probeText(a,unit){
 const field=['temperature_change','displacement_magnitude','mode_shape_magnitude'].find(k=>a[k]),v=a[field];
 return `${W[field]} (${a.input}): ${sig(v.value,5)} ${v.unit==='relative'?'':v.unit} · (${a.point.map(x=>sig(x)).join(', ')}) ${unit}, ${a.region}`.replace('  ',' ');
}
/** Compare: the rows of two reduced models (A, B, B − A): the states, the range and the errors of the pairs both have. */
export function reducedCompareRows(a,b){
 const rows=[],n=(l,x,y)=>rows.push([l,x===undefined?'—':String(x),y===undefined?'—':String(y),x===undefined||y===undefined?'—':String(y-x)]);
 n(W.states.replace('{n}','').trim(),a.values.state_count,b.values.state_count);n(W.mode_count,a.values.mode_count,b.values.mode_count);
 const served=r=>r.values.frequency_limit?quantityText(r.values.frequency_limit.served.value,'Hz'):r.values.time_range.values.map(x=>quantityText(x,'s')).join(' – ');
 rows.push([W.served,served(a),served(b),'']);
 outputNames(a).forEach((o,j)=>inputNames(a).forEach((i,k)=>{const J=outputNames(b).indexOf(o),K=inputNames(b).indexOf(i);if(J<0||K<0||rows.length>60)return;
  rows.push([fill(W.error_pair,{o,i}),percent(errorOf(a,j,k)),percent(errorOf(b,J,K)),'']);}));
 return rows.filter(x=>x[1]!=='—'||x[2]!=='—');
}
/** The run page above the mesh line and the probe: verdict, warnings, downloads, errors, curve, what the view shows. */
export function runHtml(r,{pair,live=null,curve=null}){
 const ins=inputNames(r),outs=outputNames(r),rows=valueRows(r);
 const pick=(which,label,names,at)=>`<label class="m3-field">${esc(label)} <select id="m3-rd-${which}" data-m3-rd-pick="${which}">${names.map((n,k)=>`<option value="${k}" translate="no"${k===at?' selected':''}>${esc(n)}</option>`).join('')}</select></label>`;
 return `<p id="m3-rd-verdict"><strong>${esc(verdictText(r))}</strong></p>`+(r.values.trial_damping_ratio!=null?`<p class="m3-notice" id="m3-rd-trial" role="note">${esc(W.trial_damping)}</p>`:'')+warningRows(r)+downloadsHtml(r,live)+errorTable(r,pair)+
  `<div class="m3-rd-picks">${pick('input',W.shown_input,ins,pair.input)}${pick('output',W.shown_output,outs,pair.output)}</div>`+
  `<p class="muted" id="m3-rd-view">${esc(viewNote(r,pair.input))}</p>`+curveHtml(r,curve)+
  (rows.length?`<table class="m3-values" id="m3-values"><tbody>${rows.map(([a,b])=>`<tr><th scope="row">${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</tbody></table>`:'');
}
