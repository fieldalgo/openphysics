// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 3D frames: the documents it edits (mechanics.frame3d, mechanics.frame_modes3d, mechanics.frame_buckling3d and
// mechanics.frame_large_displacement3d, whose path is workspace-frame-path.mjs), the
// records it draws (studio-frame-run-v1, written by frame_runs.py) and its words.
//
// No second set of rules: the fields come from the form description the server builds from the slot table
// (GET /api/form/{type}); the page checks only that a field is filled and the structure of what it adds or removes
// (a node, a member, a section, a load, a spring, a release); every other verdict is the reader's, through
// POST /api/frame/check. A unit switch asks the server to rewrite the texts (POST /api/form/convert). Every number the
// page shows is a record value written with toPrecision(DIGITS); every drawn length is a record value times a stated
// scale. The document text is JSON.stringify(doc, null, 2) and a final newline, the layout of the shipped examples.

export const RECORD='studio-frame-run-v1';
export const STATIC='mechanics.frame3d',MODES='mechanics.frame_modes3d',BUCKLING='mechanics.frame_buckling3d',LARGE='mechanics.frame_large_displacement3d';
export const TYPES=Object.freeze([STATIC,MODES,BUCKLING,LARGE]);
export const BLOCK=['geometry','frame'];
export const COMPONENTS=Object.freeze(['ux','uy','uz','rx','ry','rz']);
export const RELEASABLE=Object.freeze(['ux','rx','ry','rz']);
export const EXAMPLES=Object.freeze(['frame_portal_lateral_load','frame_cantilever_tip_load','frame_beam_modes','frame_column_buckling','frame_lee_large_displacement']);
export const EXAMPLES_URL='/static/frame-examples.json';
/** significant digits of every number the page shows */
export const DIGITS=4;
/** the largest drawn displacement or diagram ordinate, as a fraction of the model's extent (automatic scales) */
export const DRAWN_FRACTION=0.1;
/** parts the information line recommends for a modes or buckling member solved in one part (the first bending
 * frequency of a pinned beam is within 4e-5 of the closed form at 16 parts) */
export const RECOMMENDED_PARTS=16;
/** the diagrams: quantity, record array, component (null: one value) and the local axis it is drawn along */
export const DIAGRAMS=Object.freeze([
 Object.freeze({id:'N',array:'normal_force',component:null,axis:1,unit:'N'}),
 Object.freeze({id:'Vy',array:'shear_force',component:0,axis:1,unit:'N'}),
 Object.freeze({id:'Vz',array:'shear_force',component:1,axis:2,unit:'N'}),
 Object.freeze({id:'T',array:'torsional_moment',component:null,axis:1,unit:'N m'}),
 Object.freeze({id:'My',array:'bending_moment',component:0,axis:2,unit:'N m'}),
 Object.freeze({id:'Mz',array:'bending_moment',component:1,axis:1,unit:'N m'})]);

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'3D frames',card_status:'Frames and trusses · forces, modes, buckling',
  card_description:'Build or open a 3D frame, load it, run it, and read the section-force diagrams or its modes.',
  card_scope:'Straight beams and truss bars · static, modes, buckling · loads inside members, springs',
  open_example:'Open example',open_file:'Open document',save_document:'Save document',save_session:'Save session',open_session:'Open session',
  run:'Run',running:'Running…',cancel:'Cancel',check:'Check',kind_static:'Static',kind_modes:'Modes',kind_buckling:'Buckling',kind_large:'Large displacement',
  nodes:'Nodes',members:'Members',sections:'Sections',loads:'Loads',held:'Held',springs:'Springs',releases:'Releases',
  add_node:'Add node',add_member:'Add member',add_section:'Add section',add_nodal_load:'Add nodal load',add_member_load:'Add member load',
  add_spring:'Add spring',remove:'Remove',name:'Name',unit:'Unit',out_of_date:'Out of date: the document changed after this run. Run again.',
  deformed:'Deformed shape',diagram:'Diagram',scale:'Scale',scale_deformed:'× {scale}',scale_diagram:'1 {unit} = {length} m',
  scale_force:'1 kN = {length} m',scale_moment:'1 kN m = {length} m',scale_line:'1 kN/m = {length} m',
  polyline:'Diagrams and shapes are polylines through the stations; between stations nothing is computed.',
  jump:'jump at this load; stations are {spacing} m apart',
  after_load:'At a point load the station value is the one after the load.',
  one_part:'Member {member} is solved in one part, so its own bending modes are not resolved: give it at least {parts} parts (subdivision_count).',
  reactions:'Reactions',spring_forces:'Spring forces',end_forces:'End forces',stresses:'Largest normal stress',not_available:'not available',
  summary:'Summary',strain_energy:'Strain energy',maximum_displacement:'Largest displacement',equilibrium:'Equilibrium residual',
  force:'Force',moment:'Moment',frequency:'Frequency',load_factor:'Load factor',modal_mass:'Modal mass',torsion_fraction:'Torsion energy fraction',
  mode:'Mode',probe:'Point at a member to read the value at the nearest station.',probe_line:'{member}, part {part} of {parts}, station {distance} m from its start: {value} (a station value; nothing between stations is computed)',
  estimate:'{members} galerkin members; solving takes {time} (estimated from runs on one machine).',
  time_under:'under 1 s',time_about:'about {seconds} s',
  too_many:'{members} galerkin members: Studio runs at most {max}.',information:'Information',
  model:'Model',show:'Show',study:'Study',units:'Units',apply:'Apply',add:'Add',add_to:'Add to {key}',remove_named:'Remove {what}',value:'value',key:'key',
  hint_units:'units {menu}',unit_of:'{names} unit',node:'node',member:'member',section:'section',shape:'shape',material:'material',component:'component',
  components:'components',stiffness:'stiffness',force_field:'force',nodal_load_n:'nodal load {n}',member_load_n:'member load {n}',point:'point {n}',
  under_second:'under 1 s',seconds:'{s} s',probe_deformed:'{member}, part {part} of {parts}, {distance} m: u = [{u}] m',
  examples_failed:'The shipped examples could not be read.',units_written:'{count} values written in {unit}.',units_late:'The frame changed before the values in {unit} came back, so none was written. Choose the unit again.',run_timeout:'The run did not finish within 30 minutes.',
  run_failed:'The run failed.',complete:'Run {n} complete: {kind}, {members} galerkin members in {seconds} s.',stopped_run:'Run {n} stopped: {kind}, {members} galerkin members in {seconds} s; the path is not complete (its states so far are shown).',saved:'Saved {name}',opened:'Opened {name}',
  scale_number:'The scale is a number, 0 or more.',view_failed:'The 3D view could not start ({reason}); the tables and the probe text are unchanged.',
  points_hint:'a semicolon between points',start:'start',end:'end',axes:'Local axes',sections_drawn:'Sections',
  rows_note:'End forces of {shown} of {total} member ends; the largest normal stress of the same members.',member_filter:'Members containing',show_all:'Show all rows',
  run_elsewhere:'The run of {title} ended after another document was opened; its result was not kept.',
  drawn_items:'Drawn on the model',drawn_rows_note:'The first {shown} of {total} rows.',legend_release:'release',legend_spring:'spring',legend_envelope:'line load (envelope)',
  row_release:'{end}: {component} released',row_spring:'spring {component} {value}',
  row_point_force:'point force at {at} m: {value}, {axes}',row_point_moment:'point moment at {at} m: {value}, {axes}',
  row_segment:'line load from {from} m to {to} m: {start} to {end}, {axes}',row_line:'line load over the member: {value}, {axes}',
  local_axes_given:'given in local axes, drawn in global',global_axes_given:'global axes',
  held_help:'clamped holds all six components, pinned holds ux, uy and uz; or give a list such as ux, uy, rx (u: displacement, r: rotation about that axis).',
  key_line_force_density:'line load',key_line_force_density_end:'line load at its end, for a varying one',key_axes:'axes of the load',key_from:'start of a partial line load',key_to:'end of a partial line load',
  key_distance:'place of a point load, from the start',key_force:'point force',key_moment:'point moment',key_temperature_change:'temperature change',key_temperature_gradient:'temperature gradient across the section',
  remove_member_help:'Removing a member removes its member loads too. The supports, springs and loads of its nodes stay. Undo (Ctrl+Z) brings it all back.',
  member_removed:'Removed member {name} and its {loads} member load(s). The supports and loads of its nodes stay. Undo brings it back.',
  member_removed_loose:'Removed member {name} and its {loads} member load(s). No member holds {nodes} now: connect or remove it before the run. Undo brings the member back.',
  undone:'Undone.',redone:'Redone.',
  replace_runs:'{title} has {count} run(s) that no file holds. Opening another frame removes them. Open it?',
  replace_edits:'{title} has edits that no file holds. Opening another frame removes them. Open it?',replace_both:'{title} has {count} run(s) and edits that no file holds. Opening another frame removes them. Open it?',kept:'{title} is kept as it is.',replace_back:'Bring back {title}',replaced_note:'{title} was replaced; it is kept with its runs until another frame replaces this one or this one is edited.',brought_back:'Brought back {title} with its runs.',
  state_empty:'No frame is open',state_document:'3D frames: Save document writes the frame to a file',state_unsaved:'3D frames: {count} run(s) that no file holds · Save session keeps them',state_edited:'3D frames: edits that no file holds · Save document keeps them',state_saved:'3D frames: the runs are in the last session file'}),
 ko:Object.freeze({app:'3D 골조',card_status:'골조와 트러스 · 부재력, 모드, 좌굴',
  card_description:'3D 골조를 만들거나 열고 하중을 준 뒤 실행해 단면력도나 모드를 읽습니다.',
  card_scope:'곧은 보와 트러스 부재 · 정적, 모드, 좌굴 · 부재 안 하중, 스프링',
  open_example:'예제 열기',open_file:'문서 열기',save_document:'문서 저장',save_session:'세션 저장',open_session:'세션 열기',
  run:'실행',running:'실행 중…',cancel:'취소',check:'확인',kind_static:'정적',kind_modes:'모드',kind_buckling:'좌굴',kind_large:'대변위',
  nodes:'절점',members:'부재',sections:'단면',loads:'하중',held:'지지',springs:'스프링',releases:'끝단 해제',
  add_node:'절점 추가',add_member:'부재 추가',add_section:'단면 추가',add_nodal_load:'절점 하중 추가',add_member_load:'부재 하중 추가',
  add_spring:'스프링 추가',remove:'삭제',name:'이름',unit:'단위',out_of_date:'이 실행 뒤에 문서가 바뀌었습니다. 다시 실행하세요.',
  deformed:'변형 모양',diagram:'단면력도',scale:'배율',scale_deformed:'× {scale}',scale_diagram:'1 {unit} = {length} m',
  scale_force:'1 kN = {length} m',scale_moment:'1 kN m = {length} m',scale_line:'1 kN/m = {length} m',
  polyline:'단면력도와 모양은 계산점을 잇는 꺾은선입니다. 계산점 사이에서는 계산하지 않습니다.',
  jump:'이 하중에서 값이 뜁니다. 계산점 간격은 {spacing} m입니다',
  after_load:'집중 하중 위의 계산점 값은 하중 뒤의 값입니다.',
  one_part:'부재 {member}는 한 조각으로 풀려 자신의 휨 모드를 담지 못합니다. 조각을 {parts}개 이상 주세요(subdivision_count).',
  reactions:'반력',spring_forces:'스프링 힘',end_forces:'끝단력',stresses:'가장 큰 수직 응력',not_available:'없음',
  summary:'요약',strain_energy:'변형 에너지',maximum_displacement:'가장 큰 변위',equilibrium:'평형 잔차',
  force:'힘',moment:'모멘트',frequency:'진동수',load_factor:'하중 계수',modal_mass:'모드 질량',torsion_fraction:'비틀림 에너지 비율',
  mode:'모드',probe:'부재를 가리키면 가장 가까운 계산점의 값을 읽습니다.',probe_line:'{member}, {parts}조각 중 {part}번째, 시작에서 {distance} m: {value}(계산점의 값이며, 계산점 사이는 계산하지 않습니다)',
  estimate:'나눈 조각 {members}개. 푸는 시간은 {time}입니다(한 기계에서 잰 실행으로 어림).',
  time_under:'1초 미만',time_about:'약 {seconds}초',
  too_many:'나눈 조각이 {members}개입니다. Studio는 최대 {max}개까지 실행합니다.',information:'알림',
  model:'모델',show:'보기',study:'해석 설정',units:'단위',apply:'적용',add:'추가',add_to:'{key}에 추가',remove_named:'{what} 삭제',value:'값',key:'키',
  hint_units:'단위 {menu}',unit_of:'{names} 단위',node:'절점',member:'부재',section:'단면',shape:'모양',material:'재료',component:'성분',
  components:'성분',stiffness:'강성',force_field:'힘',nodal_load_n:'절점 하중 {n}',member_load_n:'부재 하중 {n}',point:'점 {n}',
  under_second:'1초 미만',seconds:'{s}초',probe_deformed:'{member}, {parts}조각 중 {part}번째, {distance} m: u = [{u}] m',
  examples_failed:'예제를 읽지 못했습니다.',units_written:'값 {count}개를 {unit}(으)로 적었습니다.',units_late:'{unit}(으)로 바꾼 값이 오기 전에 골조가 바뀌어 아무것도 적지 않았습니다. 단위를 다시 고르세요.',run_timeout:'실행이 30분 안에 끝나지 않았습니다.',
  run_failed:'실행이 실패했습니다.',complete:'실행 {n} 완료: {kind}, 나눈 조각 {members}개, {seconds}초.',stopped_run:'실행 {n} 멈춤: {kind}, 나눈 조각 {members}개, {seconds}초. 경로가 끝까지 풀리지 않았습니다(지금까지의 상태를 보입니다).',saved:'{name} 파일을 저장했습니다.',opened:'{name} 파일을 열었습니다.',
  scale_number:'배율은 0 이상의 수입니다.',view_failed:'3D 보기를 시작하지 못했습니다({reason}). 표와 읽은 값은 그대로입니다.',
  points_hint:'점 사이는 세미콜론',start:'시작',end:'끝',axes:'국소 축',sections_drawn:'단면',
  rows_note:'부재 끝 {total}개 중 {shown}개의 끝단력과, 같은 부재의 가장 큰 수직 응력입니다.',member_filter:'다음을 포함하는 부재',show_all:'모든 행 보기',
  run_elsewhere:'다른 문서를 연 뒤에 {title}의 실행이 끝났습니다. 그 결과는 남기지 않았습니다.',
  drawn_items:'모델에 그린 것',drawn_rows_note:'{total}행 중 처음 {shown}행입니다.',legend_release:'끝단 해제',legend_spring:'스프링',legend_envelope:'선하중(포락선)',
  row_release:'{end}: {component} 해제',row_spring:'스프링 {component} {value}',
  row_point_force:'{at} m의 집중 힘: {value}, {axes}',row_point_moment:'{at} m의 집중 모멘트: {value}, {axes}',
  row_segment:'{from} m에서 {to} m까지 선하중: {start}에서 {end}, {axes}',row_line:'부재 전체 선하중: {value}, {axes}',
  local_axes_given:'국소 축으로 주고 전역 축으로 그림',global_axes_given:'전역 축',
  held_help:'clamped는 여섯 성분을 모두 잡습니다(고정). pinned는 ux, uy, uz를 잡습니다(핀). ux, uy, rx처럼 골라 적어도 됩니다(u는 이동, r은 그 축 둘레의 회전).',
  key_line_force_density:'선 하중',key_line_force_density_end:'끝의 선 하중(변하는 하중일 때)',key_axes:'하중을 준 축',key_from:'일부 구간 선 하중의 시작',key_to:'일부 구간 선 하중의 끝',
  key_distance:'집중 하중의 위치(시작에서)',key_force:'집중 힘',key_moment:'집중 모멘트',key_temperature_change:'온도 변화',key_temperature_gradient:'단면을 가로지르는 온도 기울기',
  remove_member_help:'부재를 삭제하면 그 부재에 준 부재 하중도 함께 삭제됩니다. 절점의 지지, 스프링, 하중은 남습니다. 실행 취소(Ctrl+Z)로 모두 되돌릴 수 있습니다.',
  member_removed:'부재 {name}과(와) 그 부재 하중 {loads}개를 삭제했습니다. 절점의 지지와 하중은 그대로입니다. 실행 취소로 되돌릴 수 있습니다.',
  member_removed_loose:'부재 {name}과(와) 그 부재 하중 {loads}개를 삭제했습니다. 이제 {nodes}에 닿은 부재가 없습니다. 실행하기 전에 잇거나 삭제하세요. 실행 취소로 부재를 되돌릴 수 있습니다.',
  undone:'되돌렸습니다.',redone:'다시 적용했습니다.',
  replace_runs:'{title}에는 파일로 저장하지 않은 실행이 {count}개 있습니다. 다른 골조를 열면 없어집니다. 열까요?',
  replace_edits:'{title}에는 파일로 저장하지 않은 편집이 있습니다. 다른 골조를 열면 없어집니다. 열까요?',replace_both:'{title}에는 파일로 저장하지 않은 실행 {count}개와 편집이 있습니다. 다른 골조를 열면 없어집니다. 열까요?',kept:'{title}을(를) 그대로 두었습니다.',replace_back:'{title} 되살리기',replaced_note:'{title}을(를) 바꿨습니다. 다른 골조가 이 골조를 바꾸거나 이 골조를 고치기 전까지 그 실행과 함께 남겨 둡니다.',brought_back:'{title}을(를) 그 실행과 함께 되살렸습니다.',
  state_empty:'열린 골조가 없습니다',state_document:'3D 골조: «문서 저장»이 골조를 파일로 저장합니다',state_unsaved:'3D 골조: 저장하지 않은 실행 {count}개 · «세션 저장»이 실행까지 저장합니다',state_edited:'3D 골조: 저장하지 않은 편집이 있습니다 · «문서 저장»이 저장합니다',state_saved:'3D 골조: 실행이 마지막 세션 파일에 있습니다'}),
});
let LANGUAGE='en';
export const setLanguage=l=>{if(!(l in STRINGS))throw new Error(`No words for language ${JSON.stringify(l)}.`);LANGUAGE=l;};
export const language=()=>LANGUAGE;
/** The estimated solve time in the page's words: "under 1 s" below a second, else "about N s". */
export const solveTimeText=seconds=>(seconds??0)<1?words('time_under'):words('time_about',{seconds:shown(seconds)});
export const words=(key,vars={})=>String(STRINGS[LANGUAGE][key]??STRINGS.en[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

// -- numbers
/** Every number the page shows: DIGITS significant digits (ECMAScript toPrecision). */
export const shown=v=>Number(v).toPrecision(DIGITS);
export const shownUnit=(v,unit)=>`${shown(v)} ${unit}`;
/** A drawing scale with two significant digits, so the stated scale is the exact one used. */
export const roundScale=v=>v>0&&Number.isFinite(v)?Number(v.toPrecision(2)):0;
/** The automatic scale that draws ``peak`` at DRAWN_FRACTION of ``extent``. */
export const autoScale=(peak,extent)=>peak>0?roundScale(DRAWN_FRACTION*extent/peak):0;

// -- documents
const WHAT_KO=Object.freeze({node:'절점',member:'부재',section:'단면','each coordinate':'좌표 셋','the shape':'모양','the start node':'시작 절점','the end node':'끝 절점','the section':'단면',
 'the material':'재료','the node':'절점','the member':'부재','the component':'성분','the stiffness':'강성','the held components':'잡을 성분','the end':'부재의 끝'});
const whatKo=what=>WHAT_KO[what]??what;
/** The page's own refusals in Korean, from their English; the kind's refusals come from the server in English. */
const FAIL_KO=[[/^A frame document has one physics entry\.$/,()=>'골조 문서에는 물리 항목이 하나입니다.'],[/^A frame document has a geometry\.frame block\.$/,()=>'골조 문서에는 geometry.frame 블록이 있어야 합니다.'],
 [/^Frames runs (.+); this entry's type is (.+)\.$/s,(_,types,type)=>`3D 골조 화면은 ${types}를 실행합니다. 이 항목의 type은 ${type}입니다.`],
 [/^Give the (.+) a name\.$/s,(_,what)=>`${whatKo(what)}의 이름을 적으세요.`],[/^Fill in (.+)\.$/s,(_,what)=>`빈칸을 채우세요: ${whatKo(what)}`],
 [/^There is already a (\w+) named (.+)\.$/s,(_,what,name)=>`이름이 ${name}인 ${whatKo(what)}이(가) 이미 있습니다.`],[/^There is no (\w+) named (.+)\.$/s,(_,what,name)=>`이름이 ${name}인 ${whatKo(what)}이(가) 없습니다.`],
 [/^There is no load (\d+) in (\w+)\.$/,(_,n,list)=>`${list}에 ${n}번째 하중이 없습니다.`],[/^(\w+) is already released at the (start|end) of (.+)\.$/s,(_,c,end,member)=>`${member}의 ${end==='start'?'시작':'끝'}에서 ${c}는 이미 해제되어 있습니다.`],
 [/^The unit conversion answered a different number of values\.$/,()=>'단위 변환이 다른 개수의 값을 돌려주었습니다.']];
export const failText=message=>{if(LANGUAGE!=='ko')return message;for(const [pattern,ko] of FAIL_KO){const m=pattern.exec(message);if(m)return ko(...m);}return message;};
const fail=message=>{throw new Error(failText(message));};
/** A refusal as the page shows it: in Korean the code's short sentence first, then the kind's own words (English). */
export const refusalText=r=>!r?'':LANGUAGE==='ko'&&r.korean?`${r.code==='E-CONTRACT'?'이 골조는 이대로 풀 수 없습니다.':r.korean} ${r.detail}`:r.detail;   // E-CONTRACT's own sentence is about the registry
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
/** The document's text as the page saves it: the shipped examples' layout. */
export const documentText=doc=>JSON.stringify(doc,null,2)+'\n';
const canonical=v=>Array.isArray(v)?`[${v.map(canonical).join(',')}]`:isObject(v)?`{${Object.keys(v).sort().map(k=>`${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}`:JSON.stringify(v);
/** The text Save writes: the opened file's own text while the document is unedited (the shipped examples are laid
 * out by hand), else documentText. */
export const savedText=(doc,source)=>typeof source==='string'&&(()=>{try{return canonical(JSON.parse(source))===canonical(doc);}catch{return false;}})()?source:documentText(doc);
/** True when a record was solved from another document than this one (the page marks it out of date). */
export const outOfDate=(record,doc)=>!!record&&canonical(record.document)!==canonical(doc);
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A frame document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`Frames runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e,path:['physics',name]};
}
export const kindOf=doc=>{try{return entryOf(doc).e.type;}catch{return null;}};
export const kindWords=kind=>words({[STATIC]:'kind_static',[MODES]:'kind_modes',[BUCKLING]:'kind_buckling',[LARGE]:'kind_large'}[kind]??kind);
export const blockOf=doc=>{const b=doc?.geometry?.frame;if(!isObject(b))fail('A frame document has a geometry.frame block.');return b;};

// -- paths: a list of keys and indices; the reader writes them as "a.b[0].c" (a key with a dot as ["a.b"])
const SIMPLE=/^[A-Za-z_][A-Za-z0-9_]*$/;
export function pathText(segs){
 let out='';
 for(const s of segs){
  if(typeof s==='number')out+=`[${s}]`;
  else if(SIMPLE.test(s))out+=(out?'.':'')+s;
  else out+=`[${JSON.stringify(s)}]`;
 }
 return out;
}
export function parsePath(text){
 const out=[],re=/\[("(?:[^"\\]|\\.)*")\]|\[(\d+)\]|\.?([^.[\]]+)/gy;let m;
 while(re.lastIndex<text.length&&(m=re.exec(text))){out.push(m[1]!==undefined?JSON.parse(m[1]):m[2]!==undefined?Number(m[2]):m[3]);}
 return out;
}
const PATTERN=/\["(?:[^"\\]|\\.)*"\]|\[\]|\*|[A-Za-z_][A-Za-z0-9_]*/g;
const compiled=new Map();
function patternSegments(pattern){
 if(!compiled.has(pattern))compiled.set(pattern,(pattern.match(PATTERN)??[]).map(t=>t==='*'?{any:'key'}:t==='[]'?{any:'index'}:{key:t.startsWith('[')?JSON.parse(t.slice(1,-1)):t}));
 return compiled.get(pattern);
}
const segMatches=(p,s)=>p.any==='key'?typeof s==='string':p.any==='index'?typeof s==='number':p.key===s;
/** The form field whose pattern matches a document path, or null (a literal key wins over ``*``). */
export function fieldOf(form,segs){
 let best=null,score=-1;
 for(const f of form.fields){
  const ps=patternSegments(f.pattern);
  if(ps.length!==segs.length||!ps.every((p,i)=>segMatches(p,segs[i])))continue;
  const s=ps.filter(p=>p.key!==undefined).length;
  if(s>score){best=f;score=s;}
 }
 return best;
}
export const quantityOf=(form,field)=>field?.quantity?form.quantities[field.quantity]??null:null;
export function getAt(doc,segs){let v=doc;for(const s of segs){if(v===null||typeof v!=='object')return undefined;v=v[s];}return v;}
/** A copy of the document with ``value`` at ``segs`` (objects made on the way; undefined removes the key). */
export function setAt(doc,segs,value){
 const out=copy(doc);let v=out;
 for(const [i,s] of segs.slice(0,-1).entries()){if(v[s]===undefined||v[s]===null)v[s]=typeof segs[i+1]==='number'?[]:{};v=v[s];}
 const last=segs[segs.length-1];
 if(value===undefined){if(Array.isArray(v))v.splice(last,1);else delete v[last];}
 else v[last]=value;
 return out;
}

// -- the text of a field and the value it is written as
/** The form field of a list's items (a node's coordinates, a section's points), or null. */
export const itemFieldOf=(form,segs)=>fieldOf(form,[...segs,0]);
/** True when a field, or the items of its list, are bare numbers: a coordinate, a count, a value without a unit. */
export const readsAsNumbers=(form,field)=>!!field&&(field.kind==='shape'||field.kind==='index'||(field.forms??[]).some(f=>f==='BC'||f==='BD')||
 quantityOf(form,field)?.unit==='1'||(field.kind==='enum'&&(field.values??[]).length>0&&field.values.every(v=>typeof v==='number')));
const isList=field=>field.kind==='structural'||((field.forms??[]).includes('SL')&&!(field.forms??[]).includes('QS'));
/** True when a field is a list of points: its items are vectors themselves. */
const isPoints=(field,item)=>field?.kind==='structural'&&item?.kind==='quantity'&&(item.forms??[]).includes('SL');
/** The item field of a list of points at a document path, or null. */
export const pointFieldOf=(form,segs)=>{const item=itemFieldOf(form,segs);return isPoints(fieldOf(form,segs),item)?item:null;};
/** The value an input's text is written as: by the field's slot kind and forms (the reader judges it next). numbers:
 * the value, or each item of a list, is a bare number (readsAsNumbers). points: a list of lists, one after each ";". */
export function valueOfText(field,text,{numbers=readsAsNumbers({quantities:{}},field),points=false}={}){
 const t=String(text??'').trim();
 const one=x=>{const v=Number(x);return numbers&&x!==''&&Number.isFinite(v)?v:x;};
 if(!field)return t;
 if(field.kind==='bool')return t==='true'?true:t==='false'?false:t;
 if(points)return t===''?[]:t.split(';').map(p=>valueOfText({forms:['SL']},p,{numbers}));
 if(isList(field))return t===''?[]:t.split(',').map(x=>one(x.trim()));
 return one(t);
}
/** The text an input shows for a value: a vector written {unit, values} reads as the list "0 kN, 0 kN, -20 kN", a list
 * of points as "0 mm, 150 mm; 0 mm, -150 mm", and an object the page has no text for as its JSON. */
export const textOfValue=v=>Array.isArray(v)?(v.length>0&&v.every(Array.isArray)?v.map(textOfValue).join('; '):v.map(textOfValue).join(', ')):
 v===undefined||v===null?'':typeof v!=='object'?String(v):
 Array.isArray(v.values)?v.values.map(x=>v.unit===undefined?textOfValue(x):`${textOfValue(x)} ${v.unit}`).join(', '):JSON.stringify(v);
/** The value typed at a document path, by the form's field there and its list items. */
export function typedValue(form,segs,text){
 const field=fieldOf(form,segs),item=field?.kind==='structural'?itemFieldOf(form,segs):null;
 return valueOfText(field,text,{numbers:readsAsNumbers(form,item??field),points:isPoints(field,item)});
}
/** The value Apply writes at a path, or undefined when the document keeps its own: nothing was typed, and the value is
 * not text where the field reads another kind (a count "4", a list written as one text), which Apply puts right. */
export function appliedValue(form,doc,segs,text){
 const now=getAt(doc,segs),next=typedValue(form,segs,text);
 if(text!==textOfValue(now))return next;
 const wrong=(a,b)=>Array.isArray(a)&&Array.isArray(b)?a.some((x,i)=>wrong(x,b[i])):typeof a==='string'&&typeof b!=='string';
 return !wrong(now,next)?undefined:Array.isArray(now)&&!now.every(x=>x===null||typeof x!=='object'||Array.isArray(x))?undefined:next;
}

// -- the structure the page adds and removes (every other check is the reader's)
const needName=(name,what)=>{if(typeof name!=='string'||!name.trim())fail(`Give the ${what} a name.`);return name.trim();};
const filled=(v,what)=>{if(v===undefined||v===null||(typeof v==='string'&&!v.trim()))fail(`Fill in ${what}.`);return v;};
function addNamed(doc,where,name,value,what){
 const n=needName(name,what),map=getAt(doc,where)??{};
 if(Object.hasOwn(map,n))fail(`There is already a ${what} named ${n}.`);
 return setAt(doc,[...where,n],value);
}
function removeNamed(doc,where,name,what){
 if(!Object.hasOwn(getAt(doc,where)??{},name))fail(`There is no ${what} named ${name}.`);
 return setAt(doc,[...where,name],undefined);
}
/**
 * One edit: {op:'set', path, value} writes the authored value (text, number or list) at a path; the structural ops
 * add or remove a node, a member, a section, a nodal or member load, a spring component, a held list or a release.
 * The value is written as given: the reader judges it at the next check.
 */
export function edit(doc,op){
 const {path:entry}=entryOf(doc);
 switch(op.op){
  case 'set':return setAt(doc,op.path,filled(op.value,pathText(op.path)));
  case 'unset':return setAt(doc,op.path,undefined);
  case 'add_node':return addNamed(doc,[...BLOCK,'nodes'],op.name,op.at.map(v=>filled(v,'each coordinate')),'node');
  case 'remove_node':return removeNamed(doc,[...BLOCK,'nodes'],op.name,'node');
  case 'add_section':return addNamed(doc,[...BLOCK,'sections'],op.name,{shape:filled(op.shape,'the shape'),...(op.values??{})},'section');
  case 'remove_section':return removeNamed(doc,[...BLOCK,'sections'],op.name,'section');
  case 'add_member':{
   const m={start:filled(op.start,'the start node'),end:filled(op.end,'the end node'),section:filled(op.section,'the section'),material:filled(op.material,'the material')};
   for(const k of ['orientation','kind','subdivision_count','released'])if(op[k]!==undefined)m[k]=op[k];
   return addNamed(doc,[...BLOCK,'members'],op.name,m,'member');
  }
  case 'remove_member':{                       // its member loads go with it: a load on a member that is not there is refused
   const out=removeNamed(doc,[...BLOCK,'members'],op.name,'member'),list=getAt(out,[...entry,'member_loads']);
   if(!Array.isArray(list))return out;
   const left=list.filter(l=>l?.member!==op.name);return left.length===list.length?out:setAt(out,[...entry,'member_loads'],left.length?left:undefined);}
  case 'add_nodal_load':{const list=getAt(doc,[...entry,'nodal_loads'])??[];return setAt(doc,[...entry,'nodal_loads',list.length],{node:filled(op.node,'the node'),...op.values});}
  case 'add_member_load':{const list=getAt(doc,[...entry,'member_loads'])??[];return setAt(doc,[...entry,'member_loads',list.length],{member:filled(op.member,'the member'),...op.values});}
  case 'remove_load':{const list=getAt(doc,[...entry,op.list])??[];if(!(op.index>=0&&op.index<list.length))fail(`There is no load ${op.index+1} in ${op.list}.`);
   const out=setAt(doc,[...entry,op.list,op.index],undefined);return (getAt(out,[...entry,op.list])??[]).length?out:setAt(out,[...entry,op.list],undefined);}
  case 'add_spring':return setAt(doc,[...entry,'springs',filled(op.node,'the node'),filled(op.component,'the component')],filled(op.value,'the stiffness'));
  case 'remove_spring':{let out=setAt(doc,[...entry,'springs',op.node,op.component],undefined);
   if(!Object.keys(getAt(out,[...entry,'springs',op.node])??{}).length)out=setAt(out,[...entry,'springs',op.node],undefined);
   if(!Object.keys(getAt(out,[...entry,'springs'])??{}).length)out=setAt(out,[...entry,'springs'],undefined);return out;}
  case 'hold':return setAt(doc,[...entry,'held',filled(op.node,'the node')],[...filled(op.components,'the held components')]);
  case 'release':{const at=[...BLOCK,'members',filled(op.member,'the member'),'released',filled(op.end,'the end')];
   const now=getAt(doc,at)??[];if(now.includes(op.component))fail(`${op.component} is already released at the ${op.end} of ${op.member}.`);
   return setAt(doc,at,[...now,filled(op.component,'the component')]);}
  default:fail(`Unknown edit ${JSON.stringify(op.op)}.`);
 }
}
/** What removing a member does: {loads: its member loads, which go with it; loose: the nodes that no member then
 * holds, those of earlier removals too, in the document's order}. The supports, springs and loads of its nodes stay. */
export function memberRemoval(doc,name){
 const members=getAt(doc,[...BLOCK,'members'])??{},m=members[name],{e}=entryOf(doc);if(!m)fail(`There is no member named ${name}.`);
 const others=Object.entries(members).filter(([n])=>n!==name).flatMap(([,x])=>[x.start,x.end]);
 return {loads:(Array.isArray(e.member_loads)?e.member_loads:[]).filter(l=>l?.member===name).length,loose:Object.keys(getAt(doc,[...BLOCK,'nodes'])??{}).filter(n=>!others.includes(n))};
}
export const applyEdits=(doc,ops)=>ops.reduce((d,op)=>edit(d,op),doc);

// -- units: the server rewrites; the page lists what to rewrite and writes the answers back
/** Every quantity text of the document: [{path, index (null or the list item), quantity, text}]. A value with an accepted
 * warning is at its ``value``; a component of {unit, values} has ``tagged`` and the text the reader makes of it. */
export function quantityTexts(form,doc){
 const out=[];
 const read=(v,path,quantity)=>{
  if(typeof v==='string')out.push({path,index:null,quantity,text:v});
  else if(Array.isArray(v))v.forEach((x,index)=>{if(typeof x==='string')out.push({path,index,quantity,text:x});});
  else if(isObject(v)&&Array.isArray(v.values)&&typeof v.unit==='string')v.values.forEach((x,index)=>out.push({path,index,quantity,text:`${x} ${v.unit}`,tagged:true}));
  else if(isObject(v)&&v.accept!==undefined)read(v.value,[...path,'value'],quantity);
 };
 const walk=(v,segs)=>{
  const f=fieldOf(form,segs);
  if(f?.quantity)read(v,segs,f.quantity);
  else if(Array.isArray(v))v.forEach((x,i)=>walk(x,[...segs,i]));
  else if(isObject(v))for(const [k,x] of Object.entries(v))walk(x,[...segs,k]);
 };
 walk(doc,[]);
 return out;
}
/** The unit menus the page offers for a document: the quantities of its texts that share an SI unit and a menu. */
export function unitGroups(form,doc){
 const groups=new Map();
 for(const t of quantityTexts(form,doc)){const q=form.quantities[t.quantity],key=`${q.unit}|${q.menu.join(',')}`;
  if(!groups.has(key))groups.set(key,{names:[],unit:q.unit,menu:[...q.menu]});const g=groups.get(key);if(!g.names.includes(t.quantity))g.names.push(t.quantity);}
 return [...groups.values()];
}
/** The convert request that writes every text of the quantities in ``group`` in ``unit``. */
export function unitRequest(form,doc,group,unit){
 const items=quantityTexts(form,doc).filter(t=>group.includes(t.quantity)&&(form.quantities[t.quantity]?.menu??[]).includes(unit));
 return {items,request:{items:items.map(t=>({text:t.text,quantity:t.quantity,unit}))}};
}
/** The document with the converted texts written back (a refused item refuses the switch in physmat's words). */
export function applyConverted(doc,items,answers){
 if(answers.length!==items.length)fail('The unit conversion answered a different number of values.');
 let out=copy(doc);
 items.forEach((t,i)=>{
  const a=answers[i];if(a.error)fail(`${pathText(t.path)}: ${a.error}`);
  if(t.index===null)out=setAt(out,t.path,a.text);
  else if(t.tagged){const at=a.text.indexOf(' '),v=getAt(out,t.path),values=[...v.values];
   values[t.index]=Number(a.text.slice(0,at));out=setAt(out,t.path,{...v,unit:a.text.slice(at+1),values});}
  else{const list=[...getAt(out,t.path)];list[t.index]=a.text;out=setAt(out,t.path,list);}
 });
 return out;
}

// -- the fields the page shows, by tree group (layout only: which document paths go where)
export const GROUPS=Object.freeze(['document','nodes','sections','members','supports','loads','study','units']);
/** The concrete document paths a tree group shows, in order. */
export function fieldPaths(doc,group){
 const b=blockOf(doc),{e,path:E}=entryOf(doc),out=[];
 const each=(base,obj)=>{for(const k of Object.keys(obj??{}))out.push([...base,k]);};
 if(group==='nodes')each([...BLOCK,'nodes'],b.nodes);
 else if(group==='sections')for(const [n,s] of Object.entries(b.sections??{}))each([...BLOCK,'sections',n],s);
 else if(group==='members')for(const [n,m] of Object.entries(b.members??{})){for(const k of Object.keys(m))if(k!=='released')out.push([...BLOCK,'members',n,k]);
  for(const end of ['start','end'])if(m.released?.[end])out.push([...BLOCK,'members',n,'released',end]);}
 else if(group==='supports'){each([...E,'held'],e.held);for(const [n,s] of Object.entries(e.springs??{}))each([...E,'springs',n],s);for(const [n,s] of Object.entries(e.prescribed??{}))each([...E,'prescribed',n],s);}
 else if(group==='loads'){(e.nodal_loads??[]).forEach((l,i)=>each([...E,'nodal_loads',i],l));(e.member_loads??[]).forEach((l,i)=>each([...E,'member_loads',i],l));
  if(e.gravitational_acceleration!==undefined)out.push([...E,'gravitational_acceleration']);}
 else if(group==='study'){out.push([...BLOCK,'length_unit']);if(b.subdivision_count!==undefined)out.push([...BLOCK,'subdivision_count']);
  for(const k of ['mode_count','station_count','torsional_buckling'])if(e[k]!==undefined)out.push([...E,k]);}
 return out;
}
/** The objects a group shows a heading for: a refusal of a whole object, or of a key it lacks, is shown there. */
export function anchorPaths(doc,group){
 const b=blockOf(doc),{e,path:E}=entryOf(doc);
 if(group==='nodes')return [[...BLOCK,'nodes']];
 if(group==='sections')return [[...BLOCK,'sections'],...Object.keys(b.sections??{}).map(n=>[...BLOCK,'sections',n])];
 if(group==='members')return [[...BLOCK,'members'],...Object.keys(b.members??{}).flatMap(n=>[[...BLOCK,'members',n],[...BLOCK,'members',n,'released']])];
 if(group==='supports')return [[...E,'held'],[...E,'springs'],...Object.keys(e.springs??{}).map(n=>[...E,'springs',n]),[...E,'prescribed'],...Object.keys(e.prescribed??{}).map(n=>[...E,'prescribed',n])];
 if(group==='loads')return [[...E,'nodal_loads'],...(e.nodal_loads??[]).map((_,i)=>[...E,'nodal_loads',i]),[...E,'member_loads'],...(e.member_loads??[]).map((_,i)=>[...E,'member_loads',i])];
 if(group==='study')return [E,BLOCK];
 return [];
}
/** Every path the page shows a field or a heading for (as text). */
export const shownPaths=doc=>GROUPS.flatMap(g=>g==='units'||g==='document'?[]:[...anchorPaths(doc,g),...fieldPaths(doc,g)].map(pathText));
/** The tree group that holds a path (a refusal's row): the group whose shown path is the longest prefix of it. */
export function groupOfPath(doc,segs){
 const t=pathText(segs);let best='document',length=-1;
 for(const g of GROUPS){if(g==='units'||g==='document')continue;
  for(const q of [...anchorPaths(doc,g),...fieldPaths(doc,g)]){const p=pathText(q);if((t===p||t.startsWith(p+'.')||t.startsWith(p+'['))&&p.length>length){best=g;length=p.length;}}}
 return best;
}

// -- refusals: shown at the field the reader's path names (its nearest shown ancestor)
export function fieldForRefusal(path,shownPaths){
 if(!path)return null;
 const segs=parsePath(path),have=new Set(shownPaths);
 for(let n=segs.length;n>0;n--){const p=pathText(segs.slice(0,n));if(have.has(p))return p;}
 return null;
}

// -- records
const B64=globalThis.Buffer?(s=>new Uint8Array(globalThis.Buffer.from(s,'base64'))):(s=>{const t=atob(s),n=t.length,out=new Uint8Array(n);for(let i=0;i<n;i++)out[i]=t.charCodeAt(i);return out;});
export function fromB64(s,Type){const bytes=B64(s);return new Type(bytes.buffer,bytes.byteOffset,bytes.byteLength/Type.BYTES_PER_ELEMENT);}
export const isRecord=r=>isObject(r)&&r.result===RECORD&&TYPES.includes(r.kind);
/** A record's arrays as typed arrays (flat, row-major, with their shapes). */
export function decodeModel(model){
 const nodes=fromB64(model.nodes,Float64Array),ends=fromB64(model.member_ends,Int32Array),axes=fromB64(model.axes,Float64Array);
 const out={nodes,ends,axes,nodeNames:model.node_names,memberNames:model.member_names,docNodes:model.doc_nodes,parts:model.parts,sections:model.sections,member_sections:model.member_sections};
 if(model.connectivity){out.connectivity=fromB64(model.connectivity,Int32Array);out.memberOf=fromB64(model.member_of_element,Int32Array);out.part=fromB64(model.element_part,Int32Array);}
 return out;
}
const decoded=new WeakMap();
/** A record's arrays as typed arrays, decoded once per record. */
export function decode(record){
 if(decoded.has(record))return decoded.get(record);
 const out=decodeRecord(record);decoded.set(record,out);return out;
}
function decodeRecord(record){
 if(!isRecord(record))fail(`This is not a ${RECORD} record.`);
 const out={kind:record.kind,values:record.values,model:decodeModel(record.model),loads:record.loads};
 if(record.stations){
  out.stations={count:record.stations.count};
  for(const [k,v] of Object.entries(record.stations))if(k!=='count')out.stations[k]={shape:v.shape,values:fromB64(v.values,Float64Array)};
  out.nodal=Object.fromEntries(Object.entries(record.nodal).map(([k,v])=>[k,fromB64(v,Float64Array)]));
 }
 if(record.modes){
  const m=record.modes;out.modes={name:m.factor_name,count:m.count,factor:fromB64(m.factor,Float64Array)};
  for(const [k,v] of Object.entries(m))if(!['factor_name','count','factor'].includes(k))out.modes[k]=fromB64(v,k.endsWith('displacement')||k.endsWith('rotation')?Float32Array:Float64Array);
 }
 return out;
}

// -- geometry
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const norm=a=>Math.hypot(a[0],a[1],a[2]);
export const nodeAt=(dec,a)=>[dec.model.nodes[3*a],dec.model.nodes[3*a+1],dec.model.nodes[3*a+2]];
/** Local axis r (0 x̂, 1 ŷ, 2 ẑ) of document member k: row r of its frame. */
export const axisOf=(dec,k,r)=>{const a=dec.model.axes;return [a[9*k+3*r],a[9*k+3*r+1],a[9*k+3*r+2]];};
export function extentOf(nodes){
 let lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<nodes.length;i+=3)for(let c=0;c<3;c++){lo[c]=Math.min(lo[c],nodes[i+c]);hi[c]=Math.max(hi[c],nodes[i+c]);}
 return Math.max(norm(sub(hi,lo)),1e-300);
}
/** The galerkin members of a record: start node, document member, part k of n. */
export function element(dec,i){
 const m=dec.model;return {start:m.connectivity[2*i],end:m.connectivity[2*i+1],member:m.memberOf[i],part:m.part[2*i],parts:m.part[2*i+1]};
}
const elementCount=dec=>dec.model.memberOf.length;
/** The base point of station k of galerkin member i: its start node plus position along the member's x̂. */
export function stationPoint(dec,i,k){
 const e=element(dec,i),x=axisOf(dec,e.member,0),s=dec.stations.position.values[i*dec.stations.count+k],p=nodeAt(dec,e.start);
 return [p[0]+s*x[0],p[1]+s*x[1],p[2]+s*x[2]];
}
/** The distance of station k of galerkin member i from its document member's start. */
export function distanceOf(dec,i,k){
 const e=element(dec,i),start=nodeAt(dec,dec.model.ends[2*e.member]);
 return norm(sub(nodeAt(dec,e.start),start))+dec.stations.position.values[i*dec.stations.count+k];
}
/** A station array's value (component null: a scalar array). */
export function stationValue(dec,array,component,i,k){
 const a=dec.stations[array],S=dec.stations.count;
 return component===null?a.values[i*S+k]:a.values[(i*S+k)*a.shape[2]+component];
}
export function peakOf(dec,array,component){
 let peak=0;const n=elementCount(dec),S=dec.stations.count;
 for(let i=0;i<n;i++)for(let k=0;k<S;k++)peak=Math.max(peak,Math.abs(stationValue(dec,array,component,i,k)));
 return peak;
}
/** A diagram's geometry: for each station its base point and its tip (base + value × scale × the local axis), as
 * flat Float64Arrays, and the polyline index ranges per galerkin member. */
export function diagramGeometry(dec,diagram,scale){
 const n=elementCount(dec),S=dec.stations.count,base=new Float64Array(3*n*S),tip=new Float64Array(3*n*S),values=new Float64Array(n*S);
 for(let i=0;i<n;i++){
  const ax=axisOf(dec,element(dec,i).member,diagram.axis);
  for(let k=0;k<S;k++){
   const p=stationPoint(dec,i,k),v=stationValue(dec,diagram.array,diagram.component,i,k),j=i*S+k;
   values[j]=v;for(let c=0;c<3;c++){base[3*j+c]=p[c];tip[3*j+c]=p[c]+v*scale*ax[c];}
  }
 }
 return {base,tip,values,stations:S,members:n,scale};
}
/** The deformed stations: x + scale × u from station_displacement. */
export function deformedGeometry(dec,scale){
 const n=elementCount(dec),S=dec.stations.count,out=new Float64Array(3*n*S),u=dec.stations.station_displacement.values;
 for(let i=0;i<n;i++)for(let k=0;k<S;k++){const p=stationPoint(dec,i,k),j=i*S+k;for(let c=0;c<3;c++)out[3*j+c]=p[c]+scale*u[3*j+c];}
 return out;
}
export function deformedPeak(dec){const u=dec.stations.station_displacement.values;let p=0;for(let j=0;j<u.length;j+=3)p=Math.max(p,Math.hypot(u[j],u[j+1],u[j+2]));return p;}
/** A mode's nodal shape: x + scale × φ (float32 vectors, drawn only), and its largest translation. */
export function modeGeometry(dec,mode,scale){
 const key=dec.kind===MODES?'mode_displacement':'buckling_displacement',phi=dec.modes[key],N=dec.model.nodes.length/3,out=new Float64Array(3*N);
 for(let a=0;a<N;a++)for(let c=0;c<3;c++)out[3*a+c]=dec.model.nodes[3*a+c]+scale*phi[(mode*N+a)*3+c];
 return out;
}

// -- loads (SI, global axes, from the check or the record): arrows of |load| × the stated scale
export function loadPoint(dec,k,distance){const s=nodeAt(dec,dec.model.ends[2*k]),x=axisOf(dec,k,0);return [s[0]+distance*x[0],s[1]+distance*x[1],s[2]+distance*x[2]];}
/** Arrows of the point loads (nodal, inside a member) and gravity: forces and moments on their own scales (N and N m
 * per m of arrow). Line loads are drawn by lineLoadGlyphs. */
export function loadArrows(dec,scales){
 const L=dec.loads,out=[];if(!L)return out;
 const arrow=(at,value,what,source,scale)=>{const len=norm(value);if(len>0)out.push({at,value,what,source,length:len*scale,scale});};
 for(const [j,n] of L.nodal.entries())arrow(nodeAt(dec,n.node),n.value,n.what,{list:'nodal',index:j},n.what==='force'?scales.force:scales.moment);
 for(const [j,p] of L.points.entries())arrow(loadPoint(dec,p.member,p.distance),p.value,p.what,{list:'points',index:j,member:p.member},p.what==='force'?scales.force:scales.moment);
 if(L.gravity){const N=dec.model.nodes.length/3,c=[0,0,0];for(let a=0;a<N;a++)for(let q=0;q<3;q++)c[q]+=dec.model.nodes[3*a+q]/N;
  arrow(c,L.gravity,'gravity',{list:'gravity',index:0},DRAWN_FRACTION*extentOf(dec.model.nodes)/norm(L.gravity));}
 return out;
}
// -- glyphs of releases, springs and line loads (sizes from the model's extent, the same at every zoom)
/** The glyph size h: a fixed fraction of the model's extent. */
export const GLYPH_FRACTION=0.025;
export const glyphSize=dec=>GLYPH_FRACTION*extentOf(dec.model.nodes);
const axpy=(p,t,e)=>[p[0]+t*e[0],p[1]+t*e[1],p[2]+t*e[2]];
const E3=[[1,0,0],[0,1,0],[0,0,1]];
const memberLength=(dec,k)=>norm(sub(nodeAt(dec,dec.model.ends[2*k+1]),nodeAt(dec,dec.model.ends[2*k])));
const entryOfDoc=doc=>{const p=doc?.physics;if(!isObject(p))return {};const v=Object.values(p)[0];return isObject(v)?v:{};};
/** A ring of radius r about centre in the plane of a and b (24 segments, as line-segment pairs). */
const RING_COS=Array.from({length:25},(_,t)=>Math.cos(2*Math.PI*t/24)),RING_SIN=Array.from({length:25},(_,t)=>Math.sin(2*Math.PI*t/24));
function ring(centre,a,b,r){const out=new Float64Array(24*6);let o=0;
 for(let t=0;t<24;t++)for(const v of [t,t+1]){const c=r*RING_COS[v],s=r*RING_SIN[v];for(let q=0;q<3;q++)out[o++]=centre[q]+c*a[q]+s*b[q];}
 return out;}
/** points [p0, p1, ...] as line-segment pairs in a Float64Array */
function polyline(points){const out=new Float64Array(6*(points.length-1));let o=0;
 for(let t=0;t+1<points.length;t++){const p=points[t],q=points[t+1];out[o++]=p[0];out[o++]=p[1];out[o++]=p[2];out[o++]=q[0];out[o++]=q[1];out[o++]=q[2];}
 return out;}
const glyphMemo=new WeakMap();
/** releaseGlyphs and springGlyphs of (dec, doc), built once per pair (the legend, the drawing and the rows share them) */
function supportGlyphs(dec,doc){
 let m=glyphMemo.get(dec);if(m&&m.doc===doc)return m;
 m={doc,releases:releaseGlyphsOf(dec,doc),springs:springGlyphsOf(dec,doc)};glyphMemo.set(dec,m);return m;
}
export const releaseGlyphs=(dec,doc)=>supportGlyphs(dec,doc).releases;
export const springGlyphs=(dec,doc)=>supportGlyphs(dec,doc).springs;
/** The releases of a document as drawn: per (member, end, component) a marker inside the member end.
 * rx, ry, rz: a ring of radius h/2 normal to the member's local axis (x̂, ŷ, ẑ); ux: two strokes along ŷ. */
function releaseGlyphsOf(dec,doc){
 const out=[],h=glyphSize(dec),members=doc?.geometry?.frame?.members??{};
 for(const [k,name] of dec.model.memberNames.entries()){const rel=members[name]?.released;if(!isObject(rel))continue;
  const L=memberLength(dec,k),d=Math.min(0.08*L,2*h),x=axisOf(dec,k,0);
  for(const [end,s] of [['start',1],['end',-1]]){const comps=RELEASABLE.filter(c=>(rel[end]??[]).includes(c));
   const at=nodeAt(dec,dec.model.ends[2*k+(end==='end'?1:0)]);
   comps.forEach((c,j)=>{const centre=axpy(at,s*(d+0.6*h*j),x);
    if(c==='ux'){const y=axisOf(dec,k,1),segs=[];for(const o of [-0.15*h,0.15*h]){const m=axpy(centre,o,x);segs.push(...axpy(m,-h/2,y),...axpy(m,h/2,y));}
     out.push({member:k,name,end,component:c,centre,normal:x,direction:y,segments:segs});}
    else{const r=RELEASABLE.indexOf(c)-1,n=axisOf(dec,k,r),a=axisOf(dec,k,(r+1)%3),b=axisOf(dec,k,(r+2)%3);
     out.push({member:k,name,end,component:c,centre,normal:n,segments:ring(centre,a,b,h/2)});}});}}
 return out;
}
/** The springs of a document as drawn, in global axes: ux, uy, uz a zigzag of 6 teeth from the node to node − 2h·e_c
 * (amplitude h/3, in the plane of e_c and the next global axis); rx, ry, rz a coil of two turns about e_c centred at
 * the node (radius h/2, pitch h/4). The stiffness text is the document's own. */
function springGlyphsOf(dec,doc){
 const out=[],h=glyphSize(dec),springs=entryOfDoc(doc).springs??{};
 for(const [node,comps] of Object.entries(springs)){const a=dec.model.nodeNames.indexOf(node);if(a<0||!isObject(comps))continue;const at=nodeAt(dec,a);
  for(const c of COMPONENTS){if(!(c in comps))continue;const i=COMPONENTS.indexOf(c)%3,e=E3[i],side=E3[(i+1)%3],third=E3[(i+2)%3],pts=[];
   if(c[0]==='u'){for(let t=0;t<=12;t++){const amp=t===0||t===12?0:(t%2?1:-1)*h/3;pts.push(axpy(axpy(at,-2*h*t/12,e),amp,side));}}
   else{const turns=2,n=48,p=h/4;for(let t=0;t<=n;t++){const u=2*Math.PI*turns*t/n;pts.push(axpy(axpy(axpy(at,(h/2)*Math.cos(u),side),(h/2)*Math.sin(u),third),p*(u/(2*Math.PI)-turns/2),e));}}
   out.push({node:a,name:node,component:c,at,axis:e,text:String(comps[c]),segments:polyline(pts)});}}
 return out;
}
/** The line loads as drawn: n = max(2, 1 + ceil(8 (to − from) / L)) arrows evenly spaced on [from, to] with the
 * linear value q(t) (whole-member loads: from 0 to L, qa = qb), the envelope through the arrow tails and the base line
 * along the member over [from, to] only. Arrow length |q| × the line scale. */
export function lineLoadGlyphs(dec,scales){
 const L=dec.loads,out=[];if(!L)return out;
 const glyph=(k,load,list,index,f0,f1,qa,qb)=>{const len=memberLength(dec,k),n=Math.max(2,1+Math.ceil(8*(f1-f0)/len)),arrows=[],envelope=[];
  for(let j=0;j<n;j++){const t=f0+(f1-f0)*j/(n-1),w=(t-f0)/(f1-f0),q=[0,1,2].map(c=>qa[c]+(qb[c]-qa[c])*w),at=loadPoint(dec,k,t);
   arrows.push({t,at,value:q,what:'line',length:norm(q)*scales.line,scale:scales.line,source:{list,index}});envelope.push(axpy(at,-scales.line,q));}
  out.push({member:k,load,list,index,from:f0,to:f1,start:qa,end:qb,arrows,envelope,base:[loadPoint(dec,k,f0),loadPoint(dec,k,f1)]});};
 for(const [j,s] of L.segments.entries())glyph(s.member,s.load,'segments',j,s.from,s.to,s.start,s.end);
 for(const [j,l] of L.lines.entries())glyph(l.member,l.load,'lines',j,0,memberLength(dec,l.member),l.value,l.value);
 return out;
}
/** The legend of the arrow scales: one scale per kind, with its unit. */
export function arrowLegend(scales){
 const out=[];for(const [kind,unit] of [['force','N'],['moment','N m'],['line','N/m']])if(scales[kind])out.push({kind,unit,scale:scales[kind],text:scaleWords('diagram',scales[kind],unit)});
 return out;
}
const vecText=(v,unit)=>`(${v.map(shown).join(', ')}) ${unit}`;
/** The same facts as text (keyboard, screen reader): one row per document member with releases or member loads, one
 * per node with springs. */
export function drawnRows(dec,doc){
 const rows=[],byMember=new Map(),put=(k,text)=>{if(!byMember.has(k))byMember.set(k,[]);byMember.get(k).push(text);};
 for(const g of releaseGlyphs(dec,doc))put(g.member,words('row_release',{end:words(g.end),component:g.component}));
 const L=dec.loads,docLoads=entryOfDoc(doc).member_loads??[];
 const axesOf=i=>words(docLoads[i]?.axes==='local'?'local_axes_given':'global_axes_given');
 if(L){for(const p of L.points)put(p.member,words(p.what==='force'?'row_point_force':'row_point_moment',{at:shown(p.distance),value:vecText(p.value,p.what==='force'?'N':'N m'),axes:axesOf(p.load)}));
  for(const s of L.segments)put(s.member,words('row_segment',{from:shown(s.from),to:shown(s.to),start:vecText(s.start,'N/m'),end:vecText(s.end,'N/m'),axes:axesOf(s.load)}));
  for(const l of L.lines)put(l.member,words('row_line',{value:vecText(l.value,'N/m'),axes:axesOf(l.load)}));}
 for(const [k,texts] of [...byMember.entries()].sort((a,b)=>a[0]-b[0]))rows.push({what:'member',index:k,name:dec.model.memberNames[k],texts});
 const byNode=new Map();for(const g of springGlyphs(dec,doc)){if(!byNode.has(g.node))byNode.set(g.node,[]);byNode.get(g.node).push(words('row_spring',{component:g.component,value:g.text}));}
 for(const [a,texts] of [...byNode.entries()].sort((x,y)=>x[0]-y[0]))rows.push({what:'node',index:a,name:dec.model.nodeNames[a],texts});
 return rows;
}
/** Every point-load position on the diagrams, with the station spacing it is read against. */
export function jumpMarkers(dec){
 const L=dec.loads;if(!L||!L.spacing)return [];
 return L.points.map(p=>({member:p.member,load:p.load,at:loadPoint(dec,p.member,p.distance),distance:p.distance,
  spacing:L.spacing[p.member],text:words('jump',{spacing:shown(L.spacing[p.member])})}));
}
/** The information lines of a check: I-* and W-* items at their node, and a one-part member of a modes or buckling document. */
export function informationLines(check){
 const out=(check.information??[]).map(i=>({path:i.path,code:i.code,text:i.message}));
 for(const m of check.one_part_members??[])out.push({path:pathText([...BLOCK,'members',m]),code:'one-part',text:words('one_part',{member:m,parts:RECOMMENDED_PARTS})});
 return out;
}

// -- the shown numbers: each row names the record value it shows ({at: record path}), so the test can check it
const vec=(path,unit)=>({path,unit});
export function shownValues(record){
 const v=record.values,rows=[];
 const one=(label,value,unit,at)=>rows.push({label,text:shownUnit(value,unit),value,at});
 if(record.kind===STATIC){
  one(words('strain_energy'),v.strain_energy.value,v.strain_energy.unit,['values','strain_energy','value']);
  one(words('maximum_displacement'),v.maximum_displacement.value,v.maximum_displacement.unit,['values','maximum_displacement','value']);
  one(words('equilibrium')+' · '+words('force'),v.equilibrium_residual.force,'',['values','equilibrium_residual','force']);
  one(words('equilibrium')+' · '+words('moment'),v.equilibrium_residual.moment,'',['values','equilibrium_residual','moment']);
 }
 return rows.map(r=>({...r,text:r.text.trimEnd()}));
}
function tagged(t){return {values:t.values??t.value,unit:t.unit};}
/** Reactions and spring forces per node: [{node, what, texts[3], at}] from the summary's tagged arrays. */
export function nodeRows(record){
 const out=[];
 for(const [table,key] of [['reactions','reactions'],['springs','springs']])for(const [node,r] of Object.entries(record.values[key]??{}))
  for(const what of ['force','moment']){const t=tagged(r[what]);out.push({table,node,what,unit:t.unit,texts:t.values.map(x=>shown(x)),at:['values',key,node,what]});}
 return out;
}
/** End forces per document member from the station arrays: the first station of its first part and the last of its
 * last part (N, Vy, Vz, T, My, Mz). */
export function endRows(dec){
 const out=[],S=dec.stations.count,n=elementCount(dec),first=new Map(),last=new Map();
 for(let i=0;i<n;i++){const k=dec.model.memberOf[i];if(!first.has(k))first.set(k,i);last.set(k,i);}
 for(const [k,name] of dec.model.memberNames.entries())for(const [end,i,s] of [['start',first.get(k),0],['end',last.get(k),S-1]]){
  const values=DIAGRAMS.map(d=>stationValue(dec,d.array,d.component,i,s));
  out.push({member:name,end,values,texts:values.map(shown),element:i,station:s});
 }
 return out;
}
export function stressRows(record){
 const v=record.values,out=[];
 for(const name of record.model.member_names){
  const s=v.maximum_normal_stress?.[name];
  out.push(s?{member:name,text:shownUnit(s.value.value,s.value.unit),at:shownUnit(s.position.value,s.position.unit),point:s.section_point,value:s.value.value,position:s.position.value}
   :{member:name,text:words('not_available'),value:null});
 }
 return out;
}
export function modeRows(dec){
 if(!dec.modes)return [];
 const m=dec.modes,out=[];
 for(let j=0;j<m.count;j++){
  const row={mode:j+1,factor:m.factor[j],text:dec.kind===MODES?shownUnit(m.factor[j],'Hz'):shown(m.factor[j])};
  if(m.modal_mass)row.mass=shownUnit(m.modal_mass[j],'kg');
  row.torsion=shown(m.torsion_energy_fraction[j]);out.push(row);
 }
 return out;
}
/** The probe: the station nearest to a point on galerkin member i (distance along it, metres), with its words. */
export function probe(dec,diagram,i,along){
 const S=dec.stations.count;let best=0,gap=Infinity;
 for(let k=0;k<S;k++){const d=Math.abs(dec.stations.position.values[i*S+k]-along);if(d<gap){gap=d;best=k;}}
 const e=element(dec,i),v=stationValue(dec,diagram.array,diagram.component,i,best),distance=distanceOf(dec,i,best);
 return {element:i,station:best,value:v,distance,member:dec.model.memberNames[e.member],part:e.part,parts:e.parts,
  text:words('probe_line',{member:dec.model.memberNames[e.member],part:e.part,parts:e.parts,distance:shown(distance),value:shownUnit(v,diagram.unit)})};
}
/** A stated scale: '× s' for shapes; per kN or kN m (metres of drawing per 1000 N or N m) for diagrams and arrows. */
export const KILO_UNIT=Object.freeze({'N':'kN','N m':'kN m','N/m':'kN/m'});
export const scaleWords=(kind,scale,unit)=>kind==='deformed'?words('scale_deformed',{scale:shown(scale)}):words('scale_diagram',{unit:KILO_UNIT[unit]??unit,length:shown(scale*(unit in KILO_UNIT?1000:1))});
/** The stated scales of a drawing and the numbers they are drawn with. */
export function scalesOf(dec){
 const extent=extentOf(dec.model.nodes),out={extent};
 if(dec.stations){out.deformed=autoScale(deformedPeak(dec),extent);for(const d of DIAGRAMS)out[d.id]=autoScale(peakOf(dec,d.array,d.component),extent);}
 const L=dec.loads;
 if(L){let f=0,m=0,q=0;
  for(const x of [...L.nodal,...L.points])(x.what==='force'?(v=>f=Math.max(f,v)):(v=>m=Math.max(m,v)))(norm(x.value));
  for(const s of L.segments)q=Math.max(q,norm(s.start),norm(s.end));for(const l of L.lines)q=Math.max(q,norm(l.value));
  out.force=autoScale(f,extent);out.moment=autoScale(m,extent);out.line=autoScale(q,extent);}
 return out;
}
