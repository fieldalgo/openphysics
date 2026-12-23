// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 3D frames: the documents it edits (mechanics.frame3d, mechanics.frame_modes3d, mechanics.frame_buckling3d and the
// load paths of mechanics.frame_large_displacement3d), the records it draws (studio-frame-run-v1, written by
// frame_runs.py) and its words. A load path's record is drawn as a load-displacement chart (λ against one displacement
// component of one node, in the document's length unit: the record's SI value over length_unit.metres), the shape at a
// chosen state (x + s u, members straight between galerkin nodes), its critical points, warnings and stop.
//
// No second set of rules: the fields come from the form description the server builds from the slot table
// (GET /api/form/{type}); the page checks only that a field is filled and the structure of what it adds or removes
// (a node, a member, a section, a load, a spring, a release); every other verdict is the reader's, through
// POST /api/frame/check. A unit switch asks the server to rewrite the texts (POST /api/form/convert). Every number the
// page shows is a record value written with toPrecision(DIGITS); every drawn length is a record value times a stated
// scale. The document text is JSON.stringify(doc, null, 2) and a final newline, the layout of the shipped examples.

export const RECORD='studio-frame-run-v1';
export const STATIC='mechanics.frame3d',MODES='mechanics.frame_modes3d',BUCKLING='mechanics.frame_buckling3d';
export const LARGE='mechanics.frame_large_displacement3d';
export const TYPES=Object.freeze([STATIC,MODES,BUCKLING,LARGE]);
export const BLOCK=['geometry','frame'];
export const COMPONENTS=Object.freeze(['ux','uy','uz','rx','ry','rz']);
export const RELEASABLE=Object.freeze(['ux','rx','ry','rz']);
export const EXAMPLES=Object.freeze(['frame_portal_lateral_load','frame_cantilever_tip_load','frame_beam_modes','frame_column_buckling']);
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
  run:'Run',running:'Running…',cancel:'Cancel',check:'Check',kind_static:'Static',kind_modes:'Modes',kind_buckling:'Buckling',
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
  start:'start',end:'end',axes:'Local axes',sections_drawn:'Sections',
  rows_note:'End forces of {shown} of {total} member ends; the largest normal stress of the same members.',member_filter:'Members containing',show_all:'Show all rows',
  run_elsewhere:'The run of {title} ended after another document was opened; its result was not kept.',
  drawn_items:'Drawn on the model',drawn_rows_note:'The first {shown} of {total} rows.',legend_release:'release',legend_spring:'spring',legend_envelope:'line load (envelope)',
  row_release:'{end}: {component} released',row_spring:'spring {component} {value}',
  row_point_force:'point force at {at} m: {value}, {axes}',row_point_moment:'point moment at {at} m: {value}, {axes}',
  row_segment:'line load from {from} m to {to} m: {start} to {end}, {axes}',row_line:'line load over the member: {value}, {axes}',
  local_axes_given:'given in local axes, drawn in global',global_axes_given:'global axes',
  kind_path:'Load path',path:'Path',arc_norm:'in the engine\'s scaled displacement norm (rotations × mean member length)',
  set_control:'Control',stop_displacement:'Stop at a displacement',nodal_only:'This kind takes nodal loads only.',
  chart:'Load-displacement path',chart_x:'{component} at {node} ({unit})',chart_node:'Node',chart_component:'Component',
  full_load:'full load (λ = 1)',limit_label:'limit λ = {value}',bifurcation_label:'bifurcation λ = {value}',
  arc_only:'critical points are placed under arc length only',critical_search:'critical points: {search}',
  first_yield:'first yield',stopped_mark:'stopped',step:'State',
  state_text:'state {k} of {last}: λ = {lambda}, {component} = {u} {unit}',
  step_row:'State {k} of {last}: λ = {lambda}; {component} at {node} = {u} {unit}; largest |u| = {max} {unit} at node {at}; σ max = {sigma}',
  critical_after:'a critical point lies after this state: {kind}, λ = {lambda}',
  shape:'Shape at the state',true_scale:'true displacement (× 1)',shape_scale:'displacement × {scale}',
  straight:'Members are drawn straight between galerkin nodes; the shape between them is not computed.',
  scale_positive:'The scale is a number above 0.',
  critical_table:'Critical points',col_kind:'kind',col_after:'after state',col_refined:'refined',col_largest:'largest |u|',col_node:'node',
  kind_limit:'limit',kind_bifurcation:'bifurcation',notes:'Notes',fibre:'Largest fibre stress',
  fibre_row:'{value} at state {state} (λ = {lambda}), member {member}, node {node} (member {end}), section point {point}',
  fibre_na:'not available: no section points in {members}',
  path_table:'Path',control:'Control',states:'States',last_lambda:'Last load factor',full_reached:'Full load reached',
  max_last:'Largest |u| at the last state',yes:'yes',no:'no',control_load:'load',control_arc_length:'arc length',
  warnings:'Warnings',warnings_none:'No warnings.',
  stopped_line1:'The path stopped at λ = {lambda} (state {state}).',stopped_line2:'It was going to: {target}',
  stopped_line3:'Reason: {reason}',run_stopped:'Run {n} stopped: {states} states kept.',
  target_load_factor:'λ = {value}',target_stop_load_factor:'stop_load_factor {value}',
  target_stop_displacement:'{component} = {value} {unit} at node {node}',target_max_steps:'max_steps {value}',
  elapsed:'{seconds} s elapsed',elapsed_estimate:'{seconds} s elapsed; estimated {estimate} (measured on one machine; a path near limit points takes more iterations)',
  path_estimate:'{members} galerkin members, up to {states} states; solving takes {time} (estimated from runs on one machine; a path near limit points takes more iterations).',
  no_live:'While the path runs, only the elapsed time is shown; Cancel keeps nothing.'}),
 ko:Object.freeze({app:'3D 골조',card_status:'골조와 트러스 · 부재력, 모드, 좌굴',
  card_description:'3D 골조를 만들거나 열고 하중을 준 뒤 실행해 단면력도나 모드를 읽습니다.',
  card_scope:'곧은 보와 트러스 부재 · 정적, 모드, 좌굴 · 부재 안 하중, 스프링',
  open_example:'예제 열기',open_file:'문서 열기',save_document:'문서 저장',save_session:'세션 저장',open_session:'세션 열기',
  run:'실행',running:'실행 중…',cancel:'취소',check:'확인',kind_static:'정적',kind_modes:'모드',kind_buckling:'좌굴',
  nodes:'절점',members:'부재',sections:'단면',loads:'하중',held:'고정',springs:'스프링',releases:'해제',
  add_node:'절점 추가',add_member:'부재 추가',add_section:'단면 추가',add_nodal_load:'절점 하중 추가',add_member_load:'부재 하중 추가',
  add_spring:'스프링 추가',remove:'삭제',name:'이름',unit:'단위',out_of_date:'이 실행 뒤에 문서가 바뀌었습니다. 다시 실행하세요.',
  deformed:'변형 모양',diagram:'단면력도',scale:'배율',scale_deformed:'× {scale}',scale_diagram:'1 {unit} = {length} m',
  scale_force:'1 kN = {length} m',scale_moment:'1 kN m = {length} m',scale_line:'1 kN/m = {length} m',
  polyline:'단면력도와 모양은 지점을 잇는 꺾은선입니다. 지점 사이에서는 계산하지 않습니다.',
  jump:'이 하중에서 값이 뜁니다. 지점 간격은 {spacing} m입니다',
  after_load:'집중 하중 위의 지점 값은 하중 뒤의 값입니다.',
  one_part:'부재 {member}는 한 조각으로 풀려 자신의 휨 모드를 담지 못합니다. 조각을 {parts}개 이상 주세요(subdivision_count).',
  reactions:'반력',spring_forces:'스프링 힘',end_forces:'끝단력',stresses:'가장 큰 수직 응력',not_available:'없음',
  summary:'요약',strain_energy:'변형 에너지',maximum_displacement:'가장 큰 변위',equilibrium:'평형 잔차',
  force:'힘',moment:'모멘트',frequency:'진동수',load_factor:'하중 배수',modal_mass:'모드 질량',torsion_fraction:'비틀림 에너지 비율',
  mode:'모드',probe:'부재를 가리키면 가장 가까운 지점의 값을 읽습니다.',probe_line:'{member}, {parts}조각 중 {part}번째, 시작에서 {distance} m 지점: {value}(지점 값이며, 지점 사이는 계산하지 않습니다)',
  estimate:'galerkin 부재 {members}개. 푸는 데 {time} 걸립니다(한 기계에서 잰 실행으로 어림).',
  time_under:'1초 안',time_about:'약 {seconds}초',
  too_many:'galerkin 부재 {members}개: Studio는 최대 {max}개를 실행합니다.',information:'알림',
  start:'시작',end:'끝',axes:'국소 축',sections_drawn:'단면',
  rows_note:'부재 끝 {total}개 중 {shown}개의 끝단력과, 같은 부재의 가장 큰 수직 응력입니다.',member_filter:'다음을 포함하는 부재',show_all:'모든 행 보기',
  run_elsewhere:'다른 문서를 연 뒤에 {title}의 실행이 끝났습니다. 그 결과는 남기지 않았습니다.',
  drawn_items:'모델에 그린 것',drawn_rows_note:'{total}행 중 처음 {shown}행입니다.',legend_release:'해제',legend_spring:'스프링',legend_envelope:'선하중(포락선)',
  row_release:'{end}: {component} 해제',row_spring:'스프링 {component} {value}',
  row_point_force:'{at} m의 집중 힘: {value}, {axes}',row_point_moment:'{at} m의 집중 모멘트: {value}, {axes}',
  row_segment:'{from} m에서 {to} m까지 선하중: {start}에서 {end}, {axes}',row_line:'부재 전체 선하중: {value}, {axes}',
  local_axes_given:'국소 축으로 주고 전역 축으로 그림',global_axes_given:'전역 축',
  kind_path:'하중 경로',path:'경로',arc_norm:'엔진의 척도 변위 노름 기준(회전 × 평균 부재 길이)',
  set_control:'제어',stop_displacement:'변위에서 멈춤',nodal_only:'이 종류는 절점 하중만 받습니다.',
  chart:'하중-변위 경로',chart_x:'{node}의 {component} ({unit})',chart_node:'절점',chart_component:'성분',
  full_load:'전체 하중(λ = 1)',limit_label:'극한 λ = {value}',bifurcation_label:'분기 λ = {value}',
  arc_only:'임계점은 호장법에서만 위치를 정합니다',critical_search:'임계점: {search}',
  first_yield:'첫 항복',stopped_mark:'멈춤',step:'상태',
  state_text:'상태 {k} / {last}: λ = {lambda}, {component} = {u} {unit}',
  step_row:'상태 {k} / {last}: λ = {lambda}; {node}의 {component} = {u} {unit}; 가장 큰 |u| = {max} {unit}(절점 {at}); σ 최대 = {sigma}',
  critical_after:'이 상태 다음에 임계점이 있습니다: {kind}, λ = {lambda}',
  shape:'상태의 모양',true_scale:'실제 변위(× 1)',shape_scale:'변위 × {scale}',
  straight:'부재는 galerkin 절점 사이를 곧게 그립니다. 그 사이의 모양은 계산하지 않습니다.',
  scale_positive:'배율은 0보다 큰 수입니다.',
  critical_table:'임계점',col_kind:'종류',col_after:'앞 상태',col_refined:'정밀화',col_largest:'가장 큰 |u|',col_node:'절점',
  kind_limit:'극한',kind_bifurcation:'분기',notes:'알림',fibre:'가장 큰 섬유 응력',
  fibre_row:'{value}: 상태 {state}(λ = {lambda}), 부재 {member}, 절점 {node}(부재 {end}), 단면점 {point}',
  fibre_na:'없음: 단면점이 없는 부재 {members}',
  path_table:'경로',control:'제어',states:'상태 수',last_lambda:'마지막 하중 계수',full_reached:'전체 하중 도달',
  max_last:'마지막 상태의 가장 큰 |u|',yes:'예',no:'아니요',control_load:'하중',control_arc_length:'호장',
  warnings:'경고',warnings_none:'경고가 없습니다.',
  stopped_line1:'경로가 λ = {lambda}(상태 {state})에서 멈췄습니다.',stopped_line2:'가려던 곳: {target}',
  stopped_line3:'이유: {reason}',run_stopped:'실행 {n} 멈춤: 상태 {states}개를 남겼습니다.',
  target_load_factor:'λ = {value}',target_stop_load_factor:'stop_load_factor {value}',
  target_stop_displacement:'절점 {node}의 {component} = {value} {unit}',target_max_steps:'max_steps {value}',
  elapsed:'{seconds}초 지남',elapsed_estimate:'{seconds}초 지남; 어림 {estimate}(한 기계에서 잼; 극한점 가까운 경로는 반복이 더 듭니다)',
  path_estimate:'galerkin 부재 {members}개, 상태 최대 {states}개. 푸는 데 {time} 걸립니다(한 기계에서 잰 실행으로 어림; 극한점 가까운 경로는 반복이 더 듭니다).',
  no_live:'경로를 푸는 동안에는 지난 시간만 보입니다. 취소하면 아무것도 남지 않습니다.'}),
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
const fail=message=>{throw new Error(message);};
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
export const kindWords=kind=>words({[STATIC]:'kind_static',[MODES]:'kind_modes',[BUCKLING]:'kind_buckling',[LARGE]:'kind_path'}[kind]??kind);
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
  case 'remove_member':return removeNamed(doc,[...BLOCK,'members'],op.name,'member');
  case 'add_nodal_load':{const list=getAt(doc,[...entry,'nodal_loads'])??[];return setAt(doc,[...entry,'nodal_loads',list.length],{node:filled(op.node,'the node'),...op.values});}
  case 'add_member_load':{const list=getAt(doc,[...entry,'member_loads'])??[];return setAt(doc,[...entry,'member_loads',list.length],{member:filled(op.member,'the member'),...op.values});}
  case 'remove_load':{const list=getAt(doc,[...entry,op.list])??[];if(!(op.index>=0&&op.index<list.length))fail(`There is no load ${op.index+1} in ${op.list}.`);
   const out=setAt(doc,[...entry,op.list,op.index],undefined);return (getAt(out,[...entry,op.list])??[]).length?out:setAt(out,[...entry,op.list],undefined);}
  case 'add_spring':return setAt(doc,[...entry,'springs',filled(op.node,'the node'),filled(op.component,'the component')],filled(op.value,'the stiffness'));
  case 'remove_spring':{let out=setAt(doc,[...entry,'springs',op.node,op.component],undefined);
   if(!Object.keys(getAt(out,[...entry,'springs',op.node])??{}).length)out=setAt(out,[...entry,'springs',op.node],undefined);
   if(!Object.keys(getAt(out,[...entry,'springs'])??{}).length)out=setAt(out,[...entry,'springs'],undefined);return out;}
  case 'hold':return setAt(doc,[...entry,'held',filled(op.node,'the node')],[...filled(op.components,'the held components')]);
  case 'path_control':{   // a load path's control: the other mode's key removed, the chosen one's empty key added
   if(!['load','arc_length'].includes(op.control))fail(`Unknown control ${JSON.stringify(op.control)}.`);
   const P=[...entry,'path'],other=op.control==='load'?'arc_length':'load_factors',own=op.control==='load'?'load_factors':'arc_length';
   let out=setAt(doc,[...P,'control'],op.control);
   if(getAt(out,[...P,other])!==undefined)out=setAt(out,[...P,other],undefined);
   if(getAt(out,[...P,own])===undefined)out=setAt(out,[...P,own],op.control==='load'?[]:{});
   return out;}
  case 'release':{const at=[...BLOCK,'members',filled(op.member,'the member'),'released',filled(op.end,'the end')];
   const now=getAt(doc,at)??[];if(now.includes(op.component))fail(`${op.component} is already released at the ${op.end} of ${op.member}.`);
   return setAt(doc,at,[...now,filled(op.component,'the component')]);}
  default:fail(`Unknown edit ${JSON.stringify(op.op)}.`);
 }
}
export const applyEdits=(doc,ops)=>ops.reduce((d,op)=>edit(d,op),doc);

// -- units: the server rewrites; the page lists what to rewrite and writes the answers back
/** Every quantity text of the document: [{path, index (null or the list item), quantity, text}]. */
export function quantityTexts(form,doc){
 const out=[];
 const walk=(v,segs)=>{
  const f=fieldOf(form,segs);
  if(f?.quantity&&typeof v==='string')out.push({path:segs,index:null,quantity:f.quantity,text:v});
  else if(f?.quantity&&Array.isArray(v))v.forEach((x,i)=>{if(typeof x==='string')out.push({path:segs,index:i,quantity:f.quantity,text:x});});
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
  else{const list=[...getAt(out,t.path)];list[t.index]=a.text;out=setAt(out,t.path,list);}
 });
 return out;
}

// -- the fields the page shows, by tree group (layout only: which document paths go where)
export const GROUPS=Object.freeze(['document','nodes','sections','members','supports','loads','path','study','units']);
/** The tree groups a document shows: the path row for a load path only, no loads row for modes. */
export const groupsOf=doc=>GROUPS.filter(g=>(g!=='loads'||kindOf(doc)!==MODES)&&(g!=='path'||kindOf(doc)===LARGE));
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
 else if(group==='path'&&e.type===LARGE){const P=[...E,'path'],p=isObject(e.path)?e.path:{};
  if(p.control!==undefined)out.push([...P,'control']);
  if(p.load_factors!==undefined)out.push(isObject(p.load_factors)&&'values' in p.load_factors?[...P,'load_factors','values']:[...P,'load_factors']);
  if(isObject(p.arc_length))for(const [k,v] of Object.entries(p.arc_length)){if(k==='stop_displacement'&&isObject(v))each([...P,'arc_length',k],v);else out.push([...P,'arc_length',k]);}
  if(e.critical_points!==undefined)out.push([...E,'critical_points']);}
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
 if(group==='path'&&e.type===LARGE){const P=[...E,'path'],p=isObject(e.path)?e.path:{},out=[P];
  if(p.load_factors!==undefined)out.push([...P,'load_factors']);
  if(p.arc_length!==undefined)out.push([...P,'arc_length']);
  if(isObject(p.arc_length?.stop_displacement))out.push([...P,'arc_length','stop_displacement']);
  return out;}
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
/** True for a load path that stopped: its record keeps the converged states with the stop. */
export const isStopped=r=>isObject(r)&&r.status==='stopped';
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
 if(record.path){
  const p=record.path;
  out.path={count:p.state_count,lambda:fromB64(p.load_factor,Float64Array),u:fromB64(p.displacement.values,Float64Array),
   sigma:p.maximum_normal_stress?fromB64(p.maximum_normal_stress,Float64Array):null,
   critical:{count:p.critical_count,lambda:fromB64(p.critical_point_load_factor,Float64Array),kind:p.critical_point_kind,u:fromB64(p.critical_point_displacement.values,Float64Array)}};
  out.lengthUnit=record.length_unit;out.warnings=record.warnings??[];out.stopped=isStopped(record);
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
/** The information lines of a check: I-* items at their node, and a one-part member of a modes or buckling document. */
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
 if(record.kind===LARGE){for(const [node,r] of Object.entries(record.values.reactions?.nodes??{}))for(const what of ['force','moment']){const t=tagged(r[what]);
  out.push({table:'reactions',node,what,unit:t.unit,texts:t.values.map(x=>shown(x)),at:['values','reactions','nodes',node,what]});}return out;}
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

// -- load paths (mechanics.frame_large_displacement3d): the chart, the states, the shape, the stop and the warnings
export const PATH_COMPONENTS=Object.freeze(['ux','uy','uz']);
/** the chart's size and margins (the 2D shell's history chart layout, copied: 360 × 170 and its margins) */
export const CHART=Object.freeze({width:360,height:190,left:44,right:10,top:12,bottom:52});
/** the keys of the state chooser and their moves (PageUp and PageDown by ten states) */
export const STEP_KEYS=Object.freeze({ArrowLeft:-1,ArrowDown:-1,ArrowRight:1,ArrowUp:1,PageDown:-10,PageUp:10});
const metresOf=dec=>dec.lengthUnit?.metres??1;
/** a displacement component as the page names it: ux -> u_x */
export const componentName=c=>`u_${String(c).slice(1)}`;
const unitOf=dec=>dec.lengthUnit?.name??'m';
/** u (metres, record SI) of node a, component c (0 ux, 1 uy, 2 uz) at state k */
export const pathU=(dec,k,a,c)=>{const N=dec.model.nodes.length/3;return dec.path.u[(k*N+a)*3+c];};
/** the displacement (metres) of node a, component c at critical point j */
export const criticalU=(dec,j,a,c)=>{const N=dec.model.nodes.length/3;return dec.path.critical.u[(j*N+a)*3+c];};
const allNames=record=>record.values?.frame?.node_names??record.model.node_names;
/** The node and component the chart starts with: stop_displacement's when the document gives one; else the
 * document node with the largest |u| at the last state, and its component of largest |u| there. */
export function pathDefaults(record){
 const dec=decode(record),stop=entryOfDoc(record.document)?.path?.arc_length?.stop_displacement;
 if(isObject(stop)&&dec.model.nodeNames.includes(stop.node)&&PATH_COMPONENTS.includes(stop.component))return {node:stop.node,component:stop.component};
 const last=dec.path.count-1;let best=0,size=-1;
 for(let a=0;a<dec.model.docNodes;a++){const m=Math.hypot(pathU(dec,last,a,0),pathU(dec,last,a,1),pathU(dec,last,a,2));if(m>size){size=m;best=a;}}
 let c=0;for(let q=1;q<3;q++)if(Math.abs(pathU(dec,last,best,q))>Math.abs(pathU(dec,last,best,c)))c=q;
 return {node:dec.model.nodeNames[best],component:PATH_COMPONENTS[c]};
}
const firstSentence=text=>String(text).split(/[:;](?:\s|$)|\.(?:\s|$)/)[0];
/** The state a W-YIELD-EXCEEDED warning names ("first at state k"), or null. */
export const yieldState=w=>{const m=/first at state (\d+) /.exec(w?.message??'');return m?Number(m[1]):null;};
/** The member a W-YIELD-EXCEEDED warning names ("of member m at node"), or null. */
export const yieldMember=w=>{const m=/ of member (\S+) at node /.exec(w?.message??'');return m?m[1]:null;};
/** The step (from state a to a + 1) a path warning names: W-CRITICAL-POINT-PASSED and W-PATH-JUMP at
 * path.load_factors[i] (the step to that load factor: from state i to i + 1), W-CRITICAL-POINT-UNPLACED "after
 * state k" (the arc step from state k); null for any other warning. */
export function warningStep(w){
 if(w.code==='W-CRITICAL-POINT-PASSED'){const m=/\.path\.load_factors(?:\.values)?\[(\d+)\]$/.exec(w.path??'');return m?Number(m[1]):null;}
 if(w.code==='W-CRITICAL-POINT-UNPLACED'){const m=/ point after state (\d+) /.exec(w.message??'');return m?Number(m[1]):null;}
 return null;
}
/** The chart's number of a length in the document's unit: the record's SI value over length_unit.metres. */
export const shownLength=(dec,metres)=>metres/metresOf(dec);
/**
 * The load-displacement chart of a load path: λ (y, through 0) against component `component` of document node `node`
 * (x, in the document's length unit), every converged state in path order, the critical points at their own
 * displacement, λ = 1 (a line when in range, else a tick at the edge), the first-yield state, the stop, the steps the
 * path warnings name and the marker of state `state`. Every number is kept; the SVG writes positions to 0.01 px.
 */
export function pathChart(record,{node,component,state=null}={}){
 const dec=decode(record),C=CHART,S=dec.path.count,a=dec.model.nodeNames.indexOf(node),c=PATH_COMPONENTS.indexOf(component);
 if(a<0)fail(`No document node ${JSON.stringify(node)}.`);if(c<0)fail(`No component ${JSON.stringify(component)}.`);
 const xs=Array.from({length:S},(_,k)=>shownLength(dec,pathU(dec,k,a,c))),ys=Array.from(dec.path.lambda);
 const crit=[];for(let j=0;j<dec.path.critical.count;j++)crit.push({index:j,kind:dec.path.critical.kind[j],lambda:dec.path.critical.lambda[j],u:shownLength(dec,criticalU(dec,j,a,c))});
 const allX=[...xs,...crit.map(p=>p.u)],allY=[...ys,...crit.map(p=>p.lambda),0];
 const x0=Math.min(...allX),x1=Math.max(...allX),lo=Math.min(...allY),hi=Math.max(...allY);
 const px=u=>C.left+(C.width-C.left-C.right)*(x1>x0?(u-x0)/(x1-x0):0.5),py=v=>C.top+(C.height-C.top-C.bottom)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const points=xs.map((u,k)=>({k,u,lambda:ys[k],x:px(u),y:py(ys[k])}));
 const v=record.values??{},warnings=record.warnings??[],unit=unitOf(dec);
 const above=warnings.find(w=>w.code==='W-LOAD-ABOVE-LIMIT');
 const full={inRange:lo<=1&&1<=hi,y:lo<=1&&1<=hi?py(1):(1>hi?C.top:C.height-C.bottom),label:words('full_load'),warning:above?firstSentence(above.message):null,message:above?.message??null};
 const critical=crit.map(p=>({...p,x:px(p.u),y:py(p.lambda),glyph:p.kind==='bifurcation'?'diamond':'circle',label:words(p.kind==='bifurcation'?'bifurcation_label':'limit_label',{value:shown(p.lambda)}),after:v.critical_points?.[p.index]?.after_step??null}));
 const search=v.critical_point_search;
 const note=search==='not placed under load control'?words('arc_only'):search==='not searched'?words('critical_search',{search}):null;
 const ys0=warnings.find(w=>w.code==='W-YIELD-EXCEEDED'),yk=ys0?yieldState(ys0):null;
 const steps=warnings.map(w=>({w,a:warningStep(w)})).filter(o=>o.a!==null&&o.a+1<S).map(({w,a:k})=>({code:w.code,message:w.message,path:w.path,from:k,to:k+1,x0:points[k].x,y0:points[k].y,x1:points[k+1].x,y1:points[k+1].y}));
 const chart={width:C.width,height:C.height,left:C.left,right:C.right,top:C.top,bottom:C.bottom,x0,x1,lo,hi,node,component,unit,points,critical,full,note,
  firstYield:yk!==null&&yk<S?{state:yk,x:points[yk].x,y:points[yk].y,label:words('first_yield')}:null,
  stopped:dec.stopped?{state:S-1,x:points[S-1].x,y:points[S-1].y,label:words('stopped_mark')}:null,steps,
  xTitle:words('chart_x',{component:componentName(component),node,unit}),yTitle:'λ',
  xTicks:[x0,x1].map(t=>({value:t,text:shown(t),x:px(t)})),yTicks:[...new Set([hi,lo,0])].map(t=>({value:t,text:shown(t),y:py(t)})),
  marker:state===null?null:{state,x:points[state].x}};
 return chart;
}
const f2=v=>Number(v).toFixed(2);
/** The chart as SVG (role img; its label names the path's first and last state). */
export function pathSvg(chart){
 const C=chart,bottom=C.height-C.bottom,right=C.width-C.right,last=C.points.at(-1);
 const label=`${words('chart')}: ${C.xTitle} from ${shown(C.points[0].u)} to ${shown(last.u)}, λ from ${shown(C.points[0].lambda)} to ${shown(last.lambda)}`;
 let out=`<svg class="frame-path-chart" viewBox="0 0 ${C.width} ${C.height}" role="img" aria-label="${escAttr(label)}" data-frame-path-chart style="width:100%;max-width:${2*C.width}px;height:auto">`;
 out+=`<rect x="${C.left}" y="${C.top}" width="${right-C.left}" height="${bottom-C.top}" fill="none" stroke="#c8ccd2"/>`;
 if(C.lo<=0&&0<=C.hi)out+=`<line x1="${C.left}" x2="${right}" y1="${f2(C.yTicks.find(t=>t.value===0).y)}" y2="${f2(C.yTicks.find(t=>t.value===0).y)}" stroke="#c8ccd2"/>`;
 const fullText=C.full.warning?`${C.full.label}: ${C.full.warning}`:C.full.label;
 if(C.full.inRange)out+=`<line data-frame-full-load x1="${C.left}" x2="${right}" y1="${f2(C.full.y)}" y2="${f2(C.full.y)}" stroke="#9a6700" stroke-dasharray="5 3"/><text data-frame-full-load-label x="${right-2}" y="${f2(C.full.y-3)}" font-size="9" text-anchor="end">${escText(fullText)}</text>`;
 else out+=`<line data-frame-full-load-edge x1="${right}" x2="${right+6}" y1="${f2(C.full.y)}" y2="${f2(C.full.y)}" stroke="#9a6700"/><text data-frame-full-load-label x="${right-2}" y="${f2(C.full.y+(C.full.y===C.top?-3:12))}" font-size="9" text-anchor="end">${escText(fullText)}</text>`;
 out+=`<polyline data-frame-path-line fill="none" stroke="#0969da" stroke-width="1.5" points="${C.points.map(p=>`${f2(p.x)},${f2(p.y)}`).join(' ')}"/>`;
 for(const s of C.steps)out+=`<line data-frame-step-warning="${escAttr(s.code)}" data-from="${s.from}" x1="${f2(s.x0)}" y1="${f2(s.y0)}" x2="${f2(s.x1)}" y2="${f2(s.y1)}" stroke="#d1242f" stroke-width="4" stroke-opacity="0.6"><title>${escText(`${s.code}: ${s.message}`)}</title></line>`;
 for(const p of C.critical){
  out+=p.glyph==='circle'?`<circle data-frame-critical="${p.index}" data-kind="${escAttr(p.kind)}" cx="${f2(p.x)}" cy="${f2(p.y)}" r="4" fill="#d1242f"/>`
   :`<path data-frame-critical="${p.index}" data-kind="${escAttr(p.kind)}" d="M${f2(p.x)},${f2(p.y-5)} L${f2(p.x+5)},${f2(p.y)} L${f2(p.x)},${f2(p.y+5)} L${f2(p.x-5)},${f2(p.y)} Z" fill="none" stroke="#8250df" stroke-width="1.5"/>`;
  out+=`<text data-frame-critical-label="${p.index}" x="${f2(p.x+6)}" y="${f2(p.y-6)}" font-size="9">${escText(p.label)}</text>`;
 }
 if(C.firstYield)out+=`<circle data-frame-first-yield cx="${f2(C.firstYield.x)}" cy="${f2(C.firstYield.y)}" r="7" fill="none" stroke="#9a6700" stroke-width="1.5"/><text x="${f2(C.firstYield.x+8)}" y="${f2(C.firstYield.y+12)}" font-size="9">${escText(C.firstYield.label)}</text>`;
 if(C.stopped){const {x,y}=C.stopped;out+=`<path data-frame-stopped-mark d="M${f2(x-5)},${f2(y-5)} L${f2(x+5)},${f2(y+5)} M${f2(x-5)},${f2(y+5)} L${f2(x+5)},${f2(y-5)}" stroke="#d1242f" stroke-width="2"/>`;}
 if(C.marker)out+=`<line data-frame-state-at="${C.marker.state}" x1="${f2(C.marker.x)}" x2="${f2(C.marker.x)}" y1="${C.top}" y2="${bottom}" stroke="#111827" stroke-dasharray="3 2"/>`;
 for(const t of C.yTicks)out+=`<text data-frame-tick="y" x="2" y="${f2(t.y+4)}" font-size="10">${escText(t.text)}</text>`;
 for(const [i,t] of C.xTicks.entries())out+=`<text data-frame-tick="x" x="${f2(t.x)}" y="${bottom+12}" font-size="10" text-anchor="${i?'end':'start'}">${escText(t.text)}</text>`;
 out+=`<text data-frame-axis="x" x="${f2((C.left+right)/2)}" y="${bottom+26}" font-size="10" text-anchor="middle">${escText(C.xTitle)}</text>`;
 out+=`<text data-frame-axis="y" x="${C.left-4}" y="${C.top+8}" font-size="10" text-anchor="end">${escText(C.yTitle)}</text>`;
 if(C.note)out+=`<text data-frame-critical-note x="${C.left}" y="${C.height-6}" font-size="9">${escText(C.note)}</text>`;
 return out+'</svg>';
}
const escText=s=>String(s).replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'})[c]);
const escAttr=s=>escText(s).replace(/"/g,'&quot;');
/** The state nearest to a point of the chart (screen distance in the chart's own units). */
export function nearestState(chart,x,y){let best=0,gap=Infinity;for(const p of chart.points){const d=(p.x-x)**2+(p.y-y)**2;if(d<gap){gap=d;best=p.k;}}return best;}
/** The state a key moves to from k (Home 0, End the last, the arrows one, PageUp and PageDown ten), or null. */
export function stepKey(k,key,count){
 if(key==='Home')return 0;if(key==='End')return count-1;
 if(!(key in STEP_KEYS))return null;return Math.max(0,Math.min(count-1,k+STEP_KEYS[key]));
}
/** The facts of state k, as the chooser's aria-valuetext, the step row and the marker give them. */
export function stateFacts(record,k,{node,component}){
 const dec=decode(record),S=dec.path.count,a=dec.model.nodeNames.indexOf(node),c=PATH_COMPONENTS.indexOf(component),N=dec.model.nodes.length/3,unit=unitOf(dec);
 let best=0,size=-1;for(let b=0;b<N;b++){const m=Math.hypot(pathU(dec,k,b,0),pathU(dec,k,b,1),pathU(dec,k,b,2));if(m>size){size=m;best=b;}}
 const lambda=dec.path.lambda[k],u=shownLength(dec,pathU(dec,k,a,c)),max=shownLength(dec,size),at=allNames(record)[best];
 const sigma=dec.path.sigma?dec.path.sigma[k]:null;
 const after=(record.values?.critical_points??[]).map((p,j)=>({...p,j})).filter(p=>p.after_step===k);
 const out={state:k,last:S-1,lambda,u,max,at,sigma,unit,component,node,critical:after.map(p=>({index:p.j,kind:p.kind,lambda:p.load_factor.value}))};
 out.valuetext=words('state_text',{k,last:S-1,lambda:shown(lambda),component:componentName(component),u:shown(u),unit});
 out.row=words('step_row',{k,last:S-1,lambda:shown(lambda),component:componentName(component),node,u:shown(u),unit,max:shown(max),at,sigma:sigma===null?words('not_available'):shownUnit(sigma,'Pa')})+
  after.map(p=>'; '+words('critical_after',{kind:words(p.kind==='bifurcation'?'kind_bifurcation':'kind_limit'),lambda:shown(p.load_factor.value)})).join('');
 return out;
}
/** The shape at state k: every galerkin node at x + s u_k (members drawn straight between their nodes). */
export function pathShape(record,k,scale=1){
 const dec=decode(record),N=dec.model.nodes.length/3,out=new Float64Array(3*N);
 for(let a=0;a<N;a++)for(let c=0;c<3;c++)out[3*a+c]=dec.model.nodes[3*a+c]+scale*pathU(dec,k,a,c);
 return out;
}
/** The shape's segments: per galerkin member its two nodes of pathShape (pairs of points, flat). */
export function shapeSegments(record,shape){
 const dec=decode(record),m=dec.model.memberOf.length,out=new Float64Array(6*m);
 for(let i=0;i<m;i++){const a=3*dec.model.connectivity[2*i],b=3*dec.model.connectivity[2*i+1];for(let q=0;q<3;q++){out[6*i+q]=shape[a+q];out[6*i+3+q]=shape[b+q];}}
 return out;
}
/** The shape's scale before any is typed: 1, the true displacement (no automatic scale for a load path). */
export const defaultShapeScale=record=>1;
export const shapeScaleWords=scale=>scale===1?words('true_scale'):words('shape_scale',{scale:shown(scale)});
/** The three lines of a stopped path's banner, from the summary's stopped (the engine's reason verbatim). */
export function stoppedLines(record){
 if(!isStopped(record))return [];
 const dec=decode(record),st=record.values.stopped,t=st.target??{},unit=unitOf(dec);
 const target=t.condition==='stop_displacement'?words('target_stop_displacement',{component:componentName(t.component),value:shown(shownLength(dec,t.value)),unit,node:t.node})
  :t.condition==='stop_load_factor'?words('target_stop_load_factor',{value:shown(t.value)})
  :t.condition==='max_steps'?words('target_max_steps',{value:t.value}):words('target_load_factor',{value:shown(t.value)});
 return [words('stopped_line1',{lambda:shown(st.at_load_factor.value),state:dec.path.count-1}),words('stopped_line2',{target}),words('stopped_line3',{reason:st.reason})];
}
/** Every warning of a record with where the page shows it: the field or heading its path names (fieldForRefusal on
 * the document's shown paths; null is the document row), its tree row, and for W-YIELD-EXCEEDED the member too. */
export function warningPlaces(record,doc=record.document){
 const shownNow=shownPaths(doc);
 return (record.warnings??[]).map((w,i)=>{
  const field=fieldForRefusal(w.path,shownNow),groups=[field===null?'document':groupOfPath(doc,parsePath(w.path))];
  const member=w.code==='W-YIELD-EXCEEDED'?yieldMember(w):null,memberPath=member!==null?pathText([...BLOCK,'members',member]):null;
  if(memberPath&&shownNow.includes(memberPath))groups.push('members');
  return {index:i,code:w.code,path:w.path,message:w.message,field,member:memberPath&&shownNow.includes(memberPath)?memberPath:null,groups};
 });
}
/** The warning count of each tree row. */
export function warningCounts(record,doc=record.document){
 const out={};for(const p of warningPlaces(record,doc))for(const g of p.groups)out[g]=(out[g]??0)+1;return out;
}
/** The tables of a load path: its critical points, notes (the page's language), largest fibre stress and the path. */
export function pathTables(record,{node,component}){
 const dec=decode(record),v=record.values,unit=unitOf(dec),a=dec.model.nodeNames.indexOf(node),c=PATH_COMPONENTS.indexOf(component);
 const critical=(v.critical_points??[]).map((p,j)=>({index:j+1,kind:words(p.kind==='bifurcation'?'kind_bifurcation':'kind_limit'),lambda:shown(p.load_factor.value),after:String(p.after_step),
  refined:words(p.refined?'yes':'no'),largest:`${shown(shownLength(dec,p.largest_displacement.value))} ${unit}`,node:p.largest_displacement.node,
  u:`${shown(shownLength(dec,criticalU(dec,j,a,c)))} ${unit}`}));
 const lang=language()==='ko'?'ko':'en',notes=(v.notes??[]).map(n=>n[lang]??n.en);
 const f=v.largest_fibre_stress;
 const fibre=isObject(f)?words('fibre_row',{value:shownUnit(f.value,f.unit),state:f.state,lambda:shown(f.load_factor.value),member:f.member,node:f.node,end:words(f.end),point:f.section_point})
  :words('fibre_na',{members:(v.largest_fibre_stress_not_available??[]).join(', ')});
 const m=v.maximum_displacement;
 const path=[[words('control'),words(v.control==='load'?'control_load':'control_arc_length')],[words('states'),String(v.state_count)],
  [words('last_lambda'),shown(v.last_load_factor.value)],[words('full_reached'),words(v.full_load_reached?'yes':'no')],
  [words('max_last'),`${shown(shownLength(dec,m.value))} ${unit} (${m.at.node})`]];
 return {critical,notes,fibre,path};
}
