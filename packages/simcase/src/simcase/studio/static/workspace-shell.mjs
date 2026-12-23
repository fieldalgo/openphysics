// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Plates and shells: the documents it edits (mechanics.plate2d, mechanics.shell3d and the load path of
// mechanics.shell_large_displacement3d), the records it draws (studio-shell-run-v1, written by shell_runs.py; a path's is read by
// workspace-shell-path.mjs) and its words. The first two types are static: a rectangle (a plate's
// planform, or a shell's parameter rectangle mapped onto a plane, a cylinder about x or a sphere), a structured grid
// of subdivision_count cells, an isotropic section or a ply stack, edges, and loads. The setters refuse values outside
// their form in named words before the document changes; the document text is JSON.stringify(doc, null, 2) and a
// final newline, the layout of the shipped examples.

import {writtenNumber} from './workspace-number.mjs';
import {chosenLanguage} from './workspace-warnings.mjs';
import {unitsOf} from './workspace-units.mjs';
import {writtenNumber} from './workspace-number.mjs';
export const RECORD='studio-shell-run-v1';
export const PLATE='mechanics.plate2d',SHELL='mechanics.shell3d';
export const PATH='mechanics.shell_large_displacement3d';
export const TYPES=Object.freeze([PLATE,SHELL,PATH]);
/** The types with a surface, held sides and a traction. */
export const isShell=type=>type===SHELL||type===PATH;
export const MAX_TRIANGLES=8192;
export const SIDES=Object.freeze(['left','right','bottom','top']);
export const PLATE_SUPPORTS=Object.freeze(['clamped','simply_supported','simply_supported_soft']);
export const MEMBRANE_SUPPORTS=Object.freeze(['fixed','normal','tangential']);
export const COMPONENTS=Object.freeze(['ux','uy','uz','rx','ry','rz']);
export const SURFACES=Object.freeze(['plane','cylinder','sphere']);
export const EXAMPLES_URL='/static/shell-examples.json';
/** significant digits of every number the page shows */
export const DIGITS=4;

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'Plates and shells',card_status:'Plates and shells · laminates · large deflection',
  card_description:'Open a plate or shell example or document, edit its section, plies, edges and loads, run it, and read the deflection and the forces per width on the deformed surface.',
  card_scope:'Rectangular plates · cylinder, sphere or plane shells · isotropic or ply stacks · static, or a shell\'s load path through buckling',
  open_example:'Open example',open_file:'Open document',save_session:'Save session',open_session:'Open session',save_document:'Save document',
  run:'Run',running:'Running…',kind_plate:'Plate',kind_shell:'Shell',kind_path:'Shell with large deflection',planform:'Rectangle',cells:'Grid cells',surface:'Surface',
  section:'Section',isotropic:'Isotropic',laminate:'Ply stack',plies:'Plies',ply:'Ply',materials:'Ply materials',material_axis:'Material axis',
  supports:'Supports',membrane_supports:'Membrane supports',held:'Held',loads:'Loads',gauge_pressure:'Pressure',traction:'Traction',
  point_forces:'Point forces',temperature_change:'Temperature change',temperature_gradient:'Temperature gradient',
  youngs_modulus:'Young\'s modulus E',poisson_ratio:'Poisson\'s ratio ν',thickness:'Thickness',shear_correction_factor:'Shear correction k',
  radius:'Radius',rotation:'Rotation',material:'Material',length_unit:'Length unit',field:'Colour by',component:'Component',
  magnitude:'magnitude',scale:'Deformation scale',view:'View',top:'Top',iso:'Iso',probe:'Click the surface to read a value',
  values:'Values',strain_energy:'Strain energy',maximum_displacement:'Largest displacement',reaction_force_total:'Summed reaction',
  side_force:'Force on the shell from its support, side {side}',side_moment:'Moment on the shell from its support about the origin, side {side}',side_moved:' (moved: {values})',
  laminate_tables:'Laminate stiffness',through_thickness:'Through the thickness',strain_line:'Strain ε(z) = ε⁰ + z κ at triangle {t}',
  plies_only:'Plies only: a shell result has no mid-surface strain.',frame_note:'Shell forces and moments per width are in each facet\'s frame (e1, e2).',
  estimate:'Solving {triangles} triangles takes {time} (estimated from runs on one machine).',too_many:'{triangles} triangles: Studio solves at most {max}.',
  add_ply:'Add ply',remove_ply:'Remove ply',move_up:'Move up',move_down:'Move down',add_force:'Add point force',remove_force:'Remove',
  free:'free',held_value:'value',held_values_note:'A ticked component is held at zero. Give it a value to move the side by that much, such as -0.2 mm or 5 deg.',
  held_displacement:'Held displacement',held_rotation:'Held rotation',deflection:'Deflection w',displacement:'Displacement',rotation_field:'Rotation',curvature:'Curvature',strain:'Mid-surface strain',
  membrane_force_per_width:'Membrane force per width',moment_per_width:'Moment per width',shear_force_per_width:'Shear force per width',
  transverse_shear_strain:'Transverse shear strain',applied_force:'Applied force',reaction_force:'Reaction force',
  stale:'The document has changed since Run {n}. This result is of the values before the change.',
  run_left:'The run of the document opened before is still going. Its result will not be kept; Run is off until it ends.',
  saved:'Saved {file}',opened:'Opened {file}',older_session:'This plates-and-shells session holds a {kind} record, which this Studio does not run; it runs {kinds}.',
  ply_moved:'Ply {from} moved to position {to}.',ply_added:'Ply {n} added.',ply_removed:'Ply {n} removed.',apply:'Apply',
  view_note:'The surface is drawn deformed by the scale shown; values are the run\'s.',
  path:'Path',path_control:'How to follow the load',path_default:'by arc length to the full load',path_arc:'by arc length, with the values below',path_load:'at the load factors below',
  load_factors:'Load factors',initial_load_factor:'First step (load factor)',maximum:'Longest step (length)',max_steps:'Most steps',stop_load_factor:'Stop at load factor',
  stop_displacement:'Stop when the vertex (i, j) has moved by',stop_component:'Component',stop_value:'Value',
  path_note:'Load factor 1 is the load, or the held values, that the document gives. Arc length passes a load that the shell cannot carry; given load factors cannot. An empty field takes the default.',
  stop_off_grid:'The place in the document, [{position}], is not a vertex of this grid. Give i and j again.',
  imperfection:'Imperfection',amplitude:'Amplitude',half_waves:'Half-waves along {axis}',
  imperfection_note:'A small deviation from the surface: amplitude · sin(m π x/Lx) · sin(n π y/Ly) along the normal. A perfectly flat panel stays flat past its buckling load; a hundredth of the thickness leads it into the buckled shape. An empty amplitude removes it.',
  fixed_direction:'fixed direction',pressure_fixed:'The pressure keeps its direction while the shell bends (pressure_load: fixed_direction).',
  to_path:'Follow it with large deflection',to_path_note:'This run is right while the shell barely changes shape. The other type follows the shell while the load grows, through buckling.',
  to_path_done:'The document is now a shell with large deflection: {changes}.',undo:'Undo',undone:'The document is as it was before.',
  changed_type:'type changed',changed_pressure:'pressure_load added',changed_strength:'ply strengths removed',changed_accept:'accepted warnings of the static type removed',changed_mesh_check:'results.mesh_check removed'}),
 ko:Object.freeze({app:'판과 셸',card_status:'판과 셸 · 적층 · 큰 처짐',
  card_description:'판이나 셸 예제 또는 문서를 열고 단면, 플라이, 가장자리, 하중을 고쳐 실행한 뒤, 변형된 면에서 처짐과 폭당 힘을 읽습니다.',
  card_scope:'직사각형 판 · 원통, 구, 평면 셸 · 등방성 또는 플라이 적층 · 정적, 또는 좌굴을 지나는 셸의 하중 경로',
  open_example:'예제 열기',open_file:'문서 열기',save_session:'세션 저장',open_session:'세션 열기',save_document:'문서 저장',
  run:'실행',running:'실행 중…',kind_plate:'판',kind_shell:'셸',kind_path:'크게 처지는 셸',planform:'직사각형',cells:'격자 칸',surface:'곡면',
  section:'단면',isotropic:'등방성',laminate:'플라이 적층',plies:'플라이',ply:'플라이',materials:'플라이 재료',material_axis:'재료 축',
  supports:'지지',membrane_supports:'막 지지',held:'고정',loads:'하중',gauge_pressure:'압력',traction:'표면력',
  point_forces:'집중력',temperature_change:'온도 변화',temperature_gradient:'온도 기울기',
  youngs_modulus:'영률 E',poisson_ratio:'푸아송 비 ν',thickness:'두께',shear_correction_factor:'전단 보정 계수 k',
  radius:'반지름',rotation:'회전',material:'재료',length_unit:'길이 단위',field:'색칠 기준',component:'성분',
  magnitude:'크기',scale:'변형 배율',view:'보기',top:'위',iso:'등각',probe:'면을 눌러 값을 읽으세요',
  values:'값',strain_energy:'변형 에너지',maximum_displacement:'가장 큰 변위',reaction_force_total:'반력 합',
  side_force:'지지가 셸에 주는 힘, 변 {side}',side_moment:'지지가 셸에 주는 모멘트(원점 기준), 변 {side}',side_moved:' (움직인 변: {values})',
  laminate_tables:'적층 강성',through_thickness:'두께 방향',strain_line:'삼각형 {t}의 변형률 ε(z) = ε⁰ + z κ',
  plies_only:'플라이만: 셸 결과에는 중앙면 변형률이 없습니다.',frame_note:'셸의 폭당 힘과 모멘트는 각 면의 좌표계(e1, e2) 성분입니다.',
  estimate:'삼각형 {triangles}개를 푸는 데 {time} 걸립니다(한 기계에서 잰 실행으로 어림).',too_many:'삼각형 {triangles}개: Studio는 최대 {max}개를 풉니다.',
  add_ply:'플라이 추가',remove_ply:'플라이 삭제',move_up:'위로',move_down:'아래로',add_force:'집중력 추가',remove_force:'삭제',
  free:'자유',held_value:'값',held_values_note:'표시한 성분은 0으로 고정합니다. 값을 주면 그 변을 그만큼 움직입니다. 예: -0.2 mm, 5 deg.',
  held_displacement:'고정한 변의 변위',held_rotation:'고정한 변의 회전',deflection:'처짐 w',displacement:'변위',rotation_field:'회전',curvature:'곡률',strain:'중앙면 변형률',
  membrane_force_per_width:'폭당 막력',moment_per_width:'폭당 모멘트',shear_force_per_width:'폭당 전단력',
  transverse_shear_strain:'횡전단 변형률',applied_force:'가한 힘',reaction_force:'반력',
  stale:'Run {n} 뒤에 문서가 바뀌었습니다. 이 결과는 바뀌기 전 값의 것입니다.',
  run_left:'앞에 열었던 문서의 실행이 아직 돌고 있습니다. 그 결과는 남기지 않으며, 끝날 때까지 실행할 수 없습니다.',
  saved:'{file} 저장함',opened:'{file} 열었음',older_session:'이 판·셸 세션에는 {kind} 기록이 있는데, 이 Studio는 그 종류를 실행하지 않습니다. 실행하는 종류: {kinds}.',
  ply_moved:'플라이 {from}을(를) {to}번째로 옮김.',ply_added:'플라이 {n} 추가함.',ply_removed:'플라이 {n} 삭제함.',apply:'적용',
  view_note:'면은 보이는 배율로 변형해 그리고, 값은 실행 결과 그대로입니다.',
  path:'경로',path_control:'하중을 따라가는 방법',path_default:'호장법으로 전체 하중까지',path_arc:'호장법, 아래 값으로',path_load:'아래 하중 계수에서',
  load_factors:'하중 계수 목록',initial_load_factor:'첫 걸음(하중 계수)',maximum:'가장 긴 걸음(길이)',max_steps:'최대 걸음 수',stop_load_factor:'멈출 하중 계수',
  stop_displacement:'절점 (i, j)가 이만큼 움직이면 멈춤',stop_component:'성분',stop_value:'값',
  path_note:'하중 계수 1은 문서가 준 하중 또는 고정한 변의 값입니다. 호장법은 셸이 견디지 못하는 하중도 지나가지만, 정한 하중 계수로는 지나갈 수 없습니다. 빈칸은 기본값입니다.',
  stop_off_grid:'문서에 적힌 위치 [{position}]는 이 격자의 절점이 아닙니다. i와 j를 다시 정하세요.',
  imperfection:'초기 결함',amplitude:'진폭',half_waves:'{axis} 방향 반파 수',
  imperfection_note:'면에서 조금 벗어난 모양: 법선 방향으로 진폭 · sin(m π x/Lx) · sin(n π y/Ly). 완전히 평평한 판은 좌굴 하중을 넘어도 평평한 채로 남습니다. 두께의 100분의 1 정도면 좌굴한 모양으로 이어집니다. 진폭을 비우면 없앱니다.',
  fixed_direction:'방향 고정',pressure_fixed:'압력은 셸이 휘어도 방향을 유지합니다(pressure_load: fixed_direction).',
  to_path:'큰 처짐으로 따라가기',to_path_note:'이 실행은 셸의 모양이 거의 바뀌지 않을 때만 맞습니다. 다른 종류는 하중이 커지는 동안 좌굴을 지나며 셸을 따라갑니다.',
  to_path_done:'문서를 크게 처지는 셸로 바꿨습니다: {changes}.',undo:'되돌리기',undone:'문서를 전과 같이 되돌렸습니다.',
  changed_type:'type 바꿈',changed_pressure:'pressure_load 추가',changed_strength:'플라이 강도 삭제',changed_accept:'정적 종류의 받아들인 경고 삭제',changed_mesh_check:'results.mesh_check 삭제'}),
});
/** the page's words in the language that is chosen now */
export const W=new Proxy({},{get:(_,key)=>STRINGS[chosenLanguage()][key]});
export const words=(key,vars={},language=chosenLanguage())=>String(STRINGS[language][key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

// -- documents
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
/** The document's text as the page saves it: the shipped examples' layout. */
export const documentText=doc=>JSON.stringify(doc,null,2)+'\n';
/** keys of a laminate document this page neither shows nor edits: such a document is refused by name */
const LAMINATE_KEYS=['laminate','failure'];
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A plates-and-shells document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`Plates and shells runs ${TYPES.slice(0,-1).join(', ')} and ${TYPES.at(-1)}; this entry's type is ${JSON.stringify(e?.type)}.`);
 const newer=LAMINATE_KEYS.find(k=>k in e)??(isObject(doc.study)&&doc.study.type==='ply_discount'?'ply_discount':null);
 if(newer)fail(`Studio does not show named laminates or ply failure yet: this document uses ${JSON.stringify(newer)}. Run it with simcase; the file is unchanged.`);
 for(const [side,held] of Object.entries(isObject(e.held)?e.held:{}))for(const [c,v] of Object.entries(isObject(held)?held:{}))
  if(typeof v!=='string')fail(`A held value is a number with its unit, written as one text such as "0.1 mm" or "5 deg": held.${side}.${c} of this document is ${JSON.stringify(v)}. Correct it in the file; simcase does not read it either.`);
 return {name,e,path:`physics.${name}`};
}
export const kindOf=doc=>{try{return entryOf(doc).e.type;}catch{return null;}};
export const kindWords=kind=>({[PLATE]:W.kind_plate,[SHELL]:W.kind_shell,[PATH]:W.kind_path})[kind]??kind;
export const layered=doc=>Array.isArray(entryOf(doc).e.layers);

export const UNITS=Object.freeze({
 length:unitsOf(['thickness','length'],['m','cm','mm','um']),modulus:unitsOf(['youngs_modulus','shear_modulus'],['Pa','kPa','MPa','GPa']),pressure:unitsOf(['gauge_pressure'],['Pa','kPa','MPa']),
 held_displacement:{m:1,mm:1e-3,um:1e-6,nm:1e-9,pm:1e-12,in:0.0254,mil:2.54e-5},held_rotation:{rad:1,deg:Math.PI/180,mrad:1e-3,urad:1e-6},
 traction:unitsOf(['traction'],['Pa','kPa','MPa']),force:unitsOf(['force'],['N','mN','kN']),angle:unitsOf(['rotation'],['deg','rad']),temperature_change:unitsOf(['temperature_change'],['K']),
 temperature_gradient:unitsOf(['temperature_gradient'],['K/m','K/mm']),expansion:unitsOf(['linear_expansion_coefficient'],['1/K','ppm/K'])});
/** each quantity key of a physics entry: its unit kind and sign rule */
export const ENTRY_QUANTITIES=Object.freeze({youngs_modulus:['modulus','positive'],thickness:['length','positive'],
 gauge_pressure:['pressure','any'],temperature_change:['temperature_change','any'],temperature_gradient:['temperature_gradient','any']});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a unit kind: {text, si, unit}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??''));const units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??first).trim();
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 if(sign==='positive'&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be positive.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si:v*units[u],unit:u,number:v};
}
const plainNumber=(raw,what)=>{
 const v=typeof raw==='number'?raw:Number(String(raw??'').trim());
 if(String(raw??'').trim()===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 return v;};
/** SI value of a quantity text of a kind (a bare number is SI). */
export const siOf=(text,kind)=>{if(typeof text==='number')return text;const m=QNUM.exec(String(text));
 return m?Number(m[1])*(UNITS[kind][(m[2]??Object.keys(UNITS[kind])[0]).trim()]??NaN):NaN;};
/** A number as the page writes it after a conversion: 15 significant digits. */
export const clean=v=>Number(Number(v).toPrecision(15));

/** The rectangle in the document's length unit. */
export function setPlanform(doc,{xmin,xmax,ymin,ymax}){
 const out=copy(doc),d={xmin:plainNumber(xmin,'xmin'),xmax:plainNumber(xmax,'xmax'),ymin:plainNumber(ymin,'ymin'),ymax:plainNumber(ymax,'ymax')};
 if(!(d.xmin<d.xmax))fail('The rectangle needs xmin < xmax.');
 if(!(d.ymin<d.ymax))fail('The rectangle needs ymin < ymax.');
 out.geometry.domain=d;
 return out;
}
/** The grid: nx by ny cells, 2 nx ny triangles, at most MAX_TRIANGLES. */
export function setCells(doc,nxRaw,nyRaw){
 const out=copy(doc),nx=plainNumber(nxRaw,'the cells along x'),ny=plainNumber(nyRaw,'the cells along y');
 if(!Number.isInteger(nx)||!Number.isInteger(ny)||nx<1||ny<1)fail('The grid has a whole number of cells along x and y, each at least 1.');
 if(2*nx*ny>MAX_TRIANGLES)fail(words('too_many',{triangles:2*nx*ny,max:MAX_TRIANGLES})+' Use fewer cells, or run the document with simcase.');
 out.mesh={...out.mesh?.cell_diagonals?{cell_diagonals:out.mesh.cell_diagonals}:{},subdivision_count:[nx,ny]};
 return out;
}
/** A quantity of the physics entry; '' removes an optional load. */
export function setQuantity(doc,key,raw){
 const out=copy(doc),{e}=entryOf(out),spec=ENTRY_QUANTITIES[key];
 if(!spec)fail(`The screen sets ${Object.keys(ENTRY_QUANTITIES).join(', ')} with this field.`);
 if(raw===''||raw===null){
  if(['youngs_modulus','thickness'].includes(key))fail(`An isotropic section keeps its ${W[key].toLowerCase()}.`);
  delete e[key];if(key==='gauge_pressure')delete e.pressure_load;return out;}
 if(['youngs_modulus','thickness'].includes(key)&&Array.isArray(e.layers))fail(`A ply stack takes its ${W[key].toLowerCase()} from its plies.`);
 if(key.startsWith('temperature_')&&!Array.isArray(e.layers))fail('A temperature load needs a ply stack (the plies give the expansion coefficients).');
 e[key]=quantity(raw,spec[0],W[key].toLowerCase(),{sign:spec[1]}).text;
 if(key==='gauge_pressure'&&e.type===PATH)e.pressure_load='fixed_direction';
 return out;
}
export function setPoissonRatio(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(Array.isArray(e.layers))fail('A ply stack takes its Poisson\'s ratio from its plies.');
 const v=plainNumber(raw,'Poisson\'s ratio');if(!(v>-1&&v<0.5))fail('An isotropic Poisson\'s ratio lies between -1 and 0.5.');
 e.poisson_ratio=v;return out;
}
export function setShearCorrection(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(raw===''||raw===null){delete e.shear_correction_factor;return out;}
 const v=plainNumber(raw,'the shear correction factor');if(!(v>0))fail('The shear correction factor must be positive.');
 e.shear_correction_factor=v;return out;
}
/** A shell's surface: plane (no radius), cylinder or sphere (a radius). */
export function setSurface(doc,type,radiusRaw){
 const out=copy(doc),{e}=entryOf(out);
 if(!isShell(e.type))fail('A plate lies in its rectangle; a surface belongs to a shell.');
 if(!SURFACES.includes(type))fail(`A surface is ${SURFACES.join(', ')}.`);
 if(type==='plane'){e.surface={type};return out;}
 const closed=e.surface?.type!=='plane'&&e.surface?.closed!==undefined?{closed:e.surface.closed}:{};
 e.surface={type,radius:quantity(radiusRaw,'length','the radius',{sign:'positive'}).text,...closed};
 return out;
}
/** Between an isotropic section and a ply stack, keeping what carries over. */
export function setSectionKind(doc,kind){
 const out=copy(doc),{e}=entryOf(out);
 if(kind==='laminate'){
  if(Array.isArray(e.layers))return out;
  const name='ply';
  out.materials={[name]:{youngs_modulus:e.youngs_modulus,poisson_ratio:e.poisson_ratio}};
  e.layers=[{material:name,thickness:e.thickness,rotation:'0 deg'}];
  for(const k of ['youngs_modulus','poisson_ratio','thickness'])delete e[k];
  if(isShell(e.type))e.material_axis=[1,0,0];
  return out;
 }
 if(kind!=='isotropic')fail('A section is isotropic or a ply stack.');
 if(!Array.isArray(e.layers))return out;
 const first=out.materials?.[e.layers[0].material];
 if(!isObject(first)||first.orthotropic||first.youngs_modulus===undefined)fail('An isotropic section takes its values from an isotropic first ply; set them on the ply first.');
 e.youngs_modulus=first.youngs_modulus;e.poisson_ratio=first.poisson_ratio;
 const h=e.layers.reduce((s,l)=>s+siOf(l.thickness,'length'),0);e.thickness=`${clean(h)} m`;
 for(const k of ['layers','material_axis','membrane_supports','temperature_change','temperature_gradient'])delete e[k];
 out.materials={};
 return out;
}
function checkLayer(out,layer){
 if(!isObject(out.materials?.[layer.material]))fail(`No ply material named ${layer.material}.`);
}
/** Ply i: {material, thickness, rotation}. */
export function setLayer(doc,i,{material,thickness,rotation}){
 const out=copy(doc),{e}=entryOf(out);
 if(!Array.isArray(e.layers)||!e.layers[i])fail(`No ply ${i+1}.`);
 const layer={material:String(material??e.layers[i].material),thickness:quantity(thickness??e.layers[i].thickness,'length','the ply thickness',{sign:'positive'}).text,
  rotation:quantity(rotation??e.layers[i].rotation??'0 deg','angle','the ply rotation').text};
 checkLayer(out,layer);e.layers[i]=layer;return out;
}
/** A copy of ply i after it. */
export function addLayer(doc,i){
 const out=copy(doc),{e}=entryOf(out);
 if(!Array.isArray(e.layers)||!e.layers[i])fail(`No ply ${i+1}.`);
 e.layers.splice(i+1,0,copy(e.layers[i]));return out;
}
export function removeLayer(doc,i){
 const out=copy(doc),{e}=entryOf(out);
 if(!Array.isArray(e.layers)||!e.layers[i])fail(`No ply ${i+1}.`);
 if(e.layers.length===1)fail('A ply stack keeps at least one ply; choose the isotropic section to have none.');
 e.layers.splice(i,1);return out;
}
export function moveLayer(doc,i,delta){
 const out=copy(doc),{e}=entryOf(out),j=i+delta;
 if(!Array.isArray(e.layers)||!e.layers[i])fail(`No ply ${i+1}.`);
 if(j<0||j>=e.layers.length)fail(j<0?'The first ply is already at the bottom.':'The last ply is already at the top.');
 const [layer]=e.layers.splice(i,1);e.layers.splice(j,0,layer);return out;
}
/** A ply material: {kind:'isotropic', youngs_modulus, poisson_ratio, linear_expansion_coefficient?} or {kind:'orthotropic',
 * youngs_modulus:[E1,E2], poisson_ratio, shear_modulus:[G12,G13,G23], linear_expansion_coefficient?:[a1,a2]}. */
export function setPlyMaterial(doc,name,spec){
 const out=copy(doc);
 if(!/^[A-Za-z_][A-Za-z0-9_]*$/.test(String(name)))fail('A ply material is named with letters, digits and _ (not starting with a digit).');
 const alpha=v=>v===undefined||v===''?undefined:quantity(v,'expansion','the expansion coefficient').text;
 let m;
 if(spec.kind==='isotropic'){
  const nu=plainNumber(spec.poisson_ratio,'Poisson\'s ratio');if(!(nu>-1&&nu<0.5))fail('An isotropic Poisson\'s ratio lies between -1 and 0.5.');
  m={youngs_modulus:quantity(spec.youngs_modulus,'modulus','Young\'s modulus',{sign:'positive'}).text,poisson_ratio:nu};
  const a=alpha(spec.linear_expansion_coefficient);if(a!==undefined)m.linear_expansion_coefficient=a;
 }else if(spec.kind==='orthotropic'){
  const E=(spec.youngs_modulus||[]).map((v,k)=>quantity(v,'modulus',`E${k+1}`,{sign:'positive'}).text);
  const G=(spec.shear_modulus||[]).map((v,k)=>quantity(v,'modulus',['G12','G13','G23'][k],{sign:'positive'}).text);
  if(E.length!==2)fail('An orthotropic ply gives E1 and E2.');if(G.length!==3)fail('An orthotropic ply gives G12, G13 and G23.');
  const o={youngs_modulus:E,poisson_ratio:plainNumber(spec.poisson_ratio,'ν12'),shear_modulus:G};
  const a=spec.linear_expansion_coefficient;
  if(a&&a.some(v=>v!==''&&v!==undefined)){if(a.length!==2||a.some(v=>v===''||v===undefined))fail('Give both α1 and α2, or neither.');o.linear_expansion_coefficient=a.map(alpha);}
  m={orthotropic:o};
 }else fail('A ply material is isotropic or orthotropic.');
 out.materials={...(out.materials||{}),[name]:m};
 return out;
}
export function setMaterialAxis(doc,list){
 const out=copy(doc),{e}=entryOf(out);
 if(!isShell(e.type)||!Array.isArray(e.layers))fail('The material axis orients a laminated shell\'s plies.');
 const v=(list||[]).map(x=>plainNumber(x,'a material axis component'));
 if(v.length!==3)fail('Give the material axis as [x, y, z].');if(!v.some(x=>x!==0))fail('The material axis has a nonzero length.');
 e.material_axis=v;return out;
}
const sideOf=side=>{if(!SIDES.includes(side))fail(`A rectangle has the sides ${SIDES.join(', ')}.`);};
/** A plate side's support; '' frees the side. */
export function setSupport(doc,side,value){
 const out=copy(doc),{e}=entryOf(out);sideOf(side);
 if(e.type!==PLATE)fail('A shell holds components per side (held).');
 if(value===''||value===null){delete e.supports?.[side];return out;}
 if(!PLATE_SUPPORTS.includes(value))fail(`A plate side is ${PLATE_SUPPORTS.join(', ')} or free.`);
 (e.supports??={})[side]=value;
 e.supports=Object.fromEntries(SIDES.filter(s=>s in e.supports).map(s=>[s,e.supports[s]]));return out;
}
export function setMembraneSupport(doc,side,value){
 const out=copy(doc),{e}=entryOf(out);sideOf(side);
 if(e.type!==PLATE||!Array.isArray(e.layers))fail('Membrane supports hold a laminated plate\'s in-plane displacement.');
 if(value===''||value===null){if(e.membrane_supports){delete e.membrane_supports[side];if(!Object.keys(e.membrane_supports).length)delete e.membrane_supports;}return out;}
 if(!MEMBRANE_SUPPORTS.includes(value))fail(`A membrane support is ${MEMBRANE_SUPPORTS.join(', ')} or free.`);
 (e.membrane_supports??={})[side]=value;
 e.membrane_supports=Object.fromEntries(SIDES.filter(s=>s in e.membrane_supports).map(s=>[s,e.membrane_supports[s]]));return out;
}
const heldKind=c=>c.startsWith('r')?'held_rotation':'held_displacement';
/** The components a shell side holds, and the texts of their values ({} for a side held at zero by a list). */
export const heldOf=(doc,side)=>{const held=entryOf(doc).e.held?.[side]??[];
 return Array.isArray(held)?{components:held,values:{}}:{components:Object.keys(held),values:held};};
/** A shell side's held components: ['clamped'] or distinct components of ux..rz; [] frees the side. `values`: {component:
 * text} of those moved to a value; with one, the side is written with values and the others get a zero with its unit. */
export function setHeld(doc,side,list,values={}){
 const out=copy(doc),{e}=entryOf(out);sideOf(side);
 if(!isShell(e.type))fail('A plate takes supports per side.');
 const v=(list||[]).map(String);
 if(!v.length){delete e.held?.[side];return out;}
 if(v.includes('clamped')&&v.length>1)fail('A side is clamped or holds components, not both.');
 if(!v.includes('clamped')){const bad=v.find(c=>!COMPONENTS.includes(c));if(bad)fail(`${bad} is not a component (${COMPONENTS.join(', ')}).`);}
 if(new Set(v).size!==v.length)fail('Each held component once.');
 const ordered=v.includes('clamped')?['clamped']:COMPONENTS.filter(c=>v.includes(c)),before=heldOf(doc,side).values;
 const given=Object.entries(values).filter(([,t])=>String(t??'').trim()!=='');
 const stray=given.find(([c])=>!ordered.includes(c));
 if(stray)fail(ordered[0]==='clamped'?`A clamped side has no values: hold its components one by one to give ${stray[0]} a value.`:`Tick ${stray[0]} on the side ${side} to hold it at ${stray[1]}, or remove the value.`);
 const zero=c=>heldKind(c)==='held_rotation'?'0 deg':'0 mm';
 const text=(c,t)=>{                                       // without a unit 0.5 could mean metres or millimetres: only 0 is clear
  if(t===before[c])return t;
  const m=QNUM.exec(String(t));
  if(m&&m[2]===undefined){if(Number(m[1])===0)return zero(c);fail(`Write the unit of ${c} of the side ${side} with its value, such as ${c.startsWith('r')?'5 deg':'0.1 mm'}.`);}
  return quantity(t,heldKind(c),`${c} of the side ${side}`).text;};
 const texts=Object.fromEntries(given.map(([c,t])=>[c,text(c,t)]));
 (e.held??={})[side]=given.length?Object.fromEntries(ordered.map(c=>[c,texts[c]??zero(c)])):ordered;
 e.held=Object.fromEntries(SIDES.filter(s=>s in e.held).map(s=>[s,e.held[s]]));return out;
}
/** A shell's traction [x, y, z] (pressures); null removes it. */
export function setTraction(doc,list){
 const out=copy(doc),{e}=entryOf(out);
 if(!isShell(e.type))fail('A plate takes a pressure; a traction belongs to a shell.');
 if(list===null){delete e.traction;return out;}
 if(!Array.isArray(list)||list.length!==3)fail('Give the traction as x, y and z.');
 e.traction=list.map((v,k)=>quantity(v,'traction',`the traction ${'xyz'[k]}`).text);return out;
}
const r12=v=>Number(Number(v).toPrecision(12));
/** The grid vertex (i, j) (0 <= i <= nx, 0 <= j <= ny) as numbers in the document's length unit: [x, y] on a
 * plate, the mapped [x, y, z] on a shell; 12 significant digits. */
export function vertexPosition(doc,i,j){
 const {e}=entryOf(doc),d=doc.geometry.domain,[nx,ny]=doc.mesh.subdivision_count;
 if(!Number.isInteger(i)||!Number.isInteger(j)||i<0||j<0||i>nx||j>ny)fail(`A point force sits on a grid vertex: i from 0 to ${nx}, j from 0 to ${ny}.`);
 const u=d.xmin+(d.xmax-d.xmin)*i/nx,v=d.ymin+(d.ymax-d.ymin)*j/ny;
 if(e.type===PLATE)return [r12(u),r12(v)];
 const unit=UNITS.length[doc.geometry.length_unit??'m'],s=e.surface;
 if(s.type==='plane')return [r12(u),r12(v),0];
 const R=siOf(s.radius,'length')/unit;
 if(s.type==='cylinder')return [r12(u),r12(R*Math.sin(v/R)),r12(R*Math.cos(v/R))];
 return [r12(R*Math.sin(u/R)*Math.cos(v/R)),r12(R*Math.sin(u/R)*Math.sin(v/R)),r12(R*Math.cos(u/R))];
}
/** Point force k at grid vertex (i, j): a plate's force along z (one quantity), a shell's [x, y, z]; k = the count
 * appends one. */
export function setPointForce(doc,k,{i,j,force}){
 const out=copy(doc),{e}=entryOf(out),list=e.point_forces??[];
 if(!(k>=0&&k<=list.length))fail(`No point force ${k+1}.`);
 const unit=out.geometry.length_unit??'m',position=vertexPosition(out,i,j).map(v=>`${v} ${unit}`);
 const f=e.type===PLATE?quantity(force,'force','the force').text:(Array.isArray(force)&&force.length===3?force.map((v,c)=>quantity(v,'force',`the force ${'xyz'[c]}`).text):fail('Give the force as x, y and z.'));
 if(list.some((p,q)=>q!==k&&JSON.stringify(p.position)===JSON.stringify(position)))fail('Two point forces at one vertex: add them into one.');
 list[k]={position,force:f};e.point_forces=list;return out;
}
export function removePointForce(doc,k){
 const out=copy(doc),{e}=entryOf(out);
 if(!e.point_forces?.[k])fail(`No point force ${k+1}.`);
 e.point_forces.splice(k,1);if(!e.point_forces.length)delete e.point_forces;return out;
}

// -- the load path of a shell with large deflection
const pathEntry=doc=>{const {e}=entryOf(doc);if(e.type!==PATH)fail('A load path belongs to a shell with large deflection.');return e;};
/** The grid vertex [i, j] at a position of the document, to 1e-9 of the largest coordinate; null when there is none. */
export function gridVertexAt(doc,position){
 const unit=UNITS.length[doc.geometry.length_unit??'m'],p=position.map(t=>siOf(t,'length')/unit),[nx,ny]=doc.mesh.subdivision_count;
 for(let j=0;j<=ny;j++)for(let i=0;i<=nx;i++){const v=vertexPosition(doc,i,j),size=Math.max(...v.map(Math.abs),...p.map(Math.abs),1e-300);
  if(v.every((x,c)=>Math.abs(x-p[c])<=1e-9*size))return [i,j];}
 return null;
}
/** The fields of the Path row, as texts ('' when the document does not give one): what setPath takes back. */
export function pathFields(doc){
 const p=pathEntry(doc).path,arc=p?.arc_length??{},stop=arc.stop_displacement,t=v=>v===undefined?'':String(v);
 const list=p?.load_factors,at=stop&&Array.isArray(stop.position)?gridVertexAt(doc,stop.position):null;
 return {control:p?.control??'',load_factors:Array.isArray(list)?list.join(', '):Array.isArray(list?.values)?list.values.join(', '):'',
  initial_load_factor:t(arc.initial_load_factor),maximum:t(arc.maximum),max_steps:t(arc.max_steps),stop_load_factor:t(arc.stop_load_factor),
  i:t(at?.[0]),j:t(at?.[1]),component:stop?.component??'uz',value:t(stop?.value),off_grid:stop&&!at?stop.position:null};
}
/** The path: control '' (the default path), 'arc_length' or 'load', with the fields of pathFields. A field that is not
 * changed keeps what the document says, so that nothing is rewritten. */
export function setPath(doc,given){
 const out=copy(doc),e=pathEntry(out),before=pathFields(doc),f=Object.fromEntries(Object.entries({...before,...given}).map(([k,v])=>[k,typeof v==='string'?v.trim():v]));
 const used=(keys,what)=>{const k=keys.find(x=>f[x]!==''&&(f[x]!==before[x]||f.control===before.control));if(k)fail(`${W[k]??k} belongs to a path ${what}. Choose that, or empty the field.`);};
 const ARC=['initial_load_factor','maximum','max_steps','stop_load_factor','i','j','value'];
 if(f.control===''){used([...ARC,'load_factors'],'with values of its own');delete e.path;return out;}
 if(f.control==='load'){
  used(ARC,'by arc length');
  if(f.load_factors===before.load_factors&&e.path?.load_factors!==undefined){e.path={control:'load',load_factors:e.path.load_factors};return out;}
  if(f.load_factors==='')fail('Give the load factors, such as 0.25, 0.5, 0.75, 1.');
  const list=f.load_factors.split(/[\s,]+/).filter(Boolean).map(v=>plainNumber(v,'a load factor'));
  if(list.some((v,k)=>!(v>(k?list[k-1]:0))))fail('Load factors increase from above 0.');
  e.path={control:'load',load_factors:list};return out;
 }
 if(f.control!=='arc_length')fail('A path is followed by arc length or at given load factors.');
 used(['load_factors'],'at given load factors');
 const old=doc.physics[entryOf(doc).name].path?.arc_length??{},arc={},put=(key,read)=>{if(f[key]!=='')arc[key]=f[key]===before[key]?old[key]:read(f[key]);};
 const above=what=>raw=>{const v=plainNumber(raw,what);if(!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);return v;};
 put('initial_load_factor',above('the first step'));
 put('maximum',raw=>withUnit(raw,'the longest step','1 mm',{sign:'positive'}));
 put('max_steps',raw=>{const v=plainNumber(raw,'the most steps');if(!Number.isInteger(v)||v<1)fail('The most steps is a whole number, 1 or more.');return v;});
 put('stop_load_factor',raw=>{const v=plainNumber(raw,'the load factor to stop at');if(v===0)fail('The path starts at load factor 0: stop at another one.');return v;});
 if(f.value!==''||f.i!==''||f.j!==''){
  if(f.value==='')fail('Give the displacement to stop at, such as -12 mm, or empty i and j.');
  if(f.i===''||f.j==='')fail(`Give the vertex whose displacement stops the path: i and j.`);
  if(!['ux','uy','uz'].includes(f.component))fail('The path stops at a displacement ux, uy or uz.');
  const same=old.stop_displacement&&f.i===before.i&&f.j===before.j,unit=out.geometry.length_unit??'m';
  const i=plainNumber(f.i,'i'),j=plainNumber(f.j,'j'),[nx,ny]=out.mesh.subdivision_count;
  if(!Number.isInteger(i)||!Number.isInteger(j)||i<0||j<0||i>nx||j>ny)fail(`The path stops at a grid vertex: i from 0 to ${nx}, j from 0 to ${ny}.`);
  arc.stop_displacement={position:same?old.stop_displacement.position:vertexPosition(out,i,j).map(v=>`${v} ${unit}`),component:f.component,
   value:old.stop_displacement&&f.value===before.value?old.stop_displacement.value:withUnit(f.value,'the displacement to stop at','-12 mm')};
 }
 e.path=Object.keys(arc).length||doc.physics[entryOf(doc).name].path?.arc_length!==undefined?{control:'arc_length',arc_length:arc}:{control:'arc_length'};
 return out;
}
/** A length with its unit; a bare number could mean metres or millimetres and is refused. */
function withUnit(raw,what,example,options){
 const m=QNUM.exec(String(raw));if(m&&m[2]===undefined)fail(`Write the unit of ${what}, such as ${example}.`);
 return quantity(raw,'length',what,options).text;
}
/** The shape the shell has without load: {amplitude, x, y} (half-waves; '' for a constant direction); no amplitude removes it. */
export function setImperfection(doc,{amplitude,x='',y=''}){
 const out=copy(doc),e=pathEntry(out),blank=v=>String(v??'').trim()==='';
 if(blank(amplitude)){delete e.imperfection;return out;}
 const waves={};for(const [k,raw] of [['x',x],['y',y]])if(!blank(raw)){const v=plainNumber(raw,`the half-waves along ${k}`);if(!Number.isInteger(v)||v<1)fail('A number of half-waves is whole, 1 or more; leave it empty for a direction without waves.');waves[k]=v;}
 if(!Object.keys(waves).length)fail('Give the half-waves along x, along y, or both.');
 const kept=e.imperfection?.amplitude===String(amplitude).trim()?e.imperfection.amplitude:withUnit(amplitude,'the amplitude','0.05 mm');
 e.imperfection={amplitude:kept,half_waves:waves};return out;
}
/** A static shell's document as one with large deflection: {doc, changes: the words of what was changed}. */
export function toPath(doc){
 const out=copy(doc),{e}=entryOf(out),changes=[W.changed_type];
 if(e.type!==SHELL)fail('Only a static shell can be followed with large deflection. For a plate, open a shell whose surface is a plane.');
 e.type=PATH;
 if(e.gauge_pressure!==undefined){e.pressure_load='fixed_direction';changes.push(W.changed_pressure);}
 if(e.accept!==undefined){delete e.accept;changes.push(W.changed_accept);}
 let strengths=false;for(const m of Object.values(out.materials??{}))if(isObject(m)&&'strength' in m){delete m.strength;strengths=true;}
 if(strengths)changes.push(W.changed_strength);
 if(isObject(out.results)&&'mesh_check' in out.results){delete out.results.mesh_check;if(!Object.keys(out.results).length)delete out.results;changes.push(W.changed_mesh_check);}
 return {doc:out,changes};
}

// -- unit switching (P4): the document rewritten in another unit, the same case
/** The length unit of the rectangle (point force positions carry their own unit). */
export const PLANFORM_UNITS=Object.freeze(['m','cm','mm','um']);
export function setLengthUnit(doc,unit){
 if(!PLANFORM_UNITS.includes(unit))fail(`${unit} is not a length unit (${PLANFORM_UNITS.join(', ')}).`);
 const out=copy(doc),from=UNITS.length[out.geometry.length_unit??'m'],to=UNITS.length[unit];
 const f=from/to;
 for(const k of ['xmin','xmax','ymin','ymax'])out.geometry.domain[k]=clean(out.geometry.domain[k]*f);
 out.geometry.length_unit=unit;
 return out;
}
/** A quantity text written in another unit of its kind. */
export function convertText(text,kind,unit){
 const units=UNITS[kind];if(!(unit in units))fail(`${unit} is not a unit of this value (${Object.keys(units).join(', ')}).`);
 return `${clean(siOf(text,kind)/units[unit])} ${unit}`;
}
/** Every quantity of a unit kind in the document rewritten in `unit` (P4). */
export function switchUnits(doc,kind,unit){
 if(kind==='length_unit')return setLengthUnit(doc,unit);
 const out=copy(doc),{e}=entryOf(out),conv=t=>convertText(t,kind,unit);
 const at=(obj,key)=>{if(obj&&obj[key]!==undefined)obj[key]=Array.isArray(obj[key])?obj[key].map(conv):conv(obj[key]);};
 if(kind==='modulus'){at(e,'youngs_modulus');for(const m of Object.values(out.materials||{})){if(m.orthotropic){at(m.orthotropic,'youngs_modulus');at(m.orthotropic,'shear_modulus');}else at(m,'youngs_modulus');}}
 else if(kind==='length'){at(e,'thickness');for(const l of e.layers??[])at(l,'thickness');if(e.surface?.radius)at(e.surface,'radius');for(const p of e.point_forces??[])at(p,'position');
  const arc=e.path?.arc_length;at(arc,'maximum');at(arc?.stop_displacement,'position');at(arc?.stop_displacement,'value');at(e.imperfection,'amplitude');}
 else if(kind==='pressure'){at(e,'gauge_pressure');if(unit in UNITS.traction)at(e,'traction');}      // a traction has no gauge unit
 else if(kind==='traction')at(e,'traction');
 else if(kind==='force'){for(const p of e.point_forces??[])at(p,'force');}
 else if(kind==='angle'){for(const l of e.layers??[])at(l,'rotation');}
 else if(kind==='held_displacement'||kind==='held_rotation'){for(const held of Object.values(e.held??{}))if(isObject(held))for(const c of Object.keys(held))if(heldKind(c)===kind)at(held,c);}
 else if(kind==='temperature_gradient')at(e,'temperature_gradient');
 else if(kind==='temperature_change')at(e,'temperature_change');
 else if(kind==='expansion'){for(const m of Object.values(out.materials||{})){if(m.orthotropic)at(m.orthotropic,'linear_expansion_coefficient');else at(m,'linear_expansion_coefficient');}}
 else fail(`No unit menu for ${kind}.`);
 return out;
}
/** Whether two documents state the same case: equal, or different only in the units their quantities are written in. */
export function sameCase(a,b){
 const base=doc=>Object.keys(UNITS).reduce((d,kind)=>switchUnits(d,kind,Object.keys(UNITS[kind])[0]),switchUnits(doc,'length_unit','m'));
 const near=(x,y)=>x===y||Math.abs(x-y)<=1e-13*Math.max(Math.abs(x),Math.abs(y));      // the 15 digits a conversion writes
 const same=(x,y)=>{
  if(typeof x==='number'&&typeof y==='number')return near(x,y);
  if(typeof x==='string'&&typeof y==='string'){const m=QNUM.exec(x),n=QNUM.exec(y);return x===y||!!m&&!!n&&m[2]===n[2]&&near(Number(m[1]),Number(n[1]));}
  if(Array.isArray(x)||Array.isArray(y))return Array.isArray(x)&&Array.isArray(y)&&x.length===y.length&&x.every((v,i)=>same(v,y[i]));
  if(isObject(x)&&isObject(y)){const k=Object.keys(x);return k.length===Object.keys(y).length&&k.every(i=>Object.hasOwn(y,i)&&same(x[i],y[i]));}
  return x===y;};
 if(same(a,b))return true;
 let p,q;try{p=base(a);q=base(b);}catch{return false;}
 return !JSON.stringify([p,q]).includes('NaN')&&same(p,q);                              // NaN: a value the page cannot read
}

// -- the model tree (K2)
/** [key, label, text] rows; a row the check refuses is marked. */
export function treeRows(doc,refused=null){
 const {e,path}=entryOf(doc),rows=[];
 const mark=(...paths)=>refused?.path&&paths.some(p=>String(refused.path)===p||String(refused.path).startsWith(p+'.')||String(refused.path).startsWith(p+'['))?' ⚠':'';
 const d=doc.geometry?.domain||{},[nx,ny]=doc.mesh?.subdivision_count||[];
 rows.push(['kind',W.app,kindWords(e.type)]);
 rows.push(['planform',W.planform,`${d.xmin}…${d.xmax} × ${d.ymin}…${d.ymax} ${doc.geometry?.length_unit??'m'}`+mark('geometry')]);
 rows.push(['cells',W.cells,`${nx} × ${ny} (${2*nx*ny} triangles)`+mark('mesh')]);
 if(isShell(e.type))rows.push(['surface',W.surface,`${e.surface?.type}${e.surface?.radius?`, R ${e.surface.radius}`:''}`+mark(`${path}.surface`)]);
 if(Array.isArray(e.layers)){
  rows.push(['section',W.section,`${W.laminate}, ${e.layers.length} plies`+mark(`${path}.layers`)]);
  e.layers.forEach((l,i)=>rows.push([`ply.${i}`,`${W.ply} ${i+1}`,`${l.material}, ${l.thickness}, ${l.rotation??'0 deg'}`+mark(`${path}.layers[${i}]`)]));
  for(const [m,v] of Object.entries(doc.materials||{}))rows.push([`material.${m}`,`${W.materials}: ${m}`,(v.orthotropic?`orthotropic, E1 ${v.orthotropic.youngs_modulus[0]}`:`isotropic, E ${v.youngs_modulus}`)+mark(`materials.${m}`)]);
  if(isShell(e.type))rows.push(['axis',W.material_axis,`[${(e.material_axis||[]).join(', ')}]`+mark(`${path}.material_axis`)]);
 }else rows.push(['section',W.section,`${W.isotropic}, E ${e.youngs_modulus}, ν ${e.poisson_ratio}, t ${e.thickness}`+mark(`${path}.youngs_modulus`,`${path}.poisson_ratio`,`${path}.thickness`)]);
 if(e.type===PLATE){
  rows.push(['supports',W.supports,SIDES.map(s=>`${s} ${e.supports?.[s]??W.free}`).join(', ')+mark(`${path}.supports`)]);
  if(Array.isArray(e.layers))rows.push(['membrane',W.membrane_supports,SIDES.map(s=>`${s} ${e.membrane_supports?.[s]??W.free}`).join(', ')+mark(`${path}.membrane_supports`)]);
 }else rows.push(['held',W.held,SIDES.map(s=>{const {components,values}=heldOf(doc,s);return `${s} ${components.map(c=>c in values?`${c} = ${values[c]}`:c).join('/')||W.free}`;}).join(', ')+mark(`${path}.held`)]);
 const loads=[];
 if(e.gauge_pressure)loads.push(`${W.gauge_pressure} ${e.gauge_pressure}${e.pressure_load?` (${W.fixed_direction})`:''}`);
 if(e.traction)loads.push(`${W.traction} [${e.traction.join(', ')}]`);
 if(e.point_forces)loads.push(`${e.point_forces.length} ${W.point_forces.toLowerCase()}`);
 if(e.temperature_change)loads.push(`ΔT ${e.temperature_change}`);
 if(e.temperature_gradient)loads.push(`∂T/∂z ${e.temperature_gradient}`);
 rows.push(['loads',W.loads,(loads.join(', ')||'none')+mark(`${path}.gauge_pressure`,`${path}.pressure_load`,`${path}.traction`,`${path}.point_forces`,`${path}.temperature_change`,`${path}.temperature_gradient`)]);
 if(e.type===PATH){
  const f=pathFields(doc),given=f.control==='load'?[f.load_factors]:['initial_load_factor','maximum','max_steps','stop_load_factor'].filter(k=>f[k]!=='').map(k=>`${W[k]} ${f[k]}`);
  if(f.value!=='')given.push(`${f.component} = ${f.value}`);
  rows.push(['path',W.path,(f.control===''?W.path_default:f.control==='load'?`λ ${given[0]}`:given.join(', ')||W.path_default)+mark(`${path}.path`)]);
  const im=e.imperfection;rows.push(['imperfection',W.imperfection,(im?`${im.amplitude}, x ${im.half_waves?.x??0}, y ${im.half_waves?.y??0}`:'none')+mark(`${path}.imperfection`)]);
 }
 return rows;
}
/** The form field a refusal's path names: the tree row and the input (P6). */
export function fieldOfPath(doc,refusedPath){
 const p=String(refusedPath??'');let name='';try{name=entryOf(doc).name;}catch{}
 const base=`physics.${name}`;
 const rules=[[/^mesh/,'cells','subdivision_count'],[/^geometry/,'planform','domain'],[/^materials\.([^.]+)/,m=>`material.${m[1]}`,'material'],
  [new RegExp(`^${base}\\.layers\\[(\\d+)\\]`),m=>`ply.${m[1]}`,'layer'],[new RegExp(`^${base}\\.layers`),'section','layers'],
  [new RegExp(`^${base}\\.(youngs_modulus|poisson_ratio|thickness|shear_correction_factor)`),'section',m=>m[1]],
  [new RegExp(`^${base}\\.surface`),'surface','surface'],[new RegExp(`^${base}\\.material_axis`),'axis','material_axis'],
  [new RegExp(`^${base}\\.supports`),'supports','supports'],[new RegExp(`^${base}\\.membrane_supports`),'membrane','membrane_supports'],
  [new RegExp(`^${base}\\.held`),'held','held'],
  [new RegExp(`^${base}\\.path(?:\\.arc_length)?(?:\\.(\\w+))?`),'path',m=>m[1]??'control'],
  [new RegExp(`^${base}\\.imperfection(?:\\.(\\w+))?`),'imperfection',m=>m[1]??'amplitude'],
  [new RegExp(`^${base}\\.(gauge_pressure|pressure_load|traction|point_forces|temperature_change|temperature_gradient)`),'loads',m=>m[1]],
  [new RegExp(`^${base}`),'kind','type'],[/^physics/,'kind','type']];
 for(const [re,row,input] of rules){const m=re.exec(p);if(m)return {row:typeof row==='function'?row(m):row,input:typeof input==='function'?input(m):input};}
 return {row:'kind',input:'type'};
}

// -- records
function bytesOf(b64){
 if(typeof b64!=='string')fail('A record array is a base64 string.');
 const s=atob(b64),out=new Uint8Array(s.length);for(let i=0;i<s.length;i++)out[i]=s.charCodeAt(i);return out;
}
// each typed array gets its own buffer: a view never reads past its bytes
export const f64=b64=>{const b=bytesOf(b64);if(b.length%8)fail('A float64 array has a whole number of values.');return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const f32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('A float32 array has a whole number of values.');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const u32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('An index array has a whole number of values.');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const isRecord=r=>isObject(r)&&r.result===RECORD&&TYPES.includes(r.kind)&&isObject(r.mesh)
 &&(r.kind===PATH?isObject(r.path)&&isObject(r.states)&&isObject(r.values):isObject(r.nodal)&&isObject(r.triangle));
/** Every number the page shows: DIGITS significant digits. */
export const shown=v=>Number(v).toPrecision(DIGITS);
export const shownUnit=(v,unit)=>`${shown(v)} ${unit}`;
/** The fields a record offers: [{name, where, unit, components, title}]. */
export function fieldsOf(record){
 const out=[];
 for(const [name,s] of Object.entries(record.nodal))out.push({name,where:'nodes',unit:s.unit,components:s.components,title:name==='rotation'?W.rotation_field:W[name]??name});
 for(const [name,s] of Object.entries(record.triangle))out.push({name,where:'triangles',unit:s.unit,components:s.components,title:W[name]??name});
 return out;
}
/** The component menu of a field: the magnitude first for a vector, then each component. */
export const componentsOf=spec=>spec.components.length?(spec.where==='nodes'?['magnitude',...spec.components]:spec.components):['value'];
/** Values of a field and component: per vertex or per triangle (float32 as stored). */
export function fieldValues(record,name,component){
 const spec=fieldsOf(record).find(f=>f.name===name);if(!spec)fail(`field: ${fieldsOf(record).map(f=>f.name).join(', ')}`);
 const raw=f32((spec.where==='nodes'?record.nodal:record.triangle)[name].values),k=Math.max(1,spec.components.length),n=raw.length/k;
 const out=new Float64Array(n);
 if(component==='magnitude'||(component===undefined&&spec.where==='nodes'&&k>1)){for(let i=0;i<n;i++){let s=0;for(let c=0;c<k;c++)s+=raw[i*k+c]**2;out[i]=Math.sqrt(s);}return {spec,values:out};}
 const c=k===1?0:spec.components.indexOf(component);if(c<0)fail(`component: ${componentsOf(spec).join(', ')}`);
 for(let i=0;i<n;i++)out[i]=raw[i*k+c];
 return {spec,values:out};
}
/** Vertex positions in 3D: the mesh (a plate at z = 0) displaced by scale x the displacement (a plate: w along z,
 * plus the in-plane displacement of a laminate). */
export function deformedPositions(record,scale=0){
 const xy=f64(record.mesh.nodes),dim=record.mesh.dim,n=record.mesh.node_count,out=new Float64Array(3*n);
 for(let i=0;i<n;i++)for(let c=0;c<dim;c++)out[3*i+c]=xy[dim*i+c];
 if(!scale)return out;
 if(record.kind===PLATE){
  const w=f32(record.nodal.deflection.values);for(let i=0;i<n;i++)out[3*i+2]+=scale*w[i];
  if(record.nodal.displacement){const u=f32(record.nodal.displacement.values);for(let i=0;i<n;i++){out[3*i]+=scale*u[2*i];out[3*i+1]+=scale*u[2*i+1];}}
 }else{const u=f32(record.nodal.displacement.values);for(let i=0;i<n*3;i++)out[i]+=scale*u[i];}
 return out;
}
/** The scale at which the largest displacement is `fraction` of the largest extent. */
export function autoScale(record,fraction=0.1){
 const p=deformedPositions(record,0),n=record.mesh.node_count;let lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<n;i++)for(let c=0;c<3;c++){lo[c]=Math.min(lo[c],p[3*i+c]);hi[c]=Math.max(hi[c],p[3*i+c]);}
 const size=Math.max(...hi.map((h,c)=>h-lo[c])),peak=Number(record.values.maximum_displacement?.value??0);
 return peak>0?Number((fraction*size/peak).toPrecision(2)):0;
}
/** The drawing model: positions (3N), triangles, values per vertex or per triangle, colour bar. */
export function fieldModel(record,name,component,scale=0){
 const {spec,values}=fieldValues(record,name,component);
 let min=Infinity,max=-Infinity;for(const v of values){if(v<min)min=v;if(v>max)max=v;}
 return {positions:deformedPositions(record,scale),triangles:u32(record.mesh.triangles),values,where:spec.where,unit:spec.unit,
  title:spec.title,component:component??(spec.where==='nodes'&&spec.components.length>1?'magnitude':spec.components[0]??'value'),
  min,max,bar:{min:shownUnit(min,spec.unit),max:shownUnit(max,spec.unit)}};
}
/** The facet amendment A1 names: the triangle whose centroid has the largest |y| (a shell away from its crown),
 * from the undeformed mesh. */
export function offAxisFacet(record){
 const p=f64(record.mesh.nodes),t=u32(record.mesh.triangles),d=record.mesh.dim;let best=-1,arg=0;
 for(let i=0;i<t.length/3;i++){const y=Math.abs((p[d*t[3*i]+1]+p[d*t[3*i+1]+1]+p[d*t[3*i+2]+1])/3);if(y>best){best=y;arg=i;}}
 return arg;
}
/** A shell facet's frame: rows e1, e2, n; and the arrow the view draws for e1 at the facet's centroid (A1). */
export function facetFrame(record,t){
 if(record.kind!==SHELL)fail('A plate\'s components are in the global x, y axes.');
 const f=f32(record.frame),r=k=>[f[9*t+3*k],f[9*t+3*k+1],f[9*t+3*k+2]];
 const p=f64(record.mesh.nodes),tri=u32(record.mesh.triangles),c=[0,1,2].map(k=>(p[3*tri[3*t]+k]+p[3*tri[3*t+1]+k]+p[3*tri[3*t+2]+k])/3);
 return {e1:r(0),e2:r(1),n:r(2),centroid:c};
}
/** The probe's text at a vertex (nodal field) or a triangle (per-triangle field). */
export function probeText(record,name,component,index){
 const {spec,values}=fieldValues(record,name,component);
 if(!(index>=0&&index<values.length))fail(`${spec.where==='nodes'?'vertex':'triangle'}: 0 to ${values.length-1}`);
 const comp=component&&component!=='value'?` (${component})`:'';
 return `${spec.title}${comp} = ${shownUnit(values[index],spec.unit)} at ${spec.where==='nodes'?'vertex':'triangle'} ${index}`;
}
/** Ply interfaces z (m, from -h/2) of a document's layers. */
export function plyInterfaces(doc){
 const {e}=entryOf(doc);if(!Array.isArray(e.layers))return [];
 const t=e.layers.map(l=>siOf(l.thickness,'length')),h=t.reduce((a,b)=>a+b,0),z=[-h/2];
 for(const x of t)z.push(z.at(-1)+x);return z;
}
/** ε(z) = ε⁰ + z κ at triangle t at each ply interface of a laminated plate (P5): [{z, strain:[xx, yy, xy]}]. */
export function throughThickness(record,doc,t){
 if(record.kind!==PLATE||!record.triangle.strain)fail(W.plies_only);
 const e0=f32(record.triangle.strain.values),k=f32(record.triangle.curvature.values);
 return plyInterfaces(doc).map(z=>({z,strain:[0,1,2].map(c=>e0[3*t+c]+z*k[3*t+c])}));
}
/** The largest extent of a record's mesh (m). */
export function extentOf(record){
 const x=f64(record.mesh.nodes),d=record.mesh.dim,lo=Array(d).fill(Infinity),hi=Array(d).fill(-Infinity);
 for(let i=0;i<x.length;i++){lo[i%d]=Math.min(lo[i%d],x[i]);hi[i%d]=Math.max(hi[i%d],x[i]);}
 return Math.max(...hi.map((h,c)=>h-lo[c]));
}
/** Below these a force (N) and a moment (N m) of a shell's supports are rounding: 1e-9 of the largest force, or of the largest
 * moment over the shell's size, whichever is more; and the moment that belongs to that force. Zero without supports. */
export function sideRounding(record){
 const sides=Object.values(record.values.supports??{}),most=key=>Math.max(0,...sides.flatMap(s=>s[key].values.map(Math.abs)));
 return roundingOf(most('support_force'),most('support_moment'),extentOf(record));
}
export function roundingOf(mostForce,mostMoment,size){
 const force=1e-9*Math.max(mostForce,mostMoment/size);
 return {support_force:force,support_moment:force*size};
}
export const vectorText=(values,least,unit)=>`[${values.map(x=>shown(Math.abs(x)>least?x:0)).join(', ')}] ${unit}`;
/** The rows of what each side's support does to a shell: `sides` {side: {support_force, support_moment}: {values, unit}},
 * `least` of sideRounding, and what follows the values by which a side is moved. */
export function supportRows(document,sides,least,after=''){
 const rows=[];
 for(const side of SIDES.filter(s=>s in sides)){
  const given=Object.entries(heldOf(document,side).values).filter(([c,t])=>siOf(t,heldKind(c))!==0).map(([c,t])=>`${c} = ${t}`);
  const moved=given.length?words('side_moved',{values:given.join(', ')+after}):'';
  for(const [label,key] of [['side_force','support_force'],['side_moment','support_moment']])
   rows.push([words(label,{side})+moved,vectorText(sides[side][key].values,least[key],sides[side][key].unit)]);
 }
 return rows;
}
/** What each side's support does to a static shell: its force and its moment about the origin. */
export const sideRows=record=>supportRows(record.document,record.values.supports??{},sideRounding(record));
/** The values table: [label, text] rows, numbers to DIGITS digits (P3). */
export function valueRows(record){
 const v=record.values,rows=[[W.app,kindWords(record.kind)]];
 rows.push(['Engine',v.engine]);
 rows.push([W.cells,`${v.mesh.nodes} vertices, ${v.mesh.triangles} triangles`]);
 if(v.strain_energy)rows.push([W.strain_energy,shownUnit(v.strain_energy.value,v.strain_energy.unit)]);
 if(v.maximum_displacement)rows.push([W.maximum_displacement,shownUnit(v.maximum_displacement.value,v.maximum_displacement.unit)]);
 rows.push(...sideRows(record));
 if(v.reaction_force_total)rows.push([W.reaction_force_total,v.reaction_force_total.length===1?shownUnit(v.reaction_force_total[0],'N'):vectorText(v.reaction_force_total,sideRounding(record).support_force,'N')]);
 if(v.surface)rows.push([W.surface,`${v.surface.type}${v.surface.radius!==undefined?`, R ${shownUnit(v.surface.radius,'m')}`:''}`]);
 return rows;
}
/** The laminate tables (A, B, D, A_s) as shown: {name: rows of texts}. */
export function laminateTables(record){
 const l=record.values.laminate;if(!l)return null;
 const unit={extensional_stiffness:'N/m',coupling_stiffness:'N',bending_stiffness:'N m',transverse_shear_stiffness:'N/m'};
 const label={extensional_stiffness:'A',coupling_stiffness:'B',bending_stiffness:'D',transverse_shear_stiffness:'A_s'};
 return Object.fromEntries(Object.entries(l).map(([k,m])=>[k,{label:label[k]??k,unit:unit[k]??'',rows:m.map(r=>r.map(shown))}]));
}
/** The estimate line before a run. */
export function estimateText(seconds,triangles){
 if(seconds===null||seconds===undefined)return '';
 const time=seconds<1?'under a second':seconds<45?`about ${Math.round(seconds)} s`:seconds<90?'about a minute':`about ${Math.round(seconds/60)} minutes`;
 return words('estimate',{time,triangles});
}
