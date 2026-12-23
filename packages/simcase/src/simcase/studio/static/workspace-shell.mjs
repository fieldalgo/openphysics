// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Plates and shells: the documents it edits (mechanics.plate2d, mechanics.shell3d), the records it draws
// (studio-shell-run-v1, written by shell_runs.py) and its words. Both types are static: a rectangle (a plate's
// planform, or a shell's parameter rectangle mapped onto a plane, a cylinder about x or a sphere), a structured grid
// of subdivision_count cells, an isotropic section or a ply stack, edges, and loads. The setters refuse values outside
// their form in named words before the document changes; the document text is JSON.stringify(doc, null, 2) and a
// final newline, the layout of the shipped examples.

export const RECORD='studio-shell-run-v1';
export const PLATE='mechanics.plate2d',SHELL='mechanics.shell3d';
export const TYPES=Object.freeze([PLATE,SHELL]);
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
 en:Object.freeze({app:'Plates and shells',card_status:'Static plates and shells · laminates',
  card_description:'Open a plate or shell example or document, edit its section, plies, edges and loads, run it, and read the deflection and the forces per width on the deformed surface.',
  card_scope:'Rectangular plates · cylinder, sphere or plane shells · isotropic or ply stacks · static only',
  open_example:'Open example',open_file:'Open document',save_session:'Save session',open_session:'Open session',save_document:'Save document',
  run:'Run',running:'Running…',kind_plate:'Plate',kind_shell:'Shell',planform:'Rectangle',cells:'Grid cells',surface:'Surface',
  section:'Section',isotropic:'Isotropic',laminate:'Ply stack',plies:'Plies',ply:'Ply',materials:'Ply materials',material_axis:'Material axis',
  supports:'Supports',membrane_supports:'Membrane supports',held:'Held',loads:'Loads',gauge_pressure:'Pressure',traction:'Traction',
  point_forces:'Point forces',temperature_change:'Temperature change',temperature_gradient:'Temperature gradient',
  youngs_modulus:'Young\'s modulus E',poisson_ratio:'Poisson\'s ratio ν',thickness:'Thickness',shear_correction_factor:'Shear correction k',
  radius:'Radius',rotation:'Rotation',material:'Material',length_unit:'Length unit',field:'Colour by',component:'Component',
  magnitude:'magnitude',scale:'Deformation scale',view:'View',top:'Top',iso:'Iso',probe:'Click the surface to read a value',
  values:'Values',strain_energy:'Strain energy',maximum_displacement:'Largest displacement',reaction_force_total:'Summed reaction',
  laminate_tables:'Laminate stiffness',through_thickness:'Through the thickness',strain_line:'Strain ε(z) = ε⁰ + z κ at triangle {t}',
  plies_only:'Plies only: a shell result has no mid-surface strain.',frame_note:'Shell forces and moments per width are in each facet\'s frame (e1, e2).',
  estimate:'Solving {triangles} triangles takes {time} (estimated from runs on one machine).',too_many:'{triangles} triangles: Studio solves at most {max}.',
  add_ply:'Add ply',remove_ply:'Remove ply',move_up:'Move up',move_down:'Move down',add_force:'Add point force',remove_force:'Remove',
  free:'free',deflection:'Deflection w',displacement:'Displacement',rotation_field:'Rotation',curvature:'Curvature',strain:'Mid-surface strain',
  membrane_force_per_width:'Membrane force per width',moment_per_width:'Moment per width',shear_force_per_width:'Shear force per width',
  transverse_shear_strain:'Transverse shear strain',applied_force:'Applied force',reaction_force:'Reaction force',
  saved:'Saved {file}',opened:'Opened {file}',older_session:'This plates-and-shells session holds a {kind} record, which this Studio does not run; it runs {kinds}.',
  ply_moved:'Ply {from} moved to position {to}.',ply_added:'Ply {n} added.',ply_removed:'Ply {n} removed.',apply:'Apply',
  view_note:'The surface is drawn deformed by the scale shown; values are the run\'s.',
  estimate_checked:'Solving {triangles} triangles, and {second} more for the mesh check, takes {time} (estimated from runs on one machine).',
  mesh_check:'Check the mesh on a second grid',mesh_check_on:'checked on a second grid',
  mesh_check_help:'Solves the document twice and shows how much the displacement changed: a change between two grids, not the error.',
  mesh_question:'Is the mesh fine enough?',grids:'Grids compared',grids_half:'{own}, and half the cells: {second}',grids_twice:'{own}, and twice the cells: {second} ({reason})',
  change:'Change of the displacement',change_value:'{percent} % of its largest value with the closest rigid motion taken out, {total} % with it left in. The {limit} % limit is for the larger.',stress_change:'Change of the largest von Mises stress',
  stress_none:'Stresses and reserve factors were not compared: every ply has its own stiffness, so the forces per width do not give one von Mises stress, and the check computes no ply stresses.',
  stress_note:'Stresses settle more slowly than displacements; nothing is judged by this number.',
  small_half:'At most {limit} %: this speaks for the displacement on the {own} grid. It is a change, not the error. {stress}',
  small_twice:'At most {limit} %: this speaks for the displacement on the {own} grid, whose own error is most of this change. {stress}',
  stress_said:'The largest von Mises stress changed by {percent} % and is not judged.',stress_not_said:'Stresses and reserve factors were not compared.',
  large_half:'Above {limit} %: the {own} grid is not shown to be right. The change is mostly the error of the {second} grid, so {own} may still be good enough.',
  large_twice:'Above {limit} %: the {own} grid is not shown to be right, and the change is mostly its own error.',
  too_coarse:'Above {unsure} %: the {own} grid is not shown to be right, and the grids are too coarse to judge. Refine and check again.',
  rounding:'No displacement to compare: the largest, {largest}, is rounding beside the loads. Stresses and reserve factors were not compared.',
  next_grid:'Next, try {cells} cells: estimated {time} and {memory} for that solve, on one thread.',
  next_simcase:'Studio solves at most {max} triangles and this grid has {triangles}: run the document with simcase.',
  next_limit:'The next grid, {cells} cells, is above simcase\'s limit of {limit} triangles: solve a part of the structure.',
  not_checked:'Not checked. On a coarse mesh of a thin curved shell the displacement can be far wrong and look smooth. Switch on the check under Grid cells and run again.'}),
 ko:Object.freeze({app:'판과 셸',card_status:'정적 판과 셸 · 적층',
  card_description:'판이나 셸 예제 또는 문서를 열고 단면, 플라이, 가장자리, 하중을 고쳐 실행한 뒤, 변형된 면에서 처짐과 폭당 힘을 읽습니다.',
  card_scope:'직사각형 판 · 원통, 구, 평면 셸 · 등방성 또는 플라이 적층 · 정적만',
  open_example:'예제 열기',open_file:'문서 열기',save_session:'세션 저장',open_session:'세션 열기',save_document:'문서 저장',
  run:'실행',running:'실행 중…',kind_plate:'판',kind_shell:'셸',planform:'직사각형',cells:'격자 칸',surface:'곡면',
  section:'단면',isotropic:'등방성',laminate:'플라이 적층',plies:'플라이',ply:'플라이',materials:'플라이 재료',material_axis:'재료 축',
  supports:'지지',membrane_supports:'막 지지',held:'고정',loads:'하중',gauge_pressure:'압력',traction:'표면력',
  point_forces:'집중력',temperature_change:'온도 변화',temperature_gradient:'온도 기울기',
  youngs_modulus:'영률 E',poisson_ratio:'푸아송 비 ν',thickness:'두께',shear_correction_factor:'전단 보정 계수 k',
  radius:'반지름',rotation:'회전',material:'재료',length_unit:'길이 단위',field:'색칠 기준',component:'성분',
  magnitude:'크기',scale:'변형 배율',view:'보기',top:'위',iso:'등각',probe:'면을 눌러 값을 읽으세요',
  values:'값',strain_energy:'변형 에너지',maximum_displacement:'가장 큰 변위',reaction_force_total:'반력 합',
  laminate_tables:'적층 강성',through_thickness:'두께 방향',strain_line:'삼각형 {t}의 변형률 ε(z) = ε⁰ + z κ',
  plies_only:'플라이만: 셸 결과에는 중앙면 변형률이 없습니다.',frame_note:'셸의 폭당 힘과 모멘트는 각 면의 좌표계(e1, e2) 성분입니다.',
  estimate:'삼각형 {triangles}개를 푸는 데 {time} 걸립니다(한 기계에서 잰 실행으로 어림).',too_many:'삼각형 {triangles}개: Studio는 최대 {max}개를 풉니다.',
  add_ply:'플라이 추가',remove_ply:'플라이 삭제',move_up:'위로',move_down:'아래로',add_force:'집중력 추가',remove_force:'삭제',
  free:'자유',deflection:'처짐 w',displacement:'변위',rotation_field:'회전',curvature:'곡률',strain:'중앙면 변형률',
  membrane_force_per_width:'폭당 막력',moment_per_width:'폭당 모멘트',shear_force_per_width:'폭당 전단력',
  transverse_shear_strain:'횡전단 변형률',applied_force:'가한 힘',reaction_force:'반력',
  saved:'{file} 저장함',opened:'{file} 열었음',older_session:'이 판·셸 세션에는 {kind} 기록이 있는데, 이 Studio는 그 종류를 실행하지 않습니다. 실행하는 종류: {kinds}.',
  ply_moved:'플라이 {from}을(를) {to}번째로 옮김.',ply_added:'플라이 {n} 추가함.',ply_removed:'플라이 {n} 삭제함.',apply:'적용',
  view_note:'면은 보이는 배율로 변형해 그리고, 값은 실행 결과 그대로입니다.',
  estimate_checked:'삼각형 {triangles}개와 메시 검사용 {second}개를 푸는 데 {time} 걸립니다(한 기계에서 잰 실행으로 어림).',
  mesh_check:'두 번째 격자로 메시 검사',mesh_check_on:'두 번째 격자로 검사함',
  mesh_check_help:'문서를 두 번 풀어 변위가 얼마나 달라졌는지 보여 줍니다. 두 격자 사이의 변화이며 오차가 아닙니다.',
  mesh_question:'메시가 충분히 고운가?',grids:'비교한 격자',grids_half:'{own}, 그리고 절반의 칸: {second}',grids_twice:'{own}, 그리고 두 배의 칸: {second} ({reason})',
  change:'변위의 변화',change_value:'가장 가까운 강체 운동을 빼면 가장 큰 값의 {percent} %, 넣으면 {total} %. {limit} % 한도는 둘 중 큰 값에 씁니다.',stress_change:'최대 von Mises 응력의 변화',
  stress_none:'응력과 여유 계수는 비교하지 않았습니다. 플라이마다 강성이 달라 폭당 힘으로는 하나의 von Mises 응력을 정할 수 없고, 이 검사는 플라이 응력을 계산하지 않습니다.',
  stress_note:'응력은 변위보다 늦게 자리 잡습니다. 이 수로는 아무것도 판정하지 않습니다.',
  small_half:'{limit} % 이하: {own} 격자의 변위를 뒷받침합니다. 변화량이며 오차가 아닙니다. {stress}',
  small_twice:'{limit} % 이하: {own} 격자의 변위를 뒷받침합니다. 이 변화의 대부분은 그 격자 자신의 오차입니다. {stress}',
  stress_said:'최대 von Mises 응력은 {percent} % 변했으며 판정하지 않습니다.',stress_not_said:'응력과 여유 계수는 비교하지 않았습니다.',
  large_half:'{limit} % 초과: {own} 격자가 옳다고 확인되지 않았습니다. 변화의 대부분은 {second} 격자의 오차이므로 {own} 격자는 그래도 충분할 수 있습니다.',
  large_twice:'{limit} % 초과: {own} 격자가 옳다고 확인되지 않았습니다. 변화의 대부분은 그 격자 자신의 오차입니다.',
  too_coarse:'{unsure} % 초과: {own} 격자가 옳다고 확인되지 않았고, 두 격자가 너무 성겨 판단할 수 없습니다. 더 곱게 하고 다시 검사하세요.',
  rounding:'비교할 변위가 없습니다. 가장 큰 변위 {largest}은(는) 하중에 견주면 반올림 오차입니다. 응력과 여유 계수는 비교하지 않았습니다.',
  next_grid:'다음에는 {cells}칸을 시도하세요. 그 풀이는 스레드 하나로 {time}, {memory}로 어림합니다.',
  next_simcase:'Studio는 삼각형을 최대 {max}개 푸는데 이 격자는 {triangles}개입니다. simcase로 문서를 실행하세요.',
  next_limit:'다음 격자 {cells}칸은 simcase의 한도인 삼각형 {limit}개를 넘습니다. 구조의 일부만 푸세요.',
  not_checked:'검사하지 않았습니다. 얇은 곡면 셸의 성긴 메시에서는 변위가 크게 틀려도 매끄러워 보일 수 있습니다. 격자 칸에서 검사를 켜고 다시 실행하세요.'}),
});
export const W=STRINGS.en;
export const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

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
 if(!isObject(e)||!TYPES.includes(e.type))fail(`Plates and shells runs ${TYPES.join(' and ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 const newer=LAMINATE_KEYS.find(k=>k in e)??(isObject(doc.study)&&doc.study.type==='ply_discount'?'ply_discount':null);
 if(newer)fail(`Studio does not show named laminates or ply failure yet: this document uses ${JSON.stringify(newer)}. Run it with simcase; the file is unchanged.`);
 return {name,e,path:`physics.${name}`};
}
export const kindOf=doc=>{try{return entryOf(doc).e.type;}catch{return null;}};
export const kindWords=kind=>({[PLATE]:W.kind_plate,[SHELL]:W.kind_shell})[kind]??kind;
export const layered=doc=>Array.isArray(entryOf(doc).e.layers);

export const UNITS=Object.freeze({
 length:{m:1,cm:1e-2,mm:1e-3,um:1e-6},modulus:{Pa:1,kPa:1e3,MPa:1e6,GPa:1e9},pressure:{Pa:1,kPa:1e3,MPa:1e6},
 force:{N:1,mN:1e-3,kN:1e3},angle:{deg:Math.PI/180,rad:1},temperature_change:{K:1},
 temperature_gradient:{'K/m':1,'K/mm':1e3},expansion:{'1/K':1,'ppm/K':1e-6}});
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
 return {text:`${m[1]} ${u}`,si:v*units[u],unit:u,number:v};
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
 out.mesh={subdivision_count:[nx,ny]};
 return out;
}
/** Whether the document asks for its mesh to be checked on a second grid. */
export const meshChecked=doc=>doc.results?.mesh_check===true;
/** The mesh check switched on or off; off removes the key, and a results block it leaves empty. */
export function setMeshCheck(doc,on){
 const out=copy(doc);
 if(on)out.results={...out.results,mesh_check:true};
 else if(out.results){delete out.results.mesh_check;if(!Object.keys(out.results).length)delete out.results;}
 return out;
}
/** A quantity of the physics entry; '' removes an optional load. */
export function setQuantity(doc,key,raw){
 const out=copy(doc),{e}=entryOf(out),spec=ENTRY_QUANTITIES[key];
 if(!spec)fail(`The screen sets ${Object.keys(ENTRY_QUANTITIES).join(', ')} with this field.`);
 if(raw===''||raw===null){
  if(['youngs_modulus','thickness'].includes(key))fail(`An isotropic section keeps its ${W[key].toLowerCase()}.`);
  delete e[key];return out;}
 if(['youngs_modulus','thickness'].includes(key)&&Array.isArray(e.layers))fail(`A ply stack takes its ${W[key].toLowerCase()} from its plies.`);
 if(key.startsWith('temperature_')&&!Array.isArray(e.layers))fail('A temperature load needs a ply stack (the plies give the expansion coefficients).');
 e[key]=quantity(raw,spec[0],W[key].toLowerCase(),{sign:spec[1]}).text;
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
 if(e.type!==SHELL)fail('A plate lies in its rectangle; a surface belongs to a shell.');
 if(!SURFACES.includes(type))fail(`A surface is ${SURFACES.join(', ')}.`);
 if(type==='plane'){e.surface={type};return out;}
 e.surface={type,radius:quantity(radiusRaw,'length','the radius',{sign:'positive'}).text};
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
  if(e.type===SHELL)e.material_axis=[1,0,0];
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
 if(e.type!==SHELL||!Array.isArray(e.layers))fail('The material axis orients a laminated shell\'s plies.');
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
/** A shell side's held components: ['clamped'] or distinct components of ux..rz; [] frees the side. */
export function setHeld(doc,side,list){
 const out=copy(doc),{e}=entryOf(out);sideOf(side);
 if(e.type!==SHELL)fail('A plate takes supports per side.');
 const v=(list||[]).map(String);
 if(!v.length){delete e.held?.[side];return out;}
 if(v.includes('clamped')&&v.length>1)fail('A side is clamped or holds components, not both.');
 if(!v.includes('clamped')){const bad=v.find(c=>!COMPONENTS.includes(c));if(bad)fail(`${bad} is not a component (${COMPONENTS.join(', ')}).`);}
 if(new Set(v).size!==v.length)fail('Each held component once.');
 const ordered=v.includes('clamped')?['clamped']:COMPONENTS.filter(c=>v.includes(c));
 (e.held??={})[side]=ordered;
 e.held=Object.fromEntries(SIDES.filter(s=>s in e.held).map(s=>[s,e.held[s]]));return out;
}
/** A shell's traction [x, y, z] (pressures); null removes it. */
export function setTraction(doc,list){
 const out=copy(doc),{e}=entryOf(out);
 if(e.type!==SHELL)fail('A plate takes a pressure; a traction belongs to a shell.');
 if(list===null){delete e.traction;return out;}
 if(!Array.isArray(list)||list.length!==3)fail('Give the traction as x, y and z.');
 e.traction=list.map((v,k)=>quantity(v,'pressure',`the traction ${'xyz'[k]}`).text);return out;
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

// -- unit switching (P4): the document rewritten in another unit, the same case
/** The length unit of the rectangle (point force positions carry their own unit). */
export function setLengthUnit(doc,unit){
 const out=copy(doc),from=UNITS.length[out.geometry.length_unit??'m'],to=UNITS.length[unit];
 if(to===undefined)fail(`${unit} is not a length unit (${Object.keys(UNITS.length).join(', ')}).`);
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
 else if(kind==='length'){at(e,'thickness');for(const l of e.layers??[])at(l,'thickness');if(e.surface?.radius)at(e.surface,'radius');for(const p of e.point_forces??[])at(p,'position');}
 else if(kind==='pressure'){at(e,'gauge_pressure');at(e,'traction');}
 else if(kind==='force'){for(const p of e.point_forces??[])at(p,'force');}
 else if(kind==='angle'){for(const l of e.layers??[])at(l,'rotation');}
 else if(kind==='temperature_gradient')at(e,'temperature_gradient');
 else if(kind==='temperature_change')at(e,'temperature_change');
 else if(kind==='expansion'){for(const m of Object.values(out.materials||{})){if(m.orthotropic)at(m.orthotropic,'linear_expansion_coefficient');else at(m,'linear_expansion_coefficient');}}
 else fail(`No unit menu for ${kind}.`);
 return out;
}

// -- the model tree (K2)
/** [key, label, text] rows; a row the check refuses is marked. */
export function treeRows(doc,refused=null){
 const {e,path}=entryOf(doc),rows=[];
 const mark=(...paths)=>refused?.path&&paths.some(p=>String(refused.path)===p||String(refused.path).startsWith(p+'.')||String(refused.path).startsWith(p+'['))?' ⚠':'';
 const d=doc.geometry?.domain||{},[nx,ny]=doc.mesh?.subdivision_count||[];
 rows.push(['kind',W.app,kindWords(e.type)]);
 rows.push(['planform',W.planform,`${d.xmin}…${d.xmax} × ${d.ymin}…${d.ymax} ${doc.geometry?.length_unit??'m'}`+mark('geometry')]);
 rows.push(['cells',W.cells,`${nx} × ${ny} (${2*nx*ny} triangles)${meshChecked(doc)?`, ${W.mesh_check_on}`:''}`+mark('mesh','results.mesh_check')]);
 if(e.type===SHELL)rows.push(['surface',W.surface,`${e.surface?.type}${e.surface?.radius?`, R ${e.surface.radius}`:''}`+mark(`${path}.surface`)]);
 if(Array.isArray(e.layers)){
  rows.push(['section',W.section,`${W.laminate}, ${e.layers.length} plies`+mark(`${path}.layers`)]);
  e.layers.forEach((l,i)=>rows.push([`ply.${i}`,`${W.ply} ${i+1}`,`${l.material}, ${l.thickness}, ${l.rotation??'0 deg'}`+mark(`${path}.layers[${i}]`)]));
  for(const [m,v] of Object.entries(doc.materials||{}))rows.push([`material.${m}`,`${W.materials}: ${m}`,(v.orthotropic?`orthotropic, E1 ${v.orthotropic.youngs_modulus[0]}`:`isotropic, E ${v.youngs_modulus}`)+mark(`materials.${m}`)]);
  if(e.type===SHELL)rows.push(['axis',W.material_axis,`[${(e.material_axis||[]).join(', ')}]`+mark(`${path}.material_axis`)]);
 }else rows.push(['section',W.section,`${W.isotropic}, E ${e.youngs_modulus}, ν ${e.poisson_ratio}, t ${e.thickness}`+mark(`${path}.youngs_modulus`,`${path}.poisson_ratio`,`${path}.thickness`)]);
 if(e.type===PLATE){
  rows.push(['supports',W.supports,SIDES.map(s=>`${s} ${e.supports?.[s]??W.free}`).join(', ')+mark(`${path}.supports`)]);
  if(Array.isArray(e.layers))rows.push(['membrane',W.membrane_supports,SIDES.map(s=>`${s} ${e.membrane_supports?.[s]??W.free}`).join(', ')+mark(`${path}.membrane_supports`)]);
 }else rows.push(['held',W.held,SIDES.map(s=>`${s} ${(e.held?.[s]||[W.free]).join('/')}`).join(', ')+mark(`${path}.held`)]);
 const loads=[];
 if(e.gauge_pressure)loads.push(`${W.gauge_pressure} ${e.gauge_pressure}`);
 if(e.traction)loads.push(`${W.traction} [${e.traction.join(', ')}]`);
 if(e.point_forces)loads.push(`${e.point_forces.length} ${W.point_forces.toLowerCase()}`);
 if(e.temperature_change)loads.push(`ΔT ${e.temperature_change}`);
 if(e.temperature_gradient)loads.push(`∂T/∂z ${e.temperature_gradient}`);
 rows.push(['loads',W.loads,(loads.join(', ')||'none')+mark(`${path}.gauge_pressure`,`${path}.traction`,`${path}.point_forces`,`${path}.temperature_change`,`${path}.temperature_gradient`)]);
 return rows;
}
/** The form field a refusal's path names: the tree row and the input (P6). */
export function fieldOfPath(doc,refusedPath){
 const p=String(refusedPath??'');let name='';try{name=entryOf(doc).name;}catch{}
 const base=`physics.${name}`;
 const rules=[[/^mesh/,'cells','subdivision_count'],[/^results\.mesh_check/,'cells','mesh_check'],[/^geometry/,'planform','domain'],[/^materials\.([^.]+)/,m=>`material.${m[1]}`,'material'],
  [new RegExp(`^${base}\\.layers\\[(\\d+)\\]`),m=>`ply.${m[1]}`,'layer'],[new RegExp(`^${base}\\.layers`),'section','layers'],
  [new RegExp(`^${base}\\.(youngs_modulus|poisson_ratio|thickness|shear_correction_factor)`),'section',m=>m[1]],
  [new RegExp(`^${base}\\.surface`),'surface','surface'],[new RegExp(`^${base}\\.material_axis`),'axis','material_axis'],
  [new RegExp(`^${base}\\.supports`),'supports','supports'],[new RegExp(`^${base}\\.membrane_supports`),'membrane','membrane_supports'],
  [new RegExp(`^${base}\\.held`),'held','held'],
  [new RegExp(`^${base}\\.(gauge_pressure|traction|point_forces|temperature_change|temperature_gradient)`),'loads',m=>m[1]],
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
export const isRecord=r=>isObject(r)&&r.result===RECORD&&TYPES.includes(r.kind)&&isObject(r.mesh)&&isObject(r.nodal)&&isObject(r.triangle);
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
/** The values table: [label, text] rows, numbers to DIGITS digits (P3). */
export function valueRows(record){
 const v=record.values,rows=[[W.app,kindWords(record.kind)]];
 rows.push(['Engine',v.engine]);
 rows.push([W.cells,`${v.mesh.nodes} vertices, ${v.mesh.triangles} triangles`]);
 if(v.strain_energy)rows.push([W.strain_energy,shownUnit(v.strain_energy.value,v.strain_energy.unit)]);
 if(v.maximum_displacement)rows.push([W.maximum_displacement,shownUnit(v.maximum_displacement.value,v.maximum_displacement.unit)]);
 if(v.reaction_force_total)rows.push([W.reaction_force_total,v.reaction_force_total.length===1?shownUnit(v.reaction_force_total[0],'N'):`[${v.reaction_force_total.map(shown).join(', ')}] N`]);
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
const spell=(lang,key,vars={})=>STRINGS[lang][key].replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
/** A fraction in %, to three digits, as the engine's sentence writes it. */
export const percentText=v=>Number.isFinite(v)?String(Number((100*v).toPrecision(3))):'?';
const cellsText=c=>`${c[0]} × ${c[1]}`;
const TIME={en:['under 1 s','s','min','h'],ko:['1초 미만','초','분','시간']};
const timeText=(s,lang)=>{const [under,sec,min,h]=TIME[lang];return s<1?under:s<100?`${s.toFixed(0)} ${sec}`:s<6000?`${(s/60).toFixed(0)} ${min}`:`${(s/3600).toFixed(0)} ${h}`;};
const memoryText=(mb,lang)=>mb<100?(lang==='ko'?'0.1 GB 미만':'under 0.1 GB'):`${(mb/1000).toFixed(1)} GB`;
/** What the page says about a run's mesh: null for a plate or a plane shell that was not checked, else {checked, shown, rows
 *  of [label, text], verdict, next}. `shown` is false where the grid is not shown to be right, null without a check or without
 *  a displacement to compare; the verdict and the numbers are the record's. A curved shell without the check, a record from before it included, gets one line. */
export function meshCheckView(record,lang='en'){
 const c=record.values.mesh_check,t=(key,vars)=>spell(lang,key,vars);
 if(!c?.checked){
  const curved=record.kind===SHELL&&(record.values.surface?.type??entryOf(record.document).e.surface?.type)!=='plane';
  return curved?{checked:false,shown:null,rows:[],verdict:t('not_checked'),next:null}:null;
 }
 const half=c.second_grid==='half',own=cellsText(c.cells),second=cellsText(c.second_cells),limit=percentText(c.displacement_change_limit);
 const rows=[[t('grids'),t(half?'grids_half':'grids_twice',{own,second,reason:c.reason})]];
 if(c.verdict==='rounding')return {checked:true,shown:null,rows,verdict:t('rounding',{largest:shownUnit(c.largest_displacement,'m')}),next:null};
 const none=c.von_mises_stress_change===undefined,stress=percentText(c.von_mises_stress_change);
 rows.push([t('change'),t('change_value',{percent:percentText(c.displacement_change),total:percentText(c.displacement_change_with_rigid_motion),limit})],
  [t('stress_change'),none?t('stress_none'):`${stress} %. ${t('stress_note')}`]);
 const shown=c.verdict==='speaks_for_displacement';
 const key=c.verdict==='too_coarse'?'too_coarse':`${shown?'small':'large'}_${half?'half':'twice'}`;
 let next=null;const n=c.next_step;
 if(n){
  const cells=cellsText(n.cells),triangles=2*n.cells[0]*n.cells[1];
  next=n.triangle_limit!==undefined?t('next_limit',{cells,limit:n.triangle_limit}):t('next_grid',{cells,time:timeText(n.seconds,lang),memory:memoryText(n.megabytes,lang)})+
   (triangles>MAX_TRIANGLES?` ${t('next_simcase',{max:MAX_TRIANGLES,triangles})}`:'');
 }
 return {checked:true,shown,rows,verdict:t(key,{own,second,limit,unsure:percentText(c.too_coarse_limit),stress:none?t('stress_not_said'):t('stress_said',{percent:stress})}),next};
}
/** The estimate line before a run; with the mesh check it names both grids' triangles. */
export function estimateText(seconds,triangles,second=null){
 if(seconds===null||seconds===undefined)return '';
 const time=seconds<1?'under a second':seconds<45?`about ${Math.round(seconds)} s`:seconds<90?'about a minute':`about ${Math.round(seconds/60)} minutes`;
 return second?words('estimate_checked',{time,triangles,second}):words('estimate',{time,triangles});
}
