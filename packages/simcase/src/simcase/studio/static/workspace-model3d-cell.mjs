// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's periodic cells: effective stiffness (mechanics.homogenization3d) and conductivity
// (thermal.homogenization3d), solved by the run route (simcase.studio.homogenization3d_runs, homogenization3d_heat_runs).
// The page opens and runs them; their inputs are edited in the file, but for the shapes and the element size.
// workspace-model3d-wave.mjs hands these kinds' rows, records, values and words here.
// The record keeps every menu entry (a unit load): case_node_fields and case_triangle_fields (cases x surface nodes or
// triangles) of the part of the cell the document draws. The words of this module are in STRINGS (equal keys).

export const CELL_STIFFNESS='mechanics.homogenization3d';
export const CELL_CONDUCTIVITY='thermal.homogenization3d';
export const CELL_STIFFNESS_RECORD='mechanics-homogenization3d-run-v1';
export const CELL_CONDUCTIVITY_RECORD='thermal-homogenization3d-run-v1';
export const STRINGS=Object.freeze({
 en:Object.freeze({stiffness:'Cell stiffness (3D)',conductivity:'Cell conductivity (3D)',
  whole:'the whole cell',mirrored_octant:'an octant, mirrored',materials:'Materials',case:'Load',
  strain:'unit strain {name}',gradient:'1 K/m along {name}',heated:'heated by 1 K, free',
  von_mises:'von Mises stress',fluctuation:'|u| of the periodic part',flux:'|heat flux|',temperature:'Temperature, periodic part',
  run:'Effective {what}',what_stiffness:'The stiffness of a periodic microstructure from one cell (mechanics.homogenization3d); with the materials\' expansion and conductivity, those of the cell too. The cell takes no loads or supports.',
  what_conductivity:'The thermal conductivity of a periodic microstructure from one cell (thermal.homogenization3d).',
  in_file:'Shown as the file has them; edit them there.',
  tensor_stiffness:'Effective stiffness (Pa), engineering shear',tensor_conductivity:'Effective conductivity (W/(m K))',expansion:'Effective expansion (1/K), engineering shear',
  fraction:'Volume fraction of {name}',size:'Cell size',cell_mesh:'Mesh of the whole cell',counts:'{nodes} nodes, {tetrahedra} tetrahedra',asymmetry:'Relative asymmetry',
  drawn_note:'The view shows the part of the cell the document draws. The fields are those of the load chosen, for a strain of 1, 1 K/m or 1 K.',
  keep:'Keep as material',keep_note:'The result as one material of another document: open that document, then Materials, From a periodic cell.',
  kept:'Kept as a material. Open the part\'s document, then Materials.',recompute:'Recompute this run to keep it as a material.'}),
 ko:Object.freeze({stiffness:'셀 유효 강성 (3D)',conductivity:'셀 유효 열전도도 (3D)',
  whole:'셀 전체',mirrored_octant:'8분의 1을 거울 반사',materials:'재료',case:'하중',
  strain:'단위 변형률 {name}',gradient:'{name} 방향 1 K/m',heated:'1 K 데움, 자유',
  von_mises:'von Mises 응력',fluctuation:'주기 성분의 |u|',flux:'|열류|',temperature:'온도의 주기 성분',
  run:'유효 {what}',what_stiffness:'주기 미세구조의 강성을 셀 하나에서 구합니다(mechanics.homogenization3d). 재료가 열팽창과 열전도도를 주면 셀의 값도 구합니다. 셀은 하중과 지지를 받지 않습니다.',
  what_conductivity:'주기 미세구조의 열전도도를 셀 하나에서 구합니다(thermal.homogenization3d).',
  in_file:'파일에 있는 그대로입니다. 파일에서 고치세요.',
  tensor_stiffness:'유효 강성 (Pa), 공학 전단',tensor_conductivity:'유효 열전도도 (W/(m K))',expansion:'유효 열팽창 (1/K), 공학 전단',
  fraction:'{name}의 부피 비',size:'셀 크기',cell_mesh:'셀 전체의 메시',counts:'절점 {nodes}개, 사면체 {tetrahedra}개',asymmetry:'상대 비대칭',
  drawn_note:'그림은 문서가 그린 셀 부분입니다. 장은 고른 하중의 것이며 변형률 1, 1 K/m 또는 1 K일 때의 값입니다.',
  keep:'재료로 두기',keep_note:'결과를 다른 문서의 재료 하나로 씁니다. 그 문서를 열고 재료의 «주기 셀에서»로 가세요.',
  kept:'재료로 두었습니다. 부품 문서를 열고 재료로 가세요.',recompute:'재료로 두려면 이 실행을 다시 계산하세요.'})});
const W=STRINGS.en;
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
export const CELL_KINDS=Object.freeze([CELL_STIFFNESS,CELL_CONDUCTIVITY]);
export const isCellKind=type=>CELL_KINDS.includes(type);
export const isCellRecord=r=>r?.result===CELL_STIFFNESS_RECORD||r?.result===CELL_CONDUCTIVITY_RECORD;
export const cellName=type=>({[CELL_STIFFNESS]:W.stiffness,[CELL_CONDUCTIVITY]:W.conductivity})[type]??null;
export const cellRunWords=r=>fill(W.run,{what:r.result===CELL_STIFFNESS_RECORD?'stiffness':'conductivity'});
export const CASE_WORD=W.case;

// ---- the document
/** A material's constants, in words. */
function materialWords(m){
 if(!isObject(m))return '—';
 return [['E','youngs_modulus'],['ν','poisson_ratio'],['α','linear_expansion_coefficient'],['k','thermal_conductivity']].filter(([,k])=>m[k]!==undefined)
  .map(([s,k])=>`${s} ${isObject(m[k])?JSON.stringify(m[k]):m[k]}`).join(', ')||'—';
}
/** The tree rows; row(key,label,level,note,problem) adds one. */
export function cellRows(doc,e,row){
 row('wave',cellName(e.type),2,W[e.cell]??String(e.cell??'—'),e.cell===undefined);
 row('wave:material',W.materials,3,Object.entries(doc.materials||{}).map(([n,m])=>`${n} ${materialWords(m)}`).join(' · ')||'—');
}
/** The rows the engine's refusal marks. */
export const markedCellRows=path=>new Set(/^materials/.test(path)?['wave:material']:/^physics/.test(path)?['wave']:[]);
/** The settings page of a row. */
export function cellPage(doc,e,node,{esc,refused=''}){
 const rows=Object.entries(doc.materials||{}).map(([n,m])=>`<p>${esc(n)}: ${esc(materialWords(m))}</p>`).join('');
 return node==='wave:material'?`<h3>${esc(W.materials)}</h3>${refused}${rows}<p class="muted">${esc(W.in_file)}</p>`:
  `<h3>${esc(cellName(e.type))}</h3><p class="muted">${esc(e.type===CELL_STIFFNESS?W.what_stiffness:W.what_conductivity)}</p>${refused}<p>${esc(W[e.cell]??String(e.cell??'—'))}. ${esc(W.in_file)}</p>`;
}

// ---- results
const q=(field,label,unit,where)=>Object.freeze({field,label,unit,title:label,where});
/** The quantities the record keeps, the default first. */
export const CELL_QUANTITIES=Object.freeze({
 [CELL_STIFFNESS_RECORD]:Object.freeze([q('von_mises_stress',W.von_mises,'Pa','triangles'),q('displacement_magnitude',W.fluctuation,'m','nodes')]),
 [CELL_CONDUCTIVITY_RECORD]:Object.freeze([q('heat_flux_magnitude',W.flux,'W/m²','triangles'),q('temperature_fluctuation',W.temperature,'K','nodes')])});
export const caseLabel=(name,result)=>name==='1 K'?W.heated:fill(result===CELL_STIFFNESS_RECORD?W.strain:W.gradient,{name});
export const cellMenu=r=>(r.values.cases||[]).map(c=>({index:c.index,label:caseLabel(c.name,r.result)}));
/** One field of one case from the record: per surface node or per surface triangle; null when it has none. */
export function cellValues(r,field,entry){
 const s=r.surface,n=(r.values.cases||[]).length;
 if(!Number.isInteger(entry)||entry<1||entry>n)throw new Error(`case: 1 to ${n}`);
 const packed=s?.case_node_field===field?s.case_node_fields:s?.case_triangle_field===field?s.case_triangle_fields:null;
 if(typeof packed!=='string')return null;
 const bin=atob(packed),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 const all=new Float32Array(bytes.buffer),size=all.length/n;return all.subarray((entry-1)*size,entry*size);
}
/** The record keys a drawn surface does not carry. */
export const CELL_PACKED=Object.freeze(['case_node_fields','case_triangle_fields','case_node_field','case_triangle_field',
 ...['von_mises_stress','displacement_magnitude','heat_flux_magnitude','temperature_fluctuation'].flatMap(f=>[`${f}_min`,`${f}_max`])]);
export const cellNote=()=>W.drawn_note;
/** The values table: volume fractions, the cell and its mesh. */
export function cellValueRows(v){
 return [...Object.entries(v.regions||{}).map(([n,r])=>[fill(W.fraction,{name:n}),String(sig(r.fraction))]),
  [W.size,`${v.cell_size.values.map(x=>sig(x)).join(' × ')} ${v.cell_size.unit}`],
  [W.cell_mesh,fill(W.counts,{nodes:v.cell_mesh.nodes,tetrahedra:v.cell_mesh.tetrahedra})],[W.asymmetry,Number(v.relative_asymmetry).toExponential(2)]];
}
/** The tensors as tables: [{title, head, rows}], six significant digits. */
export function cellTables(v){
 const table=(title,order,rows)=>({title,head:['',...order],rows:rows.map((row,i)=>[order[i],...row.values.map(x=>String(sig(x)))])}),out=[];
 if(v.elasticity_tensor)out.push(table(W.tensor_stiffness,v.component_order,v.elasticity_tensor));
 if(v.linear_expansion_coefficient)out.push({title:W.expansion,head:['',...v.component_order],rows:[['α',...v.linear_expansion_coefficient.values.map(x=>String(sig(x)))]]});
 if(v.thermal_conductivity)out.push(table(W.tensor_conductivity,v.thermal_conductivity_component_order??v.component_order,v.thermal_conductivity));
 return out;
}
/** The probe's line. */
export function cellProbeText(a,at){
 if(a.von_mises_stress)return `${caseLabel(a.case,CELL_STIFFNESS_RECORD)}: von Mises ${sig(a.von_mises_stress.value,4)} Pa, |u| = ${sig(a.displacement_magnitude.value,4)} m, `+
  `σ = (${Object.entries(a.stress.value).map(([c,x])=>`${c} ${sig(x,4)}`).join(', ')}) Pa ${at}`;
 return `${caseLabel(a.case,CELL_CONDUCTIVITY_RECORD)}: q = (${a.heat_flux.value.map(x=>sig(x,4)).join(', ')}) W/m², T = ${sig(a.temperature_fluctuation.value,4)} K ${at}`;
}
/** Compare: the diagonals of the two tensors; row(label, a, b, unit) makes one. */
export function cellCompareRows(a,b,row){
 const of=v=>v.elasticity_tensor??v.thermal_conductivity??[],unit=a.result===CELL_STIFFNESS_RECORD?' Pa':' W/(m K)',letter=a.result===CELL_STIFFNESS_RECORD?'C':'K';
 return (a.values.component_order||[]).map((c,i)=>row(`${letter}(${c}, ${c})`,of(a.values)[i]?.values[i],of(b.values)[i]?.values[i],unit));
}
/** The part of the results page that keeps the run as a material; `problem` is the refusal of the last try. */
export const keepHtml=(live,problem,esc)=>`<div class="m3-actions"><button type="button" data-m3-keep-material${live?'':' disabled'} aria-describedby="m3-keep-why">${esc(W.keep)}</button></div>`+
 `<p class="muted" id="m3-keep-why">${esc(live?W.keep_note:W.recompute)}</p>${problem?`<p class="m3-refused" role="alert" id="m3-keep-problem">${esc(problem)}</p>`:''}`;
export const KEPT=W.kept;
