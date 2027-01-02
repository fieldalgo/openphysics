// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Structure (E1): a mechanics.elasticity3d document, solved by the run route
// (simcase.studio.elasticity3d_runs). No heat: Studio writes the one physics entry at physics.solid.
// Pure functions of the document (each edit a new document, one Undo step):
//   - Adding Structure replaces the model's physics entry (a heat model's settings are dropped with a
//     note; Undo restores them) by {type: mechanics.elasticity3d, supports: {}}. Removing it deletes
//     physics.solid (and physics when nothing else is left), so add then remove gives the document back.
//   - Supports: Fixed and Roller on a boundary name, as Solid mechanics writes them. Loads: a traction
//     (three components, N/m² units) and a gauge pressure on a boundary name, one body force density.
//   - E and ν per material (the thermal stress setters; workspace-model3d-stress.mjs).
// The results reuse the thermal stress run's drawing (stressSurface, stressCut, deformation): the
// record keeps u per surface node and the von Mises stress per surface triangle; it has no temperature.
// The words of this module are in STRINGS (English and Korean, the same keys).
import {writtenNumber,componentsOf} from './workspace-number.mjs';
import {keepElementOrder,recordKind} from './workspace-model3d-cells.mjs';
import {orthotropicWords} from './workspace-model3d-moisture.mjs';
import {axesNote} from './workspace-model3d-directions.mjs';
import {stressSurface,stressCut,deformation,lengthText,supportLabels,rollerAxis,
 QUANTITIES as STRESS_QUANTITIES} from './workspace-model3d-stress.mjs';
import {unitsOf} from './workspace-units.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';

export const ELASTIC='mechanics.elasticity3d';
export const ELASTIC_RECORD='mechanics-elasticity3d-run-v1';
export const SOLID_KEY='solid';
/** The words of Structure and Natural frequencies, in English and Korean (equal key sets; K9). */
export const STRINGS=Object.freeze({
 en:Object.freeze({
  structure:'Structure (3D)',modes:'Natural frequencies (3D)',heat:'Heat transfer (3D)',
  elastic_material:'Elastic material',modes_material:'Elastic material and density',
  from_materials_e:'from Materials (E, ν)',from_materials_m:'from Materials (E, ν, ρ)',
  not_set_support:'not set: add a support',held:'Held components',free:'Free',free_note:'every other outer face',
  fixed:'Fixed',roller:'Roller',all_directions:'all directions',normal:'normal',
  traction:'Traction',pressure:'Gauge pressure',body_force:'Body force',mode_count:'Mode count',
  removed_heat:'Heat transfer settings removed; Undo restores them.',
  removed_structure:'Structure settings removed; Undo restores them.',
  removed_modes:'Natural frequency settings removed; Undo restores them.',
  removed_prestressed:'Settings of natural frequencies under load removed; Undo restores them.',
  run_structure:'Displacement (deformed) · von Mises stress',run_modes:'Natural frequencies · mode shapes',
  relative:'relative',shape_note:'A mode shape is mass-normalised (φᵀMφ = 1): its size is relative, not a length.',
  frequencies:'Natural frequencies',mode:'Mode',frequency:'Frequency',residual:'Relative residual',
  close_pair:'close pair',mass:'Mass',strain_energy:'Strain energy',force_imbalance:'Force imbalance',
  largest_u:'Largest displacement |u|',largest_vm:'Largest von Mises stress',reaction:'Reaction force',
  no_loads:'A natural frequency search takes no loads.',add_structure:'Add Structure',add_modes:'Add Natural frequencies',
  mixed:'Compare takes two runs of one kind.',
 }),
 ko:Object.freeze({
  structure:'구조 (3D)',modes:'고유진동수 (3D)',heat:'열전달 (3D)',
  elastic_material:'탄성 재료',modes_material:'탄성 재료와 밀도',
  from_materials_e:'재료에서 (E, ν)',from_materials_m:'재료에서 (E, ν, ρ)',
  not_set_support:'미설정: 지지를 추가하세요',held:'고정된 성분',free:'자유',free_note:'나머지 모든 바깥 면',
  fixed:'고정',roller:'롤러',all_directions:'모든 방향',normal:'법선',
  traction:'표면력',pressure:'게이지 압력',body_force:'체적력',mode_count:'모드 수',
  removed_heat:'열전달 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  removed_structure:'구조 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  removed_modes:'고유진동수 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  removed_prestressed:'하중을 받는 고유진동수 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  run_structure:'변위(변형) · von Mises 응력',run_modes:'고유진동수 · 모드 모양',
  relative:'상대값',shape_note:'모드 모양은 질량 정규화(φᵀMφ = 1)라 크기가 길이가 아닌 상대값입니다.',
  frequencies:'고유진동수',mode:'모드',frequency:'진동수',residual:'상대 잔차',
  close_pair:'가까운 쌍',mass:'질량',strain_energy:'변형 에너지',force_imbalance:'힘 불균형',
  largest_u:'최대 변위 |u|',largest_vm:'최대 von Mises 응력',reaction:'반력',
  no_loads:'고유진동수 탐색은 하중을 받지 않습니다.',add_structure:'구조 추가',add_modes:'고유진동수 추가',
  mixed:'비교는 같은 종류의 실행 둘을 받습니다.',
 })});
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));

/** The document's one physics entry (whatever its name), or null. */
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
const keyOf=doc=>{const p=doc?.physics;const keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
export const isStructure=doc=>entryOf(doc)?.type===ELASTIC;
/** The structure or natural frequency entry, or null (sibling of heatOf). */
export const solidOf=doc=>{const e=entryOf(doc);return e&&(e.type===ELASTIC||e.type==='mechanics.modes3d')?e:null;};

/**
 * Put a new physics entry at physics.solid in place of the model's entry: {doc, notice}. The geometry,
 * the materials and every other key are kept as they are; the dropped entry's kind names the notice.
 */
export function replacePhysics(doc,entry){
 const old=entryOf(doc),out=copy(doc);
 out.physics={[SOLID_KEY]:entry};
 const notice=!old?null:old.type===ELASTIC?W.removed_structure:old.type==='mechanics.modes3d'?W.removed_modes:old.type==='mechanics.prestressed_modes3d'?W.removed_prestressed:W.removed_heat;
 return {doc:out,notice};
}
/** Add Structure: {doc, notice}; a document that is already Structure is returned as it is. */
export function addStructure(doc){
 if(isStructure(doc))return {doc,notice:null};
 refuseSwitch(doc,ELASTIC);
 return replacePhysics(doc,keepElementOrder(doc,{type:ELASTIC,supports:{}}));
}
/** Remove the structure or natural frequency entry: physics.solid goes, and physics when it is empty. */
export function removeSolid(doc){
 const key=keyOf(doc);
 if(!solidOf(doc))return {doc,notice:null};
 const out=copy(doc),kind=out.physics[key].type;delete out.physics[key];
 if(!Object.keys(out.physics).length)delete out.physics;
 return {doc:out,notice:kind===ELASTIC?W.removed_structure:W.removed_modes};
}
function withSolid(doc,what){
 const e=solidOf(doc);if(!e)fail(`Add Structure or Natural frequencies first (${what}).`);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}
/** Set (or change) a support on a boundary name: "fixed" or "roller" (Structure and Natural frequencies). */
export function setSolidSupport(doc,name,kind){
 const key=String(name??'').trim();
 if(!key)fail('Enter the boundary name of the support.');
 if(kind!=='fixed'&&kind!=='roller')fail('A support is Fixed or Roller.');
 const {out,e}=withSolid(doc,'a support');
 e.supports={...(isObject(e.supports)?e.supports:{}),[key]:kind};return out;
}
export function removeSolidSupport(doc,name){
 const {out,e}=withSolid(doc,'a support');
 if(isObject(e.supports))delete e.supports[name];return out;
}
const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
const P_UNITS=Object.keys(unitsOf(['traction'],['Pa','kPa','MPa','GPa'])),GAUGE_UNITS=Object.keys(unitsOf(['gauge_pressure'],['Pa','kPa','MPa','GPa']));
const F_UNITS=Object.keys(unitsOf(['body_force_density'],['N/m^3','kN/m^3']));
function quantity(raw,units,what){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${units[0]}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const unit=m[2]===undefined?units[0]:m[2].trim().replace('N/m²','N/m^2').replace('N/m³','N/m^3');
 if(!units.includes(unit))fail(`${unit} is not a unit of ${what} (${units.join(', ')}).`);
 return `${writtenNumber(m[1])} ${unit}`;
}
const requireStructure=doc=>{if(!isStructure(doc))fail(W.no_loads);};
/** Set a traction on a boundary name: three components, each "1 MPa" or a number in Pa. */
export function setTraction(doc,name,components){
 requireStructure(doc);
 const key=String(name??'').trim();if(!key)fail('Enter the boundary name of the traction.');
 if(!Array.isArray(components)||components.length!==3)fail('A traction has three components: x, y and z.');
 const v=components.map(c=>quantity(c,P_UNITS,'a traction component'));
 const {out,e}=withSolid(doc,'a traction');e.traction={...(e.traction||{}),[key]:v};return out;
}
/** Set a gauge pressure on a boundary name ("0.5 MPa"; positive pushes into the body). */
export function setGaugePressure(doc,name,raw){
 requireStructure(doc);
 const key=String(name??'').trim();if(!key)fail('Enter the boundary name of the pressure.');
 const v=quantity(raw,GAUGE_UNITS,'a gauge pressure');
 const {out,e}=withSolid(doc,'a pressure');e.gauge_pressure={...(e.gauge_pressure||{}),[key]:v};return out;
}
/** Set the body force density: three components ("-77000 N/m^3"), or null to remove it. */
export function setBodyForce(doc,components){
 requireStructure(doc);
 const {out,e}=withSolid(doc,'a body force');
 if(components===null){delete e.body_force_density;return out;}
 if(!Array.isArray(components)||components.length!==3)fail('A body force density has three components: x, y and z.');
 e.body_force_density=components.map(c=>quantity(c,F_UNITS,'a body force density component'));return out;
}
/** Remove a traction or a gauge pressure on a boundary name. */
export function removeLoad(doc,key,name){
 if(key!=='traction'&&key!=='gauge_pressure')fail('A load is a traction or a gauge pressure.');
 const {out,e}=withSolid(doc,'a load');
 if(isObject(e[key])){delete e[key][name];if(!Object.keys(e[key]).length)delete e[key];}
 return out;
}

/** The tree labels of the loads: {"traction:x1": "Traction 1", "gauge_pressure:z1": "Gauge pressure 1"}. */
export function loadLabels(doc){
 const e=entryOf(doc),out={};
 Object.keys(isObject(e?.traction)?e.traction:{}).forEach((k,i)=>{out[`traction:${k}`]=`${W.traction} ${i+1}`;});
 Object.keys(isObject(e?.gauge_pressure)?e.gauge_pressure:{}).forEach((k,i)=>{out[`gauge_pressure:${k}`]=`${W.pressure} ${i+1}`;});
 return out;
}
/** The row keys a refusal marks: the check's run part (its path) or the failed run's words. */
export function markedSolidRows(doc,check){
 const marks=new Set(),path=check?.run?.ok===false?check.run.path||'':'';
 let m=/^physics\.[^.]+\.supports\.(.+)$/.exec(path);
 if(m)marks.add(`solid:support:${m[1]}`);else if(/^physics\.[^.]+\.(supports|prescribed_displacement)$/.test(path))marks.add('solid');
 m=/^physics\.[^.]+\.prescribed_displacement\.([^.]+)/.exec(path);if(m)marks.add(`solid:held:${m[1]}`);
 m=/^physics\.[^.]+\.(traction|gauge_pressure)\.(.+)$/.exec(path);if(m)marks.add(`solid:${m[1]}:${m[2]}`);
 if(/^physics\.[^.]+\.(mode_count|body_force_density|traction|gauge_pressure)$/.test(path))marks.add('solid');
 if(/^materials\.[^.]+\.((youngs_modulus|poisson_ratio|mass_density)$|orthotropic)|^physics\.[^.]+\.material_axes/.test(path))marks.add('solid:material');
 return marks;
}
const shown=v=>String(v).replace(/\^3/g,'³').replace(/\^2/g,'²');
/** The components a document's prescribed_displacement holds at zero on each boundary, {name: 'y, z'}. Natural
 * frequencies take it from a file; Studio shows it and keeps it, and does not edit it. */
export function heldComponents(doc){
 const e=solidOf(doc),held=e&&e.type!==ELASTIC&&isObject(e.prescribed_displacement)?e.prescribed_displacement:{};
 return Object.fromEntries(Object.entries(held).map(([k,c])=>[k,['x','y','z'].filter(a=>isObject(c)&&a in c).join(', ')]));
}
/** Whether a connection holds the body: a held component of a link's point, or a spring to ground. */
const heldByConnection=e=>isObject(e.connections)&&(
 Object.values(isObject(e.connections.links)?e.connections.links:{}).some(l=>Array.isArray(l?.held)&&l.held.length>0)
 ||Object.values(isObject(e.connections.springs)?e.connections.springs:{}).some(s=>Array.isArray(s?.between)&&s.between.includes('ground')));
/** The tree rows of Structure or Natural frequencies (in place of Heat transfer's). */
export function solidRows(doc,check=null){
 const e=solidOf(doc);if(!e)return [];
 const modes=e.type!==ELASTIC,marks=markedSolidRows(doc,check),labels=supportLabels(doc);
 const held=Object.entries(heldComponents(doc)),supported=Object.keys(labels).length+held.length>0||heldByConnection(e);
 const keys=modes?['youngs_modulus','poisson_ratio','mass_density']:['youngs_modulus','poisson_ratio'];
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&!isObject(p.orthotropic)&&keys.some(k=>p[k]===undefined)).map(([n])=>n);
 const from=modes?W.from_materials_m:W.from_materials_e;
 const rows=[{key:'solid',label:modes?W.modes:W.structure,level:2,note:supported?'':W.not_set_support,
   problem:marks.has('solid')||!supported},
  {key:'solid:material',label:modes?W.modes_material:W.elastic_material,level:3,
   note:(missing.length?`${from}; not set for ${missing.join(', ')}`:from)+orthotropicWords(doc)+axesNote(doc),problem:marks.has('solid:material')}];
 if(modes)rows.push({key:'solid:modes',label:W.mode_count,level:3,note:String(e.mode_count??''),problem:false});
 for(const [key,kind] of Object.entries(e.supports||{})){
  if(!labels[key])continue;const axis=rollerAxis(key);
  rows.push({key:`solid:support:${key}`,label:labels[key],level:3,
   note:`${key} · ${kind==='fixed'?W.all_directions:axis?`${W.normal} (${axis})`:W.normal}`,problem:marks.has(`solid:support:${key}`)});
 }
 for(const [key,axes] of held)
  rows.push({key:`solid:held:${key}`,label:W.held,level:3,note:`${key} · ${axes} = 0`,problem:marks.has(`solid:held:${key}`)});
 if(!modes){
  const loads=loadLabels(doc);
  for(const [k,v] of Object.entries(e.traction||{}))
   rows.push({key:`solid:traction:${k}`,label:loads[`traction:${k}`],level:3,note:`${k} · (${componentsOf(v).map(shown).join(', ')})`,problem:marks.has(`solid:traction:${k}`)});
  for(const [k,v] of Object.entries(e.gauge_pressure||{}))
   rows.push({key:`solid:gauge_pressure:${k}`,label:loads[`gauge_pressure:${k}`],level:3,note:`${k} · ${shown(v)}`,problem:marks.has(`solid:gauge_pressure:${k}`)});
  if(e.body_force_density!==undefined)
   rows.push({key:'solid:body',label:W.body_force,level:3,note:`(${componentsOf(e.body_force_density).map(shown).join(', ')})`,problem:false});
 }
 rows.push({key:'solid:free',label:W.free,level:3,note:W.free_note,problem:false});
 return rows;
}

// ---- results ------------------------------------------------------------------------------------

/** The quantities of a structure run: the thermal stress run's without the temperature. */
export const QUANTITIES=Object.freeze(STRESS_QUANTITIES.filter(q=>q.field!=='temperature'));
export const isStructureRecord=r=>recordKind(r?.result)===ELASTIC_RECORD;
/** The surface the result view loads for a structure record (the thermal stress drawing; no temperature). */
export function structureSurface(record,field,live=null,scale=deformation(record).scale){
 return stressSurface(record,field==='temperature'?'displacement_magnitude':field,live,scale);
}
export {stressCut as structureCut,deformation};
const vec=(v,unit,n=4)=>`(${v.map(x=>sig(x,n)).join(', ')}) ${unit}`;
/** The values table of a structure run. */
export function structureValueRows(values,document){
 const rows=[],labels=supportLabels(document),u=values.maximum_displacement;
 if(u)rows.push([W.largest_u,`${lengthText(u.value)} at ${vec(u.position_m,'m')}, in ${u.region}`]);
 for(const [region,v] of Object.entries(values.maximum_von_mises_stress_by_region||{}))
  rows.push([`${W.largest_vm}, ${region}`,`${sig(v.value,4)} Pa`]);
 for(const [key,f] of Object.entries(values.reaction_force_by_support||{}))
  rows.push([`${W.reaction}, ${labels[key]||key} (${key})`,vec(f.value,'N')]);
 if(values.strain_energy)rows.push([W.strain_energy,`${sig(values.strain_energy.value,6)} J`]);
 if(values.force_imbalance)rows.push([W.force_imbalance,vec(values.force_imbalance.value,'N',3)]);
 return rows;
}
/** The probe's line for a structure run: u and the tetrahedron's stress at the point (no temperature). */
export function structureProbeText(answer,unitShown){
 const s=answer.stress.value,u=answer.displacement.value;
 return `u = ${vec(u,'m')} (|u| = ${sig(answer.displacement_magnitude.value,4)} m), `+
  `von Mises ${sig(answer.von_mises_stress.value,4)} Pa, σ = (xx ${sig(s.xx,4)}, yy ${sig(s.yy,4)}, zz ${sig(s.zz,4)}, xy ${sig(s.xy,4)}, yz ${sig(s.yz,4)}, xz ${sig(s.xz,4)}) Pa `+
  `at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
}
/** Compare: a structure pair's rows (the thermal stress pair's, then the strain energy). */
export function structureCompareRows(a,b){
 const rows=[],fmt=(x,u)=>x===undefined?'—':`${Number(Number(x).toPrecision(6))} ${u}`;
 const row=(label,x,y,u)=>rows.push([label,fmt(x,u),fmt(y,u),x===undefined||y===undefined?'—':fmt(y-x,u)]);
 row(W.largest_u,a.values.maximum_displacement?.value,b.values.maximum_displacement?.value,'m');
 const ra=a.values.maximum_von_mises_stress_by_region||{},rb=b.values.maximum_von_mises_stress_by_region||{};
 for(const k of [...new Set([...Object.keys(ra),...Object.keys(rb)])])row(`${W.largest_vm}, ${k}`,ra[k]?.value,rb[k]?.value,'Pa');
 const fa=a.values.reaction_force_by_support||{},fb=b.values.reaction_force_by_support||{};
 for(const k of [...new Set([...Object.keys(fa),...Object.keys(fb)])])['x','y','z'].forEach((c,j)=>
  row(`${W.reaction} ${c}, ${k}`,fa[k]?.value?.[j],fb[k]?.value?.[j],'N'));
 row(W.strain_energy,a.values.strain_energy?.value,b.values.strain_energy?.value,'J');
 return rows;
}
