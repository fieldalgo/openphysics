// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Solid mechanics (S1; Studio 3D physics draft §3.4): Heat transfer (3D) with Solid
// mechanics writes one mechanics.thermoelastic3d document, solved by the run route
// (simcase.studio.stress3d_runs). Pure functions of the document (each edit a new document, one Undo step):
//   - Adding Solid mechanics to a steady heat model makes it mechanics.thermoelastic3d, with no support
//     yet and stress free at 300 K (written explicitly; the engine has no default). Removing it goes back
//     to thermal.steady3d; E, ν and α stay on the materials (steady heat does not read them).
//   - One entry at physics.heat; the tree derives Heat transfer, Solid mechanics and Multiphysics /
//     Thermal expansion from it. A transient study and Electric currents are refused with it.
//   - Supports: Fixed (three components) and Roller (the normal component of an axis-aligned plane face),
//     numbered in document order within each group. Every other outer face is free.
//   - E (Pa), ν (−1 < ν < 0.5) and α (1/K, signed) per material, constant.
// The results: the deformed surface with its scale named, coloured by |u|, a component, the von Mises
// stress or a stress component (the record keeps T, u per surface node and the von Mises stress per
// surface triangle; the stress components come from a run the server holds).

import {writtenNumber} from './workspace-number.mjs';
import {orthotropicWords} from './workspace-model3d-moisture.mjs';
import {unitsOf,inSi} from './workspace-units.mjs';
import {axesNote} from './workspace-model3d-directions.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';
export const STRESS='mechanics.thermoelastic3d';
export const STEADY='thermal.steady3d';
export const STRESS_RECORD='mechanics-thermoelastic3d-run-v1';
export const STRESS_FREE_DEFAULT='300 K';
export const NO_TRANSIENT_STRESS='Solid mechanics needs a steady study; thermal stress from transient heat is not in this release.';
export const NO_JOULE_STRESS='Solid mechanics with Electric currents is not in this release; remove Electric currents first.';
export const NO_STRESS_JOULE='Electric currents with Solid mechanics is not in this release; remove Solid mechanics first.';
export const MECHANICS_REMOVED='Solid mechanics settings removed; Undo restores them.';
export const POISSON_WORDS='Poisson ratio must be between −1 and 0.5.';
/** The engine's free-support refusal as the server words it: the component named as the tree names it (B2). */
export const isRigidRefusal=message=>/^Supports leave (?:Component 1 |.+?, a separate body of Component 1, )free to move or turn /.test(String(message??''));
export const CORNER_NOTE='Stress at a sharp corner grows as the mesh is refined; read it away from corners.';
export const NO_DISPLACEMENT='No displacement: the supports hold every node.';
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));

/** The document's one physics entry (whatever its name), or null. */
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
export const isStress=doc=>entryOf(doc)?.type===STRESS;

/** Add Solid mechanics: a steady heat model becomes mechanics.thermoelastic3d, stress free at 300 K. */
export function addSolidMechanics(doc){
 const h=doc?.physics?.heat;
 if(!isObject(h))fail('Add Heat transfer (3D) first: add a fixed temperature.');
 if(h.type===STRESS)return doc;
 if(h.type==='thermal.transient3d')fail(NO_TRANSIENT_STRESS);
 if(h.type==='joule.steady3d')fail(NO_JOULE_STRESS);
 if(h.type!==STEADY)fail(`Solid mechanics takes a steady heat model, not ${h.type}.`);
 refuseSwitch(doc,STRESS);
 const out=copy(doc),s=out.physics.heat;
 s.type=STRESS;
 if(!isObject(s.supports))s.supports={};
 if(s.stress_free_temperature===undefined)s.stress_free_temperature=STRESS_FREE_DEFAULT;
 return out;
}
/** Remove Solid mechanics: back to thermal.steady3d without the keys the steady reader refuses. */
export function removeSolidMechanics(doc){
 if(!isStress(doc))return {doc,notice:null};
 const out=copy(doc),h=out.physics.heat;
 h.type=STEADY;
 for(const k of ['supports','stress_free_temperature','inward_heat_flux','convection'])delete h[k];
 return {doc:out,notice:MECHANICS_REMOVED};
}

const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
function quantity(raw,units,what,bareUnit){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number or a quantity such as 1 ${units[0]}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const unit=m[2]===undefined?bareUnit:m[2].trim();
 if(!units.includes(unit))fail(`${unit} is not a unit of ${what} (${units.join(', ')}).`);
 return {value:v,text:writtenNumber(m[1]),unit};
}
const E_UNITS=Object.keys(unitsOf(['youngs_modulus'],['Pa','kPa','MPa','GPa']));
const ALPHA_UNITS=Object.keys(unitsOf(['linear_expansion_coefficient'],['1/K','ppm/K']));
/** Set a material's Young's modulus: "170e9", "170e9 Pa" or "170 GPa" (positive). */
export function setYoungsModulus(doc,material,raw){
 const q=quantity(raw,E_UNITS,"Young's modulus",'Pa');
 if(!(q.value>0))fail("Young's modulus must be positive.");
 return setMaterial(doc,material,'youngs_modulus',`${q.text} ${q.unit}`);
}
/** Set a material's Poisson ratio: a number with −1 < ν < 0.5. */
export function setPoissonRatio(doc,material,raw){
 const m=QNUM.exec(String(raw??''));
 if(!m||m[2]!==undefined)fail('Enter the Poisson ratio as a number, such as 0.3.');
 const v=Number(m[1]);if(!(v>-1&&v<0.5))fail(POISSON_WORDS);
 return setMaterial(doc,material,'poisson_ratio',v);
}
/** Set a material's linear expansion coefficient: "2.6e-6", "2.6e-6 1/K" or "2.6 ppm/K" (signed). */
export function setExpansionCoefficient(doc,material,raw){
 const q=quantity(raw,ALPHA_UNITS,'the thermal expansion coefficient','1/K');
 return setMaterial(doc,material,'linear_expansion_coefficient',`${q.text} ${q.unit}`);
}
function setMaterial(doc,material,key,value){
 const out=copy(doc);
 if(!isObject(out.materials?.[material]))fail(`No material ${material}.`);
 out.materials[material][key]=value;
 return out;
}
/** Set the stress-free temperature: "300" or "300 K" (1 to 2000 K). */
export function setStressFree(doc,raw){
 if(!isStress(doc))fail('Add Solid mechanics first.');
 const q=quantity(raw,Object.keys(unitsOf(['stress_free_temperature'],['K'])),'the stress-free temperature','K'),si=inSi(q.value,q.unit);
 if(!(si>=1&&si<=2000))fail('The stress-free temperature must be between 1 K and 2000 K.');
 const out=copy(doc);out.physics.heat.stress_free_temperature=`${q.text} ${q.unit}`;
 return out;
}
/** Set (or change) a support on a boundary name: "fixed" or "roller". */
export function setSupport(doc,name,kind){
 if(!isStress(doc))fail('Add Solid mechanics first.');
 const key=String(name??'').trim();
 if(!key)fail('Enter the boundary name of the support.');
 if(kind!=='fixed'&&kind!=='roller')fail('A support is Fixed or Roller.');
 const out=copy(doc);out.physics.heat.supports[key]=kind;
 return out;
}
export function removeSupport(doc,name){
 const out=copy(doc),s=out.physics?.heat?.supports;
 if(isObject(s))delete s[name];
 return out;
}

/** The tree labels of the supports: {key: "Fixed n" | "Roller n"} in document order within each group. */
export function supportLabels(doc){
 const out={},count={fixed:0,roller:0};
 for(const [key,kind] of Object.entries(entryOf(doc)?.supports||{})){
  if(!(kind in count))continue;count[kind]++;out[key]=`${kind==='fixed'?'Fixed':'Roller'} ${count[kind]}`;
 }
 return out;
}
/** The axis a roller holds, when its boundary name says it (x0, domain.y1, …); else null (the mesh decides). */
export function rollerAxis(name){
 const m=/(?:^|\.)([xyz])[01]$/.exec(String(name));
 return m?m[1]:null;
}
/** The row keys a refusal marks: the check's run part (its path) or the failed run's words. */
export function markedRows(doc,check,failure){
 const marks=new Set();
 const path=check?.run?.ok===false?check.run.path||'':'';
 let m=/^physics\.[^.]+\.supports\.(.+)$/.exec(path);
 if(m)marks.add(`mech:support:${m[1]}`);
 else if(/^physics\.[^.]+\.supports$/.test(path))marks.add('mech');
 if(/^materials\.[^.]+\.((youngs_modulus|poisson_ratio|linear_expansion_coefficient)$|orthotropic)|^physics\.[^.]+\.material_axes/.test(path))marks.add('mech:material');
 if(/^physics\.[^.]+\.stress_free_temperature$/.test(path))marks.add('mph:expansion');
 if(failure&&isStress(doc)&&isRigidRefusal(failure.message))marks.add('mech');
 return marks;
}
const shownQuantity=v=>String(v).replace(/\^3/g,'³').replace(/\^2/g,'²');
/** The tree rows Solid mechanics adds (after Heat transfer (3D)'s), and the Multiphysics coupling. */
export function stressRows(doc,check=null,failure=null){
 if(!isStress(doc))return [];
 const h=entryOf(doc),marks=markedRows(doc,check,failure),labels=supportLabels(doc);
 const keys=['youngs_modulus','poisson_ratio','linear_expansion_coefficient'];
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&!isObject(p.orthotropic)&&keys.some(k=>p[k]===undefined)).map(([n])=>n);
 const rows=[{key:'mech',label:'Solid mechanics (3D)',level:2,note:Object.keys(labels).length?'':'not set: add a support',
   problem:marks.has('mech')||!Object.keys(labels).length},
  {key:'mech:material',label:'Elastic material',level:3,note:(missing.length?`from Materials (E, ν, α); not set for ${missing.join(', ')}`:'from Materials (E, ν, α)')+orthotropicWords(doc)+axesNote(doc),problem:marks.has('mech:material')}];
 for(const [key,kind] of Object.entries(h.supports||{})){
  if(!labels[key])continue;
  const axis=rollerAxis(key);
  rows.push({key:`mech:support:${key}`,label:labels[key],level:3,
   note:`${key} · ${kind==='fixed'?'all directions':axis?`normal (${axis})`:'normal'}`,problem:marks.has(`mech:support:${key}`)});
 }
 rows.push({key:'mech:free',label:'Free',level:3,note:'every other outer face',problem:false});
 rows.push({key:'mph',label:'Multiphysics',level:2,note:'',problem:false});
 rows.push({key:'mph:expansion',label:'Thermal expansion',level:3,
  note:`Heat transfer → Solid mechanics (T) · stress-free ${shownQuantity(h.stress_free_temperature??STRESS_FREE_DEFAULT)}`,problem:marks.has('mph:expansion')});
 return rows;
}

// ---- results ------------------------------------------------------------------------------------

export const QUANTITIES=Object.freeze([
 {field:'displacement_magnitude',label:'|u|',unit:'m',title:'Displacement |u|',where:'nodes'},
 {field:'displacement_x',label:'u_x',unit:'m',title:'Displacement u_x',where:'nodes'},
 {field:'displacement_y',label:'u_y',unit:'m',title:'Displacement u_y',where:'nodes'},
 {field:'displacement_z',label:'u_z',unit:'m',title:'Displacement u_z',where:'nodes'},
 {field:'von_mises_stress',label:'von Mises stress',unit:'Pa',title:'von Mises stress',where:'triangles'},
 ...['xx','yy','zz','xy','yz','xz'].map(c=>({field:`stress_${c}`,label:`σ_${c}`,unit:'Pa',title:`Stress σ_${c}`,where:'triangles'})),
 {field:'temperature',label:'Temperature',unit:'K',title:'Surface temperature',where:'nodes'}]);
/** The fields the record keeps (the others need a run the server holds). */
const IN_RECORD=new Set(['displacement_magnitude','displacement_x','displacement_y','displacement_z','von_mises_stress','temperature']);
export const quantityOf=field=>QUANTITIES.find(q=>q.field===field)||QUANTITIES[0];
export const needsServer=field=>!IN_RECORD.has(field);
export const recomputeText=field=>`Recompute this run to show ${quantityOf(field).label}.`;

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
const METRES={m:1,mm:1e-3,um:1e-6,nm:1e-9};

/** The domain diagonal of the record's component, in metres (null when a bound is not a number). */
export function domainDiagonal(document){
 const comp=Object.values(document?.geometry?.components||{})[0],d=comp?.domain||{},per=METRES[comp?.length_unit];
 const k=['x','y','z'].map(a=>[Number(d[a+'min']),Number(d[a+'max'])]);
 if(!per||k.some(([lo,hi])=>!Number.isFinite(lo)||!Number.isFinite(hi)))return null;
 return per*Math.hypot(...k.map(([lo,hi])=>hi-lo));
}
const twoFigures=x=>Number(x.toPrecision(2));
/** A length for people: 0.21 µm, 3.4 mm, … (three significant figures at most; the unit keeps it at 0.1 or above). */
export function lengthText(m){
 const a=Math.abs(m);
 const [scale,unit]=a>=0.1?[1,'m']:a>=1e-4?[1e3,'mm']:a>=1e-7?[1e6,'µm']:[1e9,'nm'];   // 0.21 µm, not 210 nm
 return `${sig(m*scale,3)} ${unit}`;
}
/**
 * The drawn deformation: the scale (2 significant figures) that draws the largest displacement as 1 % of
 * the domain diagonal, and its words; scale 0 and NO_DISPLACEMENT when nothing moves.
 */
/** The diagonal of the surface's bounding box, in metres (the meshed extent; positions are metres from origin_m). */
function surfaceDiagonal(surface){
 if(typeof surface?.positions!=='string')return null;
 const p=decode(surface.positions,Float32Array),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i++){const a=i%3;if(p[i]<lo[a])lo[a]=p[i];if(p[i]>hi[a])hi[a]=p[i];}
 return p.length?Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]):null;
}
export function deformation(record){
 // the domain's diagonal when its bounds are numbers; otherwise (a bound written as an expression) the surface's
 const umax=record?.values?.maximum_displacement?.value??0,diag=domainDiagonal(record?.document)??surfaceDiagonal(record?.surface);
 if(!(umax>0)||!diag)return {scale:0,text:NO_DISPLACEMENT};
 const scale=twoFigures(0.01*diag/umax);
 return {scale,text:`Deformation × ${scale.toLocaleString('en-US')}: the largest displacement, ${lengthText(umax)}, drawn as 1 % of the domain diagonal.`};
}
/** Per-triangle values as the view's per-vertex surface (each triangle its own three vertices); on hexahedra a triangle
 * has a value at each of its three corners. */
function perTriangle(positions,rest,ix,values,counts){
 const n=ix.length/3,each=n>0&&values.length===3*n,pos=new Float32Array(9*n),back=new Float32Array(9*n),idx=new Uint32Array(3*n),val=new Float32Array(3*n);
 for(let t=0;t<n;t++)for(let j=0;j<3;j++){const v=ix[3*t+j],q=3*t+j;
  for(let a=0;a<3;a++){pos[3*q+a]=positions[3*v+a];back[3*q+a]=rest[3*v+a];}idx[q]=q;val[q]=each?values[q]:values[t];}
 return {positions:encode(pos),rest_positions:encode(back),indices:encode(idx),temperature:encode(val),counts:{...counts,vertices:3*n}};
}
/**
 * The surface the result view loads for a stress record: positions moved by scale × u (the record's u
 * per surface node), coloured by a field: |u| and its components from u, T and the von Mises stress from
 * the record, a stress component from a live answer (surface?field=stress_xx…); null when only the
 * server could answer and it does not hold the run. rest_positions are the undeformed ones (the probe).
 */
export function stressSurface(record,field,live=null,scale=deformation(record).scale){
 const s=record.surface,q=quantityOf(field);
 const rest=decode(s.positions,Float32Array),u=decode(s.displacement,Float32Array),n=rest.length/3;
 const positions=new Float32Array(rest.length);for(let k=0;k<rest.length;k++)positions[k]=rest[k]+scale*u[k];
 let values;
 if(needsServer(field)){if(!live)return null;values=decode(live.values,Float32Array);}
 else if(field==='temperature')values=decode(s.temperature,Float32Array);
 else if(field==='von_mises_stress')values=decode(s.von_mises_stress,Float32Array);
 else{values=new Float32Array(n);const c={displacement_x:0,displacement_y:1,displacement_z:2}[field];
  for(let i=0;i<n;i++)values[i]=c===undefined?Math.hypot(u[3*i],u[3*i+1],u[3*i+2]):u[3*i+c];}
 const {lo,hi}=range(values);
 const base={...s,temperature_min:{value:lo,unit:q.unit},temperature_max:{value:hi,unit:q.unit},field};
 for(const k of ['displacement','von_mises_stress','displacement_max','von_mises_stress_min','von_mises_stress_max'])delete base[k];
 if(q.where==='triangles')return {...base,...perTriangle(positions,rest,decode(s.indices,Uint32Array),values,s.counts)};
 return {...base,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values)};
}
/** The cut answer of a field as the view's cut (per point; a per-tetrahedron field expanded per triangle). */
export function stressCut(answer){
 if(!answer.field||answer.field==='temperature')return answer;
 const values=decode(answer.values,Float32Array),{lo,hi}=range(values),unit=quantityOf(answer.field).unit;
 const out={...answer,temperature_min:{value:lo,unit},temperature_max:{value:hi,unit}};
 if(!['triangles','triangle_corners'].includes(answer.location))return {...out,temperature:answer.values};
 const p=decode(answer.positions,Float32Array),ex=perTriangle(p,p,decode(answer.indices,Uint32Array),values,answer.counts);
 return {...out,positions:ex.positions,indices:ex.indices,temperature:ex.temperature};
}
const vec=(v,unit,n=4)=>`(${v.map(x=>sig(x,n)).join(', ')}) ${unit}`;
/** The values table of a stress run: the largest displacement, the largest von Mises stress per region,
 * the reaction force per support (the tree's labels), then the corner note's subject. */
export function stressValueRows(values,document,unitShown){
 const rows=[],labels=supportLabels(document),u=values.maximum_displacement;
 if(u)rows.push(['Largest displacement |u|',`${lengthText(u.value)} at ${vec(u.position_m,'m')}, in ${u.region}`]);
 for(const [region,v] of Object.entries(values.maximum_von_mises_stress_by_region||{}))
  rows.push([`Largest von Mises stress, ${region}`,`${sig(v.value,4)} Pa`]);
 for(const [key,f] of Object.entries(values.reaction_force_by_support||{}))
  rows.push([`Reaction force, ${labels[key]||key} (${key})`,vec(f.value,'N')]);
 return rows;
}
/** The probe's line for a stress run: T, u and the tetrahedron's stress at the point. */
export function probeText(answer,unitShown){
 const s=answer.stress.value,u=answer.displacement.value;
 return `T = ${sig(answer.temperature.value)} K, u = ${vec(u,'m')} (|u| = ${sig(answer.displacement_magnitude.value,4)} m), `+
  `von Mises ${sig(answer.von_mises_stress.value,4)} Pa, σ = (xx ${sig(s.xx,4)}, yy ${sig(s.yy,4)}, zz ${sig(s.zz,4)}, xy ${sig(s.xy,4)}, yz ${sig(s.yz,4)}, xz ${sig(s.xz,4)}) Pa `+
  `at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
}
