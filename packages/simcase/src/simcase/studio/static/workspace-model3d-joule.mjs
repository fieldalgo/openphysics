// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Electric currents (J1; Studio 3D physics draft §3.3): Heat transfer (3D) with Electric
// currents writes one joule.steady3d document, solved by the run route (simcase.studio.joule3d_runs).
// Pure functions of the document (each edit a new document, one Undo step):
//   - Adding Electric currents to a steady heat model makes it joule.steady3d; its heat sources go (a
//     Joule run is heated by its current only). Removing it goes back to thermal.steady3d.
//   - A fixed potential of 0 V is a Ground; the rows are numbered in document order within each group,
//     as the run route's words name them.
//   - Electrical conductivity per material, constant (S/m).
//   - The tree marks a reader refusal at its path (the check's run part) and a mesh-time refusal (shared
//     nodes, a group without a fixed potential) after the failed run.

import {writtenNumber} from './workspace-number.mjs';
import {unitsOf} from './workspace-units.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';
export const JOULE='joule.steady3d';
export const STEADY='thermal.steady3d';
export const JOULE_RECORD='joule-steady3d-run-v1';
export const HEAT_SOURCES_REMOVED='Heat sources removed; a Joule run is heated by its current only. Undo restores them.';
export const ELECTRIC_REMOVED='Electric settings removed; Undo restores them.';
export const NO_TRANSIENT_JOULE='Time-dependent Joule heating comes later; remove Electric currents first.';
export const NO_JOULE_TRANSIENT='Time-dependent Joule heating comes later; set Study 1 to Steady first.';
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};

/** The document's one physics entry (whatever its name), or null. */
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
export const isJoule=doc=>entryOf(doc)?.type===JOULE;

/** Add Electric currents: {doc, notice}. A steady heat model becomes joule.steady3d without its heat sources. */
export function addElectricCurrents(doc){
 const h=doc?.physics?.heat;
 if(!isObject(h))fail('Add Heat transfer (3D) first: add a fixed temperature.');
 if(h.type===JOULE)return {doc,notice:null};
 if(h.type==='mechanics.thermoelastic3d')fail('Electric currents with Solid mechanics is not in this release; remove Solid mechanics first.');   // S1
 if(h.type!==STEADY)fail(NO_JOULE_TRANSIENT);
 refuseSwitch(doc,JOULE);
 const out=copy(doc),j=out.physics.heat;
 j.type=JOULE;
 const removed=j.heat_source_density!==undefined;
 delete j.heat_source_density;
 if(!isObject(j.prescribed_electric_potential))j.prescribed_electric_potential={};
 return {doc:out,notice:removed?HEAT_SOURCES_REMOVED:null};
}
/** Remove Electric currents: back to thermal.steady3d, without the keys the steady reader refuses. */
export function removeElectricCurrents(doc){
 if(!isJoule(doc))return {doc,notice:null};
 const out=copy(doc),h=out.physics.heat;
 h.type=STEADY;
 for(const k of ['prescribed_electric_potential','inward_heat_flux','convection'])delete h[k];
 return {doc:out,notice:ELECTRIC_REMOVED};
}

const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
function quantity(raw,units,what){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${what} as a number or a quantity such as 1 ${units[0]}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const unit=m[2]===undefined?units[0]:m[2].trim();
 if(!units.includes(unit))fail(`${unit} is not a unit of ${what} (${units.join(', ')}).`);
 return {value:v,text:`${writtenNumber(m[1])} ${unit}`};
}
/** Set (or add) a fixed potential on a boundary name: "1" or "1 V". 0 V makes it a Ground. */
export function setPotential(doc,name,raw){
 if(!isJoule(doc))fail('Add Electric currents first.');
 if(!String(name??'').trim())fail('Enter the boundary name of the fixed potential.');
 const q=quantity(raw,Object.keys(unitsOf(['prescribed_electric_potential'],['V','mV','kV','uV'])),'the fixed potential');
 const out=copy(doc);out.physics.heat.prescribed_electric_potential[String(name).trim()]=q.text;
 return out;
}
export const addGround=(doc,name)=>setPotential(doc,name,'0');
export function removePotential(doc,name){
 const out=copy(doc),p=out.physics?.heat?.prescribed_electric_potential;
 if(isObject(p))delete p[name];
 return out;
}
/** Set a material's electrical conductivity: "1e6" or "1e6 S/m" (constant). */
export function setElectricalConductivity(doc,material,raw){
 const q=quantity(raw,Object.keys(unitsOf(['electrical_conductivity'],['S/m','MS/m'])),'electrical conductivity'),out=copy(doc);
 if(!isObject(out.materials?.[material]))fail(`No material ${material}.`);
 out.materials[material].electrical_conductivity=q.text;
 return out;
}

const potentialValue=v=>{const m=QNUM.exec(String(v??''));return m?Number(m[1]):NaN;};
/** The tree labels of the fixed potentials: {key: "Ground n" | "Fixed potential n"} in document order. */
export function terminalLabels(doc){
 const out={},count={'Ground':0,'Fixed potential':0};
 for(const [key,v] of Object.entries(entryOf(doc)?.prescribed_electric_potential||{})){
  const group=potentialValue(v)===0?'Ground':'Fixed potential';count[group]++;out[key]=`${group} ${count[group]}`;
 }
 return out;
}
/** The row keys a refusal marks: the check's run part (its path) or the failed run's words. */
export function markedRows(doc,check,failure){
 const marks=new Set();
 const path=check?.run?.ok===false?check.run.path||'':'';
 let m=/^physics\.[^.]+\.prescribed_electric_potential\.(.+)$/.exec(path);
 if(m)marks.add(`elec:fixed:${m[1]}`);
 if(/^materials\.[^.]+\.electrical_conductivity$/.test(path))marks.add('elec:sigma');
 const words=failure?.message||'';
 if(failure&&isJoule(doc)){
  const labels=terminalLabels(doc);
  const shared=/^(.+) and (.+) share nodes; choose faces that do not touch\.$/.exec(words);
  if(shared)for(const [key,label] of Object.entries(labels))if(label===shared[1]||label===shared[2])marks.add(`elec:fixed:${key}`);
  if(/has no fixed potential\.$/.test(words))marks.add('elec');
 }
 return marks;
}
const shownQuantity=v=>String(v).replace(/\^3/g,'³').replace(/\^2/g,'²');
/** The tree rows Electric currents adds (after Heat transfer (3D)'s), and the Multiphysics coupling. */
export function jouleRows(doc,check=null,failure=null){
 if(!isJoule(doc))return [];
 const h=entryOf(doc),marks=markedRows(doc,check,failure),labels=terminalLabels(doc);
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&p.electrical_conductivity===undefined).map(([n])=>n);
 const rows=[{key:'elec',label:'Electric currents (3D)',level:2,note:Object.keys(labels).length?'':'not set: add a fixed potential',problem:marks.has('elec')},
  {key:'elec:sigma',label:'Electrical conductivity',level:3,note:missing.length?`from Materials (S/m); not set for ${missing.join(', ')}`:'from Materials (S/m)',problem:marks.has('elec:sigma')}];
 for(const [key,v] of Object.entries(h.prescribed_electric_potential||{}))
  rows.push({key:`elec:fixed:${key}`,label:labels[key],level:3,note:`${key} · ${shownQuantity(v)}`,problem:marks.has(`elec:fixed:${key}`)});
 rows.push({key:'elec:insulating',label:'Insulating',level:3,note:'every other outer face',problem:false});
 rows.push({key:'mph',label:'Multiphysics',level:2,note:'',problem:false});
 rows.push({key:'mph:heating',label:'Electromagnetic heating',level:3,note:'Electric currents → Heat transfer (J·E, per tetrahedron)',problem:false});
 return rows;
}
