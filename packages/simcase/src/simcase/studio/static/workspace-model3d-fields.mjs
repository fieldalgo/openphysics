// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A steady Joule run's results (J1; Studio 3D physics draft §3.3): the Quantity shown on the surface and
// the cut (Temperature, Electric potential, |J|, Joule heat density), the values table with the
// currents, the resistance and the powers, and the probe's T, V and J. The record keeps the temperature
// and V per surface node and |J| per surface triangle (joule-steady3d-run-v1); the Joule heat density
// comes from a run the server holds (/surface?field=joule_power_density), and a run opened from a file
// says "Recompute this run to show its Joule heat density." Pure functions; the view mounts them.
import {recordKind} from './workspace-model3d-cells.mjs';
import {terminalLabels} from './workspace-model3d-joule.mjs';
import {QUANTITIES as STRESS_QUANTITIES} from './workspace-model3d-stress.mjs';
import {QUANTITIES as STRUCTURE_QUANTITIES} from './workspace-model3d-structure.mjs';
import {QUANTITIES as MODES_QUANTITIES} from './workspace-model3d-modes.mjs';
import {QUANTITIES as NONLINEAR_QUANTITIES} from './workspace-model3d-nonlinear.mjs';

export const QUANTITIES=Object.freeze([
 {field:'temperature',label:'Temperature',unit:'K',title:'Surface temperature'},
 {field:'electric_potential',label:'Electric potential',unit:'V',title:'Electric potential'},
 {field:'current_density_magnitude',label:'|J|',unit:'A/m²',title:'Current density |J|'},
 {field:'joule_power_density',label:'Joule heat density',unit:'W/m³',title:'Joule heat density'}]);
/** The quantities of a run record's kind, keyed by its record format (a later kind adds its row). */
const QUANTITIES_OF=Object.freeze({'joule-steady3d-run-v1':QUANTITIES,
 'mechanics-thermoelastic3d-run-v1':STRESS_QUANTITIES,   // S1 (workspace-model3d-stress.mjs draws its surfaces)
 'mechanics-elasticity3d-run-v1':STRUCTURE_QUANTITIES,'mechanics-modes3d-run-v1':MODES_QUANTITIES,   // E1, M1
 ...NONLINEAR_QUANTITIES});   // N1
export const quantitiesOf=record=>QUANTITIES_OF[recordKind(record?.result)]||QUANTITIES.slice(0,1);
export const NO_JOULE_MAP='Recompute this run to show its Joule heat density.';
const TRIANGLES=new Set(['current_density_magnitude','joule_power_density']);
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
export const quantityOf=field=>QUANTITIES.find(q=>q.field===field)||QUANTITIES[0];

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

/**
 * A per-triangle field as the view's per-vertex surface: each triangle gets its own three vertices, all
 * coloured by its value (constant in its tetrahedron); faces and regions per triangle are unchanged.
 */
export function perTriangle(surface,values){
 const p=decode(surface.positions,Float32Array),ix=decode(surface.indices,Uint32Array),n=ix.length/3;
 const pos=new Float32Array(9*n),idx=new Uint32Array(3*n),val=new Float32Array(3*n);
 for(let t=0;t<n;t++)for(let j=0;j<3;j++){const v=ix[3*t+j],q=3*t+j;
  pos[3*q]=p[3*v];pos[3*q+1]=p[3*v+1];pos[3*q+2]=p[3*v+2];idx[q]=q;val[q]=values[t];}
 return {positions:encode(pos),indices:encode(idx),temperature:encode(val),counts:{...surface.counts,vertices:3*n}};
}
/**
 * The surface the result view loads for a quantity: the record's temperature, V per node, |J| per
 * triangle from the record, the Joule heat density from a live answer (surface?field=joule_power_density);
 * null when only the server could answer it and it does not hold the run.
 */
export function fieldSurface(record,field,live=null){
 const s=record.surface,q=quantityOf(field);
 if(field==='temperature')return s;
 let values;
 if(field==='joule_power_density'){if(!live)return null;values=decode(live.values,Float32Array);}
 else values=decode(s[field],Float32Array);
 const {lo,hi}=range(values);
 const base={...s,temperature_min:{value:lo,unit:q.unit},temperature_max:{value:hi,unit:q.unit},field};
 for(const k of ['electric_potential','current_density_magnitude'])delete base[k];
 return TRIANGLES.has(field)?{...base,...perTriangle(s,values)}:{...base,temperature:encode(values)};
}
/** The cut answer of a quantity as the view's cut (per point; a per-triangle field expanded per triangle). */
export function fieldCut(answer){
 if(!answer.field||answer.field==='temperature')return answer;
 const values=decode(answer.values,Float32Array),{lo,hi}=range(values),unit=answer.minimum?.unit??quantityOf(answer.field).unit;   // the server's unit for its field
 const out={...answer,temperature_min:{value:lo,unit},temperature_max:{value:hi,unit}};
 if(answer.location!=='triangles')return {...out,temperature:answer.values};
 const ex=perTriangle({positions:answer.positions,indices:answer.indices,counts:answer.counts},values);
 return {...out,positions:ex.positions,indices:ex.indices,temperature:ex.temperature};
}

/** The values table of a Joule run: the currents per terminal (the tree's labels), ΔV and R, the powers. */
export function jouleRows(values,document){
 const labels=terminalLabels(document),rows=[];
 for(const [key,q] of Object.entries(values.inward_current||{}))rows.push([`Current into ${labels[key]||key} (${key})`,`${sig(q.value)} A`]);
 if(values.potential_difference)rows.push(['Potential difference',`${sig(values.potential_difference.value)} V`]);
 if(values.resistance)rows.push(['Resistance',`${sig(values.resistance.value)} Ω`]);
 rows.push(['Joule power',`${sig(values.joule_power.value)} W`]);
 rows.push(['Supplied power',`${sig(values.inward_electric_power.value)} W (sum of V × I over the terminals)`]);
 rows.push(['Power balance',`${sig(values.electric_power_imbalance.value,3)} W (supplied − Joule)`]);
 return rows;
}
/** The probe's line for a Joule run: T, V and J at the point. */
export function probeText(answer,unitShown){
 const J=answer.current_density.value.map(v=>sig(v,4)).join(', ');
 return `T = ${sig(answer.temperature.value)} K, V = ${sig(answer.electric_potential.value)} V, J = (${J}) A/m² (|J| = ${sig(answer.current_density_magnitude.value)} A/m²) at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
}
