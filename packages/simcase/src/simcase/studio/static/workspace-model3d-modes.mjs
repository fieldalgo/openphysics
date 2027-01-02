// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Natural frequencies (M1): a mechanics.modes3d document, solved by the run route
// (simcase.studio.modes3d_runs). No heat and no loads: the entry at physics.solid holds the supports
// and mode_count (1 to 100, 6 when added).
// The results: a frequency table (Hz, with each mode's relative residual), a mode selector, and the
// selected mode's shape drawn on the deformed surface. A mode shape is mass-normalised (φᵀMφ = 1): its
// size is relative, so the view names it "relative" and never a length, and the drawn scale makes the
// largest shape magnitude 5 % of the domain diagonal. The record (mechanics-modes3d-run-v1) keeps every
// mode's shape at the surface nodes (mode_shapes: modes × nodes × 3, float32), so a run opened from a
// file draws every mode.
import {writtenNumber} from './workspace-number.mjs';
import {keepElementOrder,recordKind} from './workspace-model3d-cells.mjs';
import {replacePhysics,solidOf,STRINGS} from './workspace-model3d-structure.mjs';
import {domainDiagonal} from './workspace-model3d-stress.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';

export const MODES='mechanics.modes3d';
export const MODES_RECORD='mechanics-modes3d-run-v1';
export const DEFAULT_MODE_COUNT=6;
export const MAXIMUM_MODES=100;
/** The engine's words for a mode count out of range (simcase.mechanics3d), at the entry Studio writes. */
export const AT_LEAST_ONE='physics.solid.mode_count: a search returns at least one mode';
export const AT_MOST=`physics.solid.mode_count: at most ${MAXIMUM_MODES} modes`;
export const WHOLE='Enter the mode count as a whole number, such as 6.';
export const UNIT='relative';
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
export const isModes=doc=>entryOf(doc)?.type===MODES;
export const isModesRecord=r=>recordKind(r?.result)===MODES_RECORD;

/** Add Natural frequencies: {doc, notice}; a document that is already Natural frequencies is returned. */
export function addModes(doc){
 if(isModes(doc))return {doc,notice:null};
 refuseSwitch(doc,MODES);
 const old=solidOf(doc);
 // the supports of a structure carry over (the same boundaries hold the body); loads do not
 return replacePhysics(doc,keepElementOrder(doc,{type:MODES,supports:old?copy(old.supports||{}):{},mode_count:DEFAULT_MODE_COUNT}));
}
/** Set the mode count: a whole number from 1 to 100; 0 and 101 in the engine's words. */
export function setModeCount(doc,raw){
 if(!isModes(doc))fail('Add Natural frequencies first.');
 const text=String(raw??'').trim();
 if(!/^[+-]?\d+$/.test(text))fail(WHOLE);
 const n=Number(text);
 if(n<1)fail(AT_LEAST_ONE);
 if(n>MAXIMUM_MODES)fail(AT_MOST);
 const out=copy(doc),k=Object.keys(out.physics).find(x=>isObject(out.physics[x]));
 out.physics[k].mode_count=n;return out;
}
const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
/** Set a material's mass density: "7850", "7850 kg/m^3" or "7.85 g/cm^3" (positive). */
export function setMassDensity(doc,material,raw){
 const m=QNUM.exec(String(raw??''));if(!m)fail('Enter the mass density as a number or a quantity such as 7850 kg/m^3.');
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const unit=m[2]===undefined?'kg/m^3':m[2].trim().replace('kg/m³','kg/m^3').replace('g/cm³','g/cm^3');
 if(unit!=='kg/m^3'&&unit!=='g/cm^3')fail(`${unit} is not a unit of mass density (kg/m^3, g/cm^3).`);
 if(!(v>0))fail('The mass density must be positive.');
 const out=copy(doc);
 if(!isObject(out.materials?.[material]))fail(`No material ${material}.`);
 out.materials[material].mass_density=`${writtenNumber(m[1])} ${unit}`;return out;
}

// ---- results ------------------------------------------------------------------------------------

export const QUANTITIES=Object.freeze([
 {field:'mode_shape_magnitude',label:'|φ|',unit:UNIT,title:'Mode shape |φ| (relative)',where:'nodes'},
 {field:'mode_shape_x',label:'φ_x',unit:UNIT,title:'Mode shape φ_x (relative)',where:'nodes'},
 {field:'mode_shape_y',label:'φ_y',unit:UNIT,title:'Mode shape φ_y (relative)',where:'nodes'},
 {field:'mode_shape_z',label:'φ_z',unit:UNIT,title:'Mode shape φ_z (relative)',where:'nodes'}]);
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

/** The number of modes of a record. */
export const modeCountOf=record=>Array.isArray(record?.values?.frequencies)?record.values.frequencies.length:0;
/** One mode's shape at the surface nodes (Float32Array, nodes × 3), from the record's mode_shapes. */
export function modeShape(record,mode){
 const n=modeCountOf(record);
 if(!Number.isInteger(mode)||mode<1||mode>n)fail(`mode: 1 to ${n}`);
 const all=decode(record.surface.mode_shapes,Float32Array),per=all.length/n;
 return all.subarray((mode-1)*per,mode*per);
}
/** The diagonal of the surface's bounding box, in metres (when a domain bound is an expression). */
function surfaceDiagonal(surface){
 if(typeof surface?.positions!=='string')return null;
 const p=decode(surface.positions,Float32Array),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i++){const a=i%3;if(p[i]<lo[a])lo[a]=p[i];if(p[i]>hi[a])hi[a]=p[i];}
 return p.length?Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]):null;
}
/** The drawn scale of a mode: its largest magnitude drawn as 5 % of the domain diagonal (2 figures; the
 * surface's diagonal when a domain bound is not a number). */
export function modeScale(record,mode){
 const largest=record?.surface?.mode_shape_max?.values?.[mode-1]??0;
 const diag=domainDiagonal(record?.document)??surfaceDiagonal(record?.surface);
 if(!(largest>0)||!diag)return 0;
 return Number((0.05*diag/largest).toPrecision(2));
}
/** A drawn scale in words: 33, 1,500, or 1.1e-12 when it is far from 1. */
export const scaleText=x=>x>=1e-3&&x<1e6?x.toLocaleString('en-US'):x.toPrecision(2);
/** The words under the view: the mode, its frequency and the drawn scale, relative. */
export function modeText(record,mode){
 const f=record.values.frequencies[mode-1];
 return `${W.mode} ${mode} · ${frequencyText(f.frequency.value)} · ${W.shape_note} Drawn × ${scaleText(modeScale(record,mode))} (largest |φ| as 5 % of the domain diagonal).`;
}
/** The surface the result view loads for a mode: positions moved by scale × φ, coloured by a component
 * or the magnitude of φ (relative). */
export function modesSurface(record,mode,field='mode_shape_magnitude',scale=modeScale(record,mode)){
 const s=record.surface,q=quantityOf(field),phi=modeShape(record,mode);
 const rest=decode(s.positions,Float32Array),n=rest.length/3,positions=new Float32Array(rest.length);
 for(let k=0;k<rest.length;k++)positions[k]=rest[k]+scale*phi[k];
 const values=new Float32Array(n),c={mode_shape_x:0,mode_shape_y:1,mode_shape_z:2}[field];
 for(let i=0;i<n;i++)values[i]=c===undefined?Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2]):phi[3*i+c];
 const {lo,hi}=range(values);
 const base={...s,temperature_min:{value:lo,unit:q.unit},temperature_max:{value:hi,unit:q.unit},field:q.field,mode};
 for(const k of ['mode_shapes','mode_shape_max','values','minimum','maximum'])delete base[k];
 return {...base,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values)};
}
/** A cut answer of a mode (per point) as the view's cut. */
export function modesCut(answer){
 const values=decode(answer.values,Float32Array),{lo,hi}=range(values);
 return {...answer,temperature:answer.values,temperature_min:{value:lo,unit:UNIT},temperature_max:{value:hi,unit:UNIT}};
}
/** A frequency for people: Hz, kHz, MHz or GHz, six significant figures. */
export function frequencyText(hz){
 const a=Math.abs(hz),[k,u]=a>=1e9?[1e9,'GHz']:a>=1e6?[1e6,'MHz']:a>=1e3?[1e3,'kHz']:[1,'Hz'];
 return `${sig(hz/k)} ${u}`;
}
/** The frequency table: [mode, frequency, relative residual, note] per mode (a close pair is noted). */
export function frequencyRows(values){
 const close=new Set((values.close_pairs||[]).flat());
 return (values.frequencies||[]).map(f=>[String(f.mode),frequencyText(f.frequency.value),
  Number(f.relative_residual).toExponential(2),close.has(f.mode)?W.close_pair:'']);
}
/** The values table under the frequencies: the mass. */
export const modesValueRows=values=>values.mass_total?[[W.mass,`${sig(values.mass_total.value)} kg`]]:[];
/** frequencies.csv of a record, as the server writes its rows (an opened file has no server run). */
export function frequenciesCsv(record){
 const lines=['mode,frequency_Hz,relative_residual'];
 for(const f of record.values.frequencies)lines.push(`${f.mode},${f.frequency.value},${f.relative_residual}`);
 return lines.join('\n')+'\n';
}
/** The CSV of one mode's shape at the surface nodes: x, y, z (m) and φ_x, φ_y, φ_z (relative). */
export function modeShapeCsv(record,mode){
 const s=record.surface,phi=modeShape(record,mode),p=decode(s.positions,Float32Array),o=s.origin_m||[0,0,0];
 const lines=[`# mode ${mode}: ${record.values.frequencies[mode-1].frequency.value} Hz; mode shape relative (mass-normalised)`,
  'x_m,y_m,z_m,mode_shape_x,mode_shape_y,mode_shape_z'];
 for(let i=0;i<p.length/3;i++)lines.push([p[3*i]+o[0],p[3*i+1]+o[1],p[3*i+2]+o[2],phi[3*i],phi[3*i+1],phi[3*i+2]].join(','));
 return lines.join('\n')+'\n';
}
/** The probe's line for a modes run: the mode, its frequency and φ at the point (relative). */
export function modesProbeText(answer,unitShown){
 const u=answer.mode_shape.value.map(x=>sig(x,4)).join(', ');
 return `${W.mode} ${answer.mode} (${frequencyText(answer.frequency.value)}): φ = (${u}) ${UNIT} (|φ| = ${sig(answer.mode_shape_magnitude.value,4)}) `+
  `at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
}
/** Compare: a modes pair's rows, frequency by mode index (the shorter run's modes). */
export function modesCompareRows(a,b){
 const fa=a.values.frequencies||[],fb=b.values.frequencies||[],rows=[];
 for(let i=0;i<Math.max(fa.length,fb.length);i++){
  const x=fa[i]?.frequency?.value,y=fb[i]?.frequency?.value;
  rows.push([`${W.frequency}, ${W.mode.toLowerCase()} ${i+1}`,x===undefined?'—':`${sig(x)} Hz`,y===undefined?'—':`${sig(y)} Hz`,
   x===undefined||y===undefined?'—':`${sig(y-x)} Hz`]);
 }
 const ma=a.values.mass_total?.value,mb=b.values.mass_total?.value;
 rows.push([W.mass,ma===undefined?'—':`${sig(ma)} kg`,mb===undefined?'—':`${sig(mb)} kg`,ma===undefined||mb===undefined?'—':`${sig(mb-ma)} kg`]);
 return rows;
}
