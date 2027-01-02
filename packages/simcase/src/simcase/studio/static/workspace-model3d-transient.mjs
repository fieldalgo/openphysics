// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's time-dependent study (T1; Studio 3D physics draft §3.2): Heat transfer (3D) with
// Study 1 · Time dependent writes one thermal.transient3d document. These are pure functions of the
// document (each edit is a new document, one Undo step); the view (workspace-model3d-view.mjs) calls
// them and the run route reads the document with the same guards in the same words
// (simcase.studio.heat3d_transient).
//   - Steady ↔ Time dependent is one edit. Keys the other kind refuses are removed, with
//     "Time settings removed; Undo restores them." Earlier runs keep their own documents.
//   - Times: a range (start, stop, steps) or a list, written as study.time {"unit":"s","values":[…]};
//     at most 200 times, increasing.
//   - Heat capacity per material, 1e3 to 1e8 J/(m³ K); a uniform initial temperature, 1 to 2000 K.
//   - The heat source window: always, or on from t_on to t_off (both study times). It is set on a heat
//     source node; every heat source shares the one window the engine takes.

import {writtenNumber,listedTimes} from './workspace-number.mjs';
export const STEADY='thermal.steady3d';
import {isMoistureKind,storedTimesWords} from './workspace-model3d-moisture.mjs';
import {unitsOf,inSi} from './workspace-units.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';
export const TRANSIENT='thermal.transient3d';
export const MAX_TIMES=200;
/** Studio's ranges, equal to heat3d_transient.CAPACITY_RANGE and INITIAL_RANGE (a check keeps them so) */
export const CAPACITY_RANGE=Object.freeze([1e3,1e8]);
export const INITIAL_RANGE=Object.freeze([1,2000]);
const e0=v=>v.toExponential(0).replace('e+','e');
export const REMOVED_TEXT='Time settings removed; Undo restores them.';
/** the keys only the time-dependent kind takes (the steady reader refuses them) */
const TRANSIENT_ONLY=Object.freeze(['initial_temperature','heat_source_window','inward_heat_flux','convection']);
const UNITS=Object.freeze([['s',1],['ms',1e-3],['µs',1e-6],['ns',1e-9]]);
/** Every time unit a document may use (the engine's unit menu), in seconds; µ has two code points. */
const SECONDS=Object.freeze({...unitsOf(['time'],['s','ms','us']),'\u00b5s':1e-6,'\u03bcs':1e-6});
/** A value of a unit in seconds, without the digits the product adds (0.3 ms is 0.0003 s, as the engine reads it). */
const inSeconds=(value,unit)=>unit==='s'?value:Number((value*SECONDS[unit]).toPrecision(12));
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
// six significant digits as the run route writes them (Python's %g): 1.5, 300, 5e9, 1e-5
const g6=v=>{
 const x=Number(v);if(x===0||!Number.isFinite(x))return String(x);
 const e=Math.floor(Math.log10(Math.abs(Number(x.toPrecision(6)))));
 const strip=t=>t.includes('.')?t.replace(/\.?0+$/,''):t;
 if(e<-4||e>=6){const [m,p]=x.toExponential(5).split('e');return `${strip(m)}e${Number(p)}`;}
 return strip(x.toFixed(Math.max(0,5-e)));
};

/** The kind of the document's heat entry: 'steady', 'transient' or null. */
export function studyKind(doc){
 const type=doc?.physics?.heat?.type;
 return type===TRANSIENT?'transient':type===STEADY?'steady':null;
}
export const isTransient=doc=>studyKind(doc)==='transient';

/** The study times in seconds (numbers), or [] when the document has none (or a unit the check refuses). */
export function timesOf(doc){
 const t=doc?.study?.time;
 if(isObject(t)&&Object.hasOwn(SECONDS,t.unit))return listedTimes(t).map(v=>inSeconds(Number(v),t.unit));
 return [];
}
/** The display unit of a list of times: the largest of s, ms, µs, ns in which the last time is at least 1. */
export function displayUnit(times){
 const top=Math.max(0,...times.map(t=>Math.abs(Number(t))));
 for(const [name,scale] of UNITS)if(top>=scale)return {name,scale};
 const [name,scale]=UNITS[UNITS.length-1];return {name,scale};
}
/** A time in the study's display unit: "1.5 ms" (the server's words use the same rule). */
export function showTime(t,times){const u=displayUnit(times);return `${g6(Number(t)/u.scale)} ${u.name}`;}

// the kinds whose study is a search for natural frequencies, and those solved at given frequencies
const NATURAL=['mechanics.modes3d','acoustics.modes3d','piezoelectric.modes3d','mechanics.prestressed_modes3d'];
const AT_FREQUENCIES=['em.driven3d','em.induction_heating3d','em.eddy_current3d','acoustics.pressure3d','piezoelectric.harmonic3d'];
/** The Study 1 row's label and note: "Study 1 · Time dependent", "0–20 ms · 40 steps". */
export function studyRow(doc){
 const type=Object.values(doc?.physics||{})[0]?.type;
 if(type==='mechanics.rotating_modes3d')return {label:'Study 1 · Rotation speeds',note:''};
 if(NATURAL.includes(type))return {label:'Study 1 · Natural frequencies',note:''};
 if(AT_FREQUENCIES.includes(type))return {label:'Study 1 · Frequency',note:''};
 if(isMoistureKind(type))return {label:'Study 1 · Time dependent',note:storedTimesWords(doc.study)};
 if(!isTransient(doc))return {label:'Study 1 · Steady',note:''};
 const t=timesOf(doc);
 if(t.length<2)return {label:'Study 1 · Time dependent',note:'no times yet'};
 const u=displayUnit(t);
 return {label:'Study 1 · Time dependent',note:`${g6(t[0]/u.scale)}–${g6(t[t.length-1]/u.scale)} ${u.name} · ${t.length-1} ${t.length===2?'step':'steps'}`};
}

/** Studio's own refusal of a list of times (seconds), in the run route's words, or null. */
export function timesProblem(times){
 if(times.length>MAX_TIMES)return `The study has ${times.length} times; the 3D transient run takes at most ${MAX_TIMES} times.`;
 if(times.length<2)return 'Enter at least two times.';
 if(times.some(t=>!Number.isFinite(t)||t<0))return 'Study times are finite and not negative.';
 for(let i=1;i<times.length;i++)if(!(times[i]>times[i-1]))return `Study times must increase; ${showTime(times[i],times)} comes after ${showTime(times[i-1],times)}.`;
 return null;
}

/**
 * Switch the study: 'steady' or 'transient'. Returns {doc, notice}: to Time dependent, the heat entry
 * becomes thermal.transient3d with an initial temperature (the fixed temperature when every one is
 * the same, else 300 K) and times 0 to 1 s in 10 steps unless it had times; to Steady, the keys the
 * steady reader refuses are removed and the notice says so (Undo restores them).
 */
export function switchStudy(doc,to){
 const out=copy(doc),h=out.physics?.heat;
 if(!isObject(h))fail('Add Heat transfer (3D) first: add a fixed temperature.');
 if(to==='transient'){
  if(h.type===TRANSIENT)return {doc,notice:null};
  if(h.type==='joule.steady3d')fail('Time-dependent Joule heating comes later; remove Electric currents first.');   // J1
  if(h.type==='mechanics.thermoelastic3d')fail('Solid mechanics needs a steady study; thermal stress from transient heat is not in this release.');   // S1
  refuseSwitch(doc,TRANSIENT);
  h.type=TRANSIENT;
  const fixed=[...new Set(Object.values(h.prescribed_temperature||{}).map(String))];
  if(h.initial_temperature===undefined)h.initial_temperature=fixed.length===1?fixed[0]:'300 K';
  if(!isObject(out.study)||out.study.type!=='transient')out.study={type:'transient',time:{unit:'s',values:rangeValues(0,1,10)}};
  return {doc:out,notice:null};
 }
 if(to!=='steady')fail(`Unknown study ${to}.`);
 if(h.type!==TRANSIENT)return {doc,notice:null};
 h.type=STEADY;      // (a Joule document is steady already: it returned above)
 let removed=out.study!==undefined;
 for(const k of TRANSIENT_ONLY)if(h[k]!==undefined){delete h[k];removed=true;}
 delete out.study;
 return {doc:out,notice:removed?REMOVED_TEXT:null};
}

function rangeValues(start,stop,steps){
 return Array.from({length:steps+1},(_,k)=>Number((start+(stop-start)*k/steps).toPrecision(12)));
}
const TIME=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*([a-z\u00b5\u03bc]+)?\s*$/;
/** A time typed in a field ("2 ms", "1.5 min", "0.002", a plain number in seconds) in seconds. */
export function parseTime(raw){
 const m=TIME.exec(String(raw??''));if(!m||!Object.hasOwn(SECONDS,m[2]||'s'))fail(`Enter a time such as 2 ms or 0.5 s; "${raw}" is not one.`);
 return Number(inSeconds(Number(m[1]),m[2]||'s').toPrecision(12));
}
/** A typed time in seconds; text that still shows one of the times `known` is that time, with all its digits. */
const typedTime=(raw,times,known=times)=>known.find(t=>showTime(t,times)===String(raw??'').trim())??parseTime(raw);
/** Set the times from a range: start, stop and a whole number of steps (at most 199). The document's own times are no edit. */
export function setTimesRange(doc,startRaw,stopRaw,stepsRaw){
 const now=timesOf(doc),start=typedTime(startRaw,now,now.slice(0,1)),stop=typedTime(stopRaw,now,now.slice(-1)),steps=Number(stepsRaw);
 if(!Number.isInteger(steps)||steps<1)fail('Steps: a whole number, at least 1.');
 const values=rangeValues(start,stop,steps);
 if(stop>start&&now.length===values.length&&now.every((t,k)=>Math.abs(t-values[k])<=1e-9*stop))return doc;
 return setTimes(doc,values);
}
/** The study times as a list with their units, "0 min, 2 min, 10 min", when they are not equal steps; else ''. */
export function unevenTimesText(doc){
 const t=timesOf(doc),end=t.at(-1);
 if(t.length<3||t.every((v,k)=>Math.abs(v-(t[0]+(end-t[0])*k/(t.length-1)))<=1e-9*Math.abs(end)))return '';
 return listedTimes(doc.study.time).map(v=>`${v} ${doc.study.time.unit}`).join(', ');
}
/** Set the times from a list: times separated by commas or spaces, each with or without a unit. */
export function setTimesList(doc,raw){
 const parts=String(raw??'').split(/[,;\s]+(?![a-z\u00b5\u03bc])/i).map(s=>s.trim()).filter(Boolean);
 return setTimes(doc,parts.map(parseTime));
}
function setTimes(doc,values){
 const problem=timesProblem(values);if(problem)fail(problem);
 const out=copy(doc);out.study={type:'transient',time:{unit:'s',values}};
 return out;
}

const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
/** A typed quantity: {si, text} in one of `units` (the first for a bare number); `aliases` are other spellings of the first. */
function quantityOf(raw,units,label,aliases=[]){
 const m=QNUM.exec(String(raw??''));if(!m)fail(`Enter ${label} as a number or a quantity.`);
 const names=Object.keys(units),given=m[2]===undefined||aliases.includes(m[2].trim())?names[0]:m[2].trim();
 if(!names.includes(given))fail(`${given} is not a unit of ${label} (${names.join(', ')}).`);
 return {si:inSi(Number(m[1]),given),text:`${writtenNumber(m[1])} ${given}`};
}
/** Set the uniform initial temperature: "300" or "300 K", 1 to 2000 K. */
export function setInitialTemperature(doc,raw){
 const {si:v,text}=quantityOf(raw,unitsOf(['initial_temperature'],['K']),'the initial temperature');
 if(!(v>=INITIAL_RANGE[0]&&v<=INITIAL_RANGE[1]))fail(`Initial temperature ${g6(v)} K is outside ${g6(INITIAL_RANGE[0])} to ${g6(INITIAL_RANGE[1])} K.`);
 const out=copy(doc);out.physics.heat.initial_temperature=text;
 return out;
}
const C_UNITS=unitsOf(['volumetric_heat_capacity'],['J/(m^3 K)']),C_SPELLINGS=['J/(m³ K)','J/(m^3*K)','J/m^3/K'];
/** Set a material's heat capacity: "1.66e6" or "1.66e6 J/(m^3 K)", 1e3 to 1e8 J/(m³ K). */
export function setHeatCapacity(doc,material,raw){
 const {si:v,text}=quantityOf(raw,C_UNITS,'heat capacity',C_SPELLINGS);
 if(!(v>=CAPACITY_RANGE[0]&&v<=CAPACITY_RANGE[1]))fail(`Heat capacity of ${material} is ${g6(v)} J/(m³ K); Studio takes ${e0(CAPACITY_RANGE[0])} to ${e0(CAPACITY_RANGE[1])}.`);
 const out=copy(doc);
 if(!isObject(out.materials?.[material]))fail(`No material ${material}.`);
 out.materials[material].volumetric_heat_capacity=text;
 return out;
}
/** The materials whose heat capacity is missing, in document order. */
export const capacityMissing=doc=>Object.entries(doc?.materials||{}).filter(([,p])=>isObject(p)&&p.volumetric_heat_capacity===undefined).map(([n])=>n);

/** The heat source window: null (always on, or not two times: the check refuses it) or [t_on, t_off] in seconds. */
export function sourceWindow(doc){
 const w=doc?.physics?.heat?.heat_source_window;
 try{return Array.isArray(w)&&w.length===2?w.map(parseTime):null;}catch{return null;}
}
/** A heat source row's window note: "on 0–2 ms" or "always on". */
export function windowNote(doc){
 const w=sourceWindow(doc),written=doc?.physics?.heat?.heat_source_window;
 if(!w)return written===undefined?'always on':`on ${[written].flat().map(String).join('–')}`;
 const u=displayUnit([...timesOf(doc),...w]);
 return `on ${g6(w[0]/u.scale)}–${g6(w[1]/u.scale)} ${u.name}`;
}
/**
 * The windows of the heat sources (by region: null for always, else [on, off] in seconds) checked:
 * the 3D transient run takes one window for all heat sources. The refusal, or null.
 */
export function windowsProblem(windows){
 const list=Object.values(windows),same=(a,b)=>a===b||(!!a&&!!b&&a[0]===b[0]&&a[1]===b[1]);
 for(let k=1;k<list.length;k++)if(!same(list[k],list[0])){
  return `Heat sources 1 and ${k+1} have different on times; the 3D transient run takes one window for all heat sources.`;
 }
 return null;
}
/** Set the window from a heat source node: 'always' (no window) or on/off times; every source shares it. */
export function setSourceWindow(doc,onRaw,offRaw){
 const out=copy(doc),h=out.physics.heat;
 if(onRaw==='always'){delete h.heat_source_window;return out;}
 const times=timesOf(doc),on=typedTime(onRaw,times),off=typedTime(offRaw,times);
 if(!(off>on))fail('The heat source turns off after it turns on.');
 for(const [side,t] of [['on',on],['off',off]])
  if(times.length&&!times.includes(t))fail(`Heat source 1 turns ${side} at ${showTime(t,times)}, which is not a study time; add it to the times.`);
 // as the document writes that time: the engine compares the exact values, and seconds of a third of a minute are rounded
 const own=t=>{const s=out.study?.time,k=times.indexOf(t);return k<0?`${t} s`:`${listedTimes(s)[k]} ${s.unit}`;};
 h.heat_source_window=[own(on),own(off)];
 return out;
}

/** The tree rows the time-dependent study adds under Heat transfer (3D), after Thermal conductivity. */
export function transientRows(doc){
 if(!isTransient(doc))return [];
 const h=doc.physics.heat,missing=capacityMissing(doc);
 return [
  {key:'heat:c',label:'Heat capacity',level:3,note:missing.length?`missing for ${missing.join(', ')}`:'from Materials (J/(m³ K))',problem:missing.length>0},
  {key:'heat:initial',label:'Initial temperature',level:3,note:String(h.initial_temperature??'not set'),problem:h.initial_temperature===undefined}];
}
