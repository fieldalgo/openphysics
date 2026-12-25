// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A number typed in a field, as a document writes it. The fields take ".5" and "5."; the document reader wants a digit
// on both sides of the point, so every page that writes the typed text of a number writes it through here.

/** The typed number with a digit on both sides of its point: ".5" is "0.5", "5." is "5", "1.e3" is "1e3". Any other
 * text comes back as it is. */
export const writtenNumber=text=>{
 const t=String(text).trim(),m=/^([+-]?)(\d*)\.(\d*)([eE][+-]?\d+)?$/.exec(t);
 if(!m||!(m[2]||m[3]))return t;
 return `${m[1]}${m[2]||'0'}${m[3]?`.${m[3]}`:''}${m[4]??''}`;
};
/** The same for a typed quantity, "<number> <unit>"; a name or an expression comes back as it is. */
export const writtenQuantity=text=>{
 const t=String(text).trim(),m=/^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)(\s+[^\s\d+\-*/(].*)$/.exec(t);
 return m?writtenNumber(m[1])+m[2]:t;
};
/** The components of a vector as a document may write it, a list of quantities or {unit, values}: a text each, "5 mm". */
export const componentsOf=v=>v!==null&&typeof v==='object'&&Array.isArray(v.values)?v.values.map(x=>`${x}${v.unit===undefined?'':` ${v.unit}`}`):[].concat(v??[]);

/** The times of a document's study.time, in its own unit: its values, or those of start, stop and steps; [] when it gives neither. */
export function listedTimes(time){
 if(Array.isArray(time?.values))return time.values;
 const [start,stop,steps]=[time?.start,time?.stop,time?.steps].map(Number);
 if(!(Number.isInteger(steps)&&steps>=1&&steps<=1e6&&Number.isFinite(start)&&stop>start))return [];
 return Array.from({length:steps+1},(_,k)=>k===steps?stop:Number((start+(stop-start)*k/steps).toPrecision(15)));
}
