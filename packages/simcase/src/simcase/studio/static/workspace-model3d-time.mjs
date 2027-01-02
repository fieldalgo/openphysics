// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A time-dependent run's results (T1; Studio 3D physics draft §3.2): the time slider over the exact
// study times (no interpolation), the surface map at that time, one colour range over the whole run
// (or "this time"), the values at that time, T max(t) and the heat rate per boundary as graphs, and
// the probe over time. A run this server holds answers any time (/surface?time=i, /cut and /probe
// with "time"); a run opened from a file shows its kept frames, and the others read
// "Recompute this run to show t = 5 ms." These are pure functions of the run record
// (thermal-transient3d-run-v1) and the live answers; the view mounts them.
import {showTime,displayUnit} from './workspace-model3d-transient.mjs';

export const TRANSIENT_RECORD='thermal-transient3d-run-v1';
/** Under the values table of a time-dependent run: what the balance line says and does not. */
export const BALANCE_NOTE='Gross means every node\'s storage, source, reaction and boundary heat rates added as magnitudes, so flows in opposite directions add instead of cancelling. The residual checks the run\'s balance at the scale of its largest flows, not each step\'s own accuracy.';
export const RANGES=Object.freeze([['run','Whole run'],['time','This time']]);
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);

export const isTransientRecord=r=>isObject(r)&&r.result===TRANSIENT_RECORD;
/** The study times of a record's values, in seconds. */
export const recordTimes=r=>r.values.time.values.map(Number);

/** The slider's label at index i: "t = 20 ms (41 of 41)". */
export function timeLabel(record,i){
 const t=recordTimes(record);return `t = ${showTime(t[i],t)} (${i+1} of ${t.length})`;
}
export const recomputeText=(record,i)=>{const t=recordTimes(record);return `Recompute this run to show t = ${showTime(t[i],t)}.`;};

/**
 * The time slider's state at index i: {index, label, kept (the record holds the map), shown (a map can
 * be shown: kept, or the server holds the run), stale (the inputs changed since the run: greyed),
 * text (the line under the slider)}.
 */
export function sliderState(record,i,{live=false,stale=false}={}){
 const t=recordTimes(record),index=Math.min(Math.max(0,Math.trunc(i)),t.length-1);
 const kept=record.maps==='kept'&&record.frames.includes(index),shown=kept||live;
 return {index,count:t.length,label:timeLabel(record,index),kept,shown,stale,
  text:shown?(stale?`Run inputs changed since this run; it shows t = ${showTime(t[index],t)} as run.`:''):recomputeText(record,index)};
}

/** The colour range: over the whole run (every time's minimum and maximum) or this time's. */
export function colourRange(values,mode,i){
 const lo=values.minimum_temperature.values,hi=values.maximum_temperature.values;
 if(mode==='time')return {min:lo[i],max:hi[i]};
 return {min:Math.min(...lo),max:Math.max(...hi)};
}

// base64 of little-endian float32 (the record's surface temperature: frames x surface nodes)
function decodeF32(b64){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Float32Array(bytes.buffer,bytes.byteOffset,bytes.byteLength/4);
}
function encodeF32(a){
 const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';
 for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}
/** A kept frame's surface temperature (float32 per surface node), or null when the record does not keep it. */
export function keptFrame(record,i){
 if(record.maps!=='kept')return null;
 const f=record.frames.indexOf(i);if(f<0)return null;
 const all=decodeF32(record.surface.temperature),n=all.length/record.frames.length;
 return all.slice(f*n,(f+1)*n);
}
/**
 * The surface answer the result view loads at index i: the record's surface with that time's
 * temperatures (a kept frame, or the live /surface?time=i answer) and the chosen colour range, or
 * null when neither holds that time.
 */
export function frameSurface(record,i,{live=null,mode='run'}={}){
 const temperature=live?live.temperature:(()=>{const f=keptFrame(record,i);return f?encodeF32(f):null;})();
 if(temperature===null)return null;
 const r=colourRange(record.values,mode,i);
 const {frames:_f,time:_t,...rest}=record.surface;
 return {...rest,temperature,time_index:i,temperature_min:{value:r.min,unit:'K'},temperature_max:{value:r.max,unit:'K'}};
}

/** The values table at index i: [label, text] rows (the record's values, nothing interpolated). */
export function valuesRowsAt(values,i,unit,per=1){
 const t=values.time.values.map(Number),u=unit==='um'?'µm':unit;
 const at=loc=>`(${loc.position.values.map(x=>sig(x/per,3)).join(', ')}) ${u}`;
 const place=(v,loc)=>`${sig(v)} K ${loc.regions.length>1?`at the ${loc.regions.join(' / ')} interface`:`in ${loc.regions[0]}`}, ${at(loc)}`;
 const rows=[['Time',`${showTime(t[i],t)} (${i+1} of ${t.length})`],
  ['Temperature, max (whole model)',place(values.maximum_temperature.values[i],values.maximum_temperature_location[i])],
  ['Temperature, min (whole model)',place(values.minimum_temperature.values[i],values.minimum_temperature_location[i])],
  ['Stored heat',`${sig(values.stored_heat.values[i])} J (zero at 0 K)`]];
 if(i===0){rows.push(['Heat rates','from the first step on (each step\'s rates are at its end)']);return rows;}
 const k=i-1,dt=`over ${showTime(t[k],t)}–${showTime(t[i],t)}`;
 rows.push(['Heat source',`${sig(values.generated_heat_rate.values[k])} W ${dt}`]);
 for(const [name,q] of Object.entries(values.outward_heat_rate_by_boundary||{}))rows.push([`Heat rate out through ${name}`,`${sig(q.values[k])} W`]);
 rows.push(['Heat storage rate',`${sig(values.heat_storage_rate.values[k])} W`]);
 // the key over D, the run's largest gross heat rate (largest_gross_heat_rate); a record written before the
 // engine reported D keeps that engine's words, true for its key
 const D=values.largest_gross_heat_rate,key=sig(values.relative_conservation_residual.values[k],3);
 rows.push(['Energy balance residual',`${sig(values.heat_rate_imbalance.values[k],3)} W (${D?`${key} of ${sig(D.value)} W, the largest gross heat rate of the run`:`${key} of the summed heat rates`})`]);
 return rows;
}

/** T max(t): [[t (s), K]] at every study time. */
export const tmaxSeries=values=>values.time.values.map((t,i)=>[Number(t),values.maximum_temperature.values[i]]);
/** The heat rate per boundary: {name: [[t_end (s), W]]} for every step (positive out of the model). */
export function heatRateSeries(values){
 const t=values.time.values.map(Number),out={};
 for(const [name,q] of Object.entries(values.outward_heat_rate_by_boundary||{}))out[name]=q.values.map((v,k)=>[t[k+1],v]);
 return out;
}

/**
 * A line graph as SVG text (role img, with its title and the data's extremes in words). By default x is
 * a time shown in the unit that reads best for `times`. With `x` ({name, unit}), x is that quantity in
 * its unit instead (a sweep's parameter, cad_document_v12.md section 10). A point whose y is not a
 * finite number breaks its line (a refused sweep point); `dots` marks every point.
 */
export function lineGraph(series,{title,yUnit,times,width=320,height=160,marker=null,x=null,dots=false}){
 const finite=p=>Number.isFinite(p[1]);
 const all=Object.values(series).flat().filter(finite);if(!all.length)return '';
 const u=x?{scale:1,name:x.unit}:displayUnit(times),showX=x?v=>`${sig(v)} ${x.unit}`:v=>showTime(v,times);
 const xs=x?Object.values(series).flat():all;
 const x0=Math.min(...xs.map(p=>p[0])),x1=Math.max(...xs.map(p=>p[0]));
 let y0=Math.min(...all.map(p=>p[1])),y1=Math.max(...all.map(p=>p[1]));if(y1===y0){y0-=1;y1+=1;}
 const L=48,R=8,T=18,B=28,X=v=>L+(x1>x0?(v-x0)/(x1-x0):0.5)*(width-L-R),Y=v=>height-B-(v-y0)/(y1-y0)*(height-T-B);
 const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
 const words=`${title}: ${sig(y0)} to ${sig(y1)}${yUnit?` ${yUnit}`:''} over ${x?`${x.name} `:''}${showX(x0)} to ${showX(x1)}`;
 // each run of finite points is one polyline; a series without gaps is one, as before
 const runs=pts=>{const out=[[]];for(const p of pts){if(finite(p))out.at(-1).push(p);else if(out.at(-1).length)out.push([]);}return out.filter(r=>r.length);};
 const lines=Object.entries(series).map(([name,pts],k)=>runs(pts).map(run=>`<polyline class="m3-graph-line m3-graph-line-${k%6}" fill="none" points="${run.map(([a,b])=>`${X(a).toFixed(1)},${Y(b).toFixed(1)}`).join(' ')}"><title>${esc(name)}</title></polyline>`).join('')+
  (dots?pts.filter(finite).map(([a,b])=>`<circle class="m3-graph-dot m3-graph-line-${k%6}" cx="${X(a).toFixed(1)}" cy="${Y(b).toFixed(1)}" r="2.5"><title>${esc(`${name}: ${sig(b)}${yUnit?` ${yUnit}`:''} at ${showX(a)}`)}</title></circle>`).join(''):'')).join('');
 const mark=marker===null?'':`<line class="m3-graph-mark" x1="${X(marker).toFixed(1)}" x2="${X(marker).toFixed(1)}" y1="${T}" y2="${height-B}"/>`;
 return `<svg class="m3-graph" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" role="img" aria-label="${esc(words)}">`+
  `<text x="${L}" y="12">${esc(title)}${yUnit?` (${esc(yUnit)})`:''}</text>`+
  `<text x="2" y="${T+8}">${esc(sig(y1,4))}</text><text x="2" y="${height-B}">${esc(sig(y0,4))}</text>`+
  `<text x="${L}" y="${height-6}">${esc(sig(x0/u.scale,4))}</text><text x="${width-R-40}" y="${height-6}">${esc(sig(x1/u.scale,4))} ${esc(u.name)}</text>`+
  `<line class="m3-graph-axis" x1="${L}" x2="${L}" y1="${T}" y2="${height-B}"/><line class="m3-graph-axis" x1="${L}" x2="${width-R}" y1="${height-B}" y2="${height-B}"/>`+
  lines+mark+`</svg>`;
}

/** The probe over time as the CSV the server exports (time_s,temperature_K, the point in metres in the header). */
export function probeSeriesText(answer,unit){
 const u=unit==='um'?'µm':unit,t=answer.time.values,v=answer.temperature.values;
 return `T(t) at (${answer.point.join(', ')}) ${u} in ${answer.region}: ${sig(v[0])} K at ${showTime(t[0],t)} to ${sig(v[v.length-1])} K at ${showTime(t[t.length-1],t)}; max ${sig(Math.max(...v))} K.`;
}

/** The Messages line after a time-dependent run: its peak over the run, where and when. */
export function transientCompleteText(i,record){
 const v=record.values,hi=v.maximum_temperature.values,k=hi.indexOf(Math.max(...hi)),t=recordTimes(record),loc=v.maximum_temperature_location[k];
 const where=loc.regions.length>1?`at the ${loc.regions.join(' / ')} interface`:`in ${loc.regions[0]}`;
 return `Run ${i+1} complete: maximum ${sig(hi[k])} K ${where} at t = ${showTime(t[k],t)} (${t.length} times). Its results belong to that run; editing the model does not change them.`;
}
