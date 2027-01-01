// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: two runs side by side, one component for every 2D page. Everything here is read from the two records
// alone (nothing is rescaled or derived from a model of how the runs differ):
// - the value rows and the boundary table, paired by name (a row's label, a boundary's name and a column's key),
//   never by order: run a, run b, b − a and (b − a) / |a|. The percent is blank where |a| is below the rounding level
//   of its quantity (ROUNDING of the largest |value| of that quantity in run a), so no "1e9 %" appears. A row with
//   different units, or in one run only, has no difference: its other cells are blank, never zero;
// - the difference field b − a, only where the two meshes are the same, bit for bit (nodes, triangles, edges): in the
//   field's own order (P0 per triangle, P1, P2 at nodes and edge midpoints), as a record the map and the cut line read;
//   a field with a mask has one when both runs have the same mask, and a phase differs the short way round;
// - meshes that differ give no difference field and say why; the cut line then draws each run's own curve
//   (cutLine of each record) on the same line;
// - records in time compare at the same instant (the same t, bit for bit) or say there is none.
import {fieldValues,instantsOf,atInstant,axisOf,sig,words} from './workspace-physics2d.mjs';
import {cutLine,orderOf,wrapPhase} from './workspace-physics2d-cutline.mjs';

export const ROUNDING=1e-12;   // a value below this share of its quantity's largest |value| in run a has no percent

const fail=m=>{throw new Error(m);};
const isNumber=v=>typeof v==='number'&&Number.isFinite(v);

/** The two records are of one kind: the same adapter (its quantities; Stokes and Navier-Stokes flow compare), else the same kind. */
export const sameKind=(a,b)=>(a.adapter??a.kind??null)===(b.adapter??b.kind??null);

/** The two meshes are the same, bit for bit: the same nodes, triangles and edges (their base64 text). */
export function sameMesh(a,b){
 const m=a.mesh,n=b.mesh;
 return m.node_count===n.node_count&&m.triangle_count===n.triangle_count&&m.nodes===n.nodes&&m.triangles===n.triangles&&(m.edges??'')===(n.edges??'');
}
/** Why two meshes differ, in a few words (the counts, else "positions"). */
export function meshDifference(a,b){
 const m=a.mesh,n=b.mesh;
 if(m.node_count!==n.node_count||m.triangle_count!==n.triangle_count)
  return words('compare_mesh_counts',{na:m.node_count,ta:m.triangle_count,nb:n.node_count,tb:n.triangle_count});
 return words('compare_mesh_positions');
}

/** The instant of b with the same time (sweep point, step or frequency) as instant k of a: its index, or null. */
export function sameInstant(a,k,b){
 const na=instantsOf(a),nb=instantsOf(b);
 if(!na&&!nb)return 0;
 if(!na||!nb||axisOf(a)!==axisOf(b))return null;
 // a point of time, a sweep, a load path or a frequency: the same when its numbers are the same, bit for bit
 const at=r=>(r.time?.values??r.frequency?.values??r.sweep?.points??r.path?.points??[]).map(x=>JSON.stringify(x));
 const t=at(a)[k],j=at(b).indexOf(t);
 return j<0?null:j;
}

function difference(va,vb,scale){
 // a row of words (an engine's name, a mesh's counts) shows both texts and has no difference
 const kept=v=>isNumber(v)||typeof v==='string'?v:null;
 if(!isNumber(va)||!isNumber(vb))return {a:kept(va),b:kept(vb),diff:null,percent:null};
 const d=vb-va;
 return {a:va,b:vb,diff:d,percent:Math.abs(va)<ROUNDING*scale||va===0?null:100*d/Math.abs(va)};
}
/** The largest |value| of row `label` in a record over its instants (its own value for a record of one state). */
function rowScale(whole,label){
 let m=0;const n=instantsOf(whole),take=r=>{for(const [l,v] of r.values||[])if(l===label&&isNumber(v))m=Math.max(m,Math.abs(v));};
 if(!n)take(whole);else for(let k=0;k<n;k++)take(atInstant(whole,k));
 return m;
}
function columnScale(whole,key){
 let m=0;const n=instantsOf(whole),take=r=>{for(const row of r.boundary?.rows||[])if(isNumber(row[key]))m=Math.max(m,Math.abs(row[key]));};
 if(!n)take(whole);else for(let k=0;k<n;k++)take(atInstant(whole,k));
 return m;
}

/** The value rows of two records: [{label, unit, a, b, diff, percent, note}], by label, in a's order then b's own. */
export function compareValues(a,b,{wholeA=a}={}){
 const rows=[],of=r=>new Map((r.values||[]).filter(([l])=>l!=='Warning').map(([l,v,u])=>[l,{v,u:u??''}]));
 const A=of(a),B=of(b);
 for(const [label,x] of A){const y=B.get(label);
  if(!y){rows.push({label,unit:x.u,a:x.v??null,b:null,diff:null,percent:null,note:'only_a'});continue;}
  if(x.u!==y.u){rows.push({label,unit:x.u,unitB:y.u,a:x.v??null,b:y.v??null,diff:null,percent:null,note:'units'});continue;}
  rows.push({label,unit:x.u,...difference(x.v,y.v,rowScale(wholeA,label))});}
 for(const [label,y] of B)if(!A.has(label))rows.push({label,unit:y.u,a:null,b:y.v??null,diff:null,percent:null,note:'only_b'});
 return rows;
}

/** The boundary tables of two records: {columns: [{key, title, unit}], rows: [{name, cells: {key: difference}, note}]},
 * by boundary name and column key. */
export function compareBoundaries(a,b,{wholeA=a}={}){
 const ba=a.boundary,bb=b.boundary;if(!ba&&!bb)return null;
 const colsA=ba?.columns||[],colsB=new Map((bb?.columns||[]).map(c=>[c.key,c]));
 const columns=colsA.filter(c=>colsB.has(c.key)&&(colsB.get(c.key).unit??'')===(c.unit??'')).map(c=>({key:c.key,title:c.title,unit:c.unit??''}));
 const left=colsA.filter(c=>!columns.some(x=>x.key===c.key)).map(c=>c.key);
 const rowsB=new Map((bb?.rows||[]).map(r=>[r.name,r])),rows=[];
 const scales=new Map(columns.map(c=>[c.key,columnScale(wholeA,c.key)]));
 for(const r of ba?.rows||[]){const s=rowsB.get(r.name);
  rows.push({name:r.name,note:s?'':'only_a',cells:Object.fromEntries(columns.map(c=>[c.key,s?difference(r[c.key],s[c.key],scales.get(c.key)):difference(r[c.key],null,0)]))});}
 for(const s of bb?.rows||[])if(!(ba?.rows||[]).some(r=>r.name===s.name))
  rows.push({name:s.name,note:'only_b',cells:Object.fromEntries(columns.map(c=>[c.key,difference(null,s[c.key],0)]))});
 return {columns,rows,notCompared:left};
}

/** Two fields have a value at the same places: no mask, or the same one. */
const sameMask=(a,f,b,g)=>!f.mask&&!g.mask||!!f.mask&&!!g.mask&&JSON.stringify(a.masks?.[f.mask])===JSON.stringify(b.masks?.[g.mask]);
/** The fields both records hold with the same order, unit and mask: [{name, title, unit, order}]. */
export function commonFields(a,b){
 return a.fields.filter(f=>!f.absent).map(f=>{const g=b.fields.find(x=>x.name===f.name&&!x.absent);
  return g&&orderOf(f)===orderOf(g)&&(f.unit??'')===(g.unit??'')&&sameMask(a,f,b,g)?{name:f.name,title:f.title,unit:f.unit??'',order:orderOf(f),spec:f}:null;}).filter(Boolean);
}

/** The one-third octave band values of two records: [{name, unit, rows: [{nominal, a, b, diff, percent, notes: [a's, b's]}]}], by the
 * series' name and the band's nominal frequency. A band is a mean over its frequencies, so this does not depend on the
 * shown frequency, and two runs with other numbers of frequencies per band compare. */
export function compareBands(a,b){
 const of=r=>(r.history?.series??[]).filter(s=>s.bands?.length),B=new Map(of(b).map(s=>[s.name,s])),out=[];
 for(const s of of(a)){const t=B.get(s.name);if(!t||(t.unit??'')!==(s.unit??''))continue;
  const mine=new Map(s.bands.map(x=>[x.nominal,x])),theirs=new Map(t.bands.map(x=>[x.nominal,x]));
  const scale=Math.max(0,...s.bands.map(x=>Math.abs(x.value??0)));
  out.push({name:s.name,unit:s.unit??'',rows:[...new Set([...mine.keys(),...theirs.keys()])].sort((x,y)=>x-y).map(nominal=>{const x=mine.get(nominal),y=theirs.get(nominal);
   return {nominal,...difference(x?.value??null,y?.value??null,scale),notes:[x?x.note??'':null,y?y.note??'':null]};})});}
 return out;
}

/** The difference record: run a's record with each common field replaced by b − a (Float64Array, its own order), the
 * vector by b − a when both have one of one order; null when the meshes differ. Its fields are named as a's, titled
 * "Δ title", and carry their symmetric range (±max |b − a|). */
export function differenceRecord(a,b){
 if(!sameMesh(a,b))return null;
 const fields=commonFields(a,b).map(f=>{const va=fieldValues(a,f.name),vb=fieldValues(b,f.name);
  if(va.length!==vb.length)fail(`The two runs' ${f.title} have different lengths.`);
  const turn=f.name===a.complex?.phase?a.complex.phase_unit:null;      // a phase
  const d=new Float64Array(va.length);let m=0;for(let i=0;i<d.length;i++){d[i]=turn?wrapPhase(vb[i]-va[i],turn):vb[i]-va[i];const x=Math.abs(d[i]);if(x>m)m=x;}
  // a colour range symmetric about zero; two equal runs give a field that is zero everywhere (drawn flat, at zero)
  // (a logarithmic colour does not hold a difference, which changes sign)
  const {values,range,colour,floor,...spec}=f.spec;
  return {...spec,title:`Δ ${f.spec.title}`,array:d,difference:true,symmetric:m,...(m>0?{range:[-m,m]}:{})};});
 let vector=null;
 if(a.vector&&b.vector&&(a.vector.interpolation??'p1')===(b.vector.interpolation??'p1')&&(a.vector.unit??'')===(b.vector.unit??'')){
  const dec=v=>{if(v.array)return v.array;const t=atob(v.values),u=new Uint8Array(t.length);for(let i=0;i<t.length;i++)u[i]=t.charCodeAt(i);return new Float32Array(u.buffer);};
  const va=dec(a.vector),vb=dec(b.vector);
  if(va.length===vb.length){const d=new Float64Array(va.length);for(let i=0;i<d.length;i++)d[i]=vb[i]-va[i];
   const {values,...spec}=a.vector;vector={...spec,title:`Δ ${a.vector.title}`,array:d};}}
 const out={...a,fields,vector,difference:true,default_field:fields.some(f=>f.name===a.default_field)?a.default_field:fields[0]?.name};
 if(a.complex&&b.complex)out.complex_pair=[a,b];   // the cut line reads each run's own complex pressure
 delete out.complex;delete out.deformation;delete out.history;delete out.steps;delete out.time;delete out.sweep;delete out.path;delete out.frequency;
 return out;
}

/** Two runs on one cut line: each run's own cut (cutLine of each record; the curves are not interpolated onto one
 * another and nothing is subtracted when the meshes differ). */
export const cutPair=(a,b,p,q)=>({a:cutLine(a,p,q),b:cutLine(b,p,q)});

/** The whole comparison of shown run a (instant k) with run b: {ok, reason?, instant: [ka, kb], values, boundaries, bands,
 * fields, fieldsLeft: [titles of a's fields without a difference], mesh: {same, why}, stale: [names]}. `names` are the two runs' names ("Run 2"), `stale` their out-of-date flags. */
export function compareRuns(wholeA,wholeB,{instant=0,names=['run a','run b'],stale=[false,false]}={}){
 if(!sameKind(wholeA,wholeB))return {ok:false,reason:words('compare_kinds',{a:names[0],b:names[1]})};
 const na=instantsOf(wholeA),ka=na?Math.min(Math.max(0,instant|0),na-1):0,kb=sameInstant(wholeA,ka,wholeB);
 if(kb===null)return {ok:false,reason:words(axisOf(wholeA)==='frequency'?'compare_no_frequency':'compare_no_instant',{b:names[1]}),instant:[ka,null],bands:compareBands(wholeA,wholeB)};
 const a=atInstant(wholeA,ka),b=atInstant(wholeB,kb);
 const same=sameMesh(a,b);
 return {ok:true,instant:[ka,kb],values:compareValues(a,b,{wholeA}),boundaries:compareBoundaries(a,b,{wholeA}),bands:compareBands(wholeA,wholeB),
  fields:commonFields(a,b).map(({spec,...f})=>f),fieldsLeft:a.fields.filter(f=>!f.absent&&!commonFields(a,b).some(x=>x.name===f.name)).map(f=>f.title),mesh:{same,why:same?'':meshDifference(a,b)},
  stale:names.filter((_,i)=>stale[i]),records:[a,b]};
}

/** A difference's cells as text: a, b, b − a, percent (blank where there is none). */
export function differenceCells(d,digits=6){
 const t=v=>v===null||v===undefined?'':typeof v==='string'?v:sig(v,digits);
 return [t(d.a),t(d.b),t(d.diff),d.percent===null||d.percent===undefined?'':`${sig(d.percent,3)} %`];
}
