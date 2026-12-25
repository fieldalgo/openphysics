// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The surface of chosen bodies of a steady heat run (stage 8, the customer's path): a record's `surface` holds the
// outer boundary of the whole model only, so an air region around a part hides the part's temperature. The record's
// kept `field` (its nodes, its tetrahedra with each one's body, the temperature at every node) gives any body's own
// boundary: the faces of the chosen bodies' tetrahedra that no other chosen tetrahedron shares. This module builds
// that surface in the form TemperatureView3D.load reads, one face per body.
import {cadBodyName} from './workspace-cad-boundaries.mjs';

const fromBase64=text=>{
 const bytes=typeof Buffer!=='undefined'?Uint8Array.from(Buffer.from(text,'base64')):Uint8Array.from(atob(text),c=>c.charCodeAt(0));
 return bytes;
};
const read=(text,Type)=>{const b=fromBase64(text);return new Type(b.buffer,b.byteOffset,b.byteLength/Type.BYTES_PER_ELEMENT);};
const toBase64=typed=>{
 const bytes=new Uint8Array(typed.buffer,typed.byteOffset,typed.byteLength);
 if(typeof Buffer!=='undefined')return Buffer.from(bytes).toString('base64');
 let s='';for(let i=0;i<bytes.length;i+=0x8000)s+=String.fromCharCode(...bytes.subarray(i,i+0x8000));
 return btoa(s);
};

/** The bodies a record's field names, in its order, or [] without a kept field. */
export const fieldBodies=record=>Array.isArray(record?.field?.region_names)?[...record.field.region_names]:[];

// the faces of a tetrahedron (a, b, c, d), each with the vertex it leaves out
const FACES=[[1,2,3,0],[0,3,2,1],[0,1,3,2],[0,2,1,3]];

/**
 * The surface of the bodies `shown` (names) of a record with a kept field: their boundary as one union (a face two
 * shown bodies share is inside it and left out), each triangle turned outward and owned by its body's face entry.
 * Temperatures are the field's at the mesh's vertices (a second-order field's edge nodes come after them and are
 * not used). Returns the surface ({origin_m, unit, faces, regions, counts, positions, indices, triangle_faces,
 * temperature, temperature_min, temperature_max}, base64 arrays as a record's surface has them), or null when the
 * record keeps no field or no shown body has a tetrahedron.
 */
export function bodySurface(record,shown){
 const b=boundary(record,shown);
 if(!b||!record.field.temperature_k)return null;
 const T=read(record.field.temperature_k,Float64Array),temp=new Float32Array(b.node.length);
 let lo=Infinity,hi=-Infinity;
 b.node.forEach((v,i)=>{temp[i]=T[v];if(T[v]<lo)lo=T[v];if(T[v]>hi)hi=T[v];});
 return {...b.surface,temperature:toBase64(temp),temperature_min:{value:lo,unit:'K'},temperature_max:{value:hi,unit:'K'}};
}

/** The boundary of the shown bodies' tetrahedra: {surface (the geometry keys), node and region (the field node and the
 * body of each surface vertex), want (the shown region numbers)}, or null. */
function boundary(record,shown){
 const f=record?.field;
 if(!f?.nodes_m||!f.tetrahedra||!f.regions)return null;
 const names=f.region_names??[],want=new Set(names.map((n,i)=>shown.includes(n)?i:-1).filter(i=>i>=0));
 if(!want.size)return null;
 const x=read(f.nodes_m,Float64Array),tets=read(f.tetrahedra,Uint32Array),regions=read(f.regions,Uint32Array);
 // count each face of a shown tetrahedron by its sorted vertices; a face counted once is on the boundary
 const seen=new Map();
 const key=(a,b,c)=>{const s=[a,b,c].sort((p,q)=>p-q);return s[0]+','+s[1]+','+s[2];};
 for(let t=0;t<regions.length;t++){
  if(!want.has(regions[t]))continue;
  for(const [i,j,k,o] of FACES){
   const v=[tets[4*t+i],tets[4*t+j],tets[4*t+k]],id=key(...v),hit=seen.get(id);
   if(hit)hit.count++;else seen.set(id,{count:1,v,opposite:tets[4*t+o],region:regions[t]});
  }
 }
 const origin=Array.isArray(record.surface?.origin_m)?record.surface.origin_m:[0,0,0];
 const byRegion=new Map();
 for(const s of seen.values()){
  if(s.count!==1)continue;
  // outward: the normal points away from the left-out vertex
  let [a,b,c]=s.v;
  const p=i=>[x[3*i],x[3*i+1],x[3*i+2]];
  const A=p(a),B=p(b),C=p(c),O=p(s.opposite);
  const u=[B[0]-A[0],B[1]-A[1],B[2]-A[2]],w=[C[0]-A[0],C[1]-A[1],C[2]-A[2]];
  const nrm=[u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]];
  if(nrm[0]*(O[0]-A[0])+nrm[1]*(O[1]-A[1])+nrm[2]*(O[2]-A[2])>0)[b,c]=[c,b];
  if(!byRegion.has(s.region))byRegion.set(s.region,[]);
  byRegion.get(s.region).push(a,b,c);
 }
 if(!byRegion.size)return null;
 const index=new Map(),pos=[],node=[],region=[],ix=[],owner=[],faces=[];
 for(const r of [...byRegion.keys()].sort((p,q)=>p-q)){
  const list=byRegion.get(r),first=ix.length/3;
  for(const v of list){
   // one vertex per node and body: a node two shown bodies share (the rim of a bonded interface) has a vertex in
   // each, so each body's face shows that body's own value (a stress is discontinuous there)
   const at=v+'|'+r;
   if(!index.has(at)){index.set(at,pos.length/3);pos.push(x[3*v]-origin[0],x[3*v+1]-origin[1],x[3*v+2]-origin[2]);node.push(v);region.push(r);}
   ix.push(index.get(at));
  }
  const id=faces.length;
  for(let t=0;t<list.length/3;t++)owner.push(id);
  faces.push({id,axis:null,minus:[names[r]],plus:[],names:[],first_triangle:first,triangle_count:list.length/3});
 }
 return {want,node:Uint32Array.from(node),region:Uint32Array.from(region),surface:{origin_m:origin,unit:record.surface?.unit??'mm',faces,
  regions:[...byRegion.keys()].sort((p,q)=>p-q).map(r=>({name:names[r],void:false})),
  counts:{faces:faces.length,triangles:ix.length/3,vertices:pos.length/3,edges:0},
  positions:toBase64(new Float32Array(pos)),indices:toBase64(new Uint32Array(ix)),triangle_faces:toBase64(new Uint32Array(owner))}};
}

// ---- the same for a study run's maps -----------------------------------------------------------------------
// A study record's field (sections 10 of versions 10, 11 and 14) keeps, besides the mesh: the temperature at every
// node (one array, or one per saved time), the potential at every node, the displacement at every node, and the von
// Mises and the three principal stresses (largest first) on every tetrahedron (one array, or one per saved time).
// The record's surface holds the same on the model's outer boundary, the stresses as volume-weighted means over the
// tetrahedra at each vertex. bodyFieldSurface builds that surface for chosen bodies: their own boundary, a vertex per
// node and body where bodies meet, each value taken at its vertices, and each stress averaged over that vertex's own
// body's tetrahedra (so a soft air body around a part does not pull the part's stress at its faces), with the ranges
// over that surface.

const atAll=(x,f)=>Array.isArray(x)?x.map(f):f(x);
const flat=x=>Array.isArray(x)?x:[x];

/**
 * The surface of the bodies `shown` of a study record with a kept field, with the record surface's keys:
 * positions, indices, triangle_faces, faces, regions, counts, origin_m, unit, and of temperature, potential,
 * displacement, von_mises, principal_max and principal_min those the field keeps (a list when it keeps one per
 * saved time), with their ranges over this surface and every saved time (temperature_min/max in K,
 * potential_min/max in V, von_mises_min/max, principal_min_min and principal_max_max in Pa). Null when the record
 * keeps no field or no shown body has a tetrahedron.
 */
export function bodyFieldSurface(record,shown){
 const f=record?.field;
 if(!f?.nodes_m||!f.tetrahedra||!f.regions)return null;
 const b=boundary(record,shown);
 if(!b)return null;
 const out={...b.surface},node=b.node,body=b.region,nv=node.length,want=b.want;
 const x=read(f.nodes_m,Float64Array),tets=read(f.tetrahedra,Uint32Array),regions=read(f.regions,Uint32Array);
 const range=(arrays,unit)=>{let lo=Infinity,hi=-Infinity;for(const a of arrays)for(const v of a){if(v<lo)lo=v;if(v>hi)hi=v;}
  return [{value:lo,unit},{value:hi,unit}];};
 // values at nodes: one per node, or `k` per node
 const atNodes=(text,k=1)=>{const a=read(text,Float64Array),o=new Float32Array(nv*k);for(let v=0;v<nv;v++)for(let c=0;c<k;c++)o[k*v+c]=a[k*node[v]+c];return o;};
 if(f.temperature_k!==undefined){
  const t=flat(f.temperature_k).map(s=>atNodes(s));
  out.temperature=Array.isArray(f.temperature_k)?t.map(toBase64):toBase64(t[0]);
  [out.temperature_min,out.temperature_max]=range(t,'K');
 }
 if(typeof f.potential_v==='string'){const p=atNodes(f.potential_v);out.potential=toBase64(p);[out.potential_min,out.potential_max]=range([p],'V');}
 if(f.displacement_m!==undefined)out.displacement=atAll(f.displacement_m,s=>toBase64(atNodes(s,3)));
 // batch 14: a second-order record whose surface reads "nodal_average" keeps a row per (body, vertex) in
 // field.nodal_stress; a hidden body's neighbours are looked up there, as the record's own surface was made
 if(f.nodal_stress){
  const ns=f.nodal_stress,rows=new Map(),at=read(ns.nodes,Uint32Array),of=read(ns.bodies,Uint32Array);
  for(let i=0;i<at.length;i++)rows.set(at[i]+'|'+of[i],i);
  const pick=(text,k,c)=>{const a=read(text,Float64Array),o=new Float32Array(nv);
   for(let v=0;v<nv;v++){const i=rows.get(node[v]+'|'+body[v]);o[v]=i===undefined?0:a[k*i+c];}return o;};
  const m=flat(ns.von_mises_pa).map(t=>pick(t,1,0));out.von_mises=Array.isArray(ns.von_mises_pa)?m.map(toBase64):toBase64(m[0]);
  [out.von_mises_min,out.von_mises_max]=range(m,'Pa');
  const hi=flat(ns.principal_pa).map(t=>pick(t,3,0)),lo=flat(ns.principal_pa).map(t=>pick(t,3,2)),many=Array.isArray(ns.principal_pa);
  out.principal_max=many?hi.map(toBase64):toBase64(hi[0]);out.principal_min=many?lo.map(toBase64):toBase64(lo[0]);
  out.principal_max_max=range(hi,'Pa')[1];out.principal_min_min=range(lo,'Pa')[0];
  out.stress_reading='nodal_average';
 }else if(f.von_mises_pa!==undefined||f.principal_stress_pa!==undefined){
  // volume-weighted means at each surface vertex over its own body's tetrahedra (the rule for the record's
  // surface: a vertex per body where bodies meet)
  const local=new Map();for(let v=0;v<nv;v++)local.set(node[v]+'|'+body[v],v);
  const weight=new Float64Array(nv),vol=[];
  for(let t=0;t<regions.length;t++){
   if(!want.has(regions[t]))continue;
   const p=j=>[x[3*tets[4*t+j]],x[3*tets[4*t+j]+1],x[3*tets[4*t+j]+2]];
   const [a,b,c,d]=[0,1,2,3].map(p),u=b.map((q,i)=>q-a[i]),w=c.map((q,i)=>q-a[i]),z=d.map((q,i)=>q-a[i]);
   const V=Math.abs(u[0]*(w[1]*z[2]-w[2]*z[1])-u[1]*(w[0]*z[2]-w[2]*z[0])+u[2]*(w[0]*z[1]-w[1]*z[0]))/6;
   vol.push([t,V]);
   for(let j=0;j<4;j++){const v=local.get(tets[4*t+j]+'|'+regions[t]);if(v!==undefined)weight[v]+=V;}
  }
  const means=(text,k,pick)=>{const a=read(text,Float64Array),o=new Float32Array(nv),s=new Float64Array(nv);
   for(const [t,V] of vol)for(let j=0;j<4;j++){const v=local.get(tets[4*t+j]+'|'+regions[t]);if(v!==undefined)s[v]+=V*a[k*t+pick];}
   for(let v=0;v<nv;v++)o[v]=weight[v]>0?s[v]/weight[v]:0;return o;};
  if(f.von_mises_pa!==undefined){const m=flat(f.von_mises_pa).map(s=>means(s,1,0));out.von_mises=Array.isArray(f.von_mises_pa)?m.map(toBase64):toBase64(m[0]);
   [out.von_mises_min,out.von_mises_max]=range(m,'Pa');}
  if(f.principal_stress_pa!==undefined){
   const hi=flat(f.principal_stress_pa).map(s=>means(s,3,0)),lo=flat(f.principal_stress_pa).map(s=>means(s,3,2));
   const many=Array.isArray(f.principal_stress_pa);
   out.principal_max=many?hi.map(toBase64):toBase64(hi[0]);out.principal_min=many?lo.map(toBase64):toBase64(lo[0]);
   out.principal_max_max=range(hi,'Pa')[1];out.principal_min_min=range(lo,'Pa')[0];
  }
 }
 return out;
}

/**
 * The bodies a study map shows: {bodies (all the field names), shown, partial}, from the names hidden (a Set kept
 * by the caller, cleared of names the record does not have). A record with one body, or without a kept field, is
 * never partial.
 */
/**
 * The bodies hidden in every result shown (stage 8, item 9, step d): one set for the steady heat field, the study
 * and structural maps, so that a body hidden in one result (an air region, say) stays hidden in the next. A body
 * that a run does not hold is kept in the set and ignored for that run.
 */
export const HIDDEN_BODIES=new Set();

export function shownBodies(record,hidden){
 const bodies=record?.field?fieldBodies(record):[];
 const shown=bodies.filter(b=>!hidden.has(b));
 return {bodies,shown,partial:bodies.length>1&&shown.length<bodies.length};
}

/** The words after a partial map's colour range: {en, ko}, naming the bodies shown and the whole run's range text. */
export const partialScaleText=(shown,whole)=>({en:` · colour scale over the surface of the bodies shown (${shown.join(', ')}); the whole run: ${whole}`,
 ko:` · 색 범위: 보이는 바디(${shown.join(', ')})의 표면; 실행 전체: ${whole}`});
export const NO_BODY_TEXT={en:'Choose at least one body to show.',ko:'보일 바디를 하나 이상 고르세요.'};

/**
 * A "Bodies shown" fieldset (one checkbox per body, data-body) for a map, or null for a record with fewer than two
 * bodies. Each change updates `hidden` and calls onChange().
 */
export function bodyChoice(record,hidden,{word,onChange,className='cad-map-bodies'}){
 const {bodies}=shownBodies(record,hidden);
 if(bodies.length<2)return null;
 const box=document.createElement('fieldset');box.className=className;
 const legend=document.createElement('legend');legend.textContent=word('Bodies shown','보이는 바디');box.append(legend);
 for(const b of bodies){
  const label=document.createElement('label'),tick=document.createElement('input');tick.type='checkbox';tick.checked=!hidden.has(b);tick.dataset.body=b;
  tick.onchange=()=>{if(tick.checked)hidden.delete(b);else hidden.add(b);onChange();};
  label.append(tick,' ',cadBodyName(record?.document,b));label.translate=false;box.append(label,' ');
 }
 return box;
}
