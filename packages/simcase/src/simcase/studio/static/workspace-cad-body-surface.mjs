// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The surface of chosen bodies of a steady heat run (stage 8, the customer's path): a record's `surface` holds the
// outer boundary of the whole model only, so an air region around a part hides the part's temperature. The record's
// kept `field` (its nodes, its tetrahedra with each one's body, the temperature at every node) gives any body's own
// boundary: the faces of the chosen bodies' tetrahedra that no other chosen tetrahedron shares. This module builds
// that surface in the form TemperatureView3D.load reads, one face per body.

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
 const f=record?.field;
 if(!f?.nodes_m||!f.tetrahedra||!f.regions||!f.temperature_k)return null;
 const names=f.region_names??[],want=new Set(names.map((n,i)=>shown.includes(n)?i:-1).filter(i=>i>=0));
 if(!want.size)return null;
 const x=read(f.nodes_m,Float64Array),tets=read(f.tetrahedra,Uint32Array),regions=read(f.regions,Uint32Array),T=read(f.temperature_k,Float64Array);
 const n=x.length/3;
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
 const index=new Map(),pos=[],temp=[],ix=[],owner=[],faces=[];
 let lo=Infinity,hi=-Infinity;
 for(const r of [...byRegion.keys()].sort((p,q)=>p-q)){
  const list=byRegion.get(r),first=ix.length/3;
  for(const v of list){
   if(!index.has(v)){index.set(v,pos.length/3);pos.push(x[3*v]-origin[0],x[3*v+1]-origin[1],x[3*v+2]-origin[2]);temp.push(T[v]);
    if(v<n){lo=Math.min(lo,T[v]);hi=Math.max(hi,T[v]);}}
   ix.push(index.get(v));
  }
  const id=faces.length;
  for(let t=0;t<list.length/3;t++)owner.push(id);
  faces.push({id,axis:null,minus:[names[r]],plus:[],names:[],first_triangle:first,triangle_count:list.length/3});
 }
 return {origin_m:origin,unit:record.surface?.unit??'mm',faces,regions:[...byRegion.keys()].sort((p,q)=>p-q).map(r=>({name:names[r],void:false})),
  counts:{faces:faces.length,triangles:ix.length/3,vertices:pos.length/3,edges:0},
  positions:toBase64(new Float32Array(pos)),indices:toBase64(new Uint32Array(ix)),triangle_faces:toBase64(new Uint32Array(owner)),
  temperature:toBase64(new Float32Array(temp)),temperature_min:{value:lo,unit:'K'},temperature_max:{value:hi,unit:'K'}};
}
