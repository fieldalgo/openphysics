// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The touching faces of a structural run's pairs in contact (cad_document_v17.md section 11.8, surface.contact_faces):
// the reader's check of the key and the map that draws them. The model's outer surface leaves out a face that touches
// another body (it is inside the assembly), so the contact pressure is drawn on these faces of their own: the first
// body's side of each pair, opaque and coloured from 0 to the record's largest contact pressure, over the rest of the
// model drawn as a see-through grey shell.
//
// surface.contact_faces is an object keyed by contact tag ("~a|b"), in the order of values.contacts; each entry holds
// positions (f4, m, about the surface's origin_m, undeformed), indices (u4 triangles), pressure (f4 Pa per vertex) and
// displacement (f4 m, 3 per vertex); the key follows contact_pressure and contact_pressure_max. A pair with no pressing
// vertex is kept, its pressures 0.

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const ENTRY_KEYS=['positions','indices','pressure','displacement'];

function bytesOf(s){
 if(typeof s!=='string'||s.length%4||!/^[A-Za-z0-9+/]*={0,2}$/.test(s))return -1;
 return s.length/4*3-(s.endsWith('==')?2:s.endsWith('=')?1:0);
}
function decode(text,Type){
 const bin=atob(text),bytes=new Uint8Array(bin.length);
 for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);
 return new Type(bytes.buffer);
}

/**
 * Whether surface.contact_faces follows section 11.8 for the record's pairs in contact `tags` (the keys of
 * values.contacts, in their order) and its largest contact pressure `max` (Pa): the same tags in the same order, each
 * entry exactly its four arrays, whole triangles on its own vertices, finite positions and displacements, and
 * pressures from 0 to `max` (to a rounding of f4).
 */
export function contactFacesOk(faces,tags,max){
 if(!isObject(faces)||JSON.stringify(Object.keys(faces))!==JSON.stringify(tags))return false;
 for(const tag of tags){
  const e=faces[tag];
  if(!isObject(e)||Object.keys(e).length!==ENTRY_KEYS.length||!ENTRY_KEYS.every(k=>Object.hasOwn(e,k)))return false;
  const pb=bytesOf(e.positions),ib=bytesOf(e.indices);
  if(pb<0||pb%12||ib<0||ib%12||bytesOf(e.pressure)!==pb/3||bytesOf(e.displacement)!==pb)return false;
  const n=pb/12;
  if(!decode(e.positions,Float32Array).every(Number.isFinite)||!decode(e.displacement,Float32Array).every(Number.isFinite))return false;
  if(!decode(e.indices,Uint32Array).every(i=>i<n))return false;
  const top=max*(1+1e-6)+1e-9;
  if(!decode(e.pressure,Float32Array).every(p=>Number.isFinite(p)&&p>=0&&p<=top))return false;
 }
 return true;
}

/**
 * The touching faces of a record, one entry per pair in the order of values.contacts: {tag, first, second, positions,
 * indices, pressure, displacement} (typed arrays), or null when the record keeps none.
 */
export function contactFacesOf(record){
 const faces=record?.surface?.contact_faces,contacts=record?.values?.contacts;
 if(!isObject(faces)||!isObject(contacts))return null;
 return Object.keys(faces).map(tag=>{
  const e=faces[tag],pair=tag.replace(/^~/,'').split('|'),first=contacts[tag]?.slave??pair[0],second=pair.find(b=>b!==first)??pair[1];
  return {tag,first,second,positions:decode(e.positions,Float32Array),indices:decode(e.indices,Uint32Array),
   pressure:decode(e.pressure,Float32Array),displacement:decode(e.displacement,Float32Array)};
 });
}

/**
 * The touching faces the map draws: those of the pair `pair` (a tag) or of every pair (null), leaving out a pair whose
 * first body is in `hidden`, moved by scale × displacement like the surface they sit on. {positions (deformed, about the
 * surface's origin_m), indices, pressure, lo: 0, hi: the record's largest contact pressure, centre and half (the box of
 * the faces drawn, about origin_m, to frame them), tags (the pairs drawn)}, or null when there is nothing to draw.
 */
export function contactOverlay(record,{scale=0,pair=null,hidden=new Set()}={}){
 const all=contactFacesOf(record);if(!all)return null;
 const drawn=all.filter(f=>(pair===null||f.tag===pair)&&!hidden.has(f.first));
 let n=0,t=0;for(const f of drawn){n+=f.pressure.length;t+=f.indices.length;}
 if(!drawn.length||!t)return null;
 const positions=new Float32Array(3*n),indices=new Uint32Array(t),pressure=new Float32Array(n);
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 let v=0,k=0;
 for(const f of drawn){
  for(let i=0;i<f.positions.length;i++){const x=f.positions[i]+scale*f.displacement[i],a=i%3;positions[3*v+i]=x;if(x<lo[a])lo[a]=x;if(x>hi[a])hi[a]=x;}
  for(let i=0;i<f.indices.length;i++)indices[k+i]=f.indices[i]+v;
  pressure.set(f.pressure,v);v+=f.pressure.length;k+=f.indices.length;
 }
 const top=record.surface?.contact_pressure_max?.value;
 return {positions,indices,pressure,lo:0,hi:top>0?top:1,centre:lo.map((x,a)=>(x+hi[a])/2),half:lo.map((x,a)=>(hi[a]-x)/2),tags:drawn.map(f=>f.tag)};
}

/** The choices of pair the map offers: every pair, then each pair by its two bodies (named by `name`, an instance name for an
 * assembly's body), {value, en, ko}; [] for a record with no touching faces or only one pair. */
export function contactPairChoices(record,name=b=>b){
 const all=contactFacesOf(record);if(!all||all.length<2)return [];
 return [{value:'',en:'All pairs',ko:'모든 쌍'},...all.map(f=>{const t=`${name(f.first)} · ${name(f.second)}`;return {value:f.tag,en:t,ko:t};})];
}

/** What the contact pressure map draws, under it, {en, ko}. */
export const CONTACT_FACES_NOTE=Object.freeze({
 en:'Colours: the contact pressure on the touching faces, drawn on the first body of each pair; the rest of the model is drawn see-through in grey. A face that parts from the other body is 0.',
 ko:'색: 맞닿은 면의 접촉 압력. 각 쌍의 첫 바디 쪽에 그리고, 모델의 나머지는 회색으로 비쳐 보이게 그립니다. 다른 바디에서 떨어진 면은 0입니다.'});
