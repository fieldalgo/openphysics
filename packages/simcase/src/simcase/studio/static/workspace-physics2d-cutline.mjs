// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: the cut line, one component for every 2D page. A straight line from a to b is walked through the
// record's triangles; each field is read with its own shape functions: P0 (one value per triangle), P1 (linear) or
// P2 (the six-node quadratic: λi(2λi − 1) at the vertices, 4λiλj at the edge midpoints, the order the kind solves in,
// not the four linear sub-triangles the map draws). Samples: where the line enters and leaves each triangle, and for
// a P2 field also P2_INTERIOR evenly spaced points inside it. Where the line is outside the body (a hole, a post,
// outside the mesh) there is a gap: no row, and the chart breaks there; never a zero. Where it crosses from one region
// (material, body) to another, the point gives one row per side, each named by its region; a P0 field's value also
// steps at every triangle edge, where both values are kept at the same s. A masked field has no value in the
// triangles its mask marks (empty in the CSV). Values are the record's float32 numbers evaluated in float64. A record's
// complex field (an acoustic pressure kept as |p|, phase and level) is read as one: the complex pressure is interpolated
// and its |p|, phase and level taken from it, so a phase that passes ±180 degrees in a triangle is not averaged.
import {meshOf,fieldSpec,fieldValues,maskOf,sig} from './workspace-physics2d.mjs';

export const P2_INTERIOR=8;            // points inside a triangle for a P2 field (it is curved there)
export const SAME_POINT=1e-12;         // two samples at the same s, as a share of the line's length
export const SAME_VALUE=1e-12;         // two continuous values the same, as a share of the field's size
export const ORDER_WORDS=Object.freeze({p0:'P0: one value per triangle',p1:'P1: linear in each triangle',p2:'P2: quadratic in each triangle (six nodes)'});
/** A P2 solution the record keeps at its vertices only (vertex_values_of "p2"): read linearly, and said so. */
export const VERTEX_OF_P2='vertex values; the solution is P2';

const fail=m=>{throw new Error(m);};
const bytes=b64=>{const t=atob(b64),out=new Uint8Array(t.length);for(let i=0;i<t.length;i++)out[i]=t.charCodeAt(i);return out;};
const u32=b64=>{const b=bytes(b64);return new Uint32Array(b.buffer,b.byteOffset,b.byteLength/4);};

/** A field's order: 'p0' (at triangles), 'p2' (nodes and edge midpoints) or 'p1'. */
export const orderOf=spec=>spec.where==='triangles'?'p0':spec.interpolation==='p2'?'p2':'p1';

const REGIONS=new WeakMap();
/** Each triangle's region and the regions' names: the record's own (mesh.regions, mesh.region_names), else the
 * connected parts of the mesh (triangles sharing an edge), named "part 1", "part 2", ... (two bodies in contact). */
export function regionsOf(record){
 if(REGIONS.has(record.mesh))return REGIONS.get(record.mesh);
 const m=record.mesh,mesh=meshOf(record);let out;
 if(typeof m.regions==='string'&&Array.isArray(m.region_names)){
  const r=u32(m.regions);if(r.length!==mesh.nt)fail('The record\'s mesh.regions has one region per triangle.');
  out={of:r,names:m.region_names.slice(),own:true};
 }else{
  const {tri,nt,n}=mesh,parent=Int32Array.from({length:nt},(_,i)=>i),find=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i];}return i;};
  const byEdge=new Map();
  for(let t=0;t<nt;t++)for(const [i,j] of [[0,1],[1,2],[2,0]]){const a=tri[3*t+i],b=tri[3*t+j],k=a<b?a*n+b:b*n+a;
   if(byEdge.has(k)){const x=find(byEdge.get(k)),y=find(t);if(x!==y)parent[Math.max(x,y)]=Math.min(x,y);}else byEdge.set(k,t);}
  const label=new Map(),of=new Uint32Array(nt);
  for(let t=0;t<nt;t++){const root=find(t);if(!label.has(root))label.set(root,label.size);of[t]=label.get(root);}
  out={of,names:Array.from({length:label.size},(_,k)=>`part ${k+1}`),own:false};
 }
 REGIONS.set(record.mesh,out);return out;
}

/** The P2 weights at barycentric (l1, l2, l3), in the order a, b, c, ab, bc, ca. */
export const p2Weights=([l1,l2,l3])=>[l1*(2*l1-1),l2*(2*l2-1),l3*(2*l3-1),4*l1*l2,4*l2*l3,4*l3*l1];

/** A field's value (a number, or [x, y] for the vector) in triangle t at barycentric lam, by its order; null where its
 * mask marks the triangle. `comps` is 1 for a scalar field, 2 for the vector. */
export function valueIn(mesh,v,order,t,lam,comps=1){
 const {tri,n,edgeIndex}=mesh,a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 const at=(i,k)=>v[comps*i+k];
 const one=k=>{
  if(order==='p0')return at(t,k);
  if(order==='p1')return lam[0]*at(a,k)+lam[1]*at(b,k)+lam[2]*at(c,k);
  const mid=(i,j)=>n+edgeIndex.get(i<j?i*n+j:j*n+i),dofs=[a,b,c,mid(a,b),mid(b,c),mid(c,a)],w=p2Weights(lam);
  let s=0;for(let q=0;q<6;q++)s+=w[q]*at(dofs[q],k);return s;
 };
 return comps===1?one(0):[one(0),one(1)];
}

/** The parameter interval [u0, u1] of a + u (b − a), 0 ≤ u ≤ 1, inside triangle t (its closed set), or null. */
function clip(mesh,t,a,b){
 const {xy,tri}=mesh,P=[0,1,2].map(k=>[xy[2*tri[3*t+k]],xy[2*tri[3*t+k]+1]]);
 const area=(P[1][0]-P[0][0])*(P[2][1]-P[0][1])-(P[1][1]-P[0][1])*(P[2][0]-P[0][0]),sign=area>0?1:-1;
 let u0=0,u1=1;const d=[b[0]-a[0],b[1]-a[1]],scale=Math.hypot(d[0],d[1])*Math.sqrt(Math.abs(area))*1e-12;
 for(let k=0;k<3;k++){const p=P[k],q=P[(k+1)%3];
  // inside: sign · cross(q − p, x − p) ≥ 0, with x = a + u d: f0 + u f1 ≥ 0
  const f0=sign*((q[0]-p[0])*(a[1]-p[1])-(q[1]-p[1])*(a[0]-p[0])),f1=sign*((q[0]-p[0])*d[1]-(q[1]-p[1])*d[0]);
  if(Math.abs(f1)<=scale){if(f0<-scale)return null;continue;}
  const u=-f0/f1;if(f1>0)u0=Math.max(u0,u);else u1=Math.min(u1,u);
  if(u0>u1)return null;}
 return [u0,u1];
}
const baryAt=(mesh,t,p)=>{const {xy,tri}=mesh,a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 const x1=xy[2*a],y1=xy[2*a+1],x2=xy[2*b],y2=xy[2*b+1],x3=xy[2*c],y3=xy[2*c+1],det=(y2-y3)*(x1-x3)+(x3-x2)*(y1-y3);
 const l1=((y2-y3)*(p[0]-x3)+(x3-x2)*(p[1]-y3))/det,l2=((y3-y1)*(p[0]-x3)+(x1-x3)*(p[1]-y3))/det;
 // on the triangle's edges a sample's coordinates are clamped to it (round-off of the clipping)
 const c3=[Math.max(0,l1),Math.max(0,l2),Math.max(0,1-l1-l2)],s=c3[0]+c3[1]+c3[2];return [c3[0]/s,c3[1]/s,c3[2]/s];};

/** The fields a cut line reads: every scalar field of the record and the vector's two components. A field without values at
 * the shown instant, or without a difference (absent), is not read: what it holds then is of another instant. */
export function cutFields(record){
 const out=record.fields.filter(f=>!f.absent).map(f=>({name:f.name,title:f.title,unit:f.unit??'',order:orderOf(f),comps:1,spec:f,...(f.vertex_values_of==='p2'&&orderOf(f)==='p1'?{vertex_of:'p2'}:{})}));
 if(record.vector){const v=record.vector,order=v.interpolation==='p0'?'p0':v.interpolation==='p2'?'p2':'p1';
  // the vector's own components, in its own order (a flow's P2 velocity), named apart from a scalar field of the
  // same quantity the record may also hold (its vertex values)
  for(const [k,c] of [[0,'x'],[1,'y']])out.push({name:`${v.name}:${c}`,title:`${v.title}_${c} (${order.toUpperCase()})`,unit:v.unit??'',order,comps:2,component:k,vector:true});}
 return out;
}
function valuesOf(record,f){
 if(!f.vector)return fieldValues(record,f.name);
 const v=record.vector;if(v.array)return v.array;
 const b=bytes(v.values);return new Float32Array(b.buffer,b.byteOffset,b.byteLength/4);
}

const COMPLEX=new WeakMap();
/** A record's complex field (record.complex: an acoustic pressure kept as |p|, its phase and its level): its real and
 * imaginary parts at the P2 nodes, rebuilt as |p| exp(i phase) (phase 0 where the record has none: |p| is below its
 * floor there), and the largest |p| (the floor of the phase on the line). */
function complexOf(record){
 const c=record.complex;if(!c||record.fields.some(f=>f.absent&&(f.name===c.magnitude||f.name===c.phase)))return null;
 const m=fieldValues(record,c.magnitude),ph=fieldValues(record,c.phase);
 if(COMPLEX.has(m))return COMPLEX.get(m);
 const re=new Float64Array(m.length),im=new Float64Array(m.length),k=c.phase_unit==='deg'?Math.PI/180:1;let max=0;
 for(let i=0;i<m.length;i++){const a=m[i],f=ph[i]===ph[i]?ph[i]*k:0;re[i]=a*Math.cos(f);im[i]=a*Math.sin(f);if(a>max)max=a;}
 const out={re,im,max,spec:c};COMPLEX.set(m,out);return out;
}
/** A phase difference the short way round: from -180 (not included) to 180 degrees, or the same in radians. */
export const wrapPhase=(d,unit='deg')=>{const turn=unit==='deg'?360:2*Math.PI,w=d-turn*Math.round(d/turn);return w===-turn/2?turn/2:w;};
/** |p|, the phase and the level of b minus those of a at barycentric lam of triangle t, for the difference of two runs on one
 * mesh (record.complex_pair): each run's own, as its own cut line reads them. There is no complex pressure of the
 * differences of |p| and of the phase. Null where one of the two has no value. */
function complexPairAt(mesh,pair,t,lam){
 const [va,vb]=pair.map(cx=>complexAt(mesh,cx,t,lam)),c=pair[0].spec;
 return Object.fromEntries(Object.keys(va).map(k=>[k,va[k]===null||vb[k]===null?null:k===c.phase?wrapPhase(vb[k]-va[k],c.phase_unit):vb[k]-va[k]]));
}
/** |p|, the phase and the level at barycentric lam of triangle t, from the interpolated complex pressure. */
function complexAt(mesh,cx,t,lam){
 const x=valueIn(mesh,cx.re,'p2',t,lam),y=valueIn(mesh,cx.im,'p2',t,lam),a=Math.hypot(x,y),c=cx.spec;
 const phase=a<(c.phase_floor??0)*cx.max?null:Math.atan2(y,x)*(c.phase_unit==='deg'?180/Math.PI:1);
 const level=a>0?20*Math.log10(a/(Math.SQRT2*c.reference_rms)):null;
 return {[c.magnitude]:a,[c.phase]:phase,...(c.level?{[c.level]:level}:{})};
}

/** The cut line from a to b (metres): {a, b, length, rows: [{s, x, y, triangle, region, values: {name: number|null}}],
 * gaps: [[s0, s1]], fields}. Rows run along s; a gap is a stretch of the line outside the body. */
export function cutLine(record,a,b){
 const mesh=meshOf(record),length=Math.hypot(b[0]-a[0],b[1]-a[1]);
 if(!(length>0))fail('A cut line needs two different end points.');
 const regions=regionsOf(record),fields=cutFields(record),values=fields.map(f=>valuesOf(record,f));
 const masks=fields.map(f=>f.spec?.mask?maskOf(record,f.spec.mask):null);
 const anyP2=fields.some(f=>f.order==='p2'),cx=complexOf(record),both=record.complex_pair?.map(complexOf),pair=both?.every(Boolean)?both:null;
 // the triangles the segment passes, through the mesh's buckets over the segment's box
 const {domain:d,grid:{g,cw,ch,cells,cell}}=mesh,seen=new Set(),pieces=[];
 const i0=cell(Math.min(a[0],b[0]),d.xmin,cw),i1=cell(Math.max(a[0],b[0]),d.xmin,cw),j0=cell(Math.min(a[1],b[1]),d.ymin,ch),j1=cell(Math.max(a[1],b[1]),d.ymin,ch);
 for(let i=i0;i<=i1;i++)for(let j=j0;j<=j1;j++)for(const t of cells[j*g+i]){if(seen.has(t))continue;seen.add(t);const u=clip(mesh,t,a,b);if(u)pieces.push({t,u});}
 const at=u=>[a[0]+u*(b[0]-a[0]),a[1]+u*(b[1]-a[1])];
 const masked=(k,t)=>{const m=masks[k];if(!m)return false;if(m.triangles)return !!m.triangles[t];const {tri}=mesh;return !!(m.nodes[tri[3*t]]||m.nodes[tri[3*t+1]]||m.nodes[tri[3*t+2]]);};
 const sample=(t,u)=>{const p=at(u),lam=baryAt(mesh,t,p),row={s:u*length,u,x:p[0],y:p[1],triangle:t,region:regions.names[regions.of[t]],values:{}};
  fields.forEach((f,k)=>{if(masked(k,t)){row.values[f.name]=null;return;}const v=valueIn(mesh,values[k],f.order,t,lam,f.comps);row.values[f.name]=f.vector?v[f.component]:v;});
  if(cx)Object.assign(row.values,complexAt(mesh,cx,t,lam));   // the complex pressure's |p|, phase and level
  if(pair)Object.assign(row.values,complexPairAt(mesh,pair,t,lam));
  return row;};
 let rows=[];
 for(const {t,u:[u0,u1]} of pieces){
  if(u1-u0<=SAME_POINT){continue;}        // a triangle the line only touches at a corner or along nothing: its neighbours give the values
  rows.push({...sample(t,u0),side:1},{...sample(t,u1),side:-1});     // entering and leaving the triangle
  if(anyP2)for(let q=1;q<=P2_INTERIOR;q++)rows.push({...sample(t,u0+(u1-u0)*q/(P2_INTERIOR+1)),side:0});
 }
 // a line that only grazes the mesh (along an edge, through a corner) still reads the triangles it touches
 if(!rows.length)for(const {t,u:[u0]} of pieces)rows.push(sample(t,u0));
 // along the line; at one point the side the line leaves comes before the side it enters
 rows.sort((x,y)=>(Math.abs(x.u-y.u)<=SAME_POINT?0:x.u-y.u)||(x.side??0)-(y.side??0)||x.triangle-y.triangle);
 // at one point: rows of one region whose values are the same are one row; a region change or a P0 step keeps both
 const sizes=fields.map((f,k)=>{let m=0;const v=values[k];for(let i=0;i<v.length;i++){const x=Math.abs(v[i]);if(x>m&&x===x)m=x;}return m;});
 const same=(x,y)=>x.region===y.region&&fields.every((f,k)=>{const p=x.values[f.name],q=y.values[f.name];return p===q||(p!==null&&q!==null&&Math.abs(p-q)<=SAME_VALUE*Math.max(sizes[k],Number.MIN_VALUE));});
 const out=[];
 for(const r of rows){const group=[];for(let k=out.length-1;k>=0&&r.u-out[k].u<=SAME_POINT;k--)group.push(out[k]);if(group.some(o=>same(o,r)))continue;out.push(r);}
 // the gaps: stretches of [0, 1] no triangle covers
 const covered=pieces.map(p=>p.u).sort((x,y)=>x[0]-y[0]),gaps=[];let reach=0;
 for(const [u0,u1] of covered){if(u0>reach+SAME_POINT)gaps.push([reach*length,u0*length]);reach=Math.max(reach,u1);}
 if(reach<1-SAME_POINT)gaps.push([reach*length,length]);
 // the region sides of each crossing between regions
 const interfaces=[];for(let k=1;k<out.length;k++)if(out[k].u-out[k-1].u<=SAME_POINT&&out[k].region!==out[k-1].region)interfaces.push({s:out[k].s,from:out[k-1].region,to:out[k].region});
 return {a,b,length,rows:out.map(({u,side,...r})=>r),gaps,interfaces,fields:fields.map(({spec,values,...f})=>f),regionsOwn:regions.own};
}

/** The CSV of a cut line: a header line naming the record's instant and every field's order, then one row per sample:
 * s, x, y (m; the record's coordinate names), the region, and each field "title (unit)". A value with no value (a
 * mask) is empty; a gap is no row. Numbers are written as ECMAScript writes them (String(number): the shortest text
 * that reads back to the same double). */
export function cutCsv(cut,record,{instant=''}={}){
 const c=record.mesh.coordinates||['x','y'],q=s=>/[",\n]/.test(s)?`"${String(s).replace(/"/g,'""')}"`:String(s);
 const num=v=>v===null||v===undefined?'':String(Number(v));
 const orders=cut.fields.map(f=>`${f.title}: ${f.order.toUpperCase()}${f.vertex_of?` (${VERTEX_OF_P2})`:''}`).join('; ');
 const head=[`# cut line from (${num(cut.a[0])}, ${num(cut.a[1])}) m to (${num(cut.b[0])}, ${num(cut.b[1])}) m${instant?`, ${instant}`:''}; orders: ${orders}; gaps (outside the body, no rows): ${cut.gaps.length?cut.gaps.map(([s0,s1])=>`${num(s0)} to ${num(s1)} m`).join(', '):'none'}`,
  ['s (m)',`${c[0]} (m)`,`${c[1]} (m)`,'region',...cut.fields.map(f=>f.unit&&f.unit!=='1'?`${f.title} (${f.unit})`:f.title)].map(q).join(',')];
 const lines=cut.rows.map(r=>[num(r.s),num(r.x),num(r.y),q(r.region),...cut.fields.map(f=>num(r.values[f.name]))].join(','));
 return [...head,...lines].join('\n')+'\n';
}

/** The chart of one field along the cut line (SVG): a polyline per stretch, broken at gaps and at masked samples;
 * a step at a P0 edge or a region change shows as a vertical joint; interface crossings are marked. */
export function cutSvg(cut,name,{width=420,height=200}={}){
 const f=cut.fields.find(x=>x.name===name)??fail(`No field ${name} on the cut line.`);
 const pts=cut.rows.map(r=>({s:r.s,v:r.values[name]}));
 const vals=pts.map(p=>p.v).filter(v=>v!==null&&v===v);
 let lo=Math.min(...vals),hi=Math.max(...vals);if(!vals.length){lo=0;hi=1;}if(hi===lo){hi=lo+Math.max(1,Math.abs(lo));lo=lo-(hi-lo-Math.abs(lo))/2;}
 const left=64,x=s=>left+(width-left-12)*s/cut.length,y=v=>height-30-(height-45)*(v-lo)/(hi-lo);
 const inGap=(s0,s1)=>cut.gaps.some(([g0,g1])=>g0>=s0-1e-15*cut.length&&g1<=s1+1e-15*cut.length);
 const lines=[];let cur=[];
 for(let k=0;k<pts.length;k++){const p=pts[k];
  if(p.v===null||p.v!==p.v){if(cur.length)lines.push(cur);cur=[];continue;}
  if(cur.length&&inGap(pts[k-1].s,p.s)){lines.push(cur);cur=[];}
  cur.push(`${x(p.s).toFixed(1)},${y(p.v).toFixed(1)}`);}
 if(cur.length)lines.push(cur);
 const unit=f.unit&&f.unit!=='1'?` (${f.unit})`:'';
 return `<svg class="p2d-history p2d-cutline" viewBox="0 0 ${width} ${height}" role="img" aria-label="${f.title}${unit} along the cut line, ${cut.rows.length} samples, ${cut.gaps.length} gap(s)" data-p2d-cut-chart="${name}" data-p2d-cut-pieces="${lines.length}">`+
  lines.map(l=>`<polyline fill="none" stroke="#0969da" stroke-width="1.5" points="${l.join(' ')}"/>`).join('')+
  cut.gaps.map(([s0,s1])=>`<rect data-p2d-cut-gap x="${x(s0).toFixed(1)}" y="15" width="${Math.max(1,x(s1)-x(s0)).toFixed(1)}" height="${height-45}" fill="#d1d5db" opacity="0.5"/>`).join('')+
  cut.interfaces.map(i=>`<line data-p2d-cut-interface x1="${x(i.s).toFixed(1)}" x2="${x(i.s).toFixed(1)}" y1="15" y2="${height-30}" stroke="#8250df" stroke-dasharray="2 2"/>`).join('')+
  `<text x="${left}" y="${height-8}" font-size="10">s = 0</text><text x="${width-12}" y="${height-8}" font-size="10" text-anchor="end">${sig(cut.length,4)} m</text>`+
  `<text x="${left-4}" y="20" font-size="10" text-anchor="end">${sig(hi,3)}</text><text x="${left-4}" y="${height-30}" font-size="10" text-anchor="end">${sig(lo,3)}</text>`+
  `<text x="4" y="${(height-15)/2}" font-size="10">${f.unit&&f.unit!=='1'?f.unit:''}</text>`+
  (f.vertex_of?`<text data-p2d-cut-vertex-of x="${width-12}" y="12" font-size="10" text-anchor="end">${VERTEX_OF_P2}</text>`:'')+`</svg>`;
}
