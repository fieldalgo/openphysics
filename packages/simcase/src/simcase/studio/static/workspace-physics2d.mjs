// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: the page's shell, which knows no physics. It reads studio-physics2d-run-v1 records (written by
// physics2d_runs.py) and draws them: a field map, arrows and streamlines of the record's vector field, a probe,
// the per-boundary table, the balance and the convergence history. Each problem type is an adapter
// (registerAdapter; workspace-physics2d-flow.mjs is the first): its title, its types, its setters, its tree rows
// and its examples. Every function here works on any adapter's record; the arrow and streamline functions refuse a
// record without a vector field in named words. A record's optional parts (warnings, tables, a field's fixed range,
// ramp and labels; states, a curve and parts of the mesh) are described in physics2d_runs.py.
import {isWarnings} from './workspace-warnings.mjs';

export const RECORD='studio-physics2d-run-v1';
export const ARROW_SPACING_PX=28;          // the arrow grid's spacing in screen pixels, the same at every zoom
export const STEP_OF_EDGE=0.25;            // a streamline step: a quarter of the median edge length
export const MAX_STREAMLINE_STEPS=3000;
export const BARYCENTRIC_TOLERANCE=1e-12;
export const FLAT_OF_SCALE=1e-12;          // a field whose range is at most this share of its scale is round-off

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'2D physics',card_status:'Problem types on a 2D mesh',
  card_description:'Open a 2D example or document, edit its values, run it, and read its fields and boundaries.',
  page_scope:'Problem types: {types}. Shapes are edited in the document; the page edits values.',
  problem_types:'Problem types',open_example:'Open example',open_file:'Open document',save_session:'Save session',
  open_session:'Open session',run:'Run',running:'Running…',cancel:'Cancel',cancelled:'Run cancelled; no result was kept.',
  field:'Colour by',arrows:'Arrows',streamlines:'Streamlines',clear_streamlines:'Clear streamlines',
  click_mode:'A click',click_probe:'reads a value',click_seed:'places a streamline seed',
  probe:'Click the field to read a value',outside:'Outside the mesh.',boundaries:'Boundaries',balance:'Balance',
  balance_line:'sum of the outward flow rates {sum} {unit}; {ratio} of the largest inflow ({inflow} {unit})',
  balance_none:'sum {sum} {unit}; no inflow',history:'Convergence',values:'Values',stale:'Run {n} does not match the model',
  current:'Run {n} matches the model',refused:'Refused',estimate:'Estimate before the run: about {triangles} triangles, about {seconds} s',
  estimate_triangles:'Estimate before the run: about {triangles} triangles',mesh_lines:'Mesh',component:'component',
  view_help_scalar:'Arrow keys pan, + and − zoom, Enter reads the value at the centre.',history_step:'step {first} to {last}',
  flat_field:'{field} is zero to round-off (|values| ≤ {size} {unit}, below 1e-12 of the flow\'s scale): drawn in one colour.',
  zoom_in:'Zoom in',zoom_out:'Zoom out',zoom_reset:'Fit',view_help:'Arrow keys pan, + and − zoom, Enter places a streamline seed at the centre.',
  no_vector:'This record has no vector field; arrows and streamlines need one ({fields} are scalar fields).',
  scalar_field:'{field} is a scalar field; arrows and streamlines draw the record\'s vector field.',
  saved:'Saved {file}',opened:'Opened {file}',no_run:'No run yet.',run_done:'Run {n} complete ({seconds} s).',
  run_warned:'Run {n} ended with {warnings} warning(s), listed above its result ({seconds} s).',
  still_running:'Still running after 15 minutes. Cancel ends it.',
  run_left:'The run of the document open before was cancelled.',no_answer:'The Studio server does not answer; the run\'s state is not known.',
  older_session:'This 2D physics session holds a {kind} record, which this Studio does not run; it runs {kinds}.',
  seed_stopped:'Streamline from ({x}, {y}): {steps} steps, stopped {why}.',
  flat_part:'{field} is zero to round-off (|values| ≤ {size} {unit}, below 1e-12 of the largest vector of this field): drawn in one colour.',
  no_value:'{field} has no value here.',group:'State',
  curve_help:'Click the curve or use the arrow keys to read a point.',curve_point:'Point {k} of {n}: {values}; {state}',
  curve_stable:'stable',curve_unstable:'not stable',
  why_wall:'at a boundary',why_steps:'after the step limit',why_length:'after the length limit',why_stagnation:'where the velocity vanishes'}),
 ko:Object.freeze({app:'2D 물리',card_status:'2D 메시 위의 문제 종류',
  card_description:'2D 예제나 문서를 열고 값을 고쳐 실행한 뒤, 장과 경계의 값을 읽습니다.',
  page_scope:'문제 종류: {types}. 모양은 문서에서 고치고, 이 페이지는 값을 고칩니다.',
  problem_types:'문제 종류',open_example:'예제 열기',open_file:'문서 열기',save_session:'세션 저장',
  open_session:'세션 열기',run:'실행',running:'실행 중…',cancel:'취소',cancelled:'실행을 취소했습니다. 결과는 남지 않습니다.',
  field:'색칠 기준',arrows:'화살표',streamlines:'유선',clear_streamlines:'유선 지우기',
  click_mode:'클릭하면',click_probe:'값을 읽음',click_seed:'유선 시작점을 놓음',
  probe:'장을 눌러 값을 읽으세요',outside:'메시 밖입니다.',boundaries:'경계',balance:'수지',
  balance_line:'바깥 방향 유량의 합 {sum} {unit}; 가장 큰 유입({inflow} {unit})의 {ratio}',
  balance_none:'합 {sum} {unit}; 유입 없음',history:'수렴',values:'값',stale:'실행 {n}은 모델과 맞지 않습니다',
  current:'실행 {n}은 모델과 맞습니다',refused:'거부됨',estimate:'실행 전 추정: 삼각형 약 {triangles}개, 약 {seconds}초',
  estimate_triangles:'실행 전 추정: 삼각형 약 {triangles}개',mesh_lines:'메시',component:'성분',
  view_help_scalar:'화살표 키로 이동, + 와 − 로 확대·축소, Enter로 가운데의 값을 읽습니다.',history_step:'{first}단계부터 {last}단계까지',
  flat_field:'{field}는 반올림 오차 수준에서 0입니다(|값| ≤ {size} {unit}, 유동 척도의 1e-12 미만): 한 색으로 그립니다.',
  zoom_in:'확대',zoom_out:'축소',zoom_reset:'맞춤',view_help:'화살표 키로 이동, + 와 − 로 확대·축소, Enter로 가운데에 유선 시작점을 놓습니다.',
  no_vector:'이 기록에는 벡터장이 없습니다. 화살표와 유선에는 벡터장이 필요합니다({fields}는 스칼라장).',
  scalar_field:'{field}는 스칼라장입니다. 화살표와 유선은 기록의 벡터장을 그립니다.',
  saved:'{file} 저장함',opened:'{file} 열었음',no_run:'아직 실행하지 않았습니다.',run_done:'실행 {n} 끝({seconds}초).',
  run_warned:'실행 {n}이 경고 {warnings}개와 함께 끝났습니다. 경고는 결과 위에 있습니다({seconds}초).',
  still_running:'15분이 지났고 아직 실행 중입니다. 취소를 누르면 끝냅니다.',
  run_left:'앞서 열었던 문서의 실행을 취소했습니다.',no_answer:'Studio 서버가 답하지 않아 실행의 상태를 알 수 없습니다.',
  older_session:'이 2D 물리 세션에는 {kind} 기록이 있는데, 이 Studio는 그 종류를 실행하지 않습니다. 실행하는 종류: {kinds}.',
  seed_stopped:'({x}, {y})에서 시작한 유선: {steps}단계, {why} 멈춤.',
  flat_part:'{field}는 반올림 오차 수준에서 0입니다(|값| ≤ {size} {unit}, 이 장의 가장 긴 벡터의 1e-12 미만): 한 색으로 그립니다.',
  no_value:'{field}: 여기에는 값이 없습니다.',group:'상태',
  curve_help:'곡선을 누르거나 화살표 키로 한 점의 값을 읽습니다.',curve_point:'{n}개 중 {k}번째 점: {values}; {state}',
  curve_stable:'안정',curve_unstable:'안정하지 않음',
  why_wall:'경계에서',why_steps:'단계 한도에서',why_length:'길이 한도에서',why_stagnation:'속도가 없는 곳에서'}),
});
export const W=STRINGS.en;
export const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
export const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);

// -- adapters: {id, title, types, words: {en, ko}, examplesUrl, treeRows(doc, refusal), settings…}
const ADAPTERS=new Map();
export function registerAdapter(adapter){
 for(const key of ['id','title','types'])if(adapter?.[key]===undefined)fail(`A 2D physics adapter gives its ${key}.`);
 ADAPTERS.set(adapter.id,adapter);return adapter;
}
export const adapters=()=>[...ADAPTERS.values()];
export const typesOf=()=>adapters().flatMap(a=>a.types);
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A 2D physics document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e))fail('The physics entry is an object with a type.');
 return {name,e};
}
export function adapterFor(doc){
 const {e}=entryOf(doc),a=adapters().find(x=>x.types.includes(e.type));
 if(!a)fail(`The 2D physics page runs ${typesOf().join(', ')}; this entry's type is ${JSON.stringify(e.type)}.`);
 return a;
}
export const adapterById=id=>ADAPTERS.get(id)??fail(`No 2D physics adapter ${JSON.stringify(id)}; the page has ${[...ADAPTERS.keys()].join(', ')}.`);

// -- documents: one canonical text, so a record names the document it was run on
export function canonicalJson(value){
 if(Array.isArray(value))return `[${value.map(canonicalJson).join(',')}]`;
 if(isObject(value))return `{${Object.keys(value).sort().map(k=>`${JSON.stringify(k)}:${canonicalJson(value[k])}`).join(',')}}`;
 return JSON.stringify(value);
}
/** Whether a record was run on this document (F7): the shown results are labelled out of date otherwise. */
export const matches=(record,doc)=>!!record&&!!doc&&canonicalJson(record.document)===canonicalJson(doc);
export const staleLabel=(record,doc,n)=>matches(record,doc)?words('current',{n}):words('stale',{n});

// -- records
function bytesOf(b64){
 if(typeof b64!=='string')fail('A record array is a base64 string.');
 const s=atob(b64),out=new Uint8Array(s.length);for(let i=0;i<s.length;i++)out[i]=s.charCodeAt(i);return out;
}
// each typed array gets its own buffer, sliced by byteOffset: a view never reads past its bytes
export const f64=b64=>{const b=bytesOf(b64);if(b.length%8)fail('A float64 array has a whole number of values.');return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const f32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('A float32 array has a whole number of values.');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const u32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('An index array has a whole number of values.');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const isRecord=r=>isObject(r)&&r.result===RECORD&&typeof r.adapter==='string'&&isObject(r.mesh)&&Array.isArray(r.fields);
export function checkRecord(r,what='The record'){
 if(!isRecord(r))fail(`${what} is not a ${RECORD} record.`);
 const m=r.mesh,n=m.node_count;
 if(!Number.isInteger(n)||f64(m.nodes).length!==2*n)fail(`${what}'s mesh nodes do not match its node count.`);
 const t=u32(m.triangles);if(t.length!==3*m.triangle_count)fail(`${what}'s triangles do not match their count.`);
 for(const f of r.fields){const v=f32(f.values),want=f.where==='triangles'?m.triangle_count:n;
  if(v.length!==want)fail(`${what}'s field ${f.name} has ${v.length} values, not ${want}.`);}
 if(r.vector){const v=f32(r.vector.values),want=2*(n+(r.vector.interpolation==='p2'?m.edge_count:0));
  if(v.length!==want)fail(`${what}'s vector field has ${v.length} values, not ${want}.`);}
 if('warnings' in r&&!isWarnings(r.warnings))fail(`${what} has warnings that are not a list of them.`);
 for(const t of r.tables??[])if(!Array.isArray(t.columns)||!t.rows.every(x=>x.values.length===t.columns.length&&x.values.every(Number.isFinite)))fail(`${what}'s table ${t.title} is not numbers under its columns.`);
 for(const [name,b64] of Object.entries(m.parts??{}))if(u32(b64).some(i=>i>=m.triangle_count))fail(`${what}'s mesh part ${name} names a triangle the mesh does not have.`);
 for(const f of r.fields){
  if(f.part!==undefined&&!(f.part in (m.parts??{})))fail(`${what}'s field ${f.name} is on ${f.part}, which is not a part of its mesh.`);
  if(f.group!==undefined&&!r.groups?.[f.group]?.available)fail(`${what}'s field ${f.name} belongs to no state of the record.`);}
 if(r.curve){const c=r.curve,n=c.x?.values?.length;
  if(!(n>0)||![c.x,c.y,...(c.columns??[])].every(v=>Array.isArray(v?.values)&&v.values.length===n&&v.values.every(Number.isFinite))||c.solid?.length!==n||!Array.isArray(c.marks))
   fail(`${what}'s curve is not as many numbers in every column.`);}
 ADAPTERS.get(r.adapter)?.checkRecord?.(r,what);
 return r;
}

const MESHES=new WeakMap();
/** The record's mesh, decoded once: coordinates, triangles, edges, boundary edges, a point locator. */
export function meshOf(record){
 if(MESHES.has(record))return MESHES.get(record);
 const m=record.mesh,xy=f64(m.nodes),tri=u32(m.triangles),n=m.node_count,nt=m.triangle_count;
 const edges=m.edges?u32(m.edges):new Uint32Array(0),edgeIndex=new Map();
 for(let i=0;i<edges.length/2;i++){const a=edges[2*i],b=edges[2*i+1];edgeIndex.set(a<b?a*n+b:b*n+a,i);}
 const boundary={};for(const [name,b64] of Object.entries(m.boundary||{}))boundary[name]=u32(b64);
 let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
 for(let i=0;i<n;i++){const x=xy[2*i],y=xy[2*i+1];if(x<xmin)xmin=x;if(x>xmax)xmax=x;if(y<ymin)ymin=y;if(y>ymax)ymax=y;}
 const lengths=[];
 for(let t=0;t<nt;t++)for(const [i,j] of [[0,1],[1,2],[2,0]]){const a=tri[3*t+i],b=tri[3*t+j];if(a<b)lengths.push(Math.hypot(xy[2*a]-xy[2*b],xy[2*a+1]-xy[2*b+1]));}
 lengths.sort((a,b)=>a-b);
 const median=lengths.length?lengths[Math.floor(lengths.length/2)]:0;
 // a uniform grid of triangle buckets over the bounding box
 const g=Math.max(1,Math.ceil(Math.sqrt(nt/2))),cw=(xmax-xmin)/g||1,ch=(ymax-ymin)/g||1,cells=Array.from({length:g*g},()=>[]);
 const cell=(v,lo,w)=>Math.min(g-1,Math.max(0,Math.floor((v-lo)/w)));
 for(let t=0;t<nt;t++){
  let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
  for(let k=0;k<3;k++){const p=tri[3*t+k];x0=Math.min(x0,xy[2*p]);x1=Math.max(x1,xy[2*p]);y0=Math.min(y0,xy[2*p+1]);y1=Math.max(y1,xy[2*p+1]);}
  for(let i=cell(x0,xmin,cw);i<=cell(x1,xmin,cw);i++)for(let j=cell(y0,ymin,ch);j<=cell(y1,ymin,ch);j++)cells[j*g+i].push(t);
 }
 const segments=[];for(const pairs of Object.values(boundary))for(let i=0;i<pairs.length;i+=2)segments.push([pairs[i],pairs[i+1]]);
 const parts=Object.fromEntries(Object.entries(m.parts??{}).map(([name,b64])=>{const on=new Uint8Array(nt);for(const t of u32(b64))on[t]=1;return [name,on];}));
 const out={xy,tri,n,nt,edges,edgeIndex,boundary,segments,parts,domain:{xmin,xmax,ymin,ymax},median,grid:{g,cw,ch,cells,cell}};
 MESHES.set(record,out);return out;
}
/** Barycentric coordinates of p in triangle t. */
export function barycentric(mesh,t,p){
 const {xy,tri}=mesh,a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 const x1=xy[2*a],y1=xy[2*a+1],x2=xy[2*b],y2=xy[2*b+1],x3=xy[2*c],y3=xy[2*c+1];
 const det=(y2-y3)*(x1-x3)+(x3-x2)*(y1-y3);
 const l1=((y2-y3)*(p[0]-x3)+(x3-x2)*(p[1]-y3))/det,l2=((y3-y1)*(p[0]-x3)+(x1-x3)*(p[1]-y3))/det;
 return [l1,l2,1-l1-l2];
}
/** The triangle holding p ({t, lam}) or null: outside the mesh, a hole or a post. */
export function locate(mesh,p,tolerance=BARYCENTRIC_TOLERANCE){
 const {domain:d,grid:{g,cw,ch,cells,cell}}=mesh;
 if(!(p[0]>=d.xmin-tolerance&&p[0]<=d.xmax+tolerance&&p[1]>=d.ymin-tolerance&&p[1]<=d.ymax+tolerance))return null;
 for(const t of cells[cell(p[1],d.ymin,ch)*g+cell(p[0],d.xmin,cw)]){
  const lam=barycentric(mesh,t,p);if(lam[0]>=-tolerance&&lam[1]>=-tolerance&&lam[2]>=-tolerance)return {t,lam};
 }
 return null;
}

// -- fields
export function fieldSpec(record,name){
 const f=record.fields.find(x=>x.name===name);
 if(!f)fail(`field: one of ${record.fields.map(x=>x.name).join(', ')}`);
 return f;
}
const VALUES=new WeakMap();
export function fieldValues(record,name){
 const f=fieldSpec(record,name);if(!VALUES.has(f))VALUES.set(f,f32(f.values));return VALUES.get(f);
}
/** The drawing model of a field: its values, range, unit and title. A field whose range is at most FLAT_OF_SCALE of
 * the scale the record gives it (exactly zero in theory: Couette's u_y and pressure) is flat: drawn in one colour,
 * its colour bar reading zero, with a note giving the round-off's size. */
export function fieldModel(record,name){
 const f=fieldSpec(record,name),values=fieldValues(record,name);
 let min=Infinity,max=-Infinity;for(const v of values){if(v<min)min=v;if(v>max)max=v;}   // a node without a value holds NaN
 if(f.range)[min,max]=f.range;else if(f.labels)[min,max]=[0,f.labels.length-1];
 const flat=Number.isFinite(f.scale)&&f.scale>=0&&max-min<=FLAT_OF_SCALE*f.scale;   // all zero: flat as well
 const size=Math.max(Math.abs(min),Math.abs(max));
 return {name,title:f.title,unit:f.unit,where:f.where,values,min,max,note:f.note??'',flat,ramp:f.ramp??null,labels:f.labels??null,part:f.part??null,
  flatNote:flat?words(f.part?'flat_part':'flat_field',{field:f.title,size:sig(size,2),unit:f.unit}):''};
}
/** A field's value at p: linear in a triangle for a nodal field, the triangle's value otherwise; null outside. */
export function fieldAt(record,name,p,hit=null){
 const mesh=meshOf(record),h=hit??locate(mesh,p);if(!h)return null;
 const f=fieldSpec(record,name),v=fieldValues(record,name);
 if(f.part&&!mesh.parts[f.part][h.t])return null;
 if(f.where==='triangles')return v[h.t];
 const {tri}=mesh;return h.lam[0]*v[tri[3*h.t]]+h.lam[1]*v[tri[3*h.t+1]]+h.lam[2]*v[tri[3*h.t+2]];
}
export function requireVector(record){
 if(!record.vector)fail(words('no_vector',{fields:record.fields.map(f=>f.name).join(', ')}));
 return record.vector;
}
const VECTORS=new WeakMap();
const vectorValues=record=>{const v=requireVector(record);if(!VECTORS.has(v))VECTORS.set(v,f32(v.values));return VECTORS.get(v);};
/** The vector field at p (P2: vertex and edge-midpoint values; else linear), or null outside. */
export function vectorAt(record,p,hit=null){
 const spec=requireVector(record),mesh=meshOf(record),h=hit??locate(mesh,p);if(!h)return null;
 const v=vectorValues(record),{tri,n,edgeIndex}=mesh,[l1,l2,l3]=h.lam,t=h.t;
 const a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 let ux,uy;
 if(spec.interpolation==='p2'){
  const mid=(i,j)=>n+edgeIndex.get(i<j?i*n+j:j*n+i);
  const dofs=[a,b,c,mid(a,b),mid(b,c),mid(c,a)],w=[l1*(2*l1-1),l2*(2*l2-1),l3*(2*l3-1),4*l1*l2,4*l2*l3,4*l3*l1];
  ux=0;uy=0;for(let k=0;k<6;k++){ux+=w[k]*v[2*dofs[k]];uy+=w[k]*v[2*dofs[k]+1];}
 }else{ux=l1*v[2*a]+l2*v[2*b]+l3*v[2*c];uy=l1*v[2*a+1]+l2*v[2*b+1]+l3*v[2*c+1];}
 return [ux,uy];
}

// -- the view: world to screen and back, the aspect kept, zoom about a centre
export function makeTransform(domain,width,height,{zoom=1,center=null,margin=12}={}){
 const w=Math.max(domain.xmax-domain.xmin,1e-300),h=Math.max(domain.ymax-domain.ymin,1e-300);
 const scale=Math.min((width-2*margin)/w,(height-2*margin)/h)*zoom;
 const c=center??[(domain.xmin+domain.xmax)/2,(domain.ymin+domain.ymax)/2];
 return {scale,center:c,width,height,zoom,
  toScreen:p=>[width/2+(p[0]-c[0])*scale,height/2-(p[1]-c[1])*scale],
  toWorld:s=>[c[0]+(s[0]-width/2)/scale,c[1]-(s[1]-height/2)/scale]};
}

// -- segment tests for walls and posts
function crosses(p,q,a,b){
 const d=(u,v,w)=>(v[0]-u[0])*(w[1]-u[1])-(v[1]-u[1])*(w[0]-u[0]);
 const d1=d(a,b,p),d2=d(a,b,q),d3=d(p,q,a),d4=d(p,q,b);
 return ((d1>0&&d2<0)||(d1<0&&d2>0))&&((d3>0&&d4<0)||(d3<0&&d4>0));
}
/** Whether the segment p→q crosses a boundary edge of the record's mesh. */
export function crossesBoundary(mesh,p,q){
 const {xy,segments}=mesh,x0=Math.min(p[0],q[0]),x1=Math.max(p[0],q[0]),y0=Math.min(p[1],q[1]),y1=Math.max(p[1],q[1]);
 for(const [i,j] of segments){
  const a=[xy[2*i],xy[2*i+1]],b=[xy[2*j],xy[2*j+1]];
  if(Math.max(a[0],b[0])<x0||Math.min(a[0],b[0])>x1||Math.max(a[1],b[1])<y0||Math.min(a[1],b[1])>y1)continue;
  if(crosses(p,q,a,b))return true;
 }
 return false;
}

/** Arrows on a screen grid (spacing in pixels, the same at every zoom): bases in the fluid, the longest equal
 * to the spacing and the others in proportion to |u(base)|; an arrow whose tip leaves the mesh or that crosses a
 * boundary edge is dropped, and the lengths are rescaled to the arrows kept (S2, S3). */
export function arrowsOf(record,transform,spacing=ARROW_SPACING_PX){
 requireVector(record);
 const mesh=meshOf(record),bases=[];
 for(let sy=spacing/2;sy<transform.height;sy+=spacing)for(let sx=spacing/2;sx<transform.width;sx+=spacing){
  const p=transform.toWorld([sx,sy]),hit=locate(mesh,p);if(!hit)continue;
  const u=vectorAt(record,p,hit),speed=Math.hypot(u[0],u[1]);if(!(speed>0))continue;
  bases.push({screen:[sx,sy],world:p,u,speed});
 }
 let kept=bases,arrows=[];
 for(let round=0;round<16;round++){
  const max=kept.reduce((m,b)=>Math.max(m,b.speed),0);if(!(max>0))return [];
  const next=[];arrows=[];
  for(const b of kept){
   const length=spacing*b.speed/max,dx=b.u[0]/b.speed*length,dy=-b.u[1]/b.speed*length;
   const tipScreen=[b.screen[0]+dx,b.screen[1]+dy],tip=transform.toWorld(tipScreen);
   if(!locate(mesh,tip)||crossesBoundary(mesh,b.world,tip))continue;
   next.push(b);arrows.push({base:b.screen,tip:tipScreen,length,speed:b.speed,world:b.world,tipWorld:tip});
  }
  if(next.length===kept.length)return arrows;
  kept=next;
 }
 return arrows;
}

/** A streamline from a seed: RK4 on the vector field with a step of STEP_OF_EDGE × the median edge length (the
 * time step h/|u| at each step's start), stopping where a stage point leaves the mesh or a step crosses a
 * boundary edge (a wall or a post), after maxSteps steps or maxLength, or where the velocity vanishes. */
export function streamline(record,seed,{maxSteps=MAX_STREAMLINE_STEPS,maxLength=Infinity,step=null,closeAfter=null}={}){
 requireVector(record);
 const mesh=meshOf(record),h=step??STEP_OF_EDGE*mesh.median;
 const at=p=>vectorAt(record,p);
 const start=at(seed);if(!start)return {points:[seed],stopped:'wall',steps:0,length:0};
 let peak=Math.hypot(start[0],start[1]);
 const points=[[seed[0],seed[1]]];let p=[seed[0],seed[1]],length=0,stopped='steps';
 for(let k=0;k<maxSteps;k++){
  const k1=at(p);if(!k1){stopped='wall';break;}
  const s=Math.hypot(k1[0],k1[1]);peak=Math.max(peak,s);
  if(!(s>1e-12*peak)){stopped='stagnation';break;}
  const dt=h/s;
  const p2=[p[0]+dt/2*k1[0],p[1]+dt/2*k1[1]],k2=at(p2);if(!k2){stopped='wall';break;}
  const p3=[p[0]+dt/2*k2[0],p[1]+dt/2*k2[1]],k3=at(p3);if(!k3){stopped='wall';break;}
  const p4=[p[0]+dt*k3[0],p[1]+dt*k3[1]],k4=at(p4);if(!k4){stopped='wall';break;}
  const q=[p[0]+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]),p[1]+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])];
  if(!locate(mesh,q)||crossesBoundary(mesh,p,q)){stopped='wall';break;}
  length+=Math.hypot(q[0]-p[0],q[1]-p[1]);points.push(q);p=q;
  if(length>=maxLength){stopped='length';break;}
  if(closeAfter!==null&&k>8&&Math.hypot(q[0]-seed[0],q[1]-seed[1])<closeAfter*h){stopped='closed';break;}
 }
 return {points,stopped,steps:points.length-1,length,step:h};
}

/** The probe at p: the shown field and, when the record has one, the vector. */
export function probeAt(record,field,p){
 const mesh=meshOf(record),hit=locate(mesh,p);if(!hit)return null;
 const f=fieldSpec(record,field),out={field:f.title,unit:f.unit,value:fieldAt(record,field,p,hit),at:p};
 if(f.labels)out.label=f.labels[out.value];
 if(record.vector)out.vector=vectorAt(record,p,hit);
 return out;
}
export function probeText(record,field,p){
 const r=probeAt(record,field,p);if(!r)return W.outside;
 if(r.value===null)return words('no_value',{field:r.field});
 const v=r.vector?`; ${record.vector.title} = (${sig(r.vector[0])}, ${sig(r.vector[1])}) ${record.vector.unit}`:'';
 const c=record.mesh.coordinates||['x','y'];
 return `${r.field} = ${r.label??`${sig(r.value)}${r.unit?` ${r.unit}`:''}`}${v} at ${c[0]} = ${sig(p[0],4)} m, ${c[1]} = ${sig(p[1],4)} m`;
}

// -- the tables
export const shown=(v,n=6)=>v===null||v===undefined?'—':typeof v==='number'?String(sig(v,n)):String(v);
/** The boundary table: the adapter's columns and one row per boundary name, the numbers to 6 digits (F2). */
export function boundaryTable(record){
 const b=record.boundary;if(!b)return null;
 return {head:['Boundary',...b.columns.map(c=>`${c.title} (${c.unit.replace('^2','²').replace('^3','³')})`)],
  rows:b.rows.map(r=>[r.name,...b.columns.map(c=>shown(r[c.key]))]),depth:b.depth,note:b.note??''};
}
export function balanceText(record){
 const b=record.balance;if(!b)return '';
 const unit=b.unit.replace('^2','²').replace('^3','³');
 return b.ratio===null||b.ratio===undefined?words('balance_none',{sum:shown(b.sum),unit})
  :words('balance_line',{sum:shown(b.sum),unit,ratio:shown(b.ratio,3),inflow:shown(b.largest_inflow)});
}
// flow's own warnings are value rows too: shown once, above the field, when the record lists its warnings
export const valueRows=record=>(record.values||[]).filter(([label])=>!(label==='Warning'&&record.warnings)).map(([label,value,unit])=>[label,unit?`${shown(value)} ${unit}`:shown(value)]);
/** The convergence history: [[step, value]...], logarithmic when the adapter says so. */
export function historyOf(record){
 const h=record.history;if(!h)return null;
 return {title:h.title,log:!!h.log,points:h.values.map((v,i)=>[i+(h.start??1),v])};
}
/** A table entry to 6 digits, with an exponent where it would be a row of zeros. */
const entryText=v=>v!==0&&(Math.abs(v)>=1e6||Math.abs(v)<1e-3)?v.toExponential(5):shown(v);
/** The record's tables: the head (its first cell names the rows) and the rows, the numbers to 6 digits. */
export const tablesOf=record=>(record.tables??[]).map(t=>({title:`${t.title} (${t.unit})`,head:[W.component,...t.columns],
 rows:t.rows.map(r=>[r.name,...r.values.map(entryText)]),note:t.note??''}));

// -- states and the curve
/** The fields of a state, and those that belong to none. */
export const fieldsOf=(record,group)=>record.fields.filter(f=>f.group===undefined||f.group===group);
/** The field shown after another state is chosen: the same quantity there, else the state's first field. */
export function fieldInGroup(record,name,group){
 const f=fieldSpec(record,name);if(f.group===undefined)return name;
 const there=record.fields.filter(x=>x.group===group);
 return (there.find(x=>x.quantity===f.quantity)??there[0]??f).name;
}
export const CURVE=Object.freeze({width:560,height:320,left:58,right:14,top:12,bottom:34});
const niceStep=span=>{const p=10**Math.floor(Math.log10(span/4)),m=span/4/p;return (m<=1?1:m<=2?2:m<=5?5:10)*p;};
const ticksTo=top=>{const h=niceStep(top),out=[];for(let i=0;i*h<=top*(1+1e-9);i++)out.push(sig(i*h,12));return out;};
/** The curve on the drawing: the points, the segments between them (a line is solid from a solid point to the next one), the
 * marks and the ticks. A mark without an x sits on the voltage axis; one above the drawing is left out and counted. */
export function curveModel(record,box=CURVE){
 const c=record.curve;if(!c)return null;
 const xs=c.x.values,ys=c.y.values,xTop=Math.max(...xs)||1,yTop=(Math.max(...ys)||1)*1.05;
 const at=(x,y)=>[box.left+(box.width-box.left-box.right)*x/xTop,box.height-box.bottom-(box.height-box.top-box.bottom)*y/yTop];
 const points=xs.map((x,i)=>at(x,ys[i])),between=(v,a,b)=>v>Math.min(a,b)&&v<Math.max(a,b),segments=[];
 for(let i=0;i+1<xs.length;i++){                     // a requested state is a point of the curve too: the line goes through it
  const on=c.marks.filter(m=>m.kind==='requested'&&m.x!==null&&between(m.x,xs[i],xs[i+1])&&between(m.y,ys[i],ys[i+1])).sort((a,b)=>(a.x-b.x)*(xs[i+1]-xs[i]));
  const stops=[points[i],...on.map(m=>at(m.x,m.y)),points[i+1]];
  for(let k=0;k+1<stops.length;k++)segments.push({from:stops[k],to:stops[k+1],solid:c.solid[i],after:i});
 }
 const marks=c.marks.filter(m=>m.y<=yTop).map(m=>({...m,onCurve:m.x!==null,at:at(m.x??0,m.y)}));
 return {box,at,points,segments,marks,above:c.marks.length-marks.length,xTicks:ticksTo(xTop).map(v=>[v,at(v,0)]),yTicks:ticksTo(yTop).map(v=>[v,at(0,v)])};
}
/** The curve's point nearest to a place on the drawing. */
export function nearestPoint(model,[x,y]){
 let best=0,least=Infinity;model.points.forEach((p,i)=>{const d=Math.hypot(p[0]-x,p[1]-y);if(d<least){least=d;best=i;}});return best;
}
/** The curve as SVG, its text only numbers and units; `chosen` is the point being read. The words are the page's. */
export function curveSvg(record,chosen=null,box=CURVE){
 const m=curveModel(record,box);if(!m)return '';
 const f=v=>v.toFixed(2),line=(list,extra)=>list.length?`<path fill="none" stroke="#2f5f9e" stroke-width="2"${extra} d="${list.map(s=>`M${f(s.from[0])} ${f(s.from[1])}L${f(s.to[0])} ${f(s.to[1])}`).join('')}"/>`:'';
 const mark=k=>{const [x,y]=k.at,[a,b]=[f(x),f(y)];
  if(k.kind==='limit')return `<path data-mark="limit" fill="#a33a1d" d="M${a} ${f(y-7)}L${f(x+7)} ${b}L${a} ${f(y+7)}L${f(x-7)} ${b}Z"/>`;
  if(k.kind==='maximum')return `<circle data-mark="maximum" cx="${a}" cy="${b}" r="10" fill="none" stroke="#1f2937" stroke-width="1.5"/>`;
  return `<rect data-mark="${k.onCurve?'requested':'requested-off'}" x="${f(x-4)}" y="${f(y-4)}" width="8" height="8" stroke="#1f2937" fill="${k.onCurve?'#f5cc33':'#fff'}"/>`;};
 const x0=box.left,y0=box.height-box.bottom;
 return `<svg class="p2d-curve" viewBox="0 0 ${box.width} ${box.height}" aria-hidden="true">`+
  `<path fill="none" stroke="#8794a8" d="M${x0} ${box.top}L${x0} ${y0}L${box.width-box.right} ${y0}"/>`+
  m.xTicks.map(([v,[x]])=>`<path stroke="#8794a8" d="M${f(x)} ${y0}L${f(x)} ${y0+4}"/><text x="${f(x)}" y="${y0+16}" font-size="11" text-anchor="middle">${v}</text>`).join('')+
  m.yTicks.map(([v,[,y]])=>`<path stroke="#8794a8" d="M${x0-4} ${f(y)}L${x0} ${f(y)}"/><text x="${x0-7}" y="${f(y+4)}" font-size="11" text-anchor="end">${v}</text>`).join('')+
  line(m.segments.filter(s=>s.solid),' data-line="solid"')+line(m.segments.filter(s=>!s.solid),' data-line="dashed" stroke-dasharray="6 5"')+
  m.points.map(([x,y])=>`<circle cx="${f(x)}" cy="${f(y)}" r="2.5" fill="#2f5f9e"/>`).join('')+m.marks.map(mark).join('')+
  (chosen===null?'':`<circle data-chosen cx="${f(m.points[chosen][0])}" cy="${f(m.points[chosen][1])}" r="6" fill="none" stroke="#7a2e1f" stroke-width="2"/>`)+`</svg>`;
}
/** What the curve's point k reads. */
export function curveText(record,k){
 const c=record.curve,values=[c.y,c.x,...(c.columns??[])].map(v=>`${v.title} ${shown(v.values[k])}${v.unit?` ${v.unit}`:''}`).join(', ');
 return words('curve_point',{k:k+1,n:c.x.values.length,values,state:c.solid[k]?W.curve_stable:W.curve_unstable});
}

// -- colour: five stops, as the other 2D pages
const STOPS=[[0x30,0x54,0xbf],[0x21,0xa8,0xd6],[0x4d,0xba,0x5c],[0xf5,0xcc,0x33],[0xd6,0x3d,0x2e]];
export function colourOf(v,min,max,ramp=null){
 const s=max>min?Math.min(1,Math.max(0,(v-min)/(max-min))):0.5;
 if(ramp==='density')return Array(3).fill(Math.round(255*(1-s)));      // empty is white, solid is black
 const x=s*(STOPS.length-1),i=Math.min(STOPS.length-2,Math.floor(x)),f=x-i;
 return STOPS[i].map((c,k)=>Math.round(c+(STOPS[i+1][k]-c)*f));
}
/** Paint a field into an RGBA image ({width, height, data}): each pixel centre inside a triangle takes the field
 * interpolated there (S4); pixels outside the mesh, or outside the part the field is on, stay as they are. Returns the number of pixels painted; with
 * sample (a Float64Array of width × height), also the value painted at each pixel. */
export function paintField(image,record,name,transform,{min=null,max=null,sample=null}={}){
 const mesh=meshOf(record),model=fieldModel(record,name),{xy,tri,nt}=mesh;
 const lo=model.flat?-1:min??model.min,hi=model.flat?1:max??model.max;   // flat: every value is the middle colour
 const nodal=model.where!=='triangles',v=model.values,on=model.part?mesh.parts[model.part]:null;let painted=0;
 for(let t=0;t<nt;t++){
  if(on&&!on[t])continue;
  const s=[0,1,2].map(k=>transform.toScreen([xy[2*tri[3*t+k]],xy[2*tri[3*t+k]+1]]));
  const x0=Math.max(0,Math.floor(Math.min(s[0][0],s[1][0],s[2][0]))),x1=Math.min(image.width-1,Math.ceil(Math.max(s[0][0],s[1][0],s[2][0])));
  const y0=Math.max(0,Math.floor(Math.min(s[0][1],s[1][1],s[2][1]))),y1=Math.min(image.height-1,Math.ceil(Math.max(s[0][1],s[1][1],s[2][1])));
  const det=(s[1][1]-s[2][1])*(s[0][0]-s[2][0])+(s[2][0]-s[1][0])*(s[0][1]-s[2][1]);if(!det)continue;
  for(let py=y0;py<=y1;py++)for(let px=x0;px<=x1;px++){
   const cx=px+0.5,cy=py+0.5;
   const l1=((s[1][1]-s[2][1])*(cx-s[2][0])+(s[2][0]-s[1][0])*(cy-s[2][1]))/det,l2=((s[2][1]-s[0][1])*(cx-s[2][0])+(s[0][0]-s[2][0])*(cy-s[2][1]))/det,l3=1-l1-l2;
   if(l1<0||l2<0||l3<0)continue;
   const value=nodal?l1*v[tri[3*t]]+l2*v[tri[3*t+1]]+l3*v[tri[3*t+2]]:v[t];
   if(sample)sample[py*image.width+px]=value;
   const [r,g,b]=colourOf(model.flat?0:value,lo,hi,model.ramp),o=4*(py*image.width+px);
   image.data[o]=r;image.data[o+1]=g;image.data[o+2]=b;image.data[o+3]=255;painted++;
  }
 }
 return painted;
}
