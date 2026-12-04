// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Extrude features in the 3D builder (slice E1 of the Studio 3D builder; docs/packages/simcase/workspace.md,
// "3D models"): the profile forms and their helpers. Pure helpers (no DOM, no network; Node tests them)
// and, at the end, the form's own controls as HTML with their wiring, which workspace-model3d-view.mjs
// calls. An extrude is a profile (rect, trapezoid or polygon) between zmin and zmax. The profile's
// fields are the 2D ones: a rectangle's x, y, w, h; a trapezoid's cx, y, w, w_top, h (the contract's);
// a polygon's vertex table (3 to 12 rows). Every field is a length of the 3D builder (a number, a
// quantity, a parameter or an expression). The rules here are scale-free guards; the server's check
// decides everything else in the engine's words.

/** The profiles Add feature and the chooser offer, in order. */
export const PROFILE_TYPES=Object.freeze([
 {type:'rect',label:'Rectangle'},
 {type:'trapezoid',label:'Trapezoid'},
 {type:'polygon',label:'Polygon'},
]);
export const MIN_VERTICES=3,MAX_VERTICES=12;
const PROFILE_LABEL={rect:'rectangle',trapezoid:'trapezoid',polygon:'polygon',circle:'circle'};
const RECT=['x','y','w','h'],TRAPEZOID=['cx','y','w','w_top','h'];
const copy=doc=>JSON.parse(JSON.stringify(doc));
const fail=message=>{throw new Error(message);};
const num=v=>Number(Number(v).toPrecision(6));
const isNum=v=>typeof v==='number'&&Number.isFinite(v);
// Session files are opened before the server checks the profile. Keep malformed rows in the
// document for its refusal, and only attach coordinate inputs and vertex operations to pairs.
function polygonRows(p){
 return Array.isArray(p.points)&&p.points.length>0&&p.points.every(row=>Array.isArray(row)&&row.length===2)?p.points:null;
}
const comp3d=doc=>{const comps=doc.geometry.components;return comps[Object.keys(comps).find(n=>comps[n]?.dimension==='3d')];};

/** The reason a polygon's vertices cannot be added or removed here, or '' (its edge names came with a file). */
export const NAMED_EDGES='This polygon names its edges; its vertices cannot be added or removed here.';
/** What the form says for a profile the engine does not take (a circle from a file). */
export const profileNotTaken=type=>`A ${PROFILE_LABEL[type]||type} profile is not taken; the check says why in Messages. Choose a profile to replace it.`;

/**
 * The fields of extrude feature f at base ("features[2]"), in form order: the name, the profile
 * chooser, the profile's own fields, zmin and zmax, the material and the element size.
 */
export function extrudeFields(f,base){
 const p=f.profile||{},at=`${base}.profile`,length=(k,label,extra={})=>({key:`${at}.${k}`,label,kind:'length',...extra});
 const known=PROFILE_TYPES.some(t=>t.type===p.type);
 let own=[];
 if(p.type==='rect')own=RECT.map(k=>length(k,`profile ${k}`,k==='w'||k==='h'?{rule:{size:true}}:{}));
 else if(p.type==='trapezoid')own=TRAPEZOID.map(k=>length(k,`profile ${k}`,k==='w_top'?{optional:true,rule:{size:true}}:k==='w'||k==='h'?{rule:{size:true}}:{}));
 else if(p.type==='polygon')own=[...(polygonRows(p)??[]).flatMap((_,j)=>[length(`points[${j}][0]`,`vertex ${j+1} x`),length(`points[${j}][1]`,`vertex ${j+1} y`)]),
  ...(Array.isArray(p.edges)?[{key:`${at}.edges`,label:'edge names',kind:'fixed',value:p.edges.join(', ')}]:[])];
 else own=Object.keys(p).filter(k=>k!=='type').map(k=>({key:`${at}.${k}`,label:`profile ${k}`,kind:'fixed',value:String(p[k])}));
 return [{key:`${base}.name`,label:'name',kind:'name'},
  {key:`${at}.type`,label:'profile',kind:'choice',value:p.type,options:PROFILE_TYPES,other:known?null:`${PROFILE_LABEL[p.type]||p.type} (not taken)`},
  ...own,
  {key:`${base}.zmin`,label:'zmin',kind:'length'},{key:`${base}.zmax`,label:'zmax',kind:'length'},
  {key:`${base}.material`,label:'material',kind:'material'},{key:`${base}.element_size`,label:'Element size',kind:'length',optional:true}];
}

// ---- rules (scale-free) --------------------------------------------------------------------------

const cross=(o,a,b)=>(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0]);
function segmentsTouch(p,q,r,s){
 const d1=cross(r,s,p),d2=cross(r,s,q),d3=cross(p,q,r),d4=cross(p,q,s);
 if(((d1>0&&d2<0)||(d1<0&&d2>0))&&((d3>0&&d4<0)||(d3<0&&d4>0)))return true;
 const on=(a,b,c)=>Math.min(a[0],b[0])<=c[0]&&c[0]<=Math.max(a[0],b[0])&&Math.min(a[1],b[1])<=c[1]&&c[1]<=Math.max(a[1],b[1]);
 return (d1===0&&on(r,s,p))||(d2===0&&on(r,s,q))||(d3===0&&on(p,q,r))||(d4===0&&on(p,q,s));
}
/**
 * The 2D builder's rule for a polygon whose vertices are all numbers: no two edges that are not
 * neighbours cross or touch, and no edge has zero length. '' when it holds, or when a vertex is a
 * parameter or an expression (the server's check decides then).
 */
export function polygonProblem(points){
 if(!Array.isArray(points)||!points.every(p=>Array.isArray(p)&&p.length===2&&p.every(isNum)))return '';
 const n=points.length;
 for(let i=0;i<n;i++){const a=points[i],b=points[(i+1)%n];if(a[0]===b[0]&&a[1]===b[1])return `Polygon vertices ${i+1} and ${(i+1)%n+1} are the same point.`;}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(j===i+1||(i===0&&j===n-1))continue;
  if(segmentsTouch(points[i],points[(i+1)%n],points[j],points[(j+1)%n]))return `Polygon edges ${i+1} and ${j+1} cross or touch.`;
 }
 return '';
}
/**
 * The problem of a profile field holding the number v (in the component's unit), or null: a size
 * (w, h, w_top) must be greater than 0; a polygon with this vertex must stay simple. candidate: the
 * feature with the value set. An extrude's extent is not held to the domain (the engine clips it).
 */
export function profileProblem(candidate,key,v,unit){
 const m=/\.profile\.(\w+)(?:\[(\d+)\]\[[01]\])?$/.exec(key);if(!m)return null;
 if(['w','h','w_top'].includes(m[1])&&!(v>0))return `${cap(candidate.name)} profile ${m[1]} must be greater than 0 ${unit}.`;
 if(m[1]==='points')return polygonProblem(candidate.profile.points)||null;
 return null;
}
const cap=s=>s.charAt(0).toUpperCase()+s.slice(1);

/** A profile field's words for a person: "pad profile w", "pad vertex 3 x"; null for another key. */
export function profileWords(f,key){
 let m=/\.profile\.points\[(\d+)\]\[([01])\]$/.exec(key);if(m)return `${f.name} vertex ${+m[1]+1} ${m[2]==='0'?'x':'y'}`;
 m=/\.profile\.(\w+)$/.exec(key);return m?`${f.name} profile ${m[1]}`:null;
}

// ---- the tree row --------------------------------------------------------------------------------

/**
 * What an extrude's row says: "rectangle 3 × 2 · z 0–1 mm", "trapezoid 4 / 2 × 3 · z 0–1 mm",
 * "polygon, 5 vertices · z 0–1 mm". Sizes from the document's numbers; the z range also as the check
 * evaluated it (checked.z) when it is written with a parameter or an expression. inUnit: the builder's
 * reader of a length field in the component's unit (null for a parameter or an expression).
 */
export function extrudeSummary(f,unitShown,inUnit,checked=null){
 const p=f.profile||{},v=k=>{const x=inUnit(p[k]);return x===null?null:num(x);};
 let shape=PROFILE_LABEL[p.type]||String(p.type);
 if(p.type==='rect'){const w=v('w'),h=v('h');if(w!==null&&h!==null)shape+=` ${w} × ${h}`;}
 else if(p.type==='trapezoid'){const w=v('w'),h=v('h'),top=p.w_top===undefined?w:v('w_top');if(w!==null&&h!==null&&top!==null)shape+=` ${w} / ${top} × ${h}`;}
 else if(p.type==='polygon'&&Array.isArray(p.points))shape+=`, ${p.points.length} vertices`;
 let z=[inUnit(f.zmin),inUnit(f.zmax)];
 if(z.includes(null))z=Array.isArray(checked?.z)?checked.z:null;
 return z?`${shape} · z ${num(z[0])}–${num(z[1])} ${unitShown}`:shape;
}

// ---- operations (each a new document) --------------------------------------------------------------

/** A new extrude: a rectangle over the middle half of the domain's x and y, between the quarter z levels. */
export function newExtrude(name,[x0,x1],[y0,y1],[z0,z1],material){
 return {name,type:'extrude',profile:{type:'rect',x:x0,y:y0,w:x1-x0,h:y1-y0},zmin:z0,zmax:z1,material};
}
/** The corner box [x0, x1, y0, y1] of a profile written in numbers, else null. */
function box(p){
 if(p.type==='rect'&&RECT.every(k=>isNum(p[k])))return [p.x,p.x+p.w,p.y,p.y+p.h];
 if(p.type==='trapezoid'&&['cx','y','w','h'].every(k=>isNum(p[k]))&&(p.w_top===undefined||isNum(p.w_top))){
  const half=Math.max(p.w,p.w_top??p.w)/2;return [p.cx-half,p.cx+half,p.y,p.y+p.h];}
 if(p.type==='polygon'){
  const points=polygonRows(p);
  if(!points)return null;
  let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
  for(const [x,y] of points){
   if(!isNum(x)||!isNum(y))return null;
   xmin=Math.min(xmin,x);xmax=Math.max(xmax,x);ymin=Math.min(ymin,y);ymax=Math.max(ymax,y);
  }
  return xmin<xmax&&ymin<ymax?[xmin,xmax,ymin,ymax]:null;
 }
 if(p.type==='circle'&&['cx','cy','r'].every(k=>isNum(p[k])))return [p.cx-p.r,p.cx+p.r,p.cy-p.r,p.cy+p.r];
 return null;
}
/**
 * Change extrude i's profile to another type, over the same corner box when the profile is written in
 * numbers (else over the unit square): a rectangle; a trapezoid with a top half as wide; a polygon of
 * the box's four corners. zmin, zmax, the name and the material stay.
 */
export function setProfile(doc,i,type){
 if(!PROFILE_TYPES.some(t=>t.type===type))fail(`Unknown profile ${type}.`);
 const out=copy(doc),f=comp3d(out).features[i];
 if(f?.type!=='extrude')fail('Only an extrude has a profile.');
 if(f.profile?.type===type)return out;
 const [x0,x1,y0,y1]=box(f.profile||{})||[0,1,0,1],w=x1-x0,h=y1-y0;
 f.profile=type==='rect'?{type,x:x0,y:y0,w,h}
  :type==='trapezoid'?{type,cx:x0+w/2,y:y0,w,w_top:w/2,h}
  :{type,points:[[x0,y0],[x1,y0],[x1,y1],[x0,y1]]};
 return out;
}
const polygonOf=(out,i)=>{const f=comp3d(out).features[i];if(f?.type!=='extrude'||f.profile?.type!=='polygon')fail('Only a polygon profile has vertices.');
 if(Array.isArray(f.profile.edges))fail(NAMED_EDGES);
 const points=polygonRows(f.profile);if(!points)fail('The polygon needs a list of coordinate pairs.');return points;};
/** Add a vertex after vertex j of polygon extrude i: the middle of that edge when both ends are numbers, else a copy of vertex j. */
export function addVertex(doc,i,j){
 const out=copy(doc),points=polygonOf(out,i);
 if(points.length>=MAX_VERTICES)fail(`A polygon holds ${MIN_VERTICES} to ${MAX_VERTICES} vertices.`);
 const a=points[j],b=points[(j+1)%points.length];
 points.splice(j+1,0,[a,b].every(q=>q.every(isNum))?[(a[0]+b[0])/2,(a[1]+b[1])/2]:[...a]);return out;
}
/** Remove vertex j of polygon extrude i (at least three stay). */
export function removeVertex(doc,i,j){
 const out=copy(doc),points=polygonOf(out,i);
 if(points.length<=MIN_VERTICES)fail(`A polygon holds ${MIN_VERTICES} to ${MAX_VERTICES} vertices.`);
 points.splice(j,1);return out;
}

// ---- the form's own controls (HTML and wiring; called by workspace-model3d-view.mjs) ---------------

/** The profile chooser of a 'choice' field: a labelled select; a profile that is not taken is listed, selected and disabled. */
export function choiceInput(field,esc){
 const id='m3f-'+field.key.replace(/[^A-Za-z0-9]/g,'-');
 return `<label class="m3-field" for="${id}"><span id="${id}-label">${esc(field.label)}</span><select id="${id}" aria-labelledby="${id}-label"${field.other?` aria-describedby="${id}-note"`:''} data-m3-profile>`+
  (field.other?`<option value="" selected disabled>${esc(field.other)}</option>`:'')+
  field.options.map(o=>`<option value="${o.type}"${o.type===field.value?' selected':''}>${esc(o.label)}</option>`).join('')+
  `</select><small id="${id}-note" class="m3-si">${field.other?esc(profileNotTaken(field.value)):''}</small></label>`;
}
/** The vertex buttons of a polygon extrude (after its fields), or '' for another profile. */
export function vertexActions(f,esc){
 const p=f.profile;if(f.type!=='extrude'||p?.type!=='polygon')return '';
 const points=polygonRows(p);if(!points)return '';
 const n=points.length,named=Array.isArray(p.edges);
 return `<div class="m3-actions">${points.map((_,j)=>`<button type="button" data-m3-unvertex="${j}"${named||n<=MIN_VERTICES?' disabled':''}>Remove vertex ${j+1}</button>`).join('')}`+
  `<button type="button" data-m3-vertex="${n-1}"${named||n>=MAX_VERTICES?' disabled':''}>Add vertex</button></div>`+
  (named?`<p class="muted">${esc(NAMED_EDGES)}</p>`:'');
}
/** Wire the chooser and the vertex buttons of extrude i: apply(fn) commits fn(doc) or says why not. */
export function bindExtrude(host,i,apply){
 host.querySelector('[data-m3-profile]')?.addEventListener('change',e=>apply(doc=>setProfile(doc,i,e.target.value)));
 host.querySelector('[data-m3-vertex]')?.addEventListener('click',e=>apply(doc=>addVertex(doc,i,+e.currentTarget.dataset.m3Vertex)));
 host.querySelectorAll('[data-m3-unvertex]').forEach(b=>b.addEventListener('click',()=>apply(doc=>removeVertex(doc,i,+b.dataset.m3Unvertex))));
}
