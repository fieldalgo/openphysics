// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {faceRole} from './workspace-cad-v8.mjs';
import {sketchGrid,sketchPoint,svgNode} from './workspace-sketch-plane.mjs';
import {drawCadRectangle} from './workspace-cad-document.mjs';
import {CAD_PLANES,CAD_UNITS} from './workspace-cad-schema.mjs';

const blankGrid={xmin:-10,xmax:40,ymin:-10,ymax:25};
function fitSketch(lines){
 const points=lines.flat(),xs=points.map(p=>p[0]),ys=points.map(p=>p[1]);
 const left=Math.min(...xs),right=Math.max(...xs),bottom=Math.min(...ys),top=Math.max(...ys);
 const margin=Math.max(right-left,top-bottom)*0.2;
 return {xmin:left-margin,xmax:right+margin,ymin:bottom-margin,ymax:top+margin};
}

export function mountCadPlane(host,doc,reply,{word,apply,drafts,onDraft,discard}){
 const outline=reply.lines_mm,domain=outline?fitSketch(outline):blankGrid;
 const hint=document.createElement('p');hint.className='sketch-help';hint.setAttribute('role','status');host.append(hint);
 const svg=svgNode(host,'svg',{class:'sketch-plane',id:'cad-plane',tabindex:0,'aria-label':word('XY sketch plane','XY 스케치 평면')});
 const {span}=sketchGrid(svg,domain),ink=svgNode(svg,'g',{class:'sketch-ink'});
 if(outline){
  hint.textContent=word('Closed profile','닫힌 윤곽')+' · '+reply.area_mm2.toLocaleString()+' mm² · '+word('Degrees of freedom','자유도')+' '+reply.degrees_of_freedom;
  for(const [a,b] of outline)svgNode(ink,'polyline',{points:a[0]+','+(-a[1])+' '+b[0]+','+(-b[1])});
  return;
 }
 let first=drafts.get('corner');
 const instruction=()=>first?word('Click the opposite corner. Esc cancels.','대각선 반대쪽 꼭짓점을 클릭하세요. Esc로 취소합니다.'):
  word('Rectangle on XY. Click the first corner. Points snap to 1 mm.','XY 직사각형의 첫 꼭짓점을 클릭하세요. 점은 1 mm 간격에 맞춰집니다.');
 function draw(p){
  ink.replaceChildren();
  if(!first)return;
  const [x,y]=first;
  if(p){
   const [u,v]=p;
   svgNode(ink,'polygon',{class:'closed',points:[[x,-y],[u,-y],[u,-v],[x,-v]].map(pt=>pt.join(',')).join(' ')});
   svgNode(ink,'text',{x:(x+u)/2,y:-Math.max(y,v)-span*.02,'text-anchor':'middle','font-size':span*.035},
    Math.abs(u-x)+' × '+Math.abs(v-y)+' mm');
  }
  svgNode(ink,'circle',{cx:x,cy:-y,r:span*.009});
 }
 const snap=e=>sketchPoint(svg,domain,e)?.map(Math.round);
 hint.textContent=instruction();draw();
 const cancel=document.createElement('button');cancel.type='button';cancel.textContent=word('Cancel rectangle','직사각형 취소');
 cancel.hidden=!first;cancel.onclick=discard;host.append(cancel);
 svg.onkeydown=e=>{if(e.key==='Escape'&&first){e.preventDefault();discard();}};
 svg.onpointermove=e=>draw(snap(e));svg.onpointerleave=()=>draw();
 svg.onclick=e=>{
  const p=snap(e);if(!p)return;
  if(!first){
   first=p;onDraft('corner',p,null);hint.textContent=instruction();cancel.hidden=false;svg.focus();draw();return;
  }
  if(first[0]===p[0]||first[1]===p[1]){
   hint.textContent=word('Choose a corner with a different X and Y.','X와 Y가 모두 다른 꼭짓점을 클릭하세요.');return;
  }
  const toUnits=xy=>xy.map(v=>v/CAD_UNITS[doc.unit]);
  apply(drawCadRectangle(doc,toUnits(first),toUnits(p)));
 };
}

// ---- version 5 sketch planes (cad_document_v5.md section 4) ------------------------------------
// A frame is {origin, x_axis, y_axis, normal} in model millimetres. Built-in and explicit planes are
// read from the document; a plane on a face takes its frame from the feature that made the face,
// never from the trimmed face, and y = normal × x as for every plane. So a sketch on an extrusion's
// start cap (or a revolve's end cap) has y mirrored against the base sketch; the sketcher says so.

const add=(a,b)=>a.map((v,i)=>v+b[i]),scale=(a,k)=>a.map(v=>v*k),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const cross=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d];
const unit=a=>{const n=Math.hypot(...a);return n?scale(a,1/n):a;};
const clean=a=>a.map(v=>Math.abs(v)<1e-12?0:v);
/** Rotate v by deg degrees about the unit axis k (Rodrigues). */
function turn(v,k,deg){
 const t=deg*Math.PI/180,c=Math.cos(t),s=Math.sin(t);
 return add(add(scale(v,c),scale(cross(k,v),s)),scale(k,dot(k,v)*(1-c)));
}
const at=(frame,[x,y])=>add(frame.origin,add(scale(frame.x_axis,x),scale(frame.y_axis,y)));

/** A plane frame error with the stable code the worker gives for the same plane. */
export class CadPlaneError extends Error{
 constructor(code,message,params={}){super(message);this.name='CadPlaneError';this.code=code;this.params=params;}
}

/** The solved points of sketch `id` in document units: the reply's points_mm (one object keyed by point
 * ID, contract section 7) where it has them, else the stored positions. */
export function sketchPoints(doc,reply,id){
 const k=CAD_UNITS[doc.unit],sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===id),out=new Map();
 for(const p of sketch?.points??[]){
  const solved=reply?.points_mm?.[p.id];
  out.set(p.id,solved?[solved[0]/k,solved[1]/k]:p.xy);
 }
 return out;
}

/** One sketch's diagnostics from a reply's `sketches`, an object keyed by sketch ID (section 7), or null. */
export function sketchReport(reply,id){
 const s=reply?.sketches?.[id];
 return s?{sketch:id,...s}:null;
}

/** The frame of plane `name` (a built-in plane or a workplane ID) in millimetres. */
export function planeFrame(doc,name,reply=null,seen=new Set()){
 const builtin=CAD_PLANES[name];
 if(builtin)return {origin:[0,0,0],x_axis:[...builtin.x_axis],y_axis:[...builtin.y_axis],normal:[...builtin.normal]};
 const plane=(doc.workplanes??[]).find(w=>w.id===name);
 if(!plane)throw new CadPlaneError('CAD_ID_UNKNOWN',`No plane ${name}.`,{plane:name});
 if(seen.has(name))throw new CadPlaneError('CAD_FEATURE_ORDER',`Plane ${name} depends on itself.`,{plane:name});
 seen.add(name);
 const k=CAD_UNITS[doc.unit];
 if(plane.origin){
  const x=unit(plane.x_axis),n=unit(plane.normal);
  return {origin:scale(plane.origin,k),x_axis:x,y_axis:cross(n,x),normal:n};
 }
 const face=faceFrame(doc,plane.on_face,reply,seen);
 return {...face,origin:clean(add(face.origin,scale(face.normal,(plane.offset??0)*k)))};
}

/** The parts of a version 5 face reference: {body, feature, sketch, role, entity}. */
export function parseFaceReference(ref){
 const [body,feature,sketch,role,entity,...rest]=String(ref??'').split('/');
 return rest.length||!role?null:{body,feature,sketch,role,entity:entity??null};
}

/** The profile centre of a sketch in its own frame (mean of its solved non-construction points). */
function profileCentre(sketch,points){
 const ids=new Set();
 for(const l of sketch.lines??[])if(!l.construction)ids.add(l.start).add(l.end);
 for(const a of sketch.arcs??[])if(!a.construction)ids.add(a.start).add(a.end);
 for(const c of sketch.circles??[])if(!c.construction)ids.add(c.center);
 const xy=[...ids].map(id=>points.get(id)).filter(Boolean);
 return xy.length?[xy.reduce((s,p)=>s+p[0],0)/xy.length,xy.reduce((s,p)=>s+p[1],0)/xy.length]:[0,0];
}

/** The frame of a planar face by the section 4 table; CAD_PLANE_FACE for any other face. */
export function faceFrame(doc,ref,reply=null,seen=new Set()){
 const part=parseFaceReference(ref),k=CAD_UNITS[doc.unit];
 const refuse=()=>{throw new CadPlaneError('CAD_PLANE_FACE',`Face ${ref} cannot host a sketch.`,{face:ref});};
 if(!part)throw new CadPlaneError('CAD_REF_UNRESOLVED',`Face ${ref} does not resolve.`,{face:ref});
 const feature=doc.commands.find(c=>c.id===part.feature),sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===part.sketch);
 if(!feature||!sketch||feature.sketch!==sketch.id)throw new CadPlaneError('CAD_REF_UNRESOLVED',`Face ${ref} does not resolve.`,{face:ref});
 const base=planeFrame(doc,sketch.plane,reply,seen),points=sketchPoints(doc,reply,sketch.id);
 if(feature.op==='extrude'){
  const direction=feature.flip?scale(base.normal,-1):base.normal;
  if(part.role==='end')return frameOf(add(base.origin,scale(direction,feature.depth*k)),base.x_axis,direction,base.y_axis);
  if(part.role==='start')return frameOf(base.origin,base.x_axis,scale(direction,-1),base.y_axis);
  if(part.role==='side'){
   const split=doc.commands.find(c=>c.op==='split_side'&&c.children?.includes(part.entity));
   const line=(sketch.lines??[]).find(l=>l.id===(split?.line??part.entity));
   if(!line)refuse();
   const a=points.get(line.start),b=points.get(line.end);
   const along=[b[0]-a[0],b[1]-a[1]],out2=[along[1],-along[0]],mid=[(a[0]+b[0])/2,(a[1]+b[1])/2];
   const centre=profileCentre(sketch,points);
   // outward: away from the profile; a cut's faces bound the removed material, so they face into it
   let sign=dot(out2,[mid[0]-centre[0],mid[1]-centre[1]])>=0?1:-1;
   if(feature.operation==='cut')sign=-sign;
   const x=unit(add(scale(base.x_axis,along[0]),scale(base.y_axis,along[1])));
   const n=unit(add(scale(base.x_axis,out2[0]*sign),scale(base.y_axis,out2[1]*sign)));
   return frameOf(at(base,scale(a,k)),x,n);
  }
  refuse();
 }
 if(feature.op==='revolve'){
  if(!(feature.angle<360)||!['start','end'].includes(part.role))refuse();
  const axis=revolveAxis(sketch,points,feature.axis);
  if(!axis)refuse();
  const a=unit(add(scale(base.x_axis,axis.direction[0]),scale(base.y_axis,axis.direction[1]))),turnAxis=feature.flip?scale(a,-1):a;
  const point=at(base,scale(axis.point,k)),centre=at(base,scale(profileCentre(sketch,points),k));
  const radial=add(centre,scale(point,-1)),d=add(radial,scale(a,-dot(radial,a)));
  const sweep=unit(cross(turnAxis,d));        // the direction the profile starts to move in
  if(part.role==='start')return frameOf(base.origin,base.x_axis,scale(sweep,-1),base.y_axis);
  const origin=add(point,turn(add(base.origin,scale(point,-1)),turnAxis,feature.angle));
  return frameOf(origin,turn(base.x_axis,turnAxis,feature.angle),turn(sweep,turnAxis,feature.angle),turn(base.y_axis,turnAxis,feature.angle));
 }
 if(feature.op==='hole'&&part.role==='floor'&&feature.depth!=='through'){
  const centre=points.get(part.entity);
  if(!centre)refuse();
  return frameOf(add(at(base,scale(centre,k)),scale(base.normal,-feature.depth*k)),base.x_axis,base.normal,base.y_axis);
 }
 refuse();
}
/** carried: the base sketch's y moved with the face (null for side faces), to tell a mirrored frame. */
function frameOf(origin,x,normal,carried=null){
 const n=unit(normal),xa=unit(x);
 return {origin:clean(origin),x_axis:clean(xa),y_axis:clean(cross(n,xa)),normal:clean(n),carried_y:carried&&clean(unit(carried))};
}
/** A revolve axis in its sketch frame: {point, direction} (document units), or null. */
function revolveAxis(sketch,points,axis){
 if(axis==='x')return {point:[0,0],direction:[1,0]};
 if(axis==='y')return {point:[0,0],direction:[0,1]};
 const line=(sketch.lines??[]).find(l=>l.id===axis);
 if(!line)return null;
 const a=points.get(line.start),b=points.get(line.end);
 return {point:a,direction:unit([b[0]-a[0],b[1]-a[1]])};
}

/** A model direction as a signed axis name (+X, −Y …) when it is one, else rounded components. */
export function directionName(v){
 const names=['X','Y','Z'],i=v.findIndex(c=>Math.abs(Math.abs(c)-1)<1e-9);
 if(i>=0&&v.every((c,j)=>j===i||Math.abs(c)<1e-9))return (v[i]>0?'+':'−')+names[i];
 return '('+v.map(c=>Number(c.toFixed(3))).join(', ')+')';
}

/**
 * What the sketcher shows about a plane's axes: the model directions of sketch x and y and, for a
 * plane on a face, whether its y runs opposite to the y of the sketch the face was made from
 * (an extrusion start cap, a revolve end cap past 90 degrees). {x, y, normal, mirroredFrom|null}.
 */
export function planeAxes(doc,name,reply=null){
 const f=planeFrame(doc,name,reply),plane=(doc.workplanes??[]).find(w=>w.id===name);
 let mirroredFrom=null;
 if(plane?.on_face&&f.carried_y&&dot(f.y_axis,f.carried_y)<-1+1e-9)mirroredFrom=parseFaceReference(plane.on_face).sketch;
 return {x:directionName(f.x_axis),y:directionName(f.y_axis),normal:directionName(f.normal),mirroredFrom,frame:f};
}

/**
 * Whether face entry {reference, surface} of a reply can host a sketch, checked as the worker will
 * (section 4): null when it can, else {code, params} for cadRefusal.
 */
export function faceHostRefusal(doc,entry,reply=null){
 if(!entry?.reference)return {code:'CAD_REF_UNRESOLVED',params:{}};
 if(entry.surface&&entry.surface!=='plane')return {code:'CAD_PLANE_FACE',params:{face:entry.reference}};
 // version 8 (cad_document_v8.md section 3): a pattern copy's face, an inner wall or a drafted face hosts no workplane
 if(doc?.version>=8&&faceRole(doc,entry.reference))return {code:'CAD_PLANE_FACE',params:{face:entry.reference}};
 try{faceFrame(doc,entry.reference,reply);return null;}
 catch(e){return {code:e.code??'CAD_PLANE_FACE',params:e.params??{face:entry.reference}};}
}
