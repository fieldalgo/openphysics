// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {cadDimensions,editCad} from './workspace-cad-document.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';
import {faceFrame} from './workspace-cad-plane.mjs';
import {cadLabel} from './workspace-cad-history.mjs';
import {copyDragText} from './workspace-cad-v8.mjs';
import {sweepDragText} from './workspace-cad-sweeps.mjs';

/** Restrict side dragging to a rectangle with one fixed corner and two driving lengths.
 * Measure the plane and outward direction on the solved body, including reversed sketches. */
function sideControl(doc,reply,face,word){
 const sketch=doc.commands.find(c=>c.op==='sketch'),rules=sketch.constraints,lines=sketch.lines;
 const anchors=rules.filter(r=>['origin','fixed'].includes(r.kind));
 const lengths=rules.filter(r=>r.kind==='length');
 const directions=new Map(rules.filter(r=>['horizontal','vertical'].includes(r.kind)).map(r=>[r.line,r.kind]));
 const unsupported=()=>new Error(word('This face has no independently driven rectangular dimension.',
  '이 면에는 독립적으로 변경할 수 있는 직사각형 치수가 없습니다.'));
 if(lines.length!==4||anchors.length!==1||lengths.length!==2||directions.size!==4||rules.length!==7)throw unsupported();
 const id=face.reference.split('/').at(-1),parent=doc.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
 const line=lines.find(l=>l.id===(parent?.line??id));
 if(!line)throw unsupported();
 if([line.start,line.end].includes(anchors[0].point))throw new Error(word('The sketch anchor fixes this side. Drag the opposite side.',
  '스케치 기준점에 고정된 면입니다. 반대쪽 옆면을 끌어 주세요.'));
 const direction=directions.get(line.id),axis=direction==='vertical'?0:1;
 const driving=lengths.filter(r=>directions.get(r.line)!==direction);
 if(driving.length!==1)throw unsupported();
 const {min,max}=reply.bodies[0].measure.bbox,plane=face.centroid_mm[axis],span=max[axis]-min[axis];
 const sign=plane>(min[axis]+max[axis])/2?1:-1;
 if(Math.abs(plane-(sign>0?max[axis]:min[axis]))>1e-8*Math.max(1,span))throw unsupported();
 return {axis,sign,plane,id:driving[0].id,label:axis===0?word('Width','너비'):word('Height','높이')};
}

/** The faces of a protocol 4 reply in display order: body by body (contract v5 section 7). */
const facesOf=reply=>reply.bodies.flatMap(b=>b.face_table);

export function cadPull({document:doc,reply,word},picked){
 const face=facesOf(reply)[picked.id],role=face?.reference?.split('/')[3];
 if(role==='start')throw new Error(word('The sketch plane fixes the start face. Drag the end face.',
  '시작면은 스케치 평면에 고정되어 있습니다. 끝면을 끌어 주세요.'));
 if(role!=='end'&&role!=='side')throw new Error(word('Select a named extrusion face.','이름이 있는 돌출 면을 선택하세요.'));
 const cap=role==='end',side=cap?null:sideControl(doc,reply,face,word);
 const axis=cap?2:side.axis,sign=cap?1:side.sign,normal=[0,0,0];normal[axis]=sign;
 const label=cap?word('Extrusion depth','돌출 깊이'):side.label;
 const mmPerUnit=CAD_UNITS[doc.unit];
 // The extrusion's depth and outline come from the document and the solved sketch points.
 const feature=doc.commands.find(c=>c.op==='extrude'&&c.id===face.reference.split('/')[1]);
 const depth=feature.depth*mmPerUnit,sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===feature.sketch);
 const outline=sketch.lines.filter(l=>!l.construction).map(l=>reply.points_mm[l.start]);
 const initial=cap?depth:cadDimensions(doc).get(side.id)*mmPerUnit;
 return {normal,label,update(delta){
  const step=Math.round(delta*10)/10,value=Number((initial+step).toPrecision(14));
  if(value<1e-5||value>1e6)throw new Error(word('The requested dimension is outside the CAD range.','요청 치수가 CAD 허용 범위를 벗어났습니다.'));
  const points=outline.map(p=>{
   const q=p.slice();
   if(!cap&&Math.abs(q[axis]-side.plane)<1e-9*Math.max(initial,1))q[axis]+=sign*step;
   return q;
  });
  return {label:label+' · '+value+' mm',preview:{profile:{points},zmin:0,zmax:cap?value:depth},
   value:step===0?null:editCad(doc,cap?[]:[[side.id,value/mmPerUnit]],cap?value/mmPerUnit:undefined)};
 }};
}

// ---- version 5 (cad_document_v5.md section 9, "Dragging faces") -----------------------------------
// A drag edits exactly one stored dimension and is recorded on release: an extrusion's end cap edits
// its depth; a side of a sketch line edits the one length that sets that line's offset (the
// version 4 rectangle drag); every other face is refused with the dimension to edit instead.

/** Every face entry of a protocol 4 reply: bodies[].face_table is the only face table (section 7). */
export const replyFaces=reply=>(reply?.bodies??[]).flatMap(b=>b.face_table??[]);

/** A drag refusal: params name the face and the dimensions to edit instead ([{owner, id}]). */
export class CadDragRefusal extends Error{
 constructor(params,message){super(message);this.name='CadDragRefusal';this.code='CAD_DRAG';this.params=params;}
}

const sizeRules=(sketch,curve)=>sketch.constraints.filter(r=>['radius','diameter'].includes(r.kind)&&r.curve===curve);
/** The radius or diameter dimensions that size a curve, through `equal` chains. */
function sizeOf(sketch,curve){
 const seen=new Set([curve]),queue=[curve],found=[];
 while(queue.length){
  const c=queue.shift();found.push(...sizeRules(sketch,c));
  for(const r of sketch.constraints)if(r.kind==='equal'&&r.curves.includes(c))for(const o of r.curves)if(!seen.has(o)){seen.add(o);queue.push(o);}
 }
 return found;
}
const dims=(sketch,rules)=>rules.map(r=>({owner:sketch.id,id:r.id}));

/** The rectangle side rule: the one length dimension that sets line `id`'s offset, or null. */
function rectangleLength(sketch,lineId){
 const rules=sketch.constraints,lines=sketch.lines??[];
 if(lines.length!==4||(sketch.arcs?.length)||(sketch.circles?.length))return null;
 const dir=new Map(rules.filter(r=>r.kind==='horizontal'||r.kind==='vertical').map(r=>[r.line,r.kind]));
 if(dir.size!==4)return null;
 const anchored=new Set(rules.filter(r=>['origin','fixed'].includes(r.kind)).map(r=>r.point));
 const coords=rules.filter(r=>r.kind==='coordinate');
 for(const p of new Set(coords.map(r=>r.point)))if(coords.filter(r=>r.point===p).length===2)anchored.add(p);
 if(anchored.size!==1)return {anchor:true};
 const line=lines.find(l=>l.id===lineId);
 if([line.start,line.end].some(p=>anchored.has(p)))return {anchor:true};
 const across=rules.filter(r=>r.kind==='length'&&dir.get(r.line)&&dir.get(r.line)!==dir.get(lineId));
 return across.length===1?{rule:across[0]}:null;
}

/**
 * What dragging face `ref` of doc edits: {kind:'depth', feature} or {kind:'length', sketch, rule},
 * or throws CadDragRefusal with the dimension to edit.
 */
export function faceDragTarget(doc,ref){
 const [,featureId,sketchId,role,entity]=String(ref??'').split('/');
 const feature=doc.commands.find(c=>c.id===featureId&&c.op!=='sketch'),sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===sketchId);
 const refuse=(instead,why)=>{throw new CadDragRefusal({face:ref,instead,why},`Face ${ref} is not draggable.`);};
 if(!feature||!sketch)refuse([],'unnamed');
 if(feature.op==='extrude'&&role==='end')return {kind:'depth',feature};
 if(feature.op==='extrude'&&role==='start')refuse([{owner:feature.id,id:'depth'}],'start');
 if(role==='side'){
  const split=doc.commands.find(c=>c.op==='split_side'&&c.children?.includes(entity));
  const lineId=split?.line??entity,line=(sketch.lines??[]).find(l=>l.id===lineId);
  if(line&&feature.op==='extrude'){
   const found=rectangleLength(sketch,lineId);
   if(found?.rule)return {kind:'length',sketch,rule:found.rule,line};
   if(found?.anchor)refuse(dims(sketch,sketch.constraints.filter(r=>r.kind==='length')),'anchor');
  }
  if(line)refuse(dims(sketch,sketch.constraints.filter(r=>['length','distance','coordinate'].includes(r.kind)&&[r.line,r.from,r.to,r.point].some(x=>x===line.id||x===line.start||x===line.end))),'side');
  refuse(dims(sketch,sizeOf(sketch,entity)),'curved');
 }
 if(feature.op==='revolve')refuse(role==='end'?[{owner:feature.id,id:'angle'}]:[{owner:sketch.id,id:'plane'}],'revolve');
 if(feature.op==='hole')refuse(role==='wall'?[{owner:feature.id,id:'diameter'}]:[{owner:feature.id,id:'depth'}],'hole');
 refuse([],'other');
}

/** The refusal of a drag in both languages, from its params. */
export function dragRefusalText({face,instead,why}){
 const names=instead.map(d=>`${d.owner} ${d.id}`).join(', ');
 if(why==='start')return {en:`The start cap lies on the sketch plane and is not draggable. Drag the end cap or edit ${names}; to move the start, move the sketch to another plane.`,
  ko:`시작면은 스케치 평면에 놓여 있어 끌 수 없습니다. 끝면을 끌거나 ${names}을(를) 편집하세요. 시작면을 옮기려면 스케치를 다른 평면으로 옮기세요.`};
 if(why==='anchor')return {en:`The sketch anchor fixes this side. Drag the opposite side, or edit ${names}.`,
  ko:`스케치 기준점에 고정된 면입니다. 반대쪽 옆면을 끌거나 ${names}을(를) 편집하세요.`};
 if(!instead.length)return {en:`Face ${face} is not draggable.`,ko:`면 ${face}은(는) 끌 수 없습니다.`};
 return {en:`Face ${face} is not draggable. Edit ${names} instead.`,ko:`면 ${face}은(는) 끌 수 없습니다. 대신 ${names}을(를) 편집하세요.`};
}

/** Start a version 5 face drag: {normal, label, update(delta mm)} as bindProjectedPull expects. */
// ---- version 7: drags that make an offset_faces (cad_document_v7.md section 7) ----------------------
/** The command that made the feature part of a reference, or null. */
const featureOf=(doc,ref)=>{const id=typeof ref==='string'?ref.split('/')[1]:null;return id?doc.commands.find(c=>c.id===id)??null:null;};
/**
 * Whether a drag on this face makes an offset_faces (section 7): a face of an imported body, a round or
 * bevel, or a face an offset_faces moved; with Alt held, any referenced face. A face a delete_faces
 * names is gone, and a neighbour it extended keeps its own source, so its feature decides. Version 5
 * drags are unchanged otherwise, and a face whose version 5 drag is not defined keeps naming its
 * dimension.
 */
export function offsetDrag(doc,ref,alt=false){
 if(!(doc?.version>=7)||typeof ref!=='string'||ref.startsWith('?')||ref.startsWith('~'))return false;
 if(alt)return true;
 const made=featureOf(doc,ref)?.op;
 if(made==='import'||made==='fillet'||made==='chamfer')return true;
 return doc.commands.some(c=>c.op==='offset_faces'&&c.faces.includes(ref));
}
/** The area-weighted mean normal of a display face's triangles (the display's outward winding), or
 * null when they cancel (a closed curved face). */
export function displayNormal(viewer,face){
 const p=viewer.positions,ix=viewer.indices,at=i=>[p[3*i],p[3*i+1],p[3*i+2]],sum=[0,0,0];
 for(let t=face.first_triangle;t<face.first_triangle+face.triangle_count;t++){
  const [a,b,c]=[0,1,2].map(k=>at(ix[3*t+k])),u=[b[0]-a[0],b[1]-a[1],b[2]-a[2]],v=[c[0]-a[0],c[1]-a[1],c[2]-a[2]];
  sum[0]+=u[1]*v[2]-u[2]*v[1];sum[1]+=u[2]*v[0]-u[0]*v[2];sum[2]+=u[0]*v[1]-u[1]*v[0];
 }
 const n=Math.hypot(...sum);return n>0?sum.map(x=>x/n):null;
}
/** The distance an offset drag starts from: that of the last command when it is an offset_faces of
 * this face alone (the drag then edits it), else 0. In mm. */
export function offsetStart(doc,ref){
 const last=doc.commands.at(-1);
 return last?.op==='offset_faces'&&last.faces.length===1&&last.faces[0]===ref?last.distance*CAD_UNITS[doc.unit]:0;
}

function offsetPull({document:doc,word,ops},ref,normal){
 if(typeof ops?.offsetFaceDrag!=='function')throw new Error(word('This Studio cannot offset faces by dragging yet.','이 Studio는 아직 끌어서 면을 오프셋할 수 없습니다.'));
 const k=CAD_UNITS[doc.unit],initial=offsetStart(doc,ref);
 return {normal:normal??[0,0,1],label:word(`Offset ${ref}`,`${ref} 오프셋`),update(delta){
  // 0.1 mm steps along the outward normal; 0 records nothing, or deletes the last offset of this face
  const value=Number((initial+Math.round(delta*10)/10).toPrecision(14));
  if(value!==0&&(Math.abs(value)<1e-3||Math.abs(value)>1e3))throw new Error(word('An offset is 0.001 to 1000 mm.','오프셋은 0.001–1000 mm입니다.'));
  const next=ops.offsetFaceDrag(doc,ref,value/k);
  return {label:word(`Offset ${ref} · ${value} mm`,`${ref} 오프셋 · ${value} mm`),preview:null,value:next===doc?null:next,
   history:value===0?cadLabel(`Remove the offset of ${ref}`,`${ref} 오프셋 지우기`):cadLabel(`Offset ${ref} by ${value} mm`,`${ref} ${value} mm 오프셋`)};
 }};
}

export function cadPull5({document:doc,reply,word,ops},picked,event=null,viewer=null){
 // version 8 (section 5): a pattern copy's face or an inner wall is not dragged; its drag names the dimension;
 // version 9: nor is a sweep's or loft's face, whose drag names where to edit it
 const copy=doc?.version>=8?copyDragText(doc,picked.names?.[0])??(doc.version>=9?sweepDragText(doc,picked.names?.[0]):null):null;
 if(copy)throw new Error(word(copy.en,copy.ko));
 if(offsetDrag(doc,picked.names?.[0],!!event?.altKey))return offsetPull({document:doc,word,ops},picked.names[0],viewer?displayNormal(viewer,picked):null);
 // the display face carries its reference as its first name, as the condition editor reads it
 // a display face names its reference first; the protocol 4 pick (body k, owners[t]) replaces this on the server
 const reference=picked.names?.[0]??null;
 let target;
 try{target=faceDragTarget(doc,reference);}
 catch(e){if(e instanceof CadDragRefusal){const t=dragRefusalText(e.params);const err=new Error(word(t.en,t.ko));err.code=e.code;err.params=e.params;throw err;}throw e;}
 const k=CAD_UNITS[doc.unit],frame=faceFrame(doc,reference,reply);
 const initial=(target.kind==='depth'?target.feature.depth:target.rule.value)*k;
 const label=target.kind==='depth'?`${target.feature.id} ${word('depth','깊이')}`:`${target.sketch.id} ${target.rule.id}`;
 return {normal:frame.normal,label,update(delta){
  const step=Math.round(delta*10)/10,value=Number((initial+step).toPrecision(14));
  if(value<1e-5||value>1e6)throw new Error(word('The requested dimension is outside the CAD range.','요청 치수가 CAD 허용 범위를 벗어났습니다.'));
  const next=structuredClone(doc);
  if(target.kind==='depth')next.commands.find(c=>c.id===target.feature.id).depth=value/k;
  else next.commands.find(c=>c.id===target.sketch.id).constraints.find(r=>r.id===target.rule.id).value=value/k;
  return {label:label+' · '+value+' mm',preview:null,value:step===0?null:next};
 }};
}
