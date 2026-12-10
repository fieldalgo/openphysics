// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {editableFace,offsetFace} from './workspace-sketch-solid.mjs';

// start returns the face normal and an update(delta) producing the wire preview and edit.
// Only pointerup commits. Navigation and clicks on empty space retain their usual controls.
export function bindProjectedPull(viewer,context,start,feedback,finish,cancelText){
 const canvas=viewer.canvas;let drag=null;
 function stop(){
  if(!drag)return;
  const id=drag.pointer;drag=null;
  if(canvas.hasPointerCapture(id))canvas.releasePointerCapture(id);
  viewer.previewSolid(null);canvas.classList.remove('pulling');
 }
 function move(event){
  const dx=event.clientX-drag.x,dy=event.clientY-drag.y;
  if(!drag.moved&&Math.hypot(dx,dy)<3)return;
  drag.moved=true;
  try{
   const edit=drag.face.update((dx*drag.sx+dy*drag.sy)/drag.norm2);
   drag.value=edit.value;drag.history=edit.history??null;viewer.previewSolid(edit.preview);feedback(edit.label);
  }catch(error){drag.value=null;viewer.previewSolid(null);feedback(error.message);}
 }
 canvas.addEventListener('pointerdown',event=>{
  const current=context();
  if(drag||!current||event.button!==0||event.shiftKey||!event.isPrimary)return;
  const rect=canvas.getBoundingClientRect(),id=viewer.pickAt(event.clientX-rect.left,event.clientY-rect.top);
  if(id===null)return;
  let face;
  // the pointer event and the viewer go along: a CAD drag of version 7 reads Alt and the face's triangles
  try{face=start(current,viewer.view.faces[id],event,viewer);}catch(error){feedback(error.message);return;}
  event.stopImmediatePropagation();event.preventDefault();
  const f=viewer.frame(),scale=viewer.view.metres_per_unit*f.height/(2*f.halfHeight);
  const dot=(a,b)=>a.reduce((sum,v,i)=>sum+v*b[i],0);
  let sx=scale*dot(face.normal,f.x),sy=-scale*dot(face.normal,f.y);
  if(Math.hypot(sx,sy)<scale*.15){sx=0;sy=-scale;}
  drag={document:current.document,face,sx,sy,norm2:sx*sx+sy*sy,x:event.clientX,y:event.clientY,
   pointer:event.pointerId,moved:false,value:null};
  canvas.focus({preventScroll:true});canvas.setPointerCapture(event.pointerId);canvas.classList.add('pulling');
  viewer.select(id);viewer.onPick(id);feedback(face.label);
 },true);
 canvas.addEventListener('pointermove',event=>{
  if(drag?.pointer!==event.pointerId)return;
  event.stopImmediatePropagation();move(event);
 },true);
 canvas.addEventListener('pointerup',event=>{
  if(drag?.pointer!==event.pointerId)return;
  event.stopImmediatePropagation();move(event);
  const {value,document,history}=drag;stop();
  // an edit may carry its history label (a version 7 offset drag); others read it from the change
  if(value!==null&&context()?.document===document)finish(value,history);
 },true);
 canvas.addEventListener('lostpointercapture',stop);canvas.addEventListener('pointercancel',stop);
 canvas.addEventListener('keydown',event=>{
  if(drag&&event.key==='Escape'){event.preventDefault();event.stopImmediatePropagation();stop();feedback(cancelText);}
 },true);
 return stop;
}

export function bindFacePull(viewer,context,feedback,finish){
 return bindProjectedPull(viewer,context,(current,picked)=>{
  const face=editableFace(current.features,picked);
  if(!face)throw new Error('Choose an outer face of a sketched solid.');
  const label=picked.names[0];
  return {normal:face.normal,label,update(delta){
   const solid=offsetFace(current.features[face.i],face,delta,current.domain);
   return {preview:solid,value:{index:face.i,solid},label:label+'  '+Number(delta.toPrecision(4))+' '+current.unit};
  }};
 },feedback,({index,solid})=>finish(index,solid),'Face edit cancelled.');
}
