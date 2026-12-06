// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {editableFace,offsetFace} from './workspace-sketch-solid.mjs';

// Capture only a primary press on an editable face. Empty space still orbits.
export function bindFacePull(viewer, context, feedback, finish) {
  const canvas=viewer.canvas;
  let drag=null;
  function stop(){
    if(!drag)return;
    const id=drag.pointer; drag=null;
    if(canvas.hasPointerCapture(id))canvas.releasePointerCapture(id);
    viewer.previewSolid(null); canvas.classList.remove('pulling');
  }
  function move(event) {
    const dx=event.clientX-drag.x,dy=event.clientY-drag.y;
    if(!drag.moved && Math.hypot(dx,dy)<3)return;
    drag.moved=true;
    const delta=(dx*drag.sx+dy*drag.sy)/drag.norm2;
    try{
      const solid=offsetFace(drag.original,drag.face,delta,drag.context.domain);
      drag.candidate=solid; viewer.previewSolid(solid);
      feedback(drag.label+'  '+Number(delta.toPrecision(4))+' '+drag.context.unit);
    }catch(error){drag.candidate=null;viewer.previewSolid(null);feedback(error.message);}
  }
  canvas.addEventListener('pointerdown',event=>{
    const current=context();
    if(drag || !current || event.button!==0 || event.shiftKey || !event.isPrimary)return;
    const rect=canvas.getBoundingClientRect(),id=viewer.pickAt(event.clientX-rect.left,event.clientY-rect.top);
    if(id===null)return;
    const picked=viewer.view.faces[id],face=editableFace(current.features,picked);
    if(!face){feedback('Choose an outer face of a sketched solid.');return;}
    event.stopImmediatePropagation(); event.preventDefault();
    const f=viewer.frame(), scale=viewer.view.metres_per_unit*f.height/(2*f.halfHeight);
    const dot=(a,b)=>a.reduce((sum,v,i)=>sum+v*b[i],0);
    let sx=scale*dot(face.normal,f.x),sy=-scale*dot(face.normal,f.y);
    if(Math.hypot(sx,sy)<scale*.15){sx=0;sy=-scale;}
    drag={context:current,original:current.features[face.i],face,sx,sy,norm2:sx*sx+sy*sy,
      x:event.clientX,y:event.clientY,pointer:event.pointerId,label:picked.names[0],candidate:null,moved:false};
    canvas.focus({preventScroll:true});canvas.setPointerCapture(event.pointerId);canvas.classList.add('pulling');
    viewer.select(id);viewer.onPick(id); feedback(drag.label);
  },true);
  canvas.addEventListener('pointermove',event=>{
    if(drag?.pointer!==event.pointerId)return;
    event.stopImmediatePropagation();move(event);
  },true);
  canvas.addEventListener('pointerup',event=>{
    if(drag?.pointer!==event.pointerId)return;
    event.stopImmediatePropagation();move(event);
    const {candidate,face,context:original}=drag;stop();
    if(candidate && context()?.document===original.document)finish(face.i,candidate);
  },true);
  canvas.addEventListener('lostpointercapture',stop);canvas.addEventListener('pointercancel',stop);
  canvas.addEventListener('keydown',event=>{
    if(drag && event.key==='Escape'){event.preventDefault();event.stopImmediatePropagation();stop();feedback('Face edit cancelled.');}
  },true);
  return stop;
}
