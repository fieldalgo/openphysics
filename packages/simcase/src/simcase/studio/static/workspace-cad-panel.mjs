// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {View3D} from '/model3d-assets/model3d-view.mjs';
import {cadDimensions,editCad,extrudeCad} from './workspace-cad-document.mjs';
import {mountCadPlane} from './workspace-cad-plane.mjs';

import {mountBoundaryEditor} from './workspace-cad-boundaries.mjs';

export function createCadPanel(){
 let canvas,viewer,shown,editor;
 const selection={face:null,camera:'iso'};
 function reset(){shown=null;editor=null;selection.face=null;selection.camera='iso';}
 function render(ctx,doc,reply,message,apply,drafts,onDraft,discard){
  const {$}=ctx,ko=document.documentElement.lang==='ko',word=(en,kr)=>ko?kr:en;
  editor=null;
  const tree=$('tree'),inspector=$('inspector'),host=$('canvas');
  tree.replaceChildren();inspector.replaceChildren();host.replaceChildren();
  const sketch=doc.commands.find(c=>c.op==='sketch'),extrude=doc.commands.find(c=>c.op==='extrude');
  const list=document.createElement('ul');tree.append(list);
  const labels=[doc.name];
  if(sketch)labels.push(word('XY sketch','XY 스케치')+' · '+sketch.id);
  if(extrude)labels.push(word('Extrude','돌출')+' · '+extrude.id,word('Body','바디')+' · '+extrude.body);
  for(const label of labels){
   const item=document.createElement('li');item.textContent=label;list.append(item);
  }
  if(reply && !extrude)mountCadPlane(host,doc,reply,{word,apply,drafts,onDraft,discard});
  if(reply && sketch){
   const form=document.createElement('form');form.className='cad-dimensions';
   const field=(container,caption,id,value,key)=>{
    const label=document.createElement('label'),input=document.createElement('input');
    label.textContent=caption+' ('+doc.unit+') ';input.type='number';input.step='any';input.required=true;
    input.name=id;input.value=drafts.get(key)??String(value);
    input.oninput=()=>onDraft(key,input.value,value);label.append(input);container.append(label);return input;
   };
   const dimensions=new Map();
   for(const [id,value] of cadDimensions(doc))dimensions.set(id,field(form,({width:word('Width','너비'),height:word('Height','높이')})[id]??id,id,value,'length:'+id));
   const depth=extrude?field(form,word('Extrusion depth','돌출 깊이'),'extrusion-depth',extrude.depth,'depth'):null;
   const submit=document.createElement('button');submit.textContent=word('Apply dimensions','치수 적용');form.append(submit);
   const reset=document.createElement('button');reset.type='button';reset.textContent=word('Discard changes','변경 취소');
   reset.onclick=discard;form.append(reset);
   form.onsubmit=e=>{e.preventDefault();apply(editCad(doc,[...dimensions].map(([id,input])=>[id,input.valueAsNumber]),depth?.valueAsNumber));};
   inspector.append(form);
   if(!extrude){
    const extrudeForm=document.createElement('form');extrudeForm.className='cad-dimensions';
    const newDepth=field(extrudeForm,word('Extrusion depth','돌출 깊이'),'extrusion-depth','','new-depth');
    const go=document.createElement('button');go.textContent=word('Extrude solid','돌출하기');go.id='cad-extrude';
    const sync=()=>{go.disabled=[...dimensions.keys()].some(id=>drafts.has('length:'+id));};
    form.addEventListener('input',sync);sync();
    extrudeForm.onsubmit=e=>{e.preventDefault();if(!go.disabled)apply(extrudeCad(doc,newDepth.valueAsNumber));};
    extrudeForm.append(go);inspector.append(extrudeForm);
   }
  }
  if(reply && extrude){
   const metrics=document.createElement('p');metrics.id='cad-measure';
   const m=reply.measure;
   metrics.textContent=word('Faces','면')+' '+m.faces+' · '+word('Volume','부피')+' '+m.volume.toLocaleString(ko?'ko-KR':'en-US',{maximumSignificantDigits:12})+' mm³';
   host.append(metrics);
   if(!canvas){
    canvas=document.createElement('canvas');canvas.id='cad-canvas';canvas.tabIndex=0;
    viewer=new View3D(canvas,{onPick:i=>editor?.pick(i),onCamera:kind=>editor?.camera(kind)});
   }
   canvas.setAttribute('aria-label',word('CAD solid','CAD 입체'));host.append(canvas);
   if(shown!==reply){viewer.load(reply.display,{keep:!!shown});shown=reply;}else viewer.render();
   editor=mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,{word,apply,drafts,onDraft,discard});
  }
  const box=$('mp-messages');box.hidden=false;box.dataset.m3State=reply?'checked':'pending';
  box.textContent=message||'';
  $('sequence').textContent=word('Sketch → Extrude','스케치 → 돌출');
  $('breadcrumb').textContent=doc.name;
  $('solver-log').hidden=true;$('workflow').hidden=true;
  if(ctx.ui.page==='Applications'){ctx.applications(host);}
 }
 return {render,reset};
}
