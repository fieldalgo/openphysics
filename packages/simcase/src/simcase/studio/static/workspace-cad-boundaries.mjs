// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {partitionSide,reselectTemperature} from './workspace-cad-topology.mjs';
import {setCadTemperature} from './workspace-cad-document.mjs';
import {conditionItems} from './workspace-cad-schema.mjs';

const textNode=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
function faceLabel(ref,word){
 const parts=ref.split('/');
 if(parts.at(-2)==='side' && parts.length===5)return word('Side','옆면')+' · '+parts.at(-1);
 return parts.at(-1)==='start'?word('Extrusion start','돌출 시작면'):word('Extrusion end','돌출 끝면');
}

export function mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,{word,apply,drafts,onDraft,discard}){
 const faces=reply.face_table;
 const camera=textNode('label',word('View direction ','보기 방향 ')),view=document.createElement('select');
 view.id='cad-view';
 for(const [value,text] of [['iso',word('Isometric','등각')],...['+x','-x','+y','-y','+z','-z'].map(v=>[v,v.toUpperCase()])])
  view.add(new Option(text,value));
 view.add(new Option(word('Rotated view','회전한 보기'),'orbit'));view.lastChild.disabled=true;
 view.value=selection.camera;view.onchange=()=>viewer.setView(view.value);
 camera.append(view);host.insertBefore(camera,viewer.canvas);

 const section=document.createElement('section');section.id='cad-boundaries';inspector.append(section);
 const dimForm=inspector.querySelector('.cad-dimensions');
 const choices=new Map(faces.filter(f=>f.reference).map(f=>[f.reference,f]));
 function select(ref){
  if(drafts.has('temperature')&&ref!==selection.face){
   viewer.select(choices.get(selection.face)?.index??null);
   section.querySelector('[role=status]').textContent=word('Apply or discard the temperature before choosing another face.','온도를 적용하거나 변경을 취소한 뒤 다른 면을 선택하세요.');
   section.querySelector('select').value=selection.face;
   return;
  }
  selection.face=ref;draw();
 }
 function draw(){
  section.replaceChildren(textNode('h3',word('Boundary conditions','경계조건')));
  const face=choices.get(selection.face);
  if(!face)selection.face=null;
  if(viewer.selected!==(face?.index??null))viewer.select(face?.index??null);
  const choose=textNode('label',word('Selected face ','선택한 면 ')),selectFace=document.createElement('select');
  selectFace.id='cad-face';selectFace.add(new Option(word('Click a face','면을 클릭하세요'),''));
  for(const f of choices.values())selectFace.add(new Option(faceLabel(f.reference,word),f.reference));
  selectFace.value=selection.face||'';selectFace.onchange=()=>select(selectFace.value||null);
  choose.append(selectFace);section.append(choose);
  const status=textNode('p','');status.setAttribute('role','status');section.append(status);
  for(const [i,bc] of conditionItems(doc).pending.entries()){
   const item=document.createElement('fieldset');item.dataset.pendingFace=bc.face;
   const reason={split:word('Face split','면 분할'),merge:word('Faces merged','면 병합'),deleted:word('Face removed','면 삭제')};
   item.append(textNode('legend',reason[bc.reason]+' · '+bc.kelvin+' K · '+word('Reselect face','면 재선택 필요')),
    textNode('p',bc.face));
   if(bc.candidates.length)item.append(textNode('p',word('Successors','후속 면')+' · '+bc.candidates.map(ref=>faceLabel(ref,word)).join(', ')));
   const use=textNode('button',word('Use selected face','선택한 면으로 재지정'));use.type='button';
   use.disabled=!face||!!drafts.size;use.onclick=()=>{
    if(!face||drafts.size)return;
    const next=reselectTemperature(doc,i,face.reference);
    if(next)apply(next);
    else status.textContent=word('This face has another fixed temperature. Select a different face or edit its existing condition.',
     '이 면에 다른 온도가 지정되어 있습니다. 다른 면을 선택하거나 기존 조건을 수정하세요.');
   };
   item.append(use);section.append(item);
  }
  if(!face)return;
  status.textContent=face.area_mm2.toLocaleString(undefined,{maximumSignificantDigits:10})+' mm²';
  const name=textNode('code',face.reference);name.id='cad-boundary-tag';section.append(name);
  if(face.reference.split('/')[3]==='side'){
   const id=face.reference.split('/')[4],split=doc.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
   const change=textNode('button',split?word('Merge the two side halves','두 옆면 다시 합치기'):word('Split side at midpoint','옆면을 중점에서 나누기'));
   change.type='button';change.id='cad-partition-side';change.onclick=()=>{
    if(drafts.size){status.textContent=word('Apply or discard the current edit.','현재 편집을 적용하거나 취소하세요.');return;}
    apply(partitionSide(doc,face.reference));
   };section.append(change);
  }
  const form=document.createElement('form');form.className='cad-boundary-form';
  const label=textNode('label',word('Fixed temperature (K) ','고정 온도 (K) ')),input=document.createElement('input');
  input.type='number';input.step='any';input.min='1';input.max='2000';input.required=true;input.name='face-temperature';
  const initial=face.kelvin??'';input.value=drafts.get('temperature')??initial;
  const submit=textNode('button',word('Apply temperature','온도 적용'));
  const remove=textNode('button',word('Remove condition','조건 삭제'));remove.type='button';
  const reset=textNode('button',word('Discard changes','변경 취소'));reset.type='button';reset.onclick=discard;
  function sync(){
   const dimDraft=[...drafts.keys()].some(k=>k!=='temperature');
   input.disabled=submit.disabled=dimDraft;remove.disabled=dimDraft||face.kelvin===null;
   reset.hidden=!drafts.has('temperature');
   for(const el of dimForm.elements)el.disabled=drafts.has('temperature');
  }
  input.oninput=()=>{onDraft('temperature',input.value,initial);sync();};
  dimForm.oninput=sync;sync();
  form.onsubmit=e=>{e.preventDefault();apply(setCadTemperature(doc,face.reference,input.valueAsNumber));};
  remove.onclick=()=>apply(setCadTemperature(doc,face.reference,null));
  label.append(input);form.append(label,submit,remove,reset);section.append(form);
 }
 draw();
 const assigned=faces.filter(f=>f.kelvin!==null);
 if(assigned.length){
  const list=document.createElement('ul');list.id='cad-fixed-temperatures';
  for(const f of assigned){
   const item=textNode('li',faceLabel(f.reference,word)+' · '+reply.prescribed_temperature[f.reference]);
   item.dataset.face=f.reference;list.append(item);
  }
  inspector.append(list);
 }
 return {pick:index=>{
   const ref=index===null?null:reply.display.faces[index]?.names[0];
   select(ref??null);
   if(index!==null&&!ref&&!drafts.has('temperature'))section.querySelector('[role=status]').textContent=
    word('This face has no unique boundary reference.','이 면의 출처를 하나로 식별할 수 없습니다.');
  },
  camera:kind=>{if(kind==='rotate')selection.camera='orbit';
   else if([...view.options].some(o=>o.value===kind))selection.camera=kind;
   view.value=selection.camera;}};
}
