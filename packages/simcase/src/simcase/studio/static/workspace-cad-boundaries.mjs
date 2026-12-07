// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {partitionSide,reselectTemperature} from './workspace-cad-topology.mjs';
import {setCadTemperature} from './workspace-cad-document.mjs';
import {applyTemperature,clickSelection,conditionOfFace,deleteCondition,removeFaces,resolveItem,useAllCandidates}
 from './workspace-cad-selection.mjs';

const textNode=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
function faceLabel(ref,word){
 const parts=ref.split('/');
 if(parts.at(-2)==='side' && parts.length===5)return word('Side','옆면')+' · '+parts.at(-1);
 return parts.at(-1)==='start'?word('Extrusion start','돌출 시작면'):word('Extrusion end','돌출 끝면');
}

export function mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,options){
 if(doc.version===4)return mountConditionEditor(inspector,host,viewer,doc,reply,selection,options);
 const {word,apply,drafts,onDraft,discard}=options;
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
  for(const [i,bc] of (doc.pending_temperatures||[]).entries()){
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

/** The words for a refusal, chosen by its code and parameters, never by its English sentence. */
export function refusalText(error,word){
 const p=error?.params||{};
 switch(error?.code){
  case 'CAD_CONDITION_OVERLAP':return word(`Face ${p.face} already has the fixed temperature of condition ${p.condition}. Select all of that condition's faces to edit it, or remove the face from it first.`,
   `면 ${p.face}에는 이미 조건 ${p.condition}의 고정 온도가 있습니다. 그 조건을 고치려면 조건의 면을 모두 선택하고, 아니면 먼저 그 조건에서 면을 빼세요.`);
  case 'CAD_RANGE':return word('Enter a temperature between 1 and 2000 K.','1–2000 K 사이의 온도를 입력하세요.');
  case 'CAD_REF_UNRESOLVED':return word('Select at least one face that can take a condition.','조건을 줄 수 있는 면을 하나 이상 선택하세요.');
  case 'CAD_UNRESOLVED':return word(`Condition ${p.condition} (${p.kelvin} K) has an unresolved face. Choose its faces or delete the condition before meshing or solving.`,
   `조건 ${p.condition}(${p.kelvin} K)에 해결되지 않은 면이 있습니다. 메시 생성이나 해석 전에 면을 다시 고르거나 조건을 삭제하세요.`);
  case 'CAD_ID_UNKNOWN':return word('That condition no longer exists.','그 조건은 더 이상 없습니다.');
  default:return error?.message??String(error);
 }
}

const REASONS={split:['Face split','면 분할'],merge:['Faces merged','면 병합'],deleted:['Face removed','면 삭제']};

/** Version 4: conditions over face sets. Click selects one face; Shift, Ctrl or Cmd adds or removes
 * a face, in the 3D view and in the face list. One Apply puts one temperature on the selection. */
function mountConditionEditor(inspector,host,viewer,doc,reply,selection,{word,apply,drafts,onDraft,discard}){
 const camera=textNode('label',word('View direction ','보기 방향 ')),view=document.createElement('select');
 view.id='cad-view';
 for(const [value,text] of [['iso',word('Isometric','등각')],...['+x','-x','+y','-y','+z','-z'].map(v=>[v,v.toUpperCase()])])
  view.add(new Option(text,value));
 view.add(new Option(word('Rotated view','회전한 보기'),'orbit'));view.lastChild.disabled=true;
 view.value=selection.camera;view.onchange=()=>viewer.setView(view.value);
 camera.append(view);host.insertBefore(camera,viewer.canvas);
 let extend=false;
 viewer.canvas.onpointerdown=e=>{extend=e.shiftKey||e.ctrlKey||e.metaKey;};

 const section=document.createElement('section');section.id='cad-boundaries';inspector.append(section);
 const dimForm=inspector.querySelector('.cad-dimensions');
 const choices=new Map(reply.face_table.filter(f=>f.reference).map(f=>[f.reference,f]));
 const label=ref=>faceLabel(ref,word);
 let note='';
 const run=(change)=>{
  if(drafts.size){note=word('Apply or discard the current edit.','현재 편집을 적용하거나 취소하세요.');draw();return;}
  let next;
  try{next=change();}catch(e){if(e?.name!=='CadRefusal')throw e;note=refusalText(e,word);draw();return;}
  if(next!==doc)apply(next);
 };
 function choose(next){
  if(drafts.has('temperature')){
   note=word('Apply or discard the temperature before choosing other faces.','온도를 적용하거나 변경을 취소한 뒤 다른 면을 선택하세요.');draw();return;
  }
  selection.faces=next;note='';draw();
 }
 function draw(){
  selection.faces=(selection.faces||[]).filter(r=>choices.has(r));
  const faces=selection.faces,indices=faces.map(r=>choices.get(r).index);
  viewer.mark(indices);
  if(viewer.selected!==(indices.at(-1)??null))viewer.select(indices.at(-1)??null);
  section.replaceChildren(textNode('h3',word('Boundary conditions','경계조건')));
  const list=document.createElement('ul');list.id='cad-face-list';
  list.setAttribute('aria-label',word('Faces (Shift or Ctrl adds to the selection)','면 (Shift나 Ctrl로 선택에 추가)'));
  for(const f of choices.values()){
   const owner=conditionOfFace(doc,f.reference),item=document.createElement('li');
   const button=textNode('button',label(f.reference)+(owner?' · '+owner.kelvin+' K':''));
   button.type='button';button.dataset.face=f.reference;button.setAttribute('aria-pressed',String(faces.includes(f.reference)));
   button.onclick=e=>choose(clickSelection(faces,f.reference,e.shiftKey||e.ctrlKey||e.metaKey));
   item.append(button);list.append(item);
  }
  section.append(list);
  const status=textNode('p',note);status.setAttribute('role','status');section.append(status);
  if(!note&&faces.length){
   const area=faces.reduce((a,r)=>a+choices.get(r).area_mm2,0);
   status.textContent=word(faces.length===1?'1 face':faces.length+' faces',faces.length+'개 면')+' · '+
    area.toLocaleString(undefined,{maximumSignificantDigits:10})+' mm²';
  }
  if(faces.length===1&&faces[0].split('/')[3]==='side'){
   const id=faces[0].split('/')[4],split=doc.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
   const change=textNode('button',split?word('Merge the two side halves','두 옆면 다시 합치기'):word('Split side at midpoint','옆면을 중점에서 나누기'));
   change.type='button';change.id='cad-partition-side';change.onclick=()=>run(()=>partitionSide(doc,faces[0]));
   section.append(change);
  }
  if(faces.length){
   const owners=[...new Set(faces.map(r=>conditionOfFace(doc,r)).filter(Boolean))];
   const initial=owners.length===1?owners[0].kelvin:'';
   const form=document.createElement('form');form.className='cad-boundary-form';
   const caption=textNode('label',word('Fixed temperature (K) ','고정 온도 (K) ')),input=document.createElement('input');
   input.type='number';input.step='any';input.min='1';input.max='2000';input.required=true;input.name='face-temperature';
   input.value=drafts.get('temperature')??initial;
   const submit=textNode('button',word('Apply temperature to selection','선택한 면에 온도 적용'));
   const remove=textNode('button',word('Remove selection from its condition','선택한 면을 조건에서 빼기'));remove.type='button';
   const reset=textNode('button',word('Discard changes','변경 취소'));reset.type='button';reset.onclick=discard;
   const sync=()=>{
    const dimDraft=[...drafts.keys()].some(k=>k!=='temperature');
    input.disabled=submit.disabled=dimDraft;remove.disabled=dimDraft||!owners.length;
    reset.hidden=!drafts.has('temperature');
    if(dimForm)for(const el of dimForm.elements)el.disabled=drafts.has('temperature');
   };
   input.oninput=()=>{onDraft('temperature',input.value,initial);sync();};
   if(dimForm)dimForm.oninput=sync;sync();
   form.onsubmit=e=>{e.preventDefault();
    try{const next=applyTemperature(doc,faces,input.valueAsNumber);if(next!==doc)apply(next);else discard();}
    catch(err){if(err?.name!=='CadRefusal')throw err;note=refusalText(err,word);draw();}};
   remove.onclick=()=>run(()=>removeFaces(doc,faces));
   caption.append(input);form.append(caption,submit,remove,reset);section.append(form);
  }
  for(const c of doc.conditions){
   const box=document.createElement('fieldset');box.dataset.condition=c.id;
   box.append(textNode('legend',c.id+' · '+c.kelvin+' K'+(c.unresolved.length?' · '+word('Needs faces','면 선택 필요'):'')));
   box.append(textNode('p',c.faces.length?c.faces.map(label).join(', '):word('No face','면 없음')));
   const pick=textNode('button',word('Select its faces','이 조건의 면 선택'));pick.type='button';pick.disabled=!c.faces.length;
   pick.onclick=()=>choose(c.faces.slice());
   const drop=textNode('button',word('Delete condition','조건 삭제'));drop.type='button';drop.dataset.deleteCondition=c.id;
   drop.onclick=()=>run(()=>deleteCondition(doc,c.id));
   box.append(pick,drop);
   for(const [i,item] of c.unresolved.entries()){
    const entry=document.createElement('div');entry.className='cad-unresolved';entry.dataset.unresolvedFace=item.face;
    const [en,ko]=REASONS[item.reason];
    entry.append(textNode('p',word(en,ko)+' · '+item.face));
    entry.append(textNode('p',item.candidates.length?word('Candidates','후보 면')+' · '+item.candidates.map(r=>choices.has(r)?label(r):r).join(', ')
     :word('No candidate face. Select faces or delete the condition.','후보 면이 없습니다. 면을 선택하거나 조건을 삭제하세요.')));
    const use=textNode('button',word('Use selected faces','선택한 면 사용'));use.type='button';use.disabled=!faces.length;
    use.onclick=()=>run(()=>resolveItem(doc,c.id,i,faces));entry.append(use);
    if(item.candidates.length){
     const all=textNode('button',word('Use all candidates','후보 면 모두 사용'));all.type='button';
     all.onclick=()=>run(()=>useAllCandidates(doc,c.id,i));entry.append(all);
    }
    box.append(entry);
   }
   section.append(box);
  }
 }
 draw();
 return {pick:index=>{
   const ref=index===null?null:reply.display.faces[index]?.names[0]??null,more=extend;extend=false;
   if(index!==null&&!ref){
    note=word('This face has no unique boundary reference.','이 면의 출처를 하나로 식별할 수 없습니다.');draw();return;
   }
   choose(clickSelection(selection.faces||[],ref,more));
  },
  camera:kind=>{if(kind==='rotate')selection.camera='orbit';
   else if([...view.options].some(o=>o.value===kind))selection.camera=kind;
   view.value=selection.camera;}};
}
