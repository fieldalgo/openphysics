// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {partitionSide} from './workspace-cad-topology.mjs';
import {clickSelection,deleteCondition,useAllCandidates} from './workspace-cad-selection.mjs';
import {applyCondition,removeConditionFaces,resolveConditionItem} from './workspace-cad-physics.mjs';
import {conditionCategory} from './workspace-cad-schema.mjs';

const textNode=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
function faceLabel(ref,word){
 const parts=ref.split('/');
 if(parts.at(-2)==='side' && parts.length===5)return word('Side','옆면')+' · '+parts.at(-1);
 return parts.at(-1)==='start'?word('Extrusion start','돌출 시작면'):word('Extrusion end','돌출 끝면');
}

/** The words for a condition kind (cad_document_v6.md section 6). */
const KINDS={fixed_temperature:['fixed temperature','고정 온도'],convection:['convection','대류'],
 heat_flux:['heat flux','열유속'],mesh_size:['mesh size','메시 크기']};
const kindWords=(kind,word)=>KINDS[kind]?word(...KINDS[kind]):String(kind);
/** A condition's value in words: 300 K; 10 W/(m²·K) to 290 K; 500 W/m²; 0.5 <unit>. */
export function conditionValue(c,word,unit='mm'){
 switch(c.kind){
  case 'fixed_temperature':return c.kelvin+' K';
  case 'convection':return word(`${c.coefficient} W/(m²·K) to ${c.ambient_kelvin} K`,`${c.coefficient} W/(m²·K), 주위 ${c.ambient_kelvin} K`);
  case 'heat_flux':return c.flux+' W/m²';
  case 'mesh_size':return word('size ','크기 ')+c.size+' '+unit;
  default:return '';
 }
}

/** The words for a refusal, chosen by its code and parameters, never by its English sentence. */
export function refusalText(error,word){
 const p=error?.params||{};
 const kind=p.kind?' ('+kindWords(p.kind,word)+')':'';
 switch(error?.code){
  case 'CAD_CONDITION_OVERLAP':return word(`Face ${p.face} belongs to condition ${p.condition}${kind}. Edit the whole condition, or remove these faces from it first.`,
   `면 ${p.face}은(는) 조건 ${p.condition}${kind}에 속합니다. 조건 전체를 고치거나, 먼저 그 조건에서 이 면들을 빼세요.`);
  case 'CAD_RANGE':return word('Enter a temperature between 1 and 2000 K.','1–2000 K 사이의 온도를 입력하세요.');
  case 'CAD_REF_UNRESOLVED':return word('Select at least one face that can take a condition.','조건을 줄 수 있는 면을 하나 이상 선택하세요.');
  case 'CAD_UNRESOLVED':{const value=p.kelvin===undefined?'':` (${p.kelvin} K)`,ko=p.kelvin===undefined?'':`(${p.kelvin} K)`;
   return word(`Condition ${p.condition}${value} has an unresolved face. Choose its faces or delete the condition before meshing or solving.`,
    `조건 ${p.condition}${ko}에 해결되지 않은 면이 있습니다. 메시 생성이나 해석 전에 면을 다시 고르거나 조건을 삭제하세요.`);}
  case 'CAD_ID_UNKNOWN':return word('That condition no longer exists.','그 조건은 더 이상 없습니다.');
  default:return error?.message??String(error);
 }
}

const REASONS={split:['Face split','면 분할'],merge:['Faces merged','면 병합'],deleted:['Face removed','면 삭제']};

/** Conditions over face sets (cad_document_v4.md section 6). Click selects one face; Shift, Ctrl or
 * Cmd adds or removes a face, in the 3D view and in the face list. One Apply puts one temperature on
 * the selection. Conditions of every version 6 kind are listed with their values; the face list shows
 * each face's thermal condition and mesh size (cad_document_v6.md section 6). */
export function mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,{word,apply,drafts,onDraft,discard}){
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
 const choices=new Map(reply.bodies.flatMap(b=>b.face_table).filter(f=>f.reference).map(f=>[f.reference,f]));
 const label=ref=>faceLabel(ref,word);
 let note='';
 const refusal=e=>e?.name==='CadRefusal'||e?.name==='CadDocumentError';
 const thermalOf=ref=>doc.conditions.find(c=>conditionCategory(c.kind)==='thermal'&&c.faces.includes(ref))??null;
 const sizeOf=ref=>doc.conditions.find(c=>c.kind==='mesh_size'&&c.faces.includes(ref))??null;
 const run=(change)=>{
  if(drafts.size){note=word('Apply or discard the current edit.','현재 편집을 적용하거나 취소하세요.');draw();return;}
  let next;
  try{next=change();}catch(e){if(!refusal(e))throw e;note=refusalText(e,word);draw();return;}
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
   const owner=thermalOf(f.reference),size=sizeOf(f.reference),item=document.createElement('li');
   const button=textNode('button',label(f.reference)+(owner?' · '+conditionValue(owner,word,doc.unit):'')+(size?' · '+conditionValue(size,word,doc.unit):''));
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
   const owners=[...new Set(faces.map(thermalOf).filter(Boolean))];
   const initial=owners.length===1&&owners[0].kind==='fixed_temperature'?owners[0].kelvin:'';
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
    try{const next=applyCondition(doc,faces,'fixed_temperature',{kelvin:input.valueAsNumber});if(next!==doc)apply(next);else discard();}
    catch(err){if(!refusal(err))throw err;note=refusalText(err,word);draw();}};
   remove.onclick=()=>run(()=>removeConditionFaces(doc,faces,'thermal'));
   caption.append(input);form.append(caption,submit,remove,reset);section.append(form);
  }
  for(const c of doc.conditions){
   const box=document.createElement('fieldset');box.dataset.condition=c.id;
   box.append(textNode('legend',c.id+' · '+kindWords(c.kind,word)+' · '+conditionValue(c,word,doc.unit)+(c.unresolved.length?' · '+word('Needs faces','면 선택 필요'):'')));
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
    use.onclick=()=>run(()=>resolveConditionItem(doc,c.id,i,faces));entry.append(use);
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
