// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Only the server caches volume meshes. A document change invalidates the current view.
import {meshBlock} from './workspace-cad-selection.mjs';
import {refusalText} from './workspace-cad-boundaries.mjs';

export function createCadMeshControls(){
 let current=null,size='2',generation=0,result=null,busy=false,visible=false,error='';
 function clear(){
  generation++;result=null;busy=false;visible=false;error='';
 }
 function reset(h=2){current=null;size=String(h);clear();}
 function documentChanged(doc){if(doc!==current){current=doc;clear();}}
 function render(inspector,ctx,doc,drafts,word){
  const form=document.createElement('form');form.id='cad-mesh-form';
  const heading=document.createElement('h3');heading.textContent=word('Volume mesh','체적 메시');
  const label=document.createElement('label');label.textContent=word('Target size (mm) ','목표 요소 크기 (mm) ');
  const input=document.createElement('input');input.type='number';input.step='any';input.required=true;
  input.name='mesh-size-mm';input.value=size;label.append(input);
  const go=document.createElement('button');go.id='cad-mesh-generate';go.disabled=busy;
  go.textContent=busy?word('Meshing…','메시 생성 중…'):word('Generate tetrahedra','사면체 메시 생성');
  const status=document.createElement('p');status.setAttribute('role','status');status.textContent=error;
  input.oninput=()=>{
   size=input.value;
   if(result||busy||error){
    clear();ctx.render();ctx.$('cad-mesh-form')?.querySelector('input')?.focus();
   }
  };
  form.onsubmit=async event=>{
   event.preventDefault();
   if(drafts.size){status.textContent=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');return;}
   const blocked=doc.version===4&&meshBlock(doc);
   if(blocked){status.textContent=refusalText(blocked,word);return;}
   const h=input.valueAsNumber;
   if(!(h>0)){status.textContent=word('Enter a positive size.','양수 크기를 입력하세요.');return;}
   const ticket=++generation;busy=true;error='';ctx.render();
   try{
    const response=await ctx.request('/api/model3d/cad/mesh',{doc,h_mm:h});
    if(ticket!==generation)return;
    if(!response.ok)throw new Error(response.refused||word('Meshing failed.','메시를 생성하지 못했습니다.'));
    result=response;visible=true;
   }catch(e){if(ticket===generation){result=null;visible=false;error=e.message;}}
   finally{if(ticket===generation){busy=false;ctx.render();}}
  };
  form.append(heading,label,go,status);inspector.append(form);
  if(!result)return null;
  const {stats,reused}=result;
  const summary=document.createElement('p');summary.id='cad-mesh-stats';
  summary.textContent=[word('Nodes','절점')+' '+stats.nodes,word('Tetrahedra','사면체')+' '+stats.tetrahedra,
   word('Volume','부피')+' '+Number(stats.volume_mm3.toPrecision(12)).toLocaleString()+' mm³',
   reused?word('Reused mesh','메시 재사용'):word('New mesh','새 메시')].join(' · ');
  const toggle=document.createElement('button');toggle.type='button';
  toggle.textContent=visible?word('Show CAD solid','CAD 입체 보기'):word('Show mesh','메시 보기');
  toggle.onclick=()=>{visible=!visible;ctx.render();};
  form.append(summary,toggle);
  return visible?result.display:null;
 }
 return {documentChanged,render,reset,sizeMm:()=>Number(size)};
}
