// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {TemperatureView3D} from './workspace-model3d-results.mjs';
import {isCadHeatRecord} from './workspace-cad-heat-record.mjs';
import {MAX_RUNS} from './workspace-model3d-session.mjs';
import {fixedFaces,hasFixedTemperature,meshBlock} from './workspace-cad-selection.mjs';
import {refusalText} from './workspace-cad-boundaries.mjs';

const element=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
const format=n=>Number(n.toPrecision(9)).toString();
function depth(doc){return doc.commands.find(c=>c.op==='extrude').depth*(doc.unit==='m'?1000:1);}
export function createCadHeatControls(){
 let active=null,generation=0,busy=false,error='',conductivity='10',source='0',shown=null,viewer=null,loaded=null;
 function reset(record){
  active=null;generation++;busy=false;error='';shown=null;loaded=null;
  conductivity=String(record?.settings?.conductivity??10);
  source=String(record?.settings?.heat_source_density??0);
 }
 function documentChanged(doc){
  if(active!==doc){active=doc;generation++;busy=false;error='';shown=null;}
 }
 function render(inspector,host,ctx,doc,records,canRun,drafts,meshSize,word,isChecking){
  const section=document.createElement('section');section.id='cad-heat';inspector.append(section);
  section.append(element('h3',word('Steady heat','정상 열해석')));
  async function solve(replace=null){
   if(busy||drafts.size||isChecking())return;
   const old=replace===null?null:records[replace];
   if(!old&&records.length>=MAX_RUNS){
    error=word('Run history is full. Recompute a saved run.','결과 이력이 가득 찼습니다. 저장된 결과를 재계산하세요.');ctx.render();return;
   }
   // A new run uses the current model; a saved run's recompute uses its own embedded document.
   if(!old&&meshBlock(doc))return;
   const settings=old?.settings??{conductivity:Number(conductivity),h_mm:meshSize(),heat_source_density:Number(source)};
   const ticket=++generation;busy=true;error='';ctx.render();
   try{
    const reply=await ctx.request('/api/model3d/cad/heat',{doc:old?.document??doc,...settings});
    if(ticket!==generation)return;
    if(!reply.ok||!isCadHeatRecord(reply.record))throw new Error(reply.refused??word('Invalid heat result.','열해석 결과를 확인할 수 없습니다.'));
    if(old){records[replace]=reply.record;shown=replace;}
    else{records.push(reply.record);shown=records.length-1;}
    ctx.onHistory();
   }catch(e){if(ticket===generation)error=e.message;}
   finally{if(ticket===generation){busy=false;ctx.render();}}
  }
  if(canRun){
   const form=document.createElement('form'),label=element('label',word('Thermal conductivity','열전도율')+' (W/(m·K)) ');
   const k=document.createElement('input');k.name='conductivity';k.type='number';k.step='any';k.required=true;k.value=conductivity;
   k.oninput=()=>{conductivity=k.value;};label.append(k);
   const sourceLabel=element('label',word('Volumetric heat source','체적 발열률')+' (W/m³) ');
   const q=document.createElement('input');q.name='heat_source_density';q.type='number';q.step='any';q.min='0';q.required=true;q.value=source;
   q.oninput=()=>{source=q.value;};sourceLabel.append(q);
   const button=element('button',busy?word('Solving…','계산 중…'):word('Run steady heat','정상 열해석 실행'));button.id='cad-heat-run';
   const blocked=meshBlock(doc);
   button.disabled=busy||!!blocked||!hasFixedTemperature(doc);
   form.onsubmit=e=>{e.preventDefault();if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}solve();};
   form.append(label,sourceLabel,button);section.append(form);
   if(blocked?.code==='CAD_UNRESOLVED')section.append(element('p',refusalText(blocked,word)));
   else if(blocked)section.append(element('p',word('Reselect all unresolved temperature faces to run.','해석하려면 미해결 온도 경계의 면을 다시 선택하세요.')));
   else if(!hasFixedTemperature(doc))section.append(element('p',word('Assign a fixed temperature to a face.','면에 고정 온도를 지정하세요.')));
  }
  const status=element('p',error);status.setAttribute('role','status');section.append(status);
  for(const [i,r] of records.entries()){
   const article=document.createElement('article');article.dataset.cadHeatResult=String(i);
   const v=r.values,title=word('Run','결과')+' '+(i+1)+' · '+format(depth(r.document))+' mm';
   article.append(element('h4',title));
   article.append(element('p',word('Centre','중앙')+' ('+v.centre_mm.map(format).join(', ')+' mm) · '+
     (v.centre_k===null?word('outside the body','바디 외부'):format(v.centre_k)+' K')));
   for(const bc of fixedFaces(r.document)){
    const [, , ,role,side]=bc.face.split('/');
    const face=role==='start'?word('Start face','시작면'):role==='end'?word('End face','끝면'):word('Side','옆면')+' · '+side;
    const rate=v.outward_w[bc.face],line=element('p',face+' · '+bc.kelvin+' K · '+
     word('outward ','바깥 방향 ')+(rate>0?'+':'')+format(rate)+' W');line.title=bc.face;article.append(line);
   }
   article.append(element('p','k = '+format(r.settings.conductivity)+' W/(m·K) · h = '+format(r.settings.h_mm)+' mm'));
   if(r.settings.heat_source_density)article.append(element('p',word('Volumetric heat source','체적 발열률')+' · '+
     format(r.settings.heat_source_density)+' W/m³ · '+word('Generated heat','총 발열')+' '+format(v.generated_w)+' W'));
   const map=element('button',i===shown?word('Show CAD','CAD 보기'):word('Show temperature field','온도장 보기'));
   map.type='button';map.disabled=r.maps!=='kept';map.onclick=()=>{shown=shown===i?null:i;ctx.render();};
   const again=element('button',word('Recompute saved inputs','저장 입력으로 재계산'));
   again.type='button';again.disabled=busy;again.onclick=()=>{
    if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}solve(i);
   };
   article.append(map,again);section.append(article);
  }
  const r=shown===null?null:records[shown];
  if(r?.surface){
   const v=r.values;
   host.replaceChildren(element('h3',word('Temperature field','온도장')+' · '+word('Run','결과')+' '+(shown+1)+' · '+format(depth(r.document))+' mm'),
    element('p',word('Blue','파랑')+' '+format(v.minimum_k)+' K — '+word('Red','빨강')+' '+format(v.maximum_k)+' K'));
   if(!viewer){const canvas=document.createElement('canvas');canvas.id='cad-temperature-canvas';canvas.tabIndex=0;
    canvas.setAttribute('aria-label',word('Saved temperature field','저장된 온도장'));viewer=new TemperatureView3D(canvas,{});}
   host.append(viewer.canvas);
   if(loaded!==r){viewer.load(r.surface);loaded=r;}else viewer.render();
  }
 }
 return {render,reset,documentChanged};
}
