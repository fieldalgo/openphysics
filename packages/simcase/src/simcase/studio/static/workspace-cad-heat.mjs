// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {TemperatureView3D} from './workspace-model3d-results.mjs';
import {isCadHeatRecord} from './workspace-cad-heat-record.mjs';
import {MAX_RUNS} from './workspace-model3d-session.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';
import {fixedFaces,hasFixedTemperature,meshBlock} from './workspace-cad-selection.mjs';
import {refusalText} from './workspace-cad-boundaries.mjs';
import {refusalError} from './workspace-cad-mesh.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {bodyRows,runStatus} from './workspace-cad-materials.mjs';

const element=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
const format=n=>Number(n.toPrecision(9)).toString();
function depth(doc){const e=doc.commands.find(c=>c.op==='extrude');return e?e.depth*CAD_UNITS[doc.unit]:null;}
const isV3=r=>r?.result==='cad-steady-heat-v3';
/** The temperature range of a record: version 4 and 5 values carry it, -v3 per body. */
function range(v){
 if(v.minimum_k!==undefined)return [v.minimum_k,v.maximum_k];
 const b=Object.values(v.bodies??{});return [Math.min(...b.map(x=>x.minimum_k)),Math.max(...b.map(x=>x.maximum_k))];
}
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
 // runSettings: the run settings shown (the mesh controls' settings()); a version 6 run takes its
 // materials, sources and conditions from the document (cad_document_v6.md section 9)
 function render(inspector,host,ctx,doc,records,canRun,drafts,meshSize,word,isChecking,runSettings=()=>({h_mm:meshSize()})){
  const v6=doc.version>=6;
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
   const settings=old?.settings??(v6?runSettings():{conductivity:Number(conductivity),h_mm:meshSize(),heat_source_density:Number(source)});
   const ticket=++generation;busy=true;error='';ctx.render();
   try{
    const reply=await ctx.request('/api/model3d/cad/heat',{doc:old?.document??doc,...settings});
    if(ticket!==generation)return;
    if(!reply.ok)throw refusalError(reply,old?.document??doc,word('Invalid heat result.','열해석 결과를 확인할 수 없습니다.'),word);
    if(!isCadHeatRecord(reply.record))throw new Error(word('Invalid heat result.','열해석 결과를 확인할 수 없습니다.'));
    if(old){records[replace]=reply.record;shown=replace;}
    else{records.push(reply.record);shown=records.length-1;}
    ctx.onHistory();
   }catch(e){if(ticket===generation)error=e.message;}
   finally{if(ticket===generation){busy=false;ctx.render();}}
  }
  if(canRun&&v6){
   // version 6: the document holds every physical input; Studio names a body without a material
   // before the run, and the worker words the rest (anchors, conflicts, the mesh)
   const form=document.createElement('form');
   const button=element('button',busy?word('Solving…','계산 중…'):word('Run steady heat','정상 열해석 실행'));button.id='cad-heat-run';
   const blocked=meshBlock(doc),missing=bodyRows(doc).find(r=>!r.material);
   button.disabled=busy||!!blocked||!!missing;
   form.onsubmit=e=>{e.preventDefault();if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}solve();};
   const s=runSettings();
   form.append(element('p',word('Run settings','실행 설정')+' · h = '+format(s.h_mm)+' mm'+(s.curve_tolerance_mm?' · '+word('curve tolerance','곡선 허용오차')+' '+format(s.curve_tolerance_mm)+' mm':'')),button);
   section.append(form);
   if(blocked)section.append(element('p',refusalText(blocked,word)));
   else if(missing){const t=cadRefusal({code:'CAD_MATERIAL_MISSING',params:{body:missing.body}},doc);
    const p=element('p','');p.id='cad-heat-missing';if(t)cadText(p,t);section.append(p);}
  }
  else if(canRun){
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
   if(blocked)section.append(element('p',refusalText(blocked,word)));
   else if(!hasFixedTemperature(doc))section.append(element('p',word('Assign a fixed temperature to a face.','면에 고정 온도를 지정하세요.')));
  }
  const status=element('p',error);status.setAttribute('role','status');section.append(status);
  for(const [i,r] of records.entries()){
   const article=document.createElement('article');article.dataset.cadHeatResult=String(i);
   // a -v3 run may hold several bodies: its title gives no single depth
   const v=r.values,d=isV3(r)?null:depth(r.document),title=word('Run','결과')+' '+(i+1)+(d===null?'':' · '+format(d)+' mm');
   article.append(element('h4',title));
   if(isV3(r)){
    // the tables of a -v3 run are in the Results panel; here: its settings and whether it is current
    const st=v6?runStatus(r,doc,runSettings()):{current:false,differs:[]},[lo,hi]=range(v);
    article.dataset.current=String(st.current);
    article.append(element('p','h = '+format(r.settings.h_mm)+' mm'+(r.settings.curve_tolerance_mm?' · '+word('curve tolerance','곡선 허용오차')+' '+format(r.settings.curve_tolerance_mm)+' mm':'')+
     ' · '+format(lo)+'–'+format(hi)+' K'),element('p',st.current?word('Current model','현재 모델'):word('Earlier model','이전 모델')));
   }else{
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
   }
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
   const [lo,hi]=range(r.values),d=depth(r.document);
   host.replaceChildren(element('h3',word('Temperature field','온도장')+' · '+word('Run','결과')+' '+(shown+1)+(d===null?'':' · '+format(d)+' mm')),
    element('p',word('Blue','파랑')+' '+format(lo)+' K — '+word('Red','빨강')+' '+format(hi)+' K'));
   if(!viewer){const canvas=document.createElement('canvas');canvas.id='cad-temperature-canvas';canvas.tabIndex=0;
    canvas.setAttribute('aria-label',word('Saved temperature field','저장된 온도장'));viewer=new TemperatureView3D(canvas,{});}
   host.append(viewer.canvas);
   if(loaded!==r){viewer.load(r.surface);loaded=r;}else viewer.render();
  }
 }
 return {render,reset,documentChanged};
}
