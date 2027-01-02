// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {TemperatureView3D} from './workspace-model3d-results.mjs';
import {isCadHeatRecord,cadResultName,holdsTemperature} from './workspace-cad-heat-record.mjs';
import {MAX_RUNS} from './workspace-model3d-session.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';
import {fixedFaces,hasFixedTemperature,meshBlock} from './workspace-cad-selection.mjs';
import {cadBodyName,refusalText} from './workspace-cad-boundaries.mjs';
import {refusalError,refusalFacesButton} from './workspace-cad-mesh.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {enclosureBodies,bodyRows,runStatus} from './workspace-cad-materials.mjs';
import {startCadRun,isStudyRecord,estimateCadRun,estimateCadSizes,sizeLine,meshCountText} from './workspace-cad-run.mjs';
import {keepAmounts} from './workspace-cad-amounts.mjs';
import {keepCurrentMesh} from './workspace-cad-current.mjs';
import {studyText} from './workspace-cad-studies.mjs';
import {cadContacts,cadContactWarning,cadContactWarningText} from './workspace-cad-contacts.mjs';
import {bodySurface,fieldBodies,HIDDEN_BODIES} from './workspace-cad-body-surface.mjs';
import {colourBar,resultHead,staleResultText} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {isStructuralRecord,structureMaps} from './workspace-cad-structure-results.mjs';
import {isCadModesRecord} from './workspace-cad-modes.mjs';
import {isCadBucklingRecord} from './workspace-cad-buckling.mjs';
import {contactNotes} from './workspace-cad-contact.mjs';
import {orderChoice,firstOrderReasonText,PENDING_ORDER_TEXT} from './workspace-cad-default-order.mjs';

import {withHeatOrder,heatOrderText,studyRunSettings,sweepOfSteadyHeat,sweepRecordOrder} from './workspace-cad-heat-order.mjs';
export {withHeatOrder,heatOrderText};
const element=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
// six significant digits, as the Results tables write a value (stage 8: nine gave "300–610.383131 K")
const format=n=>Number(n.toPrecision(6)).toString();
// the extrusion depth a part document's field is headed with; an assembly (no commands of its own, version 13) has none
function depth(doc){const e=(doc.commands??[]).find(c=>c.op==='extrude');return e?e.depth*CAD_UNITS[doc.unit]:null;}
const isV3=r=>cadResultName(r?.result)==='cad-steady-heat-v4';
/** The temperature range of a record: version 4 and 5 values carry it, -v3 per body. */
function range(v){
 if(v.minimum_k!==undefined)return [v.minimum_k,v.maximum_k];
 const b=Object.values(v.bodies??{});return [Math.min(...b.map(x=>x.minimum_k)),Math.max(...b.map(x=>x.maximum_k))];
}
export function createCadHeatControls(){
 let active=null,generation=0,busy=false,error='',errorFaces=null,conductivity='10',source='0',shown=null,viewer=null,loaded=null;
 // stage 8: the bodies left out of the temperature field shown (an air region hides the part inside it); since
 // item 9 step d, the one set every result shown uses
 const hiddenBodies=HIDDEN_BODIES;
 // the walk of batch 13: the runs whose enclosure bodies were hidden when first shown (once a run, so a tick stays)
 const airHidden=new Set();
 // version 10: the study run going (a job), its last state, and the notice of the last one that ended without a record
 let job=null,jobState=null,jobNotice=null;
 // version 12: the last estimate asked for, by the run it is for (document, study and settings)
 let estimate=null;
 // version 16 section 28: the steady heat run's element order, 1 by default; a setting of the run, not of the document
 let heatOrder=1;
 // version 16 section 29: the studies' page state (pendingOrder, orderNotes), the edit that sets a study to first order
 // at its first estimate (its own Undo step), and whether the first run is estimating first
 let orderState=null,defaultOrderEdit=null,orderEstimating=false,jobRefusal=null;
 const pendingOrder=study=>(study?.kind==='structural'||study?.kind==='modes')&&!!orderState?.pendingOrder?.has(study.id);
 /** The first estimate of a study not chosen yet chooses its order once (section 29.2): {doc, first} with the document
  * to go on with, `first` true when the study was set to first order. Any other study: the document as it is. */
 function settleOrder(study,r,ran){
  if(!pendingOrder(study))return {doc:ran,first:false};
  const c=orderChoice(r);
  if(!c)return {doc:ran,first:false};
  orderState.pendingOrder.delete(study.id);
  if(c.order===2||!defaultOrderEdit)return {doc:ran,first:false};
  const next=defaultOrderEdit(study,c.reason,ran);
  if(!next)return {doc:ran,first:false};
  (orderState.orderNotes??={})[study.id]=firstOrderReasonText(c.reason,study.kind);
  return {doc:next,first:true};
 }
 /** The estimate kept for the panel after a choice: at first order, the first-order answer on the edited document. */
 const keptEstimate=(r,settled,study,settings)=>settled.first&&r.first
  ?{doc:settled.doc,key:JSON.stringify([study?.id??null,settings]),...r.first}
  :{doc:settled.doc,key:JSON.stringify([study?.id??null,settings]),...r};
 // batch 13, topic F: the counts of the mesh shown at the run's settings ({nodes, tetrahedra}), or null
 let shownMesh=null;
 // the size button's answer: the run settings it was asked for, and the two sizes' estimates and verdict
 let sizes=null;
 function reset(record){
  active=null;generation++;busy=false;error='';errorFaces=null;shown=null;releaseCentre('heat');hiddenBodies.clear();airHidden.clear();loaded=null;job?.cancel();job=null;jobState=null;jobNotice=null;
  conductivity=String(record?.settings?.conductivity??10);
  source=String(record?.settings?.heat_source_density??0);
  // the order of the last steady heat run opened, as its other settings are (section 28)
  heatOrder=record&&record.study==null&&record.mesh?.element_order===2?2:1;
 }
 function documentChanged(doc){
  if(active!==doc){active=doc;generation++;busy=false;error='';errorFaces=null;shown=null;releaseCentre('heat');}
 }
 // version 10 (cad_document_v10.md section 10): run the selected study as a job, follow it and cancel it
 // start one study run as a job on `ran` (the model, or a sweep point's document, version 12 section 9)
 // stage 7d-2 section 6: reuse false runs it with nothing reused
 function startJob(ctx,ran,study,records,settings,{reuse=true}={}){
  if(job||records.length>=MAX_RUNS)return false;
  jobNotice=null;jobRefusal=null;
  // stage 7c section 1.5: the unconfirmed pairs go with the run; the warning never blocks it
  const unconfirmed=ran===active?cadContacts.flags():null;
  job=startCadRun({post:ctx.request,get:ctx.get,doc:ran,study,settings,unconfirmed,reuse,onUpdate:st=>{
   jobState=reuse===false?{...st,fresh:true}:st;
   if(st.status==='done'){
    // version 16 section 16: the run's amounts, kept beside its record (none: nothing to compare)
    if(isStudyRecord(st.record,study)){keepAmounts(st.record,st.amounts??null);keepCurrentMesh(st.record,st.current_mesh);records.push(st.record);shown=records.length-1;ctx.onHistory();
     // stage 8 (item 9): a finished structural run shows its first map (von Mises) in the Graphics view
     if(isStructuralRecord(st.record)&&structureMaps(st.record).length)claimCentre({kind:'structure',key:st.record.run??'run',map:structureMaps(st.record)[0].key});
     // version 17 section 7: a finished natural-frequencies run draws its first mode, still, in the Graphics view
     else if(isCadModesRecord(st.record)&&Array.isArray(st.record.surface?.mode_shapes)&&st.record.values.modes.length)claimCentre({kind:'modes',key:st.record.run??'run',map:'mode_1'});
     // version 17 section 17.7: a finished buckling run draws its first shape, still
     else if(isCadBucklingRecord(st.record)&&Array.isArray(st.record.surface?.buckling_shapes))claimCentre({kind:'buckling',key:st.record.run??'run',map:'buckling_1'});
     // stage 8 (the structural walk): the run's own line and Messages say that it finished, and where it is
     const n=records.length,name=study?.name??study?.id??'';
     // the number is the model's: one sequence for steady heat and study runs, as Results and Compare name them
     jobNotice={en:`${name} finished: Run ${n} of this model. It is listed in Results.`,ko:`${name} 실행을 마쳤습니다: 이 모델의 결과 ${n}. 결과에 나옵니다.`};
     ctx.notice?.(document.documentElement.lang==='ko'?jobNotice.ko:jobNotice.en);}
    else jobNotice={en:'The run answered with a record of another kind.',ko:'실행이 다른 종류의 기록으로 답했습니다.'};
    job=null;
   }else if(st.status==='refused'||st.status==='notice'){jobNotice=st.words;jobRefusal={study:study?.id??null,...(st.refusal??{})};job=null;}
   ctx.render();
  }});
  return true;
 }
 /** Run a sweep point's document as an ordinary run of the sweep's study (version 12 section 9). */
 const runPoint=(ctx,pointDoc,study,records,settings)=>startJob(ctx,pointDoc,study,records,settings);
 /** Run a study of the model with nothing reused (cad_stage7d2.md section 6). */
 const runFresh=(ctx,doc,study,records,settings)=>startJob(ctx,doc,study,records,settings,{reuse:false});
 function studyRun(ctx,doc,records,drafts,word,isChecking,runSettings,studyState,toFirstOrder=null){
  const box=document.createElement('div');box.id='cad-study-run';
  const study=(doc.studies??[]).find(s=>s.id===studyState?.selected)??doc.studies[0];
  // version 16 section 28.1: a sweep of steady heat runs goes with the steady heat's element order
  const studySettings=()=>studyRunSettings(study,runSettings(),heatOrder);
  const line=element('p','');line.id='cad-study-run-study';cadText(line,studyText(study,doc.studies,doc));
  const say=element('p','');say.id='cad-study-run-status';say.setAttribute('role','status');say.setAttribute('aria-live','polite');
  if(jobState?.status==='running'||jobState?.status==='starting'){
   const fresh=jobState.fresh?{en:' · nothing reused',ko:' · 재사용 없이'}:{en:'',ko:''};
   if(jobState.progress)cadText(say,{en:jobState.progress.en+fresh.en,ko:jobState.progress.ko+fresh.ko});else say.textContent=word('Starting…','시작하는 중…')+word(fresh.en,fresh.ko);
   const cancel=element('button',word('Cancel run','실행 취소'));cancel.type='button';cancel.id='cad-study-cancel';
   cancel.onclick=()=>{job?.cancel();};
   box.append(line,cancel,say);return box;
  }
  if(jobNotice)cadText(say,jobNotice);
  // version 16 section 29: a study not chosen yet says so; one set to first order by its first estimate says why
  let orderLine=null;
  if(pendingOrder(study)){orderLine=element('p','');orderLine.id='cad-study-order-pending';cadText(orderLine,PENDING_ORDER_TEXT);}
  else if(study&&study.element_order!==2&&orderState?.orderNotes?.[study.id]){orderLine=element('p','');orderLine.id='cad-study-order-note';orderLine.className='validation-warning';cadText(orderLine,orderState.orderNotes[study.id]);}
  const start=element('button',orderEstimating?word('Estimating first…','먼저 추정하는 중…'):word('Run study','스터디 실행'));start.type='button';start.id='cad-study-run-button';
  start.disabled=busy||orderEstimating||isChecking()||!!meshBlock(doc)||records.length>=MAX_RUNS;
  start.onclick=async()=>{
   if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}
   const settings=studySettings();
   // section 29.2: the first run of a study not chosen yet asks for the estimate itself (the page says so, and the
   // request's bar has Stop); the edit comes first, then the run on the edited document. Stop starts no run and chooses
   // nothing; an estimate that fails otherwise chooses nothing and the run starts at second order, as the document says
   if(pendingOrder(study)){
    orderEstimating=true;jobNotice=null;ctx.render();
    let r;try{r=await estimateCadRun({post:ctx.request,doc,study,settings});}finally{orderEstimating=false;}
    if(r?.refusal?.code==='CAD_CANCELLED'||r?.first?.refusal?.code==='CAD_CANCELLED'){
     jobNotice={en:'The estimate was stopped: no run was started, and the element order is still to be chosen.',ko:'추정을 멈췄습니다: 실행을 시작하지 않았고, 요소 차수는 아직 정하지 않았습니다.'};ctx.render();return;}
    const settled=settleOrder(study,r,doc);
    estimate=keptEstimate(r,settled,study,settings);
    startJob(ctx,settled.doc,settled.first?(settled.doc.studies??[]).find(x=>x.id===study.id)??study:study,records,settings);ctx.render();return;
   }
   startJob(ctx,doc,study,records,settings);
  };
  // stage 7d-2 section 6: the same run with nothing reused, so the user can check a reused result
  const fresh=element('button',word('Run with nothing reused','재사용 없이 실행'));fresh.type='button';fresh.id='cad-study-run-fresh';
  fresh.disabled=start.disabled;
  fresh.onclick=()=>{
   if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}
   startJob(ctx,doc,study,records,studySettings(),{reuse:false});
  };
  if(records.length>=MAX_RUNS)say.textContent=word('Run history is full. Recompute a saved run.','결과 이력이 가득 찼습니다. 저장된 결과를 재계산하세요.');
  // version 16 section 28.1: a sweep of steady heat runs takes the steady heat's element order, and says which
  if(sweepOfSteadyHeat(study)&&doc.version>=16){orderLine??=element('p','');orderLine.id='cad-study-sweep-order';
   cadText(orderLine,heatOrder===2?{en:'Each point is a steady heat run at second order, as the steady heat\'s Element order says.',ko:'각 점은 정상 열해석의 요소 차수대로 2차 정상 열해석입니다.'}
    :{en:'Each point is a steady heat run at first order, as the steady heat\'s Element order says.',ko:'각 점은 정상 열해석의 요소 차수대로 1차 정상 열해석입니다.'});}
  box.append(line,...(orderLine?[orderLine]:[]),start,fresh,say);
  // version 16 section 29.2 item 4: a second-order run refused on its mesh (the count before meshing was within the
  // limit) keeps its order and offers first order; the mesh is kept, so that run does not mesh again
  if(toFirstOrder&&study?.element_order===2&&jobRefusal?.study===study.id&&jobRefusal.code==='CAD_RESULT_LIMIT'&&['unknowns','memory'].includes(jobRefusal.params?.reason)){
   const first=element('button',word('Solve at first order','1차로 풀기'));first.type='button';first.id='cad-study-run-first-order';
   first.disabled=busy||isChecking();first.onclick=()=>{jobRefusal=null;toFirstOrder(study);};box.append(first);}
  // stage 7c section 1.5: CAD_CONTACT_UNCONFIRMED beside the estimate, naming the state each pair will use
  const warning=cadContactWarning(cadContacts.flags());
  if(warning){const w=element('p','');w.id='cad-contact-unconfirmed';w.dataset.code=warning.code;cadText(w,cadContactWarningText(warning));box.append(w);}
  // version 12 (cad_document_v12.md section 8): the calibrated size, memory and time before a run
  if(doc.version>=12)box.append(...estimateRow(ctx,doc,study,word,isChecking,studySettings,'cad-study',toFirstOrder));
  return box;
 }
 /**
  * The Estimate size button and its answer (cad_document_v12.md section 8) for a run of `study`, or of the steady
  * heat without one (study null: the estimate route takes no study, as the run); ids under `prefix`. The answer is
  * kept while the document, the study and the run settings stay the same. A second-order study refused for a limit
  * whose first-order estimate is not refused gets Solve at first order (`toFirstOrder(study)`, the study edit),
  * when the panel gives it (cad_document_v16.md section 15.6). twice: whether it offers Compare with twice the size.
  */
 function estimateRow(ctx,doc,study,word,isChecking,runSettings,prefix,toFirstOrder=null,{twice=true}={}){
  const key=JSON.stringify([study?.id??null,runSettings()]),same=estimate&&estimate.doc===doc&&estimate.key===key;
  const ask=element('button',word('Estimate size','크기 추정'));ask.type='button';ask.id=`${prefix}-estimate`;ask.disabled=busy||isChecking();
  const out=element('p','');out.id=`${prefix}-estimate-text`;out.setAttribute('role','status');
  if(same&&estimate.words){cadText(out,estimate.words);out.dataset.refused=String(!!estimate.refusal);}
  // version 14 (cad_document_v14.md section 9): the time warning, beside the estimate; it does not block the run
  const warn=same&&estimate.warning?element('p',''):null;
  if(warn){warn.id=`${prefix}-estimate-warning`;warn.className='cad-estimate-warning';warn.dataset.key=estimate.warning.key;cadText(warn,estimate.warning);}
  ask.onclick=async()=>{ask.disabled=true;const settings=runSettings(),ran=doc;
   const r=await estimateCadRun({post:ctx.request,doc:ran,study,settings});
   estimate=keptEstimate(r,settleOrder(study,r,ran),study,settings);ctx.render();};
  const out2=warn?[ask,out,warn]:[ask,out];
  // a mesh at these settings, beside an answer on one mesh: its own count, which the run meshes the same way
  const meshWords=same&&estimate.answer?.ok!==false&&!estimate.refusal&&!Array.isArray(estimate.answer?.meshes)?meshCountText(shownMesh):null;
  if(meshWords){const m=element('p','');m.id=`${prefix}-estimate-mesh`;cadText(m,meshWords);out2.push(m);}
  // the size button (cad_document_v16.md section 18.5's estimate, at two sizes in one request): the run's size and
  // twice it; it never suggests a size from the estimate's direction alone (the coordinator's decision of 2026-12-23)
  // twice false: the steady heat's row while the study's own row, with this button, is on screen. That one stays,
  // since it acts on the study the panel shows, beside its Run study; one button, not two that read alike
  const h=Number(runSettings()?.h_mm);
  if(twice&&Number.isFinite(h)&&h>0){
   const sameSizes=sizes&&sizes.doc===doc&&sizes.key===key;
   const two=element('button',word('Compare with twice the size','두 배 크기와 비교'));two.title=word('Estimates the run at its size and at twice it, in one request','실행을 지금 크기와 그 두 배에서 한 번의 요청으로 추정합니다');two.type='button';two.id=`${prefix}-sizes`;two.disabled=busy||isChecking();
   two.onclick=async()=>{two.disabled=true;const settings=runSettings(),ran=doc,hh=Number(settings.h_mm);
    const r=await estimateCadSizes({post:ctx.request,doc:ran,study,settings,sizes:[hh,2*hh]});
    sizes={doc:ran,key:JSON.stringify([study?.id??null,settings]),...r};ctx.render();};
   out2.push(two);
   if(sameSizes){
    const box=element('div','');box.id=`${prefix}-sizes-text`;box.setAttribute('role','status');
    const p=t=>{const x=element('p','');cadText(x,t);return x;};
    if(sizes.refusal)box.append(p(sizes.words));
    else{for(const e of sizes.sizes)box.append(p(sizeLine(e,doc,study)));if(sizes.verdict){const v=p(sizes.verdict);v.dataset.verdict=sizes.verdict.key;box.append(v);}}
    if(sizes.verdict?.key==='fewer'){
     const use=element('button',word(`Use ${sizes.verdict.h_mm} mm`,`${sizes.verdict.h_mm} mm 쓰기`));use.type='button';use.id=`${prefix}-sizes-use`;
     use.onclick=()=>{const input=document.querySelector('#cad-mesh-form [name=mesh-size-mm]');if(!input)return;
      input.value=String(sizes.verdict.h_mm);input.dispatchEvent(new Event('input',{bubbles:true}));ctx.render();};
     box.append(use);
    }
    out2.push(box);
   }
  }
  if(same&&estimate.offerFirstOrder&&toFirstOrder&&study){
   const first=element('button',word('Solve at first order','1차로 풀기'));first.type='button';first.id=`${prefix}-first-order`;
   first.disabled=busy||isChecking();first.onclick=()=>toFirstOrder(study);out2.push(first);
  }
  return out2;
 }
 // runSettings: the run settings shown (the mesh controls' settings()); a version 6 run takes its
 // materials, sources and conditions from the document (cad_document_v6.md section 9)
 function render(inspector,host,ctx,doc,records,canRun,drafts,meshSize,word,isChecking,runSettings=()=>({h_mm:meshSize()}),studyState=null,select=null,toFirstOrder=null,meshStats=null,firstOrderDefault=null,contactPairs=[]){
  orderState=studyState;defaultOrderEdit=firstOrderDefault;
  shownMesh=meshStats;
  const v6=doc.version>=6;
  // stage 8 (item 9): a study map shown in the centre view since takes the view from the steady heat field
  if(shown!==null&&records[shown]&&!isStudyRecord(records[shown])&&!ownsCentre('heat',records[shown].run??String(shown)))shown=null;
  const section=document.createElement('section');section.id='cad-heat';inspector.append(section);
  section.append(element('h3',word('Steady heat','정상 열해석')));
  // the study's run, built first so that the steady heat's own estimate knows whether the study's estimate, with its
  // Compare with twice the size, is on screen; it is appended below in its place
  const studyBox=canRun&&doc.version>=10&&(doc.studies??[]).length?studyRun(ctx,doc,records,drafts,word,isChecking,runSettings,studyState,toFirstOrder):null;
  async function solve(replace=null){
   if(busy||drafts.size||isChecking())return;
   const old=replace===null?null:records[replace];
   // only a steady heat record is recomputed here (a study run's record is not a steady heat one)
   if(old&&isStudyRecord(old))return;
   if(!old&&records.length>=MAX_RUNS){
    error=word('Run history is full. Recompute a saved run.','결과 이력이 가득 찼습니다. 저장된 결과를 재계산하세요.');ctx.render();return;
   }
   // A new run uses the current model; a saved run's recompute uses its own embedded document.
   if(!old&&meshBlock(doc))return;
   // a recompute keeps its run's element order (section 28: the record's mesh says it); a new run takes the panel's
   const settings=old?withHeatOrder(old.settings,old.mesh?.element_order===2?2:1)
    :(v6?withHeatOrder(runSettings(),heatOrder):{conductivity:Number(conductivity),h_mm:meshSize(),heat_source_density:Number(source)});
   const ticket=++generation;busy=true;error='';errorFaces=null;ctx.render();
   try{
    // stage 7c section 1.6: a new run sends the unconfirmed contact pairs, which its record keeps
    const unconfirmed=old?[]:cadContacts.flags();
    const reply=await ctx.request('/api/model3d/cad/heat',{doc:old?.document??doc,...settings,...(unconfirmed.length?{unconfirmed_contacts:unconfirmed}:{})});
    if(ticket!==generation)return;
    if(!reply.ok)throw refusalError(reply,old?.document??doc,word('Invalid heat result.','열해석 결과를 확인할 수 없습니다.'),word,settings.h_mm);
    if(!isCadHeatRecord(reply.record))throw new Error(word('Invalid heat result.','열해석 결과를 확인할 수 없습니다.'));
    keepAmounts(reply.record,reply.amounts??null);
    if(old){records[replace]=reply.record;shown=replace;}
    else{records.push(reply.record);shown=records.length-1;}
    claimCentre({kind:'heat',key:reply.record.run??String(shown)});
    ctx.onHistory();
    // stage 8: Messages says that the run finished, with its range, where Run steady heat cannot be seen
    const n=(old?replace:records.length-1)+1,span=range(reply.record.values);
    const ranged=span.every(Number.isFinite)?` ${format(span[0])}–${format(span[1])} K.`:'';
    ctx.notice?.(word(`Steady heat run ${n} ${old?'recomputed':'finished'}:${ranged} It is listed under Steady heat and in Results.`,
     `정상 열해석을 ${old?'다시 계산했습니다':'마쳤습니다'}: 결과 ${n}.${ranged} 정상 열해석과 결과에 나옵니다.`));
   }catch(e){if(ticket===generation){error=e.message;errorFaces=e.faces?{text:e.message,faces:e.faces}:null;}}
   finally{if(ticket===generation){busy=false;ctx.render();}}
  }
  if(canRun&&v6){
   // version 6: the document holds every physical input; Studio names a body without a material
   // before the run, and the worker words the rest (anchors, conflicts, the mesh)
   const form=document.createElement('form');
   // version 16 section 28: first or second order, and what the choice does and does not do
   const orderLabel=element('label',word('Element order ','요소 차수 ')),order=document.createElement('select');
   order.id='cad-heat-order';
   for(const [v,en,ko] of [[1,'First order (linear tetrahedra)','1차 (선형 사면체)'],[2,'Second order (ten-node tetrahedra)','2차 (10절점 사면체)']]){
    const o=element('option',word(en,ko));o.value=String(v);o.selected=heatOrder===v;order.append(o);}
   order.disabled=busy;order.onchange=()=>{heatOrder=Number(order.value)===2?2:1;ctx.render();};
   orderLabel.append(order);
   const orderNote=heatOrderText(heatOrder,enclosureBodies(doc).length>0);
   const button=element('button',busy?word('Solving…','계산 중…'):word('Run steady heat','정상 열해석 실행'));button.id='cad-heat-run';
   const blocked=meshBlock(doc),missing=bodyRows(doc).find(r=>!r.material);
   button.disabled=busy||!!blocked||!!missing;
   form.onsubmit=e=>{e.preventDefault();if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}solve();};
   const s=runSettings();
   const settingsLine=element('p',word('Run settings','실행 설정')+' · h = '+format(s.h_mm)+' mm'+(s.curve_tolerance_mm?' · '+word('curve tolerance','곡선 허용오차')+' '+format(s.curve_tolerance_mm)+' mm':'')
    +(heatOrder===2?' · '+word('second order','2차'):''));settingsLine.id='cad-heat-run-settings';
   form.append(settingsLine,orderLabel);
   if(orderNote){const p=element('p','');p.id='cad-heat-order-note';p.className='cad-heat-order-note';cadText(p,orderNote);form.append(p);}
   // version 17 section 11.4: the pairs in contact conduct as bonded ones, without a contact resistance
   for(const n of contactNotes(null,contactPairs,b=>cadBodyName(doc,b))){const p=element('p','');p.id='cad-heat-contact-note';p.dataset.note=n.key;cadText(p,n);form.append(p);}
   form.append(button);
   section.append(form);
   // stage 8: the steady heat's own size, memory and time before it runs, as a study run has them
   if(doc.version>=12){const row=document.createElement('div');row.id='cad-heat-estimate-row';row.append(...estimateRow(ctx,doc,null,word,isChecking,()=>withHeatOrder(runSettings(),heatOrder),'cad-heat',null,{twice:!studyBox?.querySelector('#cad-study-sizes')}));section.append(row);}
   // stage 7c section 1.5: the unconfirmed contact pairs, beside the run; it never blocks
   const warning=cadContactWarning(cadContacts.flags());
   if(warning){const w=element('p','');w.id='cad-heat-contact-unconfirmed';w.dataset.code=warning.code;cadText(w,cadContactWarningText(warning));section.append(w);}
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
  if(studyBox)section.append(studyBox);
  const status=element('p',error);status.setAttribute('role','status');section.append(status);
  // only beside the refusal that named the faces, not a later message in the same line
  const show=error&&select&&errorFaces?.text===error?refusalFacesButton(errorFaces.faces,select,word):null;if(show){show.id='cad-heat-refusal-faces';section.append(show);}
  for(const [i,r] of records.entries()){
   const article=document.createElement('article');article.dataset.cadHeatResult=String(i);
   // a -v3 run may hold several bodies: its title gives no single depth
   const v=r.values,d=isV3(r)||isStudyRecord(r)?null:depth(r.document),title=word('Run','결과')+' '+(i+1)+(d===null?'':' · '+format(d)+' mm');
   article.append(element('h4',title));
   if(isStudyRecord(r)){
    // version 10: a study run; its tables, slider and maps are in the Results panel
    const st=(r.document?.studies??[]).find(x=>x.id===r.study),kinds={'cad-transient-heat':['transient heat','과도 열'],'cad-electric':['electric conduction','전기 전도'],'cad-joule':['Joule heating','줄 발열'],
     'cad-structural':st?.kind==='thermo_structural'?['thermo-structural','열-구조']:['structural','구조'],'cad-sweep':['parameter sweep','매개변수 훑기'],'cad-modes':['natural frequencies','고유 진동수'],'cad-buckling':['buckling','좌굴']}[cadResultName(r.result).replace(/-v\d+$/,'')];
    article.dataset.study=r.study??'';
    // version 16 section 28.4: a sweep of steady heat runs solved at second order says so, as a steady heat run does
    const second=cadResultName(r.result).startsWith('cad-sweep')&&sweepOfSteadyHeat(st)&&sweepRecordOrder(r)===2;
    article.append(element('p',(st?.name??r.study??'')+' · '+word(kinds[0],kinds[1])+' · h = '+format(r.settings.h_mm)+' mm'+(second?' · '+word('second order','2차'):'')));
   }else if(isV3(r)){
    // the tables of a -v3 run are in the Results panel; here: its settings and whether it is current
    const st=v6?runStatus(r,doc,withHeatOrder(runSettings(),heatOrder)):{current:false,differs:[]},[lo,hi]=range(v);
    article.dataset.current=String(st.current);
    article.append(element('p','h = '+format(r.settings.h_mm)+' mm'+(r.settings.curve_tolerance_mm?' · '+word('curve tolerance','곡선 허용오차')+' '+format(r.settings.curve_tolerance_mm)+' mm':'')+
     (r.mesh?.element_order===2?' · '+word('second order','2차'):'')+' · '+format(lo)+'–'+format(hi)+' K'),element('p',st.current?word('Current model','현재 모델'):word('Earlier model','이전 모델')));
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
   // a study record's maps open in the Results panel (time slider, potential), not here
   map.type='button';map.disabled=r.maps!=='kept'||isStudyRecord(r);map.onclick=()=>{shown=shown===i?null:i;
    if(shown===null)releaseCentre('heat');else claimCentre({kind:'heat',key:r.run??String(i)});ctx.render();};
   const again=element('button',word('Recompute saved inputs','저장 입력으로 재계산'));
   // a study run is not recomputed by the steady heat route: that replaced its record with a steady heat one.
   // It is run again from Studies (or with Run again with nothing reused in Results)
   again.type='button';again.disabled=busy||isStudyRecord(r);
   if(isStudyRecord(r))again.title=word('A study run is run again from Studies.','스터디 실행은 스터디에서 다시 실행합니다.');
   again.onclick=()=>{if(isStudyRecord(r))return;
    if(drafts.size){error=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');ctx.render();return;}solve(i);
   };
   // only a run that holds a temperature field offers it (a structural, electric or modes run has none to show)
   article.append(...holdsTemperature(r)?[map]:[],again);section.append(article);
  }
  const r=shown===null?null:records[shown];
  if(r?.surface&&!isStudyRecord(r)){
   const [lo,hi]=range(r.values),d=depth(r.document);
   // stage 8: which bodies are drawn. All of them: the run's outer surface, coloured over the whole run's range.
   // Some: their own boundary, built from the kept field, coloured over that surface's range, which the legend says
   const bodies=fieldBodies(r).filter(b=>r.field);
   // the walk of batch 13: an enclosure's air box drawn first hid the part; it starts hidden, once a run, with a line
   const air=enclosureBodies(r.document??doc).filter(b=>bodies.includes(b)&&bodies.length>1);
   const runKey=r.run??String(shown);
   if(air.length&&!airHidden.has(runKey)){airHidden.add(runKey);for(const b of air)hiddenBodies.add(b);}
   // stage 8 (item 9, step d): the bodies hidden in every result shown; a body this run lacks is ignored
   const shownBodies=bodies.filter(b=>!hiddenBodies.has(b));
   const partial=bodies.length>1&&shownBodies.length<bodies.length;
   const surface=partial?(shownBodies.length?bodySurface(r,shownBodies):null):r.surface;
   const legend=element('p','');legend.id='cad-temperature-legend';
   if(!partial)legend.textContent=word('Blue','파랑')+' '+format(lo)+' K — '+word('Red','빨강')+' '+format(hi)+' K · '+
    word('colour scale over the whole run','색 범위: 실행 전체');
   else if(surface)legend.textContent=word('Blue','파랑')+' '+format(surface.temperature_min.value)+' K — '+word('Red','빨강')+' '+format(surface.temperature_max.value)+' K · '+
    word(`colour scale over the surface of the bodies shown (${shownBodies.join(', ')}); the whole run: ${format(lo)}–${format(hi)} K`,
     `색 범위: 보이는 바디(${shownBodies.join(', ')})의 표면; 실행 전체: ${format(lo)}–${format(hi)} K`);
   else legend.textContent=word('Choose at least one body to show.','보일 바디를 하나 이상 고르세요.');
   // stage 8 (item 9): the centre view's frame: what is shown (and first, when it is of another shape), Show
   // model, and the colour bar of the range the colours span; the legend line says which range that is
   const title=word('Temperature field','온도장')+' · '+word('Run','결과')+' '+(shown+1)+(d===null?'':' · '+format(d)+' mm');
   const head=resultHead({stale:v6?staleResultText(runStatus(r,doc,runSettings())):null,title,word,pick:t=>word(t.en,t.ko),records:[r],
    onModel:()=>{shown=null;releaseCentre('heat');ctx.render();}});
   const [blo,bhi]=partial?(surface?[surface.temperature_min.value,surface.temperature_max.value]:[null,null]):[lo,hi];
   host.replaceChildren(head,...(blo===null?[]:[colourBar({lo:blo,hi:bhi,unit:'K',title:word('Temperature','온도'),word})]),legend);
   if(bodies.length>1){
    const box=document.createElement('fieldset');box.id='cad-temperature-bodies';
    const legendOf=document.createElement('legend');legendOf.textContent=word('Bodies shown','보이는 바디');box.append(legendOf);
    for(const b of bodies){
     const label=document.createElement('label'),tick=document.createElement('input');tick.type='checkbox';tick.checked=!hiddenBodies.has(b);tick.dataset.body=b;
     tick.onchange=()=>{if(tick.checked)hiddenBodies.delete(b);else hiddenBodies.add(b);ctx.render();};
     label.append(tick,' ',cadBodyName(r.document,b));label.translate=false;box.append(label,' ');
    }
    host.append(box);
    const hiddenAir=air.filter(b=>hiddenBodies.has(b));
    if(hiddenAir.length){const n=element('p','');n.id='cad-temperature-air-hidden';n.className='cad-mesh-help';
     n.textContent=word(`${hiddenAir.join(', ')}, the enclosure around the parts, is hidden so that the parts show; tick it above to see it.`,
      `부품을 둘러싼 영역 ${hiddenAir.join(', ')}은(는) 부품이 보이도록 숨겼습니다. 보려면 위에서 체크하세요.`);host.append(n);}
   }
   if(!viewer){const canvas=document.createElement('canvas');canvas.id='cad-temperature-canvas';canvas.tabIndex=0;
    canvas.setAttribute('aria-label',word('Saved temperature field','저장된 온도장'));viewer=new TemperatureView3D(canvas,{});}
   if(surface){
    host.append(viewer.canvas);
    const key=r.run+'|'+shownBodies.join(',')+'|'+partial;
    if(loaded!==key){viewer.load(surface,{keep:loaded?.startsWith?.(r.run+'|')});loaded=key;}else viewer.render();
   }
  }
 }
 return {render,reset,documentChanged,runPoint,runFresh,running:()=>!!job,order:()=>heatOrder};
}
