// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A CAD study run as a job (cad_document_v10.md section 10): Studio starts it, follows its phase and,
// in a transient heat phase, its completed intervals, and may cancel it. The routes are the contract's
// (POST /api/model3d/cad/runs {doc, study, h_mm, curve_tolerance_mm}, GET …/runs/<run>, POST …/runs/<run>/cancel);
// a cancelled or timed-out run
// saves nothing and is shown as a notice.
import {cadRefusal} from './workspace-cad-ko.mjs';

export const CAD_RUNS='/api/model3d/cad/runs';
export const RESULT_KINDS=Object.freeze({transient_heat:'cad-transient-heat-v1',electric:'cad-electric-v1',joule:'cad-joule-v1',
 // version 11 (cad_document_v11.md section 10): both structural kinds save one record
 structural:'cad-structural-v1',thermo_structural:'cad-structural-v1'});
// the refusals that are notices: the user or the server ended the run, or another computation holds the slot
export const RUN_NOTICES=Object.freeze(['CAD_RUN_CANCELLED','CAD_RUN_TIMEOUT','CAD_HEAT_BUSY']);

const seconds=s=>{
 if(!Number.isFinite(s))return null;
 const r=Math.max(0,Math.round(s));
 return r<60?{en:`${r} s`,ko:`${r}초`}:{en:`${Math.floor(r/60)} min ${r%60} s`,ko:`${Math.floor(r/60)}분 ${r%60}초`};
};
const PHASES={mesh:['Meshing','메시 만드는 중'],electric:['Solving the electric field','전기장 푸는 중'],heat:['Solving the heat','열 푸는 중'],
 structure:['Solving the structure','구조 푸는 중']};

/**
 * The progress line of a running study run, {en, ko}, from the status answer {phase, interval,
 * intervals, elapsed_s, estimate_s}: "Solving the heat · step 42 of 120 · about 1 min 5 s left".
 */
export function progressText(st){
 const [en,ko]=PHASES[st?.phase]??['Starting','시작하는 중'];
 const out={en,ko};
 if(st?.phase==='heat'&&Number.isInteger(st.intervals)&&st.intervals>0){
  out.en+=` · step ${st.interval??0} of ${st.intervals}`;out.ko+=` · ${st.intervals}단계 중 ${st.interval??0}단계`;
 }
 const left=seconds(st?.estimate_s);
 if(left){out.en+=` · about ${left.en} left`;out.ko+=` · 약 ${left.ko} 남음`;}
 else{const e=seconds(st?.elapsed_s);if(e){out.en+=` · ${e.en} so far`;out.ko+=` · ${e.ko} 지남`;}}
 return out;
}

/** Whether a record is a study run's record of the kind the study makes. */
export const isStudyRecord=(r,study=null)=>!!r&&Object.values(RESULT_KINDS).includes(r.result)&&(!study||r.result===RESULT_KINDS[study.kind]);

/**
 * Start and follow one run. post(route, body) and get(route) answer JSON (the view's ctx.request and
 * ctx.get); onUpdate(state) is called with
 * {status: 'starting' | 'running' | 'done' | 'refused' | 'notice', progress?, record?, refusal?, words?}
 * on every change. Returns {cancel(), done: Promise of the last state}. A refusal of the start, of the
 * run, or a notice is worded from its code and params with the document it was started with.
 */
export function startCadRun({post,get,doc,study=null,settings,onUpdate=()=>{},every=1000,wait=ms=>new Promise(r=>setTimeout(r,ms))}){
 let id=null,stopped=false,last={status:'starting'};
 const emit=s=>{last=s;onUpdate(s);return s;};
 const refusal=answer=>{
  const r={code:answer.code??null,params:answer.params??{},path:answer.path??null};
  const words=cadRefusal(r,doc)??{en:answer.refused??'The run failed.',ko:answer.refused??'실행이 실패했습니다.'};
  return emit({status:RUN_NOTICES.includes(r.code)?'notice':'refused',refusal:r,words});
 };
 const done=(async()=>{
  emit(last);
  let start;
  // the request's envelope is the other CAD routes' ({doc, …}; coordination decision)
  try{start=await post(CAD_RUNS,{doc,...(study?{study:study.id}:{}),...settings});}
  catch(e){return emit({status:'refused',refusal:null,words:{en:e.message,ko:e.message}});}
  if(!start?.run)return refusal(start??{});
  id=start.run;
  for(;;){
   if(stopped)break;
   let st;
   try{st=await get(`${CAD_RUNS}/${encodeURIComponent(id)}`);}
   catch(e){return emit({status:'refused',refusal:null,words:{en:e.message,ko:e.message}});}
   if(st.status==='running'){emit({status:'running',progress:progressText(st),answer:st});await wait(every);continue;}
   if(st.status==='done')return emit({status:'done',record:st.record});
   if(st.status==='cancelled')return refusal({code:'CAD_RUN_CANCELLED'});
   return refusal(st);
  }
  return refusal({code:'CAD_RUN_CANCELLED'});
 })();
 return {
  get id(){return id;},
  get state(){return last;},
  done,
  cancel(){
   if(stopped)return;stopped=true;
   if(id)Promise.resolve(post(`${CAD_RUNS}/${encodeURIComponent(id)}/cancel`,{})).catch(()=>{});
  },
 };
}
