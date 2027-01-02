// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A CAD study run as a job (cad_document_v10.md section 10): Studio starts it, follows its phase and,
// in a transient heat phase, its completed intervals, and may cancel it. The routes are the contract's
// (POST /api/model3d/cad/runs {doc, study, h_mm, curve_tolerance_mm}, GET …/runs/<run>, POST …/runs/<run>/cancel);
// a cancelled or timed-out run
// saves nothing and is shown as a notice.
import {cadRefusal} from './workspace-cad-ko.mjs';
import {cadResultName} from './workspace-cad-heat-record.mjs';

export const CAD_RUNS='/api/model3d/cad/runs';
// the current result names (cad_document_v13.md section 10); a record of an earlier name reads through cadResultName
export const RESULT_KINDS=Object.freeze({transient_heat:'cad-transient-heat-v2',electric:'cad-electric-v2',joule:'cad-joule-v2',
 // version 11 (cad_document_v11.md section 10): both structural kinds save one record
 structural:'cad-structural-v2',thermo_structural:'cad-structural-v2',
 // version 12 (cad_document_v12.md section 10)
 sweep:'cad-sweep-v2',
 // version 17 (cad_document_v17.md section 4)
 modes:'cad-modes-v1',
 // version 17 (cad_document_v17.md section 17.7)
 buckling:'cad-buckling-v1'});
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
 // version 12: a sweep's running point, before its phase (cad_document_v12.md section 9)
 if(Number.isInteger(st?.points)&&st.points>0){
  const k=(st.point??0)+1;out.en=`Point ${k} of ${st.points} · ${out.en}`;out.ko=`${st.points}개 점 중 ${k}번째 · ${out.ko}`;
 }
 if(st?.phase==='heat'&&Number.isInteger(st.intervals)&&st.intervals>0){
  out.en+=` · step ${st.interval??0} of ${st.intervals}`;out.ko+=` · ${st.intervals}단계 중 ${st.interval??0}단계`;
 }
 const left=seconds(st?.estimate_s);
 if(left){out.en+=` · about ${left.en} left`;out.ko+=` · 약 ${left.ko} 남음`;}
 else{const e=seconds(st?.elapsed_s);if(e){out.en+=` · ${e.en} so far`;out.ko+=` · ${e.ko} 지남`;}}
 return out;
}

/** Whether a record is a study run's record of the kind the study makes. */
// a result's family, its name without the version: version 14's cad-joule-v3 and cad-structural-v3 extend
// the v2 records of the same family (cad_document_v14.md section 10)
export const cadResultFamily=name=>typeof name==='string'?cadResultName(name).replace(/-v\d+$/,''):null;
const familyOf=name=>name.replace(/-v\d+$/,'');
export const isStudyRecord=(r,study=null)=>!!r&&Object.values(RESULT_KINDS).map(familyOf).includes(cadResultFamily(r.result))&&(!study||cadResultFamily(r.result)===familyOf(RESULT_KINDS[study.kind]));

/**
 * Start and follow one run (`unconfirmed`: the pairs of CAD_CONTACT_UNCONFIRMED, cad_stage7c.md section 1.5,
 * sent as the request's unconfirmed_contacts; `reuse` false: the request's `"reuse": false`, a full recompute that
 * reuses nothing, cad_stage7d2.md section 6). post(route, body) and get(route) answer JSON (the view's ctx.request and
 * ctx.get); onUpdate(state) is called with
 * {status: 'starting' | 'running' | 'done' | 'refused' | 'notice', progress?, record?, refusal?, words?}
 * on every change. Returns {cancel(), done: Promise of the last state}. A refusal of the start, of the
 * run, or a notice is worded from its code and params with the document it was started with.
 */
export function startCadRun({post,get,doc,study=null,settings,unconfirmed=null,reuse=true,onUpdate=()=>{},every=1000,wait=ms=>new Promise(r=>setTimeout(r,ms))}){
 let id=null,stopped=false,cancelling=false,last={status:'starting'};
 const emit=s=>{last=s;onUpdate(s);return s;};
 const refusal=answer=>{
  const r={code:answer.code??null,params:answer.params??{},path:answer.path??null};
  // the study goes with the words: a buckling study's refusals advise by its kind (cad_document_v17.md section 17)
  const words=cadRefusal(r,doc,{study})??{en:answer.refused??'The run failed.',ko:answer.refused??'실행이 실패했습니다.'};
  return emit({status:RUN_NOTICES.includes(r.code)?'notice':'refused',refusal:r,words});
 };
 const done=(async()=>{
  emit(last);
  let start;
  // the request's envelope is the other CAD routes' ({doc, …}; coordination decision)
  // stage 7c section 1.6: the unconfirmed contact pairs the run uses, kept in its record
  // stage 7d-2 section 6: a run asked to reuse nothing says so; an ordinary run's request is unchanged
  try{start=await post(CAD_RUNS,{doc,...(study?{study:study.id}:{}),...settings,...(unconfirmed?.length?{unconfirmed_contacts:unconfirmed}:{}),...(reuse===false?{reuse:false}:{})});}
  catch(e){return emit({status:'refused',refusal:null,words:{en:e.message,ko:e.message}});}
  if(!start?.run)return refusal(start??{});
  id=start.run;
  for(;;){
   if(stopped)break;
   let st;
   try{st=await get(`${CAD_RUNS}/${encodeURIComponent(id)}`);}
   catch(e){return emit({status:'refused',refusal:null,words:{en:e.message,ko:e.message}});}
   if(st.status==='running'){emit({status:'running',progress:progressText(st),answer:st});await wait(every);continue;}
   if(st.status==='done')return emit({status:'done',record:st.record,...(st.amounts!==undefined?{amounts:st.amounts}:{}),...(st.current_mesh!==undefined?{current_mesh:st.current_mesh}:{})});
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
   if(stopped||cancelling)return;
   // version 12 (cad_document_v12.md section 9): a cancelled sweep keeps its finished points, and the
   // server ends it on its own thread with that record (or CAD_RUN_CANCELLED when none finished), so
   // Studio keeps following it; a study run ends at once, saving nothing, as in version 10
   if(study?.kind==='sweep')cancelling=true;else stopped=true;
   if(id)Promise.resolve(post(`${CAD_RUNS}/${encodeURIComponent(id)}/cancel`,{})).catch(()=>{});
  },
 };
}

// ---- the estimate before a run (cad_document_v12.md section 8) ---------------------------------------------
export const CAD_ESTIMATE='/api/model3d/cad/estimate';
const n=x=>Number(x).toLocaleString('en-US',{maximumFractionDigits:0}),nk=x=>Number(x).toLocaleString('ko-KR',{maximumFractionDigits:0});
/**
 * The words of the estimate route's answer, {en, ko}: the calibrated tetrahedra, nodes, memory and time
 * of a run against the limits, or for a sweep the largest point and the time of all of them; for a coupled
 * study (version 14) the typical and the worst iteration count and time (`transient`: the count is per
 * time step). Null for an answer without numbers.
 */
export function estimateText(a,{transient=false}={}){
 if(!a)return null;
 const base0=estimateBase(a);if(!base0)return null;
 const meshes0=meshesText(a),solved=solvedText(a);
 const meshes=meshes0&&solved?{en:`${meshes0.en} ${solved.en}`,ko:`${meshes0.ko} ${solved.ko}`}:meshes0??solved;
 const base=meshes?{en:`${base0.en} ${meshes.en}`,ko:`${base0.ko} ${meshes.ko}`}:base0;
 const order=orderText(a),ordered=order?{en:`${base.en} ${order.en}`,ko:`${base.ko} ${order.ko}`}:base;
 const advice=adviceText(a),words=advice?{en:`${ordered.en} ${advice.en}`,ko:`${ordered.ko} ${advice.ko}`}:ordered;
 // version 14 (cad_document_v14.md section 9, the server's names): a coupled study's time_s is the typical
 // time; `coupling` gives the typical and worst iteration counts and the worst time (a sweep: time_worst_s)
 const c=a.coupling,worst=Number.isFinite(c?.time_worst_s)?c.time_worst_s:Number.isFinite(a.time_worst_s)?a.time_worst_s:null;
 if(c&&Number.isFinite(c.iterations)&&Number.isFinite(c.iterations_worst)&&worst!==null)
  return {en:`${words.en} The time is for a typical ${c.iterations} iterations${transient?' per time step':''}; at the limit of ${n(c.iterations_worst)} iterations, about ${n(worst)} s.`,
   ko:`${words.ko} 시간은 보통 반복 ${c.iterations}회${transient?'(시간 단계마다)':''} 기준입니다. 한도인 반복 ${nk(c.iterations_worst)}회이면 약 ${nk(worst)}초입니다.`};
 if(worst!==null)return {en:`${words.en} Coupled points take longer if they iterate to their limit: about ${n(worst)} s in all.`,ko:`${words.ko} 연성 점이 반복 한도까지 가면 더 걸립니다: 모두 약 ${nk(worst)}초.`};
 return words;
}
/**
 * A second-order study's counts (cad_document_v16.md section 15.6, the server's estimate keys at element_order 2:
 * element_order, quadratic_nodes, unknowns, limits.unknowns), {en, ko}, or null at order 1 or without them.
 * quadratic_nodes is the number of edge nodes the ten-node mesh adds to the vertices (an estimate from above, as the
 * record's is the count), not the vertices and edge nodes together.
 */
function orderText(a){
 if(a?.element_order!==2)return null;
 // section 28.5: a steady heat run at order 2 gives its edge nodes and no unknowns limit
 if(!Number.isFinite(a.unknowns))return Number.isFinite(a.quadratic_nodes)
  ?{en:`Second-order elements: about ${n(a.quadratic_nodes)} edge nodes besides the vertices.`,ko:`2차 요소: 꼭짓점 말고 모서리 절점 약 ${nk(a.quadratic_nodes)}개.`}:null;
 const lim=a.limits?.unknowns,nodes=Number.isFinite(a.quadratic_nodes);
 return {en:`Second-order elements: about ${n(a.unknowns)} unknowns${nodes?`, with about ${n(a.quadratic_nodes)} edge nodes besides the vertices`:''}${Number.isFinite(lim)?` (limit ${n(lim)})`:''}.`,
  ko:`2차 요소: 미지수 약 ${nk(a.unknowns)}개${nodes?`(꼭짓점 말고 모서리 절점 약 ${nk(a.quadratic_nodes)}개)`:''}${Number.isFinite(lim)?`, 한도 ${nk(lim)}개`:''}.`};
}
/**
 * The meshes of a study on several meshes (cad_document_v15.md section 8, the server's `meshes` after
 * `coupling`), {en, ko}, or null for one mesh: the size above is the largest mesh's, and each mesh gets its
 * parts, h, curve tolerance when set, tetrahedra and nodes.
 */
/** Version 16 section 18.5: the listed bodies' share of the tetrahedra a study that lists its bodies solves
 * (`solved_tetrahedra`), {en, ko}, or null. */
export function solvedText(a){
 if(!Number.isFinite(a?.solved_tetrahedra))return null;
 return {en:`The structure is solved on the bodies the study lists: about ${n(a.solved_tetrahedra)} of these tetrahedra.`,
  ko:`구조는 스터디가 나열한 바디에서 풉니다: 이 가운데 사면체 약 ${nk(a.solved_tetrahedra)}개.`};
}
function meshesText(a){
 if(!Array.isArray(a.meshes)||a.meshes.length<2)return null;
 const PART={electric:['electric','전기'],heat:['heat','열'],structure:['structure','구조']};
 const one=(m,ko)=>{
  const parts=(m.parts??[]).map(p=>(PART[p]??[p,p])[ko?1:0]).join(ko?'·':' and ');
  const tol=Number.isFinite(m.curve_tolerance_mm)?(ko?`, 곡선 허용 오차 ${m.curve_tolerance_mm} mm`:`, curve tolerance ${m.curve_tolerance_mm} mm`):'';
  return ko?`${parts} h ${m.h_mm} mm${tol}: 사면체 약 ${nk(m.tetrahedra)}개, 절점 ${nk(m.nodes)}개`
   :`${parts} h ${m.h_mm} mm${tol}: about ${n(m.tetrahedra)} tetrahedra and ${n(m.nodes)} nodes`;
 };
 return {en:`The size is the largest of ${a.meshes.length} meshes: ${a.meshes.map(m=>one(m,false)).join('; ')}.`,
  ko:`크기는 메시 ${a.meshes.length}개 가운데 가장 큰 것입니다: ${a.meshes.map(m=>one(m,true)).join('; ')}.`};
}
/**
 * The advisory memory of an estimate (cad_document_v14.md section 9, the server's `memory_advice_mb` after
 * `memory_mb`, a run's and each sweep point's), {en, ko}, or null when it is not above `memory_mb`: the memory
 * the solve may reach by the per-path and coupled terms. It is advice only; the refusal before solving uses
 * `memory_mb`. A run's answer with `memory_iterative_mb` and `memory_factor_mb` (cad_document_v16.md section 15.6)
 * is worded by path: the iteration's figure is the expected use when the iteration is accepted; the factorization's
 * is an estimate, or, when it equals the memory limit, a cap the real use can stay well below (a part of 215,000
 * second-order unknowns used 1.7 GB under a cap of 8,192 MB). `memory_advice_mb`, the larger of the two, is then not
 * shown as a use.
 */
function adviceText(a){
 const pts=Array.isArray(a.points)?a.points.filter(p=>p?.ok!==false):null;
 const items=pts??[a];
 const over=items.filter(p=>Number.isFinite(p?.memory_advice_mb)&&Number.isFinite(p?.memory_mb)&&p.memory_advice_mb>p.memory_mb);
 if(!over.length)return null;
 const most=Math.max(...over.map(p=>p.memory_advice_mb));
 const it=a.memory_iterative_mb,fa=a.memory_factor_mb,limit=a.limits?.memory_mb;
 if(!pts&&Number.isFinite(it)&&Number.isFinite(fa)){
  const cap=Number.isFinite(limit)&&fa>=limit;
  const factored=cap?{en:`if it is factored instead, up to ${n(limit)} MB if it factors within the limit, and often much less`,
    ko:`대신 인수분해하면 한도 안에서 인수분해될 때 ${nk(limit)} MB까지이며, 흔히 그보다 훨씬 적습니다`}
   :{en:`if it is factored instead, about ${n(fa)} MB`,ko:`대신 인수분해하면 약 ${nk(fa)} MB입니다`};
  return {en:`While solving it should use about ${n(it)} MB when its iteration is accepted; ${factored.en} (advice only; the run is refused on the ${n(a.memory_mb)} MB above).`,
   ko:`풀이 중에는 반복이 받아들여지면 약 ${nk(it)} MB를 쓸 것입니다. ${factored.ko}(참고용이며, 거부는 위의 ${nk(a.memory_mb)} MB로 합니다).`};
 }
 return pts
  ?{en:`While solving, a point may use up to about ${n(most)} MB (advice only; each point is refused on the figure above).`,
   ko:`풀이 중에는 점 하나가 약 ${nk(most)} MB까지 쓸 수 있습니다(참고용이며, 거부는 위 수치로 합니다).`}
  :{en:`While solving it may use up to about ${n(most)} MB (advice only; the run is refused on the ${n(a.memory_mb)} MB above).`,
   ko:`풀이 중에는 약 ${nk(most)} MB까지 쓸 수 있습니다(참고용이며, 거부는 위의 ${nk(a.memory_mb)} MB로 합니다).`};
}
function estimateBase(a){
 const b=estimateBaseOnly(a);
 if(!b?.counted)return b;
 return {en:`${b.en} ${b.counted.en}`,ko:`${b.ko} ${b.counted.ko}`};
}
function estimateBaseOnly(a){
 const lim=a.limits??{},limits=Number.isFinite(lim.tetrahedra)?{en:` (limits ${n(lim.tetrahedra)} tetrahedra, ${n(lim.memory_mb)} MB, ${n(lim.time_s)} s)`,ko:`(한도 사면체 ${nk(lim.tetrahedra)}개, ${nk(lim.memory_mb)} MB, ${nk(lim.time_s)}초)`}:{en:'',ko:''};
 if(Array.isArray(a.points)&&a.points.length){
  const max=k=>Math.max(...a.points.map(p=>p[k]).filter(Number.isFinite));
  return {en:`${a.points.length} points: at most about ${n(max('tetrahedra'))} tetrahedra and ${n(max('memory_mb'))} MB a point, about ${n(a.time_s)} s in all${limits.en}.`,
   ko:`점 ${a.points.length}개: 점마다 많아야 사면체 약 ${nk(max('tetrahedra'))}개, ${nk(max('memory_mb'))} MB, 모두 약 ${nk(a.time_s)}초${limits.ko}.`};
 }
 if(!Number.isFinite(a.tetrahedra))return null;
 // cad_document_v12.md section 8: before meshing the counts, memory and time are taken from a multiple of the expected
 // tetrahedra (1.86; 1.2 for the time and a first-order structure's memory, version 16 section 21.2), an allowance so
 // that a run is not refused late; read as a forecast they overstate a run, so they are worded as upper figures
 return {en:`Up to about ${n(a.tetrahedra)} tetrahedra, ${n(a.nodes)} nodes, ${n(a.memory_mb)} MB and ${n(a.time_s)} s${limits.en}. These are upper figures, set so that a run is not refused late; a run usually needs less.`,
  ko:`많아야 사면체 약 ${nk(a.tetrahedra)}개, 절점 ${nk(a.nodes)}개, ${nk(a.memory_mb)} MB, ${nk(a.time_s)}초${limits.ko}. 실행이 늦게 거부되지 않도록 넉넉히 잡은 수치이며, 실제 실행은 대개 이보다 적게 듭니다.`,
  ...countedText(a)};
}
/** cad_document_v16.md section 21.2: the count the figures scale, from the answer's `counted` and `margin`, as one
 * more sentence (`counted_en`, `counted_ko`, joined by estimateBase's caller), or nothing for an older answer. */
function countedText(a){
 const ok=x=>Number.isFinite(x)&&x>0;
 if(!ok(a?.counted)||!ok(a?.margin))return {};
 const m=String(Number(Number(a.margin).toPrecision(6)));
 // the time, and a first-order structure's memory, are for another multiple where the answer names one
 if(ok(a.time_margin)){
  const f=x=>String(Number(Number(x).toPrecision(6))),own=ok(a.memory_margin);
  return {counted:{en:`The tetrahedra${own?' and nodes':', nodes and memory'} are ${m} times the count before meshing, about ${n(a.counted)} tetrahedra (the safety factor); the time is for ${f(a.time_margin)} times it${own?`, the memory for ${f(a.memory_margin)}`:''}.`,
   ko:`메시 전에 센 사면체 약 ${nk(a.counted)}개에 안전 배수를 곱한 수치입니다: 사면체와 절점${own?'':', 메모리'}에는 ${m}, 시간에는 ${f(a.time_margin)}${own?`, 메모리에는 ${f(a.memory_margin)}`:''}.`}};
 }
 return {counted:{en:`They are ${m} times the count before meshing, about ${n(a.counted)} tetrahedra (the safety factor).`,
  ko:`메시 전에 센 사면체 약 ${nk(a.counted)}개에 안전 배수 ${m}을 곱한 수치입니다.`}};
}
/** A mesh made at the run's settings beside the estimate (batch 13, topic F): this model's mesh and its count,
 * which the run meshes the same way; null without one. The estimate's figures, and what they refuse, are unchanged. */
export function meshCountText(stats){
 if(!Number.isFinite(stats?.tetrahedra))return null;
 return {en:`This model's mesh at these settings has ${n(stats.tetrahedra)} tetrahedra${Number.isFinite(stats.nodes)?` and ${n(stats.nodes)} nodes`:''} (Generate tetrahedra); a run meshes it the same way. The figures above, and what they refuse, are the estimate's.`,
  ko:`이 설정에서 이 모델의 메시는 사면체 ${nk(stats.tetrahedra)}개${Number.isFinite(stats.nodes)?`, 절점 ${nk(stats.nodes)}개`:''}입니다(사면체 메시 생성). 실행도 같은 방식으로 메시를 만듭니다. 위의 수치와 그에 따른 거부는 추정에서 나온 것입니다.`};
}
/**
 * The time warning of an estimate (cad_document_v14.md section 9, "Time warning"), or null: the typical time
 * above the study time limit, `time_s` > `limits.time_s` for a run, or for a sweep any point whose `time_s`
 * is above it (`values`: the sweep's values, one per point; `transient`: the count is per time step). {key: 'time_over_limit', params: {time_s,
 * limit_s} plus `iterations` (a coupled study's typical count) and `points` (a sweep's values concerned),
 * en, ko}. It names the time and the limit and suggests a coarser mesh; it never stops a run from starting,
 * and a worst-case time above the limit gives none. The route's `warning` ({key, params}), when the answer
 * has one, is used as given; an answer without it gets the same rule from its numbers.
 */
export function estimateWarning(a,{values=null,transient=false}={}){
 // the estimate route's own warning (f39970756): its key and params, worded here
 const w=a?.warning;
 if(w&&typeof w==='object'){
  if(w.key!=='time_over_limit'||!Number.isFinite(w.params?.time_s)||!Number.isFinite(w.params?.limit_s))return null;
  return {key:w.key,params:w.params,...timeOverLimitText(w.params,{transient})};
 }
 // an answer without `warning` (a server before it): the same rule, from the numbers
 const limit=a?.limits?.time_s;if(!Number.isFinite(limit))return null;
 const typical=(x)=>Number.isFinite(x?.coupling?.iterations)?x.coupling.iterations:null;
 let params;
 if(Array.isArray(a.points)){
  const over=a.points.map((p,k)=>({p,k})).filter(({p})=>p?.ok!==false&&Number.isFinite(p?.time_s)&&p.time_s>limit);
  if(!over.length)return null;
  const its=over.map(({p})=>typical(p)).filter(x=>x!==null);
  params={time_s:Math.max(...over.map(({p})=>p.time_s)),limit_s:limit,...(its.length?{iterations:Math.max(...its)}:{}),
   points:over.map(({k})=>Array.isArray(values)&&k<values.length?values[k]:k+1)};
 }else{
  if(!(Number.isFinite(a.time_s)&&a.time_s>limit))return null;
  params={time_s:a.time_s,limit_s:limit,...(typical(a)!==null?{iterations:typical(a)}:{})};
 }
 return {key:'time_over_limit',params,...timeOverLimitText(params,{transient})};
}
/** The words of the time_over_limit warning from its parameters, {en, ko} (`transient`: the count is per time step). */
export function timeOverLimitText({time_s,limit_s,iterations,points},{transient=false}={}){
 const it=Number.isFinite(iterations),pts=Array.isArray(points)&&points.length;
 const list=pts?points.map(String).join(', '):'';
 const many=pts&&points.length>1;
 // a coupled study's time is for its typical iteration count (cad_document_v14.md section 9); any other time is, as
 // the estimate's first sentence says, an upper figure
 const head=it?{en:`typical time, about ${n(time_s)} s${many?' at most':''} (${iterations} iterations${transient?' per time step':''})`,
   ko:`보통 시간 약 ${nk(time_s)}초(${[...(many?['가장 긴 점']:[]),`${transient?'시간 단계마다 ':''}반복 ${iterations}회 기준`].join(', ')})가`}
  :{en:`time, up to about ${n(time_s)} s${many?' at the longest point':''}`,ko:`시간은 많아야 약 ${nk(time_s)}초${many?'(가장 긴 점)':''}로,`};
 return {
  en:`${pts?`At ${points.length===1?'point':'points'} ${list}, the`:'The'} ${head.en}, is over the study time limit of ${n(limit_s)} s. A coarser mesh shortens it. The run can still be started; it stops at the limit.`,
  ko:`${pts?`점 ${list}에서 `:''}${head.ko} 연구 시간 한도 ${nk(limit_s)}초를 넘습니다. 메시를 더 성기게 하면 줄어듭니다. 실행은 그대로 시작할 수 있으며, 한도에 이르면 멈춥니다.`
 };
}
/** Ask the estimate route for a run of `doc` (study or null) at the settings: {words}, with `warning` when the
 * typical time is over the limit (estimateWarning), or {refusal, words}. For a structural or thermo-structural
 * study at element_order 2 (cad_document_v16.md section 15.6) the route is asked again for the same study at first
 * order (firstOrderDocument): `first` is that answer or refusal, its figures are added to the words
 * (firstOrderText), and `offerFirstOrder` is true when the second-order run is refused for a limit
 * (CAD_MESH_LIMIT) and the first-order one is not. Every figure is the route's; none is worked out here. */
export const CAD_ESTIMATE_SIZES='/api/model3d/cad/estimate-sizes';
/** The share of the smaller size's tetrahedra under which the larger size counts as fewer: within it the curved
 * surfaces, not the size, set the mesh (the coordinator's decision of 2026-12-23: the button never suggests a size
 * from the estimate's direction alone). */
export const SIZE_GAIN=0.9;
const mm=x=>Number(x).toLocaleString('en-US',{maximumFractionDigits:3});
/**
 * The verdict of an estimate at two sizes, [{h_mm, answer?, refusal?}] with the smaller size first: {key, en, ko,
 * h_mm?}. 'fewer' (the larger size's tetrahedra under SIZE_GAIN of the smaller's: h_mm is the larger size, which the
 * page may offer), 'curved' (within it, or more), 'refused' (a size refused, so nothing is compared), or null.
 */
export function sizesVerdict(list){
 if(!Array.isArray(list)||list.length<2)return null;
 const [a,b]=list;
 if(a.refusal||b.refusal){const r=b.refusal?b:a;return {key:'refused',en:`At ${mm(r.h_mm)} mm the run is refused, so the sizes are not compared.`,ko:`${mm(r.h_mm)} mm에서는 실행이 거부되므로 크기를 비교하지 않습니다.`};}
 const t1=a.answer?.tetrahedra,t2=b.answer?.tetrahedra;
 if(!Number.isFinite(t1)||!Number.isFinite(t2)||t1<=0)return null;
 if(t2>=SIZE_GAIN*t1)return {key:'curved',en:`The curved surfaces set the mesh here; a larger size changes little (about ${n(t2)} tetrahedra at ${mm(b.h_mm)} mm against ${n(t1)} at ${mm(a.h_mm)} mm).`,
  ko:`여기서는 휘어진 면이 메시를 정하므로 크기를 키워도 거의 줄지 않습니다(${mm(b.h_mm)} mm에서 사면체 약 ${nk(t2)}개, ${mm(a.h_mm)} mm에서 ${nk(t1)}개).`};
 const fewer=Math.round(100*(1-t2/t1));
 return {key:'fewer',h_mm:b.h_mm,en:`At ${mm(b.h_mm)} mm the run would have about ${n(t2)} tetrahedra, ${fewer} % fewer than the ${n(t1)} at ${mm(a.h_mm)} mm.`,
  ko:`${mm(b.h_mm)} mm에서는 사면체가 약 ${nk(t2)}개로, ${mm(a.h_mm)} mm의 ${nk(t1)}개보다 ${fewer} % 적습니다.`};
}
/** One size's line, {en, ko}: its tetrahedra and time, or its refusal in words. */
export function sizeLine(entry,doc=null,study=null){
 if(entry.refusal){const w=cadRefusal(entry.refusal,doc,{study})??{en:entry.refusal.code,ko:entry.refusal.code};return {en:`${mm(entry.h_mm)} mm: ${w.en}`,ko:`${mm(entry.h_mm)} mm: ${w.ko}`};}
 const a=entry.answer;
 return {en:`${mm(entry.h_mm)} mm: about ${n(a.tetrahedra)} tetrahedra and ${n(a.time_s)} s.`,ko:`${mm(entry.h_mm)} mm: 사면체 약 ${nk(a.tetrahedra)}개, ${nk(a.time_s)}초.`};
}
/**
 * The estimate at `sizes` (two, the smaller first) in one request: {sizes: [{h_mm, answer?, refusal?}], verdict} or
 * {refusal} when the whole request is refused (the worker busy, missing or stopped, or Stop).
 */
export async function estimateCadSizes({post,doc,study=null,settings,sizes}){
 const {h_mm:_,...rest}=settings??{};
 try{
  const a=await post(CAD_ESTIMATE_SIZES,{doc,...(study?{study:study.id??study}:{}),...rest,h_list:sizes});
  if(a?.code){const r={code:a.code,params:a.params??{},path:a.path??null};return {refusal:r,words:cadRefusal(r,doc,{study})??{en:a.refused??a.code,ko:a.refused??a.code}};}
  const list=(a?.sizes??[]).map(x=>x.ok?{h_mm:x.h_mm,answer:x}:{h_mm:x.h_mm,refusal:{code:x.code,params:x.params??{},path:x.path??null}});
  return {sizes:list,verdict:sizesVerdict(list)};
 }catch(e){
  const r={code:e.code??e.body?.code,params:e.params??e.body?.params??{},path:e.path??e.body?.path??null};
  return {refusal:r,words:cadRefusal(r,doc,{study})??{en:String(e.message??e),ko:String(e.message??e)}};
 }
}
export async function estimateCadRun({post,doc,study=null,settings}){
 const st=study&&typeof study==='object'?study:(doc?.studies??[]).find(x=>x.id===study);
 const main=await estimateOnce({post,doc,study,settings,st});
 // a stopped estimate asks nothing more (version 16 section 29.2: Stop starts no run and chooses nothing)
 if(!isSecondOrderStudy(doc,st)||main.refusal?.code==='CAD_CANCELLED')return main;
 const first=await estimateOnce({post,doc:firstOrderDocument(doc,st.id),study:st.id,settings,st:{...st,element_order:undefined}});
 const words=firstOrderText(first);
 return {...main,words:words?{en:`${main.words.en} ${words.en}`,ko:`${main.words.ko} ${words.ko}`}:main.words,first,
  offerFirstOrder:main.refusal?.code==='CAD_MESH_LIMIT'&&!first.refusal};
}
async function estimateOnce({post,doc,study,settings,st}){
 try{
  const a=await post(CAD_ESTIMATE,{doc,...(study?{study:study.id??study}:{}),...settings});
  // the refusal the run would give before meshing comes as an answer with a code, as the runs route answers
  if(a?.code){const r={code:a.code,params:a.params??{},path:a.path??null};return {refusal:r,words:cadRefusal(r,doc,{study:st??study})??{en:a.refused??a.code,ko:a.refused??a.code}};}
  const transient=st?.kind==='transient_heat'||!!st?.time||!!(doc?.studies??[]).find(x=>x.id===st?.heat)?.time;
  const warning=estimateWarning(a,{values:st?.kind==='sweep'&&Array.isArray(st.values)?st.values:null,transient});
  return {answer:a,words:estimateText(a,{transient}),...(warning?{warning}:{})};
 }catch(e){
  const r={code:e.code??e.body?.code,params:e.params??e.body?.params??{},path:e.path??e.body?.path??null};
  return {refusal:r,words:cadRefusal(r,doc,{study:st??study})??{en:String(e.message??e),ko:String(e.message??e)}};
 }
}
/** Whether `study` of `doc` is a structural or thermo-structural study at element_order 2 (version 16 section 15.1). */
export function isSecondOrderStudy(doc,study){
 return doc?.version>=16&&['structural','thermo_structural'].includes(study?.kind)&&study.element_order===2;
}
/** `doc` with study `id` at first order: its `element_order` and `element_shape` left out (version 16 sections 15.1
 * and 17.1), every other key as it is. The document the estimate route is asked about; it is not applied. */
export function firstOrderDocument(doc,id){
 return {...doc,studies:doc.studies.map(s=>{if(s.id!==id)return s;const {element_order,element_shape,...rest}=s;return rest;})};
}
/** The first-order figures beside a second-order estimate, {en, ko}, or null without them: the route's memory and
 * time for the same study at first order, or that the first-order run would be refused too. */
export function firstOrderText(first){
 if(first?.refusal)return {en:'At first order it would be refused too.',ko:'1차로도 거부됩니다.'};
 const a=first?.answer;
 if(!Number.isFinite(a?.memory_mb)||!Number.isFinite(a?.time_s))return null;
 return {en:`At first order: about ${n(a.memory_mb)} MB and ${n(a.time_s)} s.`,ko:`1차이면 약 ${nk(a.memory_mb)} MB, ${nk(a.time_s)}초입니다.`};
}


/** A run's measured cost (cad_document_v12.md section 10), {en, ko}: "Took 4.2 s, at most 310 MB", or null without it. */
export function measuredText(record){
 const m=record?.measured;if(!m||!Number.isFinite(m.elapsed_s))return null;
 const s=Number(m.elapsed_s.toPrecision(3)),mb=Number.isFinite(m.max_rss_mb)?Math.round(m.max_rss_mb):null;
 return {en:`Took ${s} s${mb===null?'':`, at most ${mb.toLocaleString('en-US')} MB`}`,ko:`${s}초 걸림${mb===null?'':`, 최대 ${mb.toLocaleString('ko-KR')} MB`}`};
}
