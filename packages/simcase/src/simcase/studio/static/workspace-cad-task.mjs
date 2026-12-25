// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Long CAD requests (stage 8): what the page shows while the CAD worker works. Four routes wait on the worker in one
// request: a replay, a file's solid list, a STEP export and a mesh (whose faces the worker prepares first). Each
// can take tens of seconds on a large file. A request that has not answered within SHOW_AFTER_MS is shown in a
// status bar with what it is doing, the seconds it has taken and the longest it may take for this document (the
// server's limits, which this module does not change), and a Stop button. Each request carries an id in the
// X-CAD-Task header; Stop asks the server to end that request's worker (POST /api/model3d/cad/tasks/{id}/cancel),
// then ends the wait: the caller gets a CAD_CANCELLED error and, as for any refused request, changes nothing.

import {withWorkerInfo} from './workspace-cad-worker-info.mjs';

export const SHOW_AFTER_MS=800;
const MIB=1024*1024;
/** The server's limits (cad_replay.py and cad_mesh.py): the worker 60 s plus 3 s per MiB of file text; its
 * replay for meshing the same, then meshing itself at most 180 s. */
export const WORKER_BASE_S=60,PLC_BASE_S=60,PER_MIB_S=3,MESHING_S=180;
/** cad_heat.run: the steady heat's solve child, after the replay and the meshing, at most this many seconds. */
export const HEAT_SOLVE_S=180;
/** cad_mesh.SEARCH_S (version 16 section 21.4): a count over the limit may start another size within this many seconds
 * of the request, so the count's longest wait is one replay's limit plus it. */
export const SEARCH_S=20;

const ROUTES={
 '/api/model3d/cad/replay':'replay','/api/model3d/cad/step-list':'list','/api/model3d/cad/step-export':'export','/api/model3d/cad/mesh':'mesh',
 '/api/model3d/cad/estimate-sizes':'sizes','/api/model3d/cad/count':'count','/api/model3d/cad/heat':'heat',
 // version 16 section 29.2: the estimate a first structural run asks for itself, with Stop
 '/api/model3d/cad/estimate':'estimate'};
/** The kind of a CAD request that waits on the worker ('replay' | 'list' | 'export' | 'mesh' | 'sizes' | 'count' |
 * 'heat' | 'estimate'), or null. */
export const cadTaskKind=url=>ROUTES[String(url).split('?')[0]]??null;

const utf8=s=>new TextEncoder().encode(s).length;
/** The bytes of file text a request carries: the document's files, or the listed file's own text. */
export function cadTaskBytes(body){
 if(typeof body?.text==='string')return utf8(body.text);
 return (Array.isArray(body?.doc?.files)?body.doc.files:[]).reduce((a,f)=>a+(typeof f?.text==='string'?utf8(f.text):0),0);
}
/** The longest the server lets a request of this kind wait on the worker, to the nearest second. */
export function cadTaskLimit(kind,bytes){
 const mib=PER_MIB_S*bytes/MIB;
 return Math.round(kind==='mesh'?PLC_BASE_S+mib+MESHING_S:kind==='heat'?PLC_BASE_S+mib+MESHING_S+HEAT_SOLVE_S
  :kind==='count'||kind==='estimate'?WORKER_BASE_S+mib+SEARCH_S:WORKER_BASE_S+mib);
}

/** What a request is doing, {en, ko}. */
export function cadTaskWords(kind,body){
 const name=typeof body?.name==='string'&&body.name?body.name:null;
 switch(kind){
  case 'list':return name?{en:`Reading ${name}`,ko:`${name} 읽는 중`}:{en:'Reading the file',ko:'파일 읽는 중'};
  case 'export':return {en:'Writing the STEP file',ko:'STEP 파일 쓰는 중'};
  case 'mesh':return {en:'Preparing the faces and meshing',ko:'면을 준비하고 메시를 만드는 중'};
  case 'sizes':return {en:'Estimating at two sizes',ko:'두 크기로 추정하는 중'};
  case 'count':return {en:'Counting the tetrahedra',ko:'사면체를 세는 중'};
  case 'estimate':return {en:'Estimating the run',ko:'실행을 추정하는 중'};
  // the walk of batch 13: the steady heat run waited about 30 s with only "Solving…" on its button
  case 'heat':return {en:'Meshing and solving the steady heat',ko:'정상 열해석의 메시를 만들고 푸는 중'};
  default:return {en:'Rebuilding the model',ko:'모델을 다시 만드는 중'};
 }
}
/** The status line of a running request: what it does, its seconds so far, and its limit. */
export function cadTaskLine(kind,body,elapsed_s,limit_s){
 const w=cadTaskWords(kind,body),s=Math.floor(elapsed_s);
 return {en:`${w.en}… ${s} s (the CAD worker may take up to ${limit_s} s for this ${kind==='list'?'file':'model'}).`,
  ko:`${w.ko}… ${s} s (CAD 작업기는 이 ${kind==='list'?'파일':'모델'}에 ${limit_s} s까지 걸릴 수 있습니다).`};
}

/** The error a stopped request ends with: code CAD_CANCELLED, params {kind, limit_s, elapsed_s, stopped} (stopped:
 * whether the server says it ended the worker; false when it had nothing running or could not be asked). */
export function cancelledError(kind,limit_s,elapsed_s,stopped=false){
 return Object.assign(new Error('Stopped waiting for the CAD worker.'),{code:'CAD_CANCELLED',params:{kind,limit_s,elapsed_s:Math.floor(elapsed_s),stopped:stopped===true}});
}
/** The route that ends the worker of the request sent with X-CAD-Task: id. */
export const cancelRoute=id=>`/api/model3d/cad/tasks/${encodeURIComponent(id)}/cancel`;
const newId=()=>globalThis.crypto?.randomUUID?.()??Array.from({length:4},()=>Math.random().toString(16).slice(2,10)).join('-');

/**
 * The running CAD requests of a page and their status bar. send(method, url, body, {signal}) makes the request;
 * word(en, ko) picks the language; host is the element the bar goes in (document.body by default). Returns
 * {request(url, body), running(), stop()}: request is send's POST, shown and stoppable when it is a CAD request
 * that waits on the worker (send(method, url, body, {signal, headers})); a missing or mismatched worker's refusal
 * gets params.worker from GET /api/model3d/cad/worker (send('GET', url)); stop() asks the server to end every one
 * shown, then ends their waits.
 */
/** How many replies of replays the page keeps, by their exact request: an edit that carries conditions across
 * replays the edited document without its conditions and then the result; with no condition to carry the two
 * requests are the same, and a previewed edit asked the same once more before Apply. The key is the request text
 * alone: a page left open while the server restarts with another worker shows the older worker's rebuild of a kept
 * document until an edit asks a new one (meshes, counts and runs always go to the server). */
export const REPLAY_MEMO=3;

export function createCadTasks({send,word,host=null,now=()=>performance.now(),every=(f,ms)=>setInterval(f,ms),clear=id=>clearInterval(id),later=(f,ms)=>setTimeout(f,ms),cancelLater=id=>clearTimeout(id)}){
 const tasks=new Set();let bar=null,tick=null;
 // the last REPLAY_MEMO accepted replies of replays, by request text (the worker answers the same request the
 // same way); a refused or stopped replay is not kept. Each caller gets its own copy.
 const memo=new Map();
 const ensure=()=>{
  if(bar?.isConnected)return bar;
  bar=document.createElement('div');bar.id='cad-task';bar.className='cad-task';bar.setAttribute('role','status');bar.hidden=true;
  const text=document.createElement('span');text.id='cad-task-text';
  const stop=document.createElement('button');stop.type='button';stop.id='cad-task-stop';stop.onclick=()=>api.stop();
  bar.append(text,' ',stop);(host??document.body).append(bar);return bar;
 };
 const shown=()=>[...tasks].filter(t=>t.shown&&!t.stopped);
 const draw=()=>{
  const list=shown();
  if(!list.length){if(bar)bar.hidden=true;if(tick!==null){clear(tick);tick=null;}return;}
  ensure();bar.hidden=false;
  // the latest request is the one the user is waiting on; more than one is counted
  const t=list.at(-1),line=cadTaskLine(t.kind,t.body,(now()-t.started)/1000,t.limit);
  bar.querySelector('#cad-task-text').textContent=word(line.en,line.ko)+(list.length>1?word(` ${list.length} CAD requests are running.`,` CAD 요청 ${list.length}개가 진행 중입니다.`):'');
  bar.querySelector('#cad-task-stop').textContent=word('Stop','멈추기');
  if(tick===null)tick=every(draw,1000);
 };
 const api={
  async request(url,body){
   const kind=cadTaskKind(url),get=u=>send('GET',u);
   // a missing or mismatched worker's refusal gets where Studio found the worker, or looked (params.worker)
   if(!kind)return withWorkerInfo(await send('POST',url,body),get);
   const key=kind==='replay'?JSON.stringify(body):null;
   if(key!==null&&memo.has(key)){const kept=memo.get(key);memo.delete(key);memo.set(key,kept);return structuredClone(kept);}
   const controller=new AbortController(),t={id:newId(),kind,body,limit:cadTaskLimit(kind,cadTaskBytes(body)),started:now(),shown:false,controller,stopped:false,ended:false};
   tasks.add(t);
   const timer=later(()=>{t.shown=true;draw();},SHOW_AFTER_MS);
   try{
    const reply=await send('POST',url,body,{signal:controller.signal,headers:{'X-CAD-Task':t.id}});
    // a request the server ended answers before the cancel route does: wait for Stop to know what it did
    if(t.stopped){await t.stopping;throw cancelledError(kind,t.limit,(now()-t.started)/1000,t.ended);}
    // a worker timeout: the limit it reached, so that the refusal can say it (the server gives only the reason)
    if(reply&&reply.ok===false&&reply.code==='CAD_WORKER'&&reply.params?.reason==='timeout')
     return {...reply,params:{...reply.params,limit_s:t.limit,kind}};
    const answer=await withWorkerInfo(reply,get);
    if(key!==null&&answer?.ok===true){memo.set(key,structuredClone(answer));while(memo.size>REPLAY_MEMO)memo.delete(memo.keys().next().value);}
    return answer;
   }catch(e){
    if(t.stopped||e?.name==='AbortError'){await t.stopping;throw cancelledError(kind,t.limit,(now()-t.started)/1000,t.ended);}
    throw e;
   }finally{cancelLater(timer);tasks.delete(t);draw();}
  },
  running:()=>shown().map(t=>({kind:t.kind,limit_s:t.limit,elapsed_s:(now()-t.started)/1000})),
  // ask the server to end each shown request's worker, then end the waits (whatever the server answers)
  async stop(){
   const list=shown();for(const t of list)t.stopped=true;draw();
   for(const t of list)t.stopping=(async()=>{
    try{t.ended=(await send('POST',cancelRoute(t.id),{}))?.stopped===true;}catch{t.ended=false;}
    t.controller.abort();
   })();
   await Promise.all(list.map(t=>t.stopping));
  }
 };
 return api;
}
