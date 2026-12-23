// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Which CAD worker Studio would run (GET /api/model3d/cad/worker, stage 8): found or not and where it comes from, in
// Studio's lookup order (OPENPHYSICS_CAD_WORKER, then the installed openphysics-cad-worker wheel, then
// openphysics-cad-worker on PATH), the wheel's and simcase's versions, and the protocols and kernel revision a reply
// must carry. The route never runs the worker and never gives its path. The words here go beside a missing or
// mismatched worker's refusal and under Installed physics.

export const WORKER_INFO_ROUTE='/api/model3d/cad/worker';
const SOURCES=['variable','wheel','path'];
const text=v=>v===null||typeof v==='string';

/** The route's reply, read strictly: {found, source, wheel_version, simcase_version, protocol, step_protocol,
 * kernel_commit}, or null for any other shape. */
export function readWorkerInfo(r){
 if(!r||r.ok!==true||typeof r.found!=='boolean'||!(r.source===null||SOURCES.includes(r.source))||r.found!==(r.source!==null)
    ||!text(r.wheel_version)||!text(r.simcase_version)||!Number.isInteger(r.protocol)||!Number.isInteger(r.step_protocol)
    ||typeof r.kernel_commit!=='string')return null;
 const {found,source,wheel_version,simcase_version,protocol,step_protocol,kernel_commit}=r;
 return {found,source,wheel_version,simcase_version,protocol,step_protocol,kernel_commit};
}

/** Where the worker Studio runs comes from, one sentence {en, ko}; with none found, where Studio looked. */
export function workerWhere(info){
 switch(info?.source){
  case 'variable':return {en:'The worker Studio runs is the one OPENPHYSICS_CAD_WORKER names.',
   ko:'Studio가 실행하는 작업기는 OPENPHYSICS_CAD_WORKER가 가리키는 것입니다.'};
  case 'wheel':return {en:`The worker Studio runs is the installed openphysics-cad-worker wheel's${info.wheel_version?`, version ${info.wheel_version}`:''}.`,
   ko:`Studio가 실행하는 작업기는 설치된 openphysics-cad-worker 휠의 것입니다${info.wheel_version?`(버전 ${info.wheel_version})`:''}.`};
  case 'path':return {en:'The worker Studio runs is openphysics-cad-worker on PATH.',
   ko:'Studio가 실행하는 작업기는 PATH에 있는 openphysics-cad-worker입니다.'};
  default:return {en:'Studio looked for OPENPHYSICS_CAD_WORKER, then the openphysics-cad-worker wheel, then openphysics-cad-worker on PATH, and found none.',
   ko:'Studio는 OPENPHYSICS_CAD_WORKER, openphysics-cad-worker 휠, PATH의 openphysics-cad-worker 순서로 찾았고 아무것도 찾지 못했습니다.'};
 }
}

/** The one case worth a warning, {en, ko} or null: the worker comes from the wheel and the wheel is another release
 * than simcase's (Studio still runs it while its replies carry the protocol and kernel it needs). With the worker
 * from the variable or PATH, the wheel's version says nothing about the worker run. */
export function workerMismatch(info){
 if(info?.source!=='wheel'||!info.wheel_version||!info.simcase_version||info.wheel_version===info.simcase_version)return null;
 return {en:`The CAD worker wheel is version ${info.wheel_version} and Studio (simcase) is version ${info.simcase_version}; install the wheel built from the same commit (tools/studio_cad/build_wheel.py).`,
  ko:`CAD 작업기 휠은 버전 ${info.wheel_version}이고 Studio(simcase)는 버전 ${info.simcase_version}입니다. 같은 커밋으로 지은 휠을 설치하세요(tools/studio_cad/build_wheel.py).`};
}

/** The line under Installed physics, {en, ko}: where the worker comes from, what a reply must carry, and the
 * versions; the mismatch warning follows it as its own line (workerMismatch). */
export function workerInfoLine(info){
 const w=workerWhere(info),k=info.kernel_commit.slice(0,12);
 const wheel=info.wheel_version?{en:`worker wheel ${info.wheel_version}`,ko:`작업기 휠 ${info.wheel_version}`}:{en:'no worker wheel installed',ko:'작업기 휠 없음'};
 return {en:`CAD worker: ${w.en} Its replies must carry protocol ${info.protocol}, STEP protocol ${info.step_protocol} and kernel ${k}; simcase ${info.simcase_version??'unknown'}, ${wheel.en}.`,
  ko:`CAD 작업기: ${w.ko} 답에는 프로토콜 ${info.protocol}, STEP 프로토콜 ${info.step_protocol}, 커널 ${k}이(가) 있어야 합니다. simcase ${info.simcase_version??'알 수 없음'}, ${wheel.ko}.`};
}

/** Whether a reply is the refusal of a missing or mismatched worker, to which the worker's whereabouts are added. */
export const isWorkerRefusal=r=>r?.ok===false&&((r.code==='CAD_WORKER'&&r.params?.reason==='missing')
 ||(r.code==='CAD_VERSION'&&(r.params?.reason==='worker'||r.params?.reason==='worker_feature')));

/** The reply with `params.worker` (readWorkerInfo's) added when it is a worker refusal and the route answers;
 * otherwise the reply as it was. get(url) makes the GET request. */
export async function withWorkerInfo(reply,get){
 if(!isWorkerRefusal(reply))return reply;
 let info=null;
 try{info=readWorkerInfo(await get(WORKER_INFO_ROUTE));}catch{info=null;}
 return info?{...reply,params:{...reply.params,worker:info}}:reply;
}
