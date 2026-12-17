// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a run reused and what it recomputed (cad_stage7d2.md sections 5 and 6), from the record's
// `measured.reuse`, shown beside the run's time: a summary line, then a closed list of the stages taken
// from kept entries (with the time each took when it was computed) and of those computed in this run
// (with the reason), and a way to run the study again with nothing reused. A sweep's points carry their
// own reuse (`measured.points[i].reuse`); the sweep's own measured has none. Like the rest of `measured`,
// none of it is part of what the record means.
import {cadText} from './workspace-cad-ko.mjs';
import {cadMeasuredReuse} from './workspace-cad-heat-record.mjs';
import {partsText,transferRows} from './workspace-cad-transfers.mjs';

const STAGE={geometry:['geometry','형상'],mesh:['mesh','메시'],solve:['solve','풀이'],transfer:['transfer','전달'],factorization:['factorization','분해']};
const UNIT={electric:['electric','전기'],heat:['heat','열'],structure:['structure','구조'],coupled:['coupled loop','연성 반복']};
/** The reasons a stage was recomputed (section 5), {en, ko}. */
export const REUSE_REASONS=Object.freeze({
 no_entry:{en:'nothing kept with this key (first run, a changed input, or dropped)',ko:'보관된 결과 없음 (첫 실행, 바뀐 입력, 또는 버려짐)'},
 upstream:{en:'a stage it depends on was recomputed',ko:'앞 단계를 다시 계산함'},
 check_failed:{en:'the kept result failed its check',ko:'보관된 결과가 검사를 통과하지 못함'},
 // section 2: a coupled loop and a unit no other unit reads (the run's last) are computed in every run, edited or not
 not_kept:{en:'never kept: computed in every run (the server keeps only results another stage reads)',ko:'보관하지 않음: 매 실행 계산함 (다른 단계가 읽는 결과만 보관)'},
 disabled:{en:'the run was asked to reuse nothing',ko:'재사용하지 않도록 요청한 실행'}});
const secs=s=>String(Number(s.toPrecision(3)));

/** A study record's reuse, or null: none, a sweep (its points carry theirs), or malformed. */
export function recordReuse(record){
 const u=record?.measured?.reuse;
 return u!==undefined&&cadMeasuredReuse(u)?u:null;
}
/** The reuse of each point of a sweep record, by point index (null for a point without one). */
export const sweepPointReuse=record=>(record?.measured?.points??[]).map(p=>p?.reuse!==undefined&&cadMeasuredReuse(p.reuse)?p.reuse:null);

/** Whether a run was asked to reuse nothing (section 6): nothing reused and every stage `disabled`. */
export const isFreshRun=u=>!!u&&u.reused.length===0&&u.recomputed.length>0&&u.recomputed.every(e=>e.reason==='disabled');

/**
 * What a stage is, {en, ko}, named from the record: a mesh by its parts on a run on several meshes
 * (version 15) or the run's mesh, a transfer by its field and meshes, a solve or factorization by its
 * physics part, a part definition by its name.
 */
export function reuseOfText(record,stage,of){
 if(stage==='mesh'){
  const m=record?.meshes;
  if(Array.isArray(m)&&m.length>1&&m[Number(of)]){const p=partsText(m[Number(of)].parts);return {en:`the ${p.en} mesh`,ko:`${p.ko} 메시`};}
  return Number(of)===0?{en:'the run’s mesh',ko:'실행의 메시'}:{en:`mesh ${Number(of)+1}`,ko:`메시 ${Number(of)+1}`};
 }
 if(stage==='transfer'){
  const t=transferRows(record)[Number(of)];
  return t?{en:t.words.en,ko:t.words.ko}:{en:`transfer ${Number(of)+1}`,ko:`전달 ${Number(of)+1}`};
 }
 if(stage==='geometry'){
  const p=(record?.document?.parts??[]).find(x=>x.id===of);
  const n=p?.name??of;return {en:n,ko:n};
 }
 const [en,ko]=UNIT[of]??[of,of];return {en,ko};
}

/**
 * The rows of a reuse: {reused: [{stage, of, words, saved_s}], recomputed: [{stage, of, words, reason,
 * why}]}, words {en, ko} naming the stage ("the heat mesh", "heat solve" / "열 풀이", a transfer by its
 * field and meshes, "geometry of Bracket"), why the reason's words.
 */
export function reuseRows(record,u=recordReuse(record)){
 if(!u)return {reused:[],recomputed:[]};
 const words=e=>{
  const o=reuseOfText(record,e.stage,e.of);
  // a mesh and a transfer are named whole by reuseOfText; a solve or a factorization by its part and stage
  if(e.stage==='mesh'||e.stage==='transfer')return o;
  if(e.stage==='geometry')return {en:`geometry of ${o.en}`,ko:`${o.ko} 형상`};
  const [se,sk]=STAGE[e.stage];return {en:`${o.en} ${se}`,ko:`${o.ko} ${sk}`};
 };
 return {reused:u.reused.map(e=>({stage:e.stage,of:e.of,words:words(e),saved_s:e.saved_s})),
  recomputed:u.recomputed.map(e=>({stage:e.stage,of:e.of,words:words(e),reason:e.reason,why:REUSE_REASONS[e.reason]}))};
}

/**
 * The summary line, {en, ko}, or null without a reuse: "Reused 2 stages (took 91.5 s when computed) ·
 * recomputed 1 stage · computed every run: 1", "Nothing reused · recomputed 3 stages", or for a run asked
 * to reuse nothing "Run with nothing reused, as asked · recomputed 3 stages". The stages never kept (section
 * 2: the run's last unit, a coupled loop) are counted apart, so that an unchanged rerun recomputes nothing;
 * when only they were computed, the line names them alone ("Reused 1 stage (…) · computed every run: 1"),
 * since they were solved again, an edit's change included.
 */
export function reuseSummary(u){
 if(!u)return null;
 const n=u.reused.length,s=u.reused.reduce((a,e)=>a+e.saved_s,0);
 const every=u.recomputed.filter(e=>e.reason==='not_kept').length,m=u.recomputed.length-every;
 const stages=k=>k===1?'1 stage':`${k} stages`;
 const parts=[m>0?{en:`recomputed ${stages(m)}`,ko:`${m}단계 다시 계산`}:every?null:{en:'recomputed nothing',ko:'다시 계산한 것 없음'},
  every?{en:`computed every run: ${every}`,ko:`매 실행 계산: ${every}단계`}:null].filter(Boolean);
 const again={en:parts.map(x=>x.en).join(' · '),ko:parts.map(x=>x.ko).join(' · ')};
 if(isFreshRun(u))return {en:`Run with nothing reused, as asked · ${again.en}`,ko:`요청대로 재사용 없이 실행 · ${again.ko}`};
 if(n===0)return {en:`Nothing reused · ${again.en}`,ko:`재사용 없음 · ${again.ko}`};
 return {en:`Reused ${stages(n)} (took ${secs(s)} s when computed) · ${again.en}`,ko:`${n}단계 재사용 (계산 당시 ${secs(s)}초) · ${again.ko}`};
}

/**
 * Mount the reuse of a study record in `host`: the summary line and a disclosure button (aria-expanded)
 * that shows or hides the two tables. It is a button and not a nested <details>, so a run's own details
 * stay the only <details> of its results. state keeps which runs have their list shown. again (or null)
 * runs the study again with nothing reused; it is offered when the run reused something. Nothing for a
 * record without a reuse.
 */
export function mountReuse(host,record,{word,again=null,state={},u=recordReuse(record)}){
 const line=reuseSummary(u);if(!line)return null;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const box=el('div',{className:'cad-run-reuse',dataset:{fresh:String(isFreshRun(u)),reused:String(u.reused.length)}});
 const p=el('p',{className:'cad-run-reuse-line'});cadText(p,line);box.append(p);
 const rows=reuseRows(record,u);
 const table=(cls,caption,head,body)=>{
  const t=el('table',{className:cls},el('caption',{},caption));
  t.append(el('tr',{},...head.map(h=>el('th',{scope:'col'},h))));
  for(const r of body)t.append(el('tr',{dataset:{stage:r.stage,of:r.of,...r.reason?{reason:r.reason}:{}}},...r.cells.map(c=>el('td',{},c))));
  return t;
 };
 const key=record.run??'run';state.open??={};
 const d=el('div',{className:'cad-run-reuse-details',id:`cad-run-reuse-${key}`});d.hidden=!state.open[key];
 const toggle=el('button',{type:'button',className:'cad-run-reuse-toggle','aria-expanded':String(!d.hidden),'aria-controls':d.id},
  word('What this run reused','이 실행이 재사용한 것'));
 toggle.onclick=()=>{d.hidden=!d.hidden;state.open[key]=!d.hidden;toggle.setAttribute('aria-expanded',String(!d.hidden));};
 if(rows.reused.length)d.append(table('cad-run-reused',word('Taken from an earlier run','이전 실행에서 가져온 것'),
  [word('Stage','단계'),word('Time when computed','계산 당시 시간')],
  rows.reused.map(r=>({...r,cells:[word(r.words.en,r.words.ko),word(`${secs(r.saved_s)} s`,`${secs(r.saved_s)}초`)]}))));
 if(rows.recomputed.length)d.append(table('cad-run-recomputed',word('Computed in this run','이 실행에서 계산한 것'),
  [word('Stage','단계'),word('Why','까닭')],
  rows.recomputed.map(r=>({...r,cells:[word(r.words.en,r.words.ko),word(r.why.en,r.why.ko)]}))));
 if(again&&u.reused.length){
  const b=el('button',{type:'button',className:'cad-run-fresh'},word('Run again with nothing reused','재사용 없이 다시 실행'));
  b.onclick=()=>again();d.append(b);
 }
 box.append(toggle,d);host.append(box);
 return box;
}
