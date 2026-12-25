// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD editing operations and Undo (CAD document version 4 contract, section 7). One user action is
// one entry of the model's Model3dHistory, recorded only after the worker replayed the new document;
// a refused or stale replay records nothing. Each entry has an English and a Korean label, shown on
// the Undo and Redo buttons. Replies are tagged with the document revision they were asked at and a
// reply for any other revision is ignored. The rules are format-agnostic: versions 1 to 4 alike.
import {CAD_REPLAY,cadReplayBody} from './workspace-cad-document.mjs';

// English label → Korean label of every label made here, for the Korean page (workspace-cad-ko.mjs).
const KOREAN=new Map();

/** The label of one history entry: {en, ko}, both nonempty single-line text. */
export function cadLabel(en,ko){
 for(const text of [en,ko])if(typeof text!=='string'||!text.trim()||/[\n\r]/.test(text))throw new Error('A CAD history label needs English and Korean text.');
 KOREAN.set(en,ko);return Object.freeze({en,ko});
}
/** A label {en, ko} with its Korean registered (cadLabel), or as given when it is not a pair of one-line texts. */
export function registered(label){
 const one=t=>typeof t==='string'&&t.trim()!==''&&!/[\n\r]/.test(t);
 return one(label?.en)&&one(label?.ko)&&KOREAN.get(label.en)!==label.ko?cadLabel(label.en,label.ko):label;
}
/** The Korean text of an English label made by cadLabel, or null. */
export const koreanLabel=en=>KOREAN.get(en)??null;

/** The first entry of a history: the document as it was opened. */
export const OPEN_LABEL=cadLabel('Open document','문서 열기');

const DIMENSION_WORDS={width:['width','너비'],height:['height','높이']};
const lengths=doc=>{
 const values=new Map();
 for(const c of doc.commands||[]){
  if(c.op==='sketch')for(const r of c.constraints||[])if(r.kind==='length')values.set(r.id,r.value);
  if(c.op==='set_dimension')values.set(c.target,c.value);
 }
 return values;
};
const depths=doc=>(doc.commands||[]).filter(c=>c.op==='extrude').map(c=>c.id+'='+JSON.stringify(c.depth)).join();
const count=(doc,op)=>(doc.commands||[]).filter(c=>c.op===op).length;
const sketched=doc=>(doc.commands||[]).some(c=>c.op==='sketch');
/** Version 1–3 (fixed_temperatures, pending_temperatures) and version 4 (conditions) alike. */
function conditions(doc){
 if(Array.isArray(doc.conditions))return {
  assigned:doc.conditions.map(c=>JSON.stringify([c.id,c.kind,c.kelvin,c.faces])),
  faces:doc.conditions.reduce((n,c)=>n+(c.faces?.length||0),0),
  unresolved:doc.conditions.reduce((n,c)=>n+(c.unresolved?.length||0),0),count:doc.conditions.length};
 const fixed=doc.fixed_temperatures||[];
 return {assigned:fixed.map(c=>JSON.stringify([c.face,c.kelvin])),faces:fixed.length,
  unresolved:(doc.pending_temperatures||[]).length,count:fixed.length+(doc.pending_temperatures||[]).length};
}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);

/**
 * The label of the edit from document before to document after, read from what changed. An
 * operation that knows better passes its own label (cadLabel) instead.
 */
export function describeCadEdit(before,after){
 if(before.unit!==after.unit)return cadLabel(`Change unit to ${after.unit}`,`단위를 ${after.unit}(으)로 변경`);
 if(!sketched(before)&&sketched(after))return cadLabel('Draw rectangle','직사각형 그리기');
 if(count(after,'extrude')>count(before,'extrude'))return cadLabel('Extrude solid','돌출하기');
 if(count(after,'extrude')<count(before,'extrude'))return cadLabel('Delete extrusion','돌출 삭제');
 if(count(after,'split_side')>count(before,'split_side'))return cadLabel('Split side','옆면 나누기');
 if(count(after,'split_side')<count(before,'split_side'))return cadLabel('Merge side halves','옆면 다시 합치기');
 if(!same(before.workplanes,after.workplanes))return cadLabel('Edit workplanes','작업 평면 편집');
 const a=lengths(before),b=lengths(after),changed=[...new Set([...a.keys(),...b.keys()])].filter(k=>a.get(k)!==b.get(k));
 const depth=depths(before)!==depths(after);
 if(changed.length+Number(depth)>1)return cadLabel('Apply dimensions','치수 적용');
 if(depth)return cadLabel('Change extrusion depth','돌출 깊이 변경');
 if(changed.length===1){const [en,ko]=DIMENSION_WORDS[changed[0]]??[changed[0],changed[0]];
  return cadLabel(`Change ${en}`,`${ko} 변경`);}
 if(!same(before.commands,after.commands))return cadLabel('Edit sketch','스케치 편집');
 const x=conditions(before),y=conditions(after);
 if(y.unresolved<x.unresolved&&y.count===x.count)return cadLabel('Reselect unresolved face','미해결 면 재선택');
 if(y.count<x.count)return cadLabel('Remove condition','조건 삭제');
 if(!same(x.assigned,y.assigned))return cadLabel('Set fixed temperature','고정 온도 지정');
 if(before.name!==after.name)return cadLabel('Rename model','모델 이름 변경');
 return cadLabel('Edit CAD model','CAD 모델 편집');
}

/**
 * Replay doc in the worker and tag the answer with revision, the document revision the request was
 * made at: {revision, ok, reply} or {revision, ok: false, refused, code, path, params}. Never throws.
 */
export async function replayAt(request,doc,revision){
 let reply;
 try{reply=await request(CAD_REPLAY,cadReplayBody(doc));}
 // a stopped wait (CAD_CANCELLED, workspace-cad-task.mjs) keeps its code and params, so that it is worded as one
 catch(e){return {revision,ok:false,refused:e.message,code:e?.code??null,path:null,params:e?.params??null};}
 if(!reply?.ok)return {revision,ok:false,refused:reply?.refused||'CAD replay failed.',code:reply?.code??null,path:reply?.path??null,params:reply?.params??null};
 return {revision,ok:true,reply};
}

/**
 * One editing operation: replay candidate at the history's current revision and record it with label
 * (or the label describeCadEdit gives) when the replay succeeds. The outcome's status is
 * 'recorded', 'unchanged' (equal to the current document), 'refused' (nothing changed; refused and
 * code say why) or 'stale' (the document changed, or current() turned false, while the worker
 * answered: nothing changed and the answer must be ignored).
 */
export async function applyCadEdit(history,request,candidate,{label=null,current=()=>true,finish=null}={}){
 const revision=history.revision,before=history.text;
 const answer=await replayAt(request,candidate,revision);
 if(answer.revision!==history.revision||!current())return {...answer,status:'stale'};
 if(!answer.ok)return {...answer,status:'refused'};
 // finish(candidate, reply): what the edit's own step adds from its replay without changing the geometry
 // (stage 7c section 1.3: the contact pairs carried over), recorded in the same history entry
 let extra={};
 if(finish){
  try{extra=finish(candidate,answer.reply)??{};}
  catch(e){return {...answer,ok:false,status:'refused',refused:e.message,code:e.code??null,path:e.path??null,params:e.params??null};}
  if(extra.doc)candidate=extra.doc;
 }
 // a label given as a plain {en, ko} (a panel's own) is registered as cadLabel does, so that its Undo and Redo titles have
 // their Korean too; one made by cadLabel is already registered
 const said=label?registered(label):describeCadEdit(JSON.parse(before),candidate);
 const recorded=history.record(candidate,said);
 return {...answer,...extra,doc:candidate,label:recorded?said:null,status:recorded?'recorded':'unchanged'};
}

/** The replay of the history's current document, tagged and checked like applyCadEdit (no record). */
export async function checkCadAt(history,request,{current=()=>true}={}){
 const revision=history.revision,answer=await replayAt(request,history.doc,revision);
 return {...answer,status:answer.revision!==history.revision||!current()?'stale':answer.ok?'current':'refused'};
}

/** The text of the Undo or Redo button for a label: "Undo: Split side" (translated on the Korean page). */
export const historyButtonTitle=(action,label)=>label?`${action}: ${label.en}`:null;
