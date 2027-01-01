// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Only the server caches volume meshes. A document change invalidates the current view.
import {meshBlock} from './workspace-cad-selection.mjs';
import {refusalText} from './workspace-cad-boundaries.mjs';
import {cadRefusal,cadMeshCount} from './workspace-cad-ko.mjs';

/** Whether two documents differ at most in their imports' display keys, name and appearance (version 16
 * section 4.1): such a change touches no face, condition or mesh key. */
export function sameApartFromDisplay(a,b){
 const view=d=>JSON.stringify({...d,commands:(d?.commands??[]).map(c=>c?.op==='import'?Object.fromEntries(Object.entries(c).filter(([k])=>k!=='name'&&k!=='appearance')):c)});
 return view(a)===view(b);
}

/** The diagonal of the box around every body of a model reply, in mm (`measure.bbox`), or null without a body. */
export function bodiesDiagonalMm(reply){
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];let any=false;
 for(const b of Array.isArray(reply?.bodies)?reply.bodies:[]){const box=b?.measure?.bbox;
  if(!Array.isArray(box?.min)||!Array.isArray(box?.max)||![...box.min,...box.max].every(Number.isFinite))continue;
  any=true;for(let i=0;i<3;i++){lo[i]=Math.min(lo[i],box.min[i]);hi[i]=Math.max(hi[i],box.max[i]);}}
 return any?Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]):null;
}
/** The size chosen from a part (mm): the diagonal of its box / 20, to 3 significant digits, or null. */
export function sizeFromPart(diagonalMm){
 const h=Number((diagonalMm/20).toPrecision(3));return Number.isFinite(h)&&h>0?h:null;
}

// A size or curve tolerance set in the fields (Enter, Tab or a click elsewhere) redraws the panel, so that the lines that
// show the run's settings (the steady heat's "Run settings · h = …", a study's "run: …" placeholders and its meshes
// line, the estimate rows, which results are current) follow it. A field left by a press is redrawn only once the
// press is over, so that the click that left it still reaches what it pressed; focus stays where it went.
// A press ends with pointerup, or with pointercancel when the browser takes it over (a touch that scrolls the page).
const PRESS_ENDS=['pointerup','pointercancel'],CAPTURE={capture:true};
let pressed=false;
/** Follow the presses of `doc`'s pointer (once per document): a press begins with pointerdown and ends with either of
 * PRESS_ENDS. */
export function watchPresses(doc){
 if(!doc||doc.__cadPressWatch)return;
 doc.__cadPressWatch=true;
 // {capture: true} as an object, which every EventTarget reads alike (Node's does not read a bare true on removal)
 doc.addEventListener('pointerdown',()=>{pressed=true;},CAPTURE);
 for(const end of PRESS_ENDS)doc.addEventListener(end,()=>{pressed=false;},CAPTURE);
}
if(typeof document!=='undefined')watchPresses(document);
/** Call render() once the page is settled: now (after this event), or after the press under way ends, by whichever
 * of PRESS_ENDS comes first. */
export function redrawWhenSettled(render,doc=globalThis.document){
 const go=()=>{const id=doc?.activeElement?.id;render();if(id&&doc.activeElement?.id!==id)doc.getElementById(id)?.focus();};
 if(!(pressed&&doc)){setTimeout(go,0);return;}
 const done=()=>{for(const end of PRESS_ENDS)doc.removeEventListener(end,done,CAPTURE);setTimeout(go,0);};
 for(const end of PRESS_ENDS)doc.addEventListener(end,done,CAPTURE);
}

export function createCadMeshControls(){
 let onSize=null;
 // the size chosen from the part: while the field still holds its untouched default, the first reply with a body
 // sets it (sizeFromPart); a saved size, a typed one and later bodies leave it as it is. `chosen` is the value
 // chosen while it is still the field's value; undoing to no body lets the next first body choose again.
 let untouched=true,chosen=null;
 let current=null,size='2',tolerance='',generation=0,result=null,busy=false,visible=false,error='',errorFaces=null;
 // version 16 section 21.2: the last count before meshing ({verdict?, en, ko}), and whether one is being asked
 let counted=null,counting=false,countTicket=0;
 function clear(){
  generation++;result=null;busy=false;visible=false;error='';errorFaces=null;
  countTicket++;counted=null;counting=false;
 }
 function reset(h=null,t=null){current=null;untouched=h===null||h===undefined;chosen=null;size=untouched?'2':String(h);tolerance=t===null||t===undefined?'':String(t);clear();}
 // a rename or recolour of an import (version 16 section 4.1, display only) keeps the mesh shown
 /** A model reply arrived (null while a replay is under way). */
 function observe(reply){
  if(!reply)return;
  const d=bodiesDiagonalMm(reply);
  if(d===null){if(chosen!==null&&size===chosen)untouched=true;return;}
  if(!untouched)return;
  untouched=false;const h=sizeFromPart(d);
  if(h!==null&&String(h)!==size){size=String(h);chosen=size;countTicket++;counted=null;counting=false;}
  else if(h!==null)chosen=size;
 }
 function documentChanged(doc){if(doc!==current){const kept=current&&sameApartFromDisplay(current,doc);current=doc;if(!kept)clear();}}
 // select: (faces) => void, which selects faces in the face list and the view (the gap refusal's two faces)
 function render(inspector,ctx,doc,drafts,word,select=null){
  const form=document.createElement('form');form.id='cad-mesh-form';
  const heading=document.createElement('h3');heading.textContent=word('Volume mesh','체적 메시');
  const label=document.createElement('label');label.textContent=word('Target size (mm) ','목표 요소 크기 (mm) ');
  const input=document.createElement('input');input.type='number';input.step='any';input.required=true;
  input.name='mesh-size-mm';input.id='cad-mesh-size';input.value=size;label.append(input);
  const chosenNote=chosen!==null&&size===chosen?document.createElement('span'):null;
  if(chosenNote){chosenNote.id='cad-mesh-size-chosen';chosenNote.className='cad-mesh-size-chosen';
   chosenNote.textContent=word(` ${size} mm, chosen from the part's size (diagonal / 20); type your own to change it`,
    ` ${size} mm, 부품 크기(대각선 / 20)에서 고른 값입니다. 바꾸려면 직접 입력하세요`);}
  // version 6 (cad_document_v6.md section 8): an optional chord tolerance for curved faces and edges
  const v6=doc.version>=6,tolLabel=document.createElement('label'),tol=document.createElement('input');
  if(v6){
   tolLabel.textContent=word('Curve tolerance (mm, optional) ','곡선 허용오차 (mm, 선택) ');
   tol.type='number';tol.step='any';tol.name='curve-tolerance-mm';tol.id='cad-mesh-curve-tolerance';tol.value=tolerance;tolLabel.append(tol);
   tol.oninput=()=>{tolerance=tol.value;stale();if(result||busy||error){clear();ctx.render();ctx.$('cad-mesh-form')?.querySelector('[name=curve-tolerance-mm]')?.focus();}};
   tol.onchange=()=>{tolerance=tol.value;redrawWhenSettled(()=>ctx.render());};
  }
  const go=document.createElement('button');go.id='cad-mesh-generate';go.disabled=busy;
  go.textContent=busy?word('Meshing…','메시 생성 중…'):word('Generate tetrahedra','사면체 메시 생성');
  const status=document.createElement('p');status.setAttribute('role','status');status.textContent=error;
  // version 16 section 21.2: count the tetrahedra at the fields' settings, meshing nothing; a field changed since makes
  // the count stale, so it is taken away
  const countButton=document.createElement('button');countButton.type='button';countButton.id='cad-mesh-count';countButton.disabled=busy||counting;
  countButton.textContent=counting?word('Counting…','세는 중…'):word('Count tetrahedra','사면체 세기');
  const countLine=document.createElement('p');countLine.id='cad-mesh-count-result';countLine.setAttribute('role','status');
  if(counted){countLine.textContent=word(counted.en,counted.ko);if(counted.verdict)countLine.dataset.verdict=counted.verdict;}
  // version 16 section 21.4: a size the count found within the limit at its margin, typed into the field by a click
  const useSize=counted?.suggest>0?document.createElement('button'):null;
  if(useSize){useSize.type='button';useSize.id='cad-mesh-count-use';useSize.textContent=word(`Use ${counted.suggest} mm`,`${counted.suggest} mm 쓰기`);
   useSize.onclick=()=>{input.value=String(counted.suggest);input.dispatchEvent(new Event('input',{bubbles:true}));input.dispatchEvent(new Event('change',{bubbles:true}));};}
  // version 16 sections 21.4 and 24: the size the count found for a run with a structure, typed in the same way
  const useStructure=counted?.suggestStructure>0?document.createElement('button'):null;
  if(useStructure){useStructure.type='button';useStructure.id='cad-mesh-count-use-structure';
   useStructure.textContent=word(`Use ${counted.suggestStructure} mm for a structural run`,`구조 실행에 ${counted.suggestStructure} mm 쓰기`);
   useStructure.onclick=()=>{input.value=String(counted.suggestStructure);input.dispatchEvent(new Event('input',{bubbles:true}));input.dispatchEvent(new Event('change',{bubbles:true}));};}
  // version 16 section 21.4: a curve tolerance the count route named and counted, typed into the tolerance field by a click
  // as Use X mm types the size: a field of the run's settings, not of the document, so no Undo step; nothing is meshed or
  // run, and the count goes stale like any changed field
  const typeTolerance=t=>{if(!v6)return;tol.value=String(t);tol.dispatchEvent(new Event('input',{bubbles:true}));tol.dispatchEvent(new Event('change',{bubbles:true}));};
  const useTolerance=v6&&counted?.suggestTolerance>0?document.createElement('button'):null;
  if(useTolerance){useTolerance.type='button';useTolerance.id='cad-mesh-count-use-tolerance';
   useTolerance.textContent=word(`Use ${counted.suggestTolerance} mm curve tolerance`,`곡선 허용오차 ${counted.suggestTolerance} mm 쓰기`);
   useTolerance.onclick=()=>typeTolerance(counted.suggestTolerance);}
  const useStructureTolerance=v6&&counted?.suggestStructureTolerance>0?document.createElement('button'):null;
  if(useStructureTolerance){useStructureTolerance.type='button';useStructureTolerance.id='cad-mesh-count-use-tolerance-structure';
   useStructureTolerance.textContent=word(`Use ${counted.suggestStructureTolerance} mm curve tolerance for a structural run`,`구조 실행에 곡선 허용오차 ${counted.suggestStructureTolerance} mm 쓰기`);
   useStructureTolerance.onclick=()=>typeTolerance(counted.suggestStructureTolerance);}
  const stale=()=>{if(counted||counting){countTicket++;counted=null;counting=false;countLine.textContent='';delete countLine.dataset.verdict;useSize?.remove();useStructure?.remove();useTolerance?.remove();useStructureTolerance?.remove();
   countButton.disabled=busy;countButton.textContent=word('Count tetrahedra','사면체 세기');}};
  countButton.onclick=async()=>{
   const blocked=meshBlock(doc);
   if(blocked){countLine.textContent=refusalText(blocked,word);return;}
   const h=input.valueAsNumber,t=v6&&tol.value!==''?tol.valueAsNumber:null;
   if(!(h>0)){countLine.textContent=word('Enter a positive size.','양수 크기를 입력하세요.');return;}
   if(t!==null&&!(t>0&&t<=h)){countLine.textContent=word('Provide a curve tolerance in mm that is positive and at most the target size.','곡선 허용오차(mm)는 0보다 크고 목표 요소 크기 이하인 값으로 입력하세요.');return;}
   const ticket=++countTicket;counting=true;counted=null;ctx.render();
   try{
    const reply=await ctx.request('/api/model3d/cad/count',{doc,h_mm:h,...(t===null?{}:{curve_tolerance_mm:t})});
    if(ticket!==countTicket)return;
    counted=reply?.ok?cadMeshCount(reply):null;
    if(!counted){const e=refusalError(reply??{},doc,word('Counting failed.','세지 못했습니다.'),word,h);counted={en:e.message,ko:e.message};}
   }catch(e){if(ticket===countTicket){const stopped=e?.code==='CAD_CANCELLED'?cadRefusal({code:e.code,params:e.params},doc):null;
    counted=stopped??{en:e.message,ko:e.message};}}
   finally{if(ticket===countTicket){counting=false;ctx.render();}}
  };
  input.oninput=()=>{
   size=input.value;untouched=false;chosen=null;chosenNote?.remove();stale();
   if(result||busy||error){
    clear();ctx.render();ctx.$('cad-mesh-form')?.querySelector('input')?.focus();
   }
  };
  // stage 8: what follows the size (the clean-up form's proposed defeature sizes and its hint) is told once the size
  // is set (change: Enter or leaving the field), not at every key, and updates in place; the run's settings lines
  // elsewhere follow by a redraw once the page is settled
  input.onchange=()=>{size=input.value;if(Number(size)>0)onSize?.(Number(size));redrawWhenSettled(()=>ctx.render());};
  form.onsubmit=async event=>{
   event.preventDefault();
   if(drafts.size){status.textContent=word('Apply or discard the CAD edit first.','CAD 편집을 적용하거나 취소하세요.');return;}
   const blocked=meshBlock(doc);
   if(blocked){status.textContent=refusalText(blocked,word);return;}
   const h=input.valueAsNumber;
   if(!(h>0)){status.textContent=word('Enter a positive size.','양수 크기를 입력하세요.');return;}
   const t=v6&&tol.value!==''?tol.valueAsNumber:null;
   if(t!==null&&!(t>0&&t<=h)){status.textContent=word('Provide a curve tolerance in mm that is positive and at most the target size.','곡선 허용오차(mm)는 0보다 크고 목표 요소 크기 이하인 값으로 입력하세요.');return;}
   const ticket=++generation;busy=true;error='';errorFaces=null;ctx.render();
   try{
    const response=await ctx.request('/api/model3d/cad/mesh',{doc,h_mm:h,...(t===null?{}:{curve_tolerance_mm:t})});
    if(ticket!==generation)return;
    if(!response.ok)throw refusalError(response,doc,word('Meshing failed.','메시를 생성하지 못했습니다.'),word,h);
    result=response;visible=true;
   }catch(e){if(ticket===generation){result=null;visible=false;errorFaces=e.faces??null;
    // a stopped wait (workspace-cad-task.mjs) in the page's words
    const stopped=e?.code==='CAD_CANCELLED'?cadRefusal({code:e.code,params:e.params},doc):null;error=stopped?word(stopped.en,stopped.ko):e.message;}}
   finally{if(ticket===generation){busy=false;ctx.render();}}
  };
  form.append(heading,label,...(chosenNote?[chosenNote]:[]),...(v6?[' ',tolLabel]:[]),go,' ',countButton,status,countLine,...(useSize?[useSize]:[]),...(useStructure?[' ',useStructure]:[]),...(useTolerance?[' ',useTolerance]:[]),...(useStructureTolerance?[' ',useStructureTolerance]:[]));inspector.append(form);
  const show=error&&select?refusalFacesButton(errorFaces,select,word):null;if(show){show.id='cad-mesh-refusal-faces';form.append(show);}
  if(!result)return null;
  const {stats,reused}=result;
  const summary=document.createElement('p');summary.id='cad-mesh-stats';
  summary.textContent=[word('Nodes','절점')+' '+stats.nodes,word('Tetrahedra','사면체')+' '+stats.tetrahedra,
   word('Volume','부피')+' '+Number(stats.volume_mm3.toPrecision(12)).toLocaleString()+' mm³',
   reused?word('Reused mesh','메시 재사용'):word('New mesh','새 메시')].join(' · ');
  const toggle=document.createElement('button');toggle.type='button';
  toggle.textContent=visible?word('Show CAD solid','CAD 입체 보기'):word('Show mesh','메시 보기');
  toggle.onclick=()=>{visible=!visible;ctx.render();};
  // version 16 section 24: a mesh over a structure run's limit serves heat and electric runs only
  const only=result.heat_electric_only===true?document.createElement('p'):null;
  if(only){only.id='cad-mesh-heat-electric-only';
   only.textContent=word(`This mesh serves heat and electric runs only: it has more tetrahedra than a run with a structure takes. Use a larger size for one.`,
    `이 메시는 열·전기 실행에만 쓰입니다. 구조가 든 실행이 받는 것보다 사면체가 많으므로, 그런 실행에는 크기를 키우세요.`);}
  form.append(summary,...(only?[only]:[]),toggle);
  return visible?result.display:null;
 }
 /** The run settings shown (section 9): h_mm, and curve_tolerance_mm when given. */
 const settings=()=>({h_mm:Number(size),...(tolerance!==''&&Number(tolerance)>0?{curve_tolerance_mm:Number(tolerance)}:{})});
 // version 16 section 15: the counts of the mesh shown ({nodes, tetrahedra, triangles: its boundary's}), or null,
 // for the study editor
 const stats=()=>result?.stats?{nodes:result.stats.nodes,tetrahedra:result.stats.tetrahedra,
  ...(Number.isSafeInteger(result.display?.counts?.triangles)?{triangles:result.display.counts.triangles}:{})}:null;
 // follow(f): f(h) is called when a mesh size h > 0 is set in the field (one listener; null removes it)
 return {documentChanged,observe,render,reset,sizeMm:()=>Number(size),settings,stats,follow:f=>{onSize=f;}};
}

/** A button that selects the faces a refusal names (the gap refusal's two faces), or null without them. */
export function refusalFacesButton(faces,select,word){
 if(!Array.isArray(faces)||!faces.length)return null;
 const b=document.createElement('button');b.type='button';
 b.textContent=faces.length===2?word('Select the two faces','두 면 선택'):faces.length===1?word('Select the face','면 선택'):word('Select these faces','이 면들 선택');
 b.onclick=()=>select(faces.slice());return b;
}

// the stage 4 codes and params (cad_document_v6.md section 10), which a version 5 document can meet too
const V6_CODES=new Set(['CAD_MESH_QUALITY','CAD_CONDITION_INTERFACE','CAD_CONDITION_CONFLICT','CAD_MATERIAL_MISSING','CAD_HEAT']);
/** A refusal reply {code, params, refused} as an Error worded in the page language: from the code and
 * params for a version 6 document or a stage 4 code, else the reply's own sentence. */
export function refusalError(reply,doc,fallback,word,h_mm=null){
 // stage 8: the gap refusal (the server's prototype) is worded for every version, as it meets version 5 documents too
 const gap=reply.code==='CAD_MESH_UNSUPPORTED'&&reply.params?.reason==='gap';
 const byCode=reply.code&&(doc?.version>=6||V6_CODES.has(reply.code)||gap);
 // both callers (the mesh form, the steady heat run) wait on the worker's replay for meshing, so a timeout
 // is worded as meshing's (cad_stage7c.md section 3.6)
 const t=byCode?cadRefusal({code:reply.code,params:reply.params,path:reply.path},doc,{during:'mesh',h_mm}):null;
 const e=new Error(t?word(t.en,t.ko):(reply.refused||fallback));e.code=reply.code;
 // only faces with a reference can be selected; one without ("?<body>/<n>") is named in the sentence only
 if(gap&&Array.isArray(reply.params.faces))e.faces=reply.params.faces.filter(f=>typeof f==='string'&&!f.startsWith('?'));
 // version 16 section 11: the face of a condition that gets no triangle, selectable from the refusal
 if(reply.code==='CAD_MESH_UNSUPPORTED'&&reply.params?.reason==='no_triangle'&&typeof reply.params.face==='string'&&!reply.params.face.startsWith('?'))e.faces=[reply.params.face];
 return e;
}
