// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The result of a modes run (cad_document_v17.md section 7): the table of its modes, and the chosen mode's shape drawn
// on the part in the centre Graphics view, deformed and coloured by its relative displacement from 0 to 1, still or
// moving. The motion stops when the view is hidden or given to another result, and is not offered when the system asks
// for reduced motion. The table exports as CSV, a mode as VTU and XDMF, written in the browser from the record.

import {keptMapViewer,dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {colourBar,resultHead} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadText} from './workspace-cad-ko.mjs';
import {recordOrderText} from './workspace-cad-element-order.mjs';
import {fitMapCanvas} from './workspace-cad-structure-results.mjs';
import {downloadText,exportName} from './workspace-cad-sweep-results.mjs';
import {SHAPE_FRACTION,frequencyText,massText,shareText,modeSurface,modePositions,modesCsv,modesResultNotes,modesTable,modeVtu,modeXdmf,
 motionPhase,reducedMotion,shapeSizeText} from './workspace-cad-modes.mjs';

// one motion at a time: the run whose shape moves, and how to stop it
let moving=null;
/** Stop the motion of a mode's shape, if one moves. */
export function stopModeMotion(){if(moving){moving.stop();moving=null;}}

/**
 * Mount the result of one modes record in `host`. state keeps, per run, the mode shown, the drawn size (per cent of the
 * model) and whether it moves (state.mode, state.size, state.moving). options: word, render, title, stale.
 */
export function mountModesResults(host,record,state,{word,render=()=>{},title='',stale=null,win=globalThis}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const key=record.run??'run',lang=word('en','ko');
 state.mode??={};state.size??={};state.moving??={};state.viewers??={};
 const box=el('div',{className:'cad-modes-results',dataset:{run:key}});
 const order=recordOrderText(record);
 if(order){const p=el('p',{className:'cad-modes-order'});cadText(p,order);box.append(p);}
 const t=modesTable(record);
 {const p=el('p',{className:'cad-modes-mass'});cadText(p,{en:`Mass of the solved bodies on the mesh: ${massText(t.mass,t.mass,'en').replace(/ \(.*\)$/,'')}.`,
  ko:`메시 위 푸는 바디의 질량: ${massText(t.mass,t.mass,'ko').replace(/ \(.*\)$/,'')}.`});box.append(p);}
 // the table: a row per mode, its button shows that mode's shape
 const shown=Math.max(0,Math.min(t.rows.length-1,state.mode[key]??0));
 const table=el('table',{className:'cad-modes-table'},el('caption',{},word('Modes, by rising frequency','모드, 진동수 순')));
 // each effective mass as its share of the mass, the kilograms on hover (the CSV has both)
 table.append(el('tr',{},...[word('Mode','모드'),word('Frequency','진동수'),word('Effective mass x','유효 질량 x'),word('Effective mass y','유효 질량 y'),word('Effective mass z','유효 질량 z'),''].map(h=>el('th',{scope:'col'},h))));
 const mass=x=>el('td',{translate:false,title:massText(x,t.mass,lang)},shareText(x,t.mass,lang));
 for(const r of t.rows){
  const pick=el('button',{type:'button',dataset:{mode:String(r.mode)},'aria-pressed':String(ownsCentre('modes',key)&&r.mode-1===shown)},word('Show shape','모양 보기'));
  pick.onclick=()=>{state.mode[key]=r.mode-1;claimCentre({kind:'modes',key,map:`mode_${r.mode}`});render();};
  table.append(el('tr',{dataset:{mode:String(r.mode)}},el('td',{},String(r.mode)),el('td',{translate:false},frequencyText(r.frequency_hz,lang)),
   ...r.effective_mass_kg.map(mass),el('td',{},pick)));
 }
 table.append(el('tr',{className:'cad-modes-sum'},el('th',{scope:'row',colSpan:2},word('Sum of the modes found','찾은 모드의 합')),...t.sums.map(mass),el('td',{})));
 box.append(el('div',{className:'table-scroll',tabIndex:0,role:'region','aria-label':word('Modes table','모드 표')},table));
 {const p=el('p',{className:'cad-modes-shares'});cadText(p,{en:'Effective masses as shares of the mass; the kilograms show on hover and are in the CSV.',ko:'유효 질량은 질량에 대한 몫으로 보이며, kg은 마우스를 올리면 보이고 CSV에 있습니다.'});box.append(p);}
 for(const n of modesResultNotes(record)){const p=el('p',{className:`cad-modes-note${n.warn?' validation-warning':''}`,dataset:{note:n.key}});cadText(p,n);box.append(p);}
 // the exports: the table as CSV, the mode shown as VTU and XDMF
 const exportNote=el('span',{className:'cad-export-note',role:'status'});
 const csv=el('button',{type:'button',className:'cad-modes-csv'},word('Modes table (CSV)','모드 표 (CSV)'));
 csv.onclick=()=>{downloadText(modesCsv(record),exportName(record,'csv'));cadText(exportNote,{en:'Saved the modes table.',ko:'모드 표를 저장했습니다.'});};
 const save=(ext,write,type)=>{const i=state.mode[key]??0,text=write(record,i);
  if(!text){cadText(exportNote,{en:'This record keeps no shapes to export.',ko:'이 기록에는 내보낼 모양이 없습니다.'});return;}
  downloadText(text,exportName(record,`mode-${i+1}.${ext}`),type);
  cadText(exportNote,{en:`Saved mode ${i+1} as ${ext.toUpperCase()}.`,ko:`모드 ${i+1}을(를) ${ext.toUpperCase()}로 저장했습니다.`});};
 const vtu=el('button',{type:'button',className:'cad-modes-vtu'},word('Mode shown (VTU)','보이는 모드 (VTU)'));vtu.onclick=()=>save('vtu',modeVtu,'application/xml');
 const xdmf=el('button',{type:'button',className:'cad-modes-xdmf'},word('Mode shown (XDMF)','보이는 모드 (XDMF)'));xdmf.onclick=()=>save('xdmf',modeXdmf,'application/xml');
 const hasShapes=Array.isArray(record.field?.mode_shapes);vtu.disabled=xdmf.disabled=!hasShapes;
 box.append(el('p',{className:'cad-modes-exports'},csv,' ',vtu,' ',xdmf,' ',exportNote));
 // the shape: drawn in the centre view while this run holds it
 if(Array.isArray(record.surface?.mode_shapes)){
  const reduce=reducedMotion(win);
  const choose=el('select',{id:`cad-modes-mode-${key}`,'aria-label':word('Mode shown','보이는 모드')});
  choose.add(new Option(word('No shape','모양 없음'),''));
  for(const r of t.rows)choose.add(new Option(`${word(`Mode ${r.mode}`,`모드 ${r.mode}`)} · ${frequencyText(r.frequency_hz,lang)}`,String(r.mode-1)));
  choose.value=ownsCentre('modes',key)?String(shown):'';
  choose.onchange=()=>{const v=choose.value;
   if(v===''){releaseCentre('modes',key);stopModeMotion();dropMapViewer(state.viewers,key);}
   else{state.mode[key]=Number(v);claimCentre({kind:'modes',key,map:`mode_${Number(v)+1}`});}
   render();};
  box.append(el('p',{},el('label',{},word('Shape ','모양 '),choose),' ',el('span',{className:'cad-study-map-where'},word('(drawn in the Graphics view)','(그래픽 보기에 그림)'))));
  if(ownsCentre('modes',key))drawShape(state.mode[key]??0);
  else if(moving?.key===key)stopModeMotion();
  async function drawShape(index){
   const canvasHost=win.document?.getElementById('canvas');if(!canvasHost)return;
   const size=el('input',{type:'number',min:'0.1',max:'50',step:'any',id:`cad-modes-size-${key}`,value:String(state.size[key]??100*SHAPE_FRACTION),'aria-label':word('Drawn size (% of the model)','그린 크기 (모델의 %)')});
   const still=el('input',{type:'radio',name:`cad-modes-motion-${key}`,id:`cad-modes-still-${key}`,value:'still'}),move=el('input',{type:'radio',name:`cad-modes-motion-${key}`,id:`cad-modes-moving-${key}`,value:'moving'});
   const wantMove=!reduce&&!!state.moving[key];still.checked=!wantMove;move.checked=wantMove;move.disabled=reduce;
   const fraction=()=>{const v=size.valueAsNumber;return Number.isFinite(v)&&v>0&&v<=50?v/100:SHAPE_FRACTION;};
   const made=modeSurface(record,index,{fraction:fraction()});if(!made)return;
   const r=t.rows[index];
   const head=resultHead({stale,title:`${title} · ${word(`Mode ${r.mode}`,`모드 ${r.mode}`)} · ${frequencyText(r.frequency_hz,lang)}`,word,pick:x=>word(x.en,x.ko),records:[record],
    onModel:()=>{releaseCentre('modes',key);stopModeMotion();dropMapViewer(state.viewers,key);render();}});
   const controls=el('p',{className:'cad-result-controls'},el('label',{},word('Drawn size (% of the model) ','그린 크기 (모델의 %) '),size),' ',
    el('label',{},still,' ',word('Still','정지')),' ',el('label',{},move,' ',word('Moving','움직임')));
   head.append(controls);
   const words=el('p',{className:'cad-modes-size'});cadText(words,shapeSizeText(fraction()*100));
   const reduced=reduce?el('p',{className:'cad-modes-reduced'}):null;
   if(reduced)cadText(reduced,{en:'Your system asks for reduced motion, so the shape is shown still.',ko:'시스템이 움직임 줄이기를 요청하므로 모양을 정지 상태로 보입니다.'});
   const view=el('div',{className:'cad-modes-map'});
   const {TemperatureView3D}=await import('./workspace-model3d-results.mjs');
   const {canvas,viewer}=await keptMapViewer(state.viewers,key,()=>{const canvas=win.document.createElement('canvas');canvas.tabIndex=0;canvas.className='cad-modes-map-canvas';
    return {canvas,viewer:new TemperatureView3D(canvas,{})};});
   if(!ownsCentre('modes',key)||(state.mode[key]??0)!==index)return;      // another result took the view while loading
   canvas.setAttribute('aria-label',word(`Shape of mode ${r.mode} on the part, deformed`,`부품 위 모드 ${r.mode}의 모양, 변형됨`));
   view.replaceChildren(canvas);
   canvasHost.replaceChildren(head,colourBar({lo:0,hi:1,unit:'',title:word('Relative displacement','상대 변위'),word,loText:'0',hiText:'1'}),words,...reduced?[reduced]:[],view);
   fitMapCanvas(canvas);
   viewer.load(made.surface);
   const buffer=new Float32Array(made.rest.length);
   const start=()=>{
    stopModeMotion();
    if(reduce)return;
    let frame=0,t0=null,paused=false;
    const visible=()=>canvas.isConnected&&ownsCentre('modes',key)&&!win.document.hidden;
    const tick=now=>{
     if(!visible()){stop();return;}
     t0??=now;viewer.setPositions(modePositions(made.rest,made.shape,made.scale,motionPhase(now-t0),buffer));
     frame=win.requestAnimationFrame(tick);
    };
    const onVisibility=()=>{if(win.document.hidden){paused=true;win.cancelAnimationFrame(frame);}else if(paused&&visible()){paused=false;frame=win.requestAnimationFrame(tick);}};
    const stop=()=>{win.cancelAnimationFrame(frame);win.document.removeEventListener('visibilitychange',onVisibility);
     if(canvas.isConnected)viewer.setPositions(modePositions(made.rest,made.shape,made.scale,1,buffer));if(moving?.key===key)moving=null;};
    win.document.addEventListener('visibilitychange',onVisibility);
    moving={key,stop};canvas.dataset.moving='true';
    frame=win.requestAnimationFrame(tick);
   };
   const halt=()=>{if(moving?.key===key)stopModeMotion();canvas.dataset.moving='false';};
   still.onchange=()=>{state.moving[key]=false;halt();};
   move.onchange=()=>{if(reduce)return;state.moving[key]=true;start();};
   // a new size draws the shape again, moving on if it moved
   size.onchange=()=>{const v=size.valueAsNumber;if(Number.isFinite(v)&&v>0&&v<=50)state.size[key]=v;halt();drawShape(index);};
   canvas.dataset.moving='false';
   if(wantMove)start();
  }
 }
 host.append(box);
 return box;
}
