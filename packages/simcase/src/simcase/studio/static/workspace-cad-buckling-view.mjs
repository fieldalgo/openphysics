// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The result of a buckling run (cad_document_v17.md section 17.7): the table of its load factors, each with what it means
// in plain words and, beside it with less weight, the largest stress at that load; the notes under the table; the chosen
// factor's buckling shape drawn on the part in the centre Graphics view, still or moving, as a modes run draws its modes;
// and the stress under the loads given (the prestress), shown as a structural result. A shape has no size of its own.

import {keptMapViewer,dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {colourBar,resultHead} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadText} from './workspace-cad-ko.mjs';
import {cadBodyName} from './workspace-cad-boundaries.mjs';
import {recordOrderText} from './workspace-cad-element-order.mjs';
import {fitMapCanvas,mountStructureResults} from './workspace-cad-structure-results.mjs';
import {downloadText,exportName} from './workspace-cad-sweep-results.mjs';
import {SHAPE_FRACTION,modeSurface,modePositions,motionPhase,reducedMotion} from './workspace-cad-modes.mjs';
import {stopModeMotion} from './workspace-cad-modes-view.mjs';
import {BUCKLING_WHAT,bucklingCsv,bucklingResultNotes,bucklingRows,factorMeaning,factorNumber,stressWords} from './workspace-cad-buckling.mjs';

/** The record as the modes drawing reads it: the buckling shapes where a modes record has its mode shapes. */
export const shapesAsModes=record=>({...record,surface:{...record.surface,mode_shapes:record.surface?.buckling_shapes}});
/**
 * The record of the prestress as a structural record reads (section 17.7): the structural values, and the field and
 * surface without the shapes. The page shows it with the structural results' own view.
 */
export function prestressRecord(record){
 const {buckling_shapes:fs,...field}=record.field??{},{buckling_shapes:ss,...surface}=record.surface??{};
 const {factors,bodies,prestress,warnings,...rest}=record.values??{};
 return {...record,result:'cad-structural-v2',values:{...prestress},...(record.maps==='kept'?{field,surface}:{})};
}
/** What the size of a drawn buckling shape means {en, ko}. */
export function bucklingSizeText(percent){
 const p=Number(percent).toLocaleString('en-US',{maximumFractionDigits:2}),pk=Number(percent).toLocaleString('ko-KR',{maximumFractionDigits:2});
 return {en:`A buckling shape has no size of its own: it shows the way the part bends away when it buckles, not how far. It is drawn with its largest displacement at ${p} % of the model; the colours are the displacement relative to that largest one, from 0 to 1.`,
  ko:`좌굴 모양에는 크기가 없습니다. 부품이 좌굴할 때 휘어 나가는 방향을 보일 뿐, 얼마나 휘는지는 보이지 않습니다. 가장 큰 변위를 모델의 ${pk} %로 그렸으며, 색은 그 가장 큰 변위에 대한 상대 변위(0~1)입니다.`};
}

let moving=null;
/** Stop the motion of a buckling shape, if one moves. */
export function stopBucklingMotion(){if(moving){moving.stop();moving=null;}}

/**
 * Mount the result of one buckling record in `host`. state keeps, per run, the shape shown, its drawn size and whether it
 * moves (state.shape, state.size, state.moving) and the prestress's own view state. options: word, render, title, stale.
 */
export function mountBucklingResults(host,record,state,{word,render=()=>{},title='',stale=null,win=globalThis,curved=null}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const key=record.run??'run',lang=word('en','ko'),name=b=>cadBodyName(record.document,b);
 state.shape??={};state.size??={};state.moving??={};state.viewers??={};state.prestress??={};
 const box=el('div',{className:'cad-buckling-results',dataset:{run:key}});
 const order=recordOrderText(record);
 if(order){const p=el('p',{className:'cad-buckling-order'});cadText(p,order);box.append(p);}
 {const p=el('p',{className:'cad-buckling-what'});cadText(p,BUCKLING_WHAT);box.append(p);}
 const rows=bucklingRows(record),shown=Math.max(0,Math.min(rows.length-1,state.shape[key]??0)),maps=record.maps==='kept'&&Array.isArray(record.surface?.buckling_shapes);
 // the table: the factor and its meaning first; the stress beside it with less weight (section 17.6: it can move much with
 // the mesh where it stands, the factor hardly)
 const table=el('table',{className:'cad-buckling-table'},el('caption',{},word('Load factors, lowest first','하중 배수, 낮은 것부터')));
 // the sentence and the Show shape button stand under the factor, in its cell, so that factor, sentence and stress are
 // seen in a narrow panel without scrolling sideways
 table.append(el('tr',{},...[word('Factor','배수'),word('Load factor and what it means','하중 배수와 그 뜻'),word('Largest stress at that load','그 하중에서 가장 큰 응력')].map(h=>el('th',{scope:'col'},h))));
 for(const r of rows){
  const meaning=el('span',{className:`cad-buckling-meaning${r.factor<1?' cad-buckling-below':''}`});cadText(meaning,factorMeaning(r.factor));
  const pick=maps?el('button',{type:'button',dataset:{factor:String(r.n)},'aria-pressed':String(ownsCentre('buckling',key)&&r.n-1===shown)},word('Show shape','모양 보기')):'';
  if(pick)pick.onclick=()=>{state.shape[key]=r.n-1;stopModeMotion();claimCentre({kind:'buckling',key,map:`buckling_${r.n}`});render();};
  table.append(el('tr',{dataset:{factor:String(r.n)},className:r.factor<1?'validation-warning':''},el('td',{},String(r.n)),
   el('td',{className:'cad-buckling-factor'},el('strong',{translate:false},factorNumber(r.factor,lang)),meaning,...pick?[el('span',{className:'cad-buckling-pick'},pick)]:[]),
   el('td',{translate:false,className:'cad-buckling-stress muted'},stressWords(r.stress_pa,lang))));
 }
 box.append(el('div',{className:'table-scroll',tabIndex:0,role:'region','aria-label':word('Load factors table','하중 배수 표')},table));
 for(const n of bucklingResultNotes(record,name,{curved})){const p=el('p',{className:`cad-buckling-note${n.warn?' validation-warning':''}`,dataset:{note:n.key}});cadText(p,n);box.append(p);}
 const exportNote=el('span',{className:'cad-export-note',role:'status'});
 const csv=el('button',{type:'button',className:'cad-buckling-csv'},word('Load factors (CSV)','하중 배수 (CSV)'));
 csv.onclick=()=>{downloadText(bucklingCsv(record),exportName(record,'csv'));cadText(exportNote,{en:'Saved the load factors.',ko:'하중 배수를 저장했습니다.'});};
 box.append(el('p',{className:'cad-buckling-exports'},csv,' ',exportNote));
 // the stress under the loads given, as the structural results show a structural run
 if(record.maps==='kept'||record.values?.prestress){
  const d=el('details',{className:'cad-buckling-prestress',open:!!state.prestress.open?.[key]},el('summary',{},word('The stress under the loads given (the prestress)','주어진 하중에서의 응력(초기 응력)')));
  const why=el('p',{className:'cad-buckling-prestress-why'});
  cadText(why,{en:'The part under the study\'s loads at their given values, solved as a structural study at second order: the buckling factors are found from this stress.',
   ko:'스터디의 하중을 주어진 값 그대로 받은 부품을 2차 구조 스터디로 푼 것입니다. 좌굴 배수는 이 응력에서 찾습니다.'});
  d.append(why);
  d.ontoggle=()=>{(state.prestress.open??={})[key]=d.open;if(d.open&&!d.dataset.mounted){d.dataset.mounted='1';state.prestress.view??={};
   mountStructureResults(d,prestressRecord(record),state.prestress.view,{word,render,title:`${title} · ${word('prestress','초기 응력')}`,stale});}};
  if(d.open){d.dataset.mounted='1';state.prestress.view??={};mountStructureResults(d,prestressRecord(record),state.prestress.view,{word,render,title:`${title} · ${word('prestress','초기 응력')}`,stale});}
  box.append(d);
 }
 // the shape: drawn in the centre view while this run holds it
 if(maps){
  const reduce=reducedMotion(win),asModes=shapesAsModes(record);
  const choose=el('select',{id:`cad-buckling-shape-${key}`,'aria-label':word('Buckling shape shown','보이는 좌굴 모양')});
  choose.add(new Option(word('No shape','모양 없음'),''));
  for(const r of rows)choose.add(new Option(`${word(`Shape ${r.n}`,`모양 ${r.n}`)} · ${factorNumber(r.factor,lang)}×`,String(r.n-1)));
  choose.value=ownsCentre('buckling',key)?String(shown):'';
  choose.onchange=()=>{const v=choose.value;
   if(v===''){releaseCentre('buckling',key);stopBucklingMotion();dropMapViewer(state.viewers,key);}
   else{state.shape[key]=Number(v);stopModeMotion();claimCentre({kind:'buckling',key,map:`buckling_${Number(v)+1}`});}
   render();};
  box.append(el('p',{},el('label',{},word('Buckling shape ','좌굴 모양 '),choose),' ',el('span',{className:'cad-study-map-where'},word('(drawn in the Graphics view)','(그래픽 보기에 그림)'))));
  if(ownsCentre('buckling',key))drawShape(state.shape[key]??0);
  else if(moving?.key===key)stopBucklingMotion();
  async function drawShape(index){
   const canvasHost=win.document?.getElementById('canvas');if(!canvasHost)return;
   const size=el('input',{type:'number',min:'0.1',max:'50',step:'any',id:`cad-buckling-size-${key}`,value:String(state.size[key]??100*SHAPE_FRACTION),'aria-label':word('Drawn size (% of the model)','그린 크기 (모델의 %)')});
   const still=el('input',{type:'radio',name:`cad-buckling-motion-${key}`,id:`cad-buckling-still-${key}`,value:'still'}),move=el('input',{type:'radio',name:`cad-buckling-motion-${key}`,id:`cad-buckling-moving-${key}`,value:'moving'});
   const wantMove=!reduce&&!!state.moving[key];still.checked=!wantMove;move.checked=wantMove;move.disabled=reduce;
   const fraction=()=>{const v=size.valueAsNumber;return Number.isFinite(v)&&v>0&&v<=50?v/100:SHAPE_FRACTION;};
   const made=modeSurface(asModes,index,{fraction:fraction()});if(!made)return;
   const r=rows[index];
   const head=resultHead({stale,title:`${title} · ${word(`Buckling shape ${r.n}`,`좌굴 모양 ${r.n}`)} · ${factorNumber(r.factor,lang)}×`,word,pick:x=>word(x.en,x.ko),records:[record],
    onModel:()=>{releaseCentre('buckling',key);stopBucklingMotion();dropMapViewer(state.viewers,key);render();}});
   head.append(el('p',{className:'cad-result-controls'},el('label',{},word('Drawn size (% of the model) ','그린 크기 (모델의 %) '),size),' ',
    el('label',{},still,' ',word('Still','정지')),' ',el('label',{},move,' ',word('Moving','움직임'))));
   const words=el('p',{className:'cad-buckling-size'});cadText(words,bucklingSizeText(fraction()*100));
   const meaning=el('p',{className:'cad-buckling-shape-meaning'});cadText(meaning,factorMeaning(r.factor));
   const reduced=reduce?el('p',{className:'cad-buckling-reduced'}):null;
   if(reduced)cadText(reduced,{en:'Your system asks for reduced motion, so the shape is shown still.',ko:'시스템이 움직임 줄이기를 요청하므로 모양을 정지 상태로 보입니다.'});
   const view=el('div',{className:'cad-buckling-map'});
   const {TemperatureView3D}=await import('./workspace-model3d-results.mjs');
   const {canvas,viewer}=await keptMapViewer(state.viewers,key,()=>{const canvas=win.document.createElement('canvas');canvas.tabIndex=0;canvas.className='cad-buckling-map-canvas';
    return {canvas,viewer:new TemperatureView3D(canvas,{})};});
   if(!ownsCentre('buckling',key)||(state.shape[key]??0)!==index)return;      // another result took the view while loading
   canvas.setAttribute('aria-label',word(`Buckling shape ${r.n} on the part, deformed`,`부품 위 좌굴 모양 ${r.n}, 변형됨`));
   view.replaceChildren(canvas);
   canvasHost.replaceChildren(head,colourBar({lo:0,hi:1,unit:'',title:word('Relative displacement','상대 변위'),word,loText:'0',hiText:'1'}),meaning,words,...reduced?[reduced]:[],view);
   fitMapCanvas(canvas);
   viewer.load(made.surface);
   const buffer=new Float32Array(made.rest.length);
   const start=()=>{
    stopBucklingMotion();
    if(reduce)return;
    let frame=0,t0=null,paused=false;
    const visible=()=>canvas.isConnected&&ownsCentre('buckling',key)&&!win.document.hidden;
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
   const halt=()=>{if(moving?.key===key)stopBucklingMotion();canvas.dataset.moving='false';};
   still.onchange=()=>{state.moving[key]=false;halt();};
   move.onchange=()=>{if(reduce)return;state.moving[key]=true;start();};
   size.onchange=()=>{const v=size.valueAsNumber;if(Number.isFinite(v)&&v>0&&v<=50)state.size[key]=v;halt();drawShape(index);};
   canvas.dataset.moving='false';
   if(wantMove)start();
  }
 }
 host.append(box);
 return box;
}
