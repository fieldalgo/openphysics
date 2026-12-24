// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The results of a version 10 study run (cad_document_v10.md section 10), from its record alone: the
// heat values of a transient run over its intervals and the times it saved, the electric values
// (currents and potentials per condition, Joule heat per body, the power balance), the resistance of a
// two-electrode study as derived text, and the panel that shows them with a slider over the saved times
// and graphs over time. A `joule` record's values are {electric, heat}.
import {keptMapViewer,dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {colourBar,resultHead} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadText} from './workspace-cad-ko.mjs';
import {lineGraph} from './workspace-model3d-time.mjs';
import {timeText} from './workspace-cad-studies.mjs';
import {cadResultName} from './workspace-cad-heat-record.mjs';
import {cadResultFamily} from './workspace-cad-run.mjs';
import {cadBodyName} from './workspace-cad-boundaries.mjs';
import {bodyFieldSurface,bodyChoice,shownBodies,partialScaleText,NO_BODY_TEXT,HIDDEN_BODIES} from './workspace-cad-body-surface.mjs';

/** The heat values of a record (a transient heat run, or the heat part of a Joule run), or null. */
export const heatValues=r=>{const n=cadResultFamily(r?.result);return n==='cad-transient-heat'?r.values:n==='cad-joule'?r.values?.heat??null:null;};
/** The electric values of a record (an electric run, or the electric part of a Joule run), or null. */
export const electricValues=r=>{const n=cadResultFamily(r?.result);return n==='cad-electric'?r.values:n==='cad-joule'?r.values?.electric??null:null;};
/** Whether a record's heat solve is transient: its heat values carry the grid. */
export const isTransientRecord=r=>Array.isArray(heatValues(r)?.times_s);
/** The grid of a transient record, or null. */
export const recordTimes=r=>heatValues(r)?.times_s??null;
/** The times whose fields a transient record saved (field.saved_s), or null. */
export const savedTimes=r=>r?.field?.saved_s??null;

const g=x=>Number.isFinite(x)?String(Number(x.toPrecision(6))):'—';
const signed=x=>g(x).replace('-','−');

/**
 * The rate series of a transient record over its intervals, each sampled at the interval's end:
 * {name: [[t_k, value], …]} for the conditions (conditions_w) and, with `faces`, the faces (outward_w).
 */
export function rateSeries(record,{faces=false}={}){
 const h=heatValues(record),t=recordTimes(record);if(!h||!t)return {};
 const of=table=>Object.fromEntries(Object.entries(table??{}).map(([id,w])=>[id,w.map((v,k)=>[t[k+1],v])]));
 return faces?of(h.outward_w):of(h.conditions_w);
}

/** A body's series over the grid of a transient record: minimum_k, maximum_k or stored_j. */
export function bodySeries(record,field){
 const h=heatValues(record),t=recordTimes(record);if(!h||!t)return {};
 return Object.fromEntries(Object.entries(h.bodies??{}).map(([b,v])=>[b,(v[field]??[]).map((x,k)=>[t[k],x])]));
}

/**
 * The rows of a transient record at grid index i (0 … steps): per body its temperature range and
 * stored heat at t_i, and for i ≥ 1 per condition its heat rate over the interval ending at t_i.
 */
export function transientRowsAt(record,i){
 const h=heatValues(record),t=recordTimes(record);if(!h||!t)return null;
 const k=Math.min(Math.max(0,Math.trunc(i)),t.length-1);
 return {time:t[k],index:k,
  // version 14: a coupled transient run's Joule and thermoelastic heat per interval (the step ending at t_k)
  bodies:Object.entries(h.bodies??{}).map(([body,v])=>({body,minimum_k:v.minimum_k?.[k],maximum_k:v.maximum_k?.[k],stored_j:v.stored_j?.[k],generated_w:v.generated_w,
   ...Array.isArray(v.joule_w)?{joule_w:k?v.joule_w[k-1]??null:null}:{},...Array.isArray(v.thermoelastic_w)?{thermoelastic_w:k?v.thermoelastic_w[k-1]??null:null}:{}})),
  conditions:k===0?[]:Object.entries(h.conditions_w??{}).map(([id,w])=>({condition:id,w:w[k-1]})),
  balance_w:k===0?null:h.balance_w?.[k-1]??null};
}

/** The rows of the electric values: conditions {condition, a, v}, bodies {body, joule_w, minimum_v, maximum_v}, power and balance. */
export function electricRows(record){
 const e=electricValues(record);if(!e)return null;
 return {conditions:Object.entries(e.conditions??{}).map(([condition,x])=>({condition,a:x.a,v:x.v})),
  bodies:Object.entries(e.bodies??{}).map(([body,x])=>({body,joule_w:x.joule_w,minimum_v:x.minimum_v,maximum_v:x.maximum_v})),
  power_w:e.power_w,balance_a:e.balance_a};
}

/**
 * The resistance between the two electrodes of a two-electrode study, as derived text (section 13,
 * in Studio): R = (V_a − V_b) / I_a, with I_a the current into the solid at electrode a. {ohms, en, ko}, or
 * null when the study does not have exactly two electrodes or no current flows.
 */
export function resistance(record){
 const rows=electricRows(record)?.conditions??[];
 if(rows.length!==2)return null;
 const [a,b]=rows;
 if(!Number.isFinite(a.a)||Math.abs(a.a)===0||!Number.isFinite(a.v)||!Number.isFinite(b.v))return null;
 const ohms=Math.abs((a.v-b.v)/a.a),[value,unit]=ohms>=1e3?[ohms/1e3,'kΩ']:ohms>=1?[ohms,'Ω']:ohms>=1e-3?[ohms*1e3,'mΩ']:[ohms*1e6,'µΩ'];
 const v=`${g(Math.abs(a.v-b.v))} V`,i=`${g(Math.abs(a.a))} A`;
 return {ohms,en:`Resistance between ${a.condition} and ${b.condition}: ${g(value)} ${unit} (${v} / ${i}, derived from the run)`,
  ko:`${a.condition}·${b.condition} 사이 저항: ${g(value)} ${unit} (${v} / ${i}, 실행에서 계산)`};
}

/**
 * The maps a record keeps (section 10, `surface`): [{key, en, ko}] for the temperature at each saved
 * time (a transient run), the temperature (a steady Joule run) and the potential (an electric or Joule
 * run). Empty when the record keeps no maps.
 */
export function recordMaps(record){
 const s=record?.surface;if(record?.maps!=='kept'||!s)return [];
 const out=[];
 if(Array.isArray(s.temperature)){
  const saved=savedTimes(record)??[];
  s.temperature.forEach((_,i)=>out.push({key:`temperature:${i}`,en:`Temperature at t = ${timeText(saved[i]??0)}`,ko:`t = ${timeText(saved[i]??0)}의 온도`}));
 }else if(typeof s.temperature==='string')out.push({key:'temperature',en:'Temperature',ko:'온도'});
 if(typeof s.potential==='string')out.push({key:'potential',en:'Potential',ko:'전위'});
 return out;
}

/**
 * The surface the temperature viewer loads for a map key: the record's surface with that map's packed
 * values in `temperature` and their range ({value, unit}): the record's temperature range for a
 * temperature map (one range over the whole run), the conducting bodies' potential range in volts for
 * the potential. Null for a key the record does not keep.
 */
export function mapSurface(record,key){
 const s=record?.surface;if(!s||!recordMaps(record).some(m=>m.key===key))return null;
 const {temperature,potential,potential_min,potential_max,...rest}=s;
 if(key==='potential'){
  // the surface of chosen bodies (bodyFieldSurface) carries its own range
  const b=Object.values(electricValues(record)?.bodies??{});
  const lo=potential_min?.value??Math.min(...b.map(x=>x.minimum_v)),hi=potential_max?.value??Math.max(...b.map(x=>x.maximum_v));
  return {...rest,temperature:potential,temperature_min:{value:lo,unit:'V'},temperature_max:{value:hi===lo?lo+1e-12:hi,unit:'V'}};
 }
 const i=key.includes(':')?Number(key.split(':')[1]):null;
 return {...rest,temperature:i===null?temperature:temperature[i],temperature_min:s.temperature_min,temperature_max:s.temperature_max};
}

/**
 * Mount the results of one study record in `host`. state keeps the grid index shown (per record run
 * ID). word(en, ko) gives the page's language.
 */
export function mountStudyResults(host,record,state,{word,render=()=>{},title='',stale=null}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const table=(caption,head,rows)=>{const t=el('table',{},el('caption',{},caption));t.append(el('tr',{},...head.map(h=>el('th',{},h))));
  for(const r of rows)t.append(el('tr',{},...r.map(c=>el('td',{translate:false},c))));return t;};
 const box=el('div',{className:'cad-study-results',dataset:{run:record.run??''}});
 const shown=b=>cadBodyName(record.document,b);
 const e=electricRows(record);
 if(e){
  const r=resistance(record);
  if(r){const p=el('p',{className:'cad-resistance'});cadText(p,r);box.append(p);}
  box.append(table(word('Electrodes','전극'),[word('Condition','조건'),word('Current into the solid','입체로 들어가는 전류'),word('Potential','전위')],
   e.conditions.map(c=>[c.condition,`${signed(c.a)} A`,`${signed(c.v)} V`])));
  box.append(table(word('Conducting bodies','도체 바디'),[word('Body','바디'),word('Joule heat','줄 발열'),word('Potential range','전위 범위')],
   e.bodies.map(b=>[shown(b.body),`${g(b.joule_w)} W`,`${signed(b.minimum_v)}–${signed(b.maximum_v)} V`])));
  const power=el('p',{});cadText(power,{en:`Electric power into the solid ${g(e.power_w)} W · current balance ${g(e.balance_a)} A`,ko:`입체로 들어가는 전력 ${g(e.power_w)} W · 전류 수지 ${g(e.balance_a)} A`});box.append(power);
 }
 if(isTransientRecord(record)){
  const t=recordTimes(record),saved=savedTimes(record)??[],key=record.run??'run';
  state.index??={};
  const index=Math.min(state.index[key]??t.length-1,t.length-1);
  const slider=el('input',{type:'range',min:'0',max:String(t.length-1),step:'1',value:String(index),id:`cad-study-time-${key}`,'aria-label':word('Time','시각')});
  const label=el('span',{className:'cad-study-time-label'});
  const rows=el('div',{});
  const draw=i=>{
   const at=transientRowsAt(record,i),isSaved=saved.some(s=>Math.abs(s-at.time)<=1e-12*Math.max(1,Math.abs(at.time)));
   cadText(label,{en:`t = ${timeText(at.time)} (step ${at.index} of ${t.length-1})${isSaved?' · fields saved':''}`,ko:`t = ${timeText(at.time)} (${t.length-1}단계 중 ${at.index}단계)${isSaved?' · 장 저장됨':''}`});
   const joule=at.bodies.some(b=>b.joule_w!==undefined),te=at.bodies.some(b=>b.thermoelastic_w!==undefined);
   const per=x=>x===undefined?'':x===null?'—':`${g(x)} W`;
   rows.replaceChildren(table(word('Bodies at this time','이 시각의 바디'),[word('Body','바디'),word('Temperature range','온도 범위'),word('Stored heat','저장 열'),word('Generated','발열'),
     ...joule?[word('Joule heat over the step','이 단계의 줄 발열')]:[],...te?[word('Thermoelastic heat over the step','이 단계의 열탄성 발열')]:[]],
     at.bodies.map(b=>[shown(b.body),`${g(b.minimum_k)}–${g(b.maximum_k)} K`,`${g(b.stored_j)} J`,`${g(b.generated_w)} W`,...joule?[per(b.joule_w)]:[],...te?[per(b.thermoelastic_w)]:[]])),
    !at.index?el('p',{},word('The initial state: rates are given for each step after it.','초기 상태입니다. 열량은 그 뒤 단계마다 있습니다.'))
     :!at.conditions.length?el('p',{},word('No thermal condition: every face is insulated, so the heat stays in the bodies.','열 조건이 없습니다. 모든 면이 단열이라 열이 바디 안에 남습니다.'))
     :table(word('Conditions over the step ending here','여기서 끝나는 단계의 조건'),[word('Condition','조건'),word('Heat rate out of the solid','입체 밖으로 나가는 열'),''],
      at.conditions.map(c=>[c.condition,`${signed(c.w)} W`,''])));
  };
  slider.oninput=()=>{state.index[key]=slider.valueAsNumber;draw(slider.valueAsNumber);};
  draw(index);
  const graphs=el('div',{className:'cad-study-graphs'});
  graphs.innerHTML=lineGraph(Object.fromEntries(Object.entries(bodySeries(record,'maximum_k')).map(([b,v])=>[shown(b),v])),{title:word('Highest temperature','최고 온도'),yUnit:'K',times:t})+
   lineGraph(rateSeries(record),{title:word('Heat rate out per condition','조건별 나가는 열'),yUnit:'W',times:t});
  box.append(el('p',{},slider,' ',label),rows,graphs);
 }else{
  const h=heatValues(record);
  if(h?.bodies){
   box.append(table(word('Bodies','바디'),[word('Body','바디'),word('Temperature range','온도 범위'),word('Generated','발열')],
    Object.entries(h.bodies).map(([b,v])=>[shown(b),`${g(v.minimum_k)}–${g(v.maximum_k)} K`,`${g(v.generated_w)} W`])));
  }
 }
 // the maps the record keeps, shown in the temperature viewer (loaded when first asked for)
 // stage 8 (item 9): a map chosen here is drawn in the centre Graphics view, under the header of a result shown
 // there; only the run that holds that view keeps its choice
 const maps=recordMaps(record);
 if(maps.length){
  const key=record.run??'run';state.map??={};
  if(!ownsCentre('study',key))state.map[key]='';
  const choose=el('select',{id:`cad-study-map-${key}`,'aria-label':word('Map','지도')});
  choose.add(new Option(word('No map','지도 없음'),''));
  for(const m of maps)choose.add(new Option(word(m.en,m.ko),m.key));
  choose.value=state.map[key]??'';
  // the run's map viewer is kept in state across renders (workspace-cad-map-viewers.mjs)
  state.viewers??={};
  // stage 8: the bodies drawn, as on a steady heat map: some bodies show their own boundary from the kept field
  // stage 8 (item 9, step d): one set of hidden bodies for every result shown
  const hidden=HIDDEN_BODIES;
  const choice=bodyChoice(record,hidden,{word,onChange:()=>show(choose.value)});
  const show=async k=>{
   const host=document.getElementById('canvas');
   if(!host||!k||!ownsCentre('study',key))return;
   const legend=el('p',{className:'cad-study-map-legend'}),view=el('div',{className:'cad-study-map'});
   const name=maps.find(m=>m.key===k),mapName=name?word(name.en,name.ko):k;
   const head=resultHead({stale,title:`${title} · ${mapName}`,word,pick:t=>word(t.en,t.ko),records:[record],
    onModel:()=>{state.map[key]='';releaseCentre('study',key);render();}});
   const {shown,partial}=shownBodies(record,hidden);
   const sub=partial&&shown.length?bodyFieldSurface(record,shown):null;
   // a potential on insulating bodies only has no finite value to draw
   const usable=sub&&!(k==='potential'&&!Number.isFinite(sub.potential_min?.value));
   const surface=partial&&!usable?null:mapSurface(partial?{...record,surface:sub}:record,k);
   if(!surface){dropMapViewer(state.viewers,key);
    if(partial)cadText(legend,shown.length?{en:'The bodies shown carry no potential: they do not conduct.',ko:'보이는 바디는 전류가 흐르지 않아 전위가 없습니다.'}:NO_BODY_TEXT);
    host.replaceChildren(head,legend,...choice?[choice]:[]);return;}
   const {TemperatureView3D}=await import('./workspace-model3d-results.mjs');
   const {canvas,viewer}=await keptMapViewer(state.viewers,key,()=>{
    const canvas=document.createElement('canvas');canvas.tabIndex=0;canvas.className='cad-study-map-canvas';
    return {canvas,viewer:new TemperatureView3D(canvas,{})};});
   if(!ownsCentre('study',key)||state.map[key]!==k)return;      // another result took the view while loading
   canvas.setAttribute('aria-label',word('Saved field of the run','실행에 저장된 장'));
   view.replaceChildren(canvas);
   const lo=surface.temperature_min,hi=surface.temperature_max;
   const whole=partial?mapSurface(record,k):null;
   const tail=whole?partialScaleText(shown,`${g(whole.temperature_min.value)}–${g(whole.temperature_max.value)} ${whole.temperature_max.unit}`):{en:'',ko:''};
   cadText(legend,{en:`Blue ${g(lo.value)} ${lo.unit} — Red ${g(hi.value)} ${hi.unit}${tail.en}`,ko:`파랑 ${g(lo.value)} ${lo.unit} — 빨강 ${g(hi.value)} ${hi.unit}${tail.ko}`});
   host.replaceChildren(head,colourBar({lo:lo.value,hi:hi.value,unit:hi.unit,title:mapName,word}),legend,...choice?[choice]:[],view);
   viewer.load(surface);
  };
  choose.onchange=()=>{
   const k=choose.value;state.map[key]=k;
   if(k)claimCentre({kind:'study',key,map:k});else{releaseCentre('study',key);dropMapViewer(state.viewers,key);}
   render();
  };
  if(!choose.value)dropMapViewer(state.viewers,key);
  box.append(el('p',{},el('label',{},word('Map ','지도 '),choose),' ',
   el('span',{className:'cad-study-map-where'},word('(drawn in the Graphics view)','(그래픽 보기에 그림)'))));
  if(choose.value)show(choose.value);
 }
 host.append(box);
 return box;
}
