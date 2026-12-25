// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Comparing two runs of one study (cad_document_v12.md section 9): which saved runs compare with a run,
// the table of their summaries (compareCadRecords, names and units), and, when both keep their
// maps on the same mesh, the map of a surface field's difference b − a (with the same mesh the surfaces
// have the same vertices in the same order). Records of other kinds, other meshes or without maps are
// refused with CAD_COMPARE, worded from its code; the summary table still shows for the last two.
import {dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {drawCentreMap} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadRefusal,cadSummaryName,cadText} from './workspace-cad-ko.mjs';
import {compareCadRecords,cadSummaryUnit} from './workspace-cad-summary.mjs';
import {cadResultName} from './workspace-cad-heat-record.mjs';
import {bodyFieldSurface} from './workspace-cad-body-surface.mjs';

const studyKind=r=>(r?.document?.studies??[]).find(s=>s.id===r.study)?.kind??null;
/**
 * The saved runs that compare with `r`: the same result type and study kind, not a sweep, `r` itself left
 * out. An earlier result name (cad_document_v13.md section 10) compares with its new one: the same shape.
 */
export const comparableRuns=(records,r)=>records.filter(x=>x!==r&&cadResultName(x.result)===cadResultName(r.result)&&studyKind(x)===studyKind(r)&&cadResultName(x.result)!=='cad-sweep-v2');

/**
 * The comparison of runs a (earlier) and b (this run): {rows, fields, refusal}. rows: {name, a, b,
 * difference, unit}; fields: true when the field maps compare; refusal: the CAD_COMPARE of the field
 * comparison ({code, params}) when they do not, null otherwise. A kind refusal leaves no rows.
 */
export function compareRuns(a,b){
 let summary;
 try{summary=compareCadRecords(a,b).summary;}catch(e){return {rows:[],fields:false,refusal:{code:e.code,params:e.params??{}}};}
 const rows=summary.map(s=>({...s,unit:cadSummaryUnit(s.name)}));
 try{compareCadRecords(a,b,{fields:true});return {rows,fields:true,refusal:null};}
 catch(e){return {rows,fields:false,refusal:{code:e.code,params:e.params??{}}};}
}

function decode(b64){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Float32Array(bytes.buffer);
}
function encode(a){
 const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';
 for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}
// the surface arrays that compare, with their units: a transient temperature at its last saved time
const SURFACE_FIELDS=[['temperature','K',{en:'Temperature',ko:'온도'}],['potential','V',{en:'Potential',ko:'전위'}],['von_mises','Pa',{en:'Von Mises stress',ko:'폰 미제스 응력'}]];
const surfaceArray=(r,key)=>{const v=r?.surface?.[key];return Array.isArray(v)?v.at(-1):typeof v==='string'?v:null;};
/** The surface fields both runs keep: [{key, unit, en, ko}]. */
export const differenceMaps=(a,b)=>SURFACE_FIELDS.filter(([k])=>surfaceArray(a,k)&&surfaceArray(b,k)).map(([key,unit,w])=>({key,unit,...w}));

/**
 * The surface of b with the difference b − a of one surface field in `temperature` and a range symmetric
 * about 0 (blue a lower value in b, red a higher one). Null when either run lacks the field or the arrays
 * differ in length.
 */
/** Batch 14: whether one of two structural runs reads its stresses at the nodes and the other does not. */
export const mixedReading=(a,b)=>(a?.surface?.stress_reading==='nodal_average')!==(b?.surface?.stress_reading==='nodal_average');
// a run's von Mises at its surface vertices from its element means (the volume-weighted mean over each vertex's own
// body's tetrahedra), however it reads them; the same rule for both runs puts their vertices in the same order
function meansSurface(r){
 if(!r?.field?.von_mises_pa)return null;
 const {nodal_stress,...field}=r.field;
 const s=bodyFieldSurface({...r,field},field.region_names??[]);
 return s?.von_mises?{...s,von_mises:Array.isArray(s.von_mises)?s.von_mises.at(-1):s.von_mises}:null;
}

export function differenceSurface(a,b,key){
 // batch 14: a run read at the nodes against one that is not compares both by their element means
 const means=key==='von_mises'&&mixedReading(a,b);
 if(means){a={...a,surface:meansSurface(a)};b={...b,surface:meansSurface(b)};if(!a.surface||!b.surface)return null;}
 const x=surfaceArray(a,key),y=surfaceArray(b,key);if(!x||!y)return null;
 const u=decode(x),v=decode(y);if(u.length!==v.length)return null;
 const d=new Float32Array(v.length);let m=0;
 for(let i=0;i<v.length;i++){d[i]=v[i]-u[i];if(Math.abs(d[i])>m)m=Math.abs(d[i]);}
 if(!(m>0))m=1e-12;
 const unit=SURFACE_FIELDS.find(f=>f[0]===key)[1];
 const {temperature,potential,von_mises,principal_max,principal_min,displacement,...rest}=b.surface;
 return {...rest,temperature:encode(d),temperature_min:{value:-m,unit},temperature_max:{value:m,unit},field:`${key}_difference`};
}

const g=x=>Number.isFinite(x)?String(Number(x.toPrecision(6))).replaceAll('-','−'):'—';

/**
 * Mount the comparison of run `r` with an earlier run of the same study in `host`. state keeps the run
 * compared with and the map shown, per run ID. records: every saved run, numbered as Results numbers them.
 */
export function mountCompare(host,records,r,state,{word,render=()=>{},title=''}){
 const others=comparableRuns(records,r);if(!others.length)return null;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const key=r.run??'run';state.with??={};state.map??={};
 const box=el('div',{className:'cad-compare',dataset:{run:key}});
 const pick=el('select',{'aria-label':word('Compare with','비교할 실행')});
 pick.add(new Option(word('Compare with…','비교할 실행…'),''));
 for(const x of others)pick.add(new Option(word(`Run ${records.indexOf(x)+1}`,`결과 ${records.indexOf(x)+1}`),x.run??''));
 pick.value=state.with[key]??'';
 const out=el('div',{});
 const draw=async()=>{
  out.replaceChildren();state.with[key]=pick.value;
  const a=others.find(x=>(x.run??'')===pick.value);if(!a)return;
  const c=compareRuns(a,r),n=records.indexOf(a)+1;
  if(c.refusal){const p=el('p',{className:'cad-compare-refusal',dataset:{code:c.refusal.code,reason:c.refusal.params?.reason??''}});cadText(p,cadRefusal(c.refusal,r.document));out.append(p);}
  if(c.rows.length){
   const t=el('table',{},el('caption',{},word(`This run against run ${n} (difference: this − run ${n})`,`이 실행과 결과 ${n} (차이: 이것 − 결과 ${n})`)));
   t.append(el('tr',{},...[word('Value','값'),word(`Run ${n}`,`결과 ${n}`),word('This run','이 실행'),word('Difference','차이')].map(h=>el('th',{},h))));
   // version 16 section 22.3: a name with words is shown in the page language, its summary name as the cell's title
   for(const s of c.rows){const u=s.unit?` ${s.unit}`:'',named=cadSummaryName(s.name);
    const cells=[named?word(named.en,named.ko):s.name,s.a===null?'—':g(s.a)+u,s.b===null?'—':g(s.b)+u,s.difference===null?'—':g(s.difference)+u].map(v=>el('td',{translate:false},v));
    if(named)cells[0].title=s.name;
    t.append(el('tr',{},...cells));}
   out.append(t);
  }
  if(!c.fields)return;
  const maps=differenceMaps(a,r);if(!maps.length)return;
  if(mixedReading(a,r)&&maps.some(m=>m.key==='von_mises')){
   const nodal=r.surface?.stress_reading==='nodal_average';
   const p=el('p',{className:'cad-compare-reading'});
   cadText(p,nodal?{en:`This run reads its stresses at the nodes and run ${n} does not, so the von Mises difference is between the element means of both.`,
     ko:`이 실행은 응력을 절점에서 읽고 결과 ${n}은(는) 그렇지 않으므로, 폰 미제스 차이는 두 실행 모두 요소 평균으로 비교합니다.`}
    :{en:`Run ${n} reads its stresses at the nodes and this run does not, so the von Mises difference is between the element means of both.`,
     ko:`결과 ${n}은(는) 응력을 절점에서 읽고 이 실행은 그렇지 않으므로, 폰 미제스 차이는 두 실행 모두 요소 평균으로 비교합니다.`});
   out.append(p);
  }
  const sel=el('select',{'aria-label':word('Difference map','차이 지도')});
  sel.add(new Option(word('No difference map','차이 지도 없음'),''));
  for(const m of maps)sel.add(new Option(word(`${m.en}: this − run ${n}`,`${m.ko}: 이것 − 결과 ${n}`),m.key));
  // stage 8 (item 9): the difference map is drawn in the centre Graphics view; only the comparison that holds
  // it shows its choice
  const ckey=`${key}|${pick.value}`;
  if(!ownsCentre('compare',ckey))state.map[key]='';
  sel.value=state.map[key]??'';
  // the comparison's map viewer is kept in state across renders (workspace-cad-map-viewers.mjs)
  state.viewers??={};
  const show=()=>{
   const k=sel.value,surface=k?differenceSurface(a,r,k):null,m=maps.find(x=>x.key===k),mapName=m?word(m.en,m.ko):k;
   const lo=surface?.temperature_min,hi=surface?.temperature_max;
   return drawCentreMap({kind:'compare',key:ckey,map:k,title:`${title} − ${word(`run ${n}`,`결과 ${n}`)} · ${mapName}`,word,render,records:[a,r],viewers:state.viewers,surface,mapName,
    legend:surface?{en:`Blue ${g(lo.value)} ${lo.unit} (lower here) — Red ${g(hi.value)} ${hi.unit} (higher here)`,ko:`파랑 ${g(lo.value)} ${lo.unit}(여기가 낮음) — 빨강 ${g(hi.value)} ${hi.unit}(여기가 높음)`}:null,
    classes:{canvas:'cad-compare-canvas',view:'cad-compare-map',legend:'cad-compare-legend'},aria:word('Difference of the two runs','두 실행의 차이')});
  };
  sel.onchange=()=>{
   const k=sel.value;state.map[key]=k;
   if(k)claimCentre({kind:'compare',key:ckey,map:k});else{releaseCentre('compare',ckey);dropMapViewer(state.viewers,ckey);}
   render();
  };
  out.append(el('p',{},sel));
  if(sel.value)await show();
 };
 pick.onchange=draw;
 box.append(el('p',{},pick),out);
 if(pick.value)draw();
 host.append(box);
 return box;
}
