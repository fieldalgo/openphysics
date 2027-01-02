// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The results of a version 12 sweep run (cad_document_v12.md sections 9 and 10), from its record alone:
// the points with their status, a chosen summary name per point and the refusal of a refused point worded
// on that point's document, a graph of the name against the parameter, the CSV table, and running one
// point again as an ordinary run to see its fields. The summary names, their units and the CSV are the
// summary module's (workspace-cad-summary.mjs); the point documents too (cadSweepPoint).
import {sweepPointReuse,reuseSummary} from './workspace-cad-reuse.mjs';
import {cadRefusal,cadSummaryName,cadText} from './workspace-cad-ko.mjs';
import {lineGraph} from './workspace-model3d-time.mjs';
import {cadSummaryUnit,cadSweepCsv} from './workspace-cad-summary.mjs';
import {cadSweepPoint} from './workspace-cad-schema.mjs';
import {parameterText,parameterUnit,sweepCounts,sweepNames,sweepRows,sweepSeries} from './workspace-cad-parameter-sweeps.mjs';

/** The file name of an export (section 10): `<model name>-<study ID or steady>.<extension>`, other characters as `_`. */
export const exportName=(record,extension)=>`${record?.document?.name??'model'}-${record?.study??'steady'}.${extension}`.replace(/[^A-Za-z0-9._-]/g,'_');

/** A summary value with its unit, as the table shows it: "1.724e-5 Ω", "20 mm". */
export function summaryText(name,value){
 if(!Number.isFinite(value))return '—';
 const u=cadSummaryUnit(name);
 return `${String(Number(value.toPrecision(6))).replace('-','−')}${u?` ${u}`:''}`;
}

/** The words of a refused or cancelled point, {en, ko}, the refusal worded on the point's own document. */
export function pointWords(record,row){
 if(row.status==='cancelled')return {en:'Cancelled: the sweep was cancelled before this point finished.',ko:'취소됨: 이 점이 끝나기 전에 훑기를 취소했습니다.'};
 if(row.status!=='refused')return null;
 let doc=record.document;
 try{doc=cadSweepPoint(record.document,record.study,row.index);}catch{}
 return cadRefusal({code:row.code,params:row.params??{},path:row.path},doc)??{en:row.code,ko:row.code};
}

/** Save text as a file in the browser (the a[download] path Studio's other exports use). */
export function downloadText(text,name,type='text/csv'){
 const url=URL.createObjectURL(new Blob([text],{type})),a=document.createElement('a');
 a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
}

/**
 * Mount the results of one cad-sweep-v2 (or cad-sweep-v1) record in `host`. state keeps the summary name shown per run.
 * options: word, runPoint(pointDoc, study) (null: running a point is not offered), running() (a run is going).
 */
export function mountSweepResults(host,record,state,{word,runPoint=null,running=()=>false}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const doc=record.document,sweep=(doc?.studies??[]).find(x=>x.id===record.study),p=record.values?.parameter;
 const key=record.run??'run',box=el('div',{className:'cad-sweep-results',dataset:{run:key}});
 const pt=parameterText(doc,p),unit=parameterUnit(p,doc?.unit,doc),c=sweepCounts(record);
 const base=sweep?.study?(doc.studies.find(x=>x.id===sweep.study)??null):null;
 const head=el('p',{className:'cad-sweep-head'});
 cadText(head,{en:`${pt.en} over ${sweepRows(record).length} values: ${c.done} done${c.refused?`, ${c.refused} refused`:''}${c.cancelled?`, ${c.cancelled} cancelled`:''}.`,
  ko:`${pt.ko}의 값 ${sweepRows(record).length}개: ${c.done}개 완료${c.refused?`, ${c.refused}개 거부`:''}${c.cancelled?`, ${c.cancelled}개 취소`:''}.`});
 box.append(head);
 // version 17 section 4: a sweep of a modes study follows each frequency by its place in the list, so two modes that
 // cross between points exchange places
 if(base?.kind==='modes'){const p=el('p',{className:'cad-sweep-modes'});
  cadText(p,{en:'Each frequency is followed by its place in the list (mode 1 is the lowest at every point). Where two modes cross between points they exchange places, so a line can jump from one mode\'s shape to another\'s.',
   ko:'각 진동수는 목록의 순서로 따라갑니다(모든 점에서 모드 1이 가장 낮음). 두 모드가 점 사이에서 교차하면 순서가 바뀌므로, 선이 한 모드의 모양에서 다른 모드의 모양으로 건너뛸 수 있습니다.'});box.append(p);}
 const names=sweepNames(record);
 state.name??={};
 // version 17: a sweep of natural frequencies opens on the lowest frequency, not on the order it was solved at
 // version 17 section 17.7: and a sweep of a buckling study the same way, by each factor's place in the list
 if(base?.kind==='buckling'){const p=el('p',{className:'cad-sweep-buckling'});
  cadText(p,{en:'Each load factor is followed by its place in the list (factor 1 is the lowest at every point). Where two factors cross between points they exchange places, so a line can jump from one buckling shape to another.',
   ko:'각 하중 배수는 목록의 순서로 따라갑니다(모든 점에서 배수 1이 가장 낮음). 두 배수가 점 사이에서 교차하면 순서가 바뀌므로, 선이 한 좌굴 모양에서 다른 모양으로 건너뛸 수 있습니다.'});box.append(p);}
 // and a sweep of a buckling study on its lowest factor
 if(base?.kind==='buckling'&&!names.includes(state.name[key])&&names.includes('factor_1'))state.name[key]='factor_1';
 if(!names.includes(state.name[key]))state.name[key]=base?.kind==='modes'&&names.includes('mode_1_hz')?'mode_1_hz':names[0]??null;
 const choose=el('select',{id:`cad-sweep-name-${key}`,'aria-label':word('Value to show','보일 값')});
 // version 16 section 22.3: a name with words is shown in the page language
 // the graph's title and the points table's column read the same words, the raw key as their tooltip
 const shownName=n=>{const named=cadSummaryName(n);return named?word(named.en,named.ko):n;};
 for(const n of names){const named=cadSummaryName(n),label=shownName(n);
  const o=new Option(`${label}${cadSummaryUnit(n)?` (${cadSummaryUnit(n)})`:''}`,n);o.translate=false;if(named)o.title=n;choose.add(o);}
 if(state.name[key])choose.value=state.name[key];
 // the points table scrolls inside its own box (a region a keyboard can reach), so that in the narrow settings
 // panel its headers stay on one line and its last column stays reachable instead of passing the panel's edge
 const graph=el('div',{className:'cad-sweep-graph'}),tableBox=el('div',{className:'table-scroll cad-sweep-table',tabIndex:0,role:'region','aria-label':word('Points table','점 표')});
 const draw=()=>{
  const name=state.name[key];
  const label=name?shownName(name):'',named=!!name&&label!==name;
  graph.innerHTML=name?lineGraph({[label]:sweepSeries(record,name)},{title:label,yUnit:cadSummaryUnit(name)??'',x:{name:word(pt.en,pt.ko),unit},dots:true}):'';
  if(named)graph.title=name;else graph.removeAttribute('title');
  const t=el('table',{},el('caption',{},word('Points','점')));
  // stage 7d-2 section 5: each point's own reuse, in a column when any point has one
  const reuse=sweepPointReuse(record),withReuse=reuse.some(Boolean);
  const head=[word('Value','값'),word('Status','상태'),label,word('Mesh','메시'),...withReuse?[word('Reuse','재사용')]:[],''].map(h=>el('th',{scope:'col'},h));
  if(named){head[2].title=name;head[2].translate=false;}
  t.append(el('tr',{},...head));
  for(const r of sweepRows(record)){
   const status=r.status==='done'?word('done','완료'):r.status==='refused'?word('refused','거부'):word('cancelled','취소');
   const words=pointWords(record,r);
   const cell=r.status==='done'?summaryText(name,r.summary.get(name)):el('span',{className:'cad-sweep-refusal'},word(words.en,words.ko));
   const mesh=r.status==='done'?`${Number(r.tetrahedra).toLocaleString('en-US')} ${word('tetrahedra','사면체')}`:'';
   const again=el('button',{type:'button',dataset:{point:String(r.index)}},word('Run this point','이 점 실행'));
   again.disabled=!runPoint||!base||running();
   if(!base)again.title=word('A sweep of the steady heat has no study to run a point with.','정상 열 훑기는 점을 실행할 스터디가 없습니다.');
   again.onclick=()=>{let pd;try{pd=cadSweepPoint(doc,record.study,r.index);}catch{return;}runPoint(pd,base);};
   t.append(el('tr',{dataset:{status:r.status}},el('td',{translate:false},`${r.value}${unit?` ${unit}`:''}`),el('td',{},status),el('td',{translate:false},cell),el('td',{},mesh),
    ...withReuse?[el('td',{className:'cad-sweep-reuse'},(s=>s?word(s.en,s.ko):'')(reuseSummary(reuse[r.index])))]:[],el('td',{},again)));
  }
  tableBox.replaceChildren(t);
 };
 choose.onchange=()=>{state.name[key]=choose.value;draw();};
 const csv=el('button',{type:'button',className:'cad-sweep-csv'},word('Download table (CSV)','표 내려받기 (CSV)'));
 csv.onclick=()=>downloadText(cadSweepCsv(record),exportName(record,'csv'));
 box.append(el('p',{},el('label',{},word('Show ','보기 '),choose),' ',csv),graph,tableBox);
 draw();
 host.append(box);
 return box;
}
