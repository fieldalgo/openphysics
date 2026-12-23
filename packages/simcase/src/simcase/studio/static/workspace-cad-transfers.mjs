// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The meshes and field transfers of a run on several meshes (cad_document_v15.md section 10): the meshes
// it used (`meshes`: parts, settings, nodes, tetrahedra, the study's own mesh marked), the transfers
// between them (`transfers`: from and to, field, method, the nodes outside the source mesh, and for a
// conservative projection the totals before and after the rescale, per body too, with their relative
// errors; for a transient or coupled run the number of transfers and the largest values over all of them),
// and the maps kept on the meshes other than the study's own (the electric mesh's potential, the heat
// mesh's temperature), shown in the temperature viewer. A run on one mesh has none of this: v14's view.
import {dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {drawCentreMap} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadText} from './workspace-cad-ko.mjs';
import {recordMaps,mapSurface} from './workspace-cad-study-results.mjs';

const PART={electric:['electric','전기'],heat:['heat','열'],structure:['structure','구조']};
const FIELD={temperature:['temperature','온도'],joule_w_m3:['Joule heat','줄 발열'],thermoelastic_w_m3:['thermoelastic heat','열탄성 발열']};
const METHOD={interpolation:['interpolation','보간'],conservative:['conservative projection','보존 투영']};
const g=x=>Number.isFinite(x)?String(Number(x.toPrecision(6))).replaceAll('-','−'):'—';
/** The words of a list of parts: "heat and structure" / "열·구조". */
export const partsText=parts=>({en:(parts??[]).map(p=>(PART[p]??[p,p])[0]).join(' and '),ko:(parts??[]).map(p=>(PART[p]??[p,p])[1]).join('·')});

/**
 * The meshes of a record: [{parts, mesh_key, h_mm, curve_tolerance_mm, nodes, tetrahedra, own}], own true
 * for the study's own mesh (its entry has no field: the record's top-level field and surface are its).
 * Empty for a run on one mesh.
 */
export function recordMeshes(record){
 const m=record?.meshes;if(!Array.isArray(m)||m.length<2)return [];
 return m.map(e=>({parts:e.parts??[],mesh_key:e.mesh_key??null,h_mm:e.settings?.h_mm??null,curve_tolerance_mm:e.settings?.curve_tolerance_mm??null,
  nodes:e.nodes,tetrahedra:e.tetrahedra,own:!e.field}));
}

/**
 * The transfers of a record, one row each: {from, to, field, method, words {en, ko} naming them,
 * nodes_outside, max_outside_mm, transfers_made, largest_outside_mm, and for a conservative projection
 * total_source, total_raw, total_target (W), relative_error_raw, relative_error, largest_relative_error_raw,
 * largest_relative_error and bodies [{body, total_source, total_raw, total_target}]}. Keys a record leaves
 * out (the run-wide ones of a one-way steady run, the totals of an interpolation) are null.
 */
export function transferRows(record){
 const t=record?.transfers;if(!Array.isArray(t))return [];
 const v=x=>Number.isFinite(x)?x:null;
 return t.map(x=>{
  const [fe,fk]=PART[x.from]??[x.from,x.from],[te,tk]=PART[x.to]??[x.to,x.to],[we,wk]=FIELD[x.field]??[x.field,x.field],[me,mk]=METHOD[x.method]??[x.method,x.method];
  const cons=x.method==='conservative';
  return {from:x.from,to:x.to,field:x.field,method:x.method,
   words:{en:`${we}, ${fe} mesh → ${te} mesh (${me})`,ko:`${wk}, ${fk} 메시 → ${tk} 메시(${mk})`},
   nodes_outside:v(x.nodes_outside),max_outside_mm:v(x.max_outside_mm),transfers_made:v(x.transfers_made),largest_outside_mm:v(x.largest_outside_mm),
   ...cons?{total_source:v(x.total_source),total_raw:v(x.total_raw),total_target:v(x.total_target),relative_error_raw:v(x.relative_error_raw),relative_error:v(x.relative_error),
    largest_relative_error_raw:v(x.largest_relative_error_raw),largest_relative_error:v(x.largest_relative_error),
    bodies:Object.entries(x.bodies??{}).map(([body,b])=>({body,total_source:v(b.total_source),total_raw:v(b.total_raw),total_target:v(b.total_target)}))}:{}};
 });
}

/**
 * The maps kept on the meshes other than the study's own: [{key, mesh, en, ko}], key "<mesh index>:<map
 * key>" with the map keys of a study record (potential; temperature, or temperature:i per saved time).
 */
export function otherMeshMaps(record){
 if(record?.maps!=='kept')return [];
 const out=[];
 (record.meshes??[]).forEach((e,i)=>{
  if(!e?.surface)return;
  const p=partsText(e.parts);
  for(const m of recordMaps(meshRecord(record,i)))out.push({key:`${i}:${m.key}`,mesh:i,en:`${m.en} on the ${p.en} mesh`,ko:`${p.ko} 메시의 ${m.ko}`});
 });
 return out;
}
// the record as seen from mesh i: that mesh's field and surface, the run's saved times
function meshRecord(record,i){
 const e=record.meshes[i];
 const saved=e.field?.saved_s??record.field?.saved_s??record.values?.heat?.saved_s;
 return {...record,surface:e.surface,field:{...e.field,...saved?{saved_s:saved}:{}}};
}
/** The surface the temperature viewer loads for a key of otherMeshMaps, or null. */
export function otherMeshSurface(record,key){
 const m=/^(\d+):(.+)$/.exec(key??'');if(!m||!record?.meshes?.[Number(m[1])]?.surface)return null;
 return mapSurface(meshRecord(record,Number(m[1])),m[2]);
}

/**
 * Mount the meshes, transfers and other-mesh maps of a record in `host`; nothing for a run on one mesh.
 * state keeps the map shown per run ID. word(en, ko) gives the page's language.
 */
export function mountTransfers(host,record,state,{word,render=()=>{},title='',stale=null}){
 const meshes=recordMeshes(record),rows=transferRows(record);
 if(!meshes.length&&!rows.length)return null;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const cell=v=>el('td',{translate:false},v);
 const table=(caption,head,body)=>{const t=el('table',{},el('caption',{},caption));t.append(el('tr',{},...head.map(h=>el('th',{},h))));for(const r of body)t.append(el('tr',{},...r.map(cell)));return t;};
 const box=el('div',{className:'cad-transfers',dataset:{run:record.run??''}});
 if(meshes.length)box.append(table(word('Meshes of this run','이 실행의 메시'),
  [word('Parts','부분'),word('Element size','요소 크기'),word('Curve tolerance','곡선 허용 오차'),word('Nodes','절점'),word('Tetrahedra','사면체')],
  meshes.map(m=>{const p=partsText(m.parts);return [word(p.en,p.ko)+(m.own?word(' (the study’s own; maps above)',' (스터디 자체 메시, 위 지도)'):''),
   m.h_mm===null?'—':`${g(m.h_mm)} mm`,m.curve_tolerance_mm===null?word('the run’s','실행의 값'):`${g(m.curve_tolerance_mm)} mm`,g(m.nodes),g(m.tetrahedra)];})));
 const pct=x=>x===null?'—':`${g(x*100)} %`;
 for(const r of rows){
  const d=el('div',{className:'cad-transfer',dataset:{from:r.from,to:r.to,field:r.field}});
  const h=el('p',{className:'cad-transfer-name'});cadText(h,r.words);d.append(h);
  const lines=[];
  lines.push(r.nodes_outside===null?null:r.nodes_outside===0
   ?{en:'Every target node lies inside the source mesh.',ko:'대상 절점이 모두 원본 메시 안에 있습니다.'}
   :{en:`${r.nodes_outside} target nodes lie outside the source mesh, at most ${g(r.max_outside_mm)} mm; they take the nearest point on it.`,
     ko:`대상 절점 ${r.nodes_outside}개가 원본 메시 밖에 있으며 가장 먼 것이 ${g(r.max_outside_mm)} mm입니다. 이 절점은 메시 위 가장 가까운 점의 값을 받습니다.`});
  if(r.transfers_made!==null)lines.push({en:`${r.transfers_made} transfers over the run; the values below are the last one's. Largest distance outside over all of them: ${g(r.largest_outside_mm)} mm.`,
   ko:`실행 동안 ${r.transfers_made}번 옮겼고 아래 값은 마지막 것입니다. 모든 전달에서 밖으로 가장 먼 거리: ${g(r.largest_outside_mm)} mm.`});
  for(const w of lines.filter(Boolean)){const p=el('p',{});cadText(p,w);d.append(p);}
  if(r.method==='conservative'){
   d.append(table(word('Totals of the projected heat','투영한 발열의 합'),
    [word('Body','바디'),word('Source','원본'),word('Projected (raw)','투영(원래)'),word('After the rescale','재조정 후')],
    [...r.bodies.map(b=>[b.body,`${g(b.total_source)} W`,`${g(b.total_raw)} W`,`${g(b.total_target)} W`]),
     [word('All bodies','모든 바디'),`${g(r.total_source)} W`,`${g(r.total_raw)} W`,`${g(r.total_target)} W`]]));
   const e=el('p',{className:'cad-transfer-errors'});
   cadText(e,{en:`Relative error against the source: ${pct(r.relative_error_raw)} raw, ${pct(r.relative_error)} after the rescale${r.largest_relative_error!==null?` (largest over the run: ${pct(r.largest_relative_error_raw)} raw, ${pct(r.largest_relative_error)} after)`:''}.`,
    ko:`원본 대비 상대 오차: 원래 ${pct(r.relative_error_raw)}, 재조정 후 ${pct(r.relative_error)}${r.largest_relative_error!==null?`(실행 중 최대: 원래 ${pct(r.largest_relative_error_raw)}, 재조정 후 ${pct(r.largest_relative_error)})`:''}.`});
   d.append(e);
  }
  box.append(d);
 }
 const maps=otherMeshMaps(record);
 if(maps.length){
  const key=record.run??'run';state.map??={};
  const choose=el('select',{id:`cad-transfer-map-${key}`,'aria-label':word('Map on another mesh','다른 메시의 지도')});
  choose.add(new Option(word('No map','지도 없음'),''));
  for(const m of maps)choose.add(new Option(word(m.en,m.ko),m.key));
  // stage 8 (item 9): the map is drawn in the centre Graphics view; only the run that holds it shows its choice
  if(!ownsCentre('transfer',key))state.map[key]='';
  choose.value=state.map[key]??'';
  // the run's map viewer is kept in state across renders (workspace-cad-map-viewers.mjs)
  state.viewers??={};
  const show=k=>{
   const surface=k?otherMeshSurface(record,k):null,m=maps.find(x=>x.key===k),mapName=m?word(m.en,m.ko):k;
   const lo=surface?.temperature_min,hi=surface?.temperature_max;
   return drawCentreMap({kind:'transfer',key,map:k,title:`${title} · ${mapName}`,stale,word,render,records:[record],viewers:state.viewers,surface,mapName,
    legend:surface?{en:`Blue ${g(lo.value)} ${lo.unit} — Red ${g(hi.value)} ${hi.unit}`,ko:`파랑 ${g(lo.value)} ${lo.unit} — 빨강 ${g(hi.value)} ${hi.unit}`}:null,
    classes:{canvas:'cad-transfer-map-canvas',view:'cad-transfer-map',legend:'cad-transfer-map-legend'},
    aria:word('Saved field on another mesh of the run','실행의 다른 메시에 저장된 장')});
  };
  choose.onchange=()=>{
   const k=choose.value;state.map[key]=k;
   if(k)claimCentre({kind:'transfer',key,map:k});else{releaseCentre('transfer',key);dropMapViewer(state.viewers,key);}
   render();
  };
  if(!choose.value)dropMapViewer(state.viewers,key);
  box.append(el('p',{},el('label',{},word('Map on another mesh ','다른 메시의 지도 '),choose)));
  if(choose.value)show(choose.value);
 }
 host.append(box);
 return box;
}
