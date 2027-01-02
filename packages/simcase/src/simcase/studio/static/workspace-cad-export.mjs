// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Exports of a CAD run (cad_document_v12.md section 10), downloaded as files: the summary and, for a
// transient heat part, the time series as CSV, written in the browser from the record (the summary module's
// cadSummaryCsv, cadTimeSeriesCsv; the server's CSV gives the same bytes), and the mesh (Gmsh MSH 4.1),
// the results (VTU, a ZIP for a time series) and the reproduction bundle (ZIP), which the server writes
// (the server's routes). A refusal (CAD_EXPORT meshio, maps or name) is worded from its code.
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {cadSummaryCsv,cadTimeSeriesCsv} from './workspace-cad-summary.mjs';
import {exportName,downloadText} from './workspace-cad-sweep-results.mjs';
import {cadResultName} from './workspace-cad-heat-record.mjs';

export const CAD_EXPORT='/api/model3d/cad/export';
// a record's heat part is transient when its values carry the grid (version 10 section 10)
const heatPart=r=>{const n=typeof r?.result==='string'?cadResultName(r.result).replace(/-v\d+$/,''):null;return n==='cad-transient-heat'?r.values:n==='cad-joule'?r.values?.heat:n==='cad-structural'?r.values?.heat??null:null;};
export const hasTimeSeries=r=>Array.isArray(heatPart(r)?.times_s);
// the record's field keeps a map per saved time (field.saved_s; section 10): its VTU export is the ZIP of
// every saved time. A coupled structural record keeps its heat part's times in its values but one map,
// so its VTU export is one file, as for a record without saved times.
export const hasSavedMaps=r=>Array.isArray(r?.field?.temperature_k);

/**
 * The exports a record offers, in menu order: [{key, en, ko, where: 'browser' | 'server'}]. The tables
 * always; the mesh and results only for a record that keeps its maps; the bundle always.
 */
export function exportChoices(record){
 const maps=record?.maps==='kept',out=[{key:'summary',en:'Summary (CSV)',ko:'요약 (CSV)',where:'browser'}];
 if(hasTimeSeries(record))out.push({key:'time_series',en:'Time series (CSV)',ko:'시간 변화 (CSV)',where:'browser'});
 // version 17 section 7: a modes record's VTU holds every mode, a vector mode_<n> per node, written by the server (XDMF
 // is simcase.export's, in Python)
 const modes=record?.result==='cad-modes-v1',buckling=record?.result==='cad-buckling-v1';
 if(maps&&modes)out.push({key:'msh',en:'Mesh (Gmsh MSH)',ko:'메시 (Gmsh MSH)',where:'server'},
  {key:'vtu',en:'Modes (VTU, every mode)',ko:'모드 (VTU, 모든 모드)',where:'server'});
 // version 17 section 17.7: a buckling record's VTU holds every shape, buckling_<n>, and its load factors
 else if(maps&&buckling)out.push({key:'msh',en:'Mesh (Gmsh MSH)',ko:'메시 (Gmsh MSH)',where:'server'},
  {key:'vtu',en:'Buckling shapes and the stress under the loads (VTU)',ko:'좌굴 모양과 하중에서의 응력 (VTU)',where:'server'});
 else if(maps)out.push({key:'msh',en:'Mesh (Gmsh MSH)',ko:'메시 (Gmsh MSH)',where:'server'},
  {key:'vtu',en:hasSavedMaps(record)?'Results (VTU per saved time, ZIP)':'Results (VTU)',ko:hasSavedMaps(record)?'결과 (저장 시각마다 VTU, ZIP)':'결과 (VTU)',where:'server'});
 out.push({key:'bundle',en:'Reproduction bundle (ZIP)',ko:'재현 꾸러미 (ZIP)',where:'server'});
 return out;
}

/** The file name in a Content-Disposition header, or null. */
export function dispositionName(header){
 const m=/filename\*=UTF-8''([^;]+)|filename="?([^";]+)"?/i.exec(header??'');
 return m?decodeURIComponent(m[1]??m[2]):null;
}

/**
 * The request of a server export: [route, body]. The VTU of a record with saved maps leaves time_index
 * out, which asks for the ZIP of every saved time (-1 is refused there); any other record's is -1.
 */
export function exportRequest(key,record){
 if(key==='vtu')return [`${CAD_EXPORT}/vtu`,hasSavedMaps(record)?{record}:{record,time_index:-1}];
 return [`${CAD_EXPORT}/${key}`,{record}];
}

/**
 * Write one export: {name, blob} for a file, or {refusal, words} when the server refuses. fetchImpl is
 * the page's fetch (tests pass their own).
 */
export async function exportRecord(key,record,{fetchImpl=globalThis.fetch}={}){
 if(key==='summary')return {name:exportName(record,'csv'),text:cadSummaryCsv(record)};
 // the name the server's CSV export gives (section 10): one rule for every table
 if(key==='time_series')return {name:exportName(record,'csv'),text:cadTimeSeriesCsv(record)};
 const [route,body]=exportRequest(key,record);
 const res=await fetchImpl(route,{method:'POST',headers:{'content-type':'application/json'},body:JSON.stringify(body)});
 // a file comes as a file; a refusal comes as JSON {ok: false, code, ...}, with HTTP 200 as the other CAD
 // routes answer it (section 10), or with an error status
 const json=/application\/json/i.test(res.headers?.get?.('content-type')??'');
 if(!res.ok||json){
  let a={};try{a=await res.json();}catch{}
  const r={code:a.code??null,params:a.params??{},path:a.path??null};
  return {refusal:r,words:cadRefusal(r,record.document)??{en:a.refused??`The export failed (${res.status}).`,ko:a.refused??`내보내기가 실패했습니다(${res.status}).`}};
 }
 const ext={msh:'msh',vtu:hasSavedMaps(record)?'zip':'vtu',bundle:'zip'}[key];
 return {name:dispositionName(res.headers.get('content-disposition'))??exportName(record,ext),blob:await res.blob()};
}

/**
 * Mount the export menu of one record in host: one download button per choice (buttons, not a select,
 * so that a run's map choice stays the only select of its own), and a status line for the file saved or
 * the refusal.
 */
export function mountExportMenu(host,record,{word}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const note=el('span',{className:'cad-export-note',role:'status'});
 const buttons=exportChoices(record).map(c=>{
  const b=el('button',{type:'button',className:'cad-export-go',dataset:{export:c.key}},word(c.en,c.ko));
  b.onclick=async()=>{
   for(const x of buttons)x.disabled=true;note.textContent=word('Writing…','쓰는 중…');delete note.dataset.code;
   try{
    const r=await exportRecord(c.key,record);
    if(r.refusal){cadText(note,r.words);note.dataset.code=r.refusal.code??'';return;}
    if(r.text!==undefined)downloadText(r.text,r.name);
    else{const url=URL.createObjectURL(r.blob),a=document.createElement('a');a.href=url;a.download=r.name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);}
    note.textContent=word(`Saved ${r.name}`,`${r.name} 저장함`);note.dataset.file=r.name;
   }catch(e){note.textContent=String(e.message??e);}
   finally{for(const x of buttons)x.disabled=false;}
  };
  return b;
 });
 const box=el('p',{className:'cad-export'},word('Export: ','내보내기: '));
 buttons.forEach((b,i)=>box.append(...(i?[' ',b]:[b])));
 box.append(' ',note);
 host.append(box);
 return box;
}
