// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_frame.py: reads one JSON request on stdin, runs the frames page module
// (workspace-frame.mjs) on it and writes one JSON answer on stdout. Actions:
//   edit    {doc, ops}                      -> {text}: the edits in turn, the document text the page saves (F1)
//   saved   {doc, source}                   -> {text}: what Save writes (an unedited file as its own text) (F1)
//   units   {form, doc, group, unit}        -> {items, request}: what a unit switch asks the server to rewrite (F4)
//   groups  {form, doc}                     -> {groups}: the unit menus the page offers (F4)
//   apply   {doc, items, answers}           -> {text}: the rewritten texts written back (F4)
//   shown   {record, language}              -> every shown number: values, node rows, end rows, stresses, modes,
//                                             probes at every station of every diagram, scale labels (F3)
//   drawn   {record, check}                 -> the drawn geometry: diagrams, deformed stations, mode shapes, arrows,
//                                             jump markers, local axes, the scales used (F5)
//   refusal {doc, path}                     -> the field and the tree group a refusal path names (F6)
//   session {doc, records, source}          -> the records as a saved session gives them back (F3, downloads)
//   info    {check, language}               -> the information lines of a check (I-NODE-ON-MEMBER, one-part members)
//   glyphs  {check, doc, language}          -> releases, springs, line-load glyphs, point arrows, the arrow legend and
//                                             the text rows, as the page draws them before a run (G4)
//   path    {record, views, states, scales, keys, clicks, language}
//                                          -> a load path as the page shows it: the defaults; per view (node,
//                                             component) the chart (numbers and SVG), the facts of each state and
//                                             the tables; the shape at each state and scale; the stop's banner lines;
//                                             the warnings' places and tree counts; key moves; clicked states (P2-P7)
//   words   {}                              -> every word key of each language (P12)
//   path_edit {doc, ops}                    -> {text}: a path control switch and other edits (the document saved)
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);  // the installed package's studio/static folder, as a file URL ending in /
const M=await import(new URL('workspace-frame.mjs',root).href);
const request=JSON.parse(readFileSync(0,'utf8'));
const list=a=>Array.from(a);
let answer;
if(request.language)M.setLanguage(request.language);
if(request.action==='edit'){
 answer={text:M.documentText(M.applyEdits(request.doc,request.ops))};
}else if(request.action==='saved'){
 answer={text:M.savedText(request.doc,request.source)};
}else if(request.action==='groups'){
 answer={groups:M.unitGroups(request.form,request.doc)};
}else if(request.action==='units'){
 answer=M.unitRequest(request.form,request.doc,request.group,request.unit);
}else if(request.action==='apply'){
 answer={text:M.documentText(M.applyConverted(request.doc,request.items,request.answers))};
}else if(request.action==='shown'){
 const r=request.record,d=M.decode(r),s=M.scalesOf(d),out={values:M.shownValues(r),nodes:M.nodeRows(r),scales:{}};
 if(d.stations){
  out.ends=M.endRows(d);out.stresses=M.stressRows(r);out.probes={};
  const S=d.stations.count,n=d.model.memberOf.length;
  for(const g of M.DIAGRAMS){
   const rows=[];
   for(let i=0;i<n;i++)for(let k=0;k<S;k++){const p=M.probe(d,g,i,d.stations.position.values[i*S+k]);rows.push({i,k,station:p.station,text:p.text,value:p.value,distance:p.distance});}
   out.probes[g.id]=rows;out.scales[g.id]={scale:s[g.id],text:M.scaleWords('diagram',s[g.id],g.unit)};
  }
  out.scales.deformed={scale:s.deformed,text:M.scaleWords('deformed',s.deformed)};
  out.jumps=M.jumpMarkers(d).map(j=>({member:j.member,load:j.load,text:j.text,spacing:j.spacing}));
 }
 out.modes=M.modeRows(d);
 answer=out;
}else if(request.action==='drawn'){
 const r=request.record,d=M.decode(r),s=M.scalesOf(d),out={scales:s,axes:list(d.model.axes)};
 if(d.stations){
  out.diagrams={};for(const g of M.DIAGRAMS){const geo=M.diagramGeometry(d,g,s[g.id]);out.diagrams[g.id]={base:list(geo.base),tip:list(geo.tip)};}
  out.deformed=list(M.deformedGeometry(d,s.deformed));
  out.jumps=M.jumpMarkers(d).map(j=>({member:j.member,at:j.at,distance:j.distance}));
 }
 if(d.modes){out.modes=[];for(let j=0;j<d.modes.count;j++)out.modes.push(list(M.modeGeometry(d,j,1.0)));}
 out.arrows=M.loadArrows(d,s).map(a=>({at:a.at,value:a.value,what:a.what,source:a.source,length:a.length,scale:a.scale}));
 answer=out;
}else if(request.action==='glyphs'){
 const d={model:M.decodeModel(request.check.model),loads:request.check.loads},s=M.scalesOf(d);
 const plain=list=>list.map(g=>({...g,segments:Array.from(g.segments)}));
 answer={scales:s,h:M.glyphSize(d),releases:plain(M.releaseGlyphs(d,request.doc)),springs:plain(M.springGlyphs(d,request.doc)),
  lines:M.lineLoadGlyphs(d,s),arrows:M.loadArrows(d,s),legend:M.arrowLegend(s),rows:M.drawnRows(d,request.doc)};
}else if(request.action==='refusal'){
 const shown=M.shownPaths(request.doc);
 answer={field:M.fieldForRefusal(request.path,shown),group:M.groupOfPath(request.doc,M.parsePath(request.path??'')),shown};
}else if(request.action==='session'){
 const S=await import(new URL('workspace-frame-session.mjs',root).href);
 const text=S.writeFrameSession(request.doc,request.records,request.source??null),back=S.readFrameSession(JSON.parse(text));
 answer={text_bytes:text.length,records:back.runs,document:back.document};
}else if(request.action==='info'){
 answer={lines:M.informationLines(request.check)};
}else if(request.action==='path'){
 const r=request.record,S=r.path.state_count,d=M.pathDefaults(r),out={defaults:d,views:[]};
 // the default view first, with the facts of every state; then the views asked for (chart and tables only)
 for(const [v,facts] of [[d,true],...(request.views??[]).map(x=>[x,false])]){
  const chart=M.pathChart(r,{...v,state:null}),one={view:v,chart,svg:M.pathSvg(chart),facts:[],tables:M.pathTables(r,v)};
  if(facts)for(let k=0;k<S;k++){const f=M.stateFacts(r,k,v),c=M.pathChart(r,{...v,state:k});one.facts.push({...f,marker:c.marker});}
  out.views.push(one);
 }
 // a scale of null is the page's default (defaultShapeScale)
 out.shapes=[];for(const asked of request.scales??[null])for(const k of request.states??[...Array(S).keys()]){const s=asked??M.defaultShapeScale(r);
  out.shapes.push({state:k,scale:s,asked,shape:list(M.pathShape(r,k,s)),segments:list(M.shapeSegments(r,M.pathShape(r,k,s))),words:M.shapeScaleWords(s)});}
 out.stopped=M.stoppedLines(r);out.places=M.warningPlaces(r);out.counts=M.warningCounts(r);
 out.keys=(request.keys??[]).map(([k,key])=>M.stepKey(k,key,S));
 const c0=M.pathChart(r,d);out.clicks=(request.clicks??[]).map(([x,y])=>M.nearestState(c0,x,y));
 out.groups=M.groupsOf(r.document);out.shown=M.shownPaths(r.document);
 answer=out;
}else if(request.action==='words'){
 answer={keys:Object.fromEntries(Object.entries(M.STRINGS).map(([l,w])=>[l,Object.keys(w)])),strings:M.STRINGS};
}else if(request.action==='path_edit'){
 answer={text:M.documentText(M.applyEdits(request.doc,request.ops))};
}else throw new Error(`unknown action ${request.action}`);
process.stdout.write(JSON.stringify(answer));
