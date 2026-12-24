// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_frame.py: reads one JSON request on stdin, runs the frames page module
// (workspace-frame.mjs) on it and writes one JSON answer on stdout. Actions:
//   edit    {doc, ops}                      -> {text}: the edits in turn, the document text the page saves (F1)
//   saved   {doc, source}                   -> {text}: what Save writes (an unedited file as its own text) (F1)
//   typed   {form, doc, path, text}       -> {before, after, doc}: the field's text before and after typing into it, and the document
//   applied {form, doc, changes}         -> {values}: what Apply writes for each [path, value in the document, text or null
//                                            for the text shown]; null when the document keeps its own
//   fields  {form, doc}                  -> {fields}: per field its path, its value, its text and the value the text reads as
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
}else if(request.action==='typed'){
 const segs=M.parsePath(request.path),value=M.typedValue(request.form,segs,request.text);
 answer={before:M.textOfValue(M.getAt(request.doc,segs)),after:M.textOfValue(value),doc:M.edit(request.doc,{op:'set',path:segs,value})};
}else if(request.action==='applied'){
 answer={values:request.changes.map(([path,value,text])=>{const segs=M.parsePath(path),doc=M.setAt(request.doc,segs,value);
  return M.appliedValue(request.form,doc,segs,text??M.textOfValue(value))??null;})};
}else if(request.action==='fields'){
 answer={fields:M.GROUPS.flatMap(g=>M.fieldPaths(request.doc,g)).map(p=>{const value=M.getAt(request.doc,p),text=M.textOfValue(value);
  return {path:M.pathText(p),value,text,back:M.typedValue(request.form,p,text)};})};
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
}else throw new Error(`unknown action ${request.action}`);
process.stdout.write(JSON.stringify(answer));
