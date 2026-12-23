// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The electrostatic actuation page's own answers for test_studio_physics2d_actuation.py: a JSON list of requests on stdin, the
// list of answers on stdout. Actions:
//   html     {record}              -> the limit block, the tables, the legend, the curve's SVG, the closing sentence, each in the page's words
//   curve    {record}              -> the curve on the drawing (points, segments, marks) and the text of every point
//   drawn    {record, field, width, height} -> every painted value, null where nothing is painted
//   probe    {record, field, points}, models {record}, edit {doc, ops}, paths {doc, paths}, rows {doc}, units {}
//   settings {doc, selection, refusal} -> the settings of a tree row, with the refusal shown there or not
//   session  {doc, runs} -> {text} or {error}; read {text} -> {document, runs} or {error}
// The argument is the URL of the Studio's static folder.
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs'),A=await import(root+'workspace-physics2d-actuation.mjs'),F=await import(root+'workspace-physics2d-flow.mjs');
P.registerAdapter(F.FLOW_ADAPTER);P.registerAdapter(A.ACTUATION_ADAPTER);
const S=await import(root+'workspace-physics2d-session.mjs'),{warningLines}=await import(root+'workspace-warnings.mjs');
const attempt=f=>{try{return f();}catch(e){return {error:e.message};}};
const actions={
 html:({record:r})=>({limit:A.limitHtml(r),tables:A.tablesHtml(r),legend:A.curveLegend(r,P.curveModel(r).above),svg:P.curveSvg(r),run:A.runWords(r,1,2),values:P.valueRows(r),warnings:warningLines(r.warnings,'en')}),
 curve:({record:r})=>{const m=P.curveModel(r);return {box:m.box,points:m.points,segments:m.segments,marks:m.marks,above:m.above,texts:m.points.map((p,i)=>P.curveText(r,P.nearestPoint(m,p)))};},
 drawn:({record:r,field,width,height})=>{
  const tr=P.makeTransform(P.meshOf(r).domain,width,height),image={width,height,data:new Uint8ClampedArray(4*width*height)},sample=new Float64Array(width*height).fill(NaN);
  const painted=P.paintField(image,r,field,tr,{sample});let coloured=0;for(let i=3;i<image.data.length;i+=4)if(image.data[i])coloured++;
  return {painted,coloured,scale:tr.scale,center:tr.center,values:[...sample].map(v=>Number.isNaN(v)?null:v)};},
 probe:({record:r,field,points})=>points.map(p=>P.probeText(r,field,p)),
 models:({record:r})=>r.fields.map(f=>{const m=P.fieldModel(r,f.name);return {name:f.name,min:m.min,max:m.max,flat:m.flat,note:m.flatNote,labels:m.labels};}),
 edit:({doc,ops})=>attempt(()=>({doc:ops.reduce((d,[name,...args])=>A[name](d,...args),doc)})),
 paths:({doc,paths})=>paths.map(p=>A.rowOfPath(doc,p)),
 rows:({doc,refusal})=>A.treeRows(doc,refusal??null),
 units:()=>A.UNITS,
 settings:({doc,selection,refusal})=>A.settingsOf(doc,selection,{esc:s=>String(s),input:(n,l,v)=>`<input ${n}=${v}>`,form:(a,l,b)=>`<form ${a}>${b}</form>`,
  refusedAt:row=>refusal&&A.rowOfPath(doc,refusal.path)===row?`<p refused=${row}>${refusal.detail}</p>`:''}),
 session:({doc,runs})=>attempt(()=>({text:S.writePhysics2dSession(doc,runs??[])})),
 read:({text})=>attempt(()=>{const s=S.readPhysics2dSession(JSON.parse(text));return {document:s.document,runs:s.runs};}),
};
process.stdout.write(JSON.stringify(JSON.parse(readFileSync(0,'utf8')).map(q=>actions[q.action](q))));
