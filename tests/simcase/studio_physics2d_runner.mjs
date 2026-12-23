// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_physics2d.py: reads one JSON request on stdin, runs the 2D physics page
// modules (workspace-physics2d.mjs, the flow adapter, the session) on it and writes one JSON answer on stdout.
// Actions:
//   streamlines {record, seeds, options}            -> [{points, stopped, steps, length, step}] (S1, S2)
//   arrows      {record, width, height, zoom, center, spacing} -> the arrows and the transform's scale (S2, S3)
//   drawn       {record, field, width, height, zoom, center} -> the painted value of every pixel, null outside (S4), and
//                                                    the number of colours painted (A3.3)
//   models      {record}                            -> each field's drawing model: range, flat and its note (A3.3)
//   probe       {record, field, points}             -> [{value, vector} | null] and the probe texts (F2)
//   tables      {record}                            -> the boundary table, balance, values and history (F2)
//   edit        {doc, ops}                          -> {doc} or {error} (K1)
//   units                                           -> the flow adapter's unit spellings (K1)
//   paths       {doc, paths}                        -> the tree row each refusal path names (F5)
//   solid_edit  {doc, ops}, solid_units, solid_paths {doc, paths}: the same for the topology and homogenization adapters
//   session     {doc, runs}                         -> {text} or {error}; read {text} -> {document, runs} (K5)
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const P=await import(root+'workspace-physics2d.mjs');
const F=await import(root+'workspace-physics2d-flow.mjs');
const Z=await import(root+'workspace-physics2d-solids.mjs');
for(const adapter of [F.FLOW_ADAPTER,Z.TOPOLOGY_ADAPTER,Z.HOMOGENIZATION_ADAPTER])P.registerAdapter(adapter);
const {warningLines}=await import(root+'workspace-warnings.mjs');
const S=await import(root+'workspace-physics2d-session.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setViscosity:F.setViscosity,setDensity:F.setDensity,setBoundary:F.setBoundary,moveBoundary:F.moveBoundary,
 setBodyForce:F.setBodyForce,setElementSize:F.setElementSize,setType:F.setType};
const transformOf=(r,q)=>P.makeTransform(P.meshOf(r).domain,q.width,q.height,{zoom:q.zoom??1,center:q.center??null});
let answer;
const a=request.action;
if(a==='streamlines'){
 const r=request.record;answer=request.seeds.map(s=>P.streamline(r,s,request.options??{}));
}else if(a==='arrows'){
 const r=request.record,tr=transformOf(r,request);
 answer={scale:tr.scale,center:tr.center,arrows:P.arrowsOf(r,tr,request.spacing)};
}else if(a==='drawn'){
 const r=request.record,tr=transformOf(r,request),w=request.width,h=request.height;
 const image={width:w,height:h,data:new Uint8ClampedArray(4*w*h)},sample=new Float64Array(w*h).fill(NaN);
 const painted=P.paintField(image,r,request.field,tr,{sample});
 const model=P.fieldModel(r,request.field);
 const colours=new Set();for(let i=0;i<w*h;i++)if(!Number.isNaN(sample[i]))colours.add(image.data[4*i]*65536+image.data[4*i+1]*256+image.data[4*i+2]);
 answer={painted,scale:tr.scale,center:tr.center,values:Array.from(sample,v=>Number.isNaN(v)?null:v),min:model.min,max:model.max,
  colours:colours.size,flat:model.flat,flatNote:model.flatNote};
}else if(a==='models'){
 answer=request.record.fields.map(f=>{const m=P.fieldModel(request.record,f.name);return {name:f.name,flat:m.flat,flatNote:m.flatNote,min:m.min,max:m.max};});
}else if(a==='probe'){
 const r=request.record;answer={probes:request.points.map(p=>P.probeAt(r,request.field,p)),texts:request.points.map(p=>P.probeText(r,request.field,p))};
}else if(a==='tables'){
 const r=request.record;
 answer={boundary:P.boundaryTable(r),balance:P.balanceText(r),values:P.valueRows(r),history:P.historyOf(r),tensors:P.tablesOf(r),warnings:warningLines(r.warnings,'en'),
  bars:r.fields.map(f=>{const m=P.fieldModel(r,f.name);return [f.name,m.min,m.max];})};
}else if(a==='edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='solid_edit'){
 try{let d=request.doc;for(const [name,...args] of request.ops)d=Z[name](d,...args);answer={doc:d};}
 catch(e){answer={error:e.message};}
}else if(a==='solid_units'){
 answer=Z.UNITS;
}else if(a==='solid_paths'){
 answer=request.paths.map(p=>Z.rowOfPath(request.doc,p));
}else if(a==='units'){
 answer=F.UNITS;
}else if(a==='paths'){
 answer=request.paths.map(p=>F.rowOfPath(request.doc,p));
}else if(a==='session'){
 try{answer={text:S.writePhysics2dSession(request.doc,request.runs??[])};}catch(e){answer={error:e.message};}
}else if(a==='read'){
 try{const s=S.readPhysics2dSession(JSON.parse(request.text));answer={document:s.document,runs:s.runs};}catch(e){answer={error:e.message};}
}else throw new Error(`no action ${a}`);
process.stdout.write(JSON.stringify(answer));
