// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's own answers for test_studio_shell.py: reads one JSON request on stdin, runs the plates-and-shells page
// module (workspace-shell.mjs) on it and writes one JSON answer on stdout. Actions:
//   edit   {doc, ops}                  -> {text}: the ops' setters in turn, the document text the page saves (P1)
//   switch {doc, kind, unit}           -> {doc}: a unit menu switched (P4)
//   shown  {record, vertices, triangles} -> the values table, laminate tables, probe texts and colour bars (P3)
//   drawn  {record, doc, scale, triangle} -> the drawn values, deformed positions, A1 facet frame, ε(z) (P5)
//   mesh   {record}                    -> the section on the mesh check in both languages, or null
//   paths  {doc, paths}                -> the field each refusal path names (P6)
import {readFileSync} from 'node:fs';

const [moduleUrl]=process.argv.slice(2);
const M=await import(moduleUrl);
const request=JSON.parse(readFileSync(0,'utf8'));
const SETTERS={setPlanform:M.setPlanform,setCells:M.setCells,setQuantity:M.setQuantity,setPoissonRatio:M.setPoissonRatio,
 setShearCorrection:M.setShearCorrection,setSurface:M.setSurface,setSectionKind:M.setSectionKind,setLayer:M.setLayer,addLayer:M.addLayer,
 removeLayer:M.removeLayer,moveLayer:M.moveLayer,setPlyMaterial:M.setPlyMaterial,setMaterialAxis:M.setMaterialAxis,setSupport:M.setSupport,
 setMembraneSupport:M.setMembraneSupport,setHeld:M.setHeld,setTraction:M.setTraction,setPointForce:M.setPointForce,
 removePointForce:M.removePointForce,setMeshCheck:M.setMeshCheck,switchUnits:M.switchUnits};
let answer;
if(request.action==='edit'){
 let d=request.doc;
 for(const [name,...args] of request.ops){if(!SETTERS[name])throw new Error(`no setter ${name}`);d=SETTERS[name](d,...args);}
 answer={text:M.documentText(d)};
}else if(request.action==='switch'){
 answer={doc:M.switchUnits(request.doc,request.kind,request.unit)};
}else if(request.action==='shown'){
 const r=request.record,probes={},bars={};
 for(const f of M.fieldsOf(r))for(const c of M.componentsOf(f)){
  const comp=c==='value'?undefined:c,where=f.where==='nodes'?request.vertices:request.triangles;
  probes[`${f.name}|${c}`]=where.map(i=>M.probeText(r,f.name,comp,i));
  bars[`${f.name}|${c}`]=M.fieldModel(r,f.name,comp,0).bar;
 }
 answer={values:M.valueRows(r),laminate:M.laminateTables(r),probes,bars};
}else if(request.action==='drawn'){
 const r=request.record,fields={};
 for(const f of M.fieldsOf(r))for(const c of M.componentsOf(f)){const m=M.fieldModel(r,f.name,c==='value'?undefined:c,request.scale);fields[`${f.name}|${c}`]=Array.from(m.values);}
 const out={fields,positions:Array.from(M.deformedPositions(r,request.scale))};
 if(r.kind===M.SHELL){const t=M.offAxisFacet(r);out.facet=t;out.frame=M.facetFrame(r,t);
  out.facet_moment=[0,1,2].map(k=>M.fieldValues(r,'moment_per_width',['11','22','12'][k]).values[t]);}
 if(r.kind===M.PLATE&&r.triangle.strain){out.interfaces=M.plyInterfaces(request.doc);out.through=M.throughThickness(r,request.doc,request.triangle);}
 answer=out;
}else if(request.action==='mesh'){
 answer={en:M.meshCheckView(request.record),ko:M.meshCheckView(request.record,'ko')};
}else if(request.action==='paths'){
 answer={fields:request.paths.map(p=>M.fieldOfPath(request.doc,p))};
}else throw new Error(`unknown action ${request.action}`);
process.stdout.write(JSON.stringify(answer));
