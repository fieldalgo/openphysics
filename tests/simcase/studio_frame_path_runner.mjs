// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's answers on a large-displacement record (workspace-frame-path.mjs), for test_studio_frame_large.py:
// node studio_frame_path_runner.mjs <static dir URL> < {record, language, states: [k], curve: {node, component}}
const base=process.argv[2];
const path=await import(new URL('workspace-frame-path.mjs',base));
const frame=await import(new URL('workspace-frame.mjs',base));
let text='';for await(const chunk of process.stdin)text+=chunk;
const request=JSON.parse(text),record=request.record;
frame.setLanguage(request.language??'en');
const p=path.decodePath(record);
const def=path.defaultCurve(p),c=request.curve??def;
const out={count:p.count,status:path.statusLine(record,p),stretches:path.unstableStretches(p),defaultCurve:def,
 curve:path.curve(p,c.node,c.component),critical:path.criticalRows(record,p),svg:path.curveSvg(path.curve(p,c.node,c.component)),
 estimate:request.estimate?path.estimateText(request.estimate,request.members):null,
 states:Object.fromEntries((request.states??[]).map(k=>[k,{rows:path.stateRows(record,p,k),parts:path.partRows(record,p,k),
  reactions:path.reactionRows(record,p,k),deformed:Array.from(path.deformedState(record,p,k,request.scale??1).nodes)}]))};
process.stdout.write(JSON.stringify(out));
