// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The cut line's answers on a 2D record (workspace-physics2d-cutline.mjs), for test_studio_physics2d_cutline.py:
// node studio_cutline_runner.mjs <static dir URL> < {record, lines: [{a, b, field, instant}]}
const base=process.argv[2];
const cl=await import(new URL('workspace-physics2d-cutline.mjs',base));
let text='';for await(const chunk of process.stdin)text+=chunk;
const request=JSON.parse(text);
const out=request.lines.map(l=>{try{const cut=cl.cutLine(request.record,l.a,l.b);
 return {cut,csv:cl.cutCsv(cut,request.record,{instant:l.instant??''}),svg:l.field?cl.cutSvg(cut,l.field):null};}catch(e){return {error:e.message};}});
process.stdout.write(JSON.stringify(out));
