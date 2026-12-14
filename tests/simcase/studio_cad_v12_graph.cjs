// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The line graph of Studio's time results, generalized for CAD stage 6c (cad_document_v12.md section
// 10: a summary plotted against a sweep's parameter): the time graphs keep their exact SVG text (the
// two strings below were written by the graph before this change), and an x quantity, a broken line at
// a refused point and point marks are added.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let G;
test.before(async()=>{G=await import(base+'workspace-model3d-time.mjs');});
const t=[0,30,60,90,120];

test('the time graphs write the same SVG as before',()=>{
 assert.equal(G.lineGraph({'T max':t.map((x,k)=>[x,300+k*2.5])},{title:'T max',yUnit:'K',times:t,marker:60}),"<svg class=\"m3-graph\" viewBox=\"0 0 320 160\" width=\"320\" height=\"160\" role=\"img\" aria-label=\"T max: 300 to 310 K over 0 s to 120 s\"><text x=\"48\" y=\"12\">T max (K)</text><text x=\"2\" y=\"26\">310</text><text x=\"2\" y=\"132\">300</text><text x=\"48\" y=\"154\">0</text><text x=\"272\" y=\"154\">120 s</text><line class=\"m3-graph-axis\" x1=\"48\" x2=\"48\" y1=\"18\" y2=\"132\"/><line class=\"m3-graph-axis\" x1=\"48\" x2=\"312\" y1=\"132\" y2=\"132\"/><polyline class=\"m3-graph-line m3-graph-line-0\" fill=\"none\" points=\"48.0,132.0 114.0,103.5 180.0,75.0 246.0,46.5 312.0,18.0\"><title>T max</title></polyline><line class=\"m3-graph-mark\" x1=\"180.0\" x2=\"180.0\" y1=\"18\" y2=\"132\"/></svg>");
 assert.equal(G.lineGraph({a:t.map(x=>[x,-x/10]),b:t.map(x=>[x,x/20])},{title:'Heat rate out, per boundary',yUnit:'W',times:t}),"<svg class=\"m3-graph\" viewBox=\"0 0 320 160\" width=\"320\" height=\"160\" role=\"img\" aria-label=\"Heat rate out, per boundary: -12 to 6 W over 0 s to 120 s\"><text x=\"48\" y=\"12\">Heat rate out, per boundary (W)</text><text x=\"2\" y=\"26\">6</text><text x=\"2\" y=\"132\">-12</text><text x=\"48\" y=\"154\">0</text><text x=\"272\" y=\"154\">120 s</text><line class=\"m3-graph-axis\" x1=\"48\" x2=\"48\" y1=\"18\" y2=\"132\"/><line class=\"m3-graph-axis\" x1=\"48\" x2=\"312\" y1=\"132\" y2=\"132\"/><polyline class=\"m3-graph-line m3-graph-line-0\" fill=\"none\" points=\"48.0,56.0 114.0,75.0 180.0,94.0 246.0,113.0 312.0,132.0\"><title>a</title></polyline><polyline class=\"m3-graph-line m3-graph-line-1\" fill=\"none\" points=\"48.0,56.0 114.0,46.5 180.0,37.0 246.0,27.5 312.0,18.0\"><title>b</title></polyline></svg>");
});

test('a summary against a parameter: its name and unit on the x axis',()=>{
 const svg=G.lineGraph({resistance_ohm:[[10,1.724e-5],[20,3.448e-5],[40,6.897e-5],[80,1.379e-4]]},{title:'resistance_ohm',yUnit:'Ω',x:{name:'length',unit:'mm'},dots:true});
 assert.match(svg,/aria-label="resistance_ohm: 1\.724e-5 to 0\.0001379 Ω over length 10 mm to 80 mm"|aria-label="resistance_ohm: [^"]+ Ω over length 10 mm to 80 mm"/);
 assert.match(svg,/<text x="272" y="154">80 mm<\/text>/);
 assert.equal((svg.match(/<circle /g)??[]).length,4,'one mark per point');
 assert.equal((svg.match(/<polyline /g)??[]).length,1);
});

test('a refused point breaks the line, and the x range keeps it',()=>{
 const svg=G.lineGraph({q:[[1,10],[2,null],[3,30],[4,40]]},{title:'q',yUnit:'W',x:{name:'thickness',unit:'mm'},dots:true});
 assert.equal((svg.match(/<polyline /g)??[]).length,2,'two runs around the gap');
 assert.equal((svg.match(/<circle /g)??[]).length,3);
 assert.match(svg,/over thickness 1 mm to 4 mm/);
 assert.equal(G.lineGraph({q:[[1,null],[2,NaN]]},{title:'q',yUnit:'W',x:{name:'x',unit:'mm'}}),'','no finite point: no graph');
});
