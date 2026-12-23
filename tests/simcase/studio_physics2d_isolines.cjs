// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D page's isolines (S21): a record may name a node field, a value and a title; the page computes the line where the
// field equals the value (a melt front) from the field at the shown instant, linear on each triangle, and says so when
// the field is above or below the value everywhere. The record check refuses an isoline of a triangle field, without
// a value or without a title.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');

// an m × m grid of the unit square, each cell split into two triangles
function grid(m){
 const nodes=[],tri=[],id=(i,j)=>j*(m+1)+i;
 for(let j=0;j<=m;j++)for(let i=0;i<=m;i++)nodes.push(i/m,j/m);
 for(let j=0;j<m;j++)for(let i=0;i<m;i++){tri.push(id(i,j),id(i+1,j),id(i+1,j+1));tri.push(id(i,j),id(i+1,j+1),id(i,j+1));}
 return {xy:nodes,tri,n:(m+1)**2,nt:2*m*m};
}
function record(m,valueOf,extra={}){
 const g=grid(m),v=[];for(let k=0;k<g.n;k++)v.push(valueOf(g.xy[2*k],g.xy[2*k+1]));
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,g.xy),node_count:g.n,triangles:b64(Uint32Array,g.tri),triangle_count:g.nt,boundary:{}},
  fields:[{name:'temperature',title:'T',unit:'K',where:'nodes',values:b64(Float32Array,v)},
   {name:'flux',title:'|q|',unit:'W/m²',where:'triangles',values:b64(Float32Array,new Array(g.nt).fill(1))}],
  default_field:'temperature',isolines:[{field:'temperature',value:273,title:'melt front'}],...extra};
}

test('S21: a linear field gives its straight front, at the interpolated points', ()=>{
 const r=P.checkRecord(record(8,(x)=>263+20*x));        // T = 273 K at x = 0.5, a grid line (every value exact in float32)
 const [spec]=P.isolinesOf(r),{segments,length,above,below}=P.isolineSegments(r,spec.field,spec.value);
 assert.ok(segments.length>0);
 for(const s of segments)for(const p of s)assert.ok(Math.abs(p[0]-0.5)<=1e-6,`front point ${p} is off x = 0.5`);
 assert.ok(Math.abs(length-1)<=1e-6,`front length ${length}`);
 assert.equal(above+below,81);assert.equal(below,36);       // the column x = 0.5 is at the value: above
 const off=P.checkRecord(record(7,(x,y)=>263+40*(0.3*x+0.4*y)));  // a slanted front, not on grid lines
 const s=P.isolineSegments(off,spec.field,spec.value);
 for(const seg of s.segments)for(const p of seg)assert.ok(Math.abs(0.3*p[0]+0.4*p[1]-0.25)<=1e-6,`front point ${p}`);
 // the front 0.3 x + 0.4 y = 0.25 crosses the square from (0, 0.625) to (0.8333, 0): length 0.25·√(1/0.09+1/0.16)
 assert.ok(Math.abs(s.length-0.25*Math.sqrt(1/0.09+1/0.16))<=1e-6,`slanted front length ${s.length}`);
 assert.equal(P.isolineText(r,spec),'melt front: T = 273 K (the white and black line)');
});

test('S21: no crossing anywhere gives no segment, and the words say which side the field is on', ()=>{
 const at=[{field:'temperature',value:273.15,title:'melt front'}];
 const cold=record(4,()=>250,{isolines:at}),hot=record(4,()=>300,{isolines:at}),[spec]=at;
 assert.equal(P.isolineSegments(cold,spec.field,spec.value).segments.length,0);
 assert.equal(P.isolineSegments(hot,spec.field,spec.value).segments.length,0);
 assert.equal(P.isolineText(cold,spec),'No melt front here: T is below 273.15 K everywhere.');
 assert.equal(P.isolineText(hot,spec),'No melt front here: T is at or above 273.15 K everywhere.');
 assert.equal(P.isolineText(record(4,()=>273,{isolines:[{...spec,value:273}]}),{...spec,value:273}),'No melt front here: T is at or above 273 K everywhere.');
 assert.deepEqual(P.isolinesOf({}),[]);assert.deepEqual(P.isolinesOf({isolines:null}),[]);
});

test('S21: each instant gives its own front', ()=>{
 const r=record(8,(x)=>263+20*x),at=[0.25,0.75].map(c=>{const v=[];const g=grid(8);for(let k=0;k<g.n;k++)v.push(263+20*(g.xy[2*k]-c+0.5));return b64(Float32Array,v);});
 const whole=P.checkRecord({...r,time:{values:[0,1],unit:'s'},steps:{fields:{temperature:at}}});
 const xs=k=>{const a=P.atInstant(whole,k),s=P.isolinesOf(a)[0],{segments}=P.isolineSegments(a,s.field,s.value);return segments.flat().map(p=>p[0]);};
 for(const x of xs(0))assert.ok(Math.abs(x-0.25)<=1e-6);
 for(const x of xs(1))assert.ok(Math.abs(x-0.75)<=1e-6);
});

test('S21: a masked triangle gives no segment', ()=>{
 const g=grid(4),mask=new Uint8Array(g.n);for(let k=0;k<g.n;k++)if(g.xy[2*k+1]>0.5)mask[k]=1;   // the top half has no value
 const r=record(4,(x)=>263+20*x);
 r.fields[0].mask='solid';r.masks={solid:{nodes:Buffer.from(mask).toString('base64'),note:'no value'}};
 const {segments,length,above,below}=P.isolineSegments(P.checkRecord(r),'temperature',273);
 for(const s of segments)for(const p of s)assert.ok(p[1]<=0.5+1e-12);
 assert.ok(Math.abs(length-0.5)<=1e-6,`front length ${length}`);
 assert.equal(above+below,15);
});

test('S21: the record check refuses an isoline without a node field, a value or a title', ()=>{
 const msg=/The record's isolines each name a field with a value at every node, a value \(a number\) and a title\./;
 for(const bad of [[{field:'flux',value:1,title:'x'}],[{field:'missing',value:1,title:'x'}],[{field:'temperature',title:'x'}],
  [{field:'temperature',value:Infinity,title:'x'}],[{field:'temperature',value:1}],[{field:'temperature',value:1,title:''}],[7]])
  assert.throws(()=>P.checkRecord(record(2,()=>0,{isolines:bad})),msg);
 assert.throws(()=>P.checkRecord(record(2,()=>0,{isolines:{field:'temperature'}})),/The record's isolines are a list\./);
 P.checkRecord(record(2,()=>0,{isolines:null}));P.checkRecord(record(2,()=>0,{isolines:[]}));
});
