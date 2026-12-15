// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
'use strict';
// Worker protocol 10 (docs/packages/simcase/cad_stage7c.md section 1.1): each touching pair's `patches`,
// one per face of the first body touching a face of the second, with its exact area, area centroid,
// normal and surface kind. Expected values are closed forms written by hand. Needs
// OPENPHYSICS_CAD_WORKER; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function run(args,input){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);const r=JSON.parse(job.stdout);assert.ok(r.ok,`${r.code} ${r.refused}`);return r;
}
const near=(a,b,what,tol=1e-9)=>assert.ok(Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);
const near3=(a,b,what,tol)=>b.forEach((v,i)=>near(a[i],v,`${what}[${i}]`,tol));
/** |sin| of the angle between two directions: 0 when parallel or opposite. */
const across=(u,v)=>{const c=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
 return Math.hypot(...c)/(Math.hypot(...u)*Math.hypot(...v));};
const doc=(commands,workplanes=[])=>({format:'openphysics-cad',version:5,name:'Contacts',unit:'mm',next_id:100,workplanes,commands,conditions:[]});
const k=(id,kind,f)=>({id,kind,...f});
function rect(id,plane,x,y,w,h,p){
 const n=['a','b','c','d'].map(s=>p+s),xy=[[x,y],[x+w,y],[x+w,y+h],[x,y+h]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.1)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:x}),k(p+'y','coordinate',{point:n[0],axis:'y',value:y}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:w}),k(p+'h','length',{line:l[1][0],value:h})]};
}
function circle(id,plane,x,y,r,p){
 return {op:'sketch',id,plane,points:[{id:p+'c',xy:[x+0.1,y]}],lines:[],arcs:[],circles:[{id:p+'rim',center:p+'c',r:r+0.2}],
  constraints:[k(p+'x','coordinate',{point:p+'c',axis:'x',value:x}),k(p+'y','coordinate',{point:p+'c',axis:'y',value:y}),k(p+'r','radius',{curve:p+'rim',value:r})]};
}
const extrude=(id,sketch,body,depth)=>({op:'extrude',id,sketch,body,operation:'new',depth,flip:false});
const revolve=(id,sketch,body)=>({op:'revolve',id,sketch,body,operation:'new',axis:'y',angle:360,flip:false});
const at=z=>[{id:'wp9',origin:[0,0,z],x_axis:[1,0,0],normal:[0,0,1]}];

test('a plane patch: the area, its centroid, the outward normal of the first body',opts,()=>{
 // a 20 x 10 x 5 box and a box above it shifted by (10, 5): the patch x 10..20, y 5..10 at z = 5
 const r=run([],doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),
  rect('sketch4','wp9',10,5,20,10,'b'),extrude('extrude5','sketch4','body6',5)],at(5)));
 assert.equal(r.protocol,10);
 const [p]=r.contacts[0].patches;assert.equal(r.contacts[0].patches.length,1);
 assert.equal(p.surface,'plane');near(p.area_mm2,50,'area');
 near3(p.centroid_mm,[15,7.5,5],'centroid');near3(p.normal,[0,0,1],'normal');
});

/** A closed polygon sketch with every corner fixed by its coordinates. */
function polygon(id,plane,xy,p){
 const n=xy.map((_,i)=>p+'p'+i);
 const lines=n.map((s,i)=>({id:p+'l'+i,start:s,end:n[(i+1)%n.length]}));
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i]})),lines,arcs:[],circles:[],
  constraints:n.flatMap((s,i)=>[k(p+'x'+i,'coordinate',{point:s,axis:'x',value:xy[i][0]}),k(p+'y'+i,'coordinate',{point:s,axis:'y',value:xy[i][1]})])};
}

test('one pair touching over two faces: one patch each, in the first body\'s face order',opts,()=>{
 // an L (x 0..20 by y 0..5, and x 0..5 by y 0..15), 5 deep, and a 10 x 10 box in its inner corner
 const L=polygon('sketch1','XY',[[0,0],[20,0],[20,5],[5,5],[5,15],[0,15]],'a');
 const r=run([],doc([L,extrude('extrude2','sketch1','body3',5),rect('sketch4','XY',5,5,10,10,'b'),extrude('extrude5','sketch4','body6',5)]));
 assert.equal(r.contacts.length,1);
 const c=r.contacts[0],ps=c.patches;
 assert.equal(ps.length,2);near(c.area_mm2,100,'pair area');
 // in the order of body3's faces, which `faces` also follows
 const expect={[JSON.stringify([0,1,0])]:[10,5,2.5],[JSON.stringify([1,0,0])]:[5,10,2.5]};
 for(const p of ps){
  assert.equal(p.surface,'plane');near(p.area_mm2,50,'patch area');
  const n=p.normal.map(v=>Math.round(v));const want=expect[JSON.stringify(n)];
  assert.ok(want,`normal ${p.normal}`);near3(p.normal,n,'normal');near3(p.centroid_mm,want,'centroid');
 }
});

test('a cylinder patch: its normal is the axis, its centroid on the axis for a full ring',opts,()=>{
 // a 20 x 20 x 5 plate with a hole of radius 5; a shaft of radius 5 from z = 2 to 7 covers z 2..5
 const plate=rect('sketch1','XY',-10,-10,20,20,'a'),hole=circle('x','XY',0,0,5,'h');
 plate.points.push(...hole.points);plate.circles.push(...hole.circles);plate.constraints.push(...hole.constraints);
 const r=run([],doc([plate,extrude('extrude2','sketch1','body3',5),circle('sketch4','wp9',0,0,5,'s'),extrude('extrude5','sketch4','body6',5)],at(2)));
 const ps=r.contacts[0].patches;
 assert.ok(ps.every(p=>p.surface==='cylinder'),JSON.stringify(ps));
 near(ps.reduce((s,p)=>s+p.area_mm2,0),30*Math.PI,'area');
 for(const p of ps)assert.ok(across(p.normal,[0,0,1])<=1e-12,`axis ${p.normal}`);
 assert.equal(ps.length,1);near3(ps[0].centroid_mm,[0,0,3.5],'centroid',1e-9);
});

test('another surface: the area-weighted mean outward normal and the area centroid',opts,()=>{
 // a frustum r 5 -> 3 over y 0..6 in a matching conical seat: the mean outward normal of the frustum's
 // side is +y (the radial parts cancel), its centroid on the axis at y = h (r1 + 2 r2) / (3 (r1 + r2)) = 2.75
 const male={op:'sketch',id:'sketch1',plane:'XY',points:[['a',[0.1,0]],['b',[5.2,0]],['c',[3.1,6.1]],['d',[0,5.9]]].map(([id,xy])=>({id,xy})),
  lines:[['m1','a','b'],['m2','b','c'],['m3','c','d'],['m4','d','a']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('o','origin',{point:'a'}),k('mh','horizontal',{line:'m1'}),k('ml','length',{line:'m1',value:5}),k('mv','vertical',{line:'m4'}),
   k('mz','length',{line:'m4',value:6}),k('mt','horizontal',{line:'m3'}),k('mx','coordinate',{point:'c',axis:'x',value:3})]};
 const female={op:'sketch',id:'sketch4',plane:'XY',points:[['e',[5.1,0]],['f',[10.2,0]],['g',[9.9,6.1]],['h',[3.2,5.8]]].map(([id,xy])=>({id,xy})),
  lines:[['f1','e','f'],['f2','f','g'],['f3','g','h'],['f4','h','e']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('ex','coordinate',{point:'e',axis:'x',value:5}),k('ey','coordinate',{point:'e',axis:'y',value:0}),k('fh','horizontal',{line:'f1'}),
   k('fl','length',{line:'f1',value:5}),k('fv','vertical',{line:'f2'}),k('fz','length',{line:'f2',value:6}),k('ft','horizontal',{line:'f3'}),
   k('hx','coordinate',{point:'h',axis:'x',value:3})]};
 const r=run([],doc([male,revolve('revolve2','sketch1','body3'),female,revolve('revolve5','sketch4','body6')]));
 const ps=r.contacts[0].patches;
 assert.ok(ps.every(p=>p.surface==='other'),JSON.stringify(ps));
 near(ps.reduce((s,p)=>s+p.area_mm2,0),8*Math.PI*Math.sqrt(40),'area');
 assert.equal(ps.length,1);
 // the tessellation's mean normal: within 1e-6 rad of +y, well inside section 1.2's 1e-3 rad
 assert.ok(across(ps[0].normal,[0,1,0])<=1e-6&&ps[0].normal[1]>0,`normal ${ps[0].normal}`);
 near3(ps[0].centroid_mm,[0,2.75,0],'centroid',1e-9);
});
