// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Worker protocol 5 (CAD document version 6, section 5): every model reply lists the touching
// pairs of bodies with their exact contact area and the faces that meet in it, and each face that
// a contact area covers carries its exposed area. Expected areas are closed forms written by hand.
// Skipped without OPENPHYSICS_CAD_WORKER; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function replay(doc){
 const job=spawnSync(WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:60000});
 assert.equal(job.status,0,job.stderr);const r=JSON.parse(job.stdout);assert.ok(r.ok,`${r.code} ${r.refused}`);return r;
}
const near=(a,b,what)=>assert.ok(Math.abs(a-b)<=1e-9*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);
const doc=(commands,workplanes=[])=>({format:'openphysics-cad',version:5,name:'Contacts',unit:'mm',next_id:100,workplanes,commands,conditions:[]});
const k=(id,kind,f)=>({id,kind,...f});
/** A w x h rectangle sketch with its corner at (x, y); IDs prefixed by `p`. */
function rect(id,plane,x,y,w,h,p){
 const n=['a','b','c','d'].map(s=>p+s),xy=[[x,y],[x+w,y],[x+w,y+h],[x,y+h]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.1)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:x}),k(p+'y','coordinate',{point:n[0],axis:'y',value:y}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:w}),k(p+'h','length',{line:l[1][0],value:h})]};
}
/** A circle of radius r at (x, y). */
function circle(id,plane,x,y,r,p){
 return {op:'sketch',id,plane,points:[{id:p+'c',xy:[x+0.1,y]}],lines:[],arcs:[],circles:[{id:p+'rim',center:p+'c',r:r+0.2}],
  constraints:[k(p+'x','coordinate',{point:p+'c',axis:'x',value:x}),k(p+'y','coordinate',{point:p+'c',axis:'y',value:y}),k(p+'r','radius',{curve:p+'rim',value:r})]};
}
const extrude=(id,sketch,body,depth)=>({op:'extrude',id,sketch,body,operation:'new',depth,flip:false});
const revolve=(id,sketch,body)=>({op:'revolve',id,sketch,body,operation:'new',axis:'y',angle:360,flip:false});
const at=(z)=>[{id:'wp9',origin:[0,0,z],x_axis:[1,0,0],normal:[0,0,1]}];
const P='body3/extrude2/sketch1/',Q='body6/extrude5/sketch4/';
/** The exposed area of a face, or undefined when the whole face is exposed. */
const exposed=(r,body,ref)=>r.bodies.find(b=>b.id===body).face_table.find(f=>f.reference===ref).exposed_area_mm2;

test('two boxes touching on part of a face: the contact area, its faces and the exposed parts',opts,()=>{
 // a 20 x 10 x 5 box and a 20 x 10 box on top of it shifted by (10, 5): a 10 x 5 contact
 const r=replay(doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),
  rect('sketch4','wp9',10,5,20,10,'b'),extrude('extrude5','sketch4','body6',5)],at(5)));
 assert.equal(r.protocol,10);assert.equal(r.contacts.length,1);
 const c=r.contacts[0];
 assert.deepEqual([c.bodies,c.tag,c.faces],[['body3','body6'],'~body3|body6',[[P+'end',Q+'start']]]);
 near(c.area_mm2,50,'contact');near(exposed(r,'body3',P+'end'),150,'exposed end');near(exposed(r,'body6',Q+'start'),150,'exposed start');
 assert.equal(exposed(r,'body3',P+'start'),undefined,'an untouched face has no exposed_area_mm2');
});

test('a whole side face in contact is covered: exposed area 0',opts,()=>{
 const r=replay(doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),
  rect('sketch4','XY',20,0,10,10,'b'),extrude('extrude5','sketch4','body6',5)]));
 assert.deepEqual(r.contacts.map(c=>c.faces),[[[P+'side/a2',Q+'side/b4']]]);
 near(r.contacts[0].area_mm2,50,'contact');
 assert.equal(exposed(r,'body3',P+'side/a2'),0);assert.equal(exposed(r,'body6',Q+'side/b4'),0);
});

test('bodies apart, meeting along an edge only, or overlapping do not touch',opts,()=>{
 const base=[rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5)];
 assert.deepEqual(replay(doc([...base,rect('sketch4','XY',30,0,5,5,'b'),extrude('extrude5','sketch4','body6',5)])).contacts,[]);
 assert.deepEqual(replay(doc([...base,rect('sketch4','wp9',20,10,5,5,'b'),extrude('extrude5','sketch4','body6',5)],at(5))).contacts,[]);
 // overlapping volumes are refused for meshing (section 8), never listed as touching
 assert.deepEqual(replay(doc([...base,rect('sketch4','XY',10,5,20,10,'b'),extrude('extrude5','sketch4','body6',5)])).contacts,[]);
});

test('a shaft through part of a hole: a cylindrical contact of 2 pi r h',opts,()=>{
 // a 20 x 20 x 5 plate with a hole of radius 5; a shaft of radius 5 from z = 2 to 7 covers 3 mm
 const plate=rect('sketch1','XY',-10,-10,20,20,'a'),hole=circle('x','XY',0,0,5,'h');
 plate.points.push(...hole.points);plate.circles.push(...hole.circles);plate.constraints.push(...hole.constraints);
 const r=replay(doc([plate,extrude('extrude2','sketch1','body3',5),circle('sketch4','wp9',0,0,5,'s'),extrude('extrude5','sketch4','body6',5)],at(2)));
 assert.deepEqual(r.contacts.map(c=>c.faces),[[[P+'side/hrim',Q+'side/srim']]]);
 near(r.contacts[0].area_mm2,30*Math.PI,'contact');
 // each wall is 2 pi 5 5 = 50 pi; 30 pi of it is covered
 near(exposed(r,'body3',P+'side/hrim'),20*Math.PI,'hole wall');near(exposed(r,'body6',Q+'side/srim'),20*Math.PI,'shaft side');
});

test('cone in a matching conical seat and a hemisphere in a matching cup',opts,()=>{
 // frustum r 5 -> 3 over height 6 revolved about the sketch y axis, in a ring whose inner face is
 // the same cone: lateral area pi (5 + 3) sqrt(2^2 + 6^2)
 const male={op:'sketch',id:'sketch1',plane:'XY',points:[['a',[0.1,0]],['b',[5.2,0]],['c',[3.1,6.1]],['d',[0,5.9]]].map(([id,xy])=>({id,xy})),
  lines:[['m1','a','b'],['m2','b','c'],['m3','c','d'],['m4','d','a']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('o','origin',{point:'a'}),k('mh','horizontal',{line:'m1'}),k('ml','length',{line:'m1',value:5}),k('mv','vertical',{line:'m4'}),
   k('mz','length',{line:'m4',value:6}),k('mt','horizontal',{line:'m3'}),k('mx','coordinate',{point:'c',axis:'x',value:3})]};
 const female={op:'sketch',id:'sketch4',plane:'XY',points:[['e',[5.1,0]],['f',[10.2,0]],['g',[9.9,6.1]],['h',[3.2,5.8]]].map(([id,xy])=>({id,xy})),
  lines:[['f1','e','f'],['f2','f','g'],['f3','g','h'],['f4','h','e']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('ex','coordinate',{point:'e',axis:'x',value:5}),k('ey','coordinate',{point:'e',axis:'y',value:0}),k('fh','horizontal',{line:'f1'}),
   k('fl','length',{line:'f1',value:5}),k('fv','vertical',{line:'f2'}),k('fz','length',{line:'f2',value:6}),k('ft','horizontal',{line:'f3'}),
   k('hx','coordinate',{point:'h',axis:'x',value:3})]};
 const cone=replay(doc([male,revolve('revolve2','sketch1','body3'),female,revolve('revolve5','sketch4','body6')]));
 assert.equal(cone.contacts.length,1);near(cone.contacts[0].area_mm2,8*Math.PI*Math.sqrt(40),'cone contact');
 // hemisphere of radius 5 in a cup whose inner face is the same sphere: area 2 pi r^2
 const ball={op:'sketch',id:'sketch1',plane:'XY',points:[['o',[0,0.1]],['p',[5.1,0]],['q',[0.1,5.2]]].map(([id,xy])=>({id,xy})),
  lines:[['b1','o','p'],['b2','q','o']].map(([id,start,end])=>({id,start,end})),arcs:[{id:'ba',center:'o',start:'p',end:'q'}],circles:[],
  constraints:[k('bo','origin',{point:'o'}),k('bh','horizontal',{line:'b1'}),k('bl','length',{line:'b1',value:5}),k('bv','vertical',{line:'b2'})]};
 const cup={op:'sketch',id:'sketch4',plane:'XY',points:[['co',[0.1,0]],['cp',[5.1,0.1]],['cr',[8.2,0]],['cs',[7.9,8.1]],['ct',[0.1,7.8]],['cq',[0,4.9]]].map(([id,xy])=>({id,xy})),
  lines:[['c1','cp','cr'],['c2','cr','cs'],['c3','cs','ct'],['c4','ct','cq']].map(([id,start,end])=>({id,start,end})),
  arcs:[{id:'ca',center:'co',start:'cp',end:'cq'}],circles:[],
  constraints:[k('coo','origin',{point:'co'}),k('cpx','coordinate',{point:'cp',axis:'x',value:5}),k('cpy','coordinate',{point:'cp',axis:'y',value:0}),
   k('ch','horizontal',{line:'c1'}),k('cl','length',{line:'c1',value:3}),k('cv','vertical',{line:'c2'}),k('cz','length',{line:'c2',value:8}),
   k('ct3','horizontal',{line:'c3'}),k('ctx','coordinate',{point:'ct',axis:'x',value:0}),k('cv4','vertical',{line:'c4'})]};
 const sphere=replay(doc([ball,revolve('revolve2','sketch1','body3'),cup,revolve('revolve5','sketch4','body6')]));
 assert.equal(sphere.contacts.length,1);near(sphere.contacts[0].area_mm2,50*Math.PI,'sphere contact');
});

test('a stack of three boxes: each touching pair once, in the order of the new features',opts,()=>{
 const r=replay(doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),
  rect('sketch4','wp9',0,0,20,10,'b'),extrude('extrude5','sketch4','body6',5),
  rect('sketch7','wp8',0,0,20,10,'c'),extrude('extrude8','sketch7','body9',5)],[...at(5),{id:'wp8',origin:[0,0,10],x_axis:[1,0,0],normal:[0,0,1]}]));
 assert.deepEqual(r.contacts.map(c=>c.bodies),[['body3','body6'],['body6','body9']]);
 for(const c of r.contacts)near(c.area_mm2,200,c.tag);
 assert.equal(exposed(r,'body6',Q+'start'),0);assert.equal(exposed(r,'body6',Q+'end'),0);
});

test('meshing refuses overlapping bodies by name before anything else about the bodies',opts,()=>{
 const d=doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),
  rect('sketch4','XY',10,5,20,10,'b'),extrude('extrude5','sketch4','body6',5)]);
 const job=spawnSync(WORKER,['--plc'],{input:JSON.stringify(d),encoding:'utf8',timeout:60000});
 const r=JSON.parse(job.stdout);
 assert.deepEqual([r.ok,r.code,r.params],[false,'CAD_MESH_UNSUPPORTED',{reason:'overlap',bodies:['body3','body6']}]);
});
