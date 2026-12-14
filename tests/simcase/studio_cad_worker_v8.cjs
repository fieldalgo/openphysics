// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The worker's version 8 feature steps (CAD document version 8, sections 3 to 6): shells, patterns
// and drafts, with their face references, directions and refusals. Expected volumes and areas are
// closed forms of the 20 x 10 x 5 mm plate and of a 40 x 40 x 5 mm plate with holes (the stage 5b
// cases S1, S5, D1, D5, D6, L1, L3, C1, L8). Skipped without OPENPHYSICS_CAD_WORKER; a skip is not a
// pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function run(args,input){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const near=(a,b,what,rel=1e-9)=>assert.ok(Math.abs(a-b)<=rel*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);
const k=(id,kind,f)=>({id,kind,...f});
function rect(id,plane,x,y,w,h,p){
 const n=['a','b','c','d'].map(s=>p+s),xy=[[x,y],[x+w,y],[x+w,y+h],[x,y+h]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.1)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:x}),k(p+'y','coordinate',{point:n[0],axis:'y',value:y}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:w}),k(p+'h','length',{line:l[1][0],value:h})]};
}
const point=(id,plane,p,x,y)=>({op:'sketch',id,plane,points:[{id:p,xy:[x+0.1,y-0.1]}],lines:[],arcs:[],circles:[],
 constraints:[k(p+'x','coordinate',{point:p,axis:'x',value:x}),k(p+'y','coordinate',{point:p,axis:'y',value:y})]});
const extrude=(id,sketch,body,depth,operation='new')=>({op:'extrude',id,sketch,body,operation,depth,flip:false});
const hole=(id,sketch,diameter)=>({op:'hole',id,sketch,body:'body3',diameter,depth:'through'});
const doc=(commands,workplanes=[])=>({format:'openphysics-cad',version:8,name:'Part',unit:'mm',next_id:100,files:[],
 workplanes,commands,materials:[],bodies:[],interfaces:[],conditions:[]});
const top={id:'wp9',on_face:'body3/extrude2/sketch1/end',offset:0};
// The plate: 20 x 10 x 5 mm from the origin; sides a1 (y = 0), a2 (x = 20), a3 (y = 10), a4 (x = 0).
const P='body3/extrude2/sketch1/';
const plate=(...more)=>doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),...more],[top]);
// A 2 x 10 x 6 mm fin on the plate's top at x = 2 to 4 (its sides at y = 0 and 10 merge with the plate's).
const fin=(...more)=>plate(rect('sketch4','wp9',2,0,2,10,'f'),extrude('extrude5','sketch4','body3',6,'join'),...more);
// The 40 x 40 x 5 mm plate about the origin with a 4 mm through hole at (12, 0) and a 2 mm one at (6, 0).
const holes=(...more)=>doc([rect('sketch1','XY',-20,-20,40,40,'a'),extrude('extrude2','sketch1','body3',5),
 point('sketch5','wp9','p6',12,0),hole('hole7','sketch5',4),point('sketch8','wp9','q',6,0),hole('hole9','sketch8',2),...more],[top]);
const volume=r=>r.bodies.reduce((s,b)=>s+b.measure.volume,0);
const faces=r=>r.bodies.flatMap(b=>b.face_table);
const areas=r=>Object.fromEntries(faces(r).filter(f=>f.reference).map(f=>[f.reference,f.area_mm2]));
const refused=(r,code,path,params)=>{
 assert.equal(r.ok,false,`expected ${code}`);assert.equal(r.code,code,r.refused);
 if(path!==undefined)assert.equal(r.path,path);
 for(const [key,value] of Object.entries(params??{}))assert.deepEqual(r.params?.[key],value,key);
};
const shell=(thickness,open)=>({op:'shell',id:'shell20',body:'body3',thickness,open});
const draft=(angle,neutral,faces,flip=false)=>({op:'draft',id:'draft20',body:'body3',angle,neutral,flip,faces});
const linear=(direction,spacing,count,features=['extrude5'])=>({op:'pattern',id:'pattern20',body:'body3',features,kind:'linear',direction,spacing,count});
const circular=(axis,angle,count,features=['hole9'])=>({op:'pattern',id:'pattern20',body:'body3',features,kind:'circular',axis,angle,count});

test('a shell hollows inward: the outer faces keep their references, each inner wall is named by its outer face, the rim by none',opts,()=>{
 const r=run([],plate(shell(1,[P+'end'])));
 assert.ok(r.ok,r.refused);
 near(volume(r),1000-18*8*4,'V = abc - (a - 2t)(b - 2t)(c - t)');
 const a=areas(r);
 near(a[P+'start'],200,'the outer bottom');near(a[P+'side/a1'],100,'an outer side');
 near(a['body3/shell20/inner/extrude2/sketch1/start'],144,'the inner floor');
 near(a['body3/shell20/inner/extrude2/sketch1/side/a2'],32,'an inner wall (8 x 4)');
 assert.equal(a[P+'end'],undefined,'the open face is gone');
 const rim=faces(r).filter(f=>!f.reference);
 assert.equal(rim.length,1);near(rim[0].area_mm2,200-144,'the rim has no source');
 refused(run([],plate(shell(5,[P+'end']))),'CAD_SHELL','/commands/2',{reason:'too_thick'});
 refused(run([],plate(shell(1,[P+'nope']))),'CAD_REF_UNRESOLVED','/commands/2/open/0');
});

test('a draft tilts a side about the neutral plane; a face across the pull or off the neutral plane is refused before the kernel',opts,()=>{
 const r=run([],plate(draft(5,'XY',[P+'side/a2'])));
 assert.ok(r.ok,r.refused);
 near(volume(r),1000-0.5*25*Math.tan(5*Math.PI/180)*10,'V = 1000 - h^2 tan(5 deg) L / 2');
 near(volume(run([],plate(draft(5,'XY',[P+'side/a2'],true)))),1000+0.5*25*Math.tan(5*Math.PI/180)*10,'flipped: the side leans out');
 refused(run([],plate(draft(5,'XY',[P+'end']))),'CAD_DRAFT','/commands/2',{reason:'pull',face:P+'end'});
 const raised=doc([rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),draft(5,'wp9',[P+'side/a2'])],
  [{id:'wp9',origin:[0,0,10],x_axis:[1,0,0],normal:[0,0,1]}]);
 refused(run([],raised),'CAD_DRAFT','/commands/2',{reason:'neutral',face:P+'side/a2'});
});

test('a linear pattern repeats a fin along a plane axis or a face normal; each copy is named by its number',opts,()=>{
 const r=run([],fin(linear({plane:'XY',axis:'x',flip:false},6,3)));
 assert.ok(r.ok,r.refused);
 near(volume(r),1000+3*120,'three fins of 2 x 10 x 6');
 const a=areas(r);
 for(const n of [1,2])near(a[`body3/pattern20/${n}/extrude5/sketch4/end`],20,`copy ${n}'s end`);
 // The side a2 (x = 20) points along +x, as the plane's x axis does.
 near(volume(run([],fin(linear({face:P+'side/a2',flip:false},6,3)))),1360,'along the face normal');
 // Reversed, the first copy leaves the plate: the body falls apart at copy 1.
 refused(run([],fin(linear({face:P+'side/a2',flip:true},6,3))),'CAD_PATTERN','/commands/4',{reason:'disconnected',copy:1,feature:'extrude5'});
 refused(run([],fin(linear({face:P+'side/nope',flip:false},6,3))),'CAD_REF_UNRESOLVED','/commands/4/direction/face');
});

test('a circular pattern turns copies about a hole axis in the drilling direction; a planar face or a copy has no axis',opts,()=>{
 const r=run([],holes(circular({face:'body3/hole7/sketch5/wall/p6',flip:false},360,4)));
 assert.ok(r.ok,r.refused);
 near(volume(r),8000-20*Math.PI-4*5*Math.PI,'the plate less one 4 mm and four 2 mm holes');
 const walls=Object.fromEntries(faces(r).filter(f=>f.surface==='cylinder').map(f=>[f.reference,f.centroid_mm]));
 // About (12, 0) along -z: a right-handed quarter turn takes (6, 0) to (12, 6).
 const c1=walls['body3/pattern20/1/hole9/sketch8/wall/q'];near(c1[0],12,'copy 1 x');near(c1[1],6,'copy 1 y');
 const c2=walls['body3/pattern20/2/hole9/sketch8/wall/q'];near(c2[0],18,'copy 2 x');near(c2[1],0,'copy 2 y');
 const flipped=run([],holes(circular({face:'body3/hole7/sketch5/wall/p6',flip:true},90,2)));
 const f1=faces(flipped).find(f=>f.reference==='body3/pattern20/1/hole9/sketch8/wall/q').centroid_mm;
 near(f1[1],-6,'flipped: about +z, (6, 0) goes to (12, -6)');
 refused(run([],holes(circular({face:P+'end',flip:false},360,4))),'CAD_PLANE_FACE','/commands/6/axis/face');
 const copied=holes(circular({plane:'XY',axis:'normal',flip:false},360,6,['hole7']),
  {...circular({face:'body3/pattern20/1/hole7/sketch5/wall/p6',flip:false},360,2),id:'pattern21'});
 refused(run([],copied),'CAD_PLANE_FACE','/commands/7/axis/face');
});

test('a mirror copies a fin across a plane; a workplane cannot stand on a copy, an inner wall or a drafted face',opts,()=>{
 const mirrored=fin({op:'pattern',id:'pattern20',body:'body3',features:['extrude5'],kind:'mirror',plane:'wp30'});
 mirrored.workplanes.push({id:'wp30',origin:[10,0,0],x_axis:[0,1,0],normal:[1,0,0]});
 const r=run([],mirrored);
 assert.ok(r.ok,r.refused);
 near(volume(r),1240,'the fin and its mirror at x = 16 to 18');
 near(r.bodies[0].measure.bbox.max[2],11,'the copy stands on the plate');
 const on=(face,...more)=>{
  const d=fin(...more,point('sketch30','wp30','z',0,0));d.workplanes.push({id:'wp30',on_face:face,offset:0});return d;
 };
 refused(run([],on('body3/pattern20/1/extrude5/sketch4/end',linear({plane:'XY',axis:'x',flip:false},10,2))),'CAD_PLANE_FACE','/workplanes/1/on_face');
 refused(run([],on(P+'side/a2',draft(5,'XY',[P+'side/a2']))),'CAD_PLANE_FACE','/workplanes/1/on_face');
 refused(run([],on('body3/shell20/inner/extrude2/sketch1/side/a2',shell(0.5,[P+'start']))),'CAD_PLANE_FACE','/workplanes/1/on_face');
});

test('hole copies are the original tools moved: a floor keeps its depth, a through copy below the top goes through from its own plane',opts,()=>{
 // A 2 mm hole at (-10, 0) in the 40 x 40 x 5 mm plate, with two copies 10 mm apart along x.
 const plate=(depth,direction,workplanes=[top])=>doc([rect('sketch1','XY',-20,-20,40,40,'a'),extrude('extrude2','sketch1','body3',5),
  point('sketch5','wp9','p6',-10,0),{...hole('hole7','sketch5',2),depth},
  {op:'pattern',id:'pattern20',body:'body3',features:['hole7'],kind:'linear',direction,spacing:Math.hypot(10,2),count:3}],workplanes);
 const walls=r=>Object.fromEntries(faces(r).filter(f=>f.surface==='cylinder').map(f=>[f.reference,f]));
 // A blind hole 2 mm deep: every copy's floor lies 2 mm below the top (the tools are not lengthened).
 const blind=run([],plate(2,{plane:'XY',axis:'x',flip:false}));
 assert.ok(blind.ok,blind.refused);
 near(volume(blind),8000-3*2*Math.PI,'three blind holes of pi r^2 2');
 const floors=faces(blind).filter(f=>f.reference?.includes('/floor/'));
 assert.equal(floors.length,3);
 for(const f of floors){near(f.area_mm2,Math.PI,'a floor of radius 1');near(f.centroid_mm[2],3,'its depth');}
 // Through holes copied along (10, 0, -2): copy 1's plane lies at z = 3 and copy 2's at z = 1, so
 // they cut 3 mm and 1 mm. Their tools are built to the original's reach from z = 5 and moved: the
 // extra 2 mm and 4 mm lie below the plate, where there is nothing to cut.
 const down={id:'wp30',origin:[0,0,0],x_axis:[10,0,-2],normal:[2,0,10]};
 const through=run([],plate('through',{plane:'wp30',axis:'x',flip:false},[top,down]));
 assert.ok(through.ok,through.refused);
 near(volume(through),8000-(5+3+1)*Math.PI,'cuts of 5, 3 and 1 mm');
 const w=walls(through);
 near(w['body3/hole7/sketch5/wall/p6'].area_mm2,2*Math.PI*5,'the original wall');
 near(w['body3/pattern20/1/hole7/sketch5/wall/p6'].area_mm2,2*Math.PI*3,'copy 1 from z = 3');
 near(w['body3/pattern20/2/hole7/sketch5/wall/p6'].area_mm2,2*Math.PI*1,'copy 2 from z = 1');
});

test('meshing refuses a model whose holes and pattern copies pass the time estimate F = 400',opts,()=>{
 // Version 9 section 7: F counts the analytic curved faces of every hole's tools and every pattern
 // copy's, before their boolean, in a replay for meshing only. A hole of 16 points patterned 25 times
 // is F = 16 + 24 x 16 = 400 and meshes; one more hole of one point is F = 401 and is refused before
 // its boolean with CAD_MESH_LIMIT {reason: time, estimate, limit}. A replay that is not for meshing
 // builds both.
 const L=262,W=12;
 const pts=(id,coords)=>({op:'sketch',id,plane:'wp9',points:coords.map(([x,y],i)=>({id:`${id}p${i}`,xy:[x,y]})),lines:[],arcs:[],circles:[],
  constraints:coords.flatMap(([x,y],i)=>[k(`${id}x${i}`,'coordinate',{point:`${id}p${i}`,axis:'x',value:x}),k(`${id}y${i}`,'coordinate',{point:`${id}p${i}`,axis:'y',value:y})])});
 const grid=Array.from({length:16},(_,i)=>[2+2*(i%4),3+2*Math.floor(i/4)]);
 const model=extra=>doc([rect('sketch1','XY',0,0,L,W,'a'),{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:2,flip:false},
  pts('sketch4',grid),{op:'hole',id:'hole5',sketch:'sketch4',body:'body3',diameter:0.5,depth:'through'},
  {op:'pattern',id:'pattern6',body:'body3',features:['hole5'],kind:'linear',direction:{plane:'XY',axis:'x',flip:false},spacing:10,count:25},
  ...(extra?[pts('sketch7',[[255,3]]),{op:'hole',id:'hole8',sketch:'sketch7',body:'body3',diameter:0.5,depth:'through'}]:[])],
  [{id:'wp9',on_face:'body3/extrude2/sketch1/end',offset:0}]);
 const meshed=run(['--plc','--h-mm=10'],model(false));
 assert.equal(meshed.ok,true,meshed.refused);
 const over=run(['--plc','--h-mm=10'],model(true));
 assert.deepEqual([over.ok,over.code,over.params],[false,'CAD_MESH_LIMIT',{reason:'time',estimate:401,limit:400}]);
 assert.equal(run([],model(true)).ok,true,'a replay that is not for meshing is not refused');
});
