// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The worker's version 7 feature steps (CAD document version 7, sections 4 to 7): imports from an
// embedded STEP file, fillets and chamfers on edges named by their two faces, face offsets and
// deletions, with their face references and refusals. Expected volumes and areas are closed forms
// of the 20 x 10 x 5 mm plate (the stage 5 corpus, tests/simcase/cad_part_cases.json, cases F1,
// F2, F6-F10, F12, E1-E3, E5, U6, J6, J7). STEP files are made by the worker's own --step-export,
// which studio_cad_step.cjs checks. Skipped without OPENPHYSICS_CAD_WORKER; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process'),crypto=require('node:crypto');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};
const CORPUS=require('./cad_parametric_cases.json');

function run(args,input){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const near=(a,b,what,rel=1e-9)=>assert.ok(Math.abs(a-b)<=rel*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);
const v7=doc=>run(['--upgrade'],doc).document;
const k=(id,kind,f)=>({id,kind,...f});
function rect(id,plane,x,y,w,h,p){
 const n=['a','b','c','d'].map(s=>p+s),xy=[[x,y],[x+w,y],[x+w,y+h],[x,y+h]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.1)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:x}),k(p+'y','coordinate',{point:n[0],axis:'y',value:y}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:w}),k(p+'h','length',{line:l[1][0],value:h})]};
}
const extrude=(id,sketch,body,depth)=>({op:'extrude',id,sketch,body,operation:'new',depth,flip:false});
// The plate: 20 x 10 x 5 mm from the origin; sides a1 (y = 0), a2 (x = 20), a3 (y = 10), a4 (x = 0).
const P='body3/extrude2/sketch1/';
const plate=()=>v7({format:'openphysics-cad',version:5,name:'Plate',unit:'mm',next_id:100,workplanes:[],conditions:[],
 commands:[rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5)]});
const withCommand=(doc,cmd)=>({...doc,commands:[...doc.commands,cmd]});
const edge=(id,a,b)=>({id,faces:[P+a,P+b]});
const fillet=(radius,edges)=>({op:'fillet',id:'fillet4',body:'body3',radius,edges});
const areas=r=>Object.fromEntries(r.bodies.flatMap(b=>b.face_table.filter(f=>f.reference).map(f=>[f.reference,f.area_mm2])));
const refused=(r,code,path,params)=>{
 assert.equal(r.ok,false,`expected ${code}`);assert.equal(r.code,code,r.refused);
 if(path!==undefined)assert.equal(r.path,path);
 for(const [key,value] of Object.entries(params??{}))assert.deepEqual(r.params?.[key],value,key);
};

test('a fillet or chamfer of one edge removes its closed-form volume; the round is named by its edge entry',opts,()=>{
 const r=run([],withCommand(plate(),fillet(2,[edge('e5','side/a2','side/a3')])));
 assert.ok(r.ok,r.refused);
 near(r.bodies[0].measure.volume,980+5*Math.PI,'fillet volume (1 - pi/4) r^2 L removed');
 const a=areas(r);
 near(a['body3/fillet4/round/e5'],5*Math.PI,'the round: a quarter cylinder');
 near(a[P+'side/a2'],40,'side x = 20 loses r L');near(a[P+'side/a3'],90,'side y = 10 loses r L');
 near(a[P+'end'],196+Math.PI,'each cap loses (4 - pi)');
 // Either order of the two faces names the same edge.
 const swapped=run([],withCommand(plate(),fillet(2,[edge('e5','side/a3','side/a2')])));
 near(swapped.bodies[0].measure.volume,980+5*Math.PI,'faces in the other order');
 const c=run([],withCommand(plate(),{op:'chamfer',id:'chamfer4',body:'body3',distance:2,edges:[edge('e5','side/a2','side/a3')]}));
 assert.ok(c.ok,c.refused);
 near(c.bodies[0].measure.volume,1000-2*2*5/2,'chamfer volume c^2 L / 2 removed');
 near(areas(c)['body3/chamfer4/bevel/e5'],2*Math.SQRT2*5,'the bevel: c sqrt 2 by L');
});

test('rounding all twelve edges names each round; the corner balls where three meet have no reference',opts,()=>{
 const pairs=[['end','side/a1'],['end','side/a2'],['end','side/a3'],['end','side/a4'],['start','side/a1'],['start','side/a2'],
  ['start','side/a3'],['start','side/a4'],['side/a1','side/a2'],['side/a2','side/a3'],['side/a3','side/a4'],['side/a4','side/a1']];
 const r=run([],withCommand(plate(),fillet(1,pairs.map(([a,b],i)=>edge('e'+(5+i),a,b)))));
 assert.ok(r.ok,r.refused);
 const [a,b,c,q]=[20,10,5,1],[x,y,z]=[a-2*q,b-2*q,c-2*q];
 near(r.bodies[0].measure.volume,x*y*z+2*q*(x*y+y*z+x*z)+Math.PI*q*q*(x+y+z)+4/3*Math.PI*q**3,'Minkowski volume of the rounded box');
 const faces=r.bodies[0].face_table;
 assert.equal(faces.filter(f=>f.reference?.startsWith('body3/fillet4/round/')).length,12,'twelve rounds');
 const balls=faces.filter(f=>f.surface==='sphere');
 assert.equal(balls.length,8);assert.ok(balls.every(f=>f.reference===null&&f.sources.length===0),'corner balls are new');
});

test('edges that do not resolve to one chain on the body are refused at the edge entry',opts,()=>{
 refused(run([],withCommand(plate(),fillet(1,[edge('e5','side/a2','side/a4')]))),'CAD_EDGE','/commands/2/edges/0',{reason:'none'});
 refused(run([],withCommand(plate(),fillet(1,[edge('e5','side/a2','side/upper')]))),'CAD_REF_UNRESOLVED','/commands/2/edges/0/faces/1');
 const two=v7({format:'openphysics-cad',version:5,name:'Two',unit:'mm',next_id:100,conditions:[],
  workplanes:[{id:'wp9',origin:[0,0,5],x_axis:[1,0,0],normal:[0,0,1]}],
  commands:[rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),rect('sketch4','wp9',5,2,6,4,'b'),extrude('extrude5','sketch4','body6',3)]});
 const other={op:'fillet',id:'fillet7',body:'body3',radius:1,edges:[{id:'e8',faces:['body6/extrude5/sketch4/side/b2','body6/extrude5/sketch4/side/b3']}]};
 refused(run([],withCommand(two,other)),'CAD_EDGE','/commands/4/edges/0',{reason:'body'});
});

test('a radius too large for the faces at the edge is refused with the largest that fits, to 3 figures',opts,()=>{
 // The edge along z between the sides 10 mm (x = 20) and 20 mm (y = 10) wide: a round of 11 runs
 // off the narrower side, so the largest that fits is in (0, 10].
 const r=run([],withCommand(plate(),fillet(11,[edge('e5','side/a2','side/a3')])));
 refused(r,'CAD_FILLET','/commands/2',{reason:'too_large'});
 const max=r.params.max_mm;
 assert.ok(max>0&&max<=10,`max_mm ${max}`);
 assert.equal(Number(max.toPrecision(3)),max,'3 significant figures');
 assert.ok(run([],withCommand(plate(),fillet(max,[edge('e5','side/a2','side/a3')]))).ok,'the largest builds');
});

test('offsets move a face along its outward normal; a delete closes a hole; an offset through the body is refused',opts,()=>{
 const offset=distance=>withCommand(plate(),{op:'offset_faces',id:'offset4',body:'body3',distance,faces:[P+'end']});
 const up=run([],offset(1));assert.ok(up.ok,up.refused);
 near(up.bodies[0].measure.volume,1200,'end cap out by 1 adds A');near(areas(up)[P+'side/a1'],120,'the sides extend');
 const down=run([],offset(-1));assert.ok(down.ok,down.refused);near(down.bodies[0].measure.volume,800,'in by 1 removes A');
 refused(run([],offset(-5)),'CAD_FACE_EDIT','/commands/2',{reason:'kernel'});
 const holed=v7(CORPUS.fixtures.plate_hole),model=run([],holed);
 const wall=model.bodies[0].face_table.find(f=>f.surface==='cylinder');
 const deleted=run([],withCommand(holed,{op:'delete_faces',id:'delete90',body:'body3',faces:[wall.reference]}));
 assert.ok(deleted.ok,deleted.refused);
 const box=model.bodies[0].measure.bbox,[w,h,t]=[0,1,2].map(i=>box.max[i]-box.min[i]);
 near(deleted.bodies[0].measure.volume,w*h*t,'the hole is filled');
 assert.equal(deleted.bodies[0].face_table.length,6);
});

// A STEP file of the plate, made by the worker's own export, and a document importing from it.
function stepFile(text){return {id:'file1',name:'plate.step',sha256:crypto.createHash('sha256').update(text,'utf8').digest('hex'),bytes:Buffer.byteLength(text,'utf8'),text};}
function importing(text,item,occurrence=[0]){
 return {format:'openphysics-cad',version:7,name:'Imported',unit:'mm',next_id:10,files:[stepFile(text)],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item,occurrence}],materials:[],bodies:[],interfaces:[],conditions:[]};
}

test('an import makes the listed solid with its STEP faces as references, and the reply says where it came from',opts,()=>{
 const text=run(['--step-export'],plate()).text,listed=run(['--step-list'],{protocol:8,text}).solids;
 assert.equal(listed.length,1);
 const r=run([],importing(text,listed[0].item,listed[0].occurrence));
 assert.ok(r.ok,r.refused);
 const body=r.bodies[0];
 near(body.measure.volume,1000,'the plate');
 // the import's provenance, and its volume check (v16 section 4.10): the sound plate does not exceed its bound
 const {volume_check:check,...provenance}=body.import;
 assert.deepEqual(provenance,{file:'file1',item:listed[0].item,occurrence:[0],repaired:null});
 assert.deepEqual(Object.keys(check).sort(),['bound_mm3','exceeds','mesh_volume_mm3','ratio','volume_mm3']);
 assert.equal(check.exceeds,false);assert.ok(check.ratio<1e-9,`ratio ${check.ratio}`);
 near(check.volume_mm3,1000,'the kernel volume');near(check.mesh_volume_mm3,1000,'the display mesh volume');
 const faces=[...text.matchAll(/#(\d+)=ADVANCED_FACE\(/g)].map(m=>Number(m[1])).sort((a,b)=>a-b);
 const refs=body.face_table.map(f=>f.reference);
 assert.deepEqual(refs.map(x=>Number(x.match(/^body3\/import2\/face\/(\d+)$/)[1])).sort((a,b)=>a-b),faces,'each face by its ADVANCED_FACE');
 // An imported face takes a fillet and an offset like a built one.
 const [top,side]=['end','side/a2'].map(ref=>{
  const area=areas(run([],plate()))[P+ref];
  return body.face_table.find(f=>Math.abs(f.area_mm2-area)<1e-9&&(ref!=='end'||f.centroid_mm[2]>4)).reference;
 });
 const edited={...importing(text,listed[0].item),next_id:20};
 edited.commands=[...edited.commands,{op:'offset_faces',id:'offset4',body:'body3',distance:1,faces:[top]},
  {op:'chamfer',id:'chamfer5',body:'body3',distance:1,edges:[{id:'e6',faces:[top,side].sort()}]}];
 const out=run([],edited);assert.ok(out.ok,out.refused);
 near(out.bodies[0].measure.volume,1200-1*1*10/2,'offset by 1, then a 1 mm bevel along the 10 mm edge at x = 20');
});

test('an import that names no solid, or a solid that is not closed, is refused at its command',opts,()=>{
 const text=run(['--step-export'],plate()).text,item=run(['--step-list'],{protocol:8,text}).solids[0].item;
 refused(run([],importing(text,item+1)),'CAD_IMPORT','/commands/0',{reason:'item',item:item+1,occurrence:[0]});
 refused(run([],importing(text,item,[1])),'CAD_IMPORT','/commands/0',{reason:'item'});
 // The shell without its last face: read as an open body.
 const shell=text.match(/=CLOSED_SHELL\('[^']*',\(([^)]*)\)\)/);
 const open=text.replace(shell[0],shell[0].replace(shell[1],shell[1].split(',').slice(0,-1).join(',')));
 refused(run([],importing(open,item)),'CAD_IMPORT','/commands/0',{reason:'open'});
 refused(run([],importing('not a STEP file',item)),'CAD_IMPORT','/commands/0',{reason:'read'});
});

test('a vertex written up to 0.001 mm off its edges is moved to where they meet; farther off is refused',opts,()=>{
 // The plate's vertex at (20, 10, 5) re-pointed to a new point off its three edges (version 7
 // section 4, as amended in stage 5d): the worker moves it back to where the edges' lines meet,
 // so the volume is exact, and lists the move. 0.002 mm off is past the repair's gap and refused.
 // (Between 0.001 and 0.002 mm the kernel's own repair may still close this file's gap: it
 // re-centres the vertex between the edges' ends, half the offset, as the worker did before.)
 const text=run(['--step-export'],plate()).text,item=run(['--step-list'],{protocol:8,text}).solids[0].item;
 const points=[...text.matchAll(/#(\d+)=CARTESIAN_POINT\('[^']*',\(([^)]*)\)\);/g)]
  .filter(m=>m[2].split(',').map(Number).every((x,i)=>x===[20,10,5][i])).map(m=>m[1]);
 const vertex=text.match(new RegExp(`#(\\d+)=VERTEX_POINT\\('[^']*',#(${points.join('|')})\\);`));
 assert.ok(vertex,'the vertex at (20, 10, 5)');
 const next=1+Math.max(...[...text.matchAll(/^#(\d+)=/gm)].map(m=>Number(m[1])));
 const off=d=>text.replace(vertex[0],`#${vertex[1]}=VERTEX_POINT('',#${next});\n#${next}=CARTESIAN_POINT('',(${20+d[0]},${10+d[1]},${5+d[2]}));`);
 for(const d of [[5e-4,0,0],[-5e-4,0,0],[4e-4,-3e-4,2e-4],[0,0,-9.9e-4]]){
  const r=run([],importing(off(d),item));assert.ok(r.ok,`${d}: ${r.refused}`);
  const body=r.bodies[0];
  near(body.measure.volume,1000,`${d}: the plate`,1e-12);
  const {largest_gap_mm,...rest}=body.import.repaired;
  assert.deepEqual(rest,{rebuilt:0,refused:0,sewn:0,healed:false,moved_vertices:1,grown_vertices:0,grown_edges:0},String(d));
  near(largest_gap_mm,Math.hypot(...d),`${d}: the move`,1e-6);
 }
 refused(run([],importing(off([2e-3,0,0]),item)),'CAD_IMPORT','/commands/0',{reason:'invalid'});
});

test("U7's box: 0.0009 mm off is moved, 0.0011 mm off is refused, and so is a vertex whose edges do not meet",opts,()=>{
 // tests/simcase/data/cad_step/box_vertex_off.step (case U7): its vertex #29 at (20.0005, 10, 5)
 // written elsewhere. In this file's layout the kernel's own repair closes none of these gaps, so
 // the boundary is the worker's 0.001 mm. Moving the z edge's line (#69) 0.0005 mm in x leaves the
 // vertex's three lines without a common point: the worker moves nothing, and the import is
 // refused as before.
 const base=require('node:fs').readFileSync(require('node:path').join(__dirname,'data/cad_step/box_vertex_off.step'),'latin1');
 const at=(x,text=base)=>text.replace("#29=CARTESIAN_POINT('',(20.0005,10.0,5.0));",`#29=CARTESIAN_POINT('',(${x},10.0,5.0));`);
 const r=run([],importing(at('20.0009'),164));assert.ok(r.ok,r.refused);
 near(r.bodies[0].measure.volume,1000,'0.0009 mm off',1e-12);
 assert.equal(r.bodies[0].import.repaired.moved_vertices,1);
 near(r.bodies[0].import.repaired.largest_gap_mm,9e-4,'the move',1e-6);
 refused(run([],importing(at('20.0011'),164)),'CAD_IMPORT','/commands/0',{reason:'invalid'});
 const skew=base.replace("#69=CARTESIAN_POINT('',(20.0,10.0,0.0));","#69=CARTESIAN_POINT('',(20.0005,10.0,0.0));");
 assert.notEqual(skew,base);
 for(const x of ['20.0005','20.0'])refused(run([],importing(at(x,skew),164)),'CAD_IMPORT','/commands/0',{reason:'invalid'});
});
