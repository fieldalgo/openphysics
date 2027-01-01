// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Two rules of the 2D comparison (workspace-physics2d-compare.mjs) on small records, without a solve:
// - records in time pair by the same time, not by index: a shared time at another index of b is found there, and a
//   time that b does not have gives the reason and no numbers;
// - a percent is blank where |a| is round-off next to a large value of the same quantity in run a (a boundary's flow
//   rate of 1e-17 beside one of 1), not only where a is exactly zero.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const load=()=>import(STATIC+'workspace-physics2d-compare.mjs');

const inTime=values=>({adapter:'flow2d',kind:'flow.transient_navier_stokes2d',time:{unit:'s',values}});

test('records in time pair by the same time: another index of b, or no instant with the reason',async()=>{
 const C=await load();
 const a=inTime([0.5,1,1.5,2]),b=inTime([1,2]);
 assert.equal(C.sameInstant(a,1,b),0,'t = 1 s is instant 1 of a and instant 0 of b');
 assert.equal(C.sameInstant(a,3,b),1,'t = 2 s is instant 3 of a and instant 1 of b');
 assert.equal(C.sameInstant(a,0,b),null,'b has no instant at t = 0.5 s');
 assert.equal(C.sameInstant(a,2,b),null,'b has no instant at t = 1.5 s');
 const none=C.compareRuns(a,b,{instant:0,names:['Run 2','Run 1']});
 assert.equal(none.ok,false);
 assert.deepEqual(none.instant,[0,null]);
 assert.match(none.reason,/Run 1 has no instant at the shown time/);
 assert.equal(none.values,undefined,'no numbers where b has no such instant');
 assert.equal(none.boundaries,undefined);
});

test('a percent is blank where a is round-off next to a large value of the same quantity',async()=>{
 const C=await load();
 const columns=[{key:'flow_rate',title:'Flow rate',unit:'m^2/s'}];
 const rec=rows=>({adapter:'flow2d',kind:'flow.stokes2d',boundary:{columns,rows}});
 const a=rec([{name:'inlet',flow_rate:1},{name:'wall',flow_rate:1e-17}]);
 const b=rec([{name:'inlet',flow_rate:1.5},{name:'wall',flow_rate:-2e-17}]);
 const t=C.compareBoundaries(a,b),cell=name=>t.rows.find(r=>r.name===name).cells.flow_rate;
 assert.equal(cell('inlet').percent,50);
 assert.equal(cell('wall').a,1e-17);
 assert.equal(cell('wall').diff,-3e-17);
 assert.equal(cell('wall').percent,null,'|a| = 1e-17 is below 1e-12 of 1: no "-300 %"');
 assert.equal(C.differenceCells(cell('wall'))[3],'');
 // the same small value with no large one beside it is a quantity of its own size: its percent is kept
 const small=C.compareBoundaries(rec([{name:'wall',flow_rate:1e-17}]),rec([{name:'wall',flow_rate:-2e-17}]));
 assert.equal(small.rows[0].cells.flow_rate.percent,-300);
});

const b64=a=>Buffer.from(a.buffer,a.byteOffset,a.byteLength).toString('base64');
const nodes=new Float64Array([0,0,1,0,1,1,0,1]),triangles=new Uint32Array([0,1,2,0,2,3]);
/** A unit square of two triangles; `field`: its values at the corners; `mask`: the nodes without a value. */
const square=(values,{mask=null,name='f',complex=null}={})=>({adapter:'flow2d',kind:'flow.stokes2d',mesh:{nodes:b64(nodes),node_count:4,triangles:b64(triangles),triangle_count:2},
 fields:[{name,title:'f',unit:'V',where:'nodes',values:b64(new Float32Array(values)),...(mask?{mask:'off'}:{})}],default_field:name,vector:null,values:[],
 ...(mask?{masks:{off:{nodes:b64(new Uint8Array(mask)),note:'no value here'}}}:{}),...(complex?{complex}:{})});

test('a field with a mask has a difference where both runs have the same mask, and is named where they do not',async()=>{
 const C=await load(),{cutLine}=await import(STATIC+'workspace-physics2d-cutline.mjs');
 const a=square([1,2,3,0],{mask:[0,0,0,1]}),b=square([2,4,6,0],{mask:[0,0,0,1]});
 const c=C.compareRuns(a,b);assert.deepEqual(c.fields.map(f=>f.name),['f']);assert.deepEqual(c.fieldsLeft,[]);
 const d=C.differenceRecord(a,b);assert.deepEqual([...d.fields[0].array],[1,2,3,0]);
 const cut=cutLine(d,[0,0.5],[1,0.5]).rows;                        // from the masked triangle into the other one
 assert.ok(cut.some(r=>r.values.f===null)&&cut.some(r=>r.values.f>1));
 for(const other of [square([2,4,6,0],{mask:[0,1,0,1]}),square([2,4,6,0])]){const n=C.compareRuns(a,other);assert.deepEqual(n.fields,[]);assert.deepEqual(n.fieldsLeft.map(f=>f.why),['the two runs have values at other places']);}
});

test('a phase differs the short way round',async()=>{
 const C=await load(),{wrapPhase}=await import(STATIC+'workspace-physics2d-cutline.mjs');
 assert.deepEqual([359,-359,181,180,-180,0,-90].map(x=>wrapPhase(x)),[-1,1,-179,180,180,0,-90]);
 assert.ok(Math.abs(wrapPhase(2*Math.PI-0.1,'rad')+0.1)<1e-12&&Number.isNaN(wrapPhase(NaN)));
 const complex={magnitude:'m',phase:'f',phase_unit:'deg'};
 const d=C.differenceRecord(square([179,-179,10,NaN],{complex}),square([-179,179,20,5],{complex}));
 assert.deepEqual([...d.fields[0].array],[2,-2,10,NaN]);assert.deepEqual(d.fields[0].range,[-10,10]);assert.equal(d.complex,undefined);
});

const field=(name,values,more={})=>({name,title:name.toUpperCase(),unit:'V',where:'nodes',values:b64(new Float32Array(values)),...more});
const withFields=(...fields)=>({...square([1,1,1,1]),fields,default_field:fields[0].name});

test('a field without a difference is empty in the difference record, with the reason, and never run a\'s own',async()=>{
 const C=await load(),P=await import(STATIC+'workspace-physics2d.mjs'),{cutLine}=await import(STATIC+'workspace-physics2d-cutline.mjs');
 const a=withFields(field('f',[1,2,3,4]),field('only_a',[7,7,7,7]),field('unit',[7,7,7,7]),field('order',[7,7],{where:'triangles'}),field('names',[7,7,7,7],{labels:['x']}),field('gone',[7,7,7,7]));
 const b=withFields(field('f',[2,2,2,2]),field('only_b',[9,9,9,9]),field('unit',[7,7,7,7],{unit:'A'}),field('order',[7,7,7,7]),field('names',[7,7,7,7],{labels:['x']}),field('gone',[7,7,7,7],{absent:true}));
 const names=['Run 3','Run 1'],c=C.compareRuns(a,b,{names}),why=Object.fromEntries(c.fieldsLeft.map(f=>[f.name,f.why]));
 assert.deepEqual(why,{only_a:'in Run 3 only',unit:'units differ: V against A',order:'the two runs give it in another order',names:'names, not numbers',gone:'Run 1 holds no values of it here',only_b:'in Run 1 only'});
 const d=C.differenceRecord(a,b,names),p=[0.4,0.3];
 assert.match(P.probeText(d,'f',p),/^Δ F = /);
 for(const name of ['only_a','unit','order','names','gone']){
  const model=P.fieldModel(d,name),image={width:20,height:20,data:new Uint8ClampedArray(1600)};
  assert.equal(model.absent,true,name);assert.ok(model.absentNote.includes(why[name])&&/has no difference b − a/.test(model.absentNote),name);
  assert.equal(P.paintField(image,d,name,P.makeTransform(P.meshOf(d).domain,20,20,{margin:0})),0,name);
  const probe=P.probeText(d,name,p);assert.ok(probe.includes(why[name])&&!/ = 7/.test(probe),probe);}
 const cut=cutLine(d,[0,0.3],[1,0.3]);assert.deepEqual(cut.fields.map(f=>f.name),['f']);assert.ok(cut.rows.every(r=>Object.keys(r.values).join()==='f'));
});

test('a field that a record holds at several states is named with its state',async()=>{
 const C=await load(),groups=[{title:'50 V'},{title:'150 V'}];
 const a={...withFields(field('u@0',[1,1,1,1],{group:0}),field('u@1',[7,7,7,7],{group:1})),groups},b={...withFields(field('u@0',[2,2,2,2],{group:0})),groups:groups.slice(0,1)};
 assert.deepEqual(C.compareRuns(a,b).fieldsLeft.map(f=>f.title),['U@1, 150 V']);assert.deepEqual(C.compareRuns(b,a).fieldsLeft.map(f=>f.title),['U@1, 150 V']);
 assert.match(C.differenceRecord(a,b).fields[1].absent_note,/^U@1, 150 V has no difference/);
});

test('a vector of one run only has no arrows in the difference and is named',async()=>{
 const C=await load(),vector={name:'u',title:'u',unit:'m/s',values:b64(new Float32Array(8).fill(3))};
 const a={...square([1,1,1,1]),vector},b=square([1,1,1,1]);
 assert.equal(C.differenceRecord(a,b).vector,null);assert.equal(C.differenceRecord(b,a).vector,null);
 assert.deepEqual(C.compareRuns(a,b).fieldsLeft,[{name:'u',title:'u',why:'in run a only'}]);assert.deepEqual(C.compareRuns(b,a).fieldsLeft.map(f=>f.why),['in run b only']);
 const other={...b,vector:{...vector,unit:'mm/s'}};assert.match(C.compareRuns(a,other).fieldsLeft[0].why,/units differ/);
});

test('the difference record carries nothing else of run a',async()=>{
 const C=await load(),state={},P=await import(STATIC+'workspace-physics2d.mjs');
 // every other key a run of the 2D pages has
 for(const k of ['actuation','balance','boundary','contact','curve','deformation','document','document_sha256','frequency','groups','history','isolines','path','steps','sweep','tables','time','values_note','vibration','warnings'])state[k]={of:'run a'};
 const isolines=[{field:'f',value:2,title:'f = 2'}],logarithmic={colour:'log',floor:1,ramp:'density'};
 const a={...withFields(field('f',[1,2,3,4],logarithmic)),...state,isolines,masks:{m:{nodes:b64(new Uint8Array(4))}}},b=withFields(field('f',[2,2,2,2],logarithmic));
 const d=C.differenceRecord(a,b);
 assert.deepEqual(Object.keys(d).sort(),['adapter','default_field','difference','fields','kind','masks','mesh','vector']);
 assert.deepEqual(P.isolinesOf(d),[]);
 const f=d.fields[0];assert.deepEqual([f.colour,f.floor,f.ramp,f.values],[undefined,undefined,undefined,undefined]);assert.deepEqual(f.range,[-2,2]);
});

test('where the fields of an instant were not kept, a cut line reads none (it read those of another instant)',async()=>{
 const P=await import(STATIC+'workspace-physics2d.mjs'),{cutLine}=await import(STATIC+'workspace-physics2d-cutline.mjs');
 const values=field('f',[5,5,5,5]).values,r={...withFields(field('f',[5,5,5,5])),frequency:{unit:'Hz',values:[100,200]},steps:{fields_at:[1],fields:{f:[values]},values:[[],[]]}};
 assert.equal(cutLine(P.atInstant(r,1),[0,0.3],[1,0.3]).rows[0].values.f,5);
 const cut=cutLine(P.atInstant(r,0),[0,0.3],[1,0.3]);assert.deepEqual(cut.fields,[]);assert.ok(cut.rows.every(x=>!('f' in x.values)));
});

test('bands pair by their nominal frequency: b − a, a band of one run only, no value, another unit',async()=>{
 const C=await load(),band=(nominal,value,note='')=>({nominal,lower:nominal*0.89,upper:nominal*1.12,value,note});
 const run=(values,bands,unit='dB')=>({...square([1,1,1,1]),frequency:{unit:'Hz',values},history:{form:'spectrum',x:{values},series:[
  {name:'Transmission loss',unit,values:values.map(()=>1),bands},{name:'Porous dissipation',unit:'W/m',values:values.map(()=>1)}]}});
 // three frequencies per band against four: no list of frequencies in common
 const a=run([200,250,315],[band(200,8),band(250,4,'not judged'),band(315,null,'no value'),band(400,2)]),b=run([180,230,290,350],[band(250,5),band(315,7),band(400,0.5,'unresolved'),band(500,3)]);
 const tables=C.compareBands(a,b);assert.equal(tables.length,1);assert.deepEqual([tables[0].name,tables[0].unit],['Transmission loss','dB']);
 assert.deepEqual(tables[0].rows,[
  {nominal:200,a:8,b:null,diff:null,percent:null,notes:['',null]},
  {nominal:250,a:4,b:5,diff:1,percent:25,notes:['not judged','']},
  {nominal:315,a:null,b:7,diff:null,percent:null,notes:['no value','']},
  {nominal:400,a:2,b:0.5,diff:-1.5,percent:-75,notes:['','unresolved']},
  {nominal:500,a:null,b:3,diff:null,percent:null,notes:[null,'']}]);
 assert.deepEqual(C.compareBands(a,run([250],[band(250,5)],'1')),[]);                          // another unit: not compared
 assert.deepEqual(C.compareBands(a,square([1,1,1,1])),[]);
 const c=C.compareRuns(a,b);assert.equal(c.ok,false);assert.match(c.reason,/not solved at the shown frequency/);assert.deepEqual(c.bands,tables);
});
