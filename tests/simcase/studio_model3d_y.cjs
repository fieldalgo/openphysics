// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Y1–Y7 (agent round 3D-4), pure helpers.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const card2=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-via-slab-3d.json'),'utf8'));

test('Y5: the whole model\'s Tmax is named only when it differs from the surface maximum (6 significant digits)',()=>{
 const surface=(hi)=>({temperature_min:{value:300,unit:'K'},temperature_max:{value:hi,unit:'K'}});
 const values=(t)=>({temperature_max:{value:t,unit:'K',region:'Si (top)'}});
 assert.equal(M.surfaceSpanText(surface(1127.3312),values(1127.3349)),'Colours span the surface, 300–1127.33 K.');
 assert.equal(M.surfaceSpanText(surface(362.24412),values(362.2991)),'Colours span the surface, 300–362.244 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.');   // Q8 (was "…; the whole model reaches 362.299 K (Tmax).")
 assert.equal(M.SURFACE_END,'(surface)');
});

test('Y2: one mesh-time formatter, worded as an upper bound, for Messages, Mesh 1 and the header',()=>{
 assert.equal(M.meshTimeText(44.9),'up to about 45 s');
 assert.equal(M.meshTimeText(0.4),'up to about 1 s');
 assert.equal(M.meshTimeText(59.4),'up to about 60 s');
 assert.equal(M.meshTimeText(358.5),'up to about 6 min');
 const OFF={ok:false,code:'E-MESH-ESTIMATE',tetrahedra:19215000,limit:600000,suggested_size:6.36,suggested_tetrahedra:597583,suggested_seconds:358.55,
  suggested_minute:12.9,minute_tetrahedra:74830,minute_seconds:44.9};
 assert.equal(M.meshRefusalText(OFF,'um'),'Component 1 needs about 19,215,000 tetrahedra; the limit is 600,000. Element size 12.9 µm: under a minute (estimated up to about 45 s). Finest allowed: 6.36 µm, about 597,583 tetrahedra (estimated up to about 6 min).');
 assert.equal(M.studioEstimateText({tetrahedra:74830,seconds:44.9}),'Estimate 75,000 tetrahedra · up to about 45 s');
 assert.equal(M.meshingLabel({expected_s:44.9}),'Meshing (expected up to about 45 s)');
 assert.equal(M.MESH_REFUSED_STATUS,'Mesh is not available: see Messages.');
});

test('Y3: a gap value one element size inside the bound per field, worded and offered as Use buttons once confirmed',()=>{
 const off=side=>({ok:false,code:'E-3D-COMBINATION',path:'geometry.components.c.features[0]',feature_index:0,
  refused:`cylinder 'via' crosses the side domain.${side} between z = 0 and 1 m; a cylinder must lie inside or outside every side it spans`});
 const at=(k,v)=>{const d=card2();d.geometry.components.c.features[0][k]=v;return d;};
 const a=M.crossingAdvice(off('x1'),at('cx',0.8));
 assert.deepEqual(a.gaps,[{field:'cx',value:0.6},{field:'r',value:0.1}]);
 assert.equal(a.size,'0.1 m');
 assert.equal(M.adviceText(a,{cx:0.69,r:0.19},{cx:0.6,r:0.1}),
  'Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element size (0.1 m) to the side; r = 0.19 m forms.');
 // only the X1 value confirmed: X1's words; only the gap: its words alone
 assert.equal(M.adviceText(a,{cx:0.69},{}),'Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.69 m forms. Or r < 0.2 m.');
 assert.equal(M.adviceText(a,{},{cx:0.6}),'Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side. Or r < 0.2 m.');
 assert.deepEqual(M.adviceOffers(a,{cx:0.69,r:0.19},{cx:0.6,r:0.1}).map(o=>[o.field,o.value,o.label]),
  [['cx',0.6,'Use cx = 0.6 m'],['cx',0.69,'Use cx = 0.69 m'],['r',0.1,'Use r = 0.1 m'],['r',0.19,'Use r = 0.19 m']]);
 assert.deepEqual(M.adviceOffers(a,{},{}),[],'nothing confirmed: no buttons');
 // the other sides: the gap moves inward from each bound
 assert.deepEqual(M.crossingAdvice(off('x0'),at('cx',-0.8)).gaps,[{field:'cx',value:-0.6},{field:'r',value:0.1}]);
 assert.deepEqual(M.crossingAdvice(off('y1'),at('cy',0.8)).gaps,[{field:'cy',value:0.6},{field:'r',value:0.1}]);
 assert.deepEqual(M.crossingAdvice(off('y0'),at('cy',-0.8)).gaps,[{field:'cy',value:-0.6},{field:'r',value:0.1}]);
 // no room for a gap in r (room 0.05 m < one element size): no r gap
 assert.deepEqual(M.crossingAdvice(off('x1'),at('cx',0.95)).gaps,[{field:'cx',value:0.6}]);
});

test('Y4: one saturated colour map for the surface and the cut; the cut legend says what its colours stretch',()=>{
 for(let i=0;i<=20;i++)assert.deepEqual(M.temperatureColor(i/20,0,1),M.cutColor(i/20,0,1),`one map at ${i/20}`);
 const sat=c=>{const mx=Math.max(...c),mn=Math.min(...c);return mx?(mx-mn)/mx:0;};
 for(let i=0;i<=20;i++)assert.ok(sat(M.temperatureColor(i/20,0,1))>=0.5,`saturated at ${i/20}`);
 assert.deepEqual(M.temperatureColor(300,300,310),[0.231,0.298,0.753],'the blue end is kept');
 assert.deepEqual(M.temperatureColor(310,300,310),[0.706,0.016,0.150],'the red end is kept');
 assert.equal(M.cutSpanText({temperature_min:{value:342.40512},temperature_max:{value:350.83554}},'z',505,'um'),
  'Colours use this cut\'s range, 342.405–350.836 K (8.43 K).');   // Q7: in plain words (was "Cut z = 505 µm spans 8.43042 K; the colours stretch …")
 // deltaColor is the cool–warm map over the range it is given; Compare gives it the symmetric range [−m, +m]
 // (deltaRange, m the largest |ΔT|), so ΔT = 0 is the light middle
 assert.deepEqual([0,0.5,1].map(u=>M.deltaColor(u,0,1)),[[0.231,0.298,0.753],[0.865,0.865,0.865],[0.706,0.016,0.150]]);
 assert.deepEqual(M.deltaColor(0,-2,2),[0.865,0.865,0.865],'symmetric range: ΔT = 0 is the middle');
 assert.notDeepEqual(M.deltaColor(0,-1,5),[0.865,0.865,0.865],'as on main: an asymmetric range does not put ΔT = 0 at the middle');
});

test('Y8: the Save line and the save/open notices name a 3D model\'s runs as the written entry holds them, beside an optical workspace too',async()=>{
 const S=await import(STATIC+'workspace-model3d-session.mjs'),PF=await import(STATIC+'workspace-project-file.mjs'),F=await import(STATIC+'workspace-files.mjs');
 const rec=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-run-record.json'),'utf8'));
 const title='Via in a layer stack (3D heat)',words=n=>n?`${n} ${n===1?'run':'runs'}`:'no runs';
 for(const n of [0,1,10]){
  const records=Array.from({length:n},(_,i)=>({...rec(),run:`h3d-${i}`}));
  const entry=JSON.parse(S.writeModel3dSession(card1(),null,records)),held=(entry.runs||[]).length;
  assert.equal(held,n);
  // the Save name dialog's line, alone and beside an optical workspace with 3 runs
  assert.equal(F.fileHoldsText(PF.projectRunCounts([{kind:'model3d',title}],{model3d:held})),`The file will hold ${title} (${words(n)}).`);
  assert.equal(F.fileHoldsText(PF.projectRunCounts([{kind:'workspace',card:'optical',title:'Optical waveguide'},{kind:'model3d',title}],{optical:3,model3d:held})),
   `The file will hold Optical waveguide (3 runs) and ${title} (${words(n)}).`);
  // the save and open notices' words for the 3D model: its runs, from the entry it writes or reads
  assert.deepEqual(PF.model3dParts(entry),PF.modelParts({runs:n}));
 }
 assert.deepEqual(PF.model3dParts({}),['no runs']);
});
