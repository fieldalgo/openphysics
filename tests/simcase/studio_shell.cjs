// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Plates and shells: the page module's setters, tree, sessions and words (workspace-shell.mjs,
// workspace-shell-session.mjs). The documents, records and refusals against the engine are in test_studio_shell.py.
// Pre-registered (fixed before implementation, 2026-12-22; never loosened):
//  P1  each setter and its inverse give the document back byte for byte;
//  K1  every setter refuses values outside its form in named words before the document changes;
//  K2  the tree shows kind, rectangle, cells, surface, section and plies, materials, axis, edges and loads, and marks
//      the row a refusal's path names;
//  K5  Save → Open → Save digests equal for each fixture record's session (and the document read back is the one
//      saved); an older session module refuses a plates-and-shells session in its own words;
//  K9  English and Korean words with equal keys, every Korean entry with Hangul.
// The records are the P7 fixtures (studio_session_fixtures/shell-*-run-record.json).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const STATIC=pathToFileURL(STATIC_DIR).href+'/';
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
let M,S,MAG;
before(async()=>{M=await import(STATIC+'workspace-shell.mjs');S=await import(STATIC+'workspace-shell-session.mjs');MAG=await import(STATIC+'workspace-magnetics2d-session.mjs');});
const read=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
const example=name=>read(EXAMPLES,`${name}.json`);
const RECORDS=['plate-mindlin','plate-angle-ply-16','plate-three-ply','shell-cross-ply','shell-roof'].map(n=>`shell-${n}-run-record.json`);

test('P1: each setter and its inverse give the document back byte for byte',()=>{
 const p1=example('plate_mindlin_square'),p2=example('plate_angle_ply_clamped'),s1=example('shell_cross_ply_panel'),s2=example('shell_scordelis_lo_roof');
 const same=(d,fwd,back,label)=>{const t=M.documentText(d),changed=fwd(d);assert.notEqual(M.documentText(changed),t,`${label}: changes`);assert.equal(M.documentText(back(changed)),t,label);};
 same(p1,d=>M.setQuantity(d,'youngs_modulus','70 GPa'),d=>M.setQuantity(d,'youngs_modulus','200 GPa'),'E');
 same(p1,d=>M.setPoissonRatio(d,'0.2'),d=>M.setPoissonRatio(d,'0.3'),'ν');
 same(p1,d=>M.setQuantity(d,'thickness','5 mm'),d=>M.setQuantity(d,'thickness','10 mm'),'t');
 same(p1,d=>M.setShearCorrection(d,'0.8'),d=>M.setShearCorrection(d,''),'k');
 same(p1,d=>M.setPlanform(d,{xmin:0,xmax:2,ymin:0,ymax:1}),d=>M.setPlanform(d,{xmin:0,xmax:1,ymin:0,ymax:1}),'planform');
 same(p1,d=>M.setCells(d,8,8),d=>M.setCells(d,16,16),'cells');
 {const d=JSON.parse(M.documentText(p1));d.mesh={cell_diagonals:'alternating',subdivision_count:[16,16]};
  same(d,x=>M.setCells(x,8,8),x=>M.setCells(x,16,16),'cells keep the diagonals');}
 same(p1,d=>M.setSupport(d,'left','simply_supported'),d=>M.setSupport(d,'left','clamped'),'support');
 same(p1,d=>M.setPointForce(d,0,{i:3,j:4,force:'1 N'}),d=>M.removePointForce(d,0),'point force');
 same(p2,d=>M.setLayer(d,0,{rotation:'30 deg'}),d=>M.setLayer(d,0,{rotation:'45 deg'}),'ply');
 same(p2,d=>M.addLayer(d,0),d=>M.removeLayer(d,1),'add ply');
 same(p2,d=>M.moveLayer(d,0,1),d=>M.moveLayer(d,1,-1),'move ply');
 same(p2,d=>M.setMembraneSupport(d,'top','normal'),d=>M.setMembraneSupport(d,'top','fixed'),'membrane');
 same(p2,d=>M.setQuantity(d,'temperature_change','5 K'),d=>M.setQuantity(d,'temperature_change',''),'ΔT');
 same(s1,d=>M.setSurface(d,'sphere','0.1 m'),d=>M.setSurface(d,'cylinder','0.1 m'),'surface');
 {const tube=JSON.parse(M.documentText(s1));Object.values(tube.physics)[0].surface.closed=true;
  same(tube,d=>M.setSurface(d,'sphere','0.1 m'),d=>M.setSurface(d,'cylinder','0.1 m'),'closed surface');
  assert.equal(Object.values(M.setSurface(tube,'cylinder','0.2 m').physics)[0].surface.closed,true);
  assert.equal('closed' in Object.values(M.setSurface(tube,'plane').physics)[0].surface,false);}
 same(s1,d=>M.setMaterialAxis(d,['0','1','0']),d=>M.setMaterialAxis(d,['1','0.5','0']),'axis');
 same(s2,d=>M.setHeld(d,'top',['ux']),d=>M.setHeld(d,'top',[]),'held');
 same(s2,d=>M.setHeld(d,'left',['uy','uz'],{uy:'0.1 mm'}),d=>M.setHeld(d,'left',['uy','uz'],{uy:'',uz:''}),'a held value');
 same(s2,d=>M.setTraction(d,['1 Pa','0 Pa','0 Pa']),d=>M.setTraction(d,['0 Pa','0 Pa','-90 Pa']),'traction');
 same(s2,d=>M.setLengthUnit(d,'mm'),d=>M.setLengthUnit(d,'m'),'length unit');
 // a unit switch and its inverse give the same SI values (the P4 solves are in test_studio_shell.py)
 const there=M.switchUnits(p2,'modulus','GPa');assert.deepEqual(there.materials.m1.orthotropic.youngs_modulus,['0.025 GPa','0.001 GPa']);
 assert.deepEqual(M.switchUnits(there,'modulus','MPa').materials.m1.orthotropic.youngs_modulus,['25 MPa','1 MPa']);
});

test('K1: the setters refuse values outside their form in named words before the document changes',()=>{
 const p1=example('plate_mindlin_square'),p2=example('plate_angle_ply_clamped'),s1=example('shell_cross_ply_panel'),s2=example('shell_scordelis_lo_roof');
 const before=JSON.stringify([p1,p2,s1,s2]);
 const cases=[
  [()=>M.setPoissonRatio(p1,'0.5'),/between -1 and 0.5/],[()=>M.setPoissonRatio(p1,'-1'),/between -1 and 0.5/],
  [()=>M.setQuantity(p1,'thickness','0 mm'),/Thickness must be positive/],[()=>M.setQuantity(p1,'youngs_modulus','-1 GPa'),/must be positive/],
  [()=>M.setQuantity(p1,'thickness','3 parsec'),/parsec is not a unit of thickness/],[()=>M.setQuantity(p1,'gauge_pressure','abc'),/as a number and a unit/],
  [()=>M.setSurface(s1,'cylinder','0 m'),/radius must be positive/i],[()=>M.setSurface(s1,'cone','1 m'),/plane, cylinder, sphere/],
  [()=>M.setMaterialAxis(s1,['0','0','0']),/nonzero length/],[()=>M.setMaterialAxis(s2,['1','0','0']),/laminated shell/],
  [()=>M.setCells(p1,65,64),/8320 triangles: Studio solves at most 8192/],[()=>M.setCells(p1,1.5,2),/whole number/],
  [()=>M.setPlanform(p1,{xmin:1,xmax:0,ymin:0,ymax:1}),/xmin < xmax/],[()=>M.setPlanform(p1,{xmin:0,xmax:1,ymin:0,ymax:''}),/ymax as a number/],
  [()=>M.removeLayer({...p2,physics:{plate:{...p2.physics.plate,layers:[p2.physics.plate.layers[0]]}}},0),/at least one ply/],
  [()=>M.moveLayer(p2,0,-1),/already at the bottom/],[()=>M.setLayer(p2,0,{material:'nope'}),/No ply material named nope/],
  [()=>M.setQuantity(p1,'temperature_change','5 K'),/needs a ply stack/],[()=>M.setMembraneSupport(p1,'left','fixed'),/laminated plate/],
  [()=>M.setSupport(p1,'front','clamped'),/sides left, right, bottom, top/],[()=>M.setSupport(p1,'left','glued'),/clamped, simply_supported/],
  [()=>M.setHeld(s2,'left',['clamped','ux']),/clamped or holds components, not both/],[()=>M.setHeld(s2,'left',['uw']),/uw is not a component/],
  [()=>M.setHeld(s2,'left',['ux','ux']),/Each held component once/],[()=>M.setTraction(p1,['1 Pa','0 Pa','0 Pa']),/belongs to a shell/],
  [()=>M.setPointForce(p1,0,{i:17,j:0,force:'1 N'}),/i from 0 to 16/],[()=>M.setPointForce(M.setPointForce(p1,0,{i:1,j:1,force:'1 N'}),1,{i:1,j:1,force:'2 N'}),/Two point forces at one vertex/],
  [()=>M.setPlyMaterial(p2,'9x',{kind:'isotropic',youngs_modulus:'1 GPa',poisson_ratio:'0.3'}),/letters, digits and _/],
  [()=>M.setPlyMaterial(p2,'m2',{kind:'orthotropic',youngs_modulus:['1 GPa'],poisson_ratio:'0.3',shear_modulus:['1 GPa','1 GPa','1 GPa']}),/E1 and E2/],
  [()=>M.setPlyMaterial(p2,'m2',{kind:'orthotropic',youngs_modulus:['1 GPa','1 GPa'],poisson_ratio:'0.3',shear_modulus:['1 GPa','1 GPa','1 GPa'],linear_expansion_coefficient:['1e-6 1/K','']}),/both α1 and α2/],
  [()=>M.setSectionKind(p2,'isotropic'),/isotropic first ply/],[()=>M.switchUnits(p1,'modulus','psi'),/psi is not a unit/],
 ];
 for(const [f,re] of cases)assert.throws(f,re);
 assert.equal(JSON.stringify([p1,p2,s1,s2]),before,'no document changed');
});

test('K2: the tree shows every group and marks the row a refusal names',()=>{
 const p2=example('plate_angle_ply_clamped'),s1=example('shell_cross_ply_panel');
 assert.deepEqual(M.treeRows(p2).map(r=>r[0]),['kind','planform','cells','section','ply.0','ply.1','material.m1','supports','membrane','loads']);
 assert.deepEqual(M.treeRows(s1).map(r=>r[0]),['kind','planform','cells','surface','section','ply.0','ply.1','material.cfrp','axis','held','loads']);
 const marked=M.treeRows(s1,{path:'physics.panel.material_axis'}).filter(r=>r[2].endsWith('⚠')).map(r=>r[0]);
 assert.deepEqual(marked,['axis']);
 assert.deepEqual(M.treeRows(p2,{path:'physics.plate.layers[1].material'}).filter(r=>r[2].endsWith('⚠')).map(r=>r[0]),['section','ply.1']);
 assert.match(M.treeRows(s1).find(r=>r[0]==='held')[2],/left clamped, right clamped, bottom clamped, top clamped/);
});

test('the estimate line names the triangles and the time, from the check route\'s seconds',()=>{
 assert.equal(M.estimateText(0.06,512),'Solving 512 triangles takes under a second (estimated from runs on one machine).');
 assert.equal(M.estimateText(65,8192),'Solving 8192 triangles takes about a minute (estimated from runs on one machine).');
 assert.equal(M.estimateText(11.2,8192),'Solving 8192 triangles takes about 11 s (estimated from runs on one machine).');
});

test('K5: sessions write, read and write again to equal digests; an older session module refuses them',()=>{
 for(const name of RECORDS){
  const record=read(FIXTURES,name);
  assert.ok(M.isRecord(record),name);
  const text=S.writeShellSession(record.document,[record]);
  const back=S.readShellSession(JSON.parse(text));
  assert.equal(S.canonicalDigest(back.document),S.canonicalDigest(record.document),`${name}: the document read back is the one saved`);
  assert.equal(S.writeShellSession(back.document,back.runs),text,name);
  assert.equal(S.canonicalDigest(back.runs[0]),S.canonicalDigest(record),name);
  assert.throws(()=>MAG.readMagnetics2dSession(JSON.parse(text)),/not a transient magnetics session/);
 }
 const text=S.writeShellSession(example('plate_mindlin_square'),[]);
 assert.throws(()=>S.readShellSession({...JSON.parse(text),version:2}),/version 2, newer than this Studio reads/);
 assert.throws(()=>S.readShellSession({...JSON.parse(text),document:{physics:{a:{type:'thermal.steady2d'}}}}),/holds a thermal.steady2d record, which this Studio does not run/);
});

test('laminate documents: a named laminate, failure output or the ply-discount study is refused by name, not shown as isotropic',()=>{
 const drop=(d,...keys)=>{const e=Object.values(d.physics)[0];for(const k of keys)delete e[k];return d;};
 assert.throws(()=>M.entryOf(example('plate_laminate_reserve')),/uses "laminate"/);
 assert.throws(()=>M.entryOf(drop(example('shell_laminate_cylinder'),'laminate')),/uses "failure"/);
 assert.throws(()=>M.entryOf(drop(example('shell_ply_discount_panel'),'laminate','failure')),/uses "ply_discount"/);
 assert.equal(M.entryOf(example('plate_angle_ply_clamped')).e.type,'mechanics.plate2d');
});

test('held sides with values: shown, edited, switched in unit, and never changed by an Apply that changes nothing',()=>{
 const doc=example('shell_scordelis_lo_roof'),e=Object.values(doc.physics)[0];
 e.held.left={ux:'-0.20 mm',uz:'0 in',ry:'5e0 mrad'};
 const text=M.documentText(doc),held=d=>Object.values(d.physics)[0].held;
 assert.deepEqual(M.heldOf(doc,'left'),{components:['ux','uz','ry'],values:e.held.left});
 assert.deepEqual(M.heldOf(doc,'top'),{components:[],values:{}});
 assert.match(M.treeRows(doc).find(r=>r[0]==='held')[2],/left ux = -0\.20 mm\/uz = 0 in\/ry = 5e0 mrad, right ux\/ry\/rz/);
 const again=M.SIDES.reduce((d,s)=>{const h=M.heldOf(d,s);return M.setHeld(d,s,h.components,h.values);},doc);
 assert.equal(M.documentText(again),text);
 assert.deepEqual(held(M.setHeld(doc,'left',['ux','uy','rx'],{ux:'1 mm'})).left,{ux:'1 mm',uy:'0 mm',rx:'0 deg'});
 assert.deepEqual(held(M.setHeld(doc,'left',['ux','uy'],{})).left,['ux','uy']);
 assert.deepEqual(held(M.setHeld(doc,'left',['ux','ry'],{ux:'0',ry:'0.0'})).left,{ux:'0 mm',ry:'0 deg'});
 assert.deepEqual(held(M.switchUnits(M.switchUnits(doc,'held_displacement','um'),'held_rotation','rad')).left,{ux:'-200 um',uz:'0 um',ry:'0.005 rad'});
 for(const [f,re] of [[()=>M.setHeld(doc,'left',['ux'],{uy:'1 mm'}),/Tick uy on the side left/],[()=>M.setHeld(doc,'left',['clamped'],{ux:'1 mm'}),/clamped side has no values/],
  [()=>M.setHeld(doc,'left',['ux'],{ux:'0.5'}),/Write the unit of ux of the side left with its value, such as 0.1 mm/],
  [()=>M.setHeld(doc,'left',['ux'],{ux:'1 cm'}),/cm is not a unit of ux of the side left/],[()=>M.setHeld(doc,'left',['ry'],{ry:'1 mm'}),/mm is not a unit of ry/]])assert.throws(f,re);
 assert.equal(M.documentText(doc),text);
 for(const v of [{value:'1 mm'},0]){e.held.left={ux:v};assert.throws(()=>M.entryOf(doc),/written as one text such as "0\.1 mm" or "5 deg": held\.left\.ux of this document is .*simcase does not read it either/);}
});

test('the record helpers: fields, components and the A1 facet are the record\'s own',()=>{
 const shell=read(FIXTURES,'shell-shell-roof-run-record.json'),plate=read(FIXTURES,'shell-plate-three-ply-run-record.json');
 assert.deepEqual(M.fieldsOf(shell).map(f=>f.name),['displacement','rotation','applied_force','reaction_force','membrane_force_per_width','moment_per_width','shear_force_per_width']);
 assert.deepEqual(M.componentsOf(M.fieldsOf(shell).find(f=>f.name==='moment_per_width')),['11','22','12']);
 assert.deepEqual(M.componentsOf(M.fieldsOf(plate).find(f=>f.name==='displacement')),['magnitude','x','y']);
 assert.throws(()=>M.facetFrame(plate,0),/global x, y axes/);
 assert.throws(()=>M.throughThickness(shell,shell.document,0),/no mid-surface strain/);
 assert.equal(M.throughThickness(plate,plate.document,5).length,4);
});

test('K9: English and Korean words have equal keys and every Korean entry has Hangul',()=>{
 const en=Object.keys(M.STRINGS.en).sort(),ko=Object.keys(M.STRINGS.ko).sort();
 assert.deepEqual(ko,en);
 for(const k of ko)assert.match(M.STRINGS.ko[k],/[\uac00-\ud7a3]/,k);
});
