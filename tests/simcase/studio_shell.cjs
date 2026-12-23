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
 for(const d of [p1,p2,s1,s2])same(d,x=>M.setMeshCheck(x,true),x=>M.setMeshCheck(x,false),'mesh check');
 assert.deepEqual(M.setCells(M.setMeshCheck(p1,true),8,8).results,{mesh_check:true},'new cells keep the switch');
 assert.deepEqual(M.setMeshCheck({...p1,results:{plots:false,mesh_check:true}},false).results,{plots:false});
 same(p1,d=>M.setSupport(d,'left','simply_supported'),d=>M.setSupport(d,'left','clamped'),'support');
 same(p1,d=>M.setPointForce(d,0,{i:3,j:4,force:'1 N'}),d=>M.removePointForce(d,0),'point force');
 same(p2,d=>M.setLayer(d,0,{rotation:'30 deg'}),d=>M.setLayer(d,0,{rotation:'45 deg'}),'ply');
 same(p2,d=>M.addLayer(d,0),d=>M.removeLayer(d,1),'add ply');
 same(p2,d=>M.moveLayer(d,0,1),d=>M.moveLayer(d,1,-1),'move ply');
 same(p2,d=>M.setMembraneSupport(d,'top','normal'),d=>M.setMembraneSupport(d,'top','fixed'),'membrane');
 same(p2,d=>M.setQuantity(d,'temperature_change','5 K'),d=>M.setQuantity(d,'temperature_change',''),'ΔT');
 same(s1,d=>M.setSurface(d,'sphere','0.1 m'),d=>M.setSurface(d,'cylinder','0.1 m'),'surface');
 same(s1,d=>M.setMaterialAxis(d,['0','1','0']),d=>M.setMaterialAxis(d,['1','0.5','0']),'axis');
 same(s2,d=>M.setHeld(d,'top',['ux']),d=>M.setHeld(d,'top',[]),'held');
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

test('the mesh check: both grids in the estimate, the tree row and its mark',()=>{
 assert.equal(M.estimateText(2,512,128),'Solving 512 triangles, and 128 more for the mesh check, takes about 2 s (estimated from runs on one machine).');
 const on=M.setMeshCheck(example('shell_scordelis_lo_roof'),true);
 assert.match(M.treeRows(on).find(r=>r[0]==='cells')[2],/triangles\), checked on a second grid$/);
 assert.match(M.treeRows(on,{path:'results.mesh_check'}).find(r=>r[0]==='cells')[2],/⚠$/);
 assert.deepEqual(M.fieldOfPath(on,'results.mesh_check'),{row:'cells',input:'mesh_check'});
});

test('the mesh check: a record from before it opens; a curved shell says it was not checked, a plate says nothing',()=>{
 for(const name of RECORDS){
  const record=read(FIXTURES,name),view=M.meshCheckView(record);
  assert.equal(record.values.mesh_check,undefined,`${name} was written before the check`);
  assert.ok(M.valueRows(record).length>=5,name);
  if(name.startsWith('shell-shell-'))assert.deepEqual([view.checked,view.shown,view.rows,view.next],[false,null,[],null],name);else assert.equal(view,null,name);
 }
});

test('the mesh check: the words of each outcome, and the grids beyond Studio\'s and simcase\'s limits',()=>{
 const record=check=>({kind:M.SHELL,values:{surface:{type:'cylinder'},mesh_check:{checked:true,cells:[64,64],second_cells:[32,32],second_grid:'half',verdict:'not_shown',displacement_change:0.0811,displacement_change_with_rigid_motion:0.014,displacement_change_limit:0.05,too_coarse_limit:0.15,statement:'',...check}}});
 const next={cells:[128,128],seconds:685,megabytes:12900};
 const large=M.meshCheckView(record({next_step:next}));
 assert.equal(large.shown,false);assert.match(large.verdict,/64 × 64 grid is not shown to be right/);assert.match(large.rows[1][1],/^8\.11 % of its largest value with the closest rigid motion taken out, 1\.4 % with it left in\. The 5 % limit/);
 assert.match(large.next,/128 × 128 cells: estimated 11 min and 12\.9 GB/);assert.match(large.next,/at most 8192 triangles and this grid has 32768: run the document with simcase/);
 assert.match(large.rows[2][1],/^Stresses and reserve factors were not compared: every ply/);
 const ko=M.meshCheckView(record({next_step:next}),'ko');
 assert.match(ko.verdict,/64 × 64 격자가 옳다고 확인되지 않았습니다/);assert.match(ko.next,/128 × 128칸.*11 분, 12\.9 GB.*8192개.*32768개/);
 assert.match(M.meshCheckView(record({next_step:{cells:[400,400],triangle_limit:200000}})).next,/400 × 400 cells, is above simcase's limit of 200000/);
 const small=M.meshCheckView(record({verdict:'speaks_for_displacement',displacement_change:0.05,von_mises_stress_change:0.1234}));
 assert.equal(small.shown,true);assert.equal(small.next,null);assert.match(small.verdict,/speaks for the displacement on the 64 × 64 grid\. It is a change, not the error\. The largest von Mises stress changed by 12\.3 % and is not judged/);assert.match(small.rows[2][1],/^12\.3 %/);
 const twice=M.meshCheckView(record({cells:[5,5],second_cells:[10,10],second_grid:'twice',reason:'an odd count'}));
 assert.match(twice.verdict,/mostly its own error/);assert.match(twice.rows[0][1],/twice the cells: 10 × 10 \(an odd count\)/);
 const coarse=['en','ko'].map(l=>M.meshCheckView(record({verdict:'too_coarse',displacement_change:12.5,next_step:next}),l));
 assert.equal(coarse[0].shown,false);assert.match(coarse[0].rows[1][1],/^1250 %/);assert.match(coarse[0].verdict,/^Above 15 %: the 64 × 64 grid is not shown to be right, and the grids are too coarse to judge/);
 assert.match(coarse[1].verdict,/옳다고 확인되지 않았고, 두 격자가 너무 성겨/);assert.ok(coarse[0].next);
 const still=['en','ko'].map(l=>M.meshCheckView({kind:M.PLATE,values:{mesh_check:{checked:true,cells:[8,8],second_cells:[4,4],second_grid:'half',verdict:'rounding',largest_displacement:1.8e-19,statement:''}}},l));
 assert.deepEqual([still[0].shown,still[0].next,still[0].rows.length],[null,null,1]);assert.match(still[0].verdict,/No displacement to compare: the largest, 1\.800e-19 m, is rounding/);assert.match(still[1].verdict,/비교할 변위가 없습니다/);
 for(const lang of ['en','ko'])for(const v of [large,small,twice,ko,...coarse,...still])assert.doesNotMatch(JSON.stringify(v),/\{\w+\}|undefined/,lang);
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
