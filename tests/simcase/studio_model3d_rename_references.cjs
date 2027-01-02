// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A feature renamed in the 3D builder (editField on features[i].name, workspace-model3d.mjs) carries along, in the
// same edit, every name of it outside mesh.controls: (1) physics keys that name it or a name under it, in every
// physics entry and every map of boundary or region names, and values that do (a conductor's region, lists of faces);
// (2) named selections that list it or are {"of": name}; (3) a name that only shares its start, a selection named
// like the feature, the physics entry's own keys and the keys of other features are left as they were; (4) a feature
// with an id of its own keeps the names under it, and an id equal to the name follows it; (5) a name already taken
// stays refused; (6) one Undo restores the document to the character; (7) the names of a physics item (a motion, a
// conductor, a contact, a bolt, an input) stay while the names they hold follow; (8) a plain name that is also a region
// (a layer's material), a selection or a tag, or whose new name is, stays; (9) boundary tags follow, and a feature named
// like a word of the physics leaves the physics as it was; (10) a renamed layer carries the names under it along;
// (11) a feature is not renamed background. The places renamed are NAME_PATHS (studio_model3d_rename_slots.cjs).
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M,H;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');H=await import(STATIC+'workspace-model3d-history.mjs');});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const comp=doc=>doc.geometry.components.stack3d;
const index=(doc,name)=>comp(doc).features.findIndex(f=>f.name===name);
const rename=(doc,name,to)=>M.editField(doc,{key:`features[${index(doc,name)}].name`,kind:'name'},to);
// card 1 with a second via, via_2, and references to both in several physics entries and selections
function busy(){
 const d=card();
 comp(d).features.push({name:'via_2',type:'box',xmin:10,xmax:30,ymin:10,ymax:30,zmin:500,zmax:'500 + t_ox',material:'Cu'});
 comp(d).selections={ft:{boundary:{any:['z0','stack.sub.domain.x0','via.z1','via_2.z1']}},around:{boundary:{of:'via'}},
  side:{boundary:'stack.oxide.via.x0'},twin:{boundary:{of:'via_2'}}};
 Object.assign(d.physics.heat,{prescribed_temperature:{z0:'300 K','via.z1':'310 K','via_2.z1':'320 K'},
  heat_source_density:{'Si (top)':'1e12 W/m^3',via:'1e9 W/m^3',via_2:'2e9 W/m^3'},
  convection:{'via.x0':{heat_transfer_coefficient:'10 W/(m^2 K)',ambient_temperature:'300 K'}}});
 d.physics.solid={type:'mechanics.elasticity3d',supports:{'via.z0':'fixed','stack.sub.bottom':'fixed'},
  traction:{'via.z1':['0 Pa','0 Pa','-1 Pa']},joints:{via:{between:['via','via_2']}}};
 d.physics.line={type:'em.eddy_current3d',conductors:{inner:{region:'via',terminals:['via.z0','via.z1'],current:'1 A'}},
  flux_walls:['z0','via_2.x0','via.y0']};
 return d;
}

test('(1) physics keys and values that name the feature or a name under it follow, in every entry',()=>{
 const d=busy(),r=rename(d,'via','post');assert.ok(r.doc,r.problem);
 const p=r.doc.physics;
 assert.deepEqual(p.heat.prescribed_temperature,{z0:'300 K','post.z1':'310 K','via_2.z1':'320 K'});
 assert.deepEqual(p.heat.heat_source_density,{'Si (top)':'1e12 W/m^3',post:'1e9 W/m^3',via_2:'2e9 W/m^3'});
 assert.deepEqual(Object.keys(p.heat.convection),['post.x0']);
 assert.deepEqual(p.solid.supports,{'post.z0':'fixed','stack.sub.bottom':'fixed'});
 assert.deepEqual(Object.keys(p.solid.traction),['post.z1']);
 assert.deepEqual(p.solid.joints,{via:{between:['post','via_2']}});                  // a joint's own name stays
 assert.deepEqual(p.line.conductors.inner,{region:'post',terminals:['post.z0','post.z1'],current:'1 A'});
 assert.deepEqual(p.line.flux_walls,['z0','via_2.x0','post.y0']);
 assert.equal(p.heat.type,'thermal.steady3d');
 assert.deepEqual(r.doc.mesh.controls,[{select:'post',element_size:'4 um'}]);      // as PR 1073's rename does
});

test('(2) named selections that list the feature or are {"of": name} follow; their own names stay',()=>{
 const d=busy(),r=rename(d,'via','post'),s=comp(r.doc).selections;
 assert.deepEqual(Object.keys(s),['ft','around','side','twin']);
 assert.deepEqual(s.ft,{boundary:{any:['z0','stack.sub.domain.x0','post.z1','via_2.z1']}});
 assert.deepEqual(s.around,{boundary:{of:'post'}});
 assert.deepEqual(s.side,{boundary:'stack.oxide.post.x0'});                          // a layers side face of it
 assert.deepEqual(s.twin,{boundary:{of:'via_2'}});
 const st=rename(d,'stack','layers1').doc;
 assert.deepEqual(comp(st).selections.ft.boundary.any,['z0','layers1.sub.domain.x0','via.z1','via_2.z1']);
 assert.deepEqual(comp(st).selections.side,{boundary:'layers1.oxide.via.x0'});
 assert.deepEqual(st.physics.solid.supports,{'via.z0':'fixed','layers1.sub.bottom':'fixed'});
});

test('(3) a name that only shares the start, a selection named like the feature and other features stay',()=>{
 const d=busy(),before=busy();
 // renaming via_2 leaves every name of via as it was
 const r=rename(d,'via_2','pad').doc;
 assert.deepEqual(r.physics.heat.prescribed_temperature,{z0:'300 K','via.z1':'310 K','pad.z1':'320 K'});
 assert.deepEqual(r.physics.line.flux_walls,['z0','pad.x0','via.y0']);
 assert.deepEqual(comp(r).selections.twin,{boundary:{of:'pad'}});
 assert.deepEqual(comp(r).selections.around,{boundary:{of:'via'}});
 // a feature "vi": "via.z1" and "via" are not its names
 const vi=busy();comp(vi).features.push({name:'vi',type:'box',xmin:150,xmax:160,ymin:150,ymax:160,zmin:500,zmax:510,material:'Cu'});
 const v=rename(vi,'vi','vv').doc;
 assert.deepEqual(v.physics,before.physics);assert.deepEqual(comp(v).selections,comp(before).selections);
 // a selection named like the feature keeps its name, and a plain "via" names it, not the feature
 const named=busy();comp(named).selections.via={boundary:'via.z1'};named.physics.heat.prescribed_temperature.via='305 K';
 const n=rename(named,'via','post').doc;
 assert.deepEqual(comp(n).selections.via,{boundary:'post.z1'});
 assert.equal(n.physics.heat.prescribed_temperature.via,'305 K');
 assert.deepEqual(comp(n).selections.around,{boundary:{of:'via'}});
 assert.equal(n.physics.heat.prescribed_temperature['post.z1'],'310 K');
 // a key that names the feature keeps its string value ({"via.z0": "fixed"} with a feature named fixed)
 const fixed=busy();comp(fixed).features.push({name:'fixed',type:'box',xmin:150,xmax:160,ymin:150,ymax:160,zmin:500,zmax:510,material:'Cu'});
 assert.deepEqual(rename(fixed,'fixed','held').doc.physics.solid.supports,{'via.z0':'fixed','stack.sub.bottom':'fixed'});
});

test('(4) an id of its own keeps the names under it; an id equal to the name follows it',()=>{
 const own=busy();comp(own).features[index(own,'via')].id='v1';
 own.physics.line.conductors.inner={region:'via',terminals:['v1.z0','v1.z1'],current:'1 A'};
 const o=rename(own,'via','post').doc;
 assert.equal(comp(o).features[index(own,'via')].id,'v1');
 assert.deepEqual(o.physics.line.conductors.inner,{region:'post',terminals:['v1.z0','v1.z1'],current:'1 A'});   // the region is its name
 const same=busy();comp(same).features[index(same,'via')].id='via';
 const s=rename(same,'via','post').doc;
 assert.equal(comp(s).features[index(same,'via')].id,'post');
 assert.deepEqual(s.physics.line.conductors.inner.terminals,['post.z0','post.z1']);
});

test('(5) a name already taken stays refused, and nothing changes',()=>{
 const d=busy(),before=JSON.stringify(d);
 assert.deepEqual(rename(d,'via','via_2'),{problem:'via_2 is already the name of another feature.'});
 assert.deepEqual(rename(d,'via','2via'),{problem:'A name starts with a letter or _ and holds letters, digits and _.'});
 assert.equal(JSON.stringify(d),before);
});

test('(6) one Undo restores the document to the character; a document without references renames as before',()=>{
 const d=busy(),before=JSON.stringify(d),h=new H.Model3dHistory(d);
 h.record(rename(d,'via','post').doc);
 assert.equal(comp(h.doc).features[index(d,'via')].name,'post');
 h.undo();assert.equal(h.text,before);assert.equal(JSON.stringify(d),before);
 const plain=card(),out=rename(plain,'via','post').doc,expected=card();
 comp(expected).features[index(plain,'via')].name='post';expected.mesh.controls[0].select='post';
 assert.equal(JSON.stringify(out),JSON.stringify(expected));
});

test('(7) the names of a motion, a conductor, a contact, a bolt and a state-space input stay; the names they hold follow',()=>{
 const d=card();
 d.physics.spin={type:'em.moving_conductor3d',motion:{via:{region:'via',rotation:{axis_direction:[0,0,1]}}}};
 d.physics.line={type:'em.eddy_current3d',conductors:{via:{region:'via',terminals:['via.z0']}}};
 d.physics.hit={type:'mechanics.explicit_dynamics3d',contact:{via:{boundary:'via.z1'}}};
 d.physics.bolt={type:'mechanics.elasticity3d',bolts:{via:{between:['via.z0','via.z1']}}};
 d.physics.lti={type:'thermal.state_space3d',inputs:{via:{region:'via'}}};
 const p=rename(d,'via','post').doc.physics;
 assert.deepEqual(p.spin.motion,{via:{region:'post',rotation:{axis_direction:[0,0,1]}}});
 assert.deepEqual(p.line.conductors,{via:{region:'post',terminals:['post.z0']}});
 assert.deepEqual(p.hit.contact,{via:{boundary:'post.z1'}});
 assert.deepEqual(p.bolt.bolts,{via:{between:['post.z0','post.z1']}});
 assert.deepEqual(p.lti.inputs,{via:{region:'post'}});
});

test('(8) a plain name that is also a region, a selection or a tag stays, before and after the rename',()=>{
 // a layers feature named like its own layer's material: "silicon" is the region first (thermal_chip_stack3d)
 const chip=JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase','thermal_chip_stack3d.json'),'utf8'));
 const c=d=>d.geometry.components.package,re=(d,to)=>M.editField(d,{key:'features[0].name',kind:'name'},to).doc;
 const once=re(chip,'silicon'),twice=re(once,'chip_stack');
 assert.deepEqual(once.physics,chip.physics);assert.deepEqual(twice.physics,chip.physics);
 assert.equal(c(twice).features[0].name,'chip_stack');
 assert.equal(JSON.stringify(twice),JSON.stringify(re(chip,'chip_stack')));      // A -> v -> new is A -> new
 // a new name that is a region: the plain "via" stays (it would name that), the names under it follow
 for(const to of ['SiO2']){const out=rename(busy(),'via',to).doc.physics.heat;
  assert.equal(out.heat_source_density.via,'1e9 W/m^3',to);assert.equal(out.prescribed_temperature[`${to}.z1`],'310 K',to);}
 // a face tag is refused as a feature's name (studio_model3d_reserved_names.cjs): the engine would refuse the model
 assert.equal(rename(busy(),'via','z1').problem,'z1 is the name of a face of the domain; a feature takes another name.');
});

test('(9) boundary tags follow the feature; the words of a physics entry stay whatever the feature is called',()=>{
 const d=busy();comp(d).boundary_tags=[{tag:'hot',select:{boundary:{any:['via.z1',{feature:'via'},{material:'Cu'}]}}}];
 assert.deepEqual(comp(rename(d,'via','post').doc).boundary_tags,[{tag:'hot',select:{boundary:{any:['post.z1',{feature:'post'},{material:'Cu'}]}}}]);
 // a feature named like a setting or a key of the physics (fixed, traction, between, region, gap, ground, current)
 for(const word of ['fixed','traction','between','region','gap','ground','current']){
  const w=busy();comp(w).features.push({name:word,type:'box',xmin:150,xmax:160,ymin:150,ymax:160,zmin:500,zmax:510,material:'Cu'});
  w.physics.spring={type:'mechanics.modes3d',connections:{springs:{s:{between:['motor','ground']}}}};
  assert.deepEqual(rename(w,word,'renamed').doc.physics,w.physics,word);
 }
});

test('(10) a renamed layer carries the names under it along; its region and the other layers stay',()=>{
 const d=busy();d.mesh.controls.push({select:'stack.oxide',element_size:'8 um'});
 const out=M.editField(d,{key:'features[0].layers[1].name',kind:'name'},'ox').doc;
 assert.deepEqual(comp(out).selections.side,{boundary:'stack.ox.via.x0'});
 assert.deepEqual(comp(out).selections.ft.boundary.any,['z0','stack.sub.domain.x0','via.z1','via_2.z1']);
 assert.deepEqual(out.mesh.controls.at(-1),{select:'stack.ox',element_size:'8 um'});
 const sub=M.editField(d,{key:'features[0].layers[0].name',kind:'name'},'base').doc;
 assert.deepEqual(sub.physics.solid.supports,{'via.z0':'fixed','stack.base.bottom':'fixed'});
 assert.deepEqual(sub.physics.heat.heat_source_density,d.physics.heat.heat_source_density);   // "Si (top)" is a region
});

test('(11) a feature is not renamed background, the region outside the features',()=>{
 assert.deepEqual(rename(busy(),'via','background'),
  {problem:'background is the name of the region outside the features; a feature takes another name.'});
});
