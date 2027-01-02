// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A feature deleted or renamed in the 3D builder takes its mesh.controls entries with it (workspace-model3d.mjs):
// (1) a deleted feature's entries go in the same edit, by its name, a name under it or {"feature": id}, and an empty
// list takes the key; (2) when only a layers feature is left every other entry goes too, as that route refuses each;
// (3) the notice says how many went and why, in English and Korean, and keeps its words when none did; (4) one Undo
// brings back the document to the character; (5) a renamed feature's entries follow its name; (6) an
// entry that selects it with others, {"any": [...]}, stays for the others. Other references to
// the deleted feature (boundary names, selections) are left as they were; those to a renamed feature follow it
// (studio_model3d_rename_references.cjs).
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M,H,K;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');H=await import(STATIC+'workspace-model3d-history.mjs');
 K=await import(STATIC+'workspace-cad-ko.mjs');});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const comp=doc=>doc.geometry.components.stack3d;
const index=(doc,name)=>comp(doc).features.findIndex(f=>f.name===name);
// card 1 with a second box beside the via, so that deleting the via leaves more than the layers feature
const withPad=(controls)=>{const d=card();comp(d).features.push({name:'pad',type:'box',xmin:10,xmax:30,ymin:10,ymax:30,zmin:500,
 zmax:'500 + t_ox',material:'Cu'});d.mesh.controls=controls;return d;};

test('(1) a deleted feature takes the entries that select it, in each form, and an empty list takes the key',()=>{
 const d=withPad([{select:'via',element_size:'4 um'},{select:'pad',element_size:'5 um'},{select:{feature:'via'},element_size:'3 um'}]);
 const out=M.deleteFeature(d,index(d,'via'));
 assert.deepEqual(out.mesh.controls,[{select:'pad',element_size:'5 um'}]);
 assert.deepEqual(comp(out).features.map(f=>f.name),['stack','pad']);
 const only=withPad([{select:'via',element_size:'4 um'}]),gone=M.deleteFeature(only,index(only,'via'));
 assert.equal('controls' in gone.mesh,false);assert.equal(gone.mesh.element_size,'40 um');
 const under=withPad([{select:'stack.z0',element_size:'2 um'},{select:'pad',element_size:'5 um'}]);
 assert.deepEqual(M.deleteFeature(under,index(under,'stack')).mesh.controls,[{select:'pad',element_size:'5 um'}]);
});

test('(2) when only a layers feature is left, every other entry goes too',()=>{
 const d=card();d.mesh.controls=[{select:'via',element_size:'4 um'},{select:'SiO2',element_size:'2 um'}];
 const {doc:out,own,rest}=M.featureDeletion(d,index(d,'via'));
 assert.equal(own,1);assert.equal(rest,1);assert.equal('controls' in out.mesh,false);
 // a guide with a matched layer is not that route: its other entries stay
 const g=card();g.mesh.controls=[{select:'via',element_size:'4 um'},{select:'SiO2',element_size:'2 um'}];
 g.physics.heat.pml={pml_thickness:{x0:'10 um'}};
 assert.deepEqual(M.deleteFeature(g,index(g,'via')).mesh.controls,[{select:'SiO2',element_size:'2 um'}]);
});

test('(3) the notice counts what went and why, in English and Korean; with nothing gone it keeps its words',()=>{
 const one=withPad([{select:'via',element_size:'4 um'}]);
 assert.equal(M.deletedText(one,index(one,'via')),'via deleted, and its mesh control with it; Undo restores both.');
 const two=withPad([{select:'via',element_size:'4 um'},{select:{feature:'via'},element_size:'3 um'}]);
 assert.equal(M.deletedText(two,index(two,'via')),'via deleted, and its 2 mesh controls with it; Undo restores them all.');
 const lone=card();lone.mesh.controls=[{select:'via',element_size:'4 um'},{select:'SiO2',element_size:'2 um'}];
 const text=M.deletedText(lone,index(lone,'via'));
 assert.equal(text,'via deleted, and its mesh control with it; Undo restores them all. The other mesh control went too: a component that holds only a layers feature takes no mesh control.');
 assert.equal(K.korean(text),'via을 삭제했습니다. 그 피처를 고르는 메시 제어 1개도 함께 삭제했습니다. 남은 메시 제어 1개도 삭제했습니다: layers 피처 하나만 있는 구성 요소는 메시 제어를 받지 않습니다. 실행 취소로 모두 복원할 수 있습니다.');
 assert.equal(K.korean(M.deletedText(two,index(two,'via'))),'via을 삭제했습니다. 그 피처를 고르는 메시 제어 2개도 함께 삭제했습니다. 실행 취소로 모두 복원할 수 있습니다.');
 const plain=card();delete plain.mesh.controls;
 assert.equal(M.deletedText(plain,index(plain,'via')),'via deleted; Undo restores it.');
 assert.equal(K.korean('via deleted; Undo restores it.'),'via을 삭제했습니다. 실행 취소로 복원할 수 있습니다.');
});

test('(4) one Undo brings back the feature and its entries, the document equal to the character',()=>{
 const d=card();d.mesh.controls=[{select:'via',element_size:'4 um'}];
 const before=JSON.stringify(d),h=new H.Model3dHistory(d);
 h.record(M.deleteFeature(d,index(d,'via')));
 assert.equal('controls' in h.doc.mesh,false);
 h.undo();assert.equal(h.text,before);
 assert.equal(JSON.stringify(d),before);                                // the input is not changed
});

test('(5) a renamed feature takes its entries along; other entries stay',()=>{
 const d=withPad([{select:'via',element_size:'4 um'},{select:{feature:'via'},element_size:'3 um'},{select:'pad',element_size:'5 um'}]);
 d.physics.heat.prescribed_temperature['via.z1']='310 K';
 const i=index(d,'via'),r=M.editField(d,{key:`features[${i}].name`,kind:'name'},'post');
 assert.ok(r.doc,r.problem);
 assert.deepEqual(r.doc.mesh.controls,[{select:'post',element_size:'4 um'},{select:{feature:'post'},element_size:'3 um'},{select:'pad',element_size:'5 um'}]);
 assert.deepEqual(Object.keys(r.doc.physics.heat.prescribed_temperature),['z0','post.z1']);    // a boundary name follows too
 const s=withPad([{select:'stack.z0',element_size:'2 um'}]);
 assert.deepEqual(M.editField(s,{key:`features[${index(s,'stack')}].name`,kind:'name'},'layers1').doc.mesh.controls,
  [{select:'layers1.z0',element_size:'2 um'}]);
 assert.equal(d.mesh.controls[0].select,'via');                           // the input is not changed
});

test('(6) in {"any": [...]} the feature alone goes or is renamed, at any depth; an entry with nothing left goes',()=>{
 const controls=[{select:{any:['via','pad']},element_size:'4 um'},{select:{any:[{feature:'via'},{any:['via','SiO2']}]},element_size:'3 um'},
  {select:{any:['via',{any:[{feature:'via'}]}]},element_size:'2 um'},{select:{any:['pad','SiO2']},element_size:'5 um'}];
 const d=withPad(controls),before=JSON.stringify(d),i=index(d,'via'),{doc:out,own,rest,cut}=M.featureDeletion(d,i);
 assert.deepEqual([own,rest,cut],[1,0,2]);
 assert.deepEqual(out.mesh.controls,[{select:{any:['pad']},element_size:'4 um'},{select:{any:[{any:['SiO2']}]},element_size:'3 um'},controls[3]]);
 assert.equal(M.deletedText(d,i),'via deleted, and its mesh control with it; Undo restores them all. 2 mesh controls stay for the other parts selected with it.');
 const shared=withPad([controls[0]]),text=M.deletedText(shared,i);
 assert.equal(text,'via deleted; Undo restores both. One mesh control stays for the other parts selected with it.');
 assert.equal(K.korean(text),'via을 삭제했습니다. 메시 제어 1개는 함께 고른 다른 부분에 남습니다. 실행 취소로 모두 복원할 수 있습니다.');
 const r=M.editField(d,{key:`features[${i}].name`,kind:'name'},'post');
 assert.deepEqual(r.doc.mesh.controls.map(c=>c.select),[{any:['post','pad']},{any:[{feature:'post'},{any:['post','SiO2']}]},
  {any:['post',{any:[{feature:'post'}]}]},{any:['pad','SiO2']}]);
 // with a layers feature alone left the shortened entry goes too
 const lone=card();lone.mesh.controls=[{select:{any:['via','SiO2']},element_size:'4 um'}];
 const last=M.featureDeletion(lone,index(lone,'via'));
 assert.deepEqual([last.own,last.rest,last.cut,'controls' in last.doc.mesh],[0,1,0,false]);
 assert.equal(JSON.stringify(d),before);                                  // the input is not changed
});

test('a document without mesh.controls deletes and renames as before',()=>{
 const d=card();delete d.mesh.controls;
 const out=M.deleteFeature(d,index(d,'via')),expected=JSON.parse(JSON.stringify(d));comp(expected).features.splice(index(d,'via'),1);
 assert.deepEqual(out,expected);
 const r=M.editField(d,{key:`features[${index(d,'via')}].name`,kind:'name'},'post');
 assert.deepEqual(r.doc.mesh,d.mesh);
});
