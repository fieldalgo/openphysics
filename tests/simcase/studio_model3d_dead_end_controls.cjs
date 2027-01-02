// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// An edit in the 3D builder takes along the mesh.controls entries it would leave selecting nothing
// (workspace-model3d.mjs), as the engine refuses each of them: (a) a feature made void takes the entries that select
// it; (b) an entry {"material": M} goes with the last feature or layer of M, and stays while any M is left (a changed
// material is not followed); (c) an entry that names a layers region by its material goes when no region of that name
// is left (the layer's material changed, the layer removed or its layers feature deleted); (d) a deleted selection
// takes the entries that select it, and the notice names each size. In {"any": [...]} only the gone part goes. The
// notice says so in English and Korean, and one Undo restores the document to the character.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M,H,L;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');H=await import(STATIC+'workspace-model3d-history.mjs');
 L=await import(STATIC+'workspace-cad-language.mjs');});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const comp=doc=>doc.geometry.components.stack3d;
const index=(doc,name)=>comp(doc).features.findIndex(f=>f.name===name);
// card 1 with a second box beside the via, of material mat
const withPad=(mat,controls)=>{const d=card();comp(d).features.push({name:'pad',type:'box',xmin:10,xmax:30,ymin:10,ymax:30,zmin:500,
 zmax:'500 + t_ox',material:mat});d.mesh.controls=controls;return d;};
const material=(doc,key,value)=>M.editField(doc,{key,kind:'material'},value);
// one Undo after the edit gives back the document as it was, to the character
const undoes=(doc,edited)=>{const before=JSON.stringify(doc),h=new H.Model3dHistory(doc);h.record(edited);h.undo();
 assert.equal(h.text,before);assert.equal(JSON.stringify(doc),before);};

test('(a) a feature made void takes the entries that select it; the others stay',()=>{
 const d=withPad('Cu',[{select:'via',element_size:'4 um'},{select:'pad',element_size:'5 um'},{select:{any:['via','pad']},element_size:'3 um'}]);
 const r=material(d,`features[${index(d,'via')}].material`,'');
 assert.equal(comp(r.doc).features[index(d,'via')].material,null);
 assert.deepEqual(r.doc.mesh.controls,[{select:'pad',element_size:'5 um'},{select:{any:['pad']},element_size:'3 um'}]);
 assert.equal(r.notice,'via is void now; Undo restores them all. The mesh control that selected via went too: nothing of via is left. One mesh control stays for the other parts selected with via.');
 assert.equal(L.koreanOf(r.notice),'via을(를) 빈 공간(void)으로 바꿨습니다. 실행 취소로 모두 복원할 수 있습니다. via을(를) 고르는 메시 제어 1개도 삭제했습니다: via은(는) 더 남아 있지 않습니다. 메시 제어 1개는 함께 고른 다른 부분에 남습니다.');
 undoes(d,r.doc);
 const only=card(),v=material(only,`features[${index(only,'via')}].material`,'');
 assert.equal('controls' in v.doc.mesh,false);                              // an empty list takes the key
 assert.equal(v.notice,'via is void now; Undo restores both. The mesh control that selected via went too: nothing of via is left.');
 // an edit that leaves every entry something to select has no notice and keeps them
 const kept=material(card(),'features[1].material','Si');assert.equal(kept.notice,undefined);
 assert.deepEqual(kept.doc.mesh.controls,[{select:'via',element_size:'4 um'}]);
});

test('(b) {"material": M} goes with the last M, stays while any M is left, and does not follow a changed material',()=>{
 const sel=[{select:{material:'Cu'},element_size:'4 um'}];
 let d=withPad('SiO2',sel),i=index(d,'via');
 const del=M.featureDeletion(d,i);
 assert.equal('controls' in del.doc.mesh,false);
 assert.equal(M.deletedText(d,i),'via deleted; Undo restores both. The mesh control that selected Cu went too: nothing of Cu is left.');
 assert.equal(L.koreanOf(M.deletedText(d,i)),'via을(를) 삭제했습니다. 실행 취소로 모두 복원할 수 있습니다. Cu을(를) 고르는 메시 제어 1개도 삭제했습니다: Cu은(는) 더 남아 있지 않습니다.');
 undoes(d,del.doc);
 const changed=material(d,`features[${i}].material`,'Si');
 assert.equal('controls' in changed.doc.mesh,false);
 assert.equal(changed.notice,'via is Si now; Undo restores both. The mesh control that selected Cu went too: nothing of Cu is left.');
 assert.equal(L.koreanOf(changed.notice),'via의 재료를 Si(으)로 바꿨습니다. 실행 취소로 모두 복원할 수 있습니다. Cu을(를) 고르는 메시 제어 1개도 삭제했습니다: Cu은(는) 더 남아 있지 않습니다.');
 undoes(d,changed.doc);
 assert.equal('controls' in material(d,`features[${i}].material`,'').doc.mesh,false);   // void: no Cu left either
 // a layer of Cu counts as Cu left
 const layer=withPad('SiO2',sel);comp(layer).features[0].layers[2].material='Cu';
 assert.deepEqual(M.deleteFeature(layer,index(layer,'via')).mesh.controls,sel);
 // with the pad of Cu the entry stays, not retargeted to the via's new material
 d=withPad('Cu',sel);
 assert.deepEqual(M.deleteFeature(d,i).mesh.controls,sel);
 assert.equal(M.deletedText(d,i),'via deleted; Undo restores it.');
 const moved=material(d,`features[${i}].material`,'SiO2');
 assert.deepEqual(moved.doc.mesh.controls,sel);assert.equal(moved.notice,undefined);
 // in {"any": [...]} only the material goes
 const any=withPad('SiO2',[{select:{any:[{material:'Cu'},'pad']},element_size:'4 um'}]);
 assert.deepEqual(M.deleteFeature(any,i).mesh.controls,[{select:{any:['pad']},element_size:'4 um'}]);
 assert.equal(M.deletedText(any,i),'via deleted; Undo restores both. One mesh control stays for the other parts selected with Cu.');
});

test('(c) a layers region named by its material goes when no region of that name is left',()=>{
 const sel=[{select:'SiO2',element_size:'2 um'},{select:{any:['SiO2','via']},element_size:'3 um'}];
 const d=withPad('Cu',sel),stack=index(d,'stack');
 const changed=material(d,`features[${stack}].layers[1].material`,'Si');
 assert.deepEqual(changed.doc.mesh.controls,[{select:{any:['via']},element_size:'3 um'}]);
 assert.equal(changed.notice,'stack.oxide is Si now; Undo restores them all. The mesh control that selected SiO2 went too: nothing of SiO2 is left. One mesh control stays for the other parts selected with SiO2.');
 assert.equal(L.koreanOf(changed.notice),'stack.oxide의 재료를 Si(으)로 바꿨습니다. 실행 취소로 모두 복원할 수 있습니다. SiO2을(를) 고르는 메시 제어 1개도 삭제했습니다: SiO2은(는) 더 남아 있지 않습니다. 메시 제어 1개는 함께 고른 다른 부분에 남습니다.');
 undoes(d,changed.doc);
 const removed=M.layerRemoval(d,stack,1);
 assert.deepEqual(removed.doc.mesh.controls,[{select:{any:['via']},element_size:'3 um'}]);
 assert.deepEqual(M.removeLayer(d,stack,1),removed.doc);
 assert.equal(M.removedLayerText(d,stack,1),'stack.oxide removed; Undo restores them all. The mesh control that selected SiO2 went too: nothing of SiO2 is left. One mesh control stays for the other parts selected with SiO2.');
 assert.equal(L.koreanOf(M.removedLayerText(d,stack,1)),'stack.oxide을(를) 제거했습니다. 실행 취소로 모두 복원할 수 있습니다. SiO2을(를) 고르는 메시 제어 1개도 삭제했습니다: SiO2은(는) 더 남아 있지 않습니다. 메시 제어 1개는 함께 고른 다른 부분에 남습니다.');
 undoes(d,removed.doc);
 const gone=M.featureDeletion(d,stack);
 assert.deepEqual(gone.doc.mesh.controls,[{select:{any:['via']},element_size:'3 um'}]);
 assert.equal(M.deletedText(d,stack),'stack deleted; Undo restores them all. The mesh control that selected SiO2 went too: nothing of SiO2 is left. One mesh control stays for the other parts selected with SiO2.');
 undoes(d,gone.doc);
 // another layer of SiO2 keeps the region: the entries stay, and removing a layer of another material says nothing
 const two=withPad('Cu',sel);comp(two).features[stack].layers[2].material='SiO2';
 assert.deepEqual(material(two,`features[${stack}].layers[1].material`,'Si').doc.mesh.controls,sel);
 assert.deepEqual(M.removeLayer(two,stack,1).mesh.controls,sel);
 assert.equal(M.removedLayerText(withPad('Cu',sel),stack,0),null);
});

test('(d) a deleted selection takes the entries that select it, and the notice names each size',()=>{
 const d=card();comp(d).selections={cu:{region:{material:'Cu'}}};d.mesh.controls=[{select:'cu',element_size:'4 um'}];
 assert.equal(M.deleteSelectionProblem(d,'cu'),null);
 const out=M.deleteSelection(d,'cu');
 assert.equal('selections' in comp(out),false);assert.equal('controls' in out.mesh,false);
 assert.equal(M.deletedSelectionText(d,'cu'),'cu deleted, and the mesh size 4 um that selected it; Undo restores both.');
 assert.equal(L.koreanOf(M.deletedSelectionText(d,'cu')),'cu을(를) 삭제했습니다. 그것을 고르는 메시 크기 4 um도 함께 삭제했습니다. 실행 취소로 모두 복원할 수 있습니다.');
 undoes(d,out);
 const many=card();comp(many).selections={cu:{region:{material:'Cu'}},top:{region:{material:'Si (top)'}},spare:{region:{material:'Si'}}};
 many.mesh.controls=[{select:'cu',element_size:'4 um'},{select:'cu',element_size:'2 um'},{select:{any:['cu','top']},element_size:'8 um'},{select:'via',element_size:'5 um'}];
 const left=M.selectionDeletion(many,'cu');
 assert.deepEqual(left.doc.mesh.controls,[{select:{any:['top']},element_size:'8 um'},{select:'via',element_size:'5 um'}]);
 assert.deepEqual(Object.keys(comp(left.doc).selections),['top','spare']);
 assert.equal(M.deletedSelectionText(many,'cu'),'cu deleted, and the mesh sizes 4 um and 2 um that selected it; Undo restores them all. One mesh control stays for the other parts selected with it.');
 assert.equal(L.koreanOf(M.deletedSelectionText(many,'cu')),'cu을(를) 삭제했습니다. 그것을 고르는 메시 크기 4 um, 2 um도 함께 삭제했습니다. 실행 취소로 모두 복원할 수 있습니다. 메시 제어 1개는 함께 고른 다른 부분에 남습니다.');
 // a selection no entry selects: deleted alone, with no notice
 assert.equal(M.deletedSelectionText(many,'spare'),null);
 assert.deepEqual(M.deleteSelection(many,'spare').mesh,many.mesh);
});
