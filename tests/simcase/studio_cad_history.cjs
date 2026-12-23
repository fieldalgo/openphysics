// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD editing operations and Undo (cad_document_v4.md, section 7): one labelled history entry per user
// action, recorded only after a successful replay; refusals and stale replies change nothing;
// Undo and Redo restore byte-identical document JSON. The worker is replaced by scripted replies.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let D,T,M,C,K,P,V;
test.before(async()=>{
 D=await import(root+'workspace-cad-document.mjs');T=await import(root+'workspace-cad-topology.mjs');
 M=await import(root+'workspace-model3d.mjs');C=await import(root+'workspace-cad-history.mjs');
 K=await import(root+'workspace-cad-ko.mjs');P=await import(root+'workspace-sketch-drag.mjs');
 V=await import(root+'workspace-cad-selection.mjs');
});
const END='body1/extrude1/sketch1/end',BOTTOM='body1/extrude1/sketch1/side/bottom';
const ok=async()=>({ok:true,stage:'solid'});
/** A request whose replies the test releases one by one, in any order. */
function scripted(){
 const waiting=[];
 const request=(url,body)=>new Promise(resolve=>waiting.push({url,body,resolve}));
 return {request,waiting,answer:(i,reply)=>waiting[i].resolve(reply)};
}
const tick=()=>new Promise(r=>setImmediate(r));

test('each kind of CAD edit is one entry with an English and a Korean label',async()=>{
 const blank=D.blankCadDocument(),h=new M.Model3dHistory(blank,undefined,C.OPEN_LABEL);
 const steps=[];let doc=blank;
 const step=next=>{steps.push(next);doc=next;return next;};
 step(D.drawCadRectangle(doc,[0,0],[20,10]));step(D.extrudeCad(doc,5));
 // version 4 names the new sketch, extrusion and body from next_id
 const extrude=doc.commands.find(c=>c.op==='extrude'),prefix=[extrude.body,extrude.id,extrude.sketch].join('/')+'/';
 const bottom=prefix+'side/bottom',end=prefix+'end';
 step(D.editCad(doc,[['width',25]]));step(D.editCad(doc,[],8));step(D.editCad(doc,[['width',20],['height',12]],6));
 step(D.setCadTemperature(doc,bottom,300));step(D.setCadTemperature(doc,end,320));
 step(T.partitionSide(doc,bottom));
 const half=prefix+'side/'+doc.commands.find(c=>c.op==='split_side').children[0];
 step(V.resolveItem(doc,doc.conditions.find(c=>c.unresolved.length).id,0,[half]));
 step(D.setCadTemperature(doc,end,null));
 step({...doc,unit:'m'});
 const expected=[['Draw rectangle','직사각형 그리기'],['Extrude solid','돌출하기'],['Change width','너비 변경'],
  ['Change extrusion depth','돌출 깊이 변경'],['Apply dimensions','치수 적용'],['Set fixed temperature','고정 온도 지정'],
  ['Set fixed temperature','고정 온도 지정'],['Split side','옆면 나누기'],['Reselect unresolved face','미해결 면 재선택'],
  ['Remove condition','조건 삭제'],['Change unit to m','단위를 m(으)로 변경']];
 assert.equal(steps.length,expected.length);
 let before=blank;
 for(const [i,next] of steps.entries()){
  const label=C.describeCadEdit(before,next);
  assert.deepEqual([label.en,label.ko],expected[i],`step ${i}`);
  assert.ok(h.record(next,label));assert.equal(h.undoLabel,label);before=next;
 }
 assert.equal(h.length,steps.length+1);
 // a merge undoes the split's commands: its own label
 const split=steps[7],merged=T.partitionSide(split,half);
 assert.equal(C.describeCadEdit(split,merged).en,'Merge side halves');
 // Undo walks back labels and byte-identical documents; Redo forward; the first entry is the opened document
 for(let i=steps.length-1;i>=0;i--){
  assert.deepEqual(h.undoLabel.en,expected[i][0]);
  assert.equal(JSON.stringify(h.undo()),JSON.stringify(i?steps[i-1]:blank));
  assert.equal(h.redoLabel.en,expected[i][0]);
 }
 assert.equal(h.canUndo,false);assert.equal(h.undoLabel,null);assert.equal(h.labels[0],C.OPEN_LABEL);
 for(const next of steps)assert.equal(JSON.stringify(h.redo()),JSON.stringify(next));
 assert.equal(h.redoLabel,null);
});

test('a new edit after Undo discards the Redo branch; an equal document records nothing',()=>{
 const a=D.rectangleDocument(),b=D.editCad(a,[],6),c=D.editCad(a,[],7),d=D.editCad(a,[['width',30]]);
 const h=new M.Model3dHistory(a,undefined,C.OPEN_LABEL);
 h.record(b,C.describeCadEdit(a,b));h.record(c,C.describeCadEdit(b,c));
 h.undo();h.undo();assert.equal(h.canRedo,true);
 const revision=h.revision;assert.equal(h.record(structuredClone(a),C.OPEN_LABEL),false);assert.equal(h.revision,revision);
 assert.ok(h.record(d,C.describeCadEdit(a,d)));
 assert.equal(h.canRedo,false);assert.equal(h.length,2);assert.equal(h.undoLabel.en,'Change width');
 assert.equal(JSON.stringify(h.undo()),JSON.stringify(a));assert.equal(JSON.stringify(h.redo()),JSON.stringify(d));
});

test('Undo and Redo keep a version 4 document byte for byte, next_id and key order included',()=>{
 // a version 4 shaped document (the schema itself is the reader's): the history must not touch its text
 const v4={format:'openphysics-cad',version:4,name:'Plate',unit:'mm',next_id:3,workplanes:[],
  commands:D.rectangleDocument().commands.map((c,i)=>i?{...c,depth:0.1+0.2}:c),
  conditions:[{id:'bc1',kind:'fixed_temperature',kelvin:300,faces:['body1/extrude1/sketch1/start'],unresolved:[]},
   {id:'bc2',kind:'fixed_temperature',kelvin:320.00000000000006,faces:[],
    unresolved:[{face:END,reason:'split',candidates:['body1/extrude1/sketch1/side/part1']}]}]};
 const next={...structuredClone(v4),next_id:5,conditions:[v4.conditions[0]]};
 const resolved=structuredClone(v4);resolved.conditions[1].unresolved=[];resolved.conditions[1].faces=[END];resolved.next_id=4;
 const h=new M.Model3dHistory(v4,undefined,C.OPEN_LABEL);
 assert.ok(h.record(resolved,C.describeCadEdit(v4,resolved)));assert.equal(h.undoLabel.en,'Reselect unresolved face');
 assert.ok(h.record(next,C.describeCadEdit(resolved,next)));assert.equal(h.undoLabel.en,'Remove condition');
 const text=JSON.stringify(v4);
 h.undo();assert.equal(JSON.stringify(h.undo()),text);assert.equal(h.text,text);assert.equal(h.doc.next_id,3);
 assert.equal(JSON.stringify(h.redo()),JSON.stringify(resolved));assert.equal(h.doc.next_id,4);
 assert.equal(JSON.stringify(h.redo()),JSON.stringify(next));assert.equal(h.doc.next_id,5);
});

test('an edit is recorded only after its replay succeeds; a refusal changes nothing and reports its code',async()=>{
 const start=D.setCadTemperature(D.rectangleDocument(),END,320),h=new M.Model3dHistory(start,undefined,C.OPEN_LABEL);
 const zero=D.editCad(start,[['width',0]]);
 const refused=await C.applyCadEdit(h,async(url,body)=>{
  assert.equal(url,D.CAD_REPLAY);assert.deepEqual(body,{doc:zero});
  return {ok:false,code:'CAD_RANGE',refused:'Length is outside the CAD range.',path:'/commands/0/constraints/5/value'};},zero);
 assert.equal(refused.status,'refused');assert.equal(refused.code,'CAD_RANGE');assert.equal(refused.path,'/commands/0/constraints/5/value');
 assert.equal(h.length,1);assert.equal(h.text,JSON.stringify(start));
 const lost=await C.applyCadEdit(h,async()=>{throw new Error('The Studio server did not answer.');},zero);
 assert.equal(lost.status,'refused');assert.equal(lost.code,null);assert.equal(h.length,1);
 // a refused split (of a cap) never reaches the worker: the operation throws and the document is kept
 assert.throws(()=>T.partitionSide(start,END),/extrusion side/);assert.equal(h.length,1);
 const wider=D.editCad(start,[['width',25]]);
 const done=await C.applyCadEdit(h,ok,wider);
 assert.equal(done.status,'recorded');assert.equal(done.revision+0<h.revision,true);
 assert.equal(h.length,2);assert.equal(h.undoLabel.en,'Change width');
 const again=await C.applyCadEdit(h,ok,structuredClone(wider));
 assert.equal(again.status,'unchanged');assert.equal(h.length,2);
 const label=C.cadLabel('Drag end face','끝면 끌기'),deeper=D.editCad(wider,[],8);
 assert.equal((await C.applyCadEdit(h,ok,deeper,{label})).status,'recorded');assert.equal(h.undoLabel,label);
});

test('a delayed reply for an older revision is ignored',async()=>{
 const start=D.rectangleDocument(),h=new M.Model3dHistory(start,undefined,C.OPEN_LABEL),w=scripted();
 const first=D.editCad(start,[],6),second=D.editCad(start,[],7);
 const slow=C.applyCadEdit(h,w.request,first),fast=C.applyCadEdit(h,w.request,second);
 await tick();assert.equal(w.waiting.length,2);
 w.answer(1,{ok:true,stage:'solid'});assert.equal((await fast).status,'recorded');
 const revision=h.revision;
 w.answer(0,{ok:true,stage:'solid'});const late=await slow;
 assert.equal(late.status,'stale');assert.ok(late.revision<revision);
 assert.equal(h.length,2);assert.equal(h.revision,revision);assert.equal(h.text,JSON.stringify(second));
 // an Undo while the worker answers makes the answer stale as well, for an edit and for a check
 const third=D.editCad(second,[['width',22]]),pending=C.applyCadEdit(h,w.request,third),check=C.checkCadAt(h,w.request);
 await tick();h.undo();w.answer(2,{ok:true});w.answer(3,{ok:true});
 assert.equal((await pending).status,'stale');assert.equal((await check).status,'stale');
 assert.equal(h.length,2);assert.equal(h.text,JSON.stringify(start));
 // a newer request of the view (a draft, another model) overtakes the edit: nothing is recorded
 const overtaken=await C.applyCadEdit(h,ok,third,{current:()=>false});
 assert.equal(overtaken.status,'stale');assert.equal(h.canRedo,true);
 assert.equal((await C.checkCadAt(h,ok)).status,'current');
});

test('opening a document starts a new history; revisions never repeat across histories',()=>{
 const a=new M.Model3dHistory(D.rectangleDocument(),undefined,C.OPEN_LABEL);a.record(D.editCad(D.rectangleDocument(),[],9));
 const b=new M.Model3dHistory(D.blankCadDocument(),undefined,C.OPEN_LABEL);
 assert.equal(b.length,1);assert.equal(b.canUndo,false);assert.equal(b.canRedo,false);assert.ok(b.revision>a.revision);
});

test('the Undo and Redo buttons name the entry, in Korean on the Korean page',()=>{
 const label=C.cadLabel('Split side','옆면 나누기');
 assert.equal(C.historyButtonTitle('Undo',label),'Undo: Split side');assert.equal(C.historyButtonTitle('Redo',null),null);
 assert.equal(K.korean('Undo: Split side'),'실행 취소: 옆면 나누기');
 assert.equal(K.korean('Redo: Change unit to in'),'Redo: Change unit to in');      // not yet made: kept as written
 C.describeCadEdit({...D.rectangleDocument()},{...D.rectangleDocument(),unit:'in'});
 assert.equal(K.korean('Redo: Change unit to in'),'다시 실행: 단위를 in(으)로 변경');
 assert.throws(()=>C.cadLabel('Only English',''),/English and Korean/);
});

test('a face drag is one history entry recorded on release; Esc records nothing',async()=>{
 const {cadPull}=await import(root+'workspace-cad-drag.mjs');
 const start=D.setCadTemperature(D.setCadTemperature(D.rectangleDocument(),END,320),BOTTOM,300);
 const h=new M.Model3dHistory(start,undefined,C.OPEN_LABEL);
 const reply={bodies:[{id:'body1',face_table:[{reference:END}]}],points_mm:{a:[0,0],b:[20,0],c:[20,10],d:[0,10]}};
 const context=()=>({document:start,reply,word:en=>en,drafts:new Map()});
 const finished=[];
 // a canvas and viewer stand-in that bindProjectedPull drives with pointer and key events
 const canvas=new EventTarget();let captured=null;
 Object.assign(canvas,{hasPointerCapture:id=>captured===id,setPointerCapture:id=>{captured=id;},releasePointerCapture:()=>{captured=null;},
  classList:{add(){},remove(){}},focus(){},getBoundingClientRect:()=>({left:0,top:0})});
 const viewer={canvas,view:{faces:[{id:0,names:[END]}],metres_per_unit:10},pickAt:()=>0,select(){},onPick(){},previewSolid(){},
  frame:()=>({x:[1,0,0],y:[0,1,0],height:1,halfHeight:0.5})};
 P.bindProjectedPull(viewer,context,cadPull,()=>{},next=>finished.push(next),'Face edit cancelled.');
 const fire=(type,props={})=>{const e=new Event(type);Object.assign(e,{pointerId:1,button:0,isPrimary:true,shiftKey:false,clientX:0,clientY:0},props);canvas.dispatchEvent(e);};
 // 5 → 8 mm through many pointer moves (1 px = 0.1 mm); nothing is applied before the release
 fire('pointerdown');for(let y=-1;y>=-30;y--)fire('pointermove',{clientY:y*1});
 assert.equal(finished.length,0);fire('pointerup',{clientY:-30});
 assert.equal(finished.length,1);
 for(const next of finished)assert.equal((await C.applyCadEdit(h,ok,next)).status,'recorded');
 assert.equal(h.length,2);assert.equal(h.doc.commands[1].depth,8);assert.equal(h.undoLabel.en,'Change extrusion depth');
 const undone=h.undo();
 assert.equal(JSON.stringify(undone),JSON.stringify(start));assert.equal(undone.commands[1].depth,5);
 assert.deepEqual(undone.conditions,start.conditions);assert.equal(undone.next_id,start.next_id);
 // Esc during a drag: the preview goes and nothing is applied, also when the pointer is released after it
 fire('pointerdown');for(let y=-1;y>=-30;y--)fire('pointermove',{clientY:y});
 fire('keydown',{key:'Escape'});fire('pointerup',{clientY:-30});
 assert.equal(finished.length,1);assert.equal(h.length,2);
});
