// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 7 editing (docs/packages/simcase/cad_document_v7.md sections 3, 4, 6 and 7):
// adding an import with its file in one operation, reusing and removing files, edge entries in the
// writers' order, body renames in face references, CAD_FEATURE_IN_USE through named faces, and the
// unit change of the new lengths. The worker's steps for these commands are another track's; here the
// documents are checked by the reader alone.
const test=require('node:test'),assert=require('node:assert/strict');
const crypto=require('node:crypto');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,F,D,P,H;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');F=await import(root+'workspace-cad-features.mjs');
 D=await import(root+'workspace-cad-document.mjs');P=await import(root+'workspace-cad-physics.mjs');
 H=await import(root+'workspace-model3d.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});
/** A small STEP text; the reader keeps CR and LF as they are. */
const STEP='ISO-10303-21;\r\nHEADER;\r\nENDSEC;\r\nDATA;\r\n#187=MANIFOLD_SOLID_BREP(\'\',#188);\r\nENDSEC;\r\nEND-ISO-10303-21;\r\n';
const sha=t=>crypto.createHash('sha256').update(Buffer.from(t,'utf8')).digest('hex');
const blank=()=>D.blankCadDocument();

test('adding an import adds its file and one import per solid, in one operation',()=>{
 const doc=blank(),before=text(doc);
 const out=F.addImport(doc,{name:'bracket.step',text:STEP,solids:[{item:187,occurrence:[0,1]},{item:187,occurrence:[0,2]}]});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.deepEqual([out.file,out.ids,out.bodies],['file1',['import2','import4'],['body3','body5']]);
 assert.deepEqual(out.doc.files,[{id:'file1',name:'bracket.step',sha256:sha(STEP),bytes:Buffer.byteLength(STEP),text:STEP}]);
 assert.deepEqual(out.doc.commands,[{op:'import',id:'import2',file:'file1',body:'body3',item:187,occurrence:[0,1],surfaces:'analytic'},
  {op:'import',id:'import4',file:'file1',body:'body5',item:187,occurrence:[0,2],surfaces:'analytic'}]);
 assert.deepEqual(Object.keys(out.doc),['format','version','name','unit','next_id','files','workplanes','commands','materials','bodies','interfaces','conditions','studies']);
 // the same text again reuses its entry; the body of an import is a body of the model
 const again=F.addImport(out.doc,{name:'copy.step',text:STEP,solids:[{item:187,occurrence:[]}]});
 assert.equal(again.file,'file1');assert.equal(again.doc.files.length,1);
 assert.deepEqual(P.liveBodies(again.doc),['body3','body5','body7']);
 // one history entry restores the document byte for byte
 const history=new H.Model3dHistory(doc);assert.ok(history.record(out.doc));
 assert.equal(text(history.undo()),before);assert.equal(text(history.redo()),text(out.doc));
});

test('a file that cannot be kept is refused before anything changes',()=>{
 const doc=blank();
 for(const bad of ['ISO-10303-21;\u0000','ISO\u001b[0m','\uD800 lone','ISO\u000b'])
  refused(()=>F.addImport(doc,{name:'x.step',text:bad,solids:[{item:1,occurrence:[]}]}),'CAD_IMPORT','',{reason:'encoding'});
 // a byte order mark, CR, LF, TAB, DEL and U+0080-U+009F are kept as read (version 7 section 3)
 const kept='\uFEFFISO-10303-21;\r\n\t#1=X(\u007f\u0085);\n';
 assert.equal(F.addImport(doc,{name:'x.step',text:kept,solids:[{item:1,occurrence:[]}]}).doc.files[0].text,kept);
 // the files of a document hold at most 10 MiB together; bytes counts the UTF-8 encoding
 const big='é'.repeat(S.CAD_FILE_LIMIT/2-1);
 const one=F.addImport(doc,{name:'a.step',text:big,solids:[{item:1,occurrence:[]}]}).doc;
 assert.equal(one.files[0].bytes,S.CAD_FILE_LIMIT-2);
 refused(()=>F.addImport(one,{name:'b.step',text:'abc',solids:[{item:1,occurrence:[]}]}),'CAD_IMPORT','',
  {reason:'size',bytes:S.CAD_FILE_LIMIT+1,limit:S.CAD_FILE_LIMIT});
 refused(()=>S.readCadDocument({...one,files:[...one.files,{id:'file9',name:'b.step',sha256:sha('abc'),bytes:3,text:'abc'}],next_id:10}),
  'CAD_IMPORT','/files',{reason:'size',bytes:S.CAD_FILE_LIMIT+1,limit:S.CAD_FILE_LIMIT});
 assert.throws(()=>F.addImport(doc,{name:'x.step',text:STEP,solids:[]}),e=>e.code==='CAD_SCHEMA');
 refused(()=>F.addImport(doc,{name:'',text:STEP,solids:[{item:1,occurrence:[]}]}),'CAD_SCHEMA','/files/0/name');
 refused(()=>F.addImport(doc,{name:'x.step',text:STEP,solids:[{item:0,occurrence:[]}]}),'CAD_SCHEMA','/commands/0/item');
});

/** A document with one imported body and a fillet on it (the contract's example, section 1). */
function bracket(){
 let doc=F.addImport(blank(),{name:'bracket.step',text:STEP,solids:[{item:187,occurrence:[0,1]}]}).doc;
 doc=F.addFeature(doc,{op:'fillet',body:'body3',radius:2,edges:[{faces:['body3/import2/face/58','body3/import2/face/31']}]}).doc;
 return F.addFeature(doc,{op:'offset_faces',body:'body3',distance:1.5,faces:['body3/import2/face/102']}).doc;
}

test('edge entries take IDs from next_id and are written in the order of their faces\' features',()=>{
 const doc=bracket();
 assert.deepEqual(doc.commands[1],{op:'fillet',id:'fillet4',body:'body3',radius:2,
  edges:[{id:'e5',faces:['body3/import2/face/31','body3/import2/face/58']}]},'ties by string order');
 assert.deepEqual(doc.commands[2],{op:'offset_faces',id:'offset6',body:'body3',distance:1.5,faces:['body3/import2/face/102']});
 // a round of the fillet comes after the import's faces, whatever their strings
 assert.deepEqual(F.edgeEntry(doc,['body3/fillet4/round/e5','body3/import2/face/9'],'e9'),{id:'e9',faces:['body3/import2/face/9','body3/fillet4/round/e5']});
 assert.deepEqual(F.edgeEntry(doc,['body3/import2/face/9','body3/fillet4/round/e5']).faces,['body3/import2/face/9','body3/fillet4/round/e5']);
 // a reader keeps either order as written
 const reversed=structuredClone(doc);reversed.commands[1].edges[0].faces.reverse();
 assert.equal(text(S.readCadDocument(structuredClone(reversed))),text(reversed));
 // editing the edges gives new entries their IDs, through edgeEntry
 const edited=F.editFeature(doc,'fillet4',{edges:[doc.commands[1].edges[0],{faces:['body3/import2/face/77','body3/import2/face/12']}]});
 assert.deepEqual(edited.commands[1].edges.at(-1),{id:'e7',faces:['body3/import2/face/12','body3/import2/face/77']});
 assert.equal(edited.next_id,8);
 // the editable fields of each new command (sections 4 and 7)
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.import,['item','occurrence']);
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.fillet,['radius','edges']);
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.chamfer,['distance','edges']);
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.offset_faces,['distance','faces']);
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.delete_faces,['faces']);
 refused(()=>F.editFeature(doc,'import2',{file:'file9'}),'CAD_SCHEMA','/commands/0/file');
 refused(()=>F.editFeature(doc,'fillet4',{body:'body9'}),'CAD_SCHEMA','/commands/1/body');
 assert.equal(F.editFeature(doc,'import2',{occurrence:[0,2]}).commands[0].occurrence.join(),'0,2');
});

test('deleting a feature whose faces a later command names is refused with that command',()=>{
 const doc=bracket();
 refused(()=>F.deleteFeature(doc,'import2'),'CAD_FEATURE_IN_USE','/commands/0',{dependents:['fillet4','offset6']});
 const chamfered=F.addFeature(doc,{op:'chamfer',body:'body3',distance:0.5,edges:[{faces:['body3/fillet4/round/e5','body3/import2/face/12']}]}).doc;
 refused(()=>F.deleteFeature(chamfered,'fillet4'),'CAD_FEATURE_IN_USE','/commands/1',{dependents:['chamfer7']});
 assert.deepEqual(F.featureDependents(chamfered,'offset6'),[]);
 // a workplane on an imported face is a dependent as in version 5
 const planed=F.addSketch(doc,{on_face:'body3/import2/face/102',offset:0}).doc;
 assert.ok(F.featureDependents(planed,'import2').includes('wp7'));
});

test('a file is removed with its last import, and a read file that no import uses is kept',()=>{
 let doc=F.addImport(blank(),{name:'a.step',text:STEP,solids:[{item:187,occurrence:[]},{item:187,occurrence:[1]}]}).doc;
 doc=F.deleteFeature(doc,'import4');
 assert.equal(doc.files.length,1,'one import still names the file');
 const none=F.deleteFeature(doc,'import2');
 assert.deepEqual([none.files,none.commands],[[],[]],'the last import takes its file in the same edit');
 // a document read with an unused file keeps it, through reading, saving and other edits
 const unused={...none,files:doc.files};
 const read=S.readCadDocument(structuredClone(unused));
 assert.equal(text(read),text(unused));
 const edited=F.addSketch(read,{plane:'XY'}).doc;
 assert.equal(edited.files.length,1);
});

test('renaming a body rewrites its face references in workplanes, as for edges and face edits',()=>{
 // a built body (an extrusion's body can be renamed; an import's cannot)
 let doc=D.extrudeCad(D.drawCadRectangle(blank(),[0,0],[20,10]),5);
 const pre='body3/extrude2/sketch1/',post='body40/extrude2/sketch1/';
 doc=F.addSketch(doc,{on_face:pre+'end',offset:1}).doc;
 doc=P.addMaterial(doc,{name:'Steel',thermal_conductivity:45}).doc;doc=P.setBodySettings(doc,['body3'],{material:doc.materials[0].id});
 const out=F.editFeature(doc,'extrude2',{body:'body40'});
 assert.equal(out.workplanes[0].on_face,post+'end');
 assert.deepEqual(out.bodies,[{body:'body40',material:doc.materials[0].id}]);
});

test('a body that a fillet or face edit changes cannot be renamed, as in version 5',()=>{
 // the coordinator's reading of section 6: the edges and faces of a fillet or face edit lie on its
 // own body, which no longer resolves after a rename; the refusal is the version 5 one
 let doc=D.extrudeCad(D.drawCadRectangle(blank(),[0,0],[20,10]),5);
 const pre='body3/extrude2/sketch1/';
 doc=F.addFeature(doc,{op:'fillet',body:'body3',radius:1,edges:[{faces:[pre+'end',pre+'side/top']}]}).doc;
 refused(()=>F.editFeature(doc,'extrude2',{body:'body40'}),'CAD_ID_UNKNOWN','/commands/2/body');
 const holed=F.addFeature(D.extrudeCad(D.drawCadRectangle(blank(),[0,0],[20,10]),5),{op:'delete_faces',body:'body3',faces:[pre+'side/left']}).doc;
 refused(()=>F.editFeature(holed,'extrude2',{body:'body40'}),'CAD_ID_UNKNOWN','/commands/2/body');
});

test('a unit change scales fillet radii and chamfer and offset distances, keeping the sign',()=>{
 const doc=bracket();
 const chamfered=F.addFeature(doc,{op:'chamfer',body:'body3',distance:0.5,edges:[{faces:['body3/import2/face/1','body3/import2/face/2']}]}).doc;
 const negative=F.editFeature(chamfered,'offset6',{distance:-1.5});
 const cm=D.changeCadUnit(negative,'cm');
 assert.deepEqual([cm.commands[1].radius,cm.commands[2].distance,cm.commands[3].distance],[0.2,-0.15,0.05]);
 assert.equal(cm.files[0].text,STEP,'a STEP file keeps its own unit');
 // the bounds hold in millimetres, whatever the unit: 0.0005 mm is too small, 0.002 mm is not
 refused(()=>F.editFeature(cm,'fillet4',{radius:0.00005}),'CAD_RANGE','/commands/1/radius');
 assert.equal(F.editFeature(cm,'fillet4',{radius:0.0002}).commands[1].radius,0.0002);
});

test('a face drag adds, edits or deletes one offset of that face',()=>{
 const doc=bracket(),face='body3/import2/face/7';
 const moved=F.offsetFaceDrag(doc,face,2);
 assert.deepEqual(moved.commands.at(-1),{op:'offset_faces',id:'offset7',body:'body3',distance:2,faces:[face]});
 // the next drag of the same face edits that last offset; a drag back to 0 deletes it
 const further=F.offsetFaceDrag(moved,face,-1);
 assert.equal(further.commands.length,moved.commands.length);assert.equal(further.commands.at(-1).distance,-1);
 assert.equal(text(F.offsetFaceDrag(further,face,0)),text({...doc,next_id:moved.next_id}));
 assert.equal(F.offsetFaceDrag(moved,face,2),moved,'the same distance changes nothing');
 // 0 with no such last command records nothing; another face, or a last offset of several faces, adds one
 assert.equal(F.offsetFaceDrag(doc,face,0),doc);
 assert.equal(F.offsetFaceDrag(moved,'body3/import2/face/8',1).commands.length,moved.commands.length+1);
 // the fixture's last command is offset6 of face 102 alone: dragging that face edits it
 const edited=F.offsetFaceDrag(doc,'body3/import2/face/102',1);
 assert.deepEqual([edited.commands.length,edited.commands.at(-1).id,edited.commands.at(-1).distance],[doc.commands.length,'offset6',1]);
 refused(()=>F.offsetFaceDrag(doc,face,1e-4),'CAD_RANGE','/commands/3/distance');
});

test('a new document takes a name and a unit; a document without file texts is at most 128 KiB',()=>{
 assert.deepEqual([D.blankCadDocument().name,D.blankCadDocument().unit],['CAD model','mm']);
 const named=D.blankCadDocument('bracket','in');
 assert.deepEqual([named.name,named.unit,named.files],['bracket','in',[]]);
 // the size is counted on compact JSON without the files' text, in UTF-8 bytes, as the server counts it
 const doc=F.addImport(blank(),{name:'a.step',text:STEP.repeat(4000),solids:[{item:187,occurrence:[]}]}).doc;
 const withoutText=S.documentBytes(doc);
 assert.equal(withoutText,Buffer.byteLength(JSON.stringify({...doc,files:doc.files.map(({text,...f})=>f)})));
 assert.ok(withoutText<2000,'the file text is not counted');
 // documentBytes at the boundary: a name of n two-byte characters adds 2n bytes
 const pad=n=>({...doc,name:'é'.repeat(n)}),base=S.documentBytes(pad(0)),fits=Math.floor((S.CAD_DOCUMENT_LIMIT-base)/2);
 assert.equal(S.documentBytes(pad(fits)),base+2*fits);
 assert.ok(S.documentBytes(pad(fits))<=S.CAD_DOCUMENT_LIMIT&&S.documentBytes(pad(fits+1))>S.CAD_DOCUMENT_LIMIT);
 // a valid document beyond the limit is refused with CAD_SIZE when read, whatever its file text
 const refs=k=>Array.from({length:128},(_,j)=>`body3/import2/face/${k*1000+j}`.padEnd(250,'x'));
 const big={...doc,next_id:20,conditions:[0,1,2,3,4].map(k=>({id:'bc'+(10+k),kind:'mesh_size',size:1,faces:refs(k),unresolved:[]}))};
 assert.ok(S.documentBytes(big)>S.CAD_DOCUMENT_LIMIT);
 refused(()=>S.readCadDocument(big),'CAD_SIZE','');
 assert.equal(S.readCadDocument({...big,conditions:big.conditions.slice(0,3)}).conditions.length,3,'under the limit it reads');
});
