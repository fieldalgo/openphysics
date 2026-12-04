// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Extrude features in the 3D builder (slice E1 of the Studio 3D builder): Add feature → Extrude, the
// profile chooser (rectangle, trapezoid, polygon) with each profile's 2D fields, zmin and zmax, the
// tree row, Undo, parameters in use, and W11 (file part) for a model with an extrude: the document
// digest is equal after Save and Open, for the session and the project, with and without a run.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let M,E,S,N,PF;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');E=await import(STATIC+'workspace-model3d-extrude.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');N=await import(STATIC+'workspace-notebook.mjs');PF=await import(STATIC+'workspace-project-file.mjs');});
const comp=doc=>doc.geometry.components.c;
const extrude=(name,profile,z=[0,1],material='m')=>({name,type:'extrude',profile:JSON.parse(JSON.stringify(profile)),zmin:z[0],zmax:z[1],material});
const RECT={type:'rect',x:2,y:2,w:3,h:2},TRAPEZOID={type:'trapezoid',cx:5,y:2,w:4,w_top:2,h:3},TRIANGLE={type:'polygon',points:[[1,1],[6,1],[3,7]]};
const docOf=features=>({openphysics:'0.3',materials:{m:{},ma:{},mb:{}},geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',
 domain:{xmin:0,xmax:10,ymin:0,ymax:10,zmin:0,zmax:2.5},background:{material:'air'},features}}},mesh:{element_size:'0.8 mm'}});
// X4 of the server tests: two slab layers and a trapezoid extrude across their interface
const x4=()=>docOf([{name:'stack',type:'layers',z0:0,layers:[{name:'a',thickness:1,material:'ma'},{name:'b',thickness:1.5,material:'mb'}]},extrude('pad',TRAPEZOID,[0.5,2],'m')]);
const field=(doc,i,label)=>M.fieldsOf(doc,`feature:${i}`).find(f=>f.label===label);
const edit=(doc,i,label,raw)=>M.editField(doc,field(doc,i,label),raw);
const labels=(doc,i)=>M.fieldsOf(doc,`feature:${i}`).map(f=>f.label);

test('Add feature takes Extrude: a rectangle over the middle of the domain',()=>{
 assert.deepEqual(M.FEATURE_TYPES.map(t=>[t.label,t.available]),[['Box',true],['Layers',true],['Extrude',true],['Cylinder',true],['Sphere',true]]);
 const d=M.addFeature(docOf([]),'extrude');
 assert.deepEqual(comp(d).features,[{name:'extrude',type:'extrude',profile:{type:'rect',x:2.5,y:2.5,w:5,h:5},zmin:0.625,zmax:1.875,material:'m'}]);
 assert.equal(comp(M.addFeature(d,'extrude')).features[1].name,'extrude_2');
 // a domain written with parameters: the numbers the check evaluated
 const p=docOf([]);comp(p).domain.zmax='t';
 assert.deepEqual(comp(M.addFeature(p,'extrude',{domain:{xmin:0,xmax:10,ymin:0,ymax:10,zmin:0,zmax:4}})).features[0].profile,{type:'rect',x:2.5,y:2.5,w:5,h:5});
 assert.equal(comp(M.addFeature(p,'extrude',{domain:{xmin:0,xmax:10,ymin:0,ymax:10,zmin:0,zmax:4}})).features[0].zmax,3);
});

test('the form: name, the profile chooser, the profile\'s 2D fields, zmin, zmax, material and element size',()=>{
 assert.deepEqual(E.PROFILE_TYPES.map(t=>[t.type,t.label]),[['rect','Rectangle'],['trapezoid','Trapezoid'],['polygon','Polygon']]);
 assert.deepEqual(labels(docOf([extrude('pad',RECT)]),0),['name','profile','profile x','profile y','profile w','profile h','zmin','zmax','material','Element size']);
 assert.deepEqual(labels(docOf([extrude('pad',TRAPEZOID)]),0),['name','profile','profile cx','profile y','profile w','profile w_top','profile h','zmin','zmax','material','Element size']);
 assert.deepEqual(labels(docOf([extrude('pad',TRIANGLE)]),0),['name','profile','vertex 1 x','vertex 1 y','vertex 2 x','vertex 2 y','vertex 3 x','vertex 3 y','zmin','zmax','material','Element size']);
 const d=docOf([extrude('pad',TRAPEZOID)]),choice=field(d,0,'profile');
 assert.deepEqual([choice.kind,choice.key,choice.value,choice.other],['choice','features[0].profile.type','trapezoid',null]);
 assert.deepEqual([field(d,0,'profile w_top').key,field(d,0,'profile w_top').optional],['features[0].profile.w_top',true]);
 assert.equal(field(docOf([extrude('pad',TRIANGLE)]),0,'vertex 3 y').key,'features[0].profile.points[2][1]');
 assert.equal(M.getField(docOf([extrude('pad',TRIANGLE)]),'features[0].profile.points[2][1]'),7);
 assert.equal(M.fieldNote(d,'features[0].profile.w'),'= 0.004 m');
});

test('profile fields are length fields: numbers, quantities, parameters and expressions',()=>{
 let d=docOf([extrude('pad',RECT)]);
 d=edit(d,0,'profile w','4').doc;assert.equal(comp(d).features[0].profile.w,4);
 d=edit(d,0,'profile x','500 um').doc;assert.equal(comp(d).features[0].profile.x,'500 um');
 d=M.addParameter(d,'h_pad','2 mm');
 d=edit(d,0,'profile h','h_pad').doc;assert.equal(comp(d).features[0].profile.h,'h_pad');
 assert.equal(M.fieldNote(d,'features[0].profile.h'),'= h_pad (2 mm)');
 d=edit(d,0,'zmax','h_pad / 2').doc;assert.equal(comp(d).features[0].zmax,'h_pad / 2');
 assert.equal(edit(d,0,'profile y','two').problem,undefined);          // a name: the server evaluates it
 assert.equal(edit(d,0,'profile y','2 furlongs').problem,'furlongs is not a length unit (m, mm, um, nm).');
 const poly=edit(docOf([extrude('pad',TRIANGLE)]),0,'vertex 2 x','w_pad').doc;
 assert.deepEqual(comp(poly).features[0].profile.points[1],['w_pad',1]);
});

test('rules are scale-free: sizes above 0, zmin < zmax, a simple polygon; no window and no minimum size',()=>{
 const d=docOf([extrude('pad',TRAPEZOID)]);
 assert.equal(edit(d,0,'profile w','0').problem,'Pad profile w must be greater than 0 mm.');
 assert.equal(edit(d,0,'profile h','-1').problem,'Pad profile h must be greater than 0 mm.');
 assert.equal(edit(d,0,'profile w_top','0').problem,'Pad profile w_top must be greater than 0 mm.');
 assert.equal(edit(d,0,'profile w_top','0 um').problem,'Pad profile w_top must be greater than 0 mm.');
 assert.equal('w_top' in comp(edit(d,0,'profile w_top','').doc).features[0].profile,false,'an empty w_top is left out (the contract\'s default: w)');
 assert.equal(comp(edit(d,0,'profile w','1e-9').doc).features[0].profile.w,1e-9,'no minimum size');
 assert.equal(comp(edit(d,0,'profile cx','-5000').doc).features[0].profile.cx,-5000,'no window: the engine clips to the domain');
 assert.equal(edit(d,0,'zmax','0').problem,'Pad z max must be greater than 0 mm.');
 assert.equal(edit(d,0,'zmin','1').problem,'Pad z min must be less than 1 mm.');
 assert.equal(comp(edit(d,0,'zmax','99').doc).features[0].zmax,99,'above the domain: allowed, as for a cylinder');
 assert.equal(comp(edit(d,0,'zmin','-3').doc).features[0].zmin,-3);
 // the 2D builder's polygon rule, for vertices written in numbers
 const bow=docOf([extrude('pad',{type:'polygon',points:[[0,0],[4,0],[4,4],[0,4]]})]);
 assert.deepEqual(comp(edit(bow,0,'vertex 3 x','3').doc).features[0].profile.points[2],[3,4]);
 assert.equal(edit(bow,0,'vertex 3 x','-1').problem,'Polygon edges 2 and 4 cross or touch.');
 assert.equal(edit(bow,0,'vertex 3 y','-4').problem,'Polygon edges 1 and 3 cross or touch.');
 assert.equal(edit(bow,0,'vertex 2 x','0').problem,'Polygon vertices 1 and 2 are the same point.');
 assert.equal(E.polygonProblem([[0,0],[4,0],[4,4],[2,0]]),'Polygon edges 1 and 3 cross or touch.');
 assert.equal(E.polygonProblem([[0,0],[4,0],['w',4]]),'','a parameter: the server decides');
});

test('the profile chooser keeps the corner box; zmin, zmax, name and material stay',()=>{
 const d=docOf([extrude('pad',RECT,[0.5,2],'ma')]);
 const t=E.setProfile(d,0,'trapezoid');
 assert.deepEqual(comp(t).features[0],{name:'pad',type:'extrude',profile:{type:'trapezoid',cx:3.5,y:2,w:3,w_top:1.5,h:2},zmin:0.5,zmax:2,material:'ma'});
 const p=E.setProfile(t,0,'polygon');
 assert.deepEqual(comp(p).features[0].profile,{type:'polygon',points:[[2,2],[5,2],[5,4],[2,4]]});
 assert.deepEqual(comp(E.setProfile(p,0,'rect')).features[0].profile,RECT);
 assert.deepEqual(E.setProfile(d,0,'rect'),d);
 // written with a parameter: the unit square, the person types the rest
 const q=docOf([extrude('pad',{type:'rect',x:'a',y:0,w:1,h:1})]);
 assert.deepEqual(comp(E.setProfile(q,0,'polygon')).features[0].profile.points,[[0,0],[1,0],[1,1],[0,1]]);
 // a circle profile from a file is shown as not taken; choosing a profile replaces it over its box
 const c=docOf([extrude('e',{type:'circle',cx:7,cy:7,r:1})]),choice=field(c,0,'profile');
 assert.equal(choice.other,'circle (not taken)');
 assert.deepEqual(M.fieldsOf(c,'feature:0').filter(f=>f.kind==='fixed').map(f=>[f.label,f.value]),[['profile cx','7'],['profile cy','7'],['profile r','1']]);
 assert.equal(E.profileNotTaken('circle'),'A circle profile is not taken; the check says why in Messages. Choose a profile to replace it.');
 assert.deepEqual(comp(E.setProfile(c,0,'rect')).features[0].profile,{type:'rect',x:6,y:6,w:2,h:2});
 assert.throws(()=>E.setProfile(c,0,'circle'),{message:'Unknown profile circle.'});
 assert.throws(()=>E.setProfile(docOf([{name:'b',type:'box'}]),0,'rect'),{message:'Only an extrude has a profile.'});
});

test('changing profiles and inserting vertices preserves a narrow feature at a large offset',()=>{
 const x=1_000_000, d=docOf([extrude('pad',{type:'rect',x,y:0,w:0.5,h:1})]);
 const polygon=E.setProfile(d,0,'polygon');
 assert.deepEqual(comp(polygon).features[0].profile.points,[[x,0],[x+0.5,0],[x+0.5,1],[x,1]]);
 const withVertex=E.addVertex(polygon,0,0);
 assert.deepEqual(comp(withVertex).features[0].profile.points[1],[x+0.25,0]);
});

test('a polygon holds 3 to 12 vertices: Add vertex and Remove vertex',()=>{
 let d=docOf([extrude('pad',TRIANGLE)]);
 assert.throws(()=>E.removeVertex(d,0,0),{message:'A polygon holds 3 to 12 vertices.'});
 d=E.addVertex(d,0,2);                                      // after the last vertex: the middle of the closing edge
 assert.deepEqual(comp(d).features[0].profile.points,[[1,1],[6,1],[3,7],[2,4]]);
 d=E.addVertex(d,0,0);
 assert.deepEqual(comp(d).features[0].profile.points,[[1,1],[3.5,1],[6,1],[3,7],[2,4]]);
 assert.deepEqual(comp(E.removeVertex(d,0,1)).features[0].profile.points,[[1,1],[6,1],[3,7],[2,4]]);
 for(let k=0;k<7;k++)d=E.addVertex(d,0,0);
 assert.equal(comp(d).features[0].profile.points.length,12);
 assert.throws(()=>E.addVertex(d,0,0),{message:'A polygon holds 3 to 12 vertices.'});
 // a vertex written with a parameter: the new vertex is a copy, to be typed
 const q=docOf([extrude('pad',{type:'polygon',points:[['a',0],[4,0],[2,3]]})]);
 assert.deepEqual(comp(E.addVertex(q,0,0)).features[0].profile.points[1],['a',0]);
 // edge names from a file are shown read-only and fix the vertex count
 const named=docOf([extrude('pad',{type:'polygon',points:[[1,1],[6,1],[3,7]],edges:['south','east','west']})]);
 assert.deepEqual([field(named,0,'edge names').kind,field(named,0,'edge names').value],['fixed','south, east, west']);
 assert.throws(()=>E.addVertex(named,0,0),{message:E.NAMED_EDGES});
 assert.throws(()=>E.removeVertex(named,0,0),{message:E.NAMED_EDGES});
 assert.throws(()=>E.addVertex(docOf([extrude('pad',RECT)]),0,0),{message:'Only a polygon profile has vertices.'});
});

test('a session with malformed polygon points keeps its document for the check and offers a replacement profile',()=>{
 for(const points of [undefined,{},null,[],[null],[[1]],[[1,2,3]]]){
  const profile=points===undefined?{type:'polygon'}:{type:'polygon',points};
  const doc=docOf([extrude('pad',profile)]);
  const opened=N.parseSession(S.writeModel3dSession(doc)).document;
  const f=comp(opened).features[0];
  assert.equal(field(opened,0,'profile').value,'polygon');
  assert.ok(!labels(opened,0).some(label=>label.startsWith('vertex ')));
  assert.equal(E.vertexActions(f,String),'');
  assert.doesNotThrow(()=>M.treeRows(opened,null));
  assert.deepEqual(comp(E.setProfile(opened,0,'rect')).features[0].profile,{type:'rect',x:0,y:0,w:1,h:1});
  assert.deepEqual(opened,doc);
 }
});

test('the form\'s controls: the chooser lists the three profiles; a polygon has its vertex buttons',()=>{
 const esc=s=>String(s);
 const html=E.choiceInput(field(docOf([extrude('pad',TRAPEZOID)]),0,'profile'),esc);
 assert.match(html,/<label class="m3-field" for="m3f-features-0--profile-type"><span id="m3f-features-0--profile-type-label">profile<\/span><select id="m3f-features-0--profile-type" aria-labelledby="m3f-features-0--profile-type-label" data-m3-profile>/);
 assert.deepEqual([...html.matchAll(/<option value="(\w*)"( selected)?( disabled)?>([^<]+)</g)].map(m=>[m[1],!!m[2],m[4]]),[['rect',false,'Rectangle'],['trapezoid',true,'Trapezoid'],['polygon',false,'Polygon']]);
 const other=E.choiceInput(field(docOf([extrude('e',{type:'circle',cx:7,cy:7,r:1})]),0,'profile'),esc);
 assert.match(other,/<option value="" selected disabled>circle \(not taken\)<\/option>/);assert.match(other,/A circle profile is not taken/);
 const tri=E.vertexActions(extrude('pad',TRIANGLE),esc);
 assert.equal((tri.match(/data-m3-unvertex="\d+" disabled/g)||[]).length,3,'three vertices: none can be removed');
 assert.match(tri,/<button type="button" data-m3-vertex="2">Add vertex<\/button>/);
 assert.equal(E.vertexActions(extrude('pad',RECT),esc),'');
 assert.match(E.vertexActions(extrude('pad',{...TRIANGLE,edges:['a','b','c']}),esc),/data-m3-vertex="2" disabled/);
});

test('the tree: the extrude\'s row with its profile, size and z range, its coverage and its problem mark',()=>{
 const check={features:[{text:'covered in part by 2 (pad)',layers:[[0,1],[1,2.5]]},{text:'',profile:'trapezoid',z:[0.5,2]}],regions:[1,2,3],display:{faces:new Array(16).fill({})},mesh:{ok:true,estimate:{tetrahedra:10,seconds:1},key:'k'}};
 const rows=M.treeRows(x4(),check);
 assert.deepEqual(rows.filter(r=>r.level===3&&/^\d/.test(r.label)).map(r=>[r.label,r.note,r.problem]),
  [['1 Layers stack','a · 0–1 mm · b · 1–2.5 mm (covered in part by 2 (pad))',false],['2 Extrude pad','trapezoid 4 / 2 × 3 · z 0.5–2 mm',false]]);
 const note=features=>M.treeRows(docOf(features),null)[4].note;
 assert.equal(note([extrude('pad',RECT)]),'rectangle 3 × 2 · z 0–1 mm');
 assert.equal(note([extrude('pad',TRIANGLE)]),'polygon, 3 vertices · z 0–1 mm');
 assert.equal(note([extrude('pad',{type:'trapezoid',cx:5,y:2,w:4,h:3})]),'trapezoid 4 / 4 × 3 · z 0–1 mm');
 assert.equal(note([extrude('e',{type:'circle',cx:7,cy:7,r:1})]),'circle · z 0–1 mm');
 // sizes or z written with parameters: the shape alone, and the z range the check evaluated
 const p=docOf([extrude('pad',{type:'rect',x:0,y:0,w:'w',h:2},[0,'t'])]);
 assert.equal(M.treeRows(p,null)[4].note,'rectangle');
 assert.equal(M.treeRows(p,{features:[{text:'',z:[0,1]}],regions:[],display:{faces:[]},mesh:{ok:true,estimate:{tetrahedra:1,seconds:1}}})[4].note,'rectangle · z 0–1 mm');
 // a refusal at features[i] marks that row (W5): the extrude, or the feature the engine names
 const marked=refused=>M.treeRows(x4(),null,refused).filter(r=>r.problem).map(r=>r.label);
 assert.deepEqual(marked({feature_index:1,path:'geometry.components.c.features[1]'}),['2 Extrude pad']);
 assert.deepEqual(marked({feature_index:0,path:'geometry.components.c.features[0]'}),['1 Layers stack']);
 assert.deepEqual(M.refusalMessage({refused:"extrude 'e' is not taken yet in a 3d component (an extruded circle is a cylinder); …",code:'E-3D-COMBINATION',path:'geometry.components.c.features[1]',feature_index:1}),
  {text:"extrude 'e' is not taken yet in a 3d component (an extruded circle is a cylinder); …",details:'E-3D-COMBINATION at geometry.components.c.features[1]',feature:1});
});

test('feature operations and Undo take an extrude as any feature',()=>{
 const start=docOf([extrude('pad',RECT)]),h=new M.Model3dHistory(start);
 const edited=edit(start,0,'profile w','4').doc;h.record(edited);
 const trap=E.setProfile(edited,0,'trapezoid');h.record(trap);
 const poly=E.addVertex(E.setProfile(trap,0,'polygon'),0,0);h.record(poly);
 assert.deepEqual(h.undo(),trap);assert.deepEqual(h.undo(),edited);assert.deepEqual(h.undo(),start);assert.equal(h.canUndo,false);
 assert.deepEqual(h.redo(),edited);assert.deepEqual(h.redo(),trap);assert.deepEqual(h.redo(),poly);
 const two=M.duplicateFeature(poly,0);
 assert.deepEqual(comp(two).features.map(f=>f.name),['pad','pad_2']);assert.deepEqual(comp(two).features[1].profile,comp(poly).features[0].profile);
 assert.deepEqual(comp(M.moveFeature(M.addFeature(two,'box'),2,-1)).features.map(f=>f.type),['extrude','box','extrude']);
 assert.equal(M.deletedText(two,1),'pad_2 deleted; Undo restores it.');
 assert.equal(edit(two,1,'name','pad').problem,'pad is already the name of another feature.');
 assert.equal(edit(two,1,'material','gold').problem,'gold is not a material of this model (m, ma, mb).');
 assert.equal(comp(edit(two,1,'material','').doc).features[1].material,null,'void: a hole');
});

test('parameters in use name the profile fields in words',()=>{
 let d=M.addParameter(M.addParameter(docOf([extrude('pad',RECT),extrude('tri',TRIANGLE)]),'w','3 mm'),'t','1 mm');
 d=edit(edit(edit(d,0,'profile w','w').doc,0,'zmax','t').doc,1,'vertex 3 x','w').doc;
 assert.equal(M.fieldWords(d,'features[0].profile.w'),'pad profile w');
 assert.equal(M.fieldWords(d,'features[1].profile.points[2][0]'),'tri vertex 3 x');
 assert.equal(M.fieldWords(d,'features[0].zmax'),'pad zmax');
 // the check lists used_by as field keys; the refusal names them in the model's order
 assert.throws(()=>M.deleteParameter(d,'w',['features[1].profile.points[2][0]','features[0].profile.w']),{message:'w is used by pad profile w, tri vertex 3 x.'});
 assert.throws(()=>M.deleteParameter(d,'t',['features[0].zmax']),{message:'t is used by pad zmax.'});
});

test('W11 (file part): a model with an extrude has the same document digest after Save and Open',()=>{
 const doc=x4(),before=S.documentDigest(doc);
 // the session, without runs
 const text=S.writeModel3dSession(doc,{camera:'iso'}),read=N.parseSession(text);
 assert.deepEqual(read.document,doc);assert.equal(S.documentDigest(read.document),before);
 assert.equal(S.writeModel3dSession(read.document,read.view),text,'a second save writes the same bytes');
 // the session, with a run record of this document
 const rec=JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-run-record.json'),'utf8'));
 rec.document=x4();rec.document_sha256=before;
 const withRun=S.writeModel3dSession(doc,null,[rec]),readRun=N.parseSession(withRun);
 assert.equal(S.documentDigest(readRun.document),before);assert.equal(S.documentDigest(readRun.runs[0].document),before);
 assert.equal(S.canonicalDigest(readRun.runs[0].values),S.canonicalDigest(rec.values));
 assert.equal(S.canonicalDigest(readRun.runs[0].surface),S.canonicalDigest(rec.surface));
 assert.equal(S.writeModel3dSession(readRun.document,readRun.view,readRun.runs),withRun);
 // the project, with and without the run
 for(const session of [text,withRun]){
  const entry=PF.projectEntry({id:'m3',kind:'model3d',title:'Extrude model',card:null,text:session});
  const out=PF.writeProject({name:'Extrude study',savedAt:'2026-11-29T10:00:00.000Z',studio:'0.0.2',active:'m3',entries:[entry]});
  const model=PF.readProject(out.text).models[0];
  assert.equal(S.documentDigest(model.session.document),before);
  assert.equal(PF.writeProject({name:'Extrude study',savedAt:'2026-11-29T10:00:00.000Z',studio:'0.0.2',active:'m3',
   entries:[PF.projectEntry({id:model.id,kind:model.kind,title:model.title,card:model.card,text:model.text})]}).text,out.text);
 }
});

test('the form\'s wiring: the chooser and the vertex buttons apply their operation to the document',()=>{
 // a host with the three kinds of control, as the form renders them for a polygon extrude
 const control=dataset=>({dataset,handlers:{},addEventListener(type,fn){this.handlers[type]=fn;}});
 const chooser=control({}),add=control({m3Vertex:'2'}),removes=[control({m3Unvertex:'0'}),control({m3Unvertex:'1'})];
 const host={querySelector:sel=>sel==='[data-m3-profile]'?chooser:sel==='[data-m3-vertex]'?add:null,querySelectorAll:sel=>sel==='[data-m3-unvertex]'?removes:[]};
 let doc=docOf([{name:'b',type:'box',xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1,material:'m'},extrude('pad',TRIANGLE)]);
 const said=[];
 E.bindExtrude(host,1,fn=>{try{doc=fn(doc);}catch(e){said.push(e.message);}});
 add.handlers.click({currentTarget:add});
 assert.deepEqual(comp(doc).features[1].profile.points,[[1,1],[6,1],[3,7],[2,4]]);
 removes[1].handlers.click();
 assert.deepEqual(comp(doc).features[1].profile.points,[[1,1],[3,7],[2,4]]);
 removes[0].handlers.click();
 assert.deepEqual(said,['A polygon holds 3 to 12 vertices.'],'the page says why, the document is unchanged');
 assert.equal(comp(doc).features[1].profile.points.length,3);
 chooser.handlers.change({target:{value:'rect'}});
 assert.deepEqual(comp(doc).features[1].profile,{type:'rect',x:1,y:1,w:2,h:6});
 assert.equal(comp(doc).features[0].type,'box','the other feature is untouched');
 // a form without these controls (a box) wires nothing
 E.bindExtrude({querySelector:()=>null,querySelectorAll:()=>[]},0,()=>assert.fail('nothing to apply'));
});
