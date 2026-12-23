// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const {test,before}=require('node:test');const assert=require('node:assert/strict');
let S,opticalDocument,opticalBlock,runTableCsv,opticalSettings,snapshot;
before(async()=>{
 S=await import('../../packages/simcase/src/simcase/studio/static/workspace-shapes.mjs');
 ({opticalDocument,opticalBlock}=await import('../../packages/simcase/src/simcase/studio/static/workspace-optical.mjs'));
 ({runTableCsv,opticalSettings}=await import('../../packages/simcase/src/simcase/studio/static/workspace-notebook.mjs'));
 ({snapshot}=await import('../../packages/simcase/src/simcase/studio/static/workspace-project.mjs'));
});
const rect=(name,x,y,w,h,material='Silicon')=>({name,type:'rect',material,x,y,w,h});
const state=shapes=>({wavelength:1550,coreMesh:30,shapes,electric:false,heat:false,structure:false,optics:true});
const setup={materials:{Core:'Silicon',Oxide:'Silica',Heater:''},temperature:293.15,cooling:'',fixed:'',terminal:''};

test('rectangles, circles and polygons are checked against the window, size and simplicity',()=>{
 assert.deepEqual(S.validateShapes([rect('Core',-250,0,500,220)]),[rect('Core',-250,0,500,220)]);
 const bad=[[],[rect('',0,0,100,100)],[rect('background',0,0,100,100)],[rect(' Core',0,0,100,100)],[rect('Core',0,0,9,100)],[rect('Core',1400,0,200,100)],[rect('Core',0,-1300,100,200)],
  [{name:'C',type:'circle',material:'Silicon',cx:0,cy:1100,r:200}],[{name:'C',type:'circle',material:'Silicon',cx:0,cy:0,r:5}],[{name:'C',type:'ellipse',material:'Silicon'}],
  [{name:'P',type:'polygon',material:'Silicon',points:[[0,0],[100,0]]}],[{name:'P',type:'polygon',material:'Silicon',points:[[0,0],[100,100],[100,0],[0,100]]}],
  [{name:'P',type:'polygon',material:'Silicon',points:[[0,0],[100,0],[100,0.5],[0,100]]}],[{name:'P',type:'polygon',material:'Silicon',points:[[0,0],[100,0],[200,0]]}],
  [rect('Core',0,0,100,100,'Gold')],[rect('A',0,0,100,100),rect('a',200,0,100,100)],Array.from({length:9},(_,i)=>rect('R'+i,-1500+i*300,0,100,100)),
  [{...rect('Core',0,0,100,100),x:'0'}],[{...rect('Core',0,0,100,100),w:Infinity}]];
 for(const shapes of bad)assert.throws(()=>S.validateShapes(shapes),undefined,JSON.stringify(shapes));
 const poly={name:'Trapezoid',type:'polygon',material:'Silicon',points:[[-300,0],[300,0],[200,220],[-200,220]]};
 assert.deepEqual(S.validateShape(poly),poly);assert.equal(S.polygonArea(poly.points),110000);
 assert.deepEqual(S.validateShape(rect('Edge',-1500,-1200,3000,2400)),rect('Edge',-1500,-1200,3000,2400));
});
test('touching rectangles reach the solver with identical shared coordinates',()=>{
 // format 0.3: the design's nanometres as written (geometry.length_unit "nm"), sizes as quantity strings
 const slot=[rect('Left',-300,0,250,220),rect('Right',50,0,250,220),rect('Slot',-50,0,100,220,'Air')];
 const d=opticalDocument(state(slot),setup),[a,b,c]=d.geometry.shapes;
 assert.equal(d.geometry.length_unit,'nm');
 assert.equal(a.points[1][0],c.points[0][0]);assert.equal(c.points[1][0],b.points[0][0]);assert.equal(a.points[1][0],-50);
 assert.equal(c.material,'physmat:vacuum');assert.equal(c.element_size,undefined);assert.equal(a.element_size,'30 nm');
 assert.deepEqual(d.mesh.grading.position,['0 nm','110 nm']);
 assert.notEqual(100.1+200.2,300.3);const decimal=opticalDocument(state([rect('A',100.1,0,200.2,100),rect('B',300.3,0,100,100)]),setup).geometry.shapes;
 assert.equal(decimal[0].points[1][0],decimal[1].points[0][0]);
});
test('readiness needs assigned materials, a guiding shape and a silica background',()=>{
 assert.equal(opticalBlock(state([rect('Core',-250,0,500,220)]),setup),'');
 assert.match(opticalBlock(state([rect('Core',-250,0,500,220,'')]),setup),/Assign a material to Core/);
 assert.match(opticalBlock(state([rect('Core',-250,0,500,220,'Air')]),setup),/silicon or silicon nitride/);
 assert.match(opticalBlock(state([rect('Core',-250,0,500,220)]),{...setup,materials:{...setup.materials,Oxide:'Air'}}),/silica/);
 assert.throws(()=>opticalDocument(state([rect('Core',-250,0,500,220,'Air')]),setup));
});
test('summaries, overlaps and new shapes stay unique and inside the window',()=>{
 const shapes=[rect('Slab',-1500,0,3000,90),rect('Rib',-250,0,500,220),{name:'Rod',type:'circle',material:'Air',cx:1000,cy:-800,r:100}];
 assert.equal(S.designSummary({shapes:[shapes[1]]}),'500 × 220 nm · Silicon');assert.equal(S.designSummary({shapes}),'Slab 3000 × 90 + Rib 500 × 220 + Rod r 100 nm · Silicon, Air');
 assert.equal(S.designSummary({shapes:[shapes[2]]}),'r 100 nm circle · Air');
 assert.deepEqual(S.overlappingPairs(shapes),[[0,1]]);
 let list=[...shapes];for(const type of ['rect','circle','polygon','rect']){const shape=S.newShape(type,list);S.validateShape(shape);list=[...list,shape];}
 assert.deepEqual(list.slice(3).map(s=>s.name),['Rectangle 1','Circle 1','Polygon 1','Rectangle 2']);S.validateShapes(list.slice(0,8));
 const copy=S.duplicateShape(shapes[0],shapes);assert.equal(copy.name,'Slab copy 1');assert.equal(copy.x,-1500);
 const moved=S.duplicateShape(shapes[1],shapes);assert.equal(moved.x,-150);assert.equal(S.duplicateShape(moved,[...shapes,moved]).name,'Rib copy 2');
});
test('run tables keep the single-rectangle columns in SI under `name [unit]` headers and describe every shape',()=>{
 const field={node_coordinates:[[0,0],[1e-6,0],[0,1e-6]],triangles:[[0,1,2]],real:[[[1,0,0]],[[0,1,0]]],imag:[[[0,0,0]],[[0,0,0]]]};
 const single=snapshot({width:500,voltage:1,electric:false,heat:false,structure:false,optics:true},setup);
 const multi=snapshot({width:500,voltage:1,electric:false,heat:false,structure:false,optics:true,shapes:[rect('Slab',-1500,0,3000,90),{name:'Rod',type:'circle',material:'Silicon nitride',cx:0,cy:500,r:150}]},setup);
 const run=(job,input)=>({job,completedAt:'2026-10-27T00:00:00Z',input,settings:opticalSettings(),effective_index:[2.5,1.8],field,origin:'local'});
 const rows=runTableCsv([run('aaaaaaa1',single),run('aaaaaaa2',multi)]).trim().split('\n');
 assert.ok(rows[0].includes('"core_width [m]","core_height [m]","vacuum_wavelength [m]","core_element_size [m]","core_material","shapes","candidate","effective_index [1]"'));
 assert.ok(rows[1].includes('"5e-7","2.2e-7","0.00000155","3e-8","Silicon","Core: rect Silicon x -250…250, y 0…220 nm"'));
 assert.ok(rows[3].includes('"","","0.00000155","3e-8","","Slab: rect Silicon x -1500…1500, y 0…90 nm | Rod: circle Silicon nitride centre (0, 500), r 150 nm"'));
});
test('round 11: the run table keeps its columns in place and adds Im n_eff and n_g after origin',()=>{
 const field={node_coordinates:[[0,0],[1e-6,0],[0,1e-6]],triangles:[[0,1,2]],real:[[[1,0,0]],[[0,1,0]]],imag:[[[0,0,0]],[[0,0,0]]]};
 const input=snapshot({width:500,voltage:1,electric:false,heat:false,structure:false,optics:true},setup);
 const base={completedAt:'2026-10-27T00:00:00Z',input,settings:opticalSettings(),field,origin:'local'};
 // a run of this tab keeps Im n_eff beside the real parts (validateRun); a file record holds {re, im}
 const rows=runTableCsv([{...base,job:'aaaaaaa1',effective_index:[2.5,1.8],group_index:[4.2,null]},{...base,job:'aaaaaaa2',effective_index:[2.5,1.8],effective_index_im:[1e-5,2e-5]},{...base,job:'aaaaaaa3',effective_index:{re:[2.5,1.8],im:[1e-5,2e-5]}}]).trim().split('\n').map(r=>r.split(','));
 const head=rows[0];
 assert.deepEqual(head.slice(-5),['"candidate"','"effective_index [1]"','"origin"','"effective_index_imag [1]"','"group_index [1]"']);
 assert.equal(head.length,15);
 // Re n_eff in its old place; a lossless run reads Im 0; a mode without n_g is empty
 assert.deepEqual(rows[1].slice(-4),['"2.5"','"local"','"0"','"4.2"']);
 assert.deepEqual(rows[2].slice(-4),['"1.8"','"local"','"0"','""']);
 // a lossy run (complex n_eff): Re and Im n_eff, in either shape
 for(const first of [3,5]){assert.deepEqual(rows[first].slice(-4),['"2.5"','"local"','"0.00001"','""']);assert.deepEqual(rows[first+1].slice(-4),['"1.8"','"local"','"0.00002"','""']);}
});
test('alignment meets reference edges exactly and refuses leaving the window',()=>{
 const slot=rect('Slot',-50,0,100,220,'Air'),left=rect('Left',300.3,40,250.1,180),right={name:'Right',type:'polygon',material:'Silicon',points:[[0,500],[250,500],[250,720],[0,720]]};
 const placedLeft=S.alignShape(left,'left-of',slot);assert.equal(S.shapeBounds(placedLeft).xmax,-50);assert.equal(placedLeft.y,40);
 const placedRight=S.alignShape(right,'right-of',slot);assert.equal(S.shapeBounds(placedRight).xmin,50);assert.deepEqual(placedRight.points[0],[50,500]);
 const d=opticalDocument(state([placedLeft,S.alignShape(S.alignShape(placedRight,'rest-y'),'right-of',slot),slot]),setup).geometry.shapes;
 assert.equal(d[0].points[1][0],d[2].points[0][0]);assert.equal(d[1].points[0][0],d[2].points[1][0]);
 assert.equal(S.alignShape(left,'centre-x').x,-125.05);assert.equal(S.alignShape(right,'rest-y').points[0][1],0);
 assert.deepEqual(S.shapeBounds(S.alignShape(slot,'on-top',left)),{xmin:-50,xmax:50,ymin:220,ymax:440});
 assert.equal(S.shapeBounds(S.alignShape(slot,'below',left)).ymax,40);
 const rod={name:'Rod',type:'circle',material:'Silicon nitride',cx:900,cy:-300,r:100};assert.equal(S.alignShape(rod,'centre-on',slot).cx,0);
 assert.throws(()=>S.alignShape(rect('Wide',-1500,0,3000,100),'right-of',slot),/outside the window/);
 assert.throws(()=>S.alignShape(slot,'left-of'),/reference/);assert.throws(()=>S.alignShape(slot,'spin',left));
});
test('added materials map to physmat names, guide only above silica and keep runs to the current adapter',async()=>{
 const {createSession,parseSession}=await import('../../packages/simcase/src/simcase/studio/static/workspace-notebook.mjs');
 const expected={Silicon:'physmat:Si','Silicon nitride':'physmat:Si3N4',Silica:'physmat:SiO2',Air:'physmat:vacuum','Sapphire (ordinary)':'physmat:Al2O3','Lithium niobate (ordinary)':'physmat:LiNbO3','Indium phosphide':'physmat:InP','Gallium arsenide':'physmat:GaAs','Calcium fluoride':'physmat:CaF2','Magnesium fluoride (ordinary)':'physmat:MgF2'};
 assert.deepEqual({...S.SHAPE_MATERIALS},expected);
 for(const [name,id] of Object.entries(expected)){
  const shapes=[rect('Core',-250,0,500,220,name)],block=opticalBlock(state(shapes),setup);
  assert.equal(block==='',S.GUIDING_MATERIALS.includes(name),name);
  if(!block){const s=opticalDocument(state(shapes),setup).geometry.shapes[0];assert.equal(s.material,id);assert.equal(s.element_size,'30 nm');}
 }
 assert.deepEqual([...S.GUIDING_MATERIALS].sort(),['Gallium arsenide','Indium phosphide','Lithium niobate (ordinary)','Sapphire (ordinary)','Silicon','Silicon nitride']);
 const field={node_coordinates:[[0,0],[1e-6,0],[0,1e-6]],triangles:[[0,1,2]],real:[[[1,0,0]],[[0,1,0]]],imag:[[[0,0,0]],[[0,0,0]]]};
 const make=material=>{const input=snapshot({width:500,voltage:1,electric:false,heat:false,structure:false,optics:true,shapes:[rect('Core',-250,0,500,220,material)]},setup);return {input,run:{job:'abcdef12',completedAt:'2026-10-27T00:00:00Z',input,settings:{...opticalSettings(),adapter:'optical-shapes-v4'},effective_index:[2,1.8],field,origin:'local'}};};
 // an earlier adapter's run is refused (its sessions, versions 1-5, are refused by name)
 const old=make('Silicon nitride');assert.throws(()=>createSession(old.input,[old.run],'abcdef12',['abcdef12',null]),/Unsupported run settings/);
 const newer=make('Lithium niobate (ordinary)');newer.run.settings=opticalSettings();
 assert.equal(parseSession(JSON.stringify(createSession(newer.input,[newer.run],'abcdef12',['abcdef12',null]))).runs[0].settings.adapter,'optical-shapes-v7');
});

test('a rectangle Width edit keeps its horizontal centre and a Height edit its bottom edge; the window rule still refuses',()=>{
 const core=rect('Core',-250,0,500,220);
 const long={...core,x:-250.308641972525,w:500.61728394505};
 assert.deepEqual(S.editShapeProperty(long,'w',long.w),long);assert.deepEqual(S.fitShapeEdit(long,'w',long.w).shape,long);      // the same width moves nothing
 const wider=S.editShapeProperty(core,'w',600);assert.deepEqual(wider,{...core,x:-300,w:600});
 assert.deepEqual(S.editShapeProperty(wider,'w',700),{...core,x:-350,w:700});
 assert.deepEqual(S.editShapeProperty(core,'h',300),{...core,h:300});
 // an off-centre shape keeps its own centre, rounded once in nm
 assert.deepEqual(S.editShapeProperty(rect('R',100,50,400,200),'w',333),rect('R',133.5,50,333,200));
 assert.equal(S.validateShape(S.editShapeProperty(core,'w',3000)).x,-1500);
 // an odd width keeps the centre exactly: Left x becomes a half nanometre, not snapped
 const odd=S.editShapeProperty(core,'w',601);assert.equal(odd.x,-300.5);assert.equal(odd.x+odd.w/2,0);
 const back=S.editShapeProperty(odd,'w',500);assert.deepEqual(back,core);
 assert.throws(()=>S.validateShape(S.editShapeProperty(rect('R',1000,0,400,200),'w',1000)),/inside the window/);
 // other properties and shapes are set as given
 assert.deepEqual(S.editShapeProperty(core,'x',-100),{...core,x:-100});
 const circle={name:'C',type:'circle',material:'Silicon',cx:0,cy:0,r:100};assert.deepEqual(S.editShapeProperty(circle,'r',150),{...circle,r:150});
});
