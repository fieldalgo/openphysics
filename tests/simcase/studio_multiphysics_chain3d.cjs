// Copyright 2026 Yongha Kim (FieldAlgo); SPDX-License-Identifier: Apache-2.0
// The 3D chain on the multiphysics page (workspace-multiphysics-chain3d.mjs): what the page shows and edits for
// electric conduction, heat and thermal stress on one 3D component, how it reads the reply of such a run, and how a
// session file keeps and reads such a run (workspace-multiphysics-session.mjs). The model and the reply here are
// small ones made by hand in the layout the server sends; tests/simcase/test_studio_multiphysics_chain3d_page.py
// puts the server's own reply through the same functions.
const test=require('node:test');const assert=require('node:assert/strict');const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const chain=import(STATIC+'workspace-multiphysics-chain3d.mjs'),mp=import(STATIC+'workspace-multiphysics.mjs'),session=import(STATIC+'workspace-multiphysics-session.mjs');
const read=name=>fs.readFileSync(path.join(__dirname,STATIC,name),'utf8');
const b64=(values,Type=Float32Array)=>Buffer.from(new Type(values).buffer).toString('base64');
const out=(name,quantity,unit,location)=>({name,direction:'output',quantity,unit,location});
const inp=(name,quantity,unit,location)=>({name,direction:'input',quantity,unit,location,combine:'single'});
// the three types as /api/multiphysics/capabilities lists them
const CAPS={chain3d:{types:['electric.steady3d','thermal.steady3d','mechanics.thermoelastic3d'],template:'chain3d'},limits:{running_jobs:2,chain3d_tetrahedra:417792},providers:[{name:'openphysics-fem',version:'0',status:'available',error:null,types:[
 {type:'electric.steady3d',label:'electric.steady3d',field:'electric',addable:false,prefix:null,reason:'is added to a model on a 3D component',chain3d:{label:'Electric conduction',prefix:'dc',entry:{type:'electric.steady3d',prescribed_electric_potential:{left:'0.1 V',right:'0 V'}}},
  ports:[out('electric_potential','electric_potential','V','node'),out('current_density','current_density','A/m^2','element'),out('joule_power_density','joule_power_density','W/m^3','element')]},
 {type:'thermal.steady3d',label:'thermal.steady3d',field:'heat',addable:false,prefix:null,reason:'is added to a model on a 3D component',chain3d:{label:'Heat transfer',prefix:'heat',entry:{type:'thermal.steady3d',prescribed_temperature:{left:'300 K'}}},
  ports:[out('temperature','temperature','K','node'),inp('heat_source_density','joule_power_density','W/m^3','element')]},
 {type:'mechanics.thermoelastic3d',label:'mechanics.thermoelastic3d',field:'structure',addable:false,prefix:null,reason:'is added to a model on a 3D component',chain3d:{label:'Thermal stress',prefix:'structure',entry:{type:'mechanics.thermoelastic3d',stress_free_temperature:'300 K',supports:{left:'fixed'}}},
  ports:[out('displacement','displacement','m','node'),out('stress','stress','Pa','element'),inp('temperature','temperature','K','node')]},
 {type:'thermal.steady2d',label:'Heat transfer',field:'heat',addable:true,prefix:'heat',entry:{type:'thermal.steady2d',prescribed_temperature:{bottom:'300 K'}},ports:[out('temperature','temperature','K','node')]}]}]};
const bar=()=>({openphysics:'0.3/multiphysics.1',name:'Bar',geometry:{version:1,components:{bar:{dimension:'3d',length_unit:'mm',domain:{xmin:0,xmax:20,ymin:0,ymax:10,zmin:0,zmax:5},
  features:[{name:'stack',type:'layers',z0:0,layers:[{name:'base',thickness:2,material:'alloy'},{name:'cap',thickness:3,material:'physmat:Cu'}]}]}}},
 materials:{alloy:{electrical_conductivity:'1e5 S/m',thermal_conductivity:'10 W/(m K)',youngs_modulus:'200 GPa',poisson_ratio:0.3,linear_expansion_coefficient:'1.2e-5 1/K'}},
 physics:{dc:{type:'electric.steady3d',prescribed_electric_potential:{left:'0.1 V',right:'0 V'}},
  heat:{type:'thermal.steady3d',prescribed_temperature:{left:'300 K'},convection:{top:{heat_transfer_coefficient:'25 W/(m^2 K)',ambient_temperature:'293 K'}},radiation:{z1:{emissivity:0.8,ambient_temperature:'293 K'}}},
  structure:{type:'mechanics.thermoelastic3d',stress_free_temperature:'300 K',supports:{left:'fixed',bottom:'roller'}}},
 couplings:{joule_heat:{from:'dc.joule_power_density',to:'heat.heat_source_density',transfer:'same_mesh'},expansion:{from:'heat.temperature',to:'structure.temperature',transfer:'same_mesh'}},
 mesh:{element_size:'1.25 mm'}});
// One tetrahedron (0,0,0) (2,0,0) (0,2,0) (0,0,2) mm as the reply lays a chain result out: its four faces, each
// field's values on them as float32, the range on the surface and the extremes of the whole array in float64.
const POS=[0,0,0, 2e-3,0,0, 0,2e-3,0, 0,0,2e-3],TRI=[[0,2,1],[0,1,3],[0,3,2],[1,2,3]];
const field=(name,component,unit,location,values,{min,max}={})=>{const lo=Math.min(...values),hi=Math.max(...values);
 return {name,component,unit,location,values:b64(values),surface:{min:lo,max:hi},
  volume:{min:min||{value:lo,index:values.indexOf(lo),position:[0,0,0],on_surface:true},max:max||{value:hi,index:values.indexOf(hi),position:[2e-3,0,0],on_surface:true}}};};
const reply=()=>({result:'multiphysics-run-v1',name:'Bar',solve_order:[['dc'],['heat'],['structure']],loops:[],timing:{physics:{dc:0.1,heat:0.1,structure:0.2}},diagnostics:[],
 couplings:{joule_heat:{from:'dc.joule_power_density',to:'heat.heat_source_density',quantity:'joule_power_density',unit:'W/m^3',transfer:'same_mesh',location:'element',mesh_signature:'match',max_abs_difference:{value:0,unit:'W/m^3'},conservation_residual:0},
  expansion:{from:'heat.temperature',to:'structure.temperature',quantity:'temperature',unit:'K',transfer:'same_mesh',location:'node',mesh_signature:'match',max_abs_difference:{value:0,unit:'K'},conservation_residual:null}},
 handed_over:{joule_heat:{kind:'total',sent:{physics:'dc',summary_keys:['balance.joule_power'],values:[{value:2.5,unit:'W'}]},received:{physics:'heat',summary_keys:['generated_heat_rate'],values:[{value:2.4999999999999996,unit:'W'}]}},
  expansion:{kind:'range',sent:{physics:'heat',summary_keys:['minimum_temperature','maximum_temperature'],values:[{value:300,unit:'K'},{value:312.5157507058886,unit:'K'}]},received:{physics:'structure',summary_keys:['minimum_temperature','maximum_temperature'],values:[{value:300,unit:'K'},{value:312.5157507058886,unit:'K'}]}}},
 mesh:{dimension:3,unit:'m',counts:{nodes:4,tetrahedra:1,surface_nodes:4,surface_triangles:4},positions:b64(POS),triangles:TRI,regions:[0,0,0,0],region_names:['alloy'],boundaries:{names:['z0','bottom','left'],triangle:[0,1,2,-1]}},
 physics:{dc:{type:'electric.steady3d',summary:{balance:{inward_current:{left:{value:25,unit:'A'},right:{value:-25,unit:'A'}},joule_power:{value:2.5,unit:'W'}},diagnostics:[{code:'I-DEFAULT-BOUNDARY',severity:'info',path:'physics.dc.prescribed_electric_potential.top',message:'boundary top has no fixed potential: it is electrically insulating'}]},
   fields:[field('electric_potential',null,'V','node',[0.1,0,0.05,0.07]),field('current_density','x','A/m^2','element',[5e6,5e6,5e6,5e6]),field('current_density','magnitude','A/m^2','element',[5e6,5e6,5e6,5e6]),field('joule_power_density',null,'W/m^3','element',[2.5e8,2.5e8,2.5e8,2.5e8])]},
  heat:{type:'thermal.steady3d',summary:{minimum_temperature:{value:300,unit:'K'},maximum_temperature:{value:312.5157507058886,unit:'K'},generated_heat_rate:{value:2.4999999999999996,unit:'W'},reaction_heat_rate_by_boundary:{left:{value:-1.25,unit:'W'}},
    diagnostics:[{code:'W-EXAMPLE',severity:'warning',path:'physics.heat.convection.top',message:'a warning the engine gave <this> physics'}]},
   // the hottest node of the whole body is inside it: the surface stops at 310 K
   fields:[field('temperature',null,'K','node',[300,310,305,307],{max:{value:312.5157507058886,index:17,position:[1e-3,5e-4,2.5e-4],on_surface:false}})]},
  structure:{type:'mechanics.thermoelastic3d',summary:{minimum_temperature:{value:300,unit:'K'},maximum_temperature:{value:312.5157507058886,unit:'K'},maximum_displacement:{value:1.5e-6,unit:'m'},reaction_force_by_support:{left:{unit:'N',values:[997.5,0,0]}},maximum_von_mises_stress_by_region:{alloy:{value:4.6e7,unit:'Pa'}}},
   fields:[field('displacement','x','m','node',[0,1e-6,0,0]),field('displacement','y','m','node',[0,0,2e-6,0]),field('displacement','z','m','node',[0,0,0,-1e-6]),field('displacement','magnitude','m','node',[0,1e-6,2e-6,1e-6]),
    field('von_mises_stress',null,'Pa','element',[4.6e7,4.6e7,4.6e7,4.6e7]),field('stress','stress_xx','Pa','element',[-3e7,-3e7,-3e7,-3e7])]}}});
const run=(result=reply(),extra={})=>({job:'mp-0123456789ab',number:1,label:'',pinned:false,completedAt:'2026-01-02T03:04:05.000Z',serverVersion:'0.0.3',doc:bar(),events:[{event:'physics_finished',physics:'dc'}],order:result.solve_order,result,maps:'kept',origin:'local',...extra});
const state=runs=>({document:bar(),runs,baselines:{},selected:runs[0]?.job||null,view:{page:'Results',selection:'results:heat',index_map:'index',baseline_option:false}});

test('a 3D model is one component of dimension 3d; its boundaries are named by how it is made',async()=>{
 const c=await chain,doc=bar();
 assert.equal(c.isModel3d(doc),true);assert.equal(c.isModel3d({geometry:{version:1,components:{xs:{dimension:'2d'}}}}),false);assert.equal(c.isModel3d({geometry:{domain:{}}}),false);
 assert.deepEqual(c.boundaryNames(doc),['left','right','bottom','top','z0','z1']);
 const box=bar();box.geometry.components.bar.features=[{name:'b',type:'box',material:'alloy'}];box.physics={dc:{type:'electric.steady3d',prescribed_electric_potential:{x0:'1 V',tab:'0 V'}}};
 assert.equal(c.layersFeature(box),null);assert.deepEqual(c.boundaryNames(box),['x0','x1','y0','y1','z0','z1','tab']);      // a name the file uses stays
 assert.equal(c.boundaryWords('left'),'Left · x min');assert.equal(c.boundaryWords('tab'),'tab');
 assert.equal(c.boundaryWords('constructor'),'constructor');assert.equal(c.boundaryWords('toString'),'toString');assert.equal(c.boundaryWords('__proto__'),'__proto__');      // a name is a name
 assert.deepEqual(c.lengthUnit(doc),{unit:'mm',metres:1e-3});assert.equal(c.meshUnit(doc),'mm');
 const odd=bar();odd.geometry.components.bar.length_unit='furlong';assert.deepEqual(c.lengthUnit(odd),{unit:'m',metres:1});
 assert.deepEqual((await mp).materialUses(doc).map(u=>[u.ref,u.regions.join()]),[['alloy','base'],['physmat:Cu','cap']]);      // a stack names a material per layer
 const nameless=bar();delete nameless.geometry.components.bar.features[0].layers[1].name;      // the check names the missing key; the page still opens
 assert.deepEqual((await mp).materialUses(nameless).map(u=>u.label),['Alloy (base)','Cu (layer 2)']);
 // on a 3D component an element is a tetrahedron and a type has the label it has there, on Connections too
 const m=await mp,layout=m.connectionLayout(doc,m.kindCatalog(CAPS),[['dc'],['heat'],['structure']]);
 assert.deepEqual(layout.nodes.map(n=>n.typeLabel),['Electric conduction','Heat transfer','Thermal stress']);
 assert.deepEqual(layout.nodes[0].pins.map(p=>p.where),['per node','per tetrahedron','per tetrahedron']);
 assert.equal(m.locationWords('element'),'per triangle');assert.equal(m.locationWords('element',true),'per tetrahedron');
 assert.ok(m.renderMultiphysicsGraph(layout,'model').includes('per tetrahedron'));assert.equal(m.renderMultiphysicsGraph(layout,'model').includes('per triangle'),false);
});
test('the settings of the three entries are rows of the values each type reads',async()=>{
 const c=await chain,doc=bar();
 const dc=c.physicsRows(doc,'dc'),sides=rows=>rows.filter(r=>r.side).map(r=>`${r.side}:${r.kind}`);
 assert.deepEqual(sides(dc),['left:potential','right:potential','bottom:insulated','top:insulated','z0:insulated','z1:insulated']);
 assert.deepEqual(dc.find(r=>r.side==='left').fields,[{quantity:['physics','dc','prescribed_electric_potential','left'],label:'Potential',unit:'V'}]);
 const heat=c.physicsRows(doc,'heat');
 assert.deepEqual(sides(heat),['left:temperature','right:insulated','bottom:insulated','top:convection','z0:insulated','z1:written']);      // radiation is kept as written
 assert.deepEqual(heat.find(r=>r.side==='top').fields.map(f=>f.quantity.at(-1)),['heat_transfer_coefficient','ambient_temperature']);
 assert.equal(heat.find(r=>r.side==='z1').kinds.written,'As written in the file');
 assert.ok(heat.some(r=>r.note==='radiation: kept as written in the file; Studio does not edit or remove it here.'));
 assert.ok(heat.some(r=>r.note?.includes('it has no heat-flux condition')));      // what the type takes is said; no flux field is offered
 assert.equal(JSON.stringify(heat).includes('inward_heat_flux'),false);
 assert.equal(heat.find(r=>r.coupling)?.coupling,'joule_heat');assert.equal(heat.some(r=>r.quantity?.at(-1)==='heat_source_density'),false);
 const alone=bar();delete alone.couplings.joule_heat;assert.deepEqual(c.physicsRows(alone,'heat').find(r=>r.quantity?.at(-1)==='heat_source_density'),{quantity:['physics','heat','heat_source_density'],label:'Heat source density (every region)',unit:'W/m^3'});
 const st=c.physicsRows(doc,'structure');
 assert.deepEqual(st[0],{quantity:['physics','structure','stress_free_temperature'],label:'Stress-free temperature',unit:'K'});
 assert.deepEqual(sides(st),['left:fixed','right:free','bottom:roller','top:free','z0:free','z1:free']);assert.equal(st.find(r=>r.coupling).coupling,'expansion');
 delete alone.couplings.expansion;assert.ok(c.physicsRows(alone,'structure').some(r=>r.note?.startsWith('Not coupled:')));
 assert.deepEqual(c.materialRows(doc,'alloy').filter(r=>!r.note).map(r=>(r.quantity||r.number).at(-1)),['electrical_conductivity','thermal_conductivity','youngs_modulus','poisson_ratio','linear_expansion_coefficient']);
 // a list of values or a model is kept as written, not shown as one text
 const tensor=bar();tensor.materials.alloy.thermal_conductivity=['10 W/(m K)','5 W/(m K)','1 W/(m K)'];tensor.materials.alloy.electrical_conductivity={model:'linear_resistivity'};
 assert.deepEqual(c.materialRows(tensor,'alloy').slice(0,2),[{note:'Electrical conductivity: a model, kept as written in the file.',kept:'electrical_conductivity'},{note:'Thermal conductivity: a list of values, kept as written in the file.',kept:'thermal_conductivity'}]);
 const two=bar();delete two.physics.structure;assert.deepEqual(c.materialRows(two,'alloy').filter(r=>!r.note).map(r=>(r.quantity||r.number).at(-1)),['electrical_conductivity','thermal_conductivity']);
 const g=c.geometryRows(doc);
 assert.deepEqual(g.filter(r=>r.number).map(r=>r.number.slice(3).join('.')),['domain.xmin','domain.xmax','domain.ymin','domain.ymax','domain.zmin','domain.zmax','features.0.z0','features.0.layers.0.thickness','features.0.layers.1.thickness']);
 assert.deepEqual(g.find(r=>r.choice).options,{alloy:'alloy','physmat:Cu':'physmat:Cu'});
 const box=bar();box.geometry.components.bar.features=[{name:'b',type:'box'}];assert.equal(c.geometryRows(box),null);      // other features are kept as written
});
test('a boundary takes one condition; changing it writes that key and removes the other',async()=>{
 const c=await chain,doc=bar();
 let r=c.setSide(doc,'heat','left','heat','convection');
 assert.deepEqual(r.doc.physics.heat.convection.left,{heat_transfer_coefficient:'10 W/(m^2 K)',ambient_temperature:'300 K'});assert.equal(r.doc.physics.heat.prescribed_temperature,undefined);assert.equal(r.words,'heat Left · x min: convection.');
 // a key the page does not edit is never removed: the boundary's radiation stays beside the new condition, and is said to
 r=c.setSide(doc,'heat','z1','heat','temperature');assert.deepEqual(r.doc.physics.heat.radiation,bar().physics.heat.radiation);assert.equal(r.doc.physics.heat.prescribed_temperature.z1,'300 K');
 assert.equal(r.words,'heat Upper side · z max: fixed temperature; radiation of this boundary stays as written in the file.');
 r=c.setSide(doc,'heat','z1','heat','insulated');assert.deepEqual(r.doc,bar());assert.equal(c.heatSide(r.doc.physics.heat,'z1'),'written');
 r=c.setSide(doc,'heat','top','heat','insulated');assert.equal(r.doc.physics.heat.convection,undefined);assert.equal(r.words,'heat Top · y max: insulated.');
 r=c.setSide(doc,'dc','right','electric','insulated');assert.deepEqual(r.doc.physics.dc.prescribed_electric_potential,{left:'0.1 V'});
 r=c.setSide(doc,'dc','top','electric','potential');assert.equal(r.doc.physics.dc.prescribed_electric_potential.top,'0 V');
 r=c.setSide(doc,'structure','left','support','free');assert.deepEqual(r.doc.physics.structure.supports,{bottom:'roller'});
 r=c.setSide(doc,'structure','z0','support','roller');assert.equal(r.doc.physics.structure.supports.z0,'roller');
 assert.throws(()=>c.setSide(doc,'structure','z0','support','written'),/not a condition/);assert.throws(()=>c.setSide(doc,'heat','z0','heat','toString'),/not a condition/);
 assert.deepEqual(doc,bar());      // the document given is not changed
});
test('physics are added to a 3D model from the capabilities, and the couplings the page offers link them',async()=>{
 const c=await chain,m=await mp,catalog=m.kindCatalog(CAPS);
 assert.deepEqual(c.chainCatalog(catalog).map(t=>[t.type,c.chainLabel(t)]),[['electric.steady3d','Electric conduction'],['thermal.steady3d','Heat transfer'],['mechanics.thermoelastic3d','Thermal stress']]);
 assert.throws(()=>m.addPhysics(bar(),catalog.types.get('thermal.steady3d')),/is added to a model on a 3D component/);      // the 2D way does not add it
 assert.throws(()=>c.addChainPhysics(bar(),catalog.types.get('thermal.steady2d')),/is not added to a model on a 3D component/);
 let doc={openphysics:'0.3',name:'New',geometry:bar().geometry,materials:bar().materials,mesh:bar().mesh,physics:{}};
 let a=c.addChainPhysics(doc,catalog.types.get('electric.steady3d'));assert.equal(a.name,'dc1');assert.equal(a.becameMultiphysics,false);assert.equal(a.doc.openphysics,'0.3');doc=a.doc;
 a=c.addChainPhysics(doc,catalog.types.get('thermal.steady3d'));assert.equal(a.name,'heat1');assert.equal(a.becameMultiphysics,true);assert.equal(a.doc.openphysics,'0.3/multiphysics.1');doc=a.doc;
 a=c.addChainPhysics(doc,catalog.types.get('mechanics.thermoelastic3d'));doc=a.doc;assert.deepEqual(Object.keys(doc.physics),['dc1','heat1','structure1']);
 assert.deepEqual(m.suggestedCouplings(doc,catalog),[{from:'dc1.joule_power_density',to:'heat1.heat_source_density'},{from:'heat1.temperature',to:'structure1.temperature'}]);
 for(const s of m.suggestedCouplings(doc,catalog))doc=m.addCoupling(doc,catalog,s.from,s.to).doc;
 assert.deepEqual(doc.couplings,{dc1_to_heat1:{from:'dc1.joule_power_density',to:'heat1.heat_source_density',transfer:'same_mesh'},heat1_to_structure1:{from:'heat1.temperature',to:'structure1.temperature',transfer:'same_mesh'}});
 assert.deepEqual(m.suggestedCouplings(doc,catalog),[]);
 // on a box the entry's boundaries take the box's names
 const box=bar();box.geometry.components.bar.features=[{name:'b',type:'box',material:'alloy'}];box.physics={};
 assert.deepEqual(c.addChainPhysics(box,catalog.types.get('electric.steady3d')).doc.physics.dc1.prescribed_electric_potential,{x0:'0.1 V',x1:'0 V'});
});
test('the picture of the model is the domain box with its layers and boundary names',async()=>{
 const c=await chain,svg=c.geometrySvg3d(bar(),{picked:'alloy',shared:'dc, heat'});
 assert.match(svg,/^<svg data-geometry-view="multiphysics" data-geometry-3d /);assert.ok(svg.includes('20 × 10 × 5 mm (x × y × z) · shared by dc, heat'));
 assert.equal((svg.match(/data-mp-pick=/g)||[]).length,2);assert.ok(svg.includes('data-mp-pick="alloy"')&&svg.includes('aria-label="cap: physmat:Cu"'));
 for(const name of ['left','right','bottom','top','z0','z1'])assert.ok(svg.includes(`data-boundary="${name}"`),name);
 const named=bar();named.name='<b>&"';assert.ok(c.geometrySvg3d(named).includes('aria-label="Geometry 1: &lt;b&gt;&amp;&quot;, a 3D body"'));
 const flat=bar();flat.geometry.components.bar.domain.zmax=0;assert.equal(c.geometrySvg3d(flat),'<p>The domain of the geometry is not a box of positive size.</p>');
});
test('a field is named by what the engine stored; a magnitude says it is of the stored components',async()=>{
 const c=await chain,r=reply();
 assert.deepEqual(r.physics.dc.fields.map(c.fieldTitle),['Electric potential','Current density · x','Current density · magnitude of the stored components','Joule power density']);
 assert.equal(c.fieldTitle(r.physics.structure.fields[5]),'Stress · xx');assert.equal(c.fieldId(r.physics.structure.fields[5]),'stress.stress_xx');assert.equal(c.fieldId(r.physics.heat.fields[0]),'temperature');
 assert.equal(c.fieldOf(r.physics.structure,null).component,'magnitude');assert.equal(c.fieldOf(r.physics.structure,'displacement.y').component,'y');assert.equal(c.fieldOf(r.physics.dc,'no such field').name,'electric_potential');
 assert.equal(c.isChainResult(r),true);assert.equal(c.isChainResult({mesh:{node_coordinates:[]},physics:{heat1:{type:'thermal.steady2d'}}}),false);
});
test('the legend is the range on the surface; an extreme inside the body is said to be inside, with its place',async()=>{
 const c=await chain,T=reply().physics.heat.fields[0];
 const legend=c.legendWords(T);
 assert.equal(legend.low,'300 K');assert.equal(legend.high,'310 K');assert.equal(legend.same,false);
 assert.equal(legend.note,'Colours span the range on the surface. The whole body goes from 300 to 312.5158 K; the table says where.');
 const rows=c.extremeRows(T,{unit:'mm',metres:1e-3});
 assert.deepEqual(rows[0],{end:'min',label:'Smallest',value:'300 K',place:'node 0 · at (0, 0, 0) mm',inside:false,note:'on the surface'});
 assert.deepEqual(rows[1],{end:'max',label:'Largest',value:'312.5158 K',place:'node 17 · at (1, 0.5, 0.25) mm',inside:true,note:'inside the body: the picture of the surface does not show it'});
 const V=reply().physics.dc.fields[0];assert.equal(c.legendWords(V).same,true);assert.equal(c.legendWords(V).note,'Colours span the range on the surface, which holds both extremes of the whole body.');
 assert.equal(c.extremeRows(reply().physics.structure.fields[4])[0].place,'tetrahedron 0 · centre at (0, 0, 0) m');
 assert.equal(c.shown(46487455.6719867),'4.648746e+7');assert.equal(c.shown(0),'0');assert.equal(c.shown(-1.5224182058648997e-6),'-1.522418e-6');assert.equal(c.shown(312.5157507058886),'312.5158');
});
test('what a coupling handed over is shown with the summary and the key each number was read from',async()=>{
 const c=await chain,rows=c.handedOverRows(reply());
 assert.deepEqual(rows[0],{name:'joule_heat',from:'dc.joule_power_density',to:'heat.heat_source_density',quantity:'joule_power_density',unit:'W/m^3',location:'per tetrahedron',what:'Total handed over',
  sent:'2.5 W · dc: balance.joule_power',received:'2.4999999999999996 W · heat: generated_heat_rate',check:'Same mesh · largest difference 0 W/m³ · conservation residual 0',passed:true});
 assert.equal(rows[1].what,'Range handed over');assert.equal(rows[1].sent,'300 K to 312.5157507058886 K · heat: minimum_temperature, maximum_temperature');assert.equal(rows[1].check,'Same mesh · largest difference 0 K · not a conserved quantity');
 const bad=reply();bad.couplings.joule_heat.max_abs_difference.value=3;assert.equal(c.handedOverRows(bad)[0].passed,false);assert.match(c.handedOverRows(bad)[0].check,/^Largest difference 3 W\/m³/);
 const none=reply();delete none.handed_over;assert.equal(c.handedOverRows(none)[0].sent,'—');
 const html=c.couplingsResultHtml(reply(),{title:n=>n==='joule_heat'?'dc Joule heat → heat <source>':n});
 assert.ok(html.includes('<td data-received>2.4999999999999996 W · heat: generated_heat_rate</td>'));assert.ok(html.includes('dc Joule heat → heat &lt;source&gt;'));assert.ok(html.includes('dc → heat → structure'));
});
test('the page of a physics holds the field chosen, its extremes, the summary and what the engine warned of',async()=>{
 const c=await chain,r=reply(),html=c.physicsResultHtml(r,'heat',{length:{unit:'mm',metres:1e-3},typeLabel:'Heat transfer'});
 assert.ok(html.startsWith('<h2>heat · Heat transfer</h2>'));
 assert.ok(html.includes('<span data-mp-chain-low>300 K</span>')&&html.includes('<span data-mp-chain-high>310 K</span>'));
 assert.ok(html.includes('data-mp-chain-stage'));assert.ok(html.includes('<tr data-end="max" data-inside><td>Largest</td><td data-value>312.5158 K</td><td data-place>node 17 · at (1, 0.5, 0.25) mm</td><td data-shown><strong>inside the body: the picture of the surface does not show it</strong></td></tr>'));
 assert.ok(html.includes('<div class="pair" data-summary-key="generated_heat_rate"><span>Generated heat</span><strong>2.5 W</strong></div>'));
 assert.ok(html.includes('data-mp-chain-warning="physics.heat.convection.top">a warning the engine gave &lt;this&gt; physics'));
 assert.ok(html.includes('4 nodes · 1 tetrahedra · 4 surface triangles drawn'));
 const dc=c.physicsResultHtml(r,'dc',{field:'current_density.magnitude'});
 assert.ok(dc.includes('<option value="current_density.magnitude" selected>Current density · magnitude of the stored components [A/m²]</option>'));assert.ok(dc.includes('Each surface triangle has the value of the tetrahedron behind it.'));
 assert.ok(dc.includes('What the engine assumed (1)'));assert.equal(dc.includes('data-mp-chain-deformed'),false);
 assert.ok(c.physicsResultHtml(r,'structure').includes('data-mp-chain-deformed'));
 const bare=c.physicsResultHtml(r,'heat',{kept:false,noMaps:'Run 1 keeps no maps.'});assert.equal(bare.includes('data-mp-chain-stage'),false);assert.ok(bare.includes('<p class="mp-no-maps" data-mp-no-maps>Run 1 keeps no maps.</p>')&&bare.includes('312.5158 K'));
 assert.deepEqual(c.summaryRows('thermal.steady3d',{...r.physics.heat.summary,outward_reaction_heat_rate:{value:2.5,unit:'W'},heat_rate_imbalance:{value:-4.4e-16,unit:'W'},relative_conservation_residual:{value:8.9e-17,unit:'1'}}),
  [['Smallest temperature','300 K','minimum_temperature'],['Largest temperature','312.5158 K','maximum_temperature'],['Generated heat','2.5 W','generated_heat_rate'],['Heat rate at Left · x min','-1.25 W','reaction_heat_rate_by_boundary.left'],
   ['Heat rate out through the fixed temperatures','2.5 W','outward_reaction_heat_rate'],['Heat rate imbalance','-4.4e-16 W','heat_rate_imbalance'],['Relative conservation residual','8.9e-17','relative_conservation_residual']]);
 assert.deepEqual(c.summaryRows('electric.steady3d',r.physics.dc.summary),[['Current into Left · x min','25 A','balance.inward_current.left'],['Current into Right · x max','-25 A','balance.inward_current.right'],['Joule power','2.5 W','balance.joule_power']]);
 assert.deepEqual(c.summaryRows('mechanics.thermoelastic3d',r.physics.structure.summary),[['Smallest temperature','300 K','minimum_temperature'],['Largest temperature','312.5158 K','maximum_temperature'],['Largest displacement','1.5e-6 m','maximum_displacement'],['Largest von Mises stress in alloy','4.6e+7 Pa','maximum_von_mises_stress_by_region.alloy'],['Reaction force at Left · x min','(997.5, 0, 0) N','reaction_force_by_support.left']]);
});
test('a stopped run is named as one: what was solved, what was not, and that it is not kept',async()=>{
 const c=await chain,r=reply();assert.equal(c.stoppedNote(r),null);
 r.stopped={solved:['dc','heat'],not_solved:['structure']};
 assert.equal(c.stoppedNote(r),'Stopped after heat: dc, heat are solved, structure is not. This is not a complete run: it is not kept in the run list or in a file.');
 r.stopped={solved:['dc'],not_solved:['heat','structure']};assert.match(c.stoppedNote(r),/^Stopped after dc: dc is solved, heat, structure are not\./);
 assert.equal(c.stoppedRunLine(true),'Stopped run · the current model.');assert.equal(c.stoppedRunLine(false),'Stopped run · the model changed since this run; this result is unchanged.');
 const view=read('workspace-multiphysics-view.mjs');
 assert.ok(view.includes("${esc(stoppedRunLine(canonicalJson(partial.doc)===canonicalJson(written())))}"));      // the page compares the model that ran with the model now
 assert.ok(view.includes("if(!coupledJob&&partial&&src===runFailure&&runFreshness({doc:partial.doc},written())==='stale')rows=staleRows(rows,partial.doc,written());"));
 // what a stop kept is held beside the runs: no line puts it in the run list, and the session state does not name it
 assert.ok(view.includes("job=null;partial={result:kept,doc:stopped.doc,job:stopped.id};"));
 assert.equal(/runs(\.push\(|=appendMultiphysicsRun\()[^;]*(partial|kept\b)/.test(view),false);
 assert.ok(view.includes("const sessionState=()=>({document:written(),runs,baselines:savedBaselines(),selected:lastRun?.job||null,view:viewState()});"));
 // a run the server refused leaves it; a run that started takes its place
 assert.ok(view.includes("if(!alone&&!recompute)partial=null;      // a run that started takes the place of what a stopped chain left; a refused one does not\n   refreshRun();renderAround();notice(alone?"));
 assert.equal((view.match(/partial=null/g)||[]).length,6);      // declared; on open, on a session opened, when the model leaves, when a run started, when a run completed
 const V=await import(STATIC+'workspace-multiphysics-view.mjs');
 assert.equal(V.stopReplyText({stopping:true,keeps:true},null),'Stopping after the physics being solved finishes. The physics solved by then are kept and shown, as a run that is not complete.');
 assert.equal(V.stopReplyText({stopping:true},null),'Stopping after the physics being solved finishes; no result will be kept.');      // the 2D model's stop keeps nothing, as before
 assert.equal(V.stopReplyText({stopping:false,keeps:true},null),'The run had already finished; its result is kept.');
});
test('the drawing takes the reply\'s values as they are: one per surface node, or one per triangle on its three corners',async()=>{
 const c=await chain,r=reply(),s=c.surfaceOf(r.mesh);
 assert.equal(s.nodes,4);assert.equal(s.triangles,4);assert.deepEqual(s.origin_m.map(v=>+v.toFixed(9)),[1e-3,1e-3,1e-3]);assert.deepEqual(s.half_extent_m.map(v=>+v.toFixed(9)),[1e-3,1e-3,1e-3]);
 assert.deepEqual(s.faces.map(f=>[f.names[0],f.axis,f.plus.join()]),[['z0','z','alloy'],['bottom','y','alloy'],['left','x','alloy'],['surface','x','alloy']]);      // a triangle on no named boundary is drawn too
 assert.deepEqual([...s.owner],[0,1,2,3]);
 assert.deepEqual([...s.positions],[...new Float32Array(POS.map((v,i)=>Math.fround(v)-s.origin_m[i%3]))]);      // about the middle of its box, where the view looks
 assert.deepEqual([...s.indices],TRI.flat());
 const T=r.physics.heat.fields[0],a=c.viewAnswer(s,T,{unit:'mm',metres:1e-3});
 assert.deepEqual([...c.decode(a.temperature)],[...new Float32Array([300,310,305,307])]);assert.deepEqual(a.counts,{vertices:4,triangles:4});
 assert.deepEqual([a.temperature_min,a.temperature_max],[{value:300,unit:'K'},{value:310,unit:'K'}]);assert.equal(a.rest_positions,undefined);assert.equal(a.metres_per_unit,1e-3);
 assert.deepEqual([...c.decode(a.indices,Uint32Array)],TRI.flat());
 const q=r.physics.dc.fields[3];q.values=b64([1,2,3,4]);const e=c.viewAnswer(s,q);
 assert.deepEqual([...c.decode(e.temperature)],[1,1,1,2,2,2,3,3,3,4,4,4]);assert.deepEqual(e.counts,{vertices:12,triangles:4});assert.deepEqual([...c.decode(e.indices,Uint32Array)],[0,1,2,3,4,5,6,7,8,9,10,11]);
 const corners=c.decode(e.positions);assert.deepEqual([...corners.subarray(0,9)],[...[0,2,1].flatMap(i=>[...s.positions.subarray(3*i,3*i+3)])]);
 const short=r.physics.heat.fields[0];short.values=b64([300,310]);assert.throws(()=>c.viewAnswer(s,short),/Temperature has 2 values for 4 surface nodes/);
});
test('the deformed shape moves each surface node by its stored displacement times one scale',async()=>{
 const c=await chain,r=reply(),s=c.surfaceOf(r.mesh),d=c.deformedShift(s,r.physics.structure.fields);
 const diagonal=2*Math.hypot(...s.half_extent_m);assert.equal(d.scale,0.02*diagonal/2e-6);
 const u=[[0,0,0],[1e-6,0,0],[0,2e-6,0],[0,0,-1e-6]];
 assert.deepEqual([...d.shift],[...new Float32Array(u.flat().map(v=>d.scale*Math.fround(v)))]);
 const a=c.viewAnswer(s,r.physics.structure.fields[3],{shift:d.shift});assert.deepEqual([...c.decode(a.rest_positions)],[...s.positions]);
 assert.deepEqual([...c.decode(a.positions)],[...s.positions.map((v,i)=>v+d.shift[i])]);assert.deepEqual([...c.decode(a.temperature)],[...new Float32Array([0,1e-6,2e-6,1e-6])]);      // the colours are the field's, not the shape's
 assert.equal(c.deformedShift(s,r.physics.heat.fields),null);assert.match(c.scaleWords(d.scale),/^\(drawn × \d/);
});
test('a session file keeps a chain run with its maps and reads it back; a run without maps keeps its ranges',async()=>{
 const S=await session,r=run(),text=S.writeMultiphysicsSession(state([r])).text,file=JSON.parse(text);
 assert.equal(file.version,8);assert.equal(file.runs[0].maps,'kept');assert.equal(file.runs[0].result.mesh.dimension,3);
 // the released 0.0.2 refuses a kept run whose mesh has no node_coordinates of N x 2 numbers: a chain's mesh has none
 assert.equal('node_coordinates' in file.runs[0].result.mesh,false);assert.equal(typeof file.runs[0].result.mesh.positions,'string');
 const back=S.readMultiphysicsSession(JSON.parse(text));
 assert.deepEqual(JSON.parse(JSON.stringify(back.runs[0].result)),JSON.parse(JSON.stringify(reply())));assert.equal(back.runs[0].origin,'imported');assert.equal(back.view.selection,'results:heat');
 assert.deepEqual(S.meshCounts(reply()),{nodes:4,triangles:4,tetrahedra:1});
 const only=S.valuesOnly(reply());assert.equal('mesh' in only,false);assert.equal(only.physics.heat.fields[0].values,undefined);assert.deepEqual(only.physics.heat.fields[0].volume.max,reply().physics.heat.fields[0].volume.max);
 const gone=S.letGoMaps(run());assert.equal(gone.maps,'not kept');assert.deepEqual(gone.counts,{nodes:4,triangles:4,tetrahedra:1});
 const read=S.readMultiphysicsSession(JSON.parse(S.writeMultiphysicsSession(state([gone])).text));
 assert.deepEqual(read.runs[0].counts,{nodes:4,triangles:4,tetrahedra:1});assert.equal(read.runs[0].maps,'not kept');assert.equal(read.runs[0].result.physics.heat.fields[0].surface.max,310);
 assert.ok((await chain).physicsResultHtml(read.runs[0].result,'heat',{kept:false}).includes('312.5158 K'));
});
test('a chain run of a file that was changed, or whose maps do not agree with its ranges, is refused in words',async()=>{
 const S=await session,write=r=>JSON.parse(S.writeMultiphysicsSession(state([r])).text);
 const refused=(change,words)=>{const file=write(run());change(file.runs[0]);file.runs[0].digest=S.recordDigest(file.runs[0]);assert.throws(()=>S.readMultiphysicsSession(file),words);};
 const file=write(run());file.runs[0].result.physics.heat.fields[0].surface.max=311;assert.throws(()=>S.readMultiphysicsSession(file),/^Error: Run 1's heat temperature range does not equal the smallest and largest of its stored values\.$/);
 const plain=write(run());plain.runs[0].result.physics.heat.summary.reaction_heat_rate_by_boundary.left.value=999;assert.throws(()=>S.readMultiphysicsSession(plain),/Run 1 changed after it was saved \(its check value does not match\)\./);
 // a total shown as read from a summary is the number that summary holds, in the same file
 const total=write(run());total.runs[0].result.physics.heat.summary.maximum_temperature.value=999;assert.throws(()=>S.readMultiphysicsSession(total),/Run 1's value sent over coupling expansion is not the one in heat's summary under maximum_temperature\./);
 refused(r=>{r.result.handed_over.joule_heat.sent.values[0].value=999;},/Run 1's value sent over coupling joule_heat is not the one in dc's summary under balance\.joule_power\./);
 refused(r=>{r.result.handed_over.joule_heat.sent={};},/Run 1's record of what coupling joule_heat handed over is not well formed\./);
 refused(r=>{r.result.handed_over.joule_heat.received.summary_keys=7;},/record of what coupling joule_heat handed over is not well formed/);
 refused(r=>{r.result.handed_over.other={kind:'total'};},/record of what coupling other handed over is not well formed/);
 refused(r=>{delete r.result.handed_over;},/Run 1's record of what its couplings handed over is not well formed\./);
 refused(r=>{r.result.physics.dc.summary.diagnostics=[null];},/Run 1's dc summary is not well formed\./);
 refused(r=>{delete r.result.physics.heat.summary;},/Run 1's heat summary is not well formed\./);
 // a chain's result holds the maps its types save, at the place they lie, on the surface of its mesh
 refused(r=>{r.result.physics.heat.fields[0].name='electric_potential';},/heat has a map its type does not save/);
 refused(r=>{r.result.physics.heat.fields[0].location='element';},/heat has a map its type does not save/);
 refused(r=>{r.result.physics.heat.fields=[{}];},/heat has a map its type does not save/);
 refused(r=>{r.result.mesh={node_coordinates:[[0,0],[1,0],[0,1]],triangles:[[0,1,2]],regions:[0],region_names:['a'],field_units:{node_coordinates:'m'}};},/a 3D chain keeps the surface of its mesh/);
 // a value between the two ends moved: the range still agrees, and the check value of the record is what catches it
 const inner=write(run());inner.runs[0].result.physics.heat.fields[0].values=b64([300,310,305,309]);assert.throws(()=>S.readMultiphysicsSession(inner),/Run 1 changed after it was saved/);
 refused(r=>{r.result.physics.heat.fields[0].values=b64([300,310,305,311]);},/range does not equal the smallest and largest of its stored values/);
 refused(r=>{r.result.physics.heat.fields[0].values=b64([300,310,305]);},/temperature has 3 values for 4 surface nodes/);
 refused(r=>{r.result.physics.dc.fields[1].values=b64([5e6,5e6]);},/current density x has 2 values for 4 surface triangles/);
 refused(r=>{r.result.physics.heat.fields[0].values='not base64!';},/temperature has no values for 4 surface nodes/);
 refused(r=>{r.result.physics.heat.fields[0].volume.max.value=305;},/range on the surface does not agree with its extremes/);
 refused(r=>{r.result.physics.heat.fields[0].volume.max.on_surface=true;},/range on the surface does not agree with its extremes/);
 refused(r=>{r.result.mesh.triangles[0]=[0,2,9];},/triangle 0 names node 9, outside 0–3/);
 refused(r=>{r.result.mesh.positions=b64(POS.slice(3));},/the surface must hold 3 finite numbers for each of its 4 nodes/);
 refused(r=>{r.result.mesh.unit='mm';},/the surface must be in m/);
 refused(r=>{r.result.mesh.boundaries.triangle=[0,1,2,7];},/the boundary of each surface triangle must be one of its names/);
 refused(r=>{r.result.physics.structure.fields=[];},/structure has no maps/);
 refused(r=>{delete r.result.physics.heat;},/result does not hold the physics of its model/);
 refused(r=>{r.result.couplings.joule_heat.max_abs_difference.value=1;},/did not pass its same-mesh check/);
 refused(r=>{r.result.mesh.regions=[0,0,0,5];},/regions must hold 4 integers in 0–0/);
 refused(r=>{r.result.mesh.counts.tetrahedra=1.5;},/the counts of the mesh must be whole numbers/);
 refused(r=>{r.result.mesh.counts.surface_nodes=9;},/the counts of the mesh must be whole numbers|the surface must hold 3 finite numbers for each of its 9 nodes/);
 refused(r=>{r.result.physics.heat.fields[0].values=b64([300,310,NaN,307]);},/holds a value that is not a finite number/);
 refused(r=>{r.result.physics.heat.fields[0].volume.min.position=[0,0];},/heat temperature extremes are not well formed/);
 refused(r=>{r.result.physics.heat.fields[0].volume.max.on_surface='no';},/heat temperature extremes are not well formed/);
 refused(r=>{r.result.physics.heat.fields[0].surface={min:310,max:300};},/heat temperature range on the surface is not well formed/);
 refused(r=>{delete r.result.physics.heat.fields[0].unit;},/a map of heat does not say what it is/);
 refused(r=>{r.result.physics.heat.fields[0].component=3;},/a map of heat does not say what it is/);
 // a run said to keep no maps holds none, and its counts are whole numbers
 const odd=write(S.letGoMaps(run()));odd.runs[0].counts.tetrahedra=0.5;odd.runs[0].digest=S.recordDigest(odd.runs[0]);
 assert.throws(()=>S.readMultiphysicsSession(odd),/Run 1 keeps no maps and no node and triangle counts\./);
 const gone=write(S.letGoMaps(run()));gone.runs[0].result.physics.heat.fields[0].values=b64([300,310,305,307]);gone.runs[0].digest=S.recordDigest(gone.runs[0]);
 assert.throws(()=>S.readMultiphysicsSession(gone),/says its maps are not kept but holds the values of one/);
});
test('a run of a 2D model does not hold a chain\'s maps',async()=>{
 const S=await session,doc={openphysics:'0.3',name:'Plate',physics:{heat1:{type:'thermal.steady2d',prescribed_temperature:{bottom:'300 K'}}}};
 const result=()=>({result:'thermal.steady2d-result-v3',solve_order:[['heat1']],couplings:{},loops:[],physics:{heat1:{type:'thermal.steady2d',temperature:{unit:'K',location:'node',values:[300,301,302]},range:{min:300,max:302,unit:'K'}}},
  mesh:{node_coordinates:[[0,0],[1,0],[0,1]],triangles:[[0,1,2]],regions:[0],region_names:['a'],field_units:{node_coordinates:'m'}}});
 const file=change=>{const r={job:'mp-0123456789ab',number:1,label:'',pinned:false,completedAt:'2026-01-02T03:04:05.000Z',serverVersion:null,doc,events:[],order:[['heat1']],result:result(),maps:'kept',origin:'local'};
  const text=S.writeMultiphysicsSession({document:doc,runs:[r],baselines:{},selected:r.job,view:{page:'Results',selection:'results:heat1',index_map:'index',baseline_option:false}}).text,f=JSON.parse(text);
  change(f.runs[0]);f.runs[0].digest=S.recordDigest(f.runs[0]);return f;};
 assert.equal(S.readMultiphysicsSession(file(()=>{})).runs[0].result.physics.heat1.range.max,302);      // as it is, the file reads
 assert.throws(()=>S.readMultiphysicsSession(file(r=>{r.result.physics.heat1.fields=[];})),/Run 1 holds the maps of a 3D chain, which its model is not\./);
 assert.throws(()=>S.readMultiphysicsSession(file(r=>{r.result.mesh.dimension=3;})),/Run 1 holds the maps of a 3D chain, which its model is not\./);
 assert.equal((await chain).isChainResult(result()),false);
});
test('Recompute brings a chain run\'s maps back only when the recomputed numbers are the stored ones',async()=>{
 const S=await session,gone=S.letGoMaps(run());
 assert.equal(S.recomputeMapsMismatch(gone,reply()),null);
 // the numbers its pages show are compared: a summary number, a total handed over; not an imbalance, which is rounding noise
 const power=reply();power.physics.dc.summary.balance.joule_power.value=2.6;assert.equal(S.recomputeMapsMismatch(gone,power),'dc joule power came out 2.60000000, stored 2.50000000');
 const handed=reply();handed.handed_over.joule_heat.received.values[0].value=2.4;assert.match(S.recomputeMapsMismatch(gone,handed),/^coupling dc Joule heat → heat heat source density total received came out 2\.4\d*, stored 2\.5\d*$/);
 const noise=run();noise.result.physics.dc.summary.balance.current_imbalance={value:3.5e-15,unit:'A'};const quiet=reply();quiet.physics.dc.summary.balance.current_imbalance={value:-1.7e-15,unit:'A'};
 assert.equal(S.recomputeMapsMismatch(S.letGoMaps(noise),quiet),null);
 const other=reply();other.physics.heat.fields[0].volume.max.value=313;assert.equal(S.recomputeMapsMismatch(gone,other),'heat temperature largest value came out 313.000000, stored 312.515751');
 const fewer=reply();fewer.mesh.counts.nodes=5;assert.match(S.recomputeMapsMismatch(gone,fewer),/^the mesh came out 5 nodes and 4 triangles, stored 4 nodes and 4 triangles$/);
 const bare=reply();delete bare.physics.dc.fields[0].values;assert.equal(S.recomputeMapsMismatch(gone,bare),'dc maps are not in the recomputed result');
 assert.equal(S.attachMaps(gone,reply()),true);assert.equal(gone.maps,'kept');assert.equal(gone.counts,undefined);assert.deepEqual(JSON.parse(JSON.stringify(gone.result)),JSON.parse(JSON.stringify(reply())));
});
test('the page keeps its 2D words and loads the 3D drawing only when a chain result is shown',()=>{
 const view=read('workspace-multiphysics-view.mjs'),pure=read('workspace-multiphysics-chain3d.mjs'),drawing=read('workspace-multiphysics-view3d.mjs');
 assert.ok(view.includes("chainDrawing??=await import('./workspace-multiphysics-view3d.mjs')"));assert.equal(/^import[^\n]*view3d/m.test(view),false);
 assert.equal(/^import[^\n]*(three|model3d|view3d)/m.test(pure),false);      // the pure module needs no browser
 assert.ok(drawing.includes("from './workspace-model3d-results.mjs'"));
 assert.ok(view.includes("else html+='<p>Studio has no settings for this physics; its entry is kept as written in the file.</p>';"));      // a type the page has no settings for is still said so
 assert.ok(view.includes("starting=true;if(!alone){stopAsked=false;dropSwap=null;}refreshRun();"));
});

// ---- the finishing fixes: warnings on the first screen, the domain box, a refused run --------------------------
const warn=(code,path,message)=>({code,severity:'warning',path,message});
test('the warnings of a run are counted by physics, in solve order, from the reply\'s diagnostics',async()=>{
 const c=await chain,r=reply();
 assert.deepEqual(c.runWarnings(r),[{physics:'heat',count:1}]);assert.equal(c.runWarningWords(r),'1 warning (by physics: heat · 1)');
 r.physics.structure.summary.diagnostics=[warn('W-SMALL-STRAIN','physics.structure','the body turns'),warn('W-MAGNITUDE','materials.alloy.youngs_modulus','small'),{code:'I-NOTE',severity:'info',path:'physics.structure',message:'a note'}];
 assert.deepEqual(c.runWarnings(r),[{physics:'heat',count:1},{physics:'structure',count:2}]);
 assert.equal(c.runWarningWords(r,n=>n.toUpperCase()),'3 warnings (by physics: HEAT · 1, STRUCTURE · 2)');
 const html=c.runWarningsHtml(r,{title:'Run <2>'});
 assert.ok(html.startsWith('<p class="validation-warning" data-mp-run-warnings>Run &lt;2&gt; has <span data-mp-run-warning-count>3 warnings</span> · by physics: '));
 assert.ok(html.includes('<button type="button" data-mp-warning-go="heat">heat · 1</button> <button type="button" data-mp-warning-go="structure">structure · 2</button>'));
 // the count on a button is of the warnings the page of that physics lists, under the heading the button leads to
 const page=c.physicsResultHtml(r,'structure');assert.equal((page.match(/data-mp-chain-warning=/g)||[]).length,2);assert.ok(page.includes('<h3 data-mp-chain-warnings tabindex="-1">Warnings of this run</h3>'));
 // the order is the order solved, whatever the order of the reply's keys; a physics the solve order does not name
 // comes after those it names, and one that was not solved is not counted
 const mixed={solve_order:[['dc'],['heat'],['structure']],physics:{structure:r.physics.structure,extra:{summary:{diagnostics:[warn('W-X','physics.extra','x')]}},heat:r.physics.heat,dc:r.physics.dc}};
 assert.deepEqual(c.runWarnings(mixed),[{physics:'heat',count:1},{physics:'structure',count:2},{physics:'extra',count:1}]);
 assert.deepEqual(c.runWarnings({physics:{heat:r.physics.heat}}),[{physics:'heat',count:1}]);
 assert.deepEqual(c.runWarnings({solve_order:[['dc'],['heat'],['structure']],physics:{heat:r.physics.heat}}),[{physics:'heat',count:1}]);
 // a physics name that ends in a number is not read with its count ("Heat 1 · 2", not "Heat 1 2")
 assert.equal(c.runWarningWords({physics:{heat1:{summary:{diagnostics:[warn('W-A','a','a'),warn('W-B','b','b')]}}}},()=>'Heat 1'),'2 warnings (by physics: Heat 1 · 2)');
 // a run with no warning adds nothing, and so does a reply without diagnostics
 const quiet=reply();quiet.physics.heat.summary.diagnostics=[];assert.deepEqual(c.runWarnings(quiet),[]);assert.equal(c.runWarningWords(quiet),'');assert.equal(c.runWarningsHtml(quiet),'');assert.deepEqual(c.runWarningList(quiet),[]);
 assert.equal(c.physicsResultHtml(quiet,'heat').includes('data-mp-chain-warnings'),false);
 assert.deepEqual(c.runWarnings(null),[]);assert.deepEqual(c.runWarnings({physics:{a:{summary:{diagnostics:'no'}}}}),[]);
 assert.equal(c.warningCount(1),'1 warning');assert.equal(c.warningCount(4),'4 warnings');
});
test('a warning that several physics carry is one warning of the run, named with the physics that carry it',async()=>{
 const c=await chain,r=reply(),range=warn('W-MAGNITUDE','materials.alloy.thermal_conductivity','outside the usual range');
 // the engine writes a warning of the document into the summary of every physics that reads the value
 r.physics.heat.summary.diagnostics=[range,warn('W-SOURCE-RESOLUTION','physics.heat.heat_source_density','too coarse')];r.physics.structure.summary.diagnostics=[{...range},warn('W-MAGNITUDE','materials.alloy.youngs_modulus','outside the usual range')];
 assert.deepEqual(c.runWarnings(r),[{physics:'heat',count:2},{physics:'structure',count:2}]);
 assert.deepEqual(c.runWarningList(r),[{code:'W-MAGNITUDE',path:'materials.alloy.thermal_conductivity',text:'outside the usual range',physics:['heat','structure']},
  {code:'W-SOURCE-RESOLUTION',path:'physics.heat.heat_source_density',text:'too coarse',physics:['heat']},{code:'W-MAGNITUDE',path:'materials.alloy.youngs_modulus',text:'outside the usual range',physics:['structure']}]);
 // three warnings, not the four of the two pages added up; each button keeps the count of its own page
 assert.equal(c.runWarningWords(r),'3 warnings (by physics: heat · 2, structure · 2)');
 const html=c.runWarningsHtml(r,{title:'Run 1'});assert.ok(html.includes('Run 1 has <span data-mp-run-warning-count>3 warnings</span> · by physics: '));assert.ok(html.includes('>heat · 2</button>')&&html.includes('>structure · 2</button>'));
 // Messages: each warning once, with the physics that carry it; Show opens the first of them
 const entries=c.runWarningMessagesHtml(r,{title:'Run <1>',label:n=>n==='heat'?'Heat 1':n});
 assert.equal((entries.match(/class="mp-message warning"/g)||[]).length,3);
 assert.ok(entries.startsWith('<div class="mp-message warning" data-mp-run-warning="heat structure"><p>Heat 1, structure, Run &lt;1&gt;: outside the usual range</p><div class="mp-message-actions"><button type="button" data-mp-warning-go="heat">Show</button></div></div>'));
 assert.ok(entries.includes('data-mp-run-warning="structure"><p>structure, Run &lt;1&gt;: outside the usual range</p>')&&entries.includes('<button type="button" data-mp-warning-go="structure">Show</button>'));
 // what the caller leaves out is left out (the check lists the conductivity's; an entry before listed the rest)
 const listed=c.runWarningMessagesHtml(r,{skip:w=>w.path==='materials.alloy.thermal_conductivity'});
 assert.equal((listed.match(/class="mp-message warning"/g)||[]).length,2);assert.equal(listed.includes('data-mp-run-warning="heat structure"'),false);
 assert.equal(c.runWarningMessagesHtml(r,{skip:()=>true}),'');
 // a stopped run's entries keep their buttons on the stopped page
 const stopped=c.runWarningMessagesHtml({physics:{heat:r.physics.heat}},{title:'the stopped run',stopped:true});
 assert.equal((stopped.match(/<button type="button" data-stopped data-mp-warning-go="heat">Show<\/button>/g)||[]).length,2);assert.ok(stopped.includes('<p>heat, the stopped run: too coarse</p>'));
 assert.equal(c.runWarningMessagesHtml(reply()).includes('data-stopped'),false);
 // the same code at the same place with other words is another warning
 r.physics.structure.summary.diagnostics[0]={...range,message:'other words'};assert.equal(c.runWarningList(r).length,4);
});
test('a geometry that is not a stack of layers is drawn as its domain box, said to be one, with no boundary names',async()=>{
 const c=await chain,cyl=bar();
 cyl.geometry.components.bar.features=[{name:'cyl',type:'cylinder',cx:10,cy:5,r:2.5,zmin:0,zmax:5,axis:'z',material:'alloy'}];cyl.geometry.components.bar.background={material:null};
 cyl.physics.dc.prescribed_electric_potential={z0:'0.1 V',z1:'0 V'};cyl.physics.heat={type:'thermal.steady3d',prescribed_temperature:{z0:'300 K'}};cyl.physics.structure.supports={z0:'fixed'};
 assert.equal(c.drawsDomainBox(cyl),true);assert.equal(c.drawsDomainBox(bar()),false);
 const svg=c.geometrySvg3d(cyl,{picked:'alloy',shared:'dc'});
 assert.match(svg,/^<svg data-geometry-view="multiphysics" data-geometry-3d data-geometry-box-only /);
 assert.equal(/aria-label="([^"]*)"/.exec(svg)[1],'Geometry 1: Bar, the domain box of a 3D body; its shape is not drawn');
 assert.ok(svg.includes('>Domain box 20 × 10 × 5 mm (x × y × z) · shared by dc</text>'));
 assert.ok(svg.includes('<text data-geometry-box-note x="300" y="32" text-anchor="middle" font-size="11" fill="#8a6414">The domain box, not the shape: the feature of the file is kept as written and not drawn here.</text>'));
 assert.equal(svg.includes('data-boundary='),false);assert.equal(svg.includes('data-mp-pick='),false);      // no side of the box is named, and the box is no material to pick
 assert.equal((svg.match(/stroke-dasharray="5 4"/g)||[]).length,3);assert.equal(svg.includes('fill="#c9d8e6"'),false);
 // the same shape in a background of a material: the box is still no body of that material, to pick or to colour
 const filled=JSON.parse(JSON.stringify(cyl));filled.geometry.components.bar.background={material:'alloy'};const inBox=c.geometrySvg3d(filled,{picked:'alloy'});
 assert.equal(c.drawsDomainBox(filled),true);assert.equal(inBox.includes('data-mp-pick='),false);assert.equal(inBox.includes('fill="#c9d8e6"'),false);assert.equal(inBox.includes('stroke="#285db1"'),false);assert.equal(inBox.includes('data-boundary='),false);
 cyl.geometry.components.bar.features.push({name:'pad',type:'box',xmin:0,xmax:2,ymin:0,ymax:2,zmin:0,zmax:1,material:'alloy'});
 assert.ok(c.geometrySvg3d(cyl).includes('The domain box, not the shape: the 2 features of the file are kept as written and not drawn here.'));
 // the settings say what the boundaries listed are, once above them; the choices stay those of a box and of the file
 for(const name of ['dc','heat','structure']){const rows=c.physicsRows(cyl,name),at=rows.findIndex(r=>r.domainBox);
  assert.deepEqual(rows[at],{note:c.DOMAIN_BOX_BOUNDARIES,domainBox:true},name);assert.ok(rows[at-1].heading==='Boundaries'||rows[at-1].heading==='Supports',name);assert.equal(rows.filter(r=>r.domainBox).length,1,name);
  assert.deepEqual(rows.filter(r=>r.side).map(r=>r.side),['x0','x1','y0','y1','z0','z1'],name);}
 assert.match(c.DOMAIN_BOX_BOUNDARIES,/the shape may not have every side of the box\. The check refuses a boundary the mesh does not have\.$/);
 // a stack of layers, and a domain with a background material and no feature (the body is the box), keep their
 // picture and their words
 for(const name of ['dc','heat','structure'])assert.equal(c.physicsRows(bar(),name).some(r=>r.domainBox),false,name);
 const plain=bar();plain.geometry.components.bar.features=[];plain.geometry.components.bar.background={material:'alloy'};
 assert.equal(c.drawsDomainBox(plain),false);const whole=c.geometrySvg3d(plain);
 assert.equal(whole.includes('data-geometry-box-only'),false);assert.equal(whole.includes('data-geometry-box-note'),false);
 for(const name of ['x0','x1','y0','y1','z0','z1'])assert.ok(whole.includes(`data-boundary="${name}"`),name);
 assert.ok(whole.includes('data-mp-pick="alloy"'));assert.equal(/aria-label="([^"]*)"/.exec(whole)[1],'Geometry 1: Bar, a 3D body');
 // no feature and no background material: the box holds no body, and is not drawn as one with named sides
 for(const background of [{material:null},undefined]){const empty=bar();empty.geometry.components.bar.features=[];if(background)empty.geometry.components.bar.background=background;else delete empty.geometry.components.bar.background;
  assert.equal(c.drawsDomainBox(empty),true);assert.equal(c.hasNoBody(empty),true);const none=c.geometrySvg3d(empty);
  assert.ok(none.includes('data-geometry-box-only')&&none.includes('>The domain box only: the file gives it no feature and no background material, so there is no body in it.</text>'));
  assert.equal(/aria-label="([^"]*)"/.exec(none)[1],'Geometry 1: Bar, an empty domain box; the file gives it no body');assert.equal(none.includes('data-boundary='),false);
  for(const name of ['dc','heat','structure'])assert.deepEqual(c.physicsRows(empty,name).filter(r=>r.domainBox),[{note:c.EMPTY_BOX_BOUNDARIES,domainBox:true}],name);}
 assert.equal(c.hasNoBody(cyl),false);assert.equal(c.hasNoBody(plain),false);assert.equal(c.hasNoBody(bar()),false);
 assert.match(c.EMPTY_BOX_BOUNDARIES,/^This geometry has no feature and no background material, so its domain box holds no body\./);assert.equal(/shape/.test(c.EMPTY_BOX_BOUNDARIES),false);
});
test('the page says a run\'s warnings on its first screen and does not call a refused model free of problems',()=>{
 const view=read('workspace-multiphysics-view.mjs'),css=read('workspace.css'),app=read('workspace-app.mjs');
 // the line under the run's title is added to every page of a chain run, before the page of the Runs list returns
 const line=view.indexOf("if(chain){host.querySelector('[data-mp-run-line]').insertAdjacentHTML('afterend',runWarningsHtml(r,{label:physicsLabel,title:runTitle(lastRun)}));bindWarningLinks(host);}"),runs=view.indexOf("if(id==='runs'){runList(host);return maps;}");
 assert.ok(line>0&&runs>line);
 // a button opens the physics at its warnings, with the focus; the heading is put in view again when the first
 // picture of the tab, drawn after its module has loaded, is in place
 assert.ok(view.includes(" function toWarnings(){const at=document.querySelector('#canvas [data-mp-chain-warnings]');if(at){at.scrollIntoView({block:'start'});at.focus({preventScroll:true});}}"));
 // the request is the page asked for, not an element: a page drawn again meanwhile (the check's answer) keeps it,
 // going elsewhere ends it, and it does not take the focus from where the user has put it since
 assert.ok(view.includes("  choose(stopped?STOPPED_PAGE.id:'results:'+name);toWarnings();\n  const stage=document.querySelector('#canvas [data-mp-chain-stage]');warningsAsked={page:resultPage,scroll:!!stage&&!stage.querySelector('canvas,[data-mp-chain-error]')};"));
 // scrolled to again only while the picture is still to come, once more when it is in place; after that a page
 // drawn again (the check's answer) gets the focus back on the heading without scrolling
 assert.ok(view.includes("  if(warningsAsked?.page===resultPage&&warningsAsked.scroll&&stage.isConnected){warningsAsked.scroll=false;againToWarnings();}"));
 assert.ok(view.includes("  if(warningsAsked?.page===resultPage)againToWarnings(warningsAsked.scroll);\n  return maps;"));
 assert.ok(view.includes("  const now=document.activeElement;if(now&&now!==document.body&&!now.matches('[data-mp-chain-warnings]'))return;\n  if(scroll)toWarnings();else document.querySelector('#canvas [data-mp-chain-warnings]')?.focus({preventScroll:true});"));
 // ended by going elsewhere, by an edit, by a run asked for or ended, and by another model
 assert.ok(view.includes(" function choose(id){warningsAsked=null;selection=id;"));assert.ok(view.includes("  lastRun=completed;runFailure=null;warningsAsked=null;"));
 assert.ok(view.includes("if(select)selection=select;lastRemoval=null;\n  runRefusal=null;warningsAsked=null;\n"));
 assert.equal((view.match(/runRefusal=null;warningsAsked=null;/g)||[]).length,5);
 // a stopped run has the line too, and its buttons stay on the stopped page
 assert.ok(view.includes("${runWarningsHtml(r,{label:physicsLabel,title:'The stopped run'}).replaceAll('data-mp-warning-go=','data-stopped data-mp-warning-go=')}"));
 assert.ok(view.includes(" function bindWarningLinks(host){host.querySelectorAll('[data-mp-warning-go]').forEach(b=>b.onclick=()=>showRunWarnings(b.dataset.mpWarningGo,b.dataset.stopped!==undefined));}"));
 assert.ok(view.includes("  if(stopped){if(!partial)return;partial.shown=name;}"));
 // the row of the physics in the Study sequence, with the count of that physics
 assert.ok(view.includes("rows=rows.map(r=>r.state==='done'&&r.group.length===1&&counts.has(r.group[0])?{...r,warnings:counts.get(r.group[0]),stopped:ran!==lastRun?.result}:r);"));
 assert.ok(view.includes("const rowWarnings=r=>r.warnings?` · <button type=\"button\" class=\"mp-row-warnings\" ${r.stopped?'data-stopped ':''}data-mp-warning-go=\"${esc(r.warned??r.group[0])}\">${esc(warningCount(r.warnings))}</button>`:'';"));
 assert.ok(view.includes("${esc(r.label)} · ${esc(r.text)}${esc(endingWords(r,job))}${rowWarnings(r)}</span>`).join('')"));
 // Messages, while the model is the one that ran: each warning of the run once, not one the check lists already;
 // the stopped run's when it is what the dock shows
 assert.ok(view.includes("const stoppedShown=partial&&runFailure?.status==='stopped'&&runFreshness({doc:partial.doc},written())!=='stale';"));
 // the run shown and the stopped chain, both while the model is theirs; against the check's own diagnostics (the
 // page's messages merge two places with the same words), and a warning of both runs once
 assert.ok(view.includes("const shownRuns=job?[]:[...(lastRun&&isChainResult(lastRun.result)&&freshness()!=='stale'?[{result:lastRun.result,title:runTitle(lastRun),stopped:false}]:[]),...(stoppedShown?[{result:partial.result,title:'the stopped run',stopped:true}]:[])];"));
 assert.ok(view.includes("const said=new Set(),skip=w=>{const key=`${w.code}\\u0000${w.path}\\u0000${w.text}`;if(said.has(key)||check.diagnostics.some(d=>d.code===w.code&&d.path===w.path))return true;said.add(key);return false;};"));
 assert.ok(view.includes("const ran=shownRuns.map(run=>runWarningMessagesHtml(run.result,{title:run.title,stopped:run.stopped,label:physicsLabel,skip})).join('');"));
 assert.ok(view.includes("box.innerHTML=removal+refused+fail+list+ran+warnings+suggest||`<p class=\"muted\">${esc(quietWords(check.run_refusal))}</p>`;bindMessages(box);bindWarningLinks(box);"));
 assert.ok(view.includes("ctx.announceResult(`Run ${lastRun.number} complete. Its results belong to that run; editing the model does not change them.`+(warned?` It has ${warned}.`:'')"));
 assert.ok(view.includes("const warned=isChainResult(result)?runWarningWords(result,physicsLabel):'';"));
 // the settings of a physics carry the note of a geometry drawn as its domain box
 assert.ok(view.includes("   if(r.domainBox)return `<p class=\"validation-warning\" data-mp-chain-box-note>${esc(r.note)}</p>`;"));
 // a refused run of a 3D model is kept for Messages when the server refused the model (400) and the model is still
 // the one sent, until the model is edited or a run is asked for; a 2D model's is not kept
 assert.ok(view.includes("if(!alone&&!recompute&&e.status===400&&isModel3d(sent)&&canonicalJson(sent)===canonicalJson(written()))runRefusal=e.message;"));
 assert.ok(app.includes("if(!response.ok)throw Object.assign(new Error(reply.error?.message||reply.detail||('HTTP '+response.status)),{status:response.status});return reply;}"));
 assert.ok(view.includes("if(recompute)mapSwap=null;\n  if(!alone&&!recompute){runRefusal=null;warningsAsked=null;}\n  starting=true;"));
 assert.ok(view.includes("const refused=runRefusal?`<div class=\"mp-message error\" data-mp-run-refused><p>Run refused: ${esc(runRefusal)}</p></div>`:'';"));
 assert.equal((view.match(/runRefusal=null/g)||[]).length,8);      // declared, opened (a file, a session), discarded, edited, undone, redone, run
 assert.ok(css.includes('[data-mp-chain-warnings]:focus{outline:2px solid #c99a2e;outline-offset:2px}'));
 // the Mesh panel says what simcase run takes: a model above the page's bound, up to the engine's own limit
 assert.ok(view.includes("simcase run takes such a model, up to mesh.element_count_limit (600,000 unless the file sets it).</p>'+(iterates(doc)?`<p data-mp-loop-cost>${esc(LOOP_COST)}</p>`:'');}"));assert.equal(view.includes('simcase run takes such a model.<'),false);
});
