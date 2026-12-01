// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Q1–Q12 (review round 3D-5), pure helpers and the page's own statements. The browser
// checks of the same items are tools/studio_browser/model3d_q_browser.mjs.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const read=name=>fs.readFileSync(path.join(STATIC_DIR,name),'utf8');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(read('model3d-layer-stack-3d.json'));
const record=doc=>({result:'thermal-steady3d-run-v1',run:'r'+Math.random(),document:doc});

test('Q1: the dock heading states the last run, and says nothing is computed only before any run',()=>{
 const doc=card1();
 assert.equal(M.model3dSequenceHeading(doc,[]),'Nothing is computed until you press Run');
 assert.equal(M.model3dSequenceHeading(doc,[record(doc)]),'Run 1 · solved from the current model');
 const changed=card1();changed.geometry.parameters.t_ox={value:'5 um'};
 assert.equal(M.model3dSequenceHeading(changed,[record(doc)]),'Run 1 · the model changed since; press Run to update');
 assert.equal(M.model3dSequenceHeading(changed,[record(doc),record(changed)]),'Run 2 · solved from the current model');
 assert.equal(M.model3dSequenceHeading(doc,[record(doc),record(changed)]),'Run 1 · solved from the current model');
 // the page asks the 3D view for its heading while the 3D model is shown
 assert.ok(read('workspace-app.mjs').includes(" const text=m3View.active()?m3View.sequenceHeading():applicationChosen()&&isOptical()?"));
 assert.ok(read('workspace-model3d-view.mjs').includes("sequenceHeading:()=>model3dSequenceHeading(doc,heat.records),"));
});

test('Q2: each 3D field is named by its label alone; the unit shows beside a length box only where it applies',()=>{
 // a feature's optional Element size takes a bare number in the component's unit, as Mesh 1's does
 const c1=card1(),size=M.fieldsOf(c1,'feature:0').find(f=>f.label==='Element size');
 assert.equal(M.editField(c1,size,'5').doc.geometry.components.stack3d.features[0].element_size,'5 um');
 assert.equal(M.editField(c1,size,'5 um').doc.geometry.components.stack3d.features[0].element_size,'5 um');
 assert.equal(M.editField(c1,size,'').doc.geometry.components.stack3d.features[0].element_size,undefined);
 // the unit beside the box: an empty box or a bare number only (the component's unit applies to those)
 const table=[['',true],['5',true],['0.8',true],['-1.5e-3',true],['40 um',false],['0.02 mm',false],['t_ox',false],['500 + t_ox',false],['100 - via_w / 2',false]];
 for(const [value,shown] of table)assert.equal(M.unitBeside(value),shown,JSON.stringify(value));
 // the rendered field: named by its label's span; described by the unit (when shown), the note and a draft's problem
 const html=o=>M.lengthFieldHtml({id:'m3f-x',key:'k',label:'cx',optional:false,unit:'m',note:'',problem:'',...o});
 const named=/<input id="m3f-x" aria-labelledby="m3f-x-label" /;
 const bare=html({value:'0.8',note:''});
 assert.ok(named.test(bare));assert.ok(bare.includes('<small class="m3-unit" id="m3f-x-unit">m</small>'));
 assert.ok(bare.includes('aria-describedby="m3f-x-unit"'));assert.ok(!/aria-hidden/.test(bare));
 const quantity=html({value:'40 um',unit:'µm',note:'= 0.00004 m'});
 assert.ok(!quantity.includes('m3-unit'),'"40 um" shows no µm beside it');
 assert.ok(quantity.includes('aria-describedby="m3f-x-note"')&&quantity.includes('<small class="m3-si" id="m3f-x-note">= 0.00004 m</small>'));
 const empty=html({value:'',optional:true,label:'Element size',unit:'µm'});
 assert.ok(empty.includes('<small class="m3-unit" id="m3f-x-unit">µm</small>')&&empty.includes('</span> (optional)</span>'));
 const draft=html({value:'abc',problem:'A mesh size is a number or a quantity such as 20 um.',invalid:true});
 assert.ok(draft.includes('aria-invalid="true"')&&draft.includes('aria-describedby="m3f-x-note"')&&draft.includes('id="m3f-x-note">A mesh size is a number or a quantity such as 20 um.</small>'));
 assert.ok(!draft.includes('m3-unit'),'a draft that is not a bare number shows no unit');
 // the page builds each length field with it; the fixed and heat fields keep their label-only names
 const view=read('workspace-model3d-view.mjs');
 assert.ok(view.includes('lengthFieldHtml({'));
 assert.ok(view.includes('<span id="${id}-label">${esc(field.label)}</span><input id="${id}" aria-labelledby="${id}-label" value="${esc(field.value)}" readonly'));
 assert.ok(view.includes('<span id="${id}-label">${esc(label)}</span><input id="${id}" aria-labelledby="${id}-label" data-m3-heat="${kind}"'));
 const c2=JSON.parse(read('model3d-via-slab-3d.json'));
 assert.deepEqual(M.fieldsOf(c2,'feature:0').filter(f=>f.kind==='length').map(f=>f.label),['cx','cy','r','zmin','zmax']);
 assert.equal(M.shownUnit('um'),'µm');assert.equal(M.shownUnit('m'),'m');
});

test('Q3: the Names panel shows the names that select only this face first, then the shared ones',()=>{
 const view={faces:[
  {id:4,names:['stack.oxide.top','stack.top.bottom','via.z1'],alone:['via.z1']},
  {id:9,names:['stack.oxide.top','stack.top.bottom'],alone:[]},
  {id:3,names:['domain.x0','stack.sub.domain.x0'],alone:['stack.sub.domain.x0']},
  {id:7,names:['domain.x0','stack.oxide.domain.x0'],alone:['stack.oxide.domain.x0']}]};
 assert.deepEqual(M.namesPanel(view,view.faces[0]),{own:['via.z1'],shared:[['stack.oxide.top','also selects face 9'],['stack.top.bottom','also selects face 9']]});
 assert.deepEqual(M.namesPanel(view,view.faces[1]),{own:[],shared:[['stack.oxide.top','also selects face 4'],['stack.top.bottom','also selects face 4']]});
 assert.deepEqual(M.namesPanel(view,view.faces[2]),{own:['stack.sub.domain.x0'],shared:[['domain.x0','also selects face 7']]});
 assert.equal(M.OWN_NAMES_HEAD,'Selects only this face:');assert.equal(M.SHARED_NAMES_HEAD,'Shared with other faces:');
 assert.equal(M.NO_OWN_NAME,'No name selects only this face.');
 // the module's own exports: the panel's words are these, and the old "Any of these names" export is gone
 // (Object.keys of the namespace, so a missing module or a renamed export fails here)
 const names=Object.keys(M);
 for(const n of ['namesPanel','OWN_NAMES_HEAD','SHARED_NAMES_HEAD','NO_OWN_NAME'])assert.ok(names.includes(n),n);
 assert.ok(!names.includes('NAMES_ANY'));
 assert.ok(!Object.values(M).some(v=>typeof v==='string'&&/^Any of these names/.test(v)),'no export holds the old words');
 const page=read('workspace-model3d-view.mjs');
 assert.ok(!page.includes('m3-names-any'));
 assert.ok(page.includes('<ul id="m3-names-own">${own.map(n=>`<li><strong><code>${esc(n)}</code></strong></li>`).join(\'\')}</ul>'));
});

test('Q4: Regions closes on Escape (focus back on its summary) and on a press outside it',()=>{
 // the decisions: Escape on the open box closes it and focuses its summary; other keys and a closed box do nothing
 assert.equal(M.regionsKeyAction('Escape',true),'close-and-focus');
 for(const [key,open] of [['Escape',false],['Enter',true],[' ',true],['Tab',true],['ArrowDown',true]])assert.equal(M.regionsKeyAction(key,open),null,`${JSON.stringify(key)} open=${open}`);
 // a press: outside the open box closes it; inside it (a region's checkbox) or with the box closed, nothing
 assert.equal(M.regionsPressAction(true,false),'close');
 assert.equal(M.regionsPressAction(true,true),null);assert.equal(M.regionsPressAction(false,false),null);assert.equal(M.regionsPressAction(false,true),null);
 // the page acts on those decisions (the box, the summary's focus and the capture listener are the DOM's)
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes("if(regionsKeyAction(e.key,regionsBox.open)==='close-and-focus'){e.preventDefault();e.stopPropagation();closeRegions(regionsBox);regionsBox.querySelector('summary')?.focus();}"));
 assert.ok(page.includes("if(box&&regionsPressAction(box.open,box.contains(e.target))==='close')closeRegions(box);"));
 assert.ok(page.includes("globalThis.document.addEventListener('pointerdown',closeRegionsOutside,true);"));
});

test('Q5: the two Cut (CSV) links have distinct accessible names',()=>{
 assert.equal(M.runCutName(0,{axis:'z',at:505},'um'),'Cut (CSV) of Run 1 at z = 505 µm');
 assert.equal(M.SECTION_CUT_NAME,'Cut (CSV) of the section shown');
 assert.notEqual(M.runCutName(0,{axis:'z',at:505},'um'),M.SECTION_CUT_NAME);
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes('data-m3-cut-csv aria-label="${esc(name)}"'));
 assert.ok(page.includes("cutLink(null,runCutName(i,heat.cut,componentOf().length_unit))")&&page.includes("cutLink('m3-section-csv',SECTION_CUT_NAME)"));
});

test('Q6: counts take the singular for one: "1 feature", "1 region"',()=>{
 assert.equal(M.plural(1,'feature'),'1 feature');assert.equal(M.plural(2,'feature'),'2 features');assert.equal(M.plural(0,'face'),'0 faces');
 const view={stats:{nodes:1551,tetrahedra:6774,regions:1}};
 assert.equal(M.meshDoneText(view,{elapsed_s:1.2}).endsWith('6,774 tetrahedra, 1 region.'),true);
 assert.equal(M.meshDoneText({stats:{...view.stats,regions:4}},{elapsed_s:1.2}).endsWith('6,774 tetrahedra, 4 regions.'),true);
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes("<p>${plural(comp.features.length,'feature')} in ${esc(shownUnit(comp.length_unit))}. Add feature:</p>"));
 assert.ok(page.includes("<p>${plural(check.regions.length,'region')} · ${plural(check.display.faces.length,'face')}: the faces are listed under the view.</p>"));
});

test('Q7: the cut line says the colours\' range in plain words; why steps show is under its Details',()=>{
 const cut=(lo,hi)=>({temperature_min:{value:lo},temperature_max:{value:hi}});
 assert.equal(M.cutSpanText(cut(346.315,351.913),'z',505,'um'),'Colours use this cut\'s range, 346.315–351.913 K (5.6 K).');
 assert.equal(M.cutSpanText(cut(342.40512,350.83554),'z',505,'um'),'Colours use this cut\'s range, 342.405–350.836 K (8.43 K).');
 assert.ok(!/mesh-scale|stretch/.test(M.cutSpanText(cut(300,301),'z',1,'m')));
 assert.equal(M.CUT_STEPS_SUMMARY,'Why steps show');
 assert.equal(M.CUT_STEPS_HELP,'The colours stretch the cut\'s own range, so the mesh-scale steps of the P1 field show; they halve or better when the element size halves.');
 assert.ok(read('workspace-model3d-view.mjs').includes('<details class="m3-help" id="m3-cut-help"><summary>${esc(CUT_STEPS_SUMMARY)}</summary><p>${esc(CUT_STEPS_HELP)}</p></details>'));
});

test('Q8: when the hottest point is not on the surface, the line says the region it is inside',()=>{
 const surface=hi=>({temperature_min:{value:300,unit:'K'},temperature_max:{value:hi,unit:'K'}});
 const inside={temperature_max:{value:362.2991,unit:'K',region:'Si (top)'}};
 assert.equal(M.surfaceSpanText(surface(362.24412),inside),'Colours span the surface, 300–362.244 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.');
 // Q8r: no "interface" variant. The surface map holds every interface node (test_studio_heat3d_run.py, Q8r), so
 // a Tmax at an interface node is on the map and the second sentence never shows for it; given regions anyway,
 // the sentence names the node's own region
 const shared={temperature_max:{value:362.2991,unit:'K',region:'SiO2',regions:['SiO2','Si (top)']}};
 for(const regions of [['SiO2','Si (top)'],['Si'],[],undefined]){const t=M.surfaceSpanText(surface(362.24412),{temperature_max:{...shared.temperature_max,regions}});
  assert.ok(!/interface/.test(t),t);assert.equal(t,'Colours span the surface, 300–362.244 K. Hottest point 362.299 K is inside SiO2, not on the outer surface.');}
 // the run table and Messages keep placeWords' "at the A / B interface" (a node, not the surface line)
 assert.equal(M.placeWords(shared.temperature_max),'at the SiO2 / Si (top) interface');
 // equal to 6 significant digits: no second sentence
 assert.equal(M.surfaceSpanText(surface(1127.3312),{temperature_max:{value:1127.3349,unit:'K',region:'Si (top)'}}),'Colours span the surface, 300–1127.33 K.');
 // the page passes the regions around Tmax of a run it holds
 assert.ok(read('workspace-model3d-view.mjs').includes('surfaceSpanText(s,withExtremes(rec.values,heat.live[heat.shown]&&heat.liveValues.get(heat.live[heat.shown])))'));
});

test('Q9: a too-fine mesh names the under-a-minute size first, and the other as the finest allowed',()=>{
 // the field names of the server's refusal (model3d_api.py); the numbers are carried through, not computed here
 const OFF={ok:false,code:'E-MESH-ESTIMATE',tetrahedra:19057500,limit:600000,suggested_size:6.38,suggested_tetrahedra:599783,suggested_seconds:359.87,
  suggested_minute:14.2,minute_tetrahedra:73896,minute_seconds:44.34};
 const text=M.meshRefusalText(OFF,'um');
 assert.equal(text,`Component 1 needs about 19,057,500 tetrahedra; the limit is 600,000. Element size 14.2 µm: under a minute (estimated ${M.meshTimeText(44.34)}). Finest allowed: 6.38 µm, about 599,783 tetrahedra (estimated ${M.meshTimeText(359.87)}).`);
 assert.ok(text.indexOf('14.2 µm')<text.indexOf('6.38 µm'));
 assert.deepEqual(M.meshSizeOffers(OFF,'um').map(o=>o.label),['Use 14.2 µm','Use 6.38 µm']);
 // one size does both, or no minute size: one sentence as before, one button
 assert.equal(M.meshRefusalText({...OFF,suggested_minute:6.38},'um'),`Component 1 needs about 19,057,500 tetrahedra; the limit is 600,000. Element size 6.38 µm: about 599,783 tetrahedra (estimated ${M.meshTimeText(359.87)}).`);
 assert.deepEqual(M.meshSizeOffers({...OFF,suggested_minute:null},'um').map(o=>o.label),['Use 6.38 µm']);
});

test('Q10: a refusal\'s Details start in the page\'s words; codes, paths and the formula are for support',()=>{
 const c2=JSON.parse(read('model3d-via-slab-3d.json'));c2.geometry.components.c.features[0].cx=0.8;
 const crossing={ok:false,code:'E-3D-COMBINATION',path:'geometry.components.c.features[0]',feature_index:0,
  refused:"cylinder 'via' crosses the side domain.x1 of component 'c' (meshloom's via_in_slab builder takes a cylinder strictly inside the domain)"};
 const internal=lead=>[/stack3d/,/\bc\b/,/E-[A-Z0-9-]+/,/geometry\.components/,/domain\.[xyz][01]/,/features\[/,/sum\(V/].filter(r=>r.test(lead)).map(String);
 const lead=M.refusalLead(crossing,c2);
 assert.equal(lead,'Cylinder via in Component 1 crosses the domain side x = 1 m.');
 assert.deepEqual(internal(lead),[]);
 // the main message names the side in the same words
 assert.ok(M.crossingAdvice(crossing,c2).side.includes('crosses the domain side x = 1 m'));
 const mesh={ok:false,code:'E-MESH-ESTIMATE',path:'mesh.element_count_limit',tetrahedra:19057500,limit:600000,suggested_size:6.38,suggested_tetrahedra:599783,
  suggested_seconds:359.87,suggested_minute:14.2,minute_tetrahedra:73896,minute_seconds:44.34,
  refused:"component 'stack3d': about 19057500 tetrahedra from the element sizes (T = 6.3 sum(V/s^3), s the element size, smaller in thin layers and gaps); the limit is 600000 (mesh.element_count_limit)"};
 const c1=JSON.parse(read('model3d-layer-stack-3d.json'));
 const meshLead=M.refusalLead(mesh,c1);
 assert.equal(meshLead,'Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.');
 assert.deepEqual(internal(meshLead),[]);
 assert.ok(!meshLead.includes('19,057,500'),'the count is said once, in the message above');
 const none={ok:false,code:'E-3D-EMPTY',path:'geometry.components.stack3d',refused:"component 'stack3d' has nothing to mesh: every cell is void (material null)"};
 assert.equal(M.refusalLead(none,c1),'Component 1 has nothing to mesh: every region is void (no material).');
 assert.deepEqual(internal(M.refusalLead(none,c1)),[]);
 assert.equal(M.FOR_SUPPORT,'For support');
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes('<details><summary>Details</summary><p class="m3-detail-lead">${esc(lead)}</p><details class="m3-support"><summary>${esc(FOR_SUPPORT)}</summary>'));
});

test('Q11: different meshes are said on the run page and above Compare\'s heat rates; Mesh 1 says its estimate changed at the same mesh settings',()=>{
 const rec=(tets,key)=>({values:{mesh:{tetrahedra:tets,nodes:1,key}}});
 const records=[rec(6774,'k10'),rec(19571,'k5'),rec(19571,'k5')];
 assert.equal(M.otherMeshText(records,1),'Run 1 has a different mesh: 6,774 tetrahedra (this run 19,571).');
 assert.equal(M.otherMeshText(records,0),'Run 2 has a different mesh: 19,571 tetrahedra (this run 6,774). Run 3 has a different mesh: 19,571 tetrahedra (this run 6,774).');
 assert.equal(M.otherMeshText([rec(6774,'k'),rec(6774,'k')],0),'');
 assert.equal(M.rateMeshText(records[0],records[1]),'Different meshes (A: 6,774 tetrahedra, B: 19,571): the heat-rate rows compare runs on different meshes.');
 // three outcomes (meshRelation): the mesh digest decides when both runs have one; a run kept without one (an
 // older Studio) is the same with an equal key, different with other counts, and unknown otherwise
 const dig=(tets,key,digest)=>({values:{mesh:{tetrahedra:tets,nodes:1551,key,...(digest?{digest}:{})}}});
 const R=(a,b)=>M.meshRelation(a.values,b.values);
 assert.equal(R(dig(6774,'k1','d1'),dig(6774,'k2','d1')),'same','a selection added: another key, the same mesh');
 assert.equal(R(dig(6774,'k1','d1'),dig(6774,'k1','d2')),'different','digests differ at equal counts');
 assert.equal(R(dig(6774,'k1','d1'),dig(19571,'k2','d2')),'different');
 assert.equal(R(dig(6774,'k1'),dig(6774,'k1','d1')),'same','no digest on one: an equal key');
 assert.equal(R(dig(6774,'k1'),dig(19571,'k2','d2')),'different','no digest on one: other counts');
 assert.equal(R(dig(6774,'k1'),dig(6774,'k2')),'unknown','no digest, another key, equal counts');
 assert.equal(R(dig(6774,'k1'),{values:{}}),'unknown','a record without a mesh');
 // the run page names only meshes that are different: not the same one under another key, not an unknown one
 assert.equal(M.otherMeshText([dig(6774,'k1','d1'),dig(6774,'k2','d1')],1),'');
 assert.equal(M.otherMeshText([dig(6774,'k1','d1'),dig(6774,'k1','d2')],1),'Run 1 has a different mesh: 6,774 tetrahedra (this run 6,774).');
 assert.equal(M.otherMeshText([dig(6774,'k1'),dig(6774,'k2','d1')],1),'');
 // Mesh 1: the estimate changed at the same mesh settings (Mesh 1's element size and every feature's own, as
 // written: meshSettings). The estimate gives no breakdown by term, so the words name no cause beyond the
 // geometry, for a t_ox change (thin oxide) as for a move that changes nothing thin
 const c1=card1(),k=M.meshSettings(c1);
 const toxChange=M.estimateChange({settings:k,tetrahedra:2400},{settings:k,tetrahedra:3100});
 const moveChange=M.estimateChange({settings:k,tetrahedra:2400},{settings:k,tetrahedra:2460});
 assert.deepEqual(toxChange,{from:2400,to:3100});assert.deepEqual(moveChange,{from:2400,to:2460});
 for(const c of [toxChange,moveChange]){const t=M.estimateChangeText(c);
  assert.equal(t,' · changed from 2,400 at the same element size because the geometry changed');assert.ok(!/thin/.test(t));}
 // another Mesh 1 size, or a feature's own element size: the mesh settings changed, not the geometry
 const finer=card1();finer.mesh.element_size='20 um';
 const layer=card1();layer.geometry.components.stack3d.features[0].element_size='20 um';
 assert.notEqual(M.meshSettings(finer),k);assert.notEqual(M.meshSettings(layer),k);
 assert.equal(M.meshSettings(card1()),k,'the same settings give the same text');
 const moved=card1();moved.geometry.parameters.t_ox={value:'5 um'};
 assert.equal(M.meshSettings(moved),k,'a geometry edit leaves the mesh settings');
 assert.equal(M.estimateChange({settings:k,tetrahedra:7892},{settings:M.meshSettings(finer),tetrahedra:61000}),null,'another element size: not a change at the same size');
 assert.equal(M.estimateChange({settings:k,tetrahedra:7892},{settings:M.meshSettings(layer),tetrahedra:23798}),null,'a feature\'s element size: not the geometry');
 assert.equal(M.estimateChange({settings:k,tetrahedra:2400},{settings:k,tetrahedra:2400}),null,'a move that leaves the estimate as it was: nothing said');
 // two estimates that read the same to two figures: nothing said (never "Estimate 7,900 … changed from 7,900")
 assert.equal(M.estimateChange({settings:k,tetrahedra:7892},{settings:k,tetrahedra:7931}),null);
 assert.equal(M.estimateChange(null,{settings:k,tetrahedra:2400}),null);
 assert.equal(M.estimateChangeText(null),'');
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes('id="m3-compare-rate-mesh" role="note">${esc(rateMeshText(A,B))}</p>'));
 assert.ok(page.includes('id="m3-run-other-mesh" role="note">${esc(otherMeshText(heat.records,i))}</p>'));
 assert.ok(page.includes('est?studioEstimateText(est)+estimateChangeText(estimateNote):'));
 // Compare's own rows and heat-rate note are B's (workspace-model3d-compare.mjs); its mesh notice and the
 // surface ΔT take the same three outcomes (studio_model3d_compare.cjs C3-3)
 assert.ok(!/rateMeshText|otherMeshText/.test(read('workspace-model3d-compare.mjs')));
 assert.ok(read('workspace-model3d-compare.mjs').includes("export const sameMesh=(va,vb)=>meshRelation(va,vb)==='same';"));
});

test('Q12: the Study step lists the active conditions and sources: each source as its density and key, no power',()=>{
 const c1=card1();
 // the check's exact region volumes, named as the server names them (µm³; Si (top) 4,000,000 µm³ on card 1)
 const check={regions:[{name:'Si',material:'Si',void:false,volume:20000000},{name:'SiO2',material:'SiO2',void:false,volume:396000},
  {name:'Si (top)',material:'Si (top)',void:false,volume:4000000},{name:'via',material:'Cu',void:false,volume:4000}]};
 const line=(doc,chk=check)=>M.studyConditionsText(doc,chk);
 const POWER=/\(\d[^)]* W\)/;
 // a source's power is the server's (the run's Total heat source, computed on the mesh); the line shows none
 assert.equal(line(c1),'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.');
 assert.equal(line(c1,null),'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.');
 // a fixed temperature added (P05's path): each one listed, in the document's order
 const added=card1();added.physics.heat.prescribed_temperature['stack.top.top']='330 K';
 assert.equal(line(added),'Conditions: z0 at 300 K; stack.top.top at 330 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.');
 // the review's cases: a) other density units (the runs: 0.004 W and 4 W), b) a box of material Si (top) inside
 // the top layer (the run: 3.0 W), c) card 2's curved via (the run: 280.318 W on the faceted mesh)
 const a=card1();a.physics.heat.heat_source_density={'Si (top)':'1 W/mm^3'};
 assert.equal(line(a),'Conditions: z0 at 300 K; heat source 1 W/mm³ in Si (top); every other outer face insulated.');
 const a2=card1();a2.physics.heat.heat_source_density={'Si (top)':'1e6 W/cm^3'};
 assert.equal(line(a2),'Conditions: z0 at 300 K; heat source 1e6 W/cm³ in Si (top); every other outer face insulated.');
 const b=card1();b.geometry.components.stack3d.features.push({type:'box',name:'plug',material:'Si (top)',xmin:'20 um',xmax:'60 um',ymin:'20 um',ymax:'60 um',zmin:'520 um',zmax:'600 um'});
 assert.equal(line(b),'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.');
 const c2=JSON.parse(read('model3d-via-slab-3d.json'));
 assert.equal(line(c2,{regions:[]}),'Conditions: z0 at 300 K; z1 at 301 K; every other outer face insulated.');
 const c=JSON.parse(read('model3d-via-slab-3d.json'));c.physics.heat.heat_source_density={via:'1000 W/m^3'};
 assert.equal(line(c,{regions:[{name:'slab',material:'Si',void:false,volume:3.717},{name:'via',material:'Cu',void:false,volume:0.283}]}),
  'Conditions: z0 at 300 K; z1 at 301 K; heat source 1000 W/m³ in via; every other outer face insulated.');
 // the one physics entry of type thermal.steady3d, whatever its key (run_kinds.kind_of): its conditions, and edits keep its key
 const named=card1();named.physics={thermal:named.physics.heat};
 assert.equal(line(named),'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.');
 assert.equal(M.heatOf(named),named.physics.thermal);
 const edited=M.setFixedTemperature(named,'z1','330 K');
 assert.deepEqual(Object.keys(edited.physics),['thermal']);assert.equal(edited.physics.thermal.prescribed_temperature.z1,'330 K');
 const two=card1();two.physics.other={type:'thermal.steady3d'};
 assert.equal(M.heatOf(two),null,'two physics entries: not a run document');
 const none=card1();delete none.physics.heat;
 assert.equal(line(none),'Conditions: none yet; add a fixed temperature under Heat transfer (3D).');
 // the gate: no document of the set shows a power in the line
 for(const d of [c1,added,a,a2,b,c2,c,named])assert.ok(!POWER.test(line(d)),line(d));
 assert.ok(read('workspace-model3d-view.mjs').includes('<p id="m3-study-conditions">${esc(studyConditionsText(doc,refused?null:check))}</p>'));
});
