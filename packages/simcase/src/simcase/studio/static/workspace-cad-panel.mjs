// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {firstOrderLabel} from './workspace-cad-default-order.mjs';
import {HIDDEN_BODIES} from './workspace-cad-body-surface.mjs';
import {cadPull,cadPull5,replyFaces} from './workspace-cad-drag.mjs';
import {mountFeatureTree,treeLabels} from './workspace-cad-tree.mjs';
import {unresolvedOf,unresolvedActions} from './workspace-cad-unresolved.mjs';
import {mountSketcher} from './workspace-cad-sketcher.mjs';
import {faceHostRefusal} from './workspace-cad-plane.mjs';
import {refusedEditText,cadRefusal,cadRemovedNotice,cadStudyBodiesNotice,cadText} from './workspace-cad-ko.mjs';
import {bindProjectedPull} from './workspace-sketch-drag.mjs';
import {createCadHeatControls} from './workspace-cad-heat.mjs';
import {withHeatOrder} from './workspace-cad-heat-order.mjs';
import {createCadMeshControls} from './workspace-cad-mesh.mjs';
import {MeshView3D} from '/model3d-assets/model3d-mesh-view.mjs';
import {View3D} from '/model3d-assets/model3d-view.mjs';
import {cadDimensions,changeCadUnit,editCad,extrudeCad,insertVertex,removeVertex,solvedPoints} from './workspace-cad-document.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';
import {mountCadPlane} from './workspace-cad-plane.mjs';

import {cadBodyName,mountBoundaryEditor} from './workspace-cad-boundaries.mjs';
import {mountPhysicsPanels,pairRows} from './workspace-cad-materials.mjs';
import {rebuildingLine} from './workspace-cad-library.mjs';
import {mountEdgeEditor} from './workspace-cad-edges.mjs';
import {mountStudiesPanel} from './workspace-cad-studies.mjs';
import {changedShape,mountShapeEditor,previewCandidate,previewFaces} from './workspace-cad-shapes.mjs';
import {changedPrep,failedGroups,failedGroupsDetails,keptGroupsNote,mountPrepEditor,oneStepKeep,prepPreviewDetails,surveyRefusal} from './workspace-cad-prep.mjs';
const changedPrepCommand=p=>changedPrep(p?.base,p?.doc);
import {mountSweepEditor} from './workspace-cad-sweeps.mjs';
import {mountAssemblyPanels} from './workspace-cad-assembly-panel.mjs';
import {mountContactRows} from './workspace-cad-contacts.mjs';
import {mountStepFiles} from './workspace-cad-import.mjs';

/** The panel of a CAD document. ops: the feature tree's document operations (
 * workspace-cad-features.mjs); without them the version 5 tree is read-only. physics: the version 6
 * operations on materials, body settings, interfaces and conditions (
 * workspace-cad-physics.mjs); without them the physics panels are read-only. */
/**
 * Stage 8: the bodies shown in the model view (CAD solid or mesh surface), one choice with the results' Bodies
 * shown (HIDDEN_BODIES): a body left out here is left out of every result too, and the other way round. With two
 * or more bodies a "Bodies shown" choice stands above the view; a body the model does not hold is ignored.
 */
function modelBodies(host,target,display,word,ctx,doc){
 const names=(display?.regions??[]).filter(r=>!r.void).map(r=>r.name);
 const hidden=names.filter(b=>HIDDEN_BODIES.has(b));
 const now=[...(target.hidden??[])].sort();
 if(JSON.stringify(now)!==JSON.stringify([...hidden].sort()))target.setHidden(hidden);
 if(names.length<2)return;
 const box=document.createElement('fieldset');box.id='cad-model-bodies';box.className='cad-map-bodies';
 const legend=document.createElement('legend');legend.textContent=word('Bodies shown','보이는 바디');box.append(legend);
 for(const b of names){
  const label=document.createElement('label'),tick=document.createElement('input');tick.type='checkbox';tick.dataset.body=b;
  tick.checked=!HIDDEN_BODIES.has(b);tick.onchange=()=>{if(tick.checked)HIDDEN_BODIES.delete(b);else HIDDEN_BODIES.add(b);ctx.render();};
  label.append(tick,' ',cadBodyName(doc,b));label.translate=false;box.append(label,' ');
 }
 if(hidden.length===names.length){const p=document.createElement('p');p.id='cad-model-bodies-none';p.setAttribute('role','status');
  p.textContent=word('Every body is hidden: choose one to show.','모든 바디가 숨겨졌습니다. 보일 바디를 고르세요.');box.append(p);}
 host.insertBefore(box,target.canvas);
}

export function createCadPanel({ops=null,physics=null,assembly=null}={}){
 let viewer,meshViewer,activeViewer,editor,pullEnabled=false,pullContext=null,stopPull=null,pullNote=null;
 // version 16 sections 18 and 19: the shown study's left-out bodies washed out and its acceleration as an arrow, in both
 // model viewers; a render whose studies panel shows no study form clears both
 const look=l=>{for(const v of [viewer,meshViewer]){v?.setDimmed(l.dimmed);v?.setArrow(l.arrow);}editor?.leftOut?.(l);};
 const looking=mount=>{let looked=false;mount(l=>{looked=true;look(l);});if(!looked)look({dimmed:[],arrow:null});};
 const mesh=createCadMeshControls(),heat=createCadHeatControls();
 // version 5: the sketch shown in the sketcher (with its tool state) and a pending pick of a face to sketch on
 const sketching={open:null,tool:'select',pending:[],selected:null};
 let facePick=null,pickNote=null,knownSketches=null;
 const controls={onPick:i=>facePick?facePick.pick(i):editor?.pick(i),onCamera:kind=>editor?.camera(kind)};
 const selection={face:null,faces:[],camera:'iso'};
 // stage 8: a refusal's faces (the gap refusal) selected in the face list and marked in the view
 const selectFaces=ctx=>faces=>{selection.faces=faces;ctx.render();};
 // version 6: the bodies selected for settings, and the notice of the last physics edit with its document
 const physicsState={bodies:new Set()};let physicsNotice=null;
 // version 7: the edge editor's state (kind, picking, picked pairs), kept across renders
 const edgeState={};
 // version 10: the studies panel's state (the selected study, the values a kind change dropped)
 const studyState={};
 // version 8: the shell, pattern and draft editor's state, and the preview {base, doc, label, reply | refusal}
 const shapeState={};
 // version 9: the sweep and loft editor's state (its previews share shapeState.preview)
 const sweepState={};
 // version 16: the clean-up and region editor's state (its previews share shapeState.preview)
 const prepState={};
 // version 13: the assembly panels' state (the selected instance)
 const assemblyState={};
 function reset(latest){stopPull?.();pullContext=null;pullEnabled=false;mesh.reset(latest?.settings?.h_mm,latest?.settings?.curve_tolerance_mm);physicsState.bodies.clear();physicsNotice=null;for(const k of Object.keys(edgeState))delete edgeState[k];for(const k of Object.keys(studyState))delete studyState[k];for(const k of Object.keys(shapeState))delete shapeState[k];for(const k of Object.keys(sweepState))delete sweepState[k];for(const k of Object.keys(assemblyState))delete assemblyState[k];for(const k of Object.keys(prepState))delete prepState[k];heat.reset(latest);activeViewer=null;editor=null;selection.face=null;selection.faces=[];selection.camera='iso';
  Object.assign(sketching,{open:null,tool:'select',pending:[],selected:null});facePick=null;knownSketches=null;}
 /** Solve at first order (version 16 section 15.6): the study edit that sets a study to element_order 1, with its
  * Undo label, or null without the physics operations. The editing rule clears element_shape with it. */
 /** Version 16 section 29.2: the edit that sets a study not chosen yet to first order at its first estimate, as its own
  * history step with the reason in its label; it removes the key (absent is first order). Returns the edited document, or
  * null when the edit is refused. */
 const firstOrderDefault=(ctx,apply)=>physics?.editStudy?(study,reason,doc)=>{
  try{const next=physics.editStudy(doc,study.id,{element_order:1});apply(next,firstOrderLabel(study,reason));return next;}
  catch(e){ctx.notice?.(e.message);return null;}
 }:null;
 const firstOrderEdit=(ctx,doc,apply)=>physics?.editStudy?study=>{
  try{apply(physics.editStudy(doc,study.id,{element_order:1}),{en:`Solve study ${study.name} at first order`,ko:`스터디 ${study.name}을(를) 1차로 풀기`});}
  catch(e){ctx.notice?.(e.message);}
 }:null;
 function render(ctx,doc,reply,message,apply,drafts,onDraft,discard,records,isChecking,refusal=null){
  // the version 5 editor takes over once the feature list's operations are passed in; until then a
  // version 5 document in the version 4 shape class keeps the version 4 panel
  // version 13 (cad_document_v13.md): an assembly has no feature list of its own; its panels take over
  if(doc.kind==='assembly')return renderAssembly(ctx,doc,reply,message,apply,drafts,onDraft,discard,records,isChecking,refusal);
  if(doc.version>=5&&ops)return render5(ctx,doc,reply,message,apply,drafts,onDraft,discard,records,isChecking,refusal);
  const {$}=ctx,ko=document.documentElement.lang==='ko',word=(en,kr)=>ko?kr:en;
  stopPull?.();pullContext=null;mesh.documentChanged(doc);mesh.observe(reply);heat.documentChanged(doc);editor=null;
  const tree=$('tree'),inspector=$('inspector'),host=$('canvas');
  tree.replaceChildren();inspector.replaceChildren();host.replaceChildren();
  const sketch=doc.commands.find(c=>c.op==='sketch'),extrude=doc.commands.find(c=>c.op==='extrude');
  const list=document.createElement('ul');tree.append(list);
  const labels=[doc.name];
  if(sketch)labels.push(word('XY sketch','XY 스케치')+' · '+sketch.id);
  if(extrude)labels.push(word('Extrude','돌출')+' · '+extrude.id,word('Body','바디')+' · '+extrude.body);
  for(const label of labels){
   const item=document.createElement('li');item.textContent=label;list.append(item);
  }
  if(reply && !extrude)mountCadPlane(host,doc,reply,{word,apply,drafts,onDraft,discard});
  if(reply && sketch){
   // one unit change is one edit: it replays, then becomes one history entry
   const unitLabel=document.createElement('label'),unit=document.createElement('select');
   unitLabel.textContent=word('Length unit ','길이 단위 ');unit.id='cad-unit';
   for(const u of Object.keys(CAD_UNITS))unit.add(new Option(u,u));
   unit.value=doc.unit;unit.disabled=drafts.size>0;
   unit.onchange=()=>{if(drafts.size){unit.value=doc.unit;return;}apply(changeCadUnit(doc,unit.value));};
   unitLabel.append(unit);inspector.append(unitLabel);
   // outline vertices: insert at a side's midpoint, or remove the corner at a side's authored end
   const vertices=document.createElement('fieldset');vertices.id='cad-vertices';
   const legend=document.createElement('legend');legend.textContent=word('Outline vertices','윤곽 꼭짓점');
   const pick=document.createElement('select');pick.id='cad-vertex-line';
   for(const l of sketch.lines)pick.add(new Option(l.id,l.id));
   const note=document.createElement('p');note.setAttribute('role','status');
   const run=edit=>{
    if(drafts.size){note.textContent=word('Apply or discard the current edit.','현재 편집을 적용하거나 취소하세요.');return;}
    try{apply(edit(solvedPoints(doc,reply)));}catch(e){note.textContent=e.message;note.dataset.code=e.code??'';}
   };
   const add=document.createElement('button');add.type='button';add.id='cad-vertex-add';
   add.textContent=word('Add vertex at midpoint','중점에 꼭짓점 추가');
   add.onclick=()=>run(points=>insertVertex(doc,pick.value,points));
   const remove=document.createElement('button');remove.type='button';remove.id='cad-vertex-remove';
   remove.textContent=word('Remove end vertex','끝 꼭짓점 삭제');
   remove.onclick=()=>run(points=>removeVertex(doc,sketch.lines.find(l=>l.id===pick.value).end,points));
   add.disabled=remove.disabled=drafts.size>0||!reply.points_mm;
   vertices.append(legend,pick,add,remove,note);inspector.append(vertices);
   const form=document.createElement('form');form.className='cad-dimensions';
   const field=(container,caption,id,value,key)=>{
    const label=document.createElement('label'),input=document.createElement('input');
    label.textContent=caption+' ('+doc.unit+') ';input.type='number';input.step='any';input.required=true;
    input.name=id;input.value=drafts.get(key)??String(value);
    input.oninput=()=>onDraft(key,input.value,value);label.append(input);container.append(label);return input;
   };
   const dimensions=new Map();
   for(const [id,value] of cadDimensions(doc))dimensions.set(id,field(form,({width:word('Width','너비'),height:word('Height','높이')})[id]??id,id,value,'length:'+id));
   const depth=extrude?field(form,word('Extrusion depth','돌출 깊이'),'extrusion-depth',extrude.depth,'depth'):null;
   const submit=document.createElement('button');submit.textContent=word('Apply dimensions','치수 적용');form.append(submit);
   const reset=document.createElement('button');reset.type='button';reset.textContent=word('Discard changes','변경 취소');
   reset.onclick=discard;form.append(reset);
   form.onsubmit=e=>{e.preventDefault();apply(editCad(doc,[...dimensions].map(([id,input])=>[id,input.valueAsNumber]),depth?.valueAsNumber));};
   inspector.append(form);
   if(!extrude){
    const extrudeForm=document.createElement('form');extrudeForm.className='cad-dimensions';
    const newDepth=field(extrudeForm,word('Extrusion depth','돌출 깊이'),'extrusion-depth','','new-depth');
    const go=document.createElement('button');go.textContent=word('Extrude solid','돌출하기');go.id='cad-extrude';
    const sync=()=>{go.disabled=[...dimensions.keys()].some(id=>drafts.has('length:'+id));};
    form.addEventListener('input',sync);sync();
    extrudeForm.onsubmit=e=>{e.preventDefault();if(!go.disabled)apply(extrudeCad(doc,newDepth.valueAsNumber));};
    extrudeForm.append(go);inspector.append(extrudeForm);
   }
  }
  if(reply && extrude){
   const metrics=document.createElement('p');metrics.id='cad-measure';
   const m={faces:reply.bodies.reduce((n,b)=>n+b.measure.faces,0),volume:reply.bodies.reduce((v,b)=>v+b.measure.volume,0)};
   metrics.textContent=word('Faces','면')+' '+m.faces+' · '+word('Volume','부피')+' '+m.volume.toLocaleString(ko?'ko-KR':'en-US',{maximumSignificantDigits:12})+' mm³';
   host.append(metrics);
   const surface=mesh.render(inspector,ctx,doc,drafts,word,selectFaces(ctx));
   const display=surface||reply.display;
   if(surface)meshViewer??=new MeshView3D(document.createElement('canvas'),controls);
   else if(!viewer){
    viewer=new View3D(document.createElement('canvas'),controls);
    stopPull=bindProjectedPull(viewer,()=>pullContext&&!pullContext.drafts.size?pullContext:null,cadPull,
     text=>{if(pullNote)pullNote.textContent=text;},next=>pullContext?.apply(next),word('Face edit cancelled.','면 편집을 취소했습니다.'));
   }
   const target=surface?meshViewer:viewer,canvas=target.canvas;
   canvas.id='cad-canvas';canvas.tabIndex=0;canvas.dataset.surface=surface?'mesh':'cad';
   canvas.setAttribute('aria-label',surface?word('Tetrahedral mesh surface','사면체 메시 경계면'):word('CAD solid','CAD 입체'));host.append(canvas);
   if(target!==activeViewer||target.view!==display){
    if(activeViewer && target!==activeViewer)target.cam=structuredClone(activeViewer.cam);
    target.load(display,{keep:!!activeViewer});activeViewer=target;
   }else target.render();
   modelBodies(host,target,display,word,ctx,doc);
   if(!surface&&reply.bodies?.length===1){
    const toggle=document.createElement('button');toggle.type='button';toggle.id='cad-pull-mode';
    toggle.textContent=word('Push/pull face','면 밀기/당기기');toggle.setAttribute('aria-pressed',String(pullEnabled));
    toggle.onclick=()=>{pullEnabled=!pullEnabled;ctx.render();};host.insertBefore(toggle,canvas);
    canvas.classList.toggle('pull-mode',pullEnabled);
    if(pullEnabled){
     if(!isChecking())pullContext={document:doc,reply,word,apply,drafts};
     pullNote=document.createElement('p');pullNote.id='cad-pull-note';pullNote.setAttribute('role','status');
     pullNote.textContent=word('Drag a face in 0.1 mm steps. Esc cancels.','면을 끌어 0.1 mm 단위로 조절합니다. Esc로 취소합니다.');host.insertBefore(pullNote,canvas);
    }
   }
   editor=mountBoundaryEditor(inspector,host,target,doc,reply,selection,{word,apply,drafts,onDraft,discard});
  }
  if((reply&&extrude)||records.length)heat.render(inspector,host,ctx,doc,records,!!(reply&&extrude),drafts,mesh.sizeMm,word,isChecking);
  if(isChecking())for(const control of inspector.querySelectorAll('button,input,select'))control.disabled=true;
  if(isChecking())rebuildingLine(inspector,word);
  const box=$('mp-messages');box.hidden=false;box.dataset.m3State=reply?'checked':'pending';
  box.textContent=message||'';
  $('sequence').textContent=word('Sketch → Extrude','스케치 → 돌출');
  $('breadcrumb').textContent=doc.name;
  $('solver-log').hidden=true;$('workflow').hidden=true;
  if(ctx.ui.page==='Applications'){ctx.applications(host);}
 }

 // ---- version 13: an assembly: its instances and constraints, the placed bodies, per-instance physics --
 function renderAssembly(ctx,doc,reply,message,apply,drafts,onDraft,discard,records,isChecking,refusal){
  const {$}=ctx,ko=document.documentElement.lang==='ko',word=(en,kr)=>ko?kr:en;
  stopPull?.();pullContext=null;mesh.documentChanged(doc);mesh.observe(reply);heat.documentChanged(doc);editor=null;
  const tree=$('tree'),inspector=$('inspector'),host=$('canvas');
  tree.replaceChildren();inspector.replaceChildren();host.replaceChildren();
  // the instance tree, placements and constraints; the face tables of the last reply feed the solve
  mountAssemblyPanels(tree,doc,{word,apply,ops:assembly,state:assemblyState,selection,faceTables:reply??null,notice:assembly?.cadAssemblyNotice?.(doc)??null,onSelect:()=>ctx.render(),request:ctx.request});
  // stage 7c section 1.5: the contact rows of the last replacement, flagged rows first, with their choices
  mountContactRows(tree,doc,{word,apply,setState:physics?.setInterfaceState});
  if(reply)mountStepFiles(tree,doc,{word,apply,ops:{replaceCadPartFile:assembly?.replaceCadPartFile,replaceCadAssemblyFile:assembly?.replaceCadAssemblyFile},refusal:(e,d)=>cadRefusal({code:e.code,params:e.params,path:e.path},d)??{en:String(e.message??e),ko:String(e.message??e)},request:ctx.request,notice:physics?.cadOperationNotice?.(doc)??null});
  // the unit of every part, placement and offset at once (changeCadUnit takes an assembly)
  if(reply)unitSelect(inspector,doc,drafts,apply,word);
  // version 16 section 5.2: clean-up features and the defeature survey are of a part's body, so an assembly says where
  if(doc.version>=16){const p=document.createElement('p');p.id='cad-prep-assembly-note';p.className='cad-shape-hint';cadText(p,surveyRefusal(null,doc));inspector.append(p);}
  if(reply?.display){
   const surface=mesh.render(inspector,ctx,doc,drafts,word,selectFaces(ctx)),display=surface||reply.display;
   if(surface)meshViewer??=new MeshView3D(document.createElement('canvas'),controls);
   else viewer??=new View3D(document.createElement('canvas'),controls);
   const target=surface?meshViewer:viewer,canvas=target.canvas;
   canvas.id='cad-canvas';canvas.tabIndex=0;canvas.dataset.surface=surface?'mesh':'cad';canvas.dataset.kind='assembly';
   canvas.setAttribute('aria-label',surface?word('Tetrahedral mesh surface','사면체 메시 경계면'):word('CAD assembly','CAD 조립체'));host.append(canvas);
   if(target!==activeViewer||target.view!==display){
    if(activeViewer&&target!==activeViewer)target.cam=structuredClone(activeViewer.cam);
    target.load(display,{keep:!!activeViewer});activeViewer=target;
   }else target.render();
   modelBodies(host,target,display,word,ctx,doc);
   // a pick names the instance and the face (section 6): the display's face names are qualified
   editor=mountBoundaryEditor(inspector,host,target,doc,reply,selection,{word,apply,drafts,onDraft,discard});
  }
  if(reply){
   const shownNotice=physicsNotice&&JSON.stringify(physicsNotice.doc)===JSON.stringify(doc)?physicsNotice.notice:null;
   mountPhysicsPanels(inspector,doc,reply,{word,apply,ops:physics,state:physicsState,records,settings:withHeatOrder(mesh.settings(),heat.order()),amounts:r=>ctx.request('/api/model3d/cad/amounts',{record:r}),count:b=>ctx.request('/api/model3d/cad/count',b),
    notice:shownNotice,onNotice:(notice,next)=>{physicsNotice=notice?{notice,doc:next}:null;},selection,
    runPoint:(pointDoc,study)=>{if(heat.runPoint(ctx,pointDoc,study,records,mesh.settings()))ctx.render();},
    runFresh:study=>{if(heat.runFresh(ctx,doc,study,records,mesh.settings()))ctx.render();},running:heat.running,render:()=>ctx.render()});
   const separated=pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='separated').map(r=>r.bodies);
   // version 17 section 3: the bonded pairs, which hold bodies together for a modes study's supports
   const bonded=pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='bonded').map(r=>r.bodies);
   // version 17 section 11.4: the pairs in contact, which each study kind treats in its own way, said before a run
   const contact=pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='contact').map(r=>r.bodies);
   looking(onLook=>mountStudiesPanel(inspector,doc,studyState,{word,ops:physics?.addStudy?physics:null,apply,separated,bonded,contact,run:mesh.settings(),onSelect:()=>ctx.render(),meshStats:mesh.stats(),reply,onLook}));
  }
  if((reply?.display)||records.length)heat.render(inspector,host,ctx,doc,records,!!reply?.display,drafts,mesh.sizeMm,word,isChecking,mesh.settings,studyState,selectFaces(ctx),firstOrderEdit(ctx,doc,apply),mesh.stats(),firstOrderDefault(ctx,apply),
   reply?pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='contact').map(r=>r.bodies):[]);
  if(isChecking())for(const control of [...inspector.querySelectorAll('button,input,select'),...tree.querySelectorAll('button,input,select')])control.disabled=true;
  if(isChecking())rebuildingLine(inspector,word);
  const box=$('mp-messages');box.hidden=false;box.dataset.m3State=reply?'checked':'pending';
  const text=refusal?.code?refusedEditText(refusal.label,cadRefusal(refusal,refusal.doc??doc)):null;
  if(text)cadText(box,text);else{box.removeAttribute('data-cad-ko');box.textContent=message||'';}
  // stage 14: an edit refused for the conditions' faces it removes offers to select them, or to take them out and apply
  const gone=refusal?.doc?unresolvedOf(refusal,refusal.doc):null;
  if(gone)box.append(unresolvedActions(gone,refusal.doc,{word,select:selectFaces(ctx),label:refusal.label,apply}));
  $('solver-log').hidden=true;$('workflow').hidden=true;
 }

 // the length unit: one unit change is one edit; it replays, then becomes one history entry
 function unitSelect(inspector,doc,drafts,apply,word){
  const unitLabel=document.createElement('label'),unit=document.createElement('select');
  unitLabel.textContent=word('Length unit ','길이 단위 ');unit.id='cad-unit';
  for(const u of Object.keys(CAD_UNITS))unit.add(new Option(u,u));
  unit.value=doc.unit;unit.disabled=drafts.size>0;
  unit.onchange=()=>{if(drafts.size){unit.value=doc.unit;return;}apply(changeCadUnit(doc,unit.value));};
  unitLabel.append(unit);inspector.append(unitLabel);
 }

 // ---- version 5: the feature tree, the sketcher and the 3D view with face picks and drags ----------
 function render5(ctx,doc,reply,message,apply,drafts,onDraft,discard,records,isChecking,refusal){
  const {$}=ctx,ko=document.documentElement.lang==='ko',word=(en,kr)=>ko?kr:en;
  stopPull?.();pullContext=null;mesh.documentChanged(doc);mesh.observe(reply);heat.documentChanged(doc);editor=null;
  const tree=$('tree'),inspector=$('inspector'),host=$('canvas');
  tree.replaceChildren();inspector.replaceChildren();host.replaceChildren();
  if(sketching.open&&!doc.commands.some(c=>c.op==='sketch'&&c.id===sketching.open))Object.assign(sketching,{open:null,pending:[],selected:null});
  // a sketch this panel has never shown (a new sketch) opens by itself; one restored by Undo does not
  const ids=doc.commands.filter(c=>c.op==='sketch').map(c=>c.id),fresh=knownSketches&&ids.filter(id=>!knownSketches.has(id));
  if(reply){if(fresh?.length)Object.assign(sketching,{open:fresh.at(-1),pending:[],selected:null});knownSketches=new Set([...(knownSketches??[]),...ids]);}
  const openSketch=id=>{Object.assign(sketching,{open:sketching.open===id?null:id,pending:[],selected:null});facePick=null;ctx.render();};
  const startFacePick=offset=>{
   if(facePick){facePick=null;ctx.render();return;}
   facePick={pick(i){
    const ref=reply.display?.faces?.[i]?.names?.[0]??null;
    const entry=replyFaces(reply).find(f=>f.reference&&f.reference===ref)??{reference:ref},refused=faceHostRefusal(doc,entry,reply);
    if(refused){const t=cadRefusal(refused,doc);if(pickNote)cadText(pickNote,t);return;}
    facePick=null;sketching.open=null;
    try{apply(ops.addSketch(doc,{onFace:entry.reference,offset:offset()}),treeLabels.addSketch(entry.reference));}
    catch(e){const t=cadRefusal({code:e.code,params:e.params},doc);if(pickNote){if(t)cadText(pickNote,t);else pickNote.textContent=e.message;}}
   }};
   ctx.render();
  };
  // a feature edit that removes body entries returns them through the physics notice (section 7);
  // Studio names them with the history entry, not as a refusal
  const treeApply=(next,label)=>{
   const said=physics?.cadOperationNotice?.(next),removed=said?.bodies;
   // version 16 section 18.1: the studies that lost bodies, and those that now take every body, said in words
   const parts=[removed?.length?cadRemovedNotice(removed,doc):null,cadStudyBodiesNotice(said?.studies)].filter(Boolean);
   const notice=parts.length?{en:parts.map(t=>t.en).join(' '),ko:parts.map(t=>t.ko).join(' ')}:null;
   physicsNotice=notice?{notice,doc:next}:null;apply(next,label);
  };
  // version 8 (cad_document_v8.md section 10): a candidate is previewed by its replay, and nothing is
  // recorded until Apply, which records the same candidate through the one edit path
  if(shapeState.preview&&shapeState.preview.base!==doc)shapeState.preview=null;
  // a defeature to preview with another keep list, as an add or as an edit of the one in the base; null if refused
  const withKeep=(base,c,keep)=>{if(!c||!ops)return null;
   // the walk of batch 13: an edit previewed again with groups kept keeps its edited sizes too (they were dropped, and
   // the preview then showed the recorded sizes as if they were the ones typed)
   try{const was=base.commands.find(y=>y.id===c.id);if(!was)return ops.addFeature(base,{...c,keep});
    const edited=Object.fromEntries(Object.entries(c).filter(([k,v])=>k!=='keep'&&JSON.stringify(v)!==JSON.stringify(was[k])));
    return ops.editFeature(base,c.id,{...edited,keep});}catch(e){return null;}};
  const showPreview=(candidate,label,kept=null)=>{
   const shown={base:doc,doc:candidate,label,kept};shapeState.preview=shown;ctx.render();
   previewCandidate(ctx.request,candidate,{current:()=>shapeState.preview===shown}).then(out=>{
    if(out.status==='stale')return;
    if(out.status==='shown')shown.reply=out.reply;else shown.refusal={code:out.code,params:out.params,path:out.path,refused:out.refused};
    // the walk of batch 13: the groups the kernel could not remove, so that the survey stops saying they would be
    if(shown.refusal?.code==='CAD_DEFEATURE'&&shown.refusal.params?.reason==='kernel')
     prepState.cannot=new Set([...(prepState.cannot??[]),...failedGroups(shown.refusal.params).refs]);
    // version 16 section 5.2, in one step: a defeature refused only for groups the kernel cannot remove, all of them
    // keepable, is previewed again at once with them kept (once; a second refusal is shown with its button)
    if(!kept&&shown.refusal){const one=oneStepKeep(shown),next=one&&withKeep(shown.base,changedPrepCommand(shown),one.keep);
     if(next){showPreview(next,label,one.rows);return;}}
    ctx.render();
   });
  };
  const applyPreview=()=>{const p=shapeState.preview;shapeState.preview=null;if(p)treeApply(p.doc,p.label);};
  const preview=shapeState.preview;
  mountFeatureTree(tree,doc,reply,{word,apply:treeApply,ops,openSketch,selected:sketching.open,refusal,startFacePick:ops?startFacePick:null,facePick:!!facePick,preview:doc.version>=8?showPreview:null,previewed:shapeState.preview?.doc??null});
  if(reply)unitSelect(inspector,doc,drafts,apply,word);
  if(sketching.open)mountSketcher(host,doc,reply,sketching.open,{word,apply,state:sketching});
  else if(reply?.display){
   const surface=mesh.render(inspector,ctx,doc,drafts,word,selectFaces(ctx)),display=surface||(preview?.reply?.display??reply.display);
   if(surface)meshViewer??=new MeshView3D(document.createElement('canvas'),controls);
   else if(!viewer){
    viewer=new View3D(document.createElement('canvas'),controls);
    stopPull=bindProjectedPull(viewer,()=>pullContext&&!pullContext.drafts.size?pullContext:null,(c,picked,event,v)=>c.document.version>=5?cadPull5(c,picked,event,v):cadPull(c,picked),
     text=>{if(pullNote)pullNote.textContent=text;},(next,label)=>pullContext?.apply(next,label??null),word('Face edit cancelled.','면 편집을 취소했습니다.'));
   }
   const target=surface?meshViewer:viewer,canvas=target.canvas;
   canvas.id='cad-canvas';canvas.tabIndex=0;canvas.dataset.surface=surface?'mesh':'cad';
   canvas.setAttribute('aria-label',surface?word('Tetrahedral mesh surface','사면체 메시 경계면'):word('CAD solid','CAD 입체'));host.append(canvas);
   if(target!==activeViewer||target.view!==display){
    if(activeViewer && target!==activeViewer)target.cam=structuredClone(activeViewer.cam);
    target.load(display,{keep:!!activeViewer});activeViewer=target;
   }else target.render();
   modelBodies(host,target,display,word,ctx,doc);
   pickNote=document.createElement('p');pickNote.id='cad-face-pick-note';pickNote.setAttribute('role','status');
   if(facePick){
    pickNote.textContent=word('Click a planar face to sketch on. Esc cancels.','스케치할 평면 면을 클릭하세요. Esc로 취소합니다.');
    canvas.onkeydown=e=>{if(e.key==='Escape'&&facePick){e.preventDefault();facePick=null;ctx.render();}};
   }else canvas.onkeydown=null;
   host.insertBefore(pickNote,canvas);
   if(!surface){
    const toggle=document.createElement('button');toggle.type='button';toggle.id='cad-pull-mode';
    toggle.textContent=word('Push/pull face','면 밀기/당기기');toggle.setAttribute('aria-pressed',String(pullEnabled));
    toggle.onclick=()=>{pullEnabled=!pullEnabled;ctx.render();};host.insertBefore(toggle,canvas);
    canvas.classList.toggle('pull-mode',pullEnabled);
    if(pullEnabled){
     if(!isChecking())pullContext={document:doc,reply,word,apply,drafts,ops};
     pullNote=document.createElement('p');pullNote.id='cad-pull-note';pullNote.setAttribute('role','status');
     pullNote.textContent=doc.version>=7
      ?word('Drag an end cap or a rectangle side to change its dimension, or an imported face, a round, a bevel or an offset face to offset it (Alt: any face), in 0.1 mm steps. Esc cancels.',
       '끝면이나 직사각형 옆면을 끌면 치수가, 가져온 면·필렛·모따기·오프셋한 면을 끌면 오프셋이 0.1 mm 단위로 바뀝니다(Alt: 아무 면). Esc로 취소합니다.')
      :word('Drag an end cap or a rectangle side in 0.1 mm steps. Esc cancels.','끝면이나 직사각형 옆면을 끌어 0.1 mm 단위로 조절합니다. Esc로 취소합니다.');host.insertBefore(pullNote,canvas);
    }
   }
   if(preview&&!surface){
    // the bar of a preview: what it shows, Apply and Cancel; a refused candidate is worded here
    const bar=document.createElement('p');bar.id='cad-preview-bar';bar.setAttribute('role','status');
    const text=document.createElement('span');text.id='cad-preview-text';
    if(preview.refusal){const t=cadRefusal(preview.refusal,preview.doc);if(t)cadText(text,t);else text.textContent=preview.refusal.refused??'';bar.dataset.state='refused';}
    else if(preview.reply){const l=preview.label;cadText(text,{en:`Preview of ${l.en}: not recorded until Apply.`,ko:`${l.ko} 미리보기: 적용하기 전에는 기록하지 않습니다.`});bar.dataset.state='shown';}
    else{text.textContent=word('Previewing…','미리보는 중…');bar.dataset.state='pending';}
    // version 16 sections 5 and 6: a clean-up or region feature shows its measures, groups or report, and a large change
    // waits for the user's confirmation before Apply
    // the defeature this preview adds or changes, previewed again with another keep list (as an add or as an edit)
    const keepFailed=keep=>{const next=withKeep(preview.base,changedPrepCommand(preview),keep);if(next)showPreview(next,preview.label,[]);};
    const prep=prepPreviewDetails(preview,reply,word,{
     onKeep:keepFailed,
     onConfirm:checked=>{preview.confirmed=checked;ctx.render();}});
    const ok=document.createElement('button');ok.type='button';ok.id='cad-preview-apply';ok.textContent=word('Apply','적용');ok.disabled=!preview.reply||(prep.needsConfirm&&!preview.confirmed)||prep.unchanged===true;ok.onclick=applyPreview;
    // the walk of batch 13: a preview with nothing to apply is closed, not cancelled; its Apply is not offered
    ok.hidden=prep.unchanged===true;
    const no=document.createElement('button');no.type='button';no.id='cad-preview-cancel';no.textContent=prep.unchanged===true?word('Close','닫기'):word('Cancel','취소');no.onclick=()=>{shapeState.preview=null;ctx.render();};
    bar.append(text,' ',ok,' ',no);host.insertBefore(bar,canvas);
    if(prep.node)host.insertBefore(prep.node,canvas);
    // version 16 section 5.2: a defeature the kernel refused for some groups offers to keep them and preview again
    const failed=failedGroupsDetails(preview,word,{onKeep:keepFailed})??keptGroupsNote(preview,word,{unchanged:prep.unchanged===true});
    if(failed)host.insertBefore(failed,canvas);
    // stage 14: a change that removes conditions' faces offers to select them, or to take them out and apply
    const gone=preview.refusal?unresolvedOf(preview.refusal,preview.doc):null;
    if(gone)host.insertBefore(unresolvedActions(gone,preview.doc,{word,select:selectFaces(ctx),label:preview.label,
     apply:(next,label)=>{shapeState.preview=null;treeApply(next,label);}}),canvas);
   }
   // version 8: while a preview is shown, the measures are the preview's
   const measured=(preview?.reply&&!surface)?preview.reply:reply;
   if(measured.bodies?.length){
    // protocol 4: faces and volume summed over the bodies (contract section 7)
    const metrics=document.createElement('p');metrics.id='cad-measure';
    const m={faces:measured.bodies.reduce((n,b)=>n+b.measure.faces,0),volume:measured.bodies.reduce((v,b)=>v+b.measure.volume,0)};
    metrics.textContent=(measured!==reply?word('Preview: ','미리보기: '):'')+word('Faces','면')+' '+m.faces+' · '+word('Volume','부피')+' '+m.volume.toLocaleString(ko?'ko-KR':'en-US',{maximumSignificantDigits:12})+' mm³';
    if(measured!==reply)metrics.dataset.preview='true';
    host.insertBefore(metrics,host.firstChild);
   }
   editor=mountBoundaryEditor(inspector,host,target,doc,reply,selection,{word,apply,drafts,onDraft,discard});
   if(doc.version>=7&&!surface){
    // fillets, chamfers and face edits (cad_document_v7.md sections 6 and 7); Esc ends edge picking
    const note=t=>{const p=inspector.querySelector('#cad-edge-note');if(p)cadText(p,t);};
    const run=(make,label)=>{let next;try{next=make();}catch(e){const t=cadRefusal({code:e.code,params:e.params,path:e.path},doc);note(t??{en:e.message,ko:e.message});return false;}apply(next,label);return true;};
    mountEdgeEditor(inspector,doc,target,edgeState,{word,run,ops,selection,label:treeLabels.addFeature,say:note});
    if(!canvas.dataset.edgeEscape){canvas.dataset.edgeEscape='1';canvas.addEventListener('keydown',e=>{if(e.key==='Escape'&&edgeState.picking){e.preventDefault();edgeState.picking=false;target.edgePick=null;ctx.render();}});}
   }else target.edgePick=null;
   if(doc.version>=8&&!surface){
    mountShapeEditor(inspector,doc,shapeState,{word,ops,selection,label:treeLabels.addFeature,preview:showPreview,apply:(next,label)=>{shapeState.preview=null;treeApply(next,label);}});
    // version 16 section 5.2: the body's holes, fillets and chamfers come from a replay with defeature_survey, and
    // the groups the sizes would remove are lit in the view
    if(doc.version>=16){const prep=mountPrepEditor(inspector,doc,prepState,{word,ops,label:treeLabels.addFeature,preview:showPreview,meshSize:mesh.sizeMm,reply,
     survey:(d,body)=>ctx.request('/api/model3d/cad/replay',{doc:d,defeature_survey:body}),mark:preview?null:faces=>target.mark?.(faces)});
     mesh.follow(prep?.followMeshSize??null);}
    if(doc.version>=9)mountSweepEditor(inspector,doc,sweepState,{word,ops,selection,label:treeLabels.addFeature,preview:showPreview,apply:(next,label)=>{shapeState.preview=null;treeApply(next,label);}});
    // the faces of a previewed pattern's copies, shell's inner walls, or sweep or loft are lit
    const made=preview?.reply&&changedShape(preview.base,preview.doc);
    if(made&&['pattern','shell','sweep','loft'].includes(made.op))target.mark?.(previewFaces(preview.doc,preview.reply,made.id));
   }
  }
  if(doc.version>=6&&reply){
   // stage 7c section 1.5: the contact rows of the last STEP file replacement, flagged rows first
   mountContactRows(inspector,doc,{word,apply,setState:physics?.setInterfaceState});
   mountStepFiles(inspector,doc,{word,apply,ops,refusal:(e,d)=>cadRefusal({code:e.code,params:e.params,path:e.path},d)??{en:String(e.message??e),ko:String(e.message??e)},request:ctx.request,notice:physics?.cadOperationNotice?.(doc)??null});
   // the notice of a physics edit shows while its document is the current one
   const shownNotice=physicsNotice&&JSON.stringify(physicsNotice.doc)===JSON.stringify(doc)?physicsNotice.notice:null;
   mountPhysicsPanels(inspector,doc,reply,{word,apply,ops:physics,state:physicsState,records,settings:withHeatOrder(mesh.settings(),heat.order()),amounts:r=>ctx.request('/api/model3d/cad/amounts',{record:r}),count:b=>ctx.request('/api/model3d/cad/count',b),
    notice:shownNotice,onNotice:(notice,next)=>{physicsNotice=notice?{notice,doc:next}:null;},selection,
    // version 12: a sweep point run as an ordinary run of the sweep's study, at the mesh settings shown
    runPoint:(pointDoc,study)=>{if(heat.runPoint(ctx,pointDoc,study,records,mesh.settings()))ctx.render();},
    runFresh:study=>{if(heat.runFresh(ctx,doc,study,records,mesh.settings()))ctx.render();},running:heat.running,render:()=>ctx.render()});
  }
  // version 10 (cad_document_v10.md section 5): the studies, edited as the model is; a run names one
  // version 11: the touching pairs set as separated, which a structural study warns about
  const separated=doc.version>=11?pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='separated').map(r=>r.bodies):[];
  const bonded=doc.version>=11?pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='bonded').map(r=>r.bodies):[];
  // version 17 section 11.4: the pairs in contact, said before a run of each study kind and of the steady heat
  const contact=pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='contact').map(r=>r.bodies);
  looking(onLook=>{if(doc.version>=10&&reply)mountStudiesPanel(inspector,doc,studyState,{word,ops:physics?.addStudy?physics:null,apply,separated,bonded,contact,run:mesh.settings(),onSelect:()=>ctx.render(),meshStats:mesh.stats(),reply,onLook});});
  if((reply?.display)||records.length)heat.render(inspector,host,ctx,doc,records,!!reply?.display,drafts,mesh.sizeMm,word,isChecking,mesh.settings,studyState,selectFaces(ctx),firstOrderEdit(ctx,doc,apply),mesh.stats(),firstOrderDefault(ctx,apply),
   reply?pairRows(doc,reply).filter(r=>r.touching&&!r.unknown&&r.state==='contact').map(r=>r.bodies):[]);
  if(isChecking())for(const control of [...inspector.querySelectorAll('button,input,select'),...tree.querySelectorAll('button,input,select')])control.disabled=true;
  if(isChecking())rebuildingLine(inspector,word);
  const box=$('mp-messages');box.hidden=false;box.dataset.m3State=reply?'checked':'pending';
  const text=refusal?.code?refusedEditText(refusal.label,cadRefusal(refusal,refusal.doc??doc)):null;
  if(text)cadText(box,text);else{box.removeAttribute('data-cad-ko');box.textContent=message||'';}
  // stage 14: an edit refused for the conditions' faces it removes offers to select them, or to take them out and apply
  const gone=refusal?.doc?unresolvedOf(refusal,refusal.doc):null;
  if(gone)box.append(unresolvedActions(gone,refusal.doc,{word,select:selectFaces(ctx),label:refusal.label,apply}));
  $('sequence').textContent=word('Sketch → Feature','스케치 → 형상');
  $('breadcrumb').textContent=doc.name;
  $('solver-log').hidden=true;$('workflow').hidden=true;
  if(ctx.ui.page==='Applications'){ctx.applications(host);}
 }
 return {render,reset};
}
