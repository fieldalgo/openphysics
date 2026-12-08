// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The feature tree of a version 5 CAD document (cad_document_v5.md section 9): `commands` in order,
// each sketch shown under the feature that uses it, with the editing operations of the tree (new
// sketch, add, edit, move and delete a feature, edit dimensions). Each operation is one history
// entry with an English and a Korean label. A refused operation records nothing; the panel keeps the
// last valid model and names the command or workplane by the refusal's path.
//
// The document side of the operations belongs to the feature list (track A,
// workspace-cad-features.mjs). Until it lands, TREE_OPERATIONS holds plain stand-ins with the
// contract's shapes; the ordering and in-use checks are left to the replay. The panel passes the
// operations in, so the stand-ins are replaced in one place.
import {allocateIds} from './workspace-cad-schema.mjs';
import {CadRefusal,applyChangeRecord} from './workspace-cad-selection.mjs';
import {changeRecord} from './workspace-cad-changes.mjs';
import {cadLabel} from './workspace-cad-history.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';

export const FEATURE_OPS=Object.freeze(['extrude','revolve','hole','boolean','split_side']);
/** Editable parameters of each feature (section 9 "edit a feature"). */
export const FEATURE_PARAMETERS=Object.freeze({
 extrude:['depth','operation','flip','body'],revolve:['angle','axis','operation','flip','body'],
 hole:['diameter','depth','body'],boolean:['operation','tools','body']});
const OPERATIONS={extrude:['new','join','cut','intersect'],revolve:['new','join','cut','intersect'],boolean:['union','cut','intersect']};

/**
 * The tree rows in document order: a feature with the sketch it uses (`sketch`), or a sketch no
 * feature uses yet (an open sketch, kind 'sketch'). [{kind, command, index, sketch, sketchIndex}].
 */
export function featureTree(doc){
 const used=new Map();
 doc.commands.forEach(c=>{if(c.op!=='sketch'&&c.sketch)used.set(c.sketch,c.id);});
 const rows=[];
 doc.commands.forEach((command,index)=>{
  if(command.op==='sketch'){
   if(!used.has(command.id))rows.push({kind:'sketch',command,index,sketch:null,sketchIndex:null});
   return;
  }
  const sketchIndex=command.sketch?doc.commands.findIndex(c=>c.op==='sketch'&&c.id===command.sketch):-1;
  rows.push({kind:command.op,command,index,sketch:sketchIndex>=0?doc.commands[sketchIndex]:null,sketchIndex:sketchIndex>=0?sketchIndex:null});
 });
 return rows;
}

/** The plane a sketch is on, for the tree: "XY", "wp4 on body3/extrude2/sketch1/end (+2 mm)". */
export function planeText(doc,plane){
 const w=(doc.workplanes??[]).find(x=>x.id===plane);
 if(!w)return plane;
 if(w.on_face)return `${w.id} on ${w.on_face}`+(w.offset?` (${w.offset>0?'+':''}${w.offset} ${doc.unit})`:'');
 return `${w.id} (explicit)`;
}

/** A feature's one-line summary: "extrude2 · new body3 · depth 6 mm". */
export function featureText(doc,c){
 const u=doc.unit;
 switch(c.op){
  case 'extrude':return `${c.id} · ${c.operation??'new'} ${c.body} · depth ${c.depth} ${u}${c.flip?' · flipped':''}`;
  case 'revolve':return `${c.id} · ${c.operation} ${c.body} · ${c.angle}° about ${c.axis}${c.flip?' · flipped':''}`;
  case 'hole':return `${c.id} · ${c.body} · ⌀ ${c.diameter} ${u} · ${c.depth==='through'?'through':'depth '+c.depth+' '+u}`;
  case 'boolean':return `${c.id} · ${c.operation} ${c.body} with ${c.tools.join(', ')}`;
  case 'split_side':return `split ${c.line} into ${c.children.join(', ')}`;
  default:return c.id??c.op;
 }
}

const finish=(before,after)=>applyChangeRecord(before,after,changeRecord(before,after));
const index=(doc,id)=>{
 const i=doc.commands.findIndex(c=>c.id===id&&c.op!=='sketch');
 if(i<0)throw new CadRefusal('CAD_ID_UNKNOWN',`No feature ${id}.`,{feature:id});
 return i;
};

/** Stand-ins for track A's document operations (section 9), with the contract's shapes. */
export const TREE_OPERATIONS=Object.freeze({
 /** A new empty sketch on plane (built-in or workplane ID), or on a face with an offset (a new workplane). */
 addSketch(doc,{plane=null,onFace=null,offset=0}={}){
  const {doc:named,ids}=allocateIds(doc,onFace?['wp','sketch']:['sketch']);
  const next=structuredClone(named),sketchId=ids.at(-1);
  if(onFace)next.workplanes=[...next.workplanes,{id:ids[0],on_face:onFace,offset}];
  next.commands.push({op:'sketch',id:sketchId,plane:onFace?ids[0]:plane,points:[],lines:[],arcs:[],circles:[],constraints:[]});
  return next;
 },
 /** Append a feature: spec {op, sketch, operation, ...}; a new body takes a fresh ID. */
 addFeature(doc,spec){
  const fresh=spec.op!=='boolean'&&(spec.operation??'new')==='new'&&spec.op!=='hole';
  const {doc:named,ids}=allocateIds(doc,[spec.op,...(fresh?['body']:[])]);
  const command={op:spec.op,id:ids[0],...(spec.op==='boolean'?{}:{sketch:spec.sketch}),body:fresh?ids[1]:spec.body};
  if(spec.op==='extrude')Object.assign(command,{operation:spec.operation??'new',depth:spec.depth,flip:!!spec.flip});
  if(spec.op==='revolve')Object.assign(command,{operation:spec.operation??'new',axis:spec.axis,angle:spec.angle,flip:!!spec.flip});
  if(spec.op==='hole')Object.assign(command,{diameter:spec.diameter,depth:spec.depth});
  if(spec.op==='boolean')Object.assign(command,{operation:spec.operation,tools:[...spec.tools]});
  const next=structuredClone(named);next.commands.push(command);
  return next;
 },
 editFeature(doc,id,set){
  const i=index(doc,id),next=structuredClone(doc),allowed=FEATURE_PARAMETERS[next.commands[i].op]??[];
  for(const key of Object.keys(set))if(!allowed.includes(key))throw new CadRefusal('CAD_SCHEMA',`${key} is not a parameter of ${id}.`,{feature:id,key});
  Object.assign(next.commands[i],structuredClone(set));
  return finish(doc,next);
 },
 moveFeature(doc,id,to){
  const i=index(doc,id);
  if(!Number.isInteger(to)||to<0||to>=doc.commands.length)throw new CadRefusal('CAD_RANGE',`No position ${to}.`,{feature:id});
  const next=structuredClone(doc),[command]=next.commands.splice(i,1);next.commands.splice(to,0,command);
  return finish(doc,next);
 },
 deleteFeature(doc,id){
  const i=index(doc,id),command=doc.commands[i],next=structuredClone(doc);
  next.commands=next.commands.filter(c=>c.id!==id&&!(c.op==='sketch'&&c.id===command.sketch));
  return finish(doc,next);
 },
});

/** History labels of the tree operations, in both languages. */
export const treeLabels={
 addSketch:plane=>cadLabel(`New sketch on ${plane}`,`${plane}에 새 스케치`),
 addFeature:op=>cadLabel(`Add ${op}`,`${({extrude:'돌출',revolve:'회전',hole:'구멍',boolean:'불리언'})[op]??op} 추가`),
 edit:(id,keys)=>cadLabel(`Edit ${id} ${keys.join(', ')}`,`${id} ${keys.map(k=>({depth:'깊이',angle:'각도',flip:'방향',operation:'연산',diameter:'지름',axis:'축',tools:'도구',body:'바디'})[k]??k).join(', ')} 변경`),
 move:(id,up)=>cadLabel(`Move ${id} ${up?'up':'down'}`,`${id} ${up?'위로':'아래로'} 이동`),
 remove:id=>cadLabel(`Delete ${id}`,`${id} 삭제`),
};

/**
 * Mount the tree in `host`. options: word, apply(next, label), ops (TREE_OPERATIONS by default),
 * openSketch(id) (shows the sketcher), selected (the sketch shown), refusal ({code, params, path}
 * of the last refused operation, to mark its row), facePick (true while a face is being picked).
 */
export function mountFeatureTree(host,doc,reply,{word,apply,ops=TREE_OPERATIONS,openSketch,selected=null,refusal=null,startFacePick=null,facePick=false}){
 const root=document.createElement('div');root.className='cad-tree';root.id='cad-feature-tree';
 const list=document.createElement('ol');list.setAttribute('aria-label',word('Feature tree','형상 트리'));root.append(list);
 const note=document.createElement('p');note.setAttribute('role','status');note.id='cad-tree-note';
 const refusedIndex=Number(/^\/commands\/(\d+)/.exec(refusal?.path??'')?.[1]??NaN);
 const run=(make,label)=>{
  try{apply(make(),label);}
  catch(e){const text=cadRefusal({code:e.code,params:e.params,path:e.path},doc);if(text)cadText(note,text);else note.textContent=e.message;note.dataset.code=e.code??'';}
 };
 const rows=featureTree(doc);
 const featureRows=rows.filter(r=>r.kind!=='sketch');
 rows.forEach(row=>{
  const item=document.createElement('li');item.dataset.command=row.command.id??row.command.op;item.dataset.kind=row.kind;
  if(row.index===refusedIndex||row.sketchIndex===refusedIndex)item.dataset.refused=refusal.code;
  const title=document.createElement('span');title.translate=false;
  title.textContent=row.kind==='sketch'?`${row.command.id} · ${planeText(doc,row.command.plane)}`:featureText(doc,row.command);
  item.append(title);
  if(row.kind!=='sketch'&&row.kind!=='split_side'){
   const id=row.command.id,pos=featureRows.indexOf(row);
   const up=button(word('Up','위로'),word(`Move ${id} up`,`${id} 위로 이동`));
   const down=button(word('Down','아래로'),word(`Move ${id} down`,`${id} 아래로 이동`));
   const del=button(word('Delete','삭제'),word(`Delete ${id}`,`${id} 삭제`));
   up.disabled=pos===0;down.disabled=pos===featureRows.length-1;
   // a move swaps with the neighbouring feature; the sketch moves with its feature only when the user moves it
   up.onclick=()=>run(()=>ops.moveFeature(doc,id,featureRows[pos-1].index),treeLabels.move(id,true));
   down.onclick=()=>run(()=>ops.moveFeature(doc,id,featureRows[pos+1].index),treeLabels.move(id,false));
   del.onclick=()=>run(()=>ops.deleteFeature(doc,id),treeLabels.remove(id));
   item.append(' ',up,down,del,parameterForm(doc,row.command,{word,run,ops}));
  }
  const sketch=row.kind==='sketch'?row.command:row.sketch;
  if(sketch){
   const sub=document.createElement('ul'),leaf=document.createElement('li');
   if(row.kind!=='sketch'){const s=document.createElement('span');s.translate=false;s.textContent=`${sketch.id} · ${planeText(doc,sketch.plane)}`;leaf.append(s,' ');}
   const open=button(selected===sketch.id?word('Editing','편집 중'):word('Edit sketch','스케치 편집'),word(`Edit sketch ${sketch.id}`,`스케치 ${sketch.id} 편집`));
   open.setAttribute('aria-pressed',String(selected===sketch.id));open.dataset.sketch=sketch.id;
   open.onclick=()=>openSketch(sketch.id);leaf.append(open);
   if(row.kind==='sketch'){sub.append(leaf);item.append(sub,addFeatureForm(doc,sketch,{word,run,ops}));}
   else{sub.append(leaf);item.append(sub);}
  }
  list.append(item);
 });
 root.append(newSketchForm(doc,reply,{word,run,ops,startFacePick,facePick}),booleanForm(doc,{word,run,ops}),note);
 host.append(root);
 return root;
}

function button(text,label){
 const b=document.createElement('button');b.type='button';b.textContent=text;if(label)b.setAttribute('aria-label',label);return b;
}
function field(form,caption,input){
 const label=document.createElement('label');label.append(caption+' ',input);form.append(label);return input;
}
function numberInput(value){const i=document.createElement('input');i.type='number';i.step='any';i.required=true;if(value!==undefined)i.value=String(value);return i;}
function selectInput(options,value){const s=document.createElement('select');for(const o of options)s.add(new Option(o,o));if(value!==undefined)s.value=value;s.translate=false;return s;}

/** The parameters of one feature, edited as one operation on Apply. */
function parameterForm(doc,c,{word,run,ops}){
 const form=document.createElement('form');form.className='cad-feature-params';form.dataset.feature=c.id;
 const inputs={};
 const u=doc.unit;
 if(c.op==='extrude'||c.op==='hole'){
  if(c.op==='hole'&&c.depth==='through'){inputs.depth=field(form,word('Depth','깊이'),selectInput(['through'],'through'));}
  else inputs.depth=field(form,word(`Depth (${u})`,`깊이 (${u})`),numberInput(c.depth));
 }
 if(c.op==='hole')inputs.diameter=field(form,word(`Diameter (${u})`,`지름 (${u})`),numberInput(c.diameter));
 if(c.op==='revolve'){
  inputs.angle=field(form,word('Angle (°)','각도 (°)'),numberInput(c.angle));
  const sketch=doc.commands.find(s=>s.op==='sketch'&&s.id===c.sketch);
  inputs.axis=field(form,word('Axis','축'),selectInput(['x','y',...(sketch?.lines??[]).filter(l=>l.construction).map(l=>l.id)],c.axis));
 }
 if(OPERATIONS[c.op])inputs.operation=field(form,word('Operation','연산'),selectInput(OPERATIONS[c.op],c.operation));
 if('flip' in c){const box=document.createElement('input');box.type='checkbox';box.checked=!!c.flip;inputs.flip=field(form,word('Flip','반대 방향'),box);}
 const go=document.createElement('button');go.textContent=word('Apply','적용');form.append(go);
 form.onsubmit=e=>{e.preventDefault();
  const set={};
  for(const [key,input] of Object.entries(inputs)){
   const value=input.type==='checkbox'?input.checked:input.type==='number'?input.valueAsNumber:input.value;
   if(JSON.stringify(value)!==JSON.stringify(c[key]))set[key]=value;
  }
  if(Object.keys(set).length)run(()=>ops.editFeature(doc,c.id,set),treeLabels.edit(c.id,Object.keys(set)));
 };
 return form;
}

/** Add a feature on an open sketch: extrude, revolve or hole. */
function addFeatureForm(doc,sketch,{word,run,ops}){
 const form=document.createElement('form');form.className='cad-add-feature';form.dataset.sketch=sketch.id;
 const bodies=[...new Set(doc.commands.filter(c=>c.body).map(c=>c.body))];
 const hasCurves=(sketch.lines?.length||sketch.arcs?.length||sketch.circles?.length);
 const op=field(form,word('Feature','형상'),selectInput(hasCurves?['extrude','revolve']:['hole'],hasCurves?'extrude':'hole'));
 const operation=field(form,word('Operation','연산'),selectInput(['new','join','cut','intersect'],'new'));
 const body=field(form,word('Body','바디'),selectInput(bodies.length?bodies:['(new)'],bodies[0]??'(new)'));
 const depth=field(form,word(`Depth (${doc.unit})`,`깊이 (${doc.unit})`),numberInput());
 const angle=field(form,word('Angle (°)','각도 (°)'),numberInput(360));
 const axis=field(form,word('Axis','축'),selectInput(['x','y',...(sketch.lines??[]).filter(l=>l.construction).map(l=>l.id)],'y'));
 const diameter=field(form,word(`Diameter (${doc.unit})`,`지름 (${doc.unit})`),numberInput());
 const through=document.createElement('input');through.type='checkbox';field(form,word('Through','관통'),through);
 const sync=()=>{
  const k=op.value;
  for(const [input,show] of [[operation,k!=='hole'],[angle,k==='revolve'],[axis,k==='revolve'],[diameter,k==='hole'],[through,k==='hole'],
   [depth,k==='extrude'||(k==='hole'&&!through.checked)],[body,k==='hole'||operation.value!=='new']]){
   input.closest('label').hidden=!show;input.disabled=!show;
  }
 };
 op.onchange=operation.onchange=through.onchange=sync;sync();
 const go=document.createElement('button');go.textContent=word('Add feature','형상 추가');form.append(go);
 form.onsubmit=e=>{e.preventDefault();
  const spec={op:op.value,sketch:sketch.id,operation:operation.value,body:body.value};
  if(op.value==='extrude')spec.depth=depth.valueAsNumber;
  if(op.value==='revolve')Object.assign(spec,{angle:angle.valueAsNumber,axis:axis.value});
  if(op.value==='hole')Object.assign(spec,{diameter:diameter.valueAsNumber,depth:through.checked?'through':depth.valueAsNumber});
  run(()=>ops.addFeature(doc,spec),treeLabels.addFeature(op.value));
 };
 return form;
}

/** A new sketch: on a built-in plane or a workplane, or on a face picked in the 3D view. */
function newSketchForm(doc,reply,{word,run,ops,startFacePick,facePick}){
 const form=document.createElement('form');form.className='cad-new-sketch';form.id='cad-new-sketch';
 const legend=document.createElement('strong');legend.textContent=word('New sketch','새 스케치');form.append(legend,' ');
 const planes=['XY','YZ','ZX',...(doc.workplanes??[]).map(w=>w.id)];
 const plane=field(form,word('Plane','평면'),selectInput(planes,'XY'));plane.id='cad-new-sketch-plane';
 const go=document.createElement('button');go.textContent=word('Sketch on plane','평면에 스케치');form.append(go);
 form.onsubmit=e=>{e.preventDefault();run(()=>ops.addSketch(doc,{plane:plane.value}),treeLabels.addSketch(plane.value));};
 if(startFacePick){
  const offset=numberInput(0);offset.id='cad-face-offset';field(form,word(`Offset (${doc.unit})`,`간격 (${doc.unit})`),offset);
  const pick=button(facePick?word('Pick a face in the 3D view… (Esc cancels)','3D 보기에서 면을 고르세요… (Esc로 취소)'):word('Sketch on a face','면에 스케치'));
  pick.id='cad-face-sketch';pick.setAttribute('aria-pressed',String(facePick));
  pick.disabled=!reply;
  pick.onclick=()=>startFacePick(()=>offset.valueAsNumber||0);
  form.append(pick);
 }
 return form;
}

/** A boolean of one body with other bodies. */
function booleanForm(doc,{word,run,ops}){
 const bodies=[...new Set(doc.commands.filter(c=>c.body).map(c=>c.body))];
 const form=document.createElement('form');form.className='cad-boolean';form.id='cad-boolean';
 if(bodies.length<2){form.hidden=true;return form;}
 const body=field(form,word('Body','바디'),selectInput(bodies,bodies[0]));
 const operation=field(form,word('Operation','연산'),selectInput(OPERATIONS.boolean,'union'));
 const tool=field(form,word('Tool body','도구 바디'),selectInput(bodies,bodies[1]));
 const go=document.createElement('button');go.textContent=word('Combine bodies','바디 결합');form.append(go);
 form.onsubmit=e=>{e.preventDefault();run(()=>ops.addFeature(doc,{op:'boolean',body:body.value,operation:operation.value,tools:[tool.value]}),treeLabels.addFeature('boolean'));};
 return form;
}
