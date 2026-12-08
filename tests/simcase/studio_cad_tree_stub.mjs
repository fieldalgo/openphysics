// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A test stub of track A's feature list module (workspace-cad-features.mjs: addSketch and addFeature
// return {doc, id}; editFeature, moveFeature and deleteFeature return the document, without the
// change record), adapted by the tree's treeOperations like the real module. Not shipped: it skips
// A's validation, ordering and in-use checks.
const S='../../packages/simcase/src/simcase/studio/static/';
const {allocateIds}=await import(S+'workspace-cad-schema.mjs');
const {CadRefusal,applyChangeRecord}=await import(S+'workspace-cad-selection.mjs');
const {changeRecord}=await import(S+'workspace-cad-changes.mjs');
const {FEATURE_PARAMETERS,treeOperations}=await import(S+'workspace-cad-tree.mjs');
const index=(doc,id)=>{
 const i=doc.commands.findIndex(c=>c.id===id&&c.op!=='sketch');
 if(i<0)throw new CadRefusal('CAD_ID_UNKNOWN',`No feature ${id}.`,{feature:id});
 return i;
};

export const FEATURES=Object.freeze({
 /** A new empty sketch on plane (built-in or workplane ID), or on a face with an offset (a new workplane). */
 addSketch(doc,{plane='XY',on_face:onFace=null,offset=0}={}){
  const {doc:named,ids}=allocateIds(doc,onFace?['wp','sketch']:['sketch']);
  const next=structuredClone(named),sketchId=ids.at(-1);
  if(onFace)next.workplanes=[...next.workplanes,{id:ids[0],on_face:onFace,offset}];
  next.commands.push({op:'sketch',id:sketchId,plane:onFace?ids[0]:plane,points:[],lines:[],arcs:[],circles:[],constraints:[]});
  return {doc:next,id:sketchId};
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
  return {doc:next,id:ids[0]};
 },
 editFeature(doc,id,set){
  const i=index(doc,id),next=structuredClone(doc),allowed=FEATURE_PARAMETERS[next.commands[i].op]??[];
  for(const key of Object.keys(set))if(!allowed.includes(key))throw new CadRefusal('CAD_SCHEMA',`${key} is not a parameter of ${id}.`,{feature:id,key});
  Object.assign(next.commands[i],structuredClone(set));
  return next;
 },
 moveFeature(doc,id,to){
  const i=index(doc,id);
  if(!Number.isInteger(to)||to<0||to>=doc.commands.length)throw new CadRefusal('CAD_RANGE',`No position ${to}.`,{feature:id});
  const next=structuredClone(doc),[command]=next.commands.splice(i,1);next.commands.splice(to,0,command);
  return next;
 },
 deleteFeature(doc,id){
  const i=index(doc,id),command=doc.commands[i],next=structuredClone(doc);
  next.commands=next.commands.filter(c=>c.id!==id&&!(c.op==='sketch'&&c.id===command.sketch));
  return next;
 },
});

/** The stub through the tree's adapter, as the panel adapts the real module. */
export const TREE_OPERATIONS=treeOperations(FEATURES,{changeRecord,applyChangeRecord});
