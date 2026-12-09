// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of the feature tree (docs/packages/simcase/cad_document_v5.md section 9):
// add a sketch or a feature, edit a feature's parameters, move a command and delete a feature with
// its sketch. Each operation maps one valid version 6 document to another and leaves its input
// unchanged, or throws a CadDocumentError with a code, a JSON pointer and, where the contract names
// them, params. A feature edit keeps the body entries and interfaces consistent in the same step
// (cad_document_v6.md section 7); what it removed is returned with its document by
// cadOperationNotice. The replay, the change record and the history are composed by the caller, as
// for dimension edits.
import {allocateIds,reserveIds,validateCadDocument,referenceFeature,CadDocumentError,CAD_DOCUMENT_VERSION} from './workspace-cad-schema.mjs';
import {keepBodiesConsistent,noteRemovals} from './workspace-cad-physics.mjs';

/** ID prefixes of the commands (contract sections 2 and 6 of versions 4 and 5). */
export const CAD_COMMAND_PREFIXES=Object.freeze({sketch:'sketch',extrude:'extrude',revolve:'revolve',hole:'hole',boolean:'boolean',split_side:'split'});
/** The parameters that editing a feature may change, by command (section 9). */
export const CAD_FEATURE_PARAMETERS=Object.freeze({
 extrude:Object.freeze(['depth','flip','operation','body']),
 revolve:Object.freeze(['angle','flip','operation','axis','body']),
 hole:Object.freeze(['diameter','depth','body']),
 boolean:Object.freeze(['operation','tools','body'])});

const createsBody=c=>(c.op==='extrude'||c.op==='revolve')&&c.operation==='new';
/** The entity IDs that a command defines (version 5 section 2). */
const definedIds=c=>c.op==='sketch'?[c.id,...['points','lines','arcs','circles','constraints'].flatMap(k=>(c[k]??[]).map(x=>x.id))]
 :c.op==='split_side'?[c.id,...(c.children??[])]:[c.id,...(createsBody(c)?[c.body]:[])];
const isFeature=c=>Object.hasOwn(CAD_FEATURE_PARAMETERS,c.op);

/** `after`, a feature edit of `before`, with consistent body entries and interfaces, checked. */
function checked(before,after,rename=null){
 const {doc,removed}=keepBodiesConsistent(before,after,rename);
 return noteRemovals(validateCadDocument(doc),removed);
}

function find(doc,id){
 const index=doc.commands.findIndex(c=>c.id===id);
 if(index<0)throw new CadDocumentError('CAD_ID_UNKNOWN','',`No CAD command ${JSON.stringify(id)}.`,{command:id});
 return index;
}

/** Append commands as they are and check the result; a refusal points into the new document. */
export function addCommands(doc,commands){
 const next=reserveIds(doc,commands.flatMap(definedIds));
 return checked(doc,{...next,commands:[...doc.commands,...structuredClone(commands)]});
}

/**
 * Add a workplane (section 4): explicit {origin, x_axis, normal} or on a face {on_face, offset}.
 * Its ID comes from next_id (prefix wp) unless `plane.id` gives one. Returns {doc, id}.
 */
export function addWorkplane(doc,plane){
 let next=reserveIds(doc,[plane.id]),id=plane.id;
 if(id===undefined){const made=allocateIds(next,['wp']);next=made.doc;id=made.ids[0];}
 const {id:_,...rest}=structuredClone(plane);
 const w=Object.hasOwn(rest,'on_face')?{id,on_face:rest.on_face,offset:rest.offset??0,...rest}:{id,...rest};
 return {doc:validateCadDocument({...next,workplanes:[...next.workplanes,w]}),id};
}

/**
 * Append a sketch (section 5). Its ID comes from next_id; so do the IDs of points, curves and
 * constraints given without one (prefixes p, l, arc, circle, k), in that order. With `on_face`, a
 * face-attached workplane (offset default 0) is made first and the sketch lies on it. `id` and
 * `workplane` give the sketch's and that workplane's IDs instead of taking them from next_id.
 * Returns {doc, id, workplane?}.
 */
export function addSketch(doc,{id:given,workplane:wpId,plane='XY',on_face,offset=0,points=[],lines=[],arcs=[],circles=[],constraints=[]}={}){
 let next={...doc},workplane;
 const take=prefix=>{const made=allocateIds(next,[prefix]);next=made.doc;return made.ids[0];};
 // an ID given is reserved where it comes, so a later one from next_id cannot repeat it
 const keep=id=>{next=reserveIds(next,[id]);return id;};
 if(on_face!==undefined){workplane=wpId===undefined?take('wp'):keep(wpId);next.workplanes=[...next.workplanes,{id:workplane,on_face,offset}];plane=workplane;}
 const id=given===undefined?take('sketch'):keep(given);
 const named=(list,prefix)=>list.map(x=>x.id===undefined?{id:take(prefix),...structuredClone(x)}:(keep(x.id),structuredClone(x)));
 const sketch={op:'sketch',id,plane,points:named(points,'p'),lines:named(lines,'l'),arcs:named(arcs,'arc'),
  circles:named(circles,'circle'),constraints:named(constraints,'k')};
 const out=validateCadDocument({...next,commands:[...next.commands,sketch]});
 return workplane===undefined?{doc:out,id}:{doc:out,id,workplane};
}

/**
 * Append a feature (section 6). Its ID comes from next_id with the prefix of its `op`, and so does
 * the body of an extrusion or revolve with operation new that names none, and the two children of
 * a side split that names none (as the side split of version 4 does). An extrusion or revolve
 * without `operation` or `flip` is new and not flipped. Keys are written in the order of section 1.
 * Returns {doc, id}.
 */
export function addFeature(doc,feature){
 if(!isFeature(feature)&&feature?.op!=='split_side')
  throw new CadDocumentError('CAD_SCHEMA','',`Unknown CAD feature ${JSON.stringify(feature?.op)}.`);
 const f=structuredClone(feature);
 if(f.op==='extrude'||f.op==='revolve'){f.operation??='new';f.flip??=false;}
 let next={...doc};
 const take=prefix=>{const made=allocateIds(next,[prefix]);next=made.doc;return made.ids[0];};
 const keep=id=>{next=reserveIds(next,[id]);return id;};
 const id=f.id===undefined?take(CAD_COMMAND_PREFIXES[f.op]):keep(f.id);
 if(createsBody(f))f.body=f.body===undefined?take('body'):keep(f.body);
 if(f.op==='split_side')f.children=f.children===undefined?[take('part'),take('part')]:f.children.map(keep);
 const order={extrude:['sketch','body','operation','depth','flip'],revolve:['sketch','body','operation','axis','angle','flip'],
  hole:['sketch','body','diameter','depth'],boolean:['body','operation','tools'],split_side:['line','children']}[f.op];
 const command={op:f.op,id};
 for(const key of order)if(Object.hasOwn(f,key))command[key]=f[key];
 for(const key of Object.keys(f))if(!Object.hasOwn(command,key))command[key]=f[key];  // refused by the reader
 return {doc:checked(doc,{...next,commands:[...next.commands,command]}),id};
}

/**
 * Change parameters of a feature (section 9): `set` maps a parameter of CAD_FEATURE_PARAMETERS to
 * its new value. Any other key is CAD_SCHEMA at its path.
 */
export function editFeature(doc,id,set){
 const index=find(doc,id),command=doc.commands[index],path='/commands/'+index;
 if(!isFeature(command))throw new CadDocumentError('CAD_SCHEMA',path,`${id} has no parameters to edit.`);
 for(const key of Object.keys(set))
  if(!CAD_FEATURE_PARAMETERS[command.op].includes(key))throw new CadDocumentError('CAD_SCHEMA',`${path}/${key}`,`A ${command.op} has no parameter ${JSON.stringify(key)}.`);
 const commands=[...doc.commands];
 commands[index]={...command,...structuredClone(set)};
 // a new feature that names another body renames the body in its entry and interfaces (version 6 section 7)
 const rename=createsBody(command)&&createsBody(commands[index])?{from:command.body,to:commands[index].body}:null;
 return checked(doc,{...doc,commands},rename);
}

/**
 * Move a command to position `to` of the resulting list (section 9). A command that would come
 * before an entity it refers to, or after the boolean that consumed a body it names, is refused by
 * the reader with CAD_FEATURE_ORDER at the path of the first such command.
 */
export function moveFeature(doc,id,to){
 const from=find(doc,id);
 if(!Number.isSafeInteger(to)||to<0||to>=doc.commands.length)
  throw new CadDocumentError('CAD_RANGE','/commands/'+from,`Position ${to} is outside the feature list.`);
 if(to===from)return doc;
 const commands=[...doc.commands],[command]=commands.splice(from,1);
 commands.splice(to,0,command);
 return checked(doc,{...doc,commands});
}

/**
 * The direct referrers of a command (section 9): the workplanes and then the commands, in document
 * order, that name the command, its sketch or an entity of that sketch, the body it creates, or a
 * face reference whose feature part is the command. The command and its own sketch are left out.
 */
export function featureDependents(doc,id){
 const index=find(doc,id),command=doc.commands[index];
 const sketch=command.op==='sketch'?command:doc.commands.find(c=>c.op==='sketch'&&c.id===command.sketch);
 const gone=new Set([command.id]);
 if(sketch){gone.add(sketch.id);for(const key of ['points','lines','arcs','circles','constraints'])for(const x of sketch[key])gone.add(x.id);}
 if(createsBody(command))gone.add(command.body);
 const out=[];
 for(const w of doc.workplanes)if(w.on_face!==undefined&&referenceFeature(w.on_face)===command.id)out.push(w.id);
 for(const c of doc.commands){
  if(c===command||c===sketch)continue;
  const names=[c.sketch,c.line,c.plane,...(c.op==='boolean'?[c.body,...c.tools]:[]),...(c.op==='sketch'||createsBody(c)?[]:[c.body])];
  if(names.some(n=>n!==undefined&&gone.has(n)))out.push(c.id);
 }
 return out;
}

/**
 * Delete a command and the sketch it uses (section 9). A command that a later command or a
 * workplane refers to is refused with CAD_FEATURE_IN_USE at its path, with params.dependents the
 * direct referrers (featureDependents); the user deletes from the end of the chain. Deleting a
 * sketch on its own is deleting it alone; a feature that uses it is its dependent.
 */
export function deleteFeature(doc,id){
 const index=find(doc,id),command=doc.commands[index],dependents=featureDependents(doc,id);
 if(dependents.length)throw new CadDocumentError('CAD_FEATURE_IN_USE','/commands/'+index,
  `${id} is still used by ${dependents.join(', ')}. Delete ${dependents.length>1?'them':'it'} first.`,{dependents});
 const removed=new Set([command.id]);
 if(command.op!=='sketch'&&command.sketch!==undefined)removed.add(command.sketch);
 return checked(doc,{...doc,commands:doc.commands.filter(c=>!removed.has(c.id))});
}

/**
 * The document `target` rebuilt from a blank one, one add operation per workplane, sketch and
 * feature, in its command order (the corpus's build_from_blank). An ID is taken from next_id where
 * the target's ID is the one next_id gives at that point, and passed as written otherwise (which
 * moves next_id past it, as every add does), so later steps that name the target's entities find
 * them. Name and unit are the target's.
 */
export function rebuildFromBlank(target){
 let doc={format:'openphysics-cad',version:CAD_DOCUMENT_VERSION,name:target.name,unit:target.unit,next_id:1,workplanes:[],commands:[],
  materials:[],bodies:[],interfaces:[],conditions:[]};
 let n=doc.next_id;
 // the ID as written, or undefined where next_id gives exactly it
 const suffix=id=>{const m=/(\d+)$/.exec(id),k=m?Number(m[1]):0;return k<Number.MAX_SAFE_INTEGER?k:0;};
 const take=(prefix,id)=>{if(id===`${prefix}${n}`){n++;return undefined;}n=Math.max(n,suffix(id)+1);return id;};
 const sync=()=>{n=doc.next_id;};
 for(const c of target.commands){
  sync();
  if(c.op==='sketch'){
   const w=target.workplanes.find(x=>x.id===c.plane),fresh=w&&!doc.workplanes.some(x=>x.id===w.id);
   const args={};
   if(fresh&&Object.hasOwn(w,'on_face')){args.workplane=take('wp',w.id);args.on_face=w.on_face;args.offset=w.offset;}
   else{
    if(fresh){doc=addWorkplane(doc,{...w,id:take('wp',w.id)}).doc;sync();}
    args.plane=c.plane;
   }
   args.id=take('sketch',c.id);
   const prefixes={points:'p',lines:'l',arcs:'arc',circles:'circle',constraints:'k'};
   for(const [key,prefix] of Object.entries(prefixes))
    args[key]=c[key].map(x=>{const id=take(prefix,x.id);const {id:_,...rest}=x;return id===undefined?rest:{id,...rest};});
   doc=addSketch(doc,args).doc;
  }else{
   const f={...c,id:take(CAD_COMMAND_PREFIXES[c.op],c.id)};
   if(createsBody(c))f.body=take('body',c.body);
   if(c.op==='split_side'&&c.children[0]===`part${n}`&&c.children[1]===`part${n+1}`){n+=2;delete f.children;}
   for(const key of Object.keys(f))if(f[key]===undefined)delete f[key];
   doc=addFeature(doc,f).doc;
  }
 }
 // workplanes that no sketch lies on are added last
 for(const w of target.workplanes)if(!doc.workplanes.some(x=>x.id===w.id))doc=addWorkplane(doc,w).doc;
 // the version 6 physics lists are not features: they are carried over as written
 if(target.materials?.length||target.bodies?.length||target.interfaces?.length){
  doc=reserveIds(doc,(target.materials??[]).map(m=>m.id));
  doc=validateCadDocument({...doc,materials:structuredClone(target.materials??[]),bodies:structuredClone(target.bodies??[]),
   interfaces:structuredClone(target.interfaces??[])});
 }
 return doc;
}

/**
 * Edit a sketch in one operation (section 9): `plane` moves it to another plane or workplane;
 * `add_points`, `add_lines`, `add_arcs`, `add_circles` and `add_constraints` append entities, each
 * taking an ID from next_id when it has none (p, l, arc, circle, k); `remove` deletes entities of
 * the sketch by ID, with the constraints that name them. The result is checked by the reader. An
 * unknown key, or a value of the wrong type, is CAD_SCHEMA at the sketch's path with params.key, so
 * an edit is never silently dropped.
 */
export const CAD_SKETCH_EDIT_KEYS=Object.freeze(['plane','remove','add_points','add_lines','add_arcs','add_circles','add_constraints']);
export function editSketch(doc,id,edit={}){
 const index=find(doc,id),path='/commands/'+index;
 if(doc.commands[index].op!=='sketch')throw new CadDocumentError('CAD_SCHEMA',path,`${id} is not a sketch.`);
 for(const [key,value] of Object.entries(edit)){
  if(!CAD_SKETCH_EDIT_KEYS.includes(key))throw new CadDocumentError('CAD_SCHEMA',path,`A sketch edit has no ${JSON.stringify(key)}.`,{key});
  if(key==='plane'?typeof value!=='string':!Array.isArray(value))
   throw new CadDocumentError('CAD_SCHEMA',path,`A sketch edit's ${JSON.stringify(key)} has the wrong type.`,{key});
 }
 const {plane,remove=[],add_points=[],add_lines=[],add_arcs=[],add_circles=[],add_constraints=[]}=edit;
 let next={...doc};
 const take=prefix=>{const made=allocateIds(next,[prefix]);next=made.doc;return made.ids[0];};
 const named=(list,prefix)=>list.map(x=>x.id===undefined?{id:take(prefix),...structuredClone(x)}:(next=reserveIds(next,[x.id]),structuredClone(x)));
 const sketch=structuredClone(doc.commands[index]),gone=new Set(remove);
 const names=r=>[r.point,r.line,r.curve,r.from,r.to,...(r.points??[]),...(r.lines??[]),...(r.curves??[])];
 for(const key of ['points','lines','arcs','circles'])sketch[key]=sketch[key].filter(x=>!gone.has(x.id));
 sketch.constraints=sketch.constraints.filter(r=>!gone.has(r.id)&&!names(r).some(n=>gone.has(n)));
 if(plane!==undefined)sketch.plane=plane;
 sketch.points.push(...named(add_points,'p'));sketch.lines.push(...named(add_lines,'l'));
 sketch.arcs.push(...named(add_arcs,'arc'));sketch.circles.push(...named(add_circles,'circle'));
 sketch.constraints.push(...named(add_constraints,'k'));
 const commands=[...next.commands];commands[index]=sketch;
 return validateCadDocument({...next,commands});
}
