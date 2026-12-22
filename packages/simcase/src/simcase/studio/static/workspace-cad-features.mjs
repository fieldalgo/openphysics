// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The document side of the feature tree (docs/packages/simcase/cad_document_v5.md section 9):
// add a sketch or a feature, edit a feature's parameters, move a command and delete a feature with
// its sketch. Each operation maps one valid version 7 document to another and leaves its input
// unchanged, or throws a CadDocumentError with a code, a JSON pointer and, where the contract names
// them, params. A feature edit keeps the body entries and interfaces consistent in the same step
// (cad_document_v6.md section 7); what it removed is returned with its document by
// cadOperationNotice. Version 7 (cad_document_v7.md sections 3-7) adds STEP imports with their files,
// fillets, chamfers and face edits, edge entries written by edgeEntry, body renames in face
// references, and the removal of a file that no import uses any more. Version 8 (cad_document_v8.md
// sections 3 and 4) adds shells, patterns and drafts, the features, faces and workplanes they name
// as dependencies, and the deletion of a workplane that nothing names. The replay, the change record
// and the history are composed by the caller, as for dimension edits.
import {allocateIds,cadSweepsNaming,reserveIds,validateCadDocument,referenceFeature,fileDigest,isFileText,CadDocumentError,CAD_DOCUMENT_VERSION,CAD_FILE_LIMIT,CAD_SURFACES_VERSION,cadCreatesBody,
 CAD_PATTERN_KEYS,CAD_OPTIONAL_KEYS,CAD_MARGIN_KEYS}
 from './workspace-cad-schema.mjs';
import {keepBodiesConsistent,noteRemovals,cadOperationNotice,markCadOperationNotice} from './workspace-cad-physics.mjs';

/** ID prefixes of the commands (section 2 of versions 4, 5, 7 and 8). */
export const CAD_COMMAND_PREFIXES=Object.freeze({sketch:'sketch',extrude:'extrude',revolve:'revolve',hole:'hole',boolean:'boolean',split_side:'split',
 import:'import',fillet:'fillet',chamfer:'chamfer',offset_faces:'offset',delete_faces:'delete',shell:'shell',pattern:'pattern',draft:'draft',
 sweep:'sweep',loft:'loft',repair:'repair',defeature:'defeature',enclosure:'enclosure',cavity:'cavity'});
/** The parameters that editing a feature may change, by command (version 5 section 9, version 7 sections 4 and 7,
 * version 8 section 4: every field but `body` and `kind`; a pattern's are those of its kind). */
export const CAD_FEATURE_PARAMETERS=Object.freeze({
 extrude:Object.freeze(['depth','flip','operation','body']),
 revolve:Object.freeze(['angle','flip','operation','axis','body']),
 hole:Object.freeze(['diameter','depth','body']),
 boolean:Object.freeze(['operation','tools','body']),
 import:Object.freeze(['item','occurrence']),
 fillet:Object.freeze(['radius','edges']),
 chamfer:Object.freeze(['distance','edges']),
 offset_faces:Object.freeze(['distance','faces']),
 delete_faces:Object.freeze(['faces']),
 shell:Object.freeze(['thickness','open']),
 pattern:Object.freeze(['features','direction','spacing','axis','angle','count','plane']),
 draft:Object.freeze(['angle','neutral','flip','faces']),
 sweep:Object.freeze(['sketch','body','operation','path']),
 loft:Object.freeze(['body','operation','sections']),
 // version 16 (cad_document_v16.md sections 5 and 6): every field but `body`; a region's `body` is its own
 repair:Object.freeze(['gap_mm','short_edge_mm','sliver_mm','patch_holes']),
 defeature:Object.freeze(['holes_mm','fillets_mm','chamfers_mm','keep']),
 enclosure:Object.freeze(['shape','around','margin','axis','subtract']),
 cavity:Object.freeze(['from','void'])});
/** The keys of each feature in the order writers use (section 1 of versions 5 and 7). */
const FEATURE_KEYS={extrude:['sketch','body','operation','depth','flip'],revolve:['sketch','body','operation','axis','angle','flip'],
 hole:['sketch','body','diameter','depth'],boolean:['body','operation','tools'],split_side:['line','children'],
 import:['file','body','item','occurrence'],fillet:['body','radius','edges'],chamfer:['body','distance','edges'],
 offset_faces:['body','distance','faces'],delete_faces:['body','faces'],shell:['body','thickness','open'],
 draft:['body','angle','neutral','flip','faces'],sweep:['sketch','body','operation','path'],loft:['body','operation','sections'],
 // version 16: the required keys, then the optional ones (CAD_OPTIONAL_KEYS)
 repair:['body','gap_mm',...CAD_OPTIONAL_KEYS.repair],defeature:['body',...CAD_OPTIONAL_KEYS.defeature],
 enclosure:['body','shape','around','margin',...CAD_OPTIONAL_KEYS.enclosure],cavity:['body','from',...CAD_OPTIONAL_KEYS.cavity]};
/** The keys after op and id of a feature, a pattern's by its kind (version 8 section 4). */
const featureKeys=f=>f.op==='pattern'?(CAD_PATTERN_KEYS[f.kind]??CAD_PATTERN_KEYS.linear).slice(2):FEATURE_KEYS[f.op];
/** A direction or an axis in the writers' key order (version 8 section 3); unknown keys are kept for the reader. */
function directionKeys(d){
 if(d===null||typeof d!=='object'||Array.isArray(d))return d;
 const order=Object.hasOwn(d,'face')?['face','flip']:['plane','axis','flip'],out={};
 for(const k of order)if(Object.hasOwn(d,k))out[k]=d[k];
 for(const k of Object.keys(d))if(!Object.hasOwn(out,k))out[k]=d[k];
 return out;
}
/** An object's keys in the given order, then any other keys (kept for the reader to refuse). */
function ordered(x,order){
 if(x===null||typeof x!=='object'||Array.isArray(x))return x;
 const out={};
 for(const k of order)if(Object.hasOwn(x,k))out[k]=x[k];
 for(const k of Object.keys(x))if(!Object.hasOwn(out,k))out[k]=x[k];
 return out;
}
/** A pattern's direction or axis, a sweep's path (a helix's axis inside it) and a loft's sections in
 * the writers' key order (version 8 section 3, version 9 section 4). */
const withDirections=f=>{
 for(const k of ['direction','axis'])if(f.op==='pattern'&&Object.hasOwn(f,k))f[k]=directionKeys(f[k]);
 if(f.op==='sweep'&&Object.hasOwn(f,'path')){
  f.path=ordered(f.path,Object.hasOwn(f.path??{},'sketch')?['sketch']:['axis','pitch','turns','hand']);
  if(f.path&&typeof f.path==='object'&&Object.hasOwn(f.path,'axis'))f.path.axis=directionKeys(f.path.axis);
 }
 if(f.op==='loft'&&Array.isArray(f.sections))f.sections=f.sections.map(x=>ordered(x,['sketch']));
 // version 16 section 6.1: a cylinder's margin {radial, axial}, a box's {x, y, z}
 if(f.op==='enclosure'&&f.margin!==null&&typeof f.margin==='object'&&!Array.isArray(f.margin))
  f.margin=ordered(f.margin,Object.hasOwn(f.margin,'radial')?CAD_MARGIN_KEYS.cylinder:CAD_MARGIN_KEYS.box);
 return f;
};

const createsBody=cadCreatesBody;
const hasEdges=c=>c.op==='fillet'||c.op==='chamfer';
/** The face references a command names: a fillet's or chamfer's edge faces, a face edit's or a
 * draft's faces, a shell's open faces, a pattern direction's or axis's face, a defeature's `keep`. */
const namedFaces=c=>hasEdges(c)?(c.edges??[]).flatMap(e=>e.faces??[])
 :c.op==='offset_faces'||c.op==='delete_faces'||c.op==='draft'?c.faces??[]:c.op==='shell'?c.open??[]
 :c.op==='pattern'?[c.direction?.face,c.axis?.face].filter(f=>typeof f==='string')
 :c.op==='sweep'?[c.path?.axis?.face].filter(f=>typeof f==='string')
 :c.op==='defeature'&&Array.isArray(c.keep)?c.keep.filter(f=>typeof f==='string'):[];
/** The bodies a command names besides its own `body` (version 16 section 6): an enclosure's `around`
 * (unless "all") and a cavity's `from`. */
const namedBodies=c=>c.op==='enclosure'&&Array.isArray(c.around)?c.around:c.op==='cavity'?[c.from]:[];
/** The workplanes or built-in planes a command names (version 8 section 3, a helix's axis in version 9). */
const namedPlanes=c=>c.op==='sketch'?[c.plane]:c.op==='draft'?[c.neutral]
 :c.op==='pattern'?[c.direction?.plane,c.axis?.plane,c.plane].filter(p=>typeof p==='string')
 :c.op==='sweep'?[c.path?.axis?.plane].filter(p=>typeof p==='string'):[];
/** The sketches a feature uses (version 9 section 3): its sketch, a sweep's path sketch, a loft's sections. */
export const featureSketches=c=>c.op==='sketch'?[]:c.op==='loft'?(c.sections??[]).map(x=>x?.sketch).filter(x=>typeof x==='string')
 :[c.sketch,c.path?.sketch].filter(x=>typeof x==='string');
/** The entity IDs that a command defines (section 2 of versions 5 and 7). */
const definedIds=c=>c.op==='sketch'?[c.id,...['points','lines','arcs','circles','constraints'].flatMap(k=>(c[k]??[]).map(x=>x.id))]
 :c.op==='split_side'?[c.id,...(c.children??[])]:[c.id,...(createsBody(c)?[c.body]:[]),...(hasEdges(c)?(c.edges??[]).map(e=>e.id):[])];

/**
 * An edge entry as writers write it (version 7 section 6): the two face references in the order of
 * their features in `commands`, ties by string order. `id` is kept when given.
 */
export function edgeEntry(doc,faces,id){
 const at=ref=>{const i=doc.commands.findIndex(c=>c.id===referenceFeature(ref));return i<0?Infinity:i;};
 const [a,b]=faces,ordered=at(a)<at(b)||(at(a)===at(b)&&a<=b)?[a,b]:[b,a];
 return id===undefined?{faces:ordered}:{id,faces:ordered};
}
/** The rename of a body in a face reference <body>/<feature>/... */
const renamed=(ref,from,to)=>ref.split('/')[0]===from?to+ref.slice(from.length):ref;
/**
 * A body rename in the face references of workplanes (version 7 section 6). A fillet's, chamfer's or
 * face edit's faces lie on its own `body`, and a body that a later command names cannot be renamed
 * (version 5 section 9: the command's `body` no longer resolves), so no command reference is
 * rewritten. Conditions follow through the change record.
 */
function renameReferences(doc,from,to){
 const fix=ref=>renamed(ref,from,to);
 return {...doc,workplanes:doc.workplanes.map(w=>w.on_face!==undefined&&fix(w.on_face)!==w.on_face?{...w,on_face:fix(w.on_face)}:w)};
}
/** The files that no import names any more, removed when `before` still used them (version 7 section 3). */
function dropUnusedFiles(before,after){
 if(!after.files?.length)return after;
 const used=docs=>new Set(docs.commands.filter(c=>c.op==='import').map(c=>c.file));
 const was=used(before),now=used(after);
 const files=after.files.filter(f=>now.has(f.id)||!was.has(f.id));
 return files.length===after.files.length?after:{...after,files};
}
/** Edge entries with an ID from next_id (prefix e) where they have none, written by edgeEntry. */
function namedEdges(doc,edges){
 let next=doc;
 const out=(edges??[]).map(e=>{
  if(e?.id!==undefined){next=reserveIds(next,[e.id]);return Array.isArray(e.faces)&&e.faces.length===2?edgeEntry(next,e.faces,e.id):e;}
  const made=allocateIds(next,['e']);next=made.doc;
  return Array.isArray(e?.faces)&&e.faces.length===2?edgeEntry(next,e.faces,made.ids[0]):{id:made.ids[0],...e};
 });
 return {doc:next,edges:out};
}
const isFeature=c=>Object.hasOwn(CAD_FEATURE_PARAMETERS,c.op);

/** `after`, a feature edit of `before`, with consistent body entries and interfaces, checked. */
function checked(before,after,rename=null){
 const {doc,removed}=keepBodiesConsistent(before,dropUnusedFiles(before,after),rename);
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
 if(f.op==='sweep'||f.op==='loft')f.operation??='new';
 let next={...doc};
 const take=prefix=>{const made=allocateIds(next,[prefix]);next=made.doc;return made.ids[0];};
 const keep=id=>{next=reserveIds(next,[id]);return id;};
 const id=f.id===undefined?take(CAD_COMMAND_PREFIXES[f.op]):keep(f.id);
 if(createsBody(f))f.body=f.body===undefined?take('body'):keep(f.body);
 if(f.op==='split_side')f.children=f.children===undefined?[take('part'),take('part')]:f.children.map(keep);
 if(hasEdges(f)&&Array.isArray(f.edges)){const made=namedEdges(next,f.edges);next=made.doc;f.edges=made.edges;}
 withDirections(f);
 const order=featureKeys(f);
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
 let next=doc;
 const change=withDirections({...structuredClone(set),op:command.op});delete change.op;
 if(hasEdges(command)&&Array.isArray(change.edges)){const made=namedEdges(doc,change.edges);next=made.doc;change.edges=made.edges;}
 const commands=[...next.commands];
 commands[index]={...command,...change};
 // version 16 section 6.1: only a cylinder has an axis, so changing an enclosure to a box or sphere drops it
 if(command.op==='enclosure'&&commands[index].shape!=='cylinder'&&!Object.hasOwn(set,'axis')){const {axis,...rest}=commands[index];commands[index]=rest;}
 // a new feature that names another body renames the body in its entry and interfaces (version 6
 // section 7) and in the face references of workplanes (version 7 section 6)
 const rename=createsBody(command)&&createsBody(commands[index])?{from:command.body,to:commands[index].body}:null;
 const edited={...next,commands};
 return checked(doc,rename&&rename.from!==rename.to?renameReferences(edited,rename.from,rename.to):edited,rename);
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
 * order, that name the command, a sketch it uses (its sketch, a sweep's path sketch, a loft's
 * sections) or an entity of one, the body it creates, or a face reference whose feature part is the
 * command: a workplane's on_face, a fillet's or chamfer's edge faces, a face edit's faces (version 7
 * section 6), a shell's open faces, a draft's faces, a pattern direction's or axis's face, a helix's
 * axis face, a defeature's `keep`; and a pattern that repeats the command (version 8 sections 3 and 4,
 * version 9 section 3). The body it creates counts where a repair or defeature edits it, an enclosure's
 * `around` lists it or a cavity's `from` names it (version 16 sections 5 and 6). The command and its own sketches are left out. For a workplane ID: the commands that name the
 * workplane, a sketch's plane, a pattern's direction, axis or mirror plane, a draft's neutral plane, a
 * helix's axis.
 */
export function featureDependents(doc,id){
 if(!doc.commands.some(c=>c.id===id)&&doc.workplanes.some(w=>w.id===id))
  return doc.commands.filter(c=>namedPlanes(c).includes(id)).map(c=>c.id);
 const index=find(doc,id),command=doc.commands[index];
 // the command's own sketches: itself, or the sketches it uses (a sweep's two, a loft's sections)
 const own=new Set(command.op==='sketch'?[command.id]:featureSketches(command));
 const sketches=doc.commands.filter(c=>c.op==='sketch'&&own.has(c.id));
 const gone=new Set([command.id]);
 for(const sketch of sketches){gone.add(sketch.id);for(const key of ['points','lines','arcs','circles','constraints'])for(const x of sketch[key])gone.add(x.id);}
 if(createsBody(command))gone.add(command.body);
 const out=[];
 for(const w of doc.workplanes)if(w.on_face!==undefined&&referenceFeature(w.on_face)===command.id)out.push(w.id);
 for(const c of doc.commands){
  if(c===command||sketches.includes(c))continue;
  const names=[...featureSketches(c),c.line,c.plane,...(c.op==='boolean'?[c.body,...c.tools]:[]),...(c.op==='sketch'||createsBody(c)?[]:[c.body]),...namedBodies(c)];
  if(names.some(n=>n!==undefined&&gone.has(n))||namedFaces(c).some(ref=>referenceFeature(ref)===command.id)
   ||(c.op==='pattern'&&(c.features??[]).includes(command.id)))out.push(c.id);
 }
 // a sweep whose parameter is the command's field or a dimension of one of its sketches (version 12
 // section 7)
 for(const x of [command.id,...sketches.map(k=>k.id)])for(const sweep of cadSweepsNaming(doc,'feature',x))if(!out.includes(sweep))out.push(sweep);
 return out;
}

/**
 * Delete a command and the sketches it uses (section 9; a sweep's two, a loft's sections: version 9
 * section 3). A command that a later command or a
 * workplane refers to is refused with CAD_FEATURE_IN_USE at its path, with params.dependents the
 * direct referrers (featureDependents); the user deletes from the end of the chain. Deleting a
 * sketch on its own is deleting it alone; a feature that uses it is its dependent.
 */
export function deleteFeature(doc,id){
 if(!doc.commands.some(c=>c.id===id)&&doc.workplanes.some(w=>w.id===id))return deleteWorkplane(doc,id);
 const index=find(doc,id),command=doc.commands[index],dependents=featureDependents(doc,id);
 if(dependents.length)throw new CadDocumentError('CAD_FEATURE_IN_USE','/commands/'+index,
  `${id} is still used by ${dependents.join(', ')}. Delete ${dependents.length>1?'them':'it'} first.`,{dependents});
 // a feature goes with every sketch it uses (version 9 section 3)
 const removed=new Set([command.id,...featureSketches(command)]);
 return checked(doc,{...doc,commands:doc.commands.filter(c=>!removed.has(c.id))});
}

/**
 * Delete a workplane (version 8 section 3). One that a sketch, a pattern or a draft names is refused
 * with CAD_FEATURE_IN_USE at its path, with params.dependents those commands.
 */
export function deleteWorkplane(doc,id){
 const index=doc.workplanes.findIndex(w=>w.id===id);
 if(index<0)throw new CadDocumentError('CAD_ID_UNKNOWN','',`No CAD workplane ${JSON.stringify(id)}.`,{workplane:id});
 const dependents=featureDependents(doc,id);
 if(dependents.length)throw new CadDocumentError('CAD_FEATURE_IN_USE','/workplanes/'+index,
  `${id} is still used by ${dependents.join(', ')}. Delete ${dependents.length>1?'them':'it'} first.`,{dependents});
 return validateCadDocument({...doc,workplanes:doc.workplanes.filter(w=>w.id!==id)});
}

/**
 * The document `target` rebuilt from a blank one, one add operation per workplane, sketch and
 * feature, in its command order (the corpus's build_from_blank). An ID is taken from next_id where
 * the target's ID is the one next_id gives at that point, and passed as written otherwise (which
 * moves next_id past it, as every add does), so later steps that name the target's entities find
 * them. Name and unit are the target's.
 */
export function rebuildFromBlank(target){
 // the files are not features: they are carried over as written, before the imports that name them
 let doc={format:'openphysics-cad',version:CAD_DOCUMENT_VERSION,name:target.name,unit:target.unit,next_id:1,
  files:structuredClone(target.files??[]),workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
 doc=reserveIds(doc,doc.files.map(f=>f.id));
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
   // a workplane that this feature names first (a draft's neutral plane, a pattern's direction, a
   // helix's axis) and no earlier sketch lies on is added just before it
   for(const id of namedPlanes(c)){
    const w=target.workplanes.find(x=>x.id===id);
    if(w&&!doc.workplanes.some(x=>x.id===id)){doc=addWorkplane(doc,{...w,id:take('wp',w.id)}).doc;sync();}
   }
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
 // nor are the studies of version 10
 if(target.studies?.length){
  doc=reserveIds(doc,target.studies.map(x=>x.id));
  doc=validateCadDocument({...doc,studies:structuredClone(target.studies)});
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

/**
 * Add a STEP file and import solids of it in one operation, one history entry (version 7 sections 3
 * and 4): `text` is the file as Studio decoded it, `name` the file name, `solids` the chosen
 * [{item, occurrence}] in the order listed. A text that is not UTF-8 or holds a control character
 * other than CR, LF and TAB is CAD_IMPORT `encoding`; a file beyond the 10 MiB total is CAD_IMPORT
 * `size` with {bytes, limit}. A file whose SHA-256 equals an entry's reuses that entry. Each solid
 * becomes one `import` command with a new body. Returns {doc, file, ids, bodies}.
 */
export function addImport(doc,{name,text,solids}){
 if(!isFileText(text))throw new CadDocumentError('CAD_IMPORT','','The STEP file is not UTF-8 text without control characters.',{reason:'encoding'});
 if(!Array.isArray(solids)||!solids.length)throw new CadDocumentError('CAD_SCHEMA','','Choose at least one solid to import.');
 const {bytes,sha256}=fileDigest(text);
 let next={...doc},file=doc.files.find(f=>f.sha256===sha256&&f.bytes===bytes)?.id;
 if(file===undefined){
  const total=doc.files.reduce((sum,f)=>sum+f.bytes,0)+bytes;
  if(total>CAD_FILE_LIMIT)throw new CadDocumentError('CAD_IMPORT','',`The STEP files would hold ${total} bytes, more than ${CAD_FILE_LIMIT}.`,
   {reason:'size',bytes:total,limit:CAD_FILE_LIMIT});
  const made=allocateIds(next,['file']);next=made.doc;file=made.ids[0];
  next={...next,files:[...next.files,{id:file,name,sha256,bytes,text}]};
 }
 const ids=[],bodies=[],commands=[];
 for(const {item,occurrence,name:label,appearance} of solids){
  const made=allocateIds(next,['import','body']);next=made.doc;
  const [id,body]=made.ids;ids.push(id);bodies.push(body);
  // version 16 section 4.1: the display name and colour the reader gives, in a version 16 document only
  const shown=doc.version>=16?importShown({name:label,color:appearance?.color}):{};
  // version 16 section 4.1: a new import reads revolved lines as the surfaces they are
  const surfaces=doc.version>=CAD_SURFACES_VERSION?{surfaces:'analytic'}:{};
  commands.push({op:'import',id,file,body,item,occurrence:structuredClone(occurrence),...surfaces,...shown});
 }
 return {doc:checked(doc,{...next,commands:[...next.commands,...commands]}),file,ids,bodies};
}

/**
 * Replace the text of a STEP file kept in a part document in one history entry (stage 7c section 1.4,
 * docs/packages/simcase/cad_stage7c.md): the entry's `name`, `sha256`, `bytes` and `text` change, its
 * ID and the imports that read it stay, so the imported bodies keep their IDs. A text that is not UTF-8
 * or holds a control character other than CR, LF and TAB is CAD_IMPORT `encoding`; files beyond the
 * 10 MiB total are CAD_IMPORT `size` (version 7 section 3), from the reader. File IDs belong to a part
 * definition, so in an assembly the operation goes through the part edit of version 13 section 8:
 * `editCadPart(doc, part, d => replaceCadFile(d, file, {name, text}))`; an assembly given here is refused
 * (CAD_SCHEMA). Face references follow through the change record of the replay, as for any geometry
 * edit (version 7 section 5); the contact pairs follow section 1.3. An unknown file is CAD_ID_UNKNOWN
 * {file}. The same text and name return the input unchanged.
 *
 * `listed` is {before, after}: the --step-list replies of the old and the new text (version 7 section
 * 10), which a file that imports read needs. Each import keeps its solid or is remapped to it
 * (resolveCadFileSolids): a remap rewrites the import's item and occurrence, its faces go unresolved
 * (cadRemapEffects) and cadOperationNotice lists it under `remapped` [{import, from, to}]; a refused
 * replacement changes nothing.
 */
export function replaceCadFile(doc,file,{name,text,listed=null}={}){
 if(doc?.kind==='assembly')throw new CadDocumentError('CAD_SCHEMA','','An assembly replaces a part definition\'s file through editCadPart.',{file});
 if(typeof name!=='string'||!name)throw new CadDocumentError('CAD_SCHEMA','','A STEP file has a name.',{field:'name'});
 if(!isFileText(text))throw new CadDocumentError('CAD_IMPORT','','The STEP file is not UTF-8 text without control characters.',{reason:'encoding'});
 const {bytes,sha256}=fileDigest(text);
 const at=(doc.files??[]).findIndex(f=>f.id===file);
 if(at<0)throw new CadDocumentError('CAD_ID_UNKNOWN','',`No STEP file ${JSON.stringify(file)}.`,{file});
 const f=doc.files[at];
 if(f.sha256===sha256&&f.bytes===bytes&&f.name===name)return doc;
 // version 7's refusals first, as for addImport: the files of a document hold at most 10 MiB together
 const total=doc.files.reduce((sum,x,i)=>sum+(i===at?bytes:x.bytes),0);
 if(total>CAD_FILE_LIMIT)throw new CadDocumentError('CAD_IMPORT','',`The STEP files would hold ${total} bytes, more than ${CAD_FILE_LIMIT}.`,
  {reason:'size',bytes:total,limit:CAD_FILE_LIMIT});
 const imports=doc.commands.filter(c=>c.op==='import'&&c.file===file);
 if(imports.length&&f.sha256!==sha256){
  if(!listed?.before?.solids||!listed?.after?.solids)
   throw new CadDocumentError('CAD_SCHEMA','','Replacing a file that imports read needs the solid lists of both texts.',{file});
  const {remaps,refused}=resolveCadFileSolids(imports,listed.before.solids,listed.after.solids);
  if(refused)throw new CadDocumentError('CAD_IMPORT',`/commands/${doc.commands.indexOf(imports.find(c=>c.id===refused.import))}`,
   refused.reason==='item'?'The new file has no solid at an import\'s number: it numbers its solids differently.'
    :'Another solid is at an import\'s number in the new file: it numbers its solids differently.',refused);
  // a remap rewrites the import's item and occurrence in this same history entry
  const by=new Map(remaps.map(r=>[r.import,r]));
  let commands=analytic(doc,file,doc.commands.map(c=>by.has(c.id)?{...c,item:by.get(c.id).to,occurrence:[...by.get(c.id).occurrence]}:c));
  // version 16 section 4.3: names and colours are kept, missing ones filled from the new file, differences named
  const shown=doc.version>=16?keepShown(commands,listed.after.solids,new Set(imports.map(c=>c.id))):{commands,filled:[],differs:[]};
  commands=shown.commands;
  if(remaps.length||shown.filled.length||shown.differs.length){
   const moved=remaps.length?cadRemapEffects({...doc,commands},doc.commands.filter(c=>by.has(c.id)).map(c=>({id:c.id,body:c.body}))):{...doc,commands};
   const files=[...doc.files];files[at]={id:f.id,name,sha256,bytes,text};
   return markCadOperationNotice(validateCadDocument({...moved,files}),
    {...(cadOperationNotice(doc)??{}),...(remaps.length?{remapped:remaps.map(r=>({import:r.import,from:r.from,to:r.to}))}:{}),
     ...(shown.filled.length?{filled:shown.filled}:{}),...(shown.differs.length?{appearance:shown.differs}:{})});
  }
 }
 const files=[...doc.files];files[at]={id:f.id,name,sha256,bytes,text};
 return validateCadDocument({...doc,commands:f.sha256===sha256?doc.commands:analytic(doc,file,doc.commands),files});
}

/** Version 16 section 4.1: a replaced file's imports read its revolved lines as the surfaces they are, as a
 * new import does; the key goes after the version 7 keys, in the writers' order. Before the version that
 * brings the key, the commands are returned as they are. */
function analytic(doc,file,commands){
 if(doc.version<CAD_SURFACES_VERSION)return commands;
 return commands.map(c=>{
  if(c.op!=='import'||c.file!==file||c.surfaces==='analytic')return c;
  const {op,id,file:f,body,item,occurrence,...rest}=c;
  return {op,id,file:f,body,item,occurrence,surfaces:'analytic',...rest};
 });
}

/** The section 4.1 keys {name?, appearance?} of an import from a reader's name and colour, each only when valid
 * (a name of 1 to 80 characters, not only spaces; a colour of three values in [0, 1]). */
function importShown({name,color}){
 const out={};
 if(typeof name==='string'&&[...name].length<=80&&name.trim())out.name=name;
 if(Array.isArray(color)&&color.length===3&&color.every(x=>Number.isFinite(x)&&x>=0&&x<=1))out.appearance={color:[...color]};
 return out;
}
/** The name and colour a listed solid gives its import (version 16 section 4.1): its label, else its part's name, cut to
 * 80 characters at a character boundary, and its colour. */
function listedShown(s){
 let name=null;
 for(const n of [s?.name,Array.isArray(s?.names)?s.names.at(-1):null]){const cut=[...String(n??'')].slice(0,80).join('');if(cut.trim()){name=cut;break;}}
 return importShown({name,color:s?.color});
}
const sameColor=(a,b)=>a.length===b.length&&a.every((x,i)=>Math.abs(x-b[i])<=1e-6);
/**
 * Version 16 section 4.3: after a replacement, each import keeps its name and appearance; a key the import lacks
 * (an import made before version 16) is filled from the new file's solid, and a key that differs from the new
 * file's is kept and named. Returns {commands, filled: [{import, keys}], differs: [{import, name?: {kept, file},
 * color?: {kept, file}}]}.
 */
function keepShown(commands,after,ids){
 const filled=[],differs=[];
 const out=commands.map(c=>{
  if(c.op!=='import'||!ids.has(c.id))return c;
  const fileShown=listedShown(solidAt(after,c.item,c.occurrence));
  const add={},keys=[],diff={};
  if(fileShown.name!==undefined){if(c.name===undefined){add.name=fileShown.name;keys.push('name');}else if(c.name!==fileShown.name)diff.name={kept:c.name,file:fileShown.name};}
  const color=fileShown.appearance?.color;
  if(color){const kept=c.appearance?.color;
   if(!kept){add.appearance={color};keys.push('appearance');}else if(!sameColor(kept,color))diff.color={kept:[...kept],file:color};}
  if(keys.length)filled.push({import:c.id,keys});
  if(Object.keys(diff).length)differs.push({import:c.id,...diff});
  return keys.length?{...c,...add}:c;
 });
 return {commands:out,filled,differs};
}

/** The acceptance tolerances for files from other CAD systems (cad_part_acceptance.md, Tolerances):
 * volume relative 1e-5, and the box tolerance of 1e-3 mm, used for the centroid. */
const OTHER_CAD={volume_rel:1e-5,box_mm:1e-3};
const sameList=(a,b)=>Array.isArray(a)&&Array.isArray(b)&&a.length===b.length&&a.every((x,i)=>x===b[i]);
const solidAt=(solids,item,occurrence)=>solids.find(s=>s.item===item&&sameList(s.occurrence,occurrence))??null;
const kindOf=(a,b)=>sameList(a?.names,b?.names)&&a?.faces===b?.faces;
/** Whether solid `s` meets `old`'s volume and centroid within the tolerances for other CAD systems. */
function meets(s,old){
 // cad_document_v16.md section 4.5: a measure the kernel's check does not vouch for confirms nothing
 // (only the key decides: a listing from a worker older than the key, without it, matches as before, even with a
 // needs-repair warning; every worker of this version sends it)
 if(s?.measure_reliable===false||old?.measure_reliable===false)return false;
 const v=s?.measure?.volume,w=old?.measure?.volume,c=s?.measure?.centroid,d=old?.measure?.centroid;
 if(!Number.isFinite(v)||!Number.isFinite(w)||!Array.isArray(c)||!Array.isArray(d))return false;
 return Math.abs(v-w)<=OTHER_CAD.volume_rel*Math.abs(w)&&c.every((x,i)=>Math.abs(x-d[i])<=OTHER_CAD.box_mm);
}
/**
 * Stage 7c section 1.4 (cad_stage7c.md, with version 7 section 4): how each import, in command order,
 * reads the new file. The old solid is the one at the import's item and occurrence in `before`. A solid
 * is the same as the old one when its product names and face count are equal, and meets it when its
 * volume and centroid are also within the tolerances for files from other CAD systems.
 * - the same solid at the import's item: kept, even at a changed size, unless it misses the old
 *   solid's measures while another same solid of the new file meets them;
 * - renumbered (no solid there, or another): among the new file's solids with the same product names
 *   and occurrence path, the only one, or the only one of several that meets the old solid, is taken:
 *   a remap {import, from, to, occurrence} (from equal to to when the only candidate is the solid at the
 *   number, another solid by its face count: its faces may be numbered anew, so it is remapped too);
 * - otherwise the first refusal's params {reason: `item` | `renumbered`, import, item, occurrence,
 *   candidates}, candidates the new file's solids with the old one's product names, in reader order.
 * Returns {remaps, refused} (refused null when every import is kept or remapped).
 */
export function resolveCadFileSolids(imports,before,after){
 const remaps=[];
 for(const c of imports){
  const old=solidAt(before,c.item,c.occurrence);
  if(!old)continue;      // the old text did not read it: the replay refuses it as before
  const now=solidAt(after,c.item,c.occurrence);
  const kept=now&&kindOf(now,old)&&!(!meets(now,old)&&after.some(s=>s!==now&&kindOf(s,old)&&meets(s,old)));
  if(kept)continue;
  let pool=after.filter(s=>sameList(s.names,old.names)&&sameList(s.occurrence,c.occurrence));
  if(pool.length>1)pool=pool.filter(s=>meets(s,old));
  if(pool.length===1){
   // the one candidate may be the solid already at the number, with another face count (a hole added):
   // a remap from N to N, since its faces may be numbered anew all the same
   remaps.push({import:c.id,from:c.item,to:pool[0].item,occurrence:[...pool[0].occurrence]});
   continue;
  }
  return {remaps,refused:{reason:now?'renumbered':'item',import:c.id,item:c.item,occurrence:[...c.occurrence],
   candidates:after.filter(s=>sameList(s.names,old.names)).map(s=>({item:s.item,occurrence:[...s.occurrence]}))}};
 }
 return {remaps,refused:null};
}

/** Every string under `value` with its JSON pointer below `path`. */
function* strings(value,path){
 if(typeof value==='string')yield [value,path];
 else if(Array.isArray(value))for(let i=0;i<value.length;i++)yield* strings(value[i],`${path}/${i}`);
 else if(value&&typeof value==='object')for(const [k,v] of Object.entries(value))yield* strings(v,`${path}/${k}`);
}
/**
 * What a remap does to the references of the remapped imports (stage 7c section 1.4, limitation): their
 * faces are numbered anew, so every condition face `<body>/<import>/face/<n>` of them (in an assembly,
 * qualified by each instance in `owners`) becomes unresolved with the reason `deleted`, and a feature or
 * workplane that names one refuses the replacement (CAD_REF_UNRESOLVED at that field, version 7
 * section 6). `remapped` lists the commands' {id, body}. Returns the document with its conditions (and an
 * assembly's constraints) carried so.
 */
export function cadRemapEffects(doc,remapped,{owners=null}={}){
 const bare=remapped.map(c=>`${c.body}/${c.id}/face/`);
 const prefixes=owners?owners.flatMap(o=>bare.map(p=>`${o}:${p}`)):bare;
 const hit=ref=>typeof ref==='string'&&prefixes.some(p=>ref.startsWith(p));
 if(!owners){
  const ids=new Set(remapped.map(c=>c.id));
  for(const [i,cmd] of (doc.commands??[]).entries()){
   if(cmd.op==='import'&&ids.has(cmd.id))continue;
   for(const [ref,path] of strings(cmd,`/commands/${i}`))if(bare.some(p=>ref.startsWith(p)))
    throw new CadDocumentError('CAD_REF_UNRESOLVED',path,`${ref} no longer resolves: its import was remapped to another solid of the new file.`,{face:ref});
  }
  for(const [ref,path] of strings(doc.workplanes??[],'/workplanes'))if(bare.some(p=>ref.startsWith(p)))
   throw new CadDocumentError('CAD_REF_UNRESOLVED',path,`${ref} no longer resolves: its import was remapped to another solid of the new file.`,{face:ref});
 }
 const carry=(list,isConstraint)=>(list??[]).map(c=>{
  if(!Array.isArray(c.faces))return c;      // an assembly's fixed constraint names an instance, no face
  const lost=c.faces.filter(hit);
  const items=(c.unresolved??[]).map(u=>({...u,candidates:(u.candidates??[]).filter(r=>!hit(r))}));
  if(!lost.length&&!(c.unresolved??[]).some(u=>(u.candidates??[]).some(hit)))return c;
  // a constraint keeps its two faces and lists the unresolved ones; a condition gives them up
  return isConstraint?{...c,unresolved:[...items,...lost.map(face=>({face,reason:'deleted',candidates:[]}))]}
   :{...c,faces:c.faces.filter(r=>!hit(r)),unresolved:[...items,...lost.map(face=>({face,reason:'deleted',candidates:[]}))]};
 });
 return {...doc,conditions:carry(doc.conditions,false),...(owners?{constraints:carry(doc.constraints,true)}:{})};
}

/**
 * The document side of a face drag that offsets a face (version 7 section 7): when the last command
 * is an offset_faces of `face` alone, its distance becomes `distance`, or it is deleted when
 * `distance` is 0; otherwise a new offset_faces of the face's body moves it by `distance`, and a
 * distance of 0 changes nothing (the input is returned). One history entry; the reader checks the
 * distance (CAD_RANGE).
 */
export function offsetFaceDrag(doc,face,distance){
 const last=doc.commands.at(-1);
 if(last?.op==='offset_faces'&&last.faces.length===1&&last.faces[0]===face)
  return distance===0?deleteFeature(doc,last.id):last.distance===distance?doc:editFeature(doc,last.id,{distance});
 if(distance===0)return doc;
 return addFeature(doc,{op:'offset_faces',body:face.split('/')[0],distance,faces:[face]}).doc;
}
