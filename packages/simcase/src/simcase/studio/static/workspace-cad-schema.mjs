// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 5 (docs/packages/simcase/cad_document_v5.md): validation, the in-memory
// upgrade of versions 1-4, identifier allocation and the per-face view of conditions.
// tools/studio_cad/document.rs applies the same checks with the same codes and pointers.
export const CAD_DOCUMENT_VERSION=5;
/** Exact millimetres per document unit. */
export const CAD_UNITS=Object.freeze({mm:1,cm:10,m:1000,in:25.4});
/** Right-handed built-in planes: sketch x, sketch y and normal in model coordinates. */
export const CAD_PLANES=Object.freeze({
 XY:Object.freeze({x_axis:[1,0,0],y_axis:[0,1,0],normal:[0,0,1]}),
 YZ:Object.freeze({x_axis:[0,1,0],y_axis:[0,0,1],normal:[1,0,0]}),
 ZX:Object.freeze({x_axis:[0,0,1],y_axis:[1,0,0],normal:[0,1,0]})});

const MESSAGES={
 CAD_VERSION:'Unsupported CAD document version.',
 CAD_VERSION_NEWER:'This CAD document was written by a newer Studio. Open it in a newer Studio.',
 CAD_SCHEMA:'The CAD document has an unknown, missing or wrongly typed entry.',
 CAD_ID_INVALID:'A CAD ID must be 1 to 64 characters from A-Z, a-z, 0-9, _, . and -.',
 CAD_ID_DUPLICATE:'Two CAD entities have the same ID.',
 CAD_ID_UNKNOWN:'A CAD entry refers to an ID that does not exist.',
 CAD_UNIT:'The CAD length unit must be mm, cm, m or in.',
 CAD_RANGE:'A CAD length or temperature is outside its bounds.',
 CAD_PLANE_INVALID:'A CAD workplane needs nonzero, perpendicular x and normal axes.',
 CAD_PLANE_UNSUPPORTED:'Sketching on a face is not supported yet.',
 CAD_CONDITION_OVERLAP:'A face is in two fixed-temperature conditions.',
 CAD_FEATURE_ORDER:'A CAD command refers to an entity that a later command defines.',
 CAD_SKETCH_REUSED:'A sketch is used by two features.',
 CAD_FEATURE_IN_USE:'A later command or a workplane still refers to this feature.',
};
/**
 * A document error: a stable code, a JSON pointer into the document, an English sentence and, for
 * some codes, `params` that Studio uses to word the message (contract section 11).
 */
export class CadDocumentError extends Error{
 constructor(code,path='',message=MESSAGES[code],params){
  super(message??MESSAGES[code]);this.name='CadDocumentError';this.code=code;this.path=path;
  if(params!==undefined)this.params=params;
 }
}
const fail=(code,path,message,params)=>{throw new CadDocumentError(code,path,message,params);};

const ID=/^[A-Za-z0-9_.-]{1,64}$/;
const MAX_SAFE=Number.MAX_SAFE_INTEGER;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const pointer=(path,key)=>path+'/'+String(key).replaceAll('~','~0').replaceAll('/','~1');

function shape(value,path,required,optional=[]){
 if(!isObject(value))fail('CAD_SCHEMA',path);
 for(const key of Object.keys(value))if(!required.includes(key)&&!optional.includes(key))fail('CAD_SCHEMA',pointer(path,key),`Unknown key ${JSON.stringify(key)} in the CAD document.`);
 for(const key of required)if(!Object.hasOwn(value,key))fail('CAD_SCHEMA',pointer(path,key),`Missing key ${JSON.stringify(key)} in the CAD document.`);
}
const list=(value,path,max)=>{if(!Array.isArray(value)||value.length>max)fail('CAD_SCHEMA',path);return value;};
const text=(value,path)=>{if(typeof value!=='string')fail('CAD_SCHEMA',path);return value;};
const number=(value,path)=>{if(typeof value!=='number'||!Number.isFinite(value))fail('CAD_SCHEMA',path);return value;};
const vector=(value,path,n)=>{list(value,path,n);if(value.length!==n)fail('CAD_SCHEMA',path);value.forEach((x,i)=>number(x,path+'/'+i));return value;};

/** The value as written, or the largest integer suffix it can raise next_id to. */
function suffix(id){
 const m=/(\d+)$/.exec(id),n=m?Number(m[1]):0;
 return n<MAX_SAFE?n:0;     // suffixes beyond 2^53-1 cannot equal a generated name
}

// ---- grammars: the command and constraint keys of each version -----------------------------------
const OPS3={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','line','children'],set_dimension:['op','target','value']};
const OPS4={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','id','line','children']};
const OPS5={sketch:['op','id','plane','points','lines','arcs','circles','constraints'],
 extrude:['op','id','sketch','body','operation','depth','flip'],
 revolve:['op','id','sketch','body','operation','axis','angle','flip'],
 hole:['op','id','sketch','body','diameter','depth'],
 boolean:['op','id','body','operation','tools'],
 split_side:['op','id','line','children']};
const RULES4={fixed:['id','kind','point'],origin:['id','kind','point'],horizontal:['id','kind','line'],
 vertical:['id','kind','line'],length:['id','kind','line','value']};
const RULES5={...RULES4,coincident:['id','kind','points'],point_on:['id','kind','point','curve'],
 midpoint:['id','kind','point','line'],parallel:['id','kind','lines'],perpendicular:['id','kind','lines'],
 equal:['id','kind','curves'],tangent:['id','kind','curves'],concentric:['id','kind','curves'],
 coordinate:['id','kind','point','axis','value'],distance:['id','kind','from','to','value'],
 radius:['id','kind','curve','value'],diameter:['id','kind','curve','value'],angle:['id','kind','lines','value']};
/** The keys and constraint kinds of each grammar: 3 (versions 1-3), 4 and 5. */
const GRAMMARS={3:{ops:OPS3,rules:RULES4},4:{ops:OPS4,rules:RULES4},5:{ops:OPS5,rules:RULES5}};
const REASONS=['split','merge','deleted'];
const OPERATIONS=['new','join','cut','intersect'],BOOLEANS=['union','cut','intersect'];
/** Constraint dimensions: Studio edits their value in place (contract section 5). */
export const CAD_DIMENSION_KINDS=Object.freeze(['length','coordinate','distance','radius','diameter','angle']);
/** Constraint values that are lengths (bounded 1e-5 to 1e6 mm); a coordinate is a signed length. */
export const CAD_LENGTH_KINDS=Object.freeze(['length','distance','radius','diameter']);
const CURVES=['lines','arcs','circles'];

function pair(value,path){list(value,path,2);if(value.length!==2)fail('CAD_SCHEMA',path);value.forEach((x,k)=>text(x,`${path}/${k}`));}
function construction(curve,q){if(Object.hasOwn(curve,'construction')&&typeof curve.construction!=='boolean')fail('CAD_SCHEMA',q+'/construction');}

/** Keys and types of the commands of one grammar; pointers into the file as written. */
function checkCommands(commands,grammar){
 const {ops,rules}=GRAMMARS[grammar];
 list(commands,'/commands',128).forEach((c,i)=>{
  const path='/commands/'+i;
  if(!isObject(c)||!Object.hasOwn(ops,c.op))fail('CAD_SCHEMA',path+'/op',`Unknown CAD command ${JSON.stringify(c?.op)}.`);
  shape(c,path,ops[c.op]);
  for(const key of ['id','plane','sketch','body','line','target','axis'])if(Object.hasOwn(c,key))text(c[key],pointer(path,key));
  if(c.op==='sketch'){
   list(c.points,path+'/points',64).forEach((p,j)=>{shape(p,`${path}/points/${j}`,['id','xy']);text(p.id,`${path}/points/${j}/id`);vector(p.xy,`${path}/points/${j}/xy`,2);});
   const optional=grammar===5?['construction']:[];
   list(c.lines,path+'/lines',64).forEach((l,j)=>{const q=`${path}/lines/${j}`;shape(l,q,['id','start','end'],optional);for(const k of ['id','start','end'])text(l[k],q+'/'+k);construction(l,q);});
   if(grammar===5){
    list(c.arcs,path+'/arcs',64).forEach((a,j)=>{const q=`${path}/arcs/${j}`;shape(a,q,['id','center','start','end'],optional);for(const k of ['id','center','start','end'])text(a[k],q+'/'+k);construction(a,q);});
    list(c.circles,path+'/circles',64).forEach((o,j)=>{const q=`${path}/circles/${j}`;shape(o,q,['id','center','r'],optional);for(const k of ['id','center'])text(o[k],q+'/'+k);number(o.r,q+'/r');construction(o,q);});
   }
   list(c.constraints,path+'/constraints',192).forEach((r,j)=>{
    const q=`${path}/constraints/${j}`;
    if(!isObject(r)||!Object.hasOwn(rules,r.kind))fail('CAD_SCHEMA',q+'/kind',`Unknown CAD constraint ${JSON.stringify(r?.kind)}.`);
    shape(r,q,rules[r.kind]);for(const k of ['id','point','line','curve','from','to','axis'])if(Object.hasOwn(r,k))text(r[k],q+'/'+k);
    for(const k of ['points','lines','curves'])if(Object.hasOwn(r,k))pair(r[k],q+'/'+k);
    if(r.kind==='coordinate'&&!['x','y'].includes(r.axis))fail('CAD_SCHEMA',q+'/axis');
    if(Object.hasOwn(r,'value'))number(r.value,q+'/value');
   });
  }
  if(c.op==='extrude'||c.op==='revolve'){
   if(grammar===5){
    if(!OPERATIONS.includes(c.operation))fail('CAD_SCHEMA',path+'/operation');
    if(typeof c.flip!=='boolean')fail('CAD_SCHEMA',path+'/flip');
   }
   number(c.op==='extrude'?c.depth:c.angle,path+(c.op==='extrude'?'/depth':'/angle'));
  }
  if(c.op==='hole'){number(c.diameter,path+'/diameter');if(c.depth!=='through')number(c.depth,path+'/depth');}
  if(c.op==='boolean'){
   if(!BOOLEANS.includes(c.operation))fail('CAD_SCHEMA',path+'/operation');
   list(c.tools,path+'/tools',32).forEach((x,k)=>text(x,`${path}/tools/${k}`));
   // at least one tool, none twice and not its own body (contract section 6)
   if(!c.tools.length||new Set(c.tools).size!==c.tools.length||c.tools.includes(c.body))
    fail('CAD_SCHEMA',path+'/tools','A boolean needs distinct tool bodies other than its own body.');
  }
  if(c.op==='set_dimension')number(c.value,path+'/value');
  if(c.op==='split_side'){list(c.children,path+'/children',2);if(c.children.length!==2)fail('CAD_SCHEMA',path+'/children');c.children.forEach((x,j)=>text(x,`${path}/children/${j}`));}
 });
}

function checkLegacy(doc){
 shape(doc,'',['format','version','name','unit','commands'],['fixed_temperatures','pending_temperatures']);
 text(doc.name,'/name');
 if(!['mm','m'].includes(doc.unit))fail('CAD_UNIT','/unit');
 checkCommands(doc.commands,3);
 const fixed=list(doc.fixed_temperatures??[],'/fixed_temperatures',130),pending=list(doc.pending_temperatures??[],'/pending_temperatures',130);
 fixed.forEach((c,i)=>{const q='/fixed_temperatures/'+i;shape(c,q,['face','kelvin']);text(c.face,q+'/face');number(c.kelvin,q+'/kelvin');});
 pending.forEach((c,i)=>{const q='/pending_temperatures/'+i;shape(c,q,['face','kelvin','reason','candidates']);
  text(c.face,q+'/face');number(c.kelvin,q+'/kelvin');if(!REASONS.includes(c.reason))fail('CAD_SCHEMA',q+'/reason');
  list(c.candidates,q+'/candidates',128).forEach((x,j)=>text(x,`${q}/candidates/${j}`));});
 if(fixed.length+pending.length>130)fail('CAD_SCHEMA','/fixed_temperatures');
 // the version 1-3 rules for which version a file must declare
 const split=doc.commands.some(c=>c.op==='split_side');
 if(fixed.length&&doc.version<2)fail('CAD_VERSION','/version','Invalid CAD boundary condition list for this document version.');
 if((doc.version===3)!==(split||pending.length>0))fail('CAD_VERSION','/version','Unsupported CAD document version for face edits.');
}

/** Whether a feature creates the body it names: every extrusion before version 5, and operation new. */
const createsBody=c=>(c.op==='extrude'||c.op==='revolve')&&(c.operation===undefined||c.operation==='new');

/** Every entity ID in a document of any version, with its JSON pointer, in document order. */
function entityIds(doc){
 const out=[];
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   out.push([c.id,path+'/id']);
   for(const key of ['points',...CURVES,'constraints'])(c[key]??[]).forEach((x,j)=>out.push([x.id,`${path}/${key}/${j}/id`]));
  }else if(c.op==='split_side'){if(c.id!==undefined)out.push([c.id,path+'/id']);c.children.forEach((x,j)=>out.push([x,`${path}/children/${j}`]));}
  else if(c.op!=='set_dimension'){out.push([c.id,path+'/id']);if(createsBody(c))out.push([c.body,path+'/body']);}
 });
 (doc.workplanes??[]).forEach((w,i)=>out.push([w.id,`/workplanes/${i}/id`]));
 (doc.conditions??[]).forEach((c,i)=>out.push([c.id,`/conditions/${i}/id`]));
 return out;
}

function claim(doc,prefix,taken){
 let n=doc.next_id;
 while(taken.has(prefix+n))n++;
 if(n>=MAX_SAFE)fail('CAD_RANGE','/next_id');
 doc.next_id=n+1;taken.add(prefix+n);return prefix+n;
}

/** Version 1-3 to version 4 (version 4 contract section 9). The input is left unchanged. */
function upgradeLegacy(doc){
 checkLegacy(doc);
 const ids=entityIds(doc),taken=new Set(ids.map(([id])=>id));
 const out={format:doc.format,version:4,name:doc.name,unit:doc.unit,
  next_id:1+Math.max(0,...ids.map(([id])=>typeof id==='string'?suffix(id):0)),workplanes:[],commands:[],conditions:[]};
 const lengths=new Map();
 for(const [i,c] of doc.commands.entries()){
  if(c.op==='set_dimension'){
   if(!lengths.has(c.target))fail('CAD_ID_UNKNOWN',`/commands/${i}/target`,'A dimension edit names a length that does not exist.');
   lengths.get(c.target).value=c.value;continue;
  }
  const copy=structuredClone(c);
  if(copy.op==='sketch')for(const r of copy.constraints)if(r.kind==='length')lengths.set(r.id,r);
  // the v1-3 constraint order of a split command is kept apart from its new ID
  out.commands.push(copy.op==='split_side'?{op:'split_side',id:claim(out,'split',taken),line:copy.line,children:copy.children}:copy);
 }
 for(const c of doc.fixed_temperatures??[])
  out.conditions.push({id:claim(out,'bc',taken),kind:'fixed_temperature',kelvin:c.kelvin,faces:[c.face],unresolved:[]});
 for(const c of doc.pending_temperatures??[])
  out.conditions.push({id:claim(out,'bc',taken),kind:'fixed_temperature',kelvin:c.kelvin,faces:[],
   unresolved:[{face:c.face,reason:c.reason,candidates:[...c.candidates]}]});
 return out;
}

/**
 * Version 4 to version 5 (contract section 12): each sketch gains empty arcs and circles, each
 * extrusion operation new and flip false, in the key order a version 5 writer uses. Nothing else
 * changes. The input is left unchanged.
 */
function upgradeV4(doc){
 const commands=doc.commands.map(c=>{
  const copy=structuredClone(c);
  if(c.op==='sketch')return {op:'sketch',id:copy.id,plane:copy.plane,points:copy.points,lines:copy.lines,arcs:[],circles:[],constraints:copy.constraints};
  if(c.op==='extrude')return {op:'extrude',id:copy.id,sketch:copy.sketch,body:copy.body,operation:'new',depth:copy.depth,flip:false};
  return copy;
 });
 return {format:doc.format,version:CAD_DOCUMENT_VERSION,name:doc.name,unit:doc.unit,next_id:doc.next_id,
  workplanes:structuredClone(doc.workplanes),commands,conditions:structuredClone(doc.conditions)};
}

/** A document of version 1-4 as a version 5 copy: checked against its own grammar, then upgraded. */
export function upgradeCadDocument(doc){
 if(doc?.version===4)return upgradeV4(validateCadDocument(doc,4));
 return upgradeV4(upgradeLegacy(doc));
}

function checkPlane(w,path,scale,grammar){
 if(isObject(w)&&Object.hasOwn(w,'on_face')){
  if(grammar===4){shape(w,path,['id','on_face']);text(w.id,path+'/id');fail('CAD_PLANE_UNSUPPORTED',path+'/on_face');}
  shape(w,path,['id','on_face','offset']);text(w.id,path+'/id');
  if(typeof w.on_face!=='string'||!w.on_face||w.on_face.length>300)fail('CAD_SCHEMA',path+'/on_face');
  number(w.offset,path+'/offset');
  if(Math.abs(w.offset*scale)>1e6)fail('CAD_RANGE',path+'/offset');
  return;
 }
 shape(w,path,['id','origin','x_axis','normal']);text(w.id,path+'/id');
 vector(w.origin,path+'/origin',3);vector(w.x_axis,path+'/x_axis',3);vector(w.normal,path+'/normal',3);
 if(w.origin.some(c=>Math.abs(c*scale)>1e6))fail('CAD_RANGE',path+'/origin');
 const norm=v=>Math.hypot(...v),x=norm(w.x_axis),z=norm(w.normal);
 if(!(x>0)||!(z>0)||!Number.isFinite(x)||!Number.isFinite(z))fail('CAD_PLANE_INVALID',path);
 const dot=w.x_axis.reduce((s,c,i)=>s+c*w.normal[i],0)/(x*z);
 if(!(Math.abs(dot)<=1e-9))fail('CAD_PLANE_INVALID',path);
}

/** The feature part of a face reference <body>/<feature>/...; '' if it has none. */
export const referenceFeature=ref=>ref.split('/')[1]??'';

/**
 * Check a document of the current version (contract sections 1-6 and 11), or of version 4 with
 * `grammar` 4; throws a CadDocumentError with a code and a JSON pointer.
 */
export function validateCadDocument(doc,grammar=CAD_DOCUMENT_VERSION){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(doc.version!==grammar)fail('CAD_VERSION','/version');
 shape(doc,'',['format','version','name','unit','next_id','workplanes','commands','conditions']);
 if(typeof doc.name!=='string'||!doc.name||doc.name.length>256)fail('CAD_SCHEMA','/name');
 if(!Object.hasOwn(CAD_UNITS,doc.unit))fail('CAD_UNIT','/unit');
 if(!Number.isSafeInteger(doc.next_id)||doc.next_id<1)fail('CAD_SCHEMA','/next_id');
 const scale=CAD_UNITS[doc.unit];
 list(doc.workplanes,'/workplanes',32).forEach((w,i)=>checkPlane(w,'/workplanes/'+i,scale,grammar));
 checkCommands(doc.commands,grammar);
 list(doc.conditions,'/conditions',130).forEach((c,i)=>{
  const q='/conditions/'+i;
  shape(c,q,['id','kind','kelvin','faces','unresolved']);text(c.id,q+'/id');
  if(c.kind!=='fixed_temperature')fail('CAD_SCHEMA',q+'/kind',`Unknown CAD condition ${JSON.stringify(c.kind)}.`);
  number(c.kelvin,q+'/kelvin');
  list(c.faces,q+'/faces',128).forEach((f,j)=>{if(typeof f!=='string'||!f||f.length>300)fail('CAD_SCHEMA',`${q}/faces/${j}`);});
  if(new Set(c.faces).size!==c.faces.length)fail('CAD_SCHEMA',q+'/faces','A condition lists the same face twice.');
  list(c.unresolved,q+'/unresolved',128).forEach((u,j)=>{
   const p=`${q}/unresolved/${j}`;shape(u,p,['face','reason','candidates']);
   if(typeof u.face!=='string'||!u.face||u.face.length>300)fail('CAD_SCHEMA',p+'/face');
   if(!REASONS.includes(u.reason))fail('CAD_SCHEMA',p+'/reason');
   list(u.candidates,p+'/candidates',128).forEach((x,k)=>{if(typeof x!=='string'||!x||x.length>300)fail('CAD_SCHEMA',`${p}/candidates/${k}`);});
  });
 });
 // identifiers: syntax, one namespace, no dangling reference
 const seen=new Map();
 for(const [id,path] of entityIds(doc)){
  if(!ID.test(id))fail('CAD_ID_INVALID',path);
  if(seen.has(id))fail('CAD_ID_DUPLICATE',path,`The CAD ID ${JSON.stringify(id)} is used twice.`);
  seen.set(id,path);
 }
 checkFeatures(doc,scale,grammar);
 const owner=new Map();
 doc.conditions.forEach((c,i)=>{
  if(!(c.kelvin>=1&&c.kelvin<=2000))fail('CAD_RANGE',`/conditions/${i}/kelvin`,'Fixed temperature must be between 1 and 2000 K');
  c.faces.forEach((f,j)=>{
   if(owner.has(f))fail('CAD_CONDITION_OVERLAP',`/conditions/${i}/faces/${j}`);
   owner.set(f,c.id);
  });
 });
 return doc;
}
function length(value,scale,path){
 const mm=value*scale;
 if(!(mm>=1e-5&&mm<=1e6))fail('CAD_RANGE',path,'Dimension must be between 0.00001 and 1000000 mm');
}

/**
 * Where each command-level entity is defined: sketches, features, the bodies that features create
 * and sketch lines, each by command index. Workplanes and conditions are not in the command order.
 */
function definitions(doc){
 const sketches=new Map(),features=new Map(),bodies=new Map(),lines=new Map();
 doc.commands.forEach((c,i)=>{
  if(c.op==='sketch'){if(!sketches.has(c.id))sketches.set(c.id,i);for(const l of c.lines)if(!lines.has(l.id))lines.set(l.id,i);}
  else if(c.op!=='split_side'&&c.op!=='set_dimension'){
   if(!features.has(c.id))features.set(c.id,i);
   if(createsBody(c)&&!bodies.has(c.body))bodies.set(c.body,i);
  }
 });
 return {sketches,features,bodies,lines};
}

/** The references between commands, and the sketch contents (contract sections 4-6). */
function checkFeatures(doc,scale,grammar){
 const v5=grammar===5,defs=definitions(doc),planes=new Map(doc.workplanes.map(w=>[w.id,w]));
 const used=new Set(),consumed=new Map();
 // a name defined by a later command is out of order; a name defined nowhere is unknown
 const earlier=(table,id,i,path,field)=>{
  const at=table.get(id);
  if(at!==undefined&&at<i)return;
  if(at!==undefined&&v5)fail('CAD_FEATURE_ORDER',path,`Command ${i} refers to ${JSON.stringify(id)}, which a later command defines.`);
  fail('CAD_ID_UNKNOWN',path+field);
 };
 // a body that an earlier boolean consumed no longer exists (contract section 6)
 const alive=(body,i,path)=>{
  if(consumed.has(body))fail('CAD_FEATURE_ORDER',path,`Command ${i} names ${JSON.stringify(body)}, which ${consumed.get(body)} consumed.`,
   {body,consumed_by:consumed.get(body)});
 };
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   if(Object.hasOwn(CAD_PLANES,c.plane)){/* a built-in plane */}
   else if(!planes.has(c.plane))fail('CAD_ID_UNKNOWN',path+'/plane',`The sketch plane ${JSON.stringify(c.plane)} does not exist.`);
   else if(v5&&Object.hasOwn(planes.get(c.plane),'on_face')){
    const feature=referenceFeature(planes.get(c.plane).on_face),at=defs.features.get(feature);
    if(at!==undefined&&at>=i)fail('CAD_FEATURE_ORDER',path,`Sketch ${c.id} lies on a face of ${feature}, which a later command makes.`);
   }
   checkSketch(c,path,scale);
  }else if(c.op==='extrude'||c.op==='revolve'||c.op==='hole'){
   earlier(defs.sketches,c.sketch,i,path,'/sketch');
   if(v5&&used.has(c.sketch))fail('CAD_SKETCH_REUSED',path,`Sketch ${c.sketch} is used by two features.`);
   used.add(c.sketch);
   if(!createsBody(c)){earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);}
   if(c.op==='extrude')length(c.depth,scale,path+'/depth');
   if(c.op==='revolve'){
    const sketch=doc.commands[defs.sketches.get(c.sketch)];
    if(!['x','y'].includes(c.axis)&&!sketch.lines.some(l=>l.id===c.axis))fail('CAD_ID_UNKNOWN',path+'/axis');
    if(!(c.angle>0&&c.angle<=360))fail('CAD_RANGE',path+'/angle','A revolve angle must be above 0 and at most 360 degrees.');
   }
   if(c.op==='hole'){length(c.diameter,scale,path+'/diameter');if(c.depth!=='through')length(c.depth,scale,path+'/depth');}
  }else if(c.op==='boolean'){
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   c.tools.forEach((t,k)=>{earlier(defs.bodies,t,i,path,`/tools/${k}`);alive(t,i,path);});
   for(const t of c.tools)consumed.set(t,c.id);
  }else if(c.op==='split_side')earlier(defs.lines,c.line,i,path,'/line');
 });
}

/** A sketch refers only to its own entities; values within their bounds. */
function checkSketch(c,path,scale){
 const points=new Set(c.points.map(p=>p.id)),lines=new Set(c.lines.map(l=>l.id));
 const round=new Set([...(c.arcs??[]),...(c.circles??[])].map(x=>x.id)),curves=new Set([...lines,...round]);
 const own=(set,id,at)=>{if(!set.has(id))fail('CAD_ID_UNKNOWN',at);};
 c.points.forEach((p,j)=>{if(p.xy.some(v=>Math.abs(v*scale)>1e6))fail('CAD_RANGE',`${path}/points/${j}/xy`);});
 c.lines.forEach((l,j)=>{for(const k of ['start','end'])own(points,l[k],`${path}/lines/${j}/${k}`);});
 (c.arcs??[]).forEach((a,j)=>{for(const k of ['center','start','end'])own(points,a[k],`${path}/arcs/${j}/${k}`);});
 (c.circles??[]).forEach((o,j)=>{own(points,o.center,`${path}/circles/${j}/center`);length(o.r,scale,`${path}/circles/${j}/r`);});
 c.constraints.forEach((r,j)=>{
  const q=`${path}/constraints/${j}`;
  if(r.point!==undefined)own(points,r.point,q+'/point');
  if(r.from!==undefined)own(points,r.from,q+'/from');
  if(r.to!==undefined)own(new Set([...points,...lines]),r.to,q+'/to');
  if(r.line!==undefined)own(lines,r.line,q+'/line');
  if(r.curve!==undefined)own(r.kind==='point_on'?curves:round,r.curve,q+'/curve');
  r.points?.forEach((x,k)=>own(points,x,`${q}/points/${k}`));
  r.lines?.forEach((x,k)=>own(lines,x,`${q}/lines/${k}`));
  if(r.curves){
   r.curves.forEach((x,k)=>own(r.kind==='concentric'?round:curves,x,`${q}/curves/${k}`));
   const straight=r.curves.filter(x=>lines.has(x)).length;
   if((r.kind==='equal'&&straight===1)||(r.kind==='tangent'&&straight===2))
    fail('CAD_SCHEMA',q+'/curves',`A ${r.kind} constraint cannot join these two curves.`);
  }
  if(CAD_LENGTH_KINDS.includes(r.kind))length(r.value,scale,q+'/value');
  if(r.kind==='coordinate'&&Math.abs(r.value*scale)>1e6)fail('CAD_RANGE',q+'/value');
  if(r.kind==='angle'&&!(r.value>0&&r.value<180))fail('CAD_RANGE',q+'/value','An angle constraint must lie strictly between 0 and 180 degrees.');
 });
}

/** A CAD document of any supported version as a validated version 5 copy. */
export function readCadDocument(doc){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(Number.isInteger(doc.version)&&doc.version>CAD_DOCUMENT_VERSION)fail('CAD_VERSION_NEWER','/version',
  `This CAD document is version ${doc.version}, newer than this Studio reads (version ${CAD_DOCUMENT_VERSION}). Open it in a newer Studio.`);
 if([1,2,3,4].includes(doc.version))return validateCadDocument(upgradeCadDocument(doc));
 if(doc.version!==CAD_DOCUMENT_VERSION)fail('CAD_VERSION','/version');
 return validateCadDocument(structuredClone(doc));
}

/**
 * The document with next_id past the integer suffix of each given ID (version 4 contract section 2,
 * the rule an upgrade applies): an operation that adds an entity under an ID it was given calls
 * this, so no later <prefix><n> from next_id can equal that ID. Returns a new object.
 */
export function reserveIds(doc,ids){
 let next=doc.next_id;
 for(const id of ids)if(typeof id==='string')next=Math.max(next,suffix(id)+1);
 return next===doc.next_id?{...doc}:{...doc,next_id:next};
}

/** New entity IDs <prefix><n> from next_id, never reusing an earlier one (contract section 2). */
export function allocateIds(doc,prefixes){
 const next={...doc},taken=new Set(entityIds(doc).map(([id])=>id));
 const ids=prefixes.map(prefix=>claim(next,prefix,taken));
 return {doc:next,ids};
}

/**
 * The conditions of a document of any version, one item per face: fixed {id, face, kelvin} and
 * pending {id, face, kelvin, reason, candidates}. Transitional view for the version 3 editing
 * functions; version 1-3 items carry no id.
 */
export function conditionItems(doc){
 if(!Array.isArray(doc?.conditions))return {fixed:(doc?.fixed_temperatures??[]).map(c=>({...c})),
  pending:(doc?.pending_temperatures??[]).map(c=>({...c,candidates:[...c.candidates]}))};
 const fixed=[],pending=[];
 for(const c of doc.conditions){
  for(const face of c.faces)fixed.push({id:c.id,face,kelvin:c.kelvin});
  for(const u of c.unresolved)pending.push({id:c.id,face:u.face,kelvin:c.kelvin,reason:u.reason,candidates:[...u.candidates]});
 }
 return {fixed,pending};
}

/**
 * A version 4 document whose conditions are the given items, grouped by condition id and value.
 * Items without an id, or whose value differs from the rest of their condition, get a new
 * condition. Conditions keep their order; a condition with neither faces nor unresolved items is
 * kept as it was.
 */
export function withConditionItems(doc,fixed,pending){
 let next={...doc};
 const groups=new Map(),order=[];
 const previous=new Map((doc.conditions??[]).map((c,i)=>[c.id,i]));
 const group=item=>{
  let id=item.id;
  if(id===undefined||(groups.has(id)&&groups.get(id).kelvin!==item.kelvin)){
   const made=allocateIds(next,['bc']);next=made.doc;id=made.ids[0];
  }
  if(!groups.has(id)){groups.set(id,{id,kind:'fixed_temperature',kelvin:item.kelvin,faces:[],unresolved:[]});order.push(id);}
  return groups.get(id);
 };
 for(const f of fixed){const g=group(f);if(!g.faces.includes(f.face))g.faces.push(f.face);}
 for(const p of pending)group(p).unresolved.push({face:p.face,reason:p.reason,candidates:[...p.candidates]});
 const kept=(doc.conditions??[]).filter(c=>!c.faces.length&&!c.unresolved.length&&!groups.has(c.id));
 for(const c of kept){groups.set(c.id,structuredClone(c));order.push(c.id);}
 const rank=id=>previous.has(id)?previous.get(id):Infinity;
 const sorted=order.map((id,i)=>[id,i]).sort((a,b)=>rank(a[0])-rank(b[0])||a[1]-b[1]).map(([id])=>groups.get(id));
 return {...next,conditions:sorted};
}
