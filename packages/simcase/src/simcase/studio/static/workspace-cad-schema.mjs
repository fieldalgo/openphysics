// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 4 (docs/packages/simcase/cad_document_v4.md): validation, the in-memory
// upgrade of versions 1-3, identifier allocation and the per-face view of conditions.
export const CAD_DOCUMENT_VERSION=4;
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
};
/** A document error: a stable code, a JSON pointer into the document and an English sentence. */
export class CadDocumentError extends Error{
 constructor(code,path='',message=MESSAGES[code]){super(message);this.name='CadDocumentError';this.code=code;this.path=path;}
}
const fail=(code,path,message)=>{throw new CadDocumentError(code,path,message);};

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

// ---- the version 1-3 grammar, checked before an upgrade ----------------------------------------
const OPS3={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','line','children'],set_dimension:['op','target','value']};
const OPS4={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','id','line','children']};
const RULES={fixed:['id','kind','point'],origin:['id','kind','point'],horizontal:['id','kind','line'],
 vertical:['id','kind','line'],length:['id','kind','line','value']};
const REASONS=['split','merge','deleted'];

function checkCommands(commands,ops){
 list(commands,'/commands',128).forEach((c,i)=>{
  const path='/commands/'+i;
  if(!isObject(c)||!Object.hasOwn(ops,c.op))fail('CAD_SCHEMA',path+'/op',`Unknown CAD command ${JSON.stringify(c?.op)}.`);
  shape(c,path,ops[c.op]);
  for(const key of ['id','plane','sketch','body','line','target'])if(Object.hasOwn(c,key))text(c[key],pointer(path,key));
  if(c.op==='sketch'){
   list(c.points,path+'/points',64).forEach((p,j)=>{shape(p,`${path}/points/${j}`,['id','xy']);text(p.id,`${path}/points/${j}/id`);vector(p.xy,`${path}/points/${j}/xy`,2);});
   list(c.lines,path+'/lines',64).forEach((l,j)=>{const q=`${path}/lines/${j}`;shape(l,q,['id','start','end']);for(const k of ['id','start','end'])text(l[k],q+'/'+k);});
   list(c.constraints,path+'/constraints',192).forEach((r,j)=>{
    const q=`${path}/constraints/${j}`;
    if(!isObject(r)||!Object.hasOwn(RULES,r.kind))fail('CAD_SCHEMA',q+'/kind',`Unknown CAD constraint ${JSON.stringify(r?.kind)}.`);
    shape(r,q,RULES[r.kind]);for(const k of ['id','point','line'])if(Object.hasOwn(r,k))text(r[k],q+'/'+k);
    if(r.kind==='length')number(r.value,q+'/value');
   });
  }
  if(c.op==='extrude')number(c.depth,path+'/depth');
  if(c.op==='set_dimension')number(c.value,path+'/value');
  if(c.op==='split_side'){list(c.children,path+'/children',2);if(c.children.length!==2)fail('CAD_SCHEMA',path+'/children');c.children.forEach((x,j)=>text(x,`${path}/children/${j}`));}
 });
}

function checkLegacy(doc){
 shape(doc,'',['format','version','name','unit','commands'],['fixed_temperatures','pending_temperatures']);
 text(doc.name,'/name');
 if(!['mm','m'].includes(doc.unit))fail('CAD_UNIT','/unit');
 checkCommands(doc.commands,OPS3);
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

/** Every entity ID in a document of any version, with its JSON pointer. */
function entityIds(doc){
 const out=[];
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   out.push([c.id,path+'/id']);
   for(const key of ['points','lines','constraints'])c[key].forEach((x,j)=>out.push([x.id,`${path}/${key}/${j}/id`]));
  }else if(c.op==='extrude')out.push([c.id,path+'/id'],[c.body,path+'/body']);
  else if(c.op==='split_side'){if(c.id!==undefined)out.push([c.id,path+'/id']);c.children.forEach((x,j)=>out.push([x,`${path}/children/${j}`]));}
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

/** Version 1-3 to version 4 (contract section 9). The input is left unchanged. */
export function upgradeCadDocument(doc){
 checkLegacy(doc);
 const ids=entityIds(doc),taken=new Set(ids.map(([id])=>id));
 const out={format:doc.format,version:CAD_DOCUMENT_VERSION,name:doc.name,unit:doc.unit,
  next_id:1+Math.max(0,...ids.map(([id])=>typeof id==='string'?suffix(id):0)),workplanes:[],commands:[],conditions:[]};
 const lengths=new Map(),sketches=[];
 for(const [i,c] of doc.commands.entries()){
  if(c.op==='set_dimension'){
   if(!lengths.has(c.target))fail('CAD_ID_UNKNOWN',`/commands/${i}/target`,'A dimension edit names a length that does not exist.');
   lengths.get(c.target).value=c.value;continue;
  }
  const copy=structuredClone(c);
  if(copy.op==='sketch'){sketches.push(copy);for(const r of copy.constraints)if(r.kind==='length')lengths.set(r.id,r);}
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

function checkPlane(w,path,scale){
 if(isObject(w)&&Object.hasOwn(w,'on_face')){shape(w,path,['id','on_face']);text(w.id,path+'/id');fail('CAD_PLANE_UNSUPPORTED',path+'/on_face');}
 shape(w,path,['id','origin','x_axis','normal']);text(w.id,path+'/id');
 vector(w.origin,path+'/origin',3);vector(w.x_axis,path+'/x_axis',3);vector(w.normal,path+'/normal',3);
 if(w.origin.some(c=>Math.abs(c*scale)>1e6))fail('CAD_RANGE',path+'/origin');
 const norm=v=>Math.hypot(...v),x=norm(w.x_axis),z=norm(w.normal);
 if(!(x>0)||!(z>0)||!Number.isFinite(x)||!Number.isFinite(z))fail('CAD_PLANE_INVALID',path);
 const dot=w.x_axis.reduce((s,c,i)=>s+c*w.normal[i],0)/(x*z);
 if(!(Math.abs(dot)<=1e-9))fail('CAD_PLANE_INVALID',path);
}

/** Check a version 4 document (contract sections 1-6 and 8); throws a CadDocumentError. */
export function validateCadDocument(doc){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(doc.version!==CAD_DOCUMENT_VERSION)fail('CAD_VERSION','/version');
 shape(doc,'',['format','version','name','unit','next_id','workplanes','commands','conditions']);
 if(typeof doc.name!=='string'||!doc.name||doc.name.length>256)fail('CAD_SCHEMA','/name');
 if(!Object.hasOwn(CAD_UNITS,doc.unit))fail('CAD_UNIT','/unit');
 if(!Number.isSafeInteger(doc.next_id)||doc.next_id<1)fail('CAD_SCHEMA','/next_id');
 const scale=CAD_UNITS[doc.unit];
 list(doc.workplanes,'/workplanes',32).forEach((w,i)=>checkPlane(w,'/workplanes/'+i,scale));
 checkCommands(doc.commands,OPS4);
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
 const planes=new Set(doc.workplanes.map(w=>w.id)),sketchIds=new Set(),lineIds=new Set();
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   if(!Object.hasOwn(CAD_PLANES,c.plane)&&!planes.has(c.plane))fail('CAD_ID_UNKNOWN',path+'/plane',`The sketch plane ${JSON.stringify(c.plane)} does not exist.`);
   const points=new Set(c.points.map(p=>p.id)),lines=new Set(c.lines.map(l=>l.id));
   c.points.forEach((p,j)=>{if(p.xy.some(v=>Math.abs(v*scale)>1e6))fail('CAD_RANGE',`${path}/points/${j}/xy`);});
   c.lines.forEach((l,j)=>{for(const k of ['start','end'])if(!points.has(l[k]))fail('CAD_ID_UNKNOWN',`${path}/lines/${j}/${k}`);});
   c.constraints.forEach((r,j)=>{
    const q=`${path}/constraints/${j}`;
    if(r.point!==undefined&&!points.has(r.point))fail('CAD_ID_UNKNOWN',q+'/point');
    if(r.line!==undefined&&!lines.has(r.line))fail('CAD_ID_UNKNOWN',q+'/line');
    if(r.kind==='length')length(r.value,scale,q+'/value');
   });
   sketchIds.add(c.id);for(const l of lines)lineIds.add(l);
  }else if(c.op==='extrude'){
   if(!sketchIds.has(c.sketch))fail('CAD_ID_UNKNOWN',path+'/sketch');
   length(c.depth,scale,path+'/depth');
  }else if(c.op==='split_side'&&!lineIds.has(c.line))fail('CAD_ID_UNKNOWN',path+'/line');
 });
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

/** A CAD document of any supported version as a validated version 4 copy. */
export function readCadDocument(doc){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(Number.isInteger(doc.version)&&doc.version>CAD_DOCUMENT_VERSION)fail('CAD_VERSION_NEWER','/version',
  `This CAD document is version ${doc.version}, newer than this Studio reads (version ${CAD_DOCUMENT_VERSION}). Open it in a newer Studio.`);
 if([1,2,3].includes(doc.version))return validateCadDocument(upgradeCadDocument(doc));
 if(doc.version!==CAD_DOCUMENT_VERSION)fail('CAD_VERSION','/version');
 return validateCadDocument(structuredClone(doc));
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
