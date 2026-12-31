// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The assembly document Studio builds from a STEP file's listing (docs/packages/simcase/cad_document_v16.md section
// 4.2.2), with no request of its own: one part definition per product, reading the product's items once at its first
// occurrence, unplaced (section 4.2.3); one instance per occurrence, with its `source` and the listing's placement,
// held by one `fixed` constraint; the file's text once, in the assembly's `files` (section 4.2.4). The refusals come
// before any part is read: a placement that mirrors or scales, the assembly limits, and a document over 128 KiB.
import {validateCadDocument,documentBytes,CAD_DOCUMENT_VERSION,fileDigest,CadDocumentError,CAD_DOCUMENT_LIMIT,CAD_UNITS,CAD_SURFACES_VERSION,
 CAD_STEP_ASSEMBLY_SINCE} from './workspace-cad-schema.mjs';

/** Version 13's limits on an assembly (section 9), which a file's tree must meet (version 16 section 4.2.2). */
export const STEP_ASSEMBLY_LIMITS=Object.freeze({instances:64,part_definitions:32});
const NAME_LIMIT=80;

/** Whether a listing offers the assembly: its `tree` holds at least one occurrence (section 4.2.1). */
export const offersAssembly=listed=>Array.isArray(listed?.tree?.occurrences)&&listed.tree.occurrences.length>0
 &&Array.isArray(listed.tree.products);

/** A name cut to 80 characters at a character boundary, or null when it is empty or only spaces. */
function cut(name){
 const s=[...String(name??'')].slice(0,NAME_LIMIT).join('');
 return s.trim()?s:null;
}
/** The name of the file without its extension (from its last dot), as section 4.2.2 names the file's part definition. */
function fileStem(fileName){
 const base=String(fileName??'').split(/[\\/]/).pop()??'',dot=base.lastIndexOf('.');
 return cut(dot>0?base.slice(0,dot):base)??'Part';
}
const sameOccurrence=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
/** A colour the section 4.1 rule takes: three values in [0, 1]. */
const colourOf=c=>Array.isArray(c)&&c.length===3&&c.every(x=>Number.isFinite(x)&&x>=0&&x<=1)?[...c]:null;

/**
 * The document of section 4.2.2 from a STEP file (`fileName`, its decoded `text`) and its listing `listed` (the
 * --step-list reply, with `tree` and `solids`). Returns an assembly document of the current version, checked by the
 * reader (version 16 section 4.2.2 brought the tree; a later version writes its own number).
 * Refusals, all before any part is read, as CadDocumentError: CAD_IMPORT `placement` {reason, occurrence,
 * determinant, scale} for the first occurrence whose placement is not rigid (`placement` null); CAD_IMPORT
 * `assembly_size` {reason, instances, instance_limit, part_definitions, part_definition_limit}; CAD_SIZE {bytes,
 * limit} for a document over 128 KiB without the file's text.
 */
/**
 * The part definitions, instances and fixed constraints of section 4.2.2 for the file `fileName` and its listing, the
 * imports naming `file` and every ID made by `take(prefix)`: {unit, name, parts, instances, constraints}. The placement
 * refusal always; the assembly limits unless `checkLimits` is false (an add to an assembly counts after the add).
 */
export function stepAssemblyPieces(fileName,listed,{file,take,checkLimits=true}){
 if(!offersAssembly(listed))throw new CadDocumentError('CAD_SCHEMA','','The file has no assembly tree; import its solids into a part.');
 const {products,occurrences}=listed.tree,solids=Array.isArray(listed.solids)?listed.solids:[];
 const bad=occurrences.find(o=>o.placement===null||o.placement===undefined);
 if(bad)throw new CadDocumentError('CAD_IMPORT','',`The placement [${bad.occurrence.join('.')}] mirrors or scales its part.`,
  {reason:'placement',occurrence:[...bad.occurrence],determinant:bad.determinant,scale:Array.isArray(bad.scale)?[...bad.scale]:bad.scale});
 // a product is a part definition when it occurs below a root; a root product that occurs nowhere else gives its
 // own solids to the file's part definition, placed, with the solids outside every product
 const below=new Set(occurrences.filter(o=>!o.root).map(o=>o.product));
 const shared=products.map((_,k)=>k).filter(k=>below.has(k));
 const placedRoots=occurrences.filter(o=>o.root&&!below.has(o.product));
 const outside=solids.filter(s=>Array.isArray(s.occurrence)&&s.occurrence.length===0);
 const fileItems=[...placedRoots.flatMap(o=>(products[o.product]?.items??[]).map(item=>({item,occurrence:[...o.occurrence]}))),
  ...outside.map(s=>({item:s.item,occurrence:[]}))];
 const instanced=occurrences.filter(o=>below.has(o.product));
 const partCount=shared.length+(fileItems.length?1:0),instanceCount=instanced.length+(fileItems.length?1:0);
 if(checkLimits&&(instanceCount>STEP_ASSEMBLY_LIMITS.instances||partCount>STEP_ASSEMBLY_LIMITS.part_definitions))
  throw new CadDocumentError('CAD_IMPORT','',`The file places ${instanceCount} instances of ${partCount} parts, over the assembly limits.`,
   {reason:'assembly_size',instances:instanceCount,instance_limit:STEP_ASSEMBLY_LIMITS.instances,
    part_definitions:partCount,part_definition_limit:STEP_ASSEMBLY_LIMITS.part_definitions});
 // the file's unit where every solid states one and the document can hold it (section 4.7), else mm
 const units=new Set(solids.map(s=>s.unit??null));
 const unit=units.size===1&&!units.has(null)&&Object.hasOwn(CAD_UNITS,[...units][0])?[...units][0]:'mm';
 const perUnit=CAD_UNITS[unit];
 const solidAt=(item,occurrence)=>solids.find(s=>s.item===item&&sameOccurrence(s.occurrence??[],occurrence))??null;
 const solidName=s=>{for(const n of [s?.name,Array.isArray(s?.names)?s.names.at(-1):null]){const c=cut(n);if(c)return c;}return null;};
 // one part definition's commands: an import per item, its name only where the solid's differs from the part's
 const partOf=(name,items,unplaced)=>{
  let n=1;const commands=[];
  for(const {item,occurrence} of items){
   const s=solidAt(item,occurrence),shown=solidName(s),color=colourOf(s?.color);
   commands.push({op:'import',id:`import${n}`,file,body:`body${n+1}`,item,occurrence:[...occurrence],
    ...(CAD_STEP_ASSEMBLY_SINCE>=CAD_SURFACES_VERSION?{surfaces:'analytic'}:{}),
    ...(shown&&shown!==name?{name:shown}:{}),...(color?{appearance:{color}}:{}),...(unplaced?{unplaced:true}:{})});
   n+=2;
  }
  return {name,next_id:n,files:[],workplanes:[],commands};
 };
 const parts=[],instances=[],constraints=[];
 const instance=(part,name,placement,source)=>{
  const id=take('inst');
  instances.push({id,name,part,...(source?{source}:{}),...(placement?{placement}:{})});
  constraints.push({id:take('ac'),kind:'fixed',instance:id});
 };
 // the file's own part definition first, with one instance at the identity, so its solids stay where the file draws them
 if(fileItems.length){
  const id=take('partdef'),name=fileStem(fileName);
  parts.push({id,...partOf(name,fileItems,false)});
  instance(id,name,null,null);
 }
 const partIds=new Map(),partNames=new Map();
 shared.forEach((k,i)=>{
  const first=occurrences.find(o=>o.product===k&&!o.root)??occurrences.find(o=>o.product===k);
  const id=take('partdef'),name=cut(products[k].name)??`Part ${parts.length+1}`;
  partIds.set(k,id);partNames.set(k,name);
  parts.push({id,...partOf(name,(products[k].items??[]).map(item=>({item,occurrence:[...first.occurrence]})),true)});
 });
 // the instances in the listing's order; a placement's translation divided once by the unit's millimetres, unrounded
 const unnamed=new Map();
 for(const o of instanced){
  const k=o.product;
  let name=cut(o.name);
  if(!name){const n=(unnamed.get(k)??0)+1;unnamed.set(k,n);name=`${partNames.get(k)} ${n}`;}
  let placement=null;
  if(Object.keys(o.placement).length){
   placement={};
   if(Array.isArray(o.placement.translation))placement.translation=o.placement.translation.map(x=>x/perUnit);
   if(o.placement.rotation)placement.rotation={axis:[...o.placement.rotation.axis],angle:o.placement.rotation.angle};
  }
  instance(partIds.get(k),name,placement,{file,occurrence:[...o.occurrence]});
 }
 return {unit,parts,instances,constraints,name:fileStem(fileName)};
}

/**
 * The document of section 4.2.2 from a STEP file (its pieces: stepAssemblyPieces).
 */
export function buildStepAssembly(fileName,text,listed){
 let next=1;const take=prefix=>`${prefix}${next++}`;
 const {bytes,sha256}=fileDigest(text),file=take('file');
 const {unit,parts,instances,constraints}=stepAssemblyPieces(fileName,listed,{file,take});
 const doc={format:'openphysics-cad',version:CAD_DOCUMENT_VERSION,kind:'assembly',name:fileStem(fileName),unit,next_id:next,
  files:[{id:file,name:fileName,sha256,bytes,text}],parts:parts.map(p=>({id:p.id,name:p.name,next_id:p.next_id,files:p.files,workplanes:p.workplanes,commands:p.commands})),
  instances,constraints,materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
 const size=documentBytes(doc);
 if(size>CAD_DOCUMENT_LIMIT)throw new CadDocumentError('CAD_SIZE','',`The assembly would hold ${size} bytes without the file's text, more than ${CAD_DOCUMENT_LIMIT}.`,
  {bytes:size,limit:CAD_DOCUMENT_LIMIT});
 return validateCadDocument(doc);
}
