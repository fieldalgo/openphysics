// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Replacing the STEP file of an assembly built from it (docs/packages/simcase/cad_document_v16.md section 4.3): one
// operation, one history entry and one notice over every part definition that reads the assembly's file. Products and
// instances are found in the new file by the names on their path; an instance the user did not move takes the new
// file's placement, one moved or freed of its fixed constraint keeps its own; a vanished occurrence keeps its last
// placement; a vanished product keeps the old text as a file of its own part definition.
import {validateCadDocument,fileDigest,isFileText,CadDocumentError,CAD_FILE_LIMIT,CAD_UNITS} from './workspace-cad-schema.mjs';
import {markCadOperationNotice} from './workspace-cad-physics.mjs';
import {cadRemapEffects} from './workspace-cad-features.mjs';

const sameList=(a,b)=>Array.isArray(a)&&Array.isArray(b)&&a.length===b.length&&a.every((x,i)=>x===b[i]);

/** The 3 x 3 matrix of a version 13 placement's rotation (`{axis, angle}` in degrees), the identity without one. */
export function rotationMatrix(placement){
 const turn=placement?.rotation;
 if(!turn)return [[1,0,0],[0,1,0],[0,0,1]];
 const n=Math.hypot(...turn.axis),[x,y,z]=turn.axis.map(a=>a/n),t=turn.angle*Math.PI/180,c=Math.cos(t),s=Math.sin(t),k=1-c;
 return [[c+x*x*k,x*y*k-z*s,x*z*k+y*s],[y*x*k+z*s,c+y*y*k,y*z*k-x*s],[z*x*k-y*s,z*y*k+x*s,c+z*z*k]];
}
/** A listing's placement in the document's unit: its translation divided once by the unit's millimetres (section 4.2.2). */
function inUnit(placement,perUnit){
 const out={};
 if(Array.isArray(placement?.translation))out.translation=placement.translation.map(x=>x/perUnit);
 if(placement?.rotation)out.rotation={axis:[...placement.rotation.axis],angle:placement.rotation.angle};
 return out;
}
/**
 * Whether two placements are equal within section 4.3's tolerances: each translation component within 1e-9 of the
 * model size, each entry of the two rotation matrices within 1e-12.
 */
export function samePlacement(a,b,modelSize){
 const ta=a?.translation??[0,0,0],tb=b?.translation??[0,0,0];
 if(ta.some((x,i)=>Math.abs(x-tb[i])>1e-9*modelSize))return false;
 const ra=rotationMatrix(a),rb=rotationMatrix(b);
 return ra.every((row,i)=>row.every((x,j)=>Math.abs(x-rb[i][j])<=1e-12));
}
/** The diagonal of the placed bounding box of a listing's solids, in mm (section 12's model size), or null. */
function diagonalMm(solids){
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(const s of solids??[]){const b=s?.measure?.bbox;if(!b?.min||!b?.max)continue;for(let i=0;i<3;i++){lo[i]=Math.min(lo[i],b.min[i]);hi[i]=Math.max(hi[i],b.max[i]);}}
 return lo[0]===Infinity?null:Math.hypot(...hi.map((v,i)=>v-lo[i]));
}
/**
 * Each occurrence of a listing's tree under the key that finds it in another listing: the product names of the parents on
 * its path (from the listing's `names` of its solids) and its own name, made unique by its rank among equal keys in
 * listing order. A product renamed in the new file keeps its occurrences' keys, since its own name is not in them.
 * Returns Map(key -> occurrence) and Map(path text -> key).
 */
function occurrenceKeys(listed){
 const byKey=new Map(),byPath=new Map(),count=new Map();
 for(const o of listed.tree.occurrences){
  const s=(listed.solids??[]).find(x=>sameList(x.occurrence??[],o.occurrence));
  const parents=Array.isArray(s?.names)?s.names.slice(0,-1):[];
  const base=JSON.stringify([...parents,o.name??'']),n=(count.get(base)??0)+1;count.set(base,n);
  const key=`${base}#${n}`;byKey.set(key,o);byPath.set(o.occurrence.join('.'),key);
 }
 return {byKey,byPath};
}

/**
 * Replace the text of an assembly's STEP file `file` (one of the assembly's own `files`, section 4.2.4) in one history
 * entry. `listed` is {before, after}, the --step-list replies (with `tree`) of the old and the new text. Every part
 * definition whose imports read the file is matched to a product of the new file through its first occurrence, and its
 * imports are pointed at the product's first occurrence in the new file, item for item in the product's order (an import
 * whose item number changes is remapped: its faces go unresolved on every instance of the part, as stage 7c section 1.4
 * does). An instance with `source` in the file is found by its occurrence and its `source.occurrence` rewritten; it takes
 * the new file's placement when it has a fixed constraint and its own placement equals the old file's (converted to the
 * document's unit, within section 4.3's tolerances), and keeps its own otherwise (`moved`). An instance whose occurrence
 * the new file no longer has keeps its placement and loses its `source` (`vanished`). A part definition whose product
 * vanished keeps the old text as a file of its own under a new ID (`kept_files`). The notice (cadOperationNotice) holds
 * {moved, vanished, kept_files, remapped}. Refusals: CAD_IMPORT `encoding`; CAD_IMPORT `size` {bytes, limit} when the
 * texts would exceed 10 MiB; CAD_IMPORT `renumbered` {part, import, item, occurrence, candidates} when a product's
 * solids differ in number; CAD_SCHEMA without both listings' trees.
 */
export function replaceCadAssemblyFile(doc,file,{name,text,listed=null}={}){
 if(doc?.kind!=='assembly')throw new CadDocumentError('CAD_SCHEMA','','This operation takes an assembly.',{file});
 if(typeof name!=='string'||!name)throw new CadDocumentError('CAD_SCHEMA','','A STEP file has a name.',{field:'name'});
 if(!isFileText(text))throw new CadDocumentError('CAD_IMPORT','','The STEP file is not UTF-8 text without control characters.',{reason:'encoding'});
 const at=(doc.files??[]).findIndex(f=>f.id===file);
 if(at<0)throw new CadDocumentError('CAD_ID_UNKNOWN','',`No STEP file ${JSON.stringify(file)}.`,{file});
 const old=doc.files[at],{bytes,sha256}=fileDigest(text);
 if(old.sha256===sha256&&old.bytes===bytes&&old.name===name)return doc;
 if(!listed?.before?.tree||!listed?.after?.tree)
  throw new CadDocumentError('CAD_SCHEMA','','Replacing an assembly\'s file needs the trees of both texts.',{file});
 const perUnit=CAD_UNITS[doc.unit]??1,modelSize=(diagonalMm(listed.before.solids)??1)/perUnit;
 const before=occurrenceKeys(listed.before),after=occurrenceKeys(listed.after);
 const firstOf=k=>listed.after.tree.occurrences.find(o=>o.product===k&&!o.root)??listed.after.tree.occurrences.find(o=>o.product===k);
 let next=doc.next_id;
 const notice={moved:[],vanished:[],kept_files:[],remapped:[]},remappedByPart=new Map();
 // the part definitions that read the file: each found in the new file through its first occurrence
 const parts=doc.parts.map(p=>{
  const imports=p.commands.filter(c=>c.op==='import'&&c.file===file);
  if(!imports.length)return p;
  const key=before.byPath.get(imports[0].occurrence.join('.'));
  const found=key?after.byKey.get(key):null;
  if(!found){
   // a vanished product: its part definition keeps the old text as its own file, under a new ID
   let id=`file${next++}`;while(p.files.some(f=>f.id===id)||doc.files.some(f=>f.id===id))id=`file${next++}`;
   notice.kept_files.push({part:p.id,file:id});
   return {...p,files:[...p.files,{id,name:old.name,sha256:old.sha256,bytes:old.bytes,text:old.text}],
    commands:p.commands.map(c=>c.op==='import'&&c.file===file?{...c,file:id}:c)};
  }
  const k0=listed.before.tree.occurrences.find(o=>sameList(o.occurrence,imports[0].occurrence))?.product;
  const items0=listed.before.tree.products[k0]?.items??[],items1=listed.after.tree.products[found.product]?.items??[];
  const first=firstOf(found.product);
  if(items0.length!==items1.length)throw new CadDocumentError('CAD_IMPORT','',`The new file's part for ${p.id} holds ${items1.length} solids, not ${items0.length}.`,
   {reason:'renumbered',part:p.id,import:imports[0].id,item:imports[0].item,occurrence:[...imports[0].occurrence],
    candidates:items1.map(item=>({item,occurrence:[...first.occurrence]}))});
  const remapped=[];
  const commands=p.commands.map(c=>{
   if(c.op!=='import'||c.file!==file)return c;
   const rank=items0.indexOf(c.item),item=rank<0?c.item:items1[rank];
   if(item!==c.item){remapped.push({id:c.id,body:c.body});notice.remapped.push({part:p.id,import:c.id,from:c.item,to:item});}
   return {...c,item,occurrence:[...first.occurrence]};
  });
  if(remapped.length)remappedByPart.set(p.id,remapped);
  return {...p,commands};
 });
 // the instances made from the file's occurrences
 const fixed=new Set(doc.constraints.filter(c=>c.kind==='fixed').map(c=>c.instance));
 const instances=doc.instances.map(x=>{
  if(x.source?.file!==file)return x;
  const key=before.byPath.get(x.source.occurrence.join('.')),o1=key?after.byKey.get(key):null;
  if(!o1){const {source,...rest}=x;notice.vanished.push(x.id);return rest;}
  const o0=before.byKey.get(key),was=inUnit(o0.placement,perUnit),now=inUnit(o1.placement,perUnit);
  const source={file,occurrence:[...o1.occurrence]};
  const {placement:mine,source:_,...rest}=x;
  const unmoved=fixed.has(x.id)&&samePlacement(mine??{},was,modelSize);
  if(!unmoved)notice.moved.push(x.id);
  const placement=unmoved?now:mine;
  return {...rest,source,...(placement&&Object.keys(placement).length?{placement}:{})};
 });
 const files=[...doc.files];files[at]={id:old.id,name,sha256,bytes,text};
 const total=files.reduce((s,f)=>s+f.bytes,0)+parts.reduce((s,p)=>s+(p.files??[]).reduce((t,f)=>t+f.bytes,0),0);
 if(total>CAD_FILE_LIMIT)throw new CadDocumentError('CAD_IMPORT','',`The STEP files would hold ${total} bytes, more than ${CAD_FILE_LIMIT}.`,
  {reason:'size',bytes:total,limit:CAD_FILE_LIMIT});
 let out={...doc,next_id:Math.max(doc.next_id,next),files,parts,instances};
 // stage 7c section 1.4: a remapped import's faces go unresolved on every instance of its part
 for(const [part,remapped] of remappedByPart)
  out=cadRemapEffects(out,remapped,{owners:out.instances.filter(i=>i.part===part).map(i=>i.id)});
 const kept=Object.fromEntries(Object.entries(notice).filter(([,v])=>v.length));
 const checked=validateCadDocument(out);
 return Object.keys(kept).length?markCadOperationNotice(checked,kept):checked;
}
