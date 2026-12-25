// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Adding a STEP or IGES file to an open assembly (docs/packages/simcase/cad_document_v16.md section 27): Studio's
// editing only, on the construction of section 4.2.2 and the assembly's own `files` (section 4.2.4). One call is one
// history entry; the refusals come before any part is read and leave the document as it was.
import {validateCadDocument,documentBytes,fileDigest,CadDocumentError,CAD_DOCUMENT_LIMIT,CAD_UNITS,CAD_FILE_LIMIT,
 CAD_ASSEMBLY_LIMITS,cadPartBodies,cadPartDocument} from './workspace-cad-schema.mjs';
import {offersAssembly,stepAssemblyPieces,STEP_ASSEMBLY_LIMITS} from './workspace-cad-step-assembly.mjs';

const HEAD=['format','version','kind','name','unit','next_id'];
const NAME_LIMIT=80;
const cut=name=>{const s=[...String(name??'')].slice(0,NAME_LIMIT).join('');return s.trim()?s:null;};
const stem=fileName=>{const base=String(fileName??'').split(/[\\/]/).pop()??'',dot=base.lastIndexOf('.');return cut(dot>0?base.slice(0,dot):base)??'Part';};
const sameList=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
/** What a part definition reads from a file: [item, occurrence, unplaced] of each import naming it, in order. */
const readsOf=(part,file)=>part.commands.filter(c=>c.op==='import'&&c.file===file).map(c=>JSON.stringify([c.item,c.occurrence??[],!!c.unplaced]));
const onlyReads=(part,file)=>part.commands.length>0&&part.commands.every(c=>c.op==='import'&&c.file===file);
const identity=p=>{const t=p?.translation??[0,0,0],r=p?.rotation;return JSON.stringify([t.map(Number),r?[r.axis,r.angle]:null]);};
/** A listing solid's width along x in mm, from its bounding box; null without one. */
const widthOf=(solids,items)=>{
 let lo=Infinity,hi=-Infinity;
 for(const {item,occurrence} of items){const s=solids.find(x=>x.item===item&&sameList(x.occurrence??[],occurrence??[]));const b=s?.measure?.bbox;
  if(!Array.isArray(b?.min)||!Array.isArray(b?.max))return null;lo=Math.min(lo,b.min[0]);hi=Math.max(hi,b.max[0]);}
 return hi>lo?hi-lo:null;
};
const refuse=(code,message,params)=>{throw new CadDocumentError(code,'',message,params);};

/**
 * Add the file `name` (its decoded `text`, its listing `listing`) to the assembly `doc`. `solids`: the solids the user
 * chose, [{item, occurrence}], for a file without a tree (null where it has one). Returns {doc, parts, instances, notice}:
 * the new part definitions' and instances' IDs in document order, and notice {fixed: the new instances, each held by a
 * `fixed` constraint; beside: [{instance, of, distance}] instances set beside one of the same part definition, distance
 * in the document's unit; enclosures: the enclosure features of the assembly, which do not enclose what is added}.
 */
export function addCadFile(doc,{name,text,listing,solids=null}){
 if(doc?.kind!=='assembly')refuse('CAD_SCHEMA','A file is added to an assembly; make the part an assembly first.',{});
 const {bytes,sha256}=fileDigest(text);
 // the same text is held once: in the assembly's files or a part definition's
 const own=(doc.files??[]).find(f=>f.sha256===sha256);
 const holder=own?null:doc.parts.find(p=>(p.files??[]).some(f=>f.sha256===sha256))??null;
 const held=own??holder?.files.find(f=>f.sha256===sha256)??null;
 let next=doc.next_id;const take=prefix=>`${prefix}${next++}`;
 const file=held?held.id:take('file');
 const listed=Array.isArray(listing?.solids)?listing.solids:[];
 // the new pieces: section 4.2.2's for a file with a tree, else one part definition of the chosen solids
 let pieces;
 if(offersAssembly(listing))pieces=stepAssemblyPieces(name,listing,{file,take,checkLimits:false});
 else{
  // each chosen solid as the part import takes it (version 16 sections 4.1, 4.4 and 4.9): its name and colour, accepted
  // as read, or followed by its repair in the same part definition
  const chosen=(solids??[]).map(s=>({...s,item:s.item,occurrence:[...(s.occurrence??[])]}));
  if(!chosen.length)refuse('CAD_SCHEMA','Choose at least one solid of the file.',{});
  const units=new Set(chosen.map(c=>listed.find(s=>s.item===c.item&&sameList(s.occurrence??[],c.occurrence))?.unit??null));
  const unit=units.size===1&&!units.has(null)&&Object.hasOwn(CAD_UNITS,[...units][0])?[...units][0]:'mm';
  let n=1;const commands=[];
  for(const {item,occurrence,name:label,appearance,accept,repair} of chosen){
   const body=`body${n+1}`,shown=cut(label);
   commands.push({op:'import',id:`import${n}`,file,body,item,occurrence,surfaces:'analytic',...(accept==='kernel_check'?{accept}:{}),
    ...(shown?{name:shown}:{}),...(Array.isArray(appearance?.color)?{appearance:{color:[...appearance.color]}}:{})});
   n+=2;
   if(repair&&Number.isFinite(repair.gap_mm)){commands.push({op:'repair',id:`repair${n}`,body,gap_mm:repair.gap_mm,...(repair.patch_holes?{patch_holes:true}:{})});n+=1;}
  }
  const pid=take('partdef'),iid=take('inst');
  pieces={unit,name:stem(name),parts:[{id:pid,name:stem(name),next_id:n,files:[],workplanes:[],commands}],
   instances:[{id:iid,name:stem(name),part:pid}],constraints:[{id:take('ac'),kind:'fixed',instance:iid}]};
 }
 // a product the assembly already reads from this file gives instances of its part definition, no new one
 const reuse=new Map();
 for(const p of pieces.parts){
  const reads=readsOf(p,file);
  const same=doc.parts.find(q=>onlyReads(q,file)&&sameList(readsOf(q,file),reads));
  if(same)reuse.set(p.id,same.id);
 }
 const parts=pieces.parts.filter(p=>!reuse.has(p.id));
 const scale=CAD_UNITS[pieces.unit]/CAD_UNITS[doc.unit];
 const beside=[],placed=[];
 const instances=pieces.instances.map(x=>{
  const part=reuse.get(x.part)??x.part;
  let placement=x.placement?{...x.placement,...(x.placement.translation?{translation:x.placement.translation.map(t=>t*scale)}:{})}:null;
  // an instance that would stand exactly on one of the same definition is set beside it along x by 1.1 times its
  // width, and further by the same step while that place is taken too (a third copy goes past the second)
  if(reuse.has(x.part)){
   const standing=[...doc.instances,...placed];
   const at=pl=>standing.find(y=>y.part===part&&identity(y.placement)===identity(pl));
   const on=at(placement);
   const items=pieces.parts.find(p=>p.id===x.part).commands.map(c=>({item:c.item,occurrence:c.occurrence}));
   const w=on?widthOf(listed,items):null;
   if(on&&w!==null){
    const d=1.1*w/CAD_UNITS[doc.unit],t=placement?.translation??[0,0,0];
    let k=0;
    do{k++;placement={...(placement??{}),translation:[t[0]+k*d,t[1],t[2]]};}while(at(placement));
    beside.push({instance:x.id,of:on.id,distance:k*d});
   }
  }
  placed.push({part,placement});
  return {...x,part,...(placement?{placement}:{})};
 }).map(({id,name:n,part,source,placement})=>({id,...(n?{name:n}:{}),part,...(source?{source}:{}),...(placement?{placement}:{})}));
 // refusals, in the contract's order (the placement one came from the construction)
 const allFiles=[...(doc.files??[]),...doc.parts.flatMap(p=>p.files??[])];
 const total=allFiles.reduce((k,f)=>k+f.bytes,0)+(held?0:bytes);
 if(total>CAD_FILE_LIMIT)refuse('CAD_IMPORT',`The files would hold ${total} bytes, more than ${CAD_FILE_LIMIT}.`,{reason:'size',bytes:total,limit:CAD_FILE_LIMIT});
 const instanceCount=doc.instances.length+instances.length,partCount=doc.parts.length+parts.length;
 if(instanceCount>STEP_ASSEMBLY_LIMITS.instances||partCount>STEP_ASSEMBLY_LIMITS.part_definitions)
  refuse('CAD_IMPORT',`The assembly would have ${instanceCount} instances of ${partCount} parts, over its limits.`,
   {reason:'assembly_size',instances:instanceCount,instance_limit:STEP_ASSEMBLY_LIMITS.instances,part_definitions:partCount,part_definition_limit:STEP_ASSEMBLY_LIMITS.part_definitions});
 // the live bodies of each part definition, as the version 13 limit counts them (cadAssemblyBodies)
 const view={...doc,files:[...(doc.files??[]),...(held?(holder?[held]:[]):[{id:file,name,sha256,bytes,text}])]};
 const byPart=new Map([...doc.parts,...parts].map(p=>[p.id,cadPartBodies(cadPartDocument(view,p)).length]));
 const bodies=[...doc.instances,...instances].reduce((k,x)=>k+(byPart.get(x.part)??0),0);
 if(bodies>CAD_ASSEMBLY_LIMITS.bodies)refuse('CAD_ASSEMBLY_LIMIT',`The assembly would have ${bodies} bodies, more than ${CAD_ASSEMBLY_LIMITS.bodies}.`,
  {reason:'bodies',count:bodies,limit:CAD_ASSEMBLY_LIMITS.bodies});
 // the file: added to the assembly's files, or moved up from the part definition that holds it when a new part
 // definition reads it too (section 27.2); a product read again moves nothing
 let files=[...(doc.files??[])],docParts=doc.parts;
 if(!held)files.push({id:file,name,sha256,bytes,text});
 else if(holder&&parts.some(p=>p.commands.some(c=>c.file===file))){
  files.push(held);
  docParts=doc.parts.map(p=>p===holder?{...p,files:p.files.filter(f=>f.id!==file)}:p);
 }
 const kept=instances.map(x=>x.id),constraints=pieces.constraints.filter(c=>kept.includes(c.instance));
 const out={...Object.fromEntries(HEAD.map(k=>[k,doc[k]])),next_id:next,...(files.length?{files}:{}),
  parts:[...docParts,...parts.map(p=>({id:p.id,name:p.name,next_id:p.next_id,files:p.files,workplanes:p.workplanes,commands:p.commands}))],
  instances:[...doc.instances,...instances],constraints:[...doc.constraints,...constraints],
  ...Object.fromEntries(Object.entries(doc).filter(([k])=>![...HEAD,'files','parts','instances','constraints'].includes(k)))};
 const size=documentBytes(out);
 if(size>CAD_DOCUMENT_LIMIT)refuse('CAD_SIZE',`The assembly would hold ${size} bytes without the files' text, more than ${CAD_DOCUMENT_LIMIT}.`,{bytes:size,limit:CAD_DOCUMENT_LIMIT});
 const enclosures=doc.parts.flatMap(p=>p.commands.filter(c=>c.op==='enclosure').map(c=>({part:p.id,feature:c.id})));
 return {doc:validateCadDocument(out),parts:parts.map(p=>p.id),instances:kept,notice:{fixed:kept,beside,enclosures}};
}

const g=x=>String(Number(Number(x).toPrecision(6)));
/**
 * The notice of an add (addCadFile's result `added` on the assembly `doc` it gave), {en, ko}: what was added, that each new
 * instance is held by `fixed` (a place, not a structural support), the instances set beside one of the same part, and
 * the enclosures that do not enclose what was added.
 */
export function addFileNotice(fileName,added){
 const d=added.doc,n=added.parts.length,m=added.instances.length,unit=d.unit;
 // an instance by its name and ID: the same file again gives instances of the same names
 const name=id=>{const n=d.instances.find(x=>x.id===id)?.name;return n&&n!==id?`${n} (${id})`:id;};
 const partName=id=>d.parts.find(p=>p.id===id)?.name??id;
 const en=[`Added ${fileName} to the assembly: ${n} part definition${n===1?'':'s'} and ${m} instance${m===1?'':'s'}. Each new instance is held by a fixed constraint where the file places it; a fixed constraint holds its place and is no structural support. Delete it to place the instance by mates.`];
 const ko=[`${fileName}을(를) 조립체에 더했습니다: 부품 정의 ${n}개와 인스턴스 ${m}개. 새 인스턴스는 각각 파일이 놓은 자리에 고정 구속으로 붙잡혀 있습니다. 고정 구속은 자리를 붙잡을 뿐 구조 해석의 지지가 아닙니다. 메이트로 배치하려면 그 구속을 지우세요.`];
 for(const b of added.notice.beside){
  en.push(`${name(b.instance)} is set ${g(b.distance)} ${unit} beside ${name(b.of)} along x: the file would put it exactly on it.`);
  ko.push(`${name(b.instance)}은(는) 파일대로라면 ${name(b.of)}에 정확히 겹치므로, x 방향으로 ${g(b.distance)} ${unit} 옆에 두었습니다.`);
 }
 for(const e of added.notice.enclosures){
  en.push(`The enclosure ${e.feature} of ${partName(e.part)} encloses that part only: what was added stands outside it.`);
  ko.push(`${partName(e.part)}의 둘러싼 영역 ${e.feature}은(는) 그 부품만 둘러쌉니다. 더한 것은 그 밖에 있습니다.`);
 }
 return {en:en.join(' '),ko:ko.join(' ')};
}
