// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// STEP import and export in Studio (cad_document_v7.md sections 3, 4 and 9): the strict reading of a
// chosen file, the size limit of a model's files, the solid list of the worker's --step-list reply,
// and the export file name. The document operations (adding a file with its imports in one history
// entry, reusing a file of the same SHA-256) are track A's.

/** The files of a document hold at most this many bytes together (section 3). */
export const FILES_LIMIT=10485760;

/** A refusal in the shape the workers and readers use. */
const refusal=(reason,params={})=>Object.assign(new Error(`CAD_IMPORT ${reason}`),{name:'CadRefusal',code:'CAD_IMPORT',params:{reason,...params},path:''});

// C0 controls other than TAB, LF and CR: JSON writers in JavaScript and Python escape them
// differently, which would break byte stability. DEL and C1 are written unescaped by both.
const CONTROL=/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/;

/**
 * The text of a chosen STEP file, decoded strictly from its bytes: UTF-8 that refuses invalid
 * sequences and keeps a byte order mark and every carriage return. Throws CAD_IMPORT encoding for a
 * file that does not decode or holds a control character other than TAB, LF and CR; nothing is
 * converted or corrected.
 */
export function decodeStepFile(bytes){
 let text;
 try{text=new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(bytes);}
 catch{throw refusal('encoding');}
 if(CONTROL.test(text))throw refusal('encoding');
 return text;
}

/** The UTF-8 length of a text. */
export const utf8Bytes=text=>new TextEncoder().encode(text).length;

/**
 * Check the files limit before a request: the total of the document's files with a new text of
 * `bytes` (a file whose sha256 a document entry already has adds nothing). Throws CAD_IMPORT size
 * {bytes, limit}.
 */
export function checkFilesLimit(doc,bytes,sha256=null){
 const files=doc?.files??[];
 if(sha256&&files.some(f=>f.sha256===sha256))return;
 const total=files.reduce((n,f)=>n+(f.bytes??0),0)+bytes;
 if(total>FILES_LIMIT)throw refusal('size',{bytes:total,limit:FILES_LIMIT});
}

const fmt=(x,digits=6)=>Number.isFinite(x)?Number(x.toPrecision(digits)):null;

/**
 * The rows of the solid list from a --step-list reply, in reader order. Each row: {key, item,
 * occurrence, path (the product names along the occurrence, for display), name, closed, faces,
 * volume_mm3, area_mm2, size_mm (bounding box extents), validation (the file's own properties, when
 * present, with the relative differences from the measures), pickable}. Only closed solids can be
 * picked (an open one would be refused with CAD_IMPORT open).
 */
export function solidRows(reply){
 return (reply?.solids??[]).map(s=>{
  const box=s.bbox_mm,size=box?.min&&box?.max?box.max.map((v,i)=>fmt(v-box.min[i])):null;
  const v=s.validation??null,diff=(own,measured)=>Number.isFinite(own)&&Number.isFinite(measured)&&own!==0?fmt((measured-own)/own,3):null;
  return {key:`${s.item}@${(s.occurrence??[]).join('.')}`,item:s.item,occurrence:s.occurrence??[],path:s.names??[],name:s.name??'',
   closed:!!s.closed,faces:s.faces??null,volume_mm3:fmt(s.volume_mm3),area_mm2:fmt(s.area_mm2),size_mm:size,
   validation:v?{...v,volume_diff:diff(v.volume_mm3,s.volume_mm3),area_diff:diff(v.area_mm2,s.area_mm2)}:null,pickable:!!s.closed};
 });
}

/** The picked rows as import selections, in the order listed (one import each, section 4). */
export const pickedSelections=(rows,picked)=>rows.filter(r=>r.pickable&&picked.has(r.key)).map(r=>({item:r.item,occurrence:[...r.occurrence]}));

/** The name of a new model made from a file: the file name without its extension (section 4). */
export function modelNameOf(fileName){
 const base=String(fileName).split(/[\\/]/).pop()||'Imported model',dot=base.lastIndexOf('.');
 return (dot>0?base.slice(0,dot):base)||'Imported model';
}

/** The default export file name: the model name with .step (section 9). Characters that file
 * systems refuse become underscores. */
export const exportFileName=doc=>`${String(doc?.name||'model').replace(/[\\/:*?"<>|\u0000-\u001F]/g,'_')}.step`;

/** What repair did to an imported body, from the model reply's import.repaired, as {en, ko} lines;
 * an empty list when nothing was repaired. */
export function repairLines(repaired){
 if(!repaired)return [];
 const r=repaired,out=[];
 const n=(k,en,ko)=>{const c=Array.isArray(r[k])?r[k].length:r[k];if(Number.isFinite(c)&&c>0)out.push({en:`${en}: ${c}`,ko:`${ko}: ${c}`});};
 n('rebuilt','Rebuilt items','다시 만든 항목');n('sewn','Sewn edges','꿰맨 모서리');n('healed','Healed items','고친 항목');
 n('moved','Moved items','옮긴 항목');n('grown','Grown items','늘린 항목');
 if(Number.isFinite(r.largest_gap_mm)&&r.largest_gap_mm>0)out.push({en:`Largest gap closed: ${fmt(r.largest_gap_mm,3)} mm`,ko:`메운 가장 큰 틈: ${fmt(r.largest_gap_mm,3)} mm`});
 return out;
}
