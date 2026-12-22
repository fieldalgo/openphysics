// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Change records for CAD topology edits (CAD document contract version 4 section 6,
// version 5 sections 7 and 9).
//
// changeRecord(before, after) compares two documents by entity ID, never by kernel face
// index or position, and returns [{from, to}] items, each with the complete parent and
// child face sets, including faces that carry no condition. From the documents alone it covers:
//   - adding or removing a side split;
//   - outline edits that insert or remove sketch vertices (a side splits or sides merge);
//   - a split line whose direction reverses (each child follows its physical half);
//   - deleting a feature, or changing the operation of an extrusion or a revolve: every face
//     of that feature has no successor;
//   - a body consumed by a boolean, or released when the boolean goes: each face of it keeps
//     its source and only the body part of its reference changes (one parent, one child).
// With the face tables of both replays (protocol 3 `face_table`, or protocol 4 `bodies`) it
// also adds an item for each source whose faces differ: faces the kernel itself split, merged,
// trimmed away or moved to another body. A successor that has no reference (a piece of a split
// face, or a merged face) is named by an unnamed token `?<body>#<index>`, valid only within this
// record: it is never a reference, never a candidate and never takes a condition, so a condition
// on its parent becomes unresolved (`split` or `merge`) with no candidates.
//
// Version 9 (cad_document_v9.md section 5) names a sweep's walls by its profile's curves and a loft's by
// its first section's, so the extrusion's outline rules apply to them; a loft whose other sections
// change their curves, or gain or lose one, ends its walls, and a new profile or first section ends
// every face of the feature.
//
// Version 8 (cad_document_v8.md section 5) adds the copy rule: every item that a rule above gives
// for a feature is repeated, in the same record, for each pattern copy of that feature
// (<body>/<pattern>/<k>/<tail>) and for the inner wall of each shell that hollows it
// (<body>/<shell>/inner/<tail>); and from the documents alone: a pattern deleted, a feature removed
// from a pattern or a lowered count ends those copies' faces, and a shell deleted or a face added
// to its open faces ends the inner walls (and that face).

import {applyChangeRecord} from './workspace-cad-selection.mjs';

const commandsOf=doc=>Array.isArray(doc?.commands)?doc.commands:[];
const sketchById=(doc,id)=>commandsOf(doc).find(c=>c.op==='sketch'&&c.id===id);
const FEATURES=new Set(['extrude','revolve','hole','sweep','loft']);
/** The sketch whose curves name a feature's faces: its sketch, or a loft's first section (version 9
 * section 5). */
const profileOf=f=>f?.op==='loft'?f.sections?.[0]?.sketch:f?.sketch;
const featureById=(doc,id)=>commandsOf(doc).find(c=>FEATURES.has(c.op)&&c.id===id);
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const solid=c=>!c.construction;

/** The body that holds the faces made in `body` once every command has run: a boolean that
 * consumes a body passes its faces to its own body. */
function holder(doc,body){
 for(const c of commandsOf(doc))if(c.op==='boolean'&&(c.tools||[]).includes(body))body=c.body;
 return body;
}

/** The parts of one extrusion feature that its references are made of. */
function parts(doc,extrude){
 const sketch=sketchById(doc,profileOf(extrude));
 if(!sketch)return null;
 const prefix=[holder(doc,extrude.body),extrude.id,sketch.id].join('/');
 const lines=new Map((sketch.lines||[]).filter(solid).map(l=>[l.id,[l.start,l.end]]));
 const others=[...(sketch.arcs||[]),...(sketch.circles||[])].filter(solid).map(c=>c.id);
 const splits=new Map(commandsOf(doc).filter(c=>c.op==='split_side'&&lines.has(c.line)).map(c=>[c.line,c.children]));
 return {prefix,lines,others,splits};
}

const side=(p,id)=>`${p.prefix}/side/${id}`;
/** The faces a sketch line sweeps in this document: its two halves, or the whole side. */
const faces=(p,line)=>(p.splits.get(line)??[line]).map(id=>side(p,id));

/** Every reference a feature's faces can carry in `doc`, from the document alone. */
function featureRefs(doc,f){
 const sketch=sketchById(doc,profileOf(f));
 if(!sketch)return [];
 const prefix=[holder(doc,f.body),f.id,sketch.id].join('/');
 if(f.op==='hole')return (sketch.points||[]).flatMap(pt=>[`${prefix}/wall/${pt.id}`,
  ...(f.depth==='through'?[]:[`${prefix}/floor/${pt.id}`])]);
 const p=parts(doc,f),caps=[`${prefix}/start`,`${prefix}/end`];
 return [...caps,...[...p.lines.keys()].flatMap(l=>faces(p,l)),...p.others.map(id=>side(p,id))];
}

/** The closed outline as steps {line, from, to} in walking order, or null if it is not one loop. */
function loop(lines){
 if(!lines.size)return null;
 const at=new Map();
 for(const [id,[a,b]] of lines)for(const q of [a,b]){if(!at.has(q))at.set(q,[]);at.get(q).push(id);}
 if([...at.values()].some(l=>l.length!==2))return null;
 const [first]=lines.keys(),steps=[];
 let line=first,point=lines.get(first)[0];
 for(let n=0;n<lines.size;n++){
  const [a,b]=lines.get(line),next=a===point?b:a;
  steps.push({line,from:point,to:next});
  point=next;line=at.get(point).find(x=>x!==line);
 }
 return line===first&&point===lines.get(first)[0]&&new Set(steps.map(s=>s.line)).size===lines.size?steps:null;
}

/** Cut the closed outline at the given points; each arc is {ends: 'u|v' or '', lines: [ids]}. */
function arcs(lines,cut){
 const steps=loop(lines);
 if(!steps)return [{ends:'',lines:[...lines.keys()]}];
 const k=steps.findIndex(s=>cut.has(s.from));
 if(k<0)return [{ends:'',lines:steps.map(s=>s.line)}];
 const result=[];let open=null;
 for(const s of [...steps.slice(k),...steps.slice(0,k)]){
  if(!open)open={start:s.from,lines:[]};
  open.lines.push(s.line);
  if(cut.has(s.to)){result.push({ends:[open.start,s.to].sort().join('|'),lines:open.lines});open=null;}
 }
 return result;
}

/** Items of one outline made of lines only (the version 4 outline record). */
function outlineItems(p,q){
 const items=[],cut=new Set([...p.lines.keys()].flatMap(id=>p.lines.get(id)).filter(x=>
  [...q.lines.values()].some(([a,b])=>a===x||b===x)));
 const old=arcs(p.lines,cut),now=arcs(q.lines,cut),left=[],right=[];
 const key=a=>a.ends||null;
 const unique=list=>{const n=new Map();for(const a of list)if(key(a))n.set(key(a),(n.get(key(a))||0)+1);return n;};
 const no=unique(old),nn=unique(now),matched=new Set();
 for(const a of old){
  const b=key(a)&&no.get(key(a))===1&&nn.get(key(a))===1?now.find(x=>key(x)===key(a)):null;
  if(!b){left.push(a);continue;}
  matched.add(b);
  const kept=a.lines.length===1&&same(a.lines,b.lines)&&
   [...p.lines.get(a.lines[0])].sort().join('|')===[...q.lines.get(b.lines[0])].sort().join('|');
  if(kept)items.push(...halfItems(p,q,a.lines[0]));
  else items.push({from:a.lines.flatMap(l=>faces(p,l)),to:b.lines.flatMap(l=>faces(q,l))});
 }
 right.push(...now.filter(b=>!matched.has(b)));
 if(left.length||right.length)items.push({from:left.flatMap(a=>a.lines.flatMap(l=>faces(p,l))),
  to:right.flatMap(b=>b.lines.flatMap(l=>faces(q,l)))});
 return items;
}

/** Items of a sketch that is not one loop of lines (arcs, circles, several loops): lines kept by
 * ID and ends compare their halves, a curve that is gone has no successor. Splits and merges of
 * such outlines come from the face tables. */
function curveItems(p,q){
 const items=[];
 for(const [id,ends] of p.lines){
  const now=q.lines.get(id);
  if(!now)items.push({from:faces(p,id),to:[]});
  else if([...ends].sort().join('|')===[...now].sort().join('|'))items.push(...halfItems(p,q,id));
  else items.push({from:faces(p,id),to:faces(q,id)});
 }
 for(const id of p.others)if(!q.others.includes(id))items.push({from:[side(p,id)],to:[]});
 return items;
}

/** One line kept between both documents: compare its halves by the point each touches. */
function halfItems(p,q,line){
 const was=p.splits.get(line),is=q.splits.get(line);
 if(!was&&!is)return [];
 if(!was||!is)return [{from:faces(p,line),to:faces(q,line)}];
 // Child 0 touches the authored start point of its line (contract section 5).
 const touching=(d,children)=>new Map(children.map((c,k)=>[d.lines.get(line)[k],c]));
 const before=touching(p,was),after=touching(q,is),items=[];
 for(const [point,child] of before){
  const successor=after.get(point);
  if(successor!==child)items.push({from:[side(p,child)],to:[side(q,successor)]});
 }
 return items;
}

/** The features of `before` whose faces have no successor in `after`: deleted, rebuilt on another
 * sketch or body, or with another operation (contract version 5 section 9). */
function ended(before,after){
 const gone=new Set();
 for(const f of commandsOf(before).filter(c=>FEATURES.has(c.op))){
  const g=featureById(after,f.id);
  // a sweep's profile or a loft's first section replaced is a rebuild on another sketch (version 9 section 5)
  if(!g||g.op!==f.op||profileOf(g)!==profileOf(f)||g.body!==f.body||(g.operation??'new')!==(f.operation??'new'))gone.add(f.id);
 }
 return gone;
}

// ---- version 8: pattern copies and shell inner walls (cad_document_v8.md section 5) ----------------
const bodyPart=r=>r.slice(0,r.indexOf('/'));
const tailPart=r=>r.slice(r.indexOf('/')+1);
/** A reference's copy k under a pattern, and its inner wall under a shell. */
const copyRef=(r,pattern,k)=>`${bodyPart(r)}/${pattern}/${k}/${tailPart(r)}`;
const innerRef=(r,shell)=>`${bodyPart(r)}/${shell}/inner/${tailPart(r)}`;
const indexOf=(doc,id)=>commandsOf(doc).findIndex(c=>c.id===id);
/** The number of copies (k = 1 to n) a pattern makes. */
const copyCount=p=>p.kind==='mirror'?1:Math.max(0,(p.count??1)-1);
/** The patterns of `doc` that repeat the feature `id`. */
const patternsOf=(doc,id)=>commandsOf(doc).filter(c=>c.op==='pattern'&&(c.features||[]).includes(id));
/** The shells of `doc` after command `index` whose body ends in `body` (they hollow the faces made before them). */
const shellsAfter=(doc,index,body)=>commandsOf(doc).filter((c,i)=>c.op==='shell'&&i>index&&holder(doc,c.body)===body);

/** Each item of feature `f` (an item's references are all of one feature) repeated for the copies of
 * the patterns that repeat `f`, then every one of these for the inner walls of the shells after them. */
function copyItems(before,after,items){
 const out=[];
 const inner=(item,index)=>{
  const body=bodyPart(item.from[0]??item.to[0]);
  for(const s of shellsAfter(before,index,body)){
   const kept=commandsOf(after).find(c=>c.op==='shell'&&c.id===s.id);
   out.push({from:item.from.map(r=>innerRef(r,s.id)),to:kept?item.to.map(r=>innerRef(r,s.id)):[]});
  }
 };
 for(const item of items){
  const ref=item.from[0]??item.to[0];
  if(ref===undefined)continue;
  const f=ref.split('/')[1];
  inner(item,indexOf(before,f));
  for(const p of patternsOf(before,f)){
   const now=patternsOf(after,f).find(c=>c.id===p.id),n=now?copyCount(now):0;
   for(let k=1;k<=copyCount(p);k++){
    const copy={from:item.from.map(r=>copyRef(r,p.id,k)),to:k<=n?item.to.map(r=>copyRef(r,p.id,k)):[]};
    out.push(copy);inner(copy,indexOf(before,p.id));
   }
  }
 }
 return out;
}

/** Pattern and shell edits from the documents alone: copies and inner walls that end. */
function bodyEditItems(before,after){
 const items=[];
 const ended=refs=>refs.forEach(r=>items.push({from:[r],to:[]}));
 for(const p of commandsOf(before).filter(c=>c.op==='pattern')){
  const now=commandsOf(after).find(c=>c.op==='pattern'&&c.id===p.id);
  for(const id of p.features||[]){
   const f=featureById(before,id);
   if(!f)continue;
   const first=now&&(now.features||[]).includes(id)?copyCount(now)+1:1;
   const shells=shellsAfter(before,indexOf(before,p.id),holder(before,p.body));
   for(let k=first;k<=copyCount(p);k++){
    const refs=featureRefs(before,f).map(r=>copyRef(r,p.id,k));
    ended(refs);for(const sh of shells)ended(refs.map(r=>innerRef(r,sh.id)));
   }
  }
 }
 for(const s of commandsOf(before).filter(c=>c.op==='shell')){
  const now=commandsOf(after).find(c=>c.op==='shell'&&c.id===s.id),at=indexOf(before,s.id),body=holder(before,s.body);
  if(!now){
   // every inner wall of the faces made before the shell, copies included
   for(const f of commandsOf(before).slice(0,at).filter(c=>FEATURES.has(c.op)&&holder(before,c.body)===body)){
    const refs=featureRefs(before,f);
    ended(refs.map(r=>innerRef(r,s.id)));
    for(const p of patternsOf(before,f.id).filter(p=>indexOf(before,p.id)<at))
     for(let k=1;k<=copyCount(p);k++)ended(refs.map(r=>innerRef(copyRef(r,p.id,k),s.id)));
   }
   continue;
  }
  const open=new Set(s.open||[]);
  for(const r of now.open||[])if(!open.has(r))ended([r,innerRef(r,s.id)]);
 }
 return items;
}

/** The curves of a sketch that make faces: its non-construction lines, arcs and circles. */
const curveCount=s=>[...(s?.lines??[]),...(s?.arcs??[]),...(s?.circles??[])].filter(solid).length;
/** Whether a loft keeps its other sections: the same sketches, in any order, with the same number of
 * curves each (version 9 section 5). */
function sameSections(before,f,after,g){
 const rest=(doc,x)=>(x.sections??[]).slice(1).map(s=>`${s.sketch}:${curveCount(sketchById(doc,s.sketch))}`).sort();
 const a=rest(before,f),b=rest(after,g);
 return a.length===b.length&&a.every((x,i)=>x===b[i]);
}

/** Items from the documents alone. */
function documentItems(before,after,gone){
 const items=[];
 for(const f of commandsOf(before).filter(c=>FEATURES.has(c.op))){
  const old=featureRefs(before,f);
  if(gone.has(f.id)){items.push(...old.map(r=>({from:[r],to:[]})));continue;}
  const g=featureById(after,f.id),now=new Set(featureRefs(after,g));
  const ho=holder(before,f.body),hn=holder(after,g.body);
  if(ho!==hn){
   // The faces move to another body: one parent, one child each (rule 3 then applies).
   const tail=r=>r.slice(r.indexOf('/'));
   for(const r of old){const n=hn+tail(r);if(now.has(n))items.push({from:[r],to:[n]});}
  }
  if(f.op==='loft'&&!sameSections(before,f,after,g)){
   // the other sections changed their curves, or a section came or went: the pairing may move, so
   // every wall ends and the caps keep their references (version 9 section 5)
   const caps=new Set([`${parts(before,f).prefix}/start`,`${parts(before,f).prefix}/end`]);
   items.push(...old.filter(r=>!caps.has(r)).map(r=>({from:[r],to:[]})));
  }
  else if(f.op==='extrude'||f.op==='sweep'||f.op==='loft'){
   // a sweep's walls are its profile's sides, a loft's its first section's (version 9 section 5)
   const p=parts(before,f),q=parts(after,g);
   items.push(...(loop(p.lines)&&loop(q.lines)&&!p.others.length&&!q.others.length?outlineItems(p,q):curveItems(p,q)));
  }
  else if(f.op==='hole'){
   const s=new Set((sketchById(after,g.sketch)?.points||[]).map(pt=>pt.id));
   for(const r of old)if(!s.has(r.split('/').at(-1))||!now.has(r.replace(/^[^/]*/,hn)))items.push({from:[r],to:[]});
  }
  else if(f.op==='revolve'){
   const p=parts(before,f),q=parts(after,g);
   for(const id of [...p.lines.keys(),...p.others])
    if(!q.lines.has(id)&&!q.others.includes(id))items.push({from:[side(p,id)],to:[]});
  }
 }
 return [...items,...copyItems(before,after,items),...bodyEditItems(before,after)];
}

/** A face table, a protocol 4 `bodies` list or a whole reply, as faces that know their body. */
function tableFaces(table){
 if(!table)return null;
 const list=Array.isArray(table)?table:Array.isArray(table.bodies)?table.bodies:table.face_table;
 if(!Array.isArray(list))return null;
 return list.flatMap(x=>Array.isArray(x?.face_table)?x.face_table.map(f=>({...f,body:x.id})):[x]);
}

/** The feature a source belongs to (contract version 5 section 7); a pattern copy's or a shell inner
 * wall's source (version 8 section 5) belongs to the feature of the source it repeats. */
function sourceFeature(doc,source){
 const [first,kind]=source.split('/'),op=commandsOf(doc).find(c=>c.id===first)?.op;
 if((op==='pattern'&&/^[1-9]\d*$/.test(kind))||(op==='shell'&&kind==='inner'))return sourceFeature(doc,source.split('/').slice(2).join('/'));
 // a sweep's or loft's source <feature>/<sketch>/<kind>/<curve> (version 9 section 5)
 if(op==='sweep'||op==='loft'||kind==='cap'||kind==='wall'||kind==='floor')return first;
 // version 16: a repair's patch, an enclosure's outer face and a cavity's wall belong to the feature
 if(op==='repair'||op==='enclosure'||op==='cavity')return first;
 return commandsOf(doc).find(c=>FEATURES.has(c.op)&&c.sketch===first)?.id;
}

/** Items from the sources of both replays: a source whose faces differ. */
function sourceItems(before,beforeFaces,afterFaces,gone){
 const carriers=table=>{
  const map=new Map();
  for(const f of table)for(const s of f.sources||[]){
   if(!map.has(s))map.set(s,[]);map.get(s).push(f);
  }
  return map;
 };
 const token=f=>`?${f.body??''}#${f.index}`;
 const was=carriers(beforeFaces),is=carriers(afterFaces),items=[];
 for(const [source,old] of was){
  if(gone.has(sourceFeature(before,source)))continue;
  const now=is.get(source)||[];
  const one=list=>list.length===1&&list[0].sources.length===1&&list[0].reference;
  if(one(old)&&one(now)&&old[0].reference===now[0].reference)continue;
  const from=old.map(f=>f.reference).filter(Boolean);
  if(from.length)items.push({from,to:now.map(f=>f.reference||token(f))});
 }
 return items;
}

/** Join items that share a parent or a child, so each lists complete parent and child sets. */
function complete(items){
 const parent=new Map(),find=x=>{while(parent.get(x)!==x){parent.set(x,parent.get(parent.get(x)));x=parent.get(x);}return x;};
 const add=x=>{if(!parent.has(x))parent.set(x,x);};
 for(const {from,to} of items){
  const nodes=[...from.map(r=>'from:'+r),...to.map(r=>'to:'+r)];
  nodes.forEach(add);
  for(const n of nodes.slice(1))parent.set(find(n),find(nodes[0]));
 }
 const groups=new Map();
 for(const {from,to} of items){
  const nodes=[...from.map(r=>'from:'+r),...to.map(r=>'to:'+r)];
  if(!nodes.length)continue;
  const root=find(nodes[0]);
  if(!groups.has(root))groups.set(root,{from:new Set(),to:new Set()});
  from.forEach(r=>groups.get(root).from.add(r));to.forEach(r=>groups.get(root).to.add(r));
 }
 return [...groups.values()].map(g=>({from:[...g.from].sort(),to:[...g.to].sort()}))
  .filter(g=>g.from.length&&!(g.from.length===1&&g.to.length===1&&g.from[0]===g.to[0]))
  .sort((a,b)=>a.from[0]<b.from[0]?-1:1);
}

/**
 * The change record from `before` to `after`. The face tables of both replays may be given as
 * `{beforeTable, afterTable}` or `{tables: {before, after}}`; each is a protocol 3 `face_table`,
 * a protocol 4 `bodies` list or a whole worker reply.
 */
export function changeRecord(before,after,{beforeTable=null,afterTable=null,tables=null}={}){
 const gone=ended(before,after);
 const items=documentItems(before,after,gone);
 const old=tableFaces(tables?.before??beforeTable),now=tableFaces(tables?.after??afterTable);
 if(old&&now)items.push(...sourceItems(before,old,now,gone));
 return complete(items);
}

/** The references of a protocol 4 reply's faces. */
const referencesOf=reply=>new Set((tableFaces(reply)||[]).map(f=>f.reference).filter(Boolean));

/**
 * The document after an edit with the conditions of `before` transferred (contract version 5
 * section 9: every editing operation computes its change record and applies the transfer rule in
 * the same step). `beforeReply` is the worker's reply for `before` (or null when it had no solid),
 * `afterReply` the reply for `after` replayed without conditions, since a condition may still name
 * a face the edit removed. The one path is changeRecord → applyChangeRecord.
 */
export function transferRecorded(before,beforeReply,after,afterReply){
 const record=changeRecord(before,after,beforeReply&&afterReply?{tables:{before:beforeReply,after:afterReply}}:{});
 const live=referencesOf(afterReply);
 return applyChangeRecord(before,after,record,{exists:ref=>live.has(ref)});
}

/**
 * transferRecorded with the replay done here: `request(doc)` returns (or resolves to) the worker's
 * reply for a document. Resolves to {ok: true, doc, reply} with `reply` the replay of `after`
 * without conditions, or, when that replay is refused, to the refusal {ok: false, refused, code,
 * path, params}: the edit is refused and nothing else changes.
 */
export async function transferThroughEdit(before,beforeReply,after,request){
 // a request that throws (a stopped wait, CAD_CANCELLED, or a failed connection) is a refusal: nothing changes
 let afterReply;
 try{afterReply=await request({...after,conditions:[]});}
 catch(e){return {ok:false,refused:e?.message??String(e),code:e?.code??null,path:null,params:e?.params??null};}
 if(!afterReply?.ok){
  const {refused=null,code=null,path=null,params=null}=afterReply||{};
  return {ok:false,refused,code,path,params};
 }
 return {ok:true,doc:transferRecorded(before,beforeReply,after,afterReply),reply:afterReply};
}
