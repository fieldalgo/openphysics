// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Change records for CAD topology edits (CAD document contract, sections 5 and 6).
//
// changeRecord(before, after) compares two documents by entity ID, never by kernel face
// index or position, and returns [{from, to}] items, each with the complete parent and
// child face sets, including faces that carry no condition. It covers:
//   - adding or removing a side split;
//   - outline edits that insert or remove sketch vertices (a side splits or sides merge);
//   - a split line whose direction reverses (each child follows its physical half);
//   - deleting the extrusion (every face has no successor).
// With the protocol 3 face tables of both replays it also adds items from the worker's
// `sources`, for faces the kernel itself split or merged.

function parts(doc){
 const sketch=doc?.commands?.find(c=>c.op==='sketch'),extrude=doc?.commands?.find(c=>c.op==='extrude');
 if(!sketch||!extrude)return null;
 const prefix=[extrude.body,extrude.id,sketch.id].join('/');
 const lines=new Map(sketch.lines.map(l=>[l.id,[l.start,l.end]]));
 const splits=new Map(doc.commands.filter(c=>c.op==='split_side').map(c=>[c.line,c.children]));
 return {prefix,lines,splits};
}

const side=(p,id)=>`${p.prefix}/side/${id}`;
/** The faces a sketch line sweeps in this document: its two halves, or the whole side. */
const faces=(p,line)=>(p.splits.get(line)??[line]).map(id=>side(p,id));
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);

/** The closed outline as steps {line, from, to} in walking order, or null if it is not one loop. */
function loop(lines){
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

/** Items from protocol 3 sources: a source whose faces differ between the two replies. */
function sourceItems(beforeTable,afterTable){
 const carriers=table=>{
  const map=new Map();
  for(const f of table||[])for(const s of f.sources||[]){
   if(!map.has(s))map.set(s,[]);map.get(s).push(f);
  }
  return map;
 };
 const was=carriers(beforeTable),is=carriers(afterTable),items=[];
 for(const [source,old] of was){
  const now=is.get(source)||[];
  const one=list=>list.length===1&&list[0].sources.length===1&&list[0].reference;
  if(one(old)&&one(now)&&old[0].reference===now[0].reference)continue;
  if(!is.has(source))continue; // A source that left the document is the outline record's.
  items.push({from:old.map(f=>f.reference).filter(Boolean),to:now.map(f=>f.reference).filter(Boolean)});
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
 * The change record from `before` to `after`. `tables` may give the protocol 3 face tables
 * ({beforeTable, afterTable}) of both replays.
 */
export function changeRecord(before,after,{beforeTable=null,afterTable=null}={}){
 const p=parts(before),q=parts(after);
 if(!p)return [];
 const all=[`${p.prefix}/start`,`${p.prefix}/end`,...[...p.lines.keys()].flatMap(l=>faces(p,l))];
 if(!q||q.prefix!==p.prefix)return complete(all.map(r=>({from:[r],to:[]})));
 const items=outlineItems(p,q);
 if(beforeTable&&afterTable)items.push(...sourceItems(beforeTable,afterTable));
 return complete(items);
}
