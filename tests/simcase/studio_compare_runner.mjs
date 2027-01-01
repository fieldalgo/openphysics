// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Two runs compared (workspace-physics2d-compare.mjs), for test_studio_physics2d_compare.py:
// node studio_compare_runner.mjs <static dir URL> < {records: [...], pairs: [{a, b, instant, names, stale, cut}]}
// Each answer: the comparison (without its records), the difference record's arrays (or null), the difference
// record's cut line and the two runs' own cut lines when the pair gives one.
const base=process.argv[2];
const cmp=await import(new URL('workspace-physics2d-compare.mjs',base));
const cl=await import(new URL('workspace-physics2d-cutline.mjs',base));
let text='';for await(const chunk of process.stdin)text+=chunk;
const request=JSON.parse(text),records=request.records;
const out=request.pairs.map(p=>{try{
 const a=records[p.a],b=records[p.b],c=cmp.compareRuns(a,b,{instant:p.instant??0,names:p.names??['Run 1','Run 2'],stale:p.stale??[false,false]});
 if(!c.ok)return {comparison:c};
 const [ra,rb]=c.records,diff=cmp.differenceRecord(ra,rb);delete c.records;
 const arrays=diff?{fields:Object.fromEntries(diff.fields.map(f=>[f.name,{values:Array.from(f.array),range:f.range??null,title:f.title,colour:f.colour??null}])),
  vector:diff.vector?Array.from(diff.vector.array):null}:null;
 const cells=c.values.map(r=>cmp.differenceCells(r));
 const answer={comparison:c,cells,arrays};
 if(p.cut){if(diff)answer.diffCut=cl.cutLine(diff,p.cut[0],p.cut[1]);const pair=cmp.cutPair(ra,rb,p.cut[0],p.cut[1]);
  answer.pair=pair;answer.own=[cl.cutLine(ra,p.cut[0],p.cut[1]),cl.cutLine(rb,p.cut[0],p.cut[1])];}
 return answer;}catch(e){return {error:e.message,stack:String(e.stack)};}});
process.stdout.write(JSON.stringify(out));
