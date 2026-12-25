// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What the import sets by itself (cad_document_v16.md section 4.11): `read_fix`, a list in the import entry and on the
// listing's solid, one object per method that ran, apex then pole. The import's notice says, for each new body, what
// was set and by at most how much, after the surfaces' sentence and before the volume check; the dialog row says what
// the import will do; a list of another form, an empty one or none says nothing.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M,D;
test.before(async()=>{M=await import(root+'workspace-cad-import.mjs');D=await import(root+'workspace-cad-import-diagnostics.mjs');});
const APEX={method:'apex',rows:16,largest_move_mm:5.778334996173659e-06},POLE={method:'pole',vertices:1,largest_move_mm:0.0004};
const WR5={ratio:2.5,exceeds:true,volume_mm3:1015,mesh_volume_mm3:1000,bound_mm3:6};

test('the words of each method, in the list\'s order, with the count and the largest move',()=>{
 const t=M.readFixText([APEX,POLE],'body3');
 assert.equal(t.en,"body3: the tip of a cone surface was closed onto its apex (16 places, up to 0.00000578 mm); a sphere's pole points were set onto its pole (1 point, up to 0.0004 mm).");
 assert.equal(t.ko,'body3: 원뿔 면의 끝을 꼭짓점에 맞췄습니다(16곳, 가장 크게 0.00000578 mm). 구면의 극점을 맞췄습니다(1곳, 가장 크게 0.0004 mm).');
 assert.equal(M.readFixText([{...APEX,rows:1}],'body3').en,'body3: the tip of a cone surface was closed onto its apex (1 place, up to 0.00000578 mm).');
 const row=M.readFixText([APEX]);
 assert.equal(row.en,'On import, the tip of the cone surface is closed onto its apex (16 places, up to 0.00000578 mm).');
 assert.equal(row.ko,'가져올 때 원뿔 면의 끝을 꼭짓점에 맞춥니다(16곳, 가장 크게 0.00000578 mm).');
});

test('nothing for no key, an empty list, or a list of another form',()=>{
 for(const x of [undefined,null,[],{},[{method:'apex'}],[{method:'twist',rows:1,largest_move_mm:0}],[APEX,{method:'pole',vertices:0,largest_move_mm:0}],[{...APEX,largest_move_mm:-1}]])
  assert.equal(M.readFixText(x,'body3'),null,JSON.stringify(x));
});

test('the import notice: the new body\'s read fix after the surfaces\' sentence and before its volume check',()=>{
 const before={name:'Plate',commands:[{op:'import',id:'import2',body:'body3'}]};
 const after={name:'Plate',commands:[...before.commands,{op:'import',id:'import4',body:'body5'}]};
 const checked={bodies:[{id:'body3',import:{read_fix:[APEX]}},
  {id:'body5',import:{surfaces:{read:'analytic',converted:2,kept:0},read_fix:[APEX],volume_check:WR5}}]};
 const t=M.importNotice('stc07.stp',before,after,checked);
 const a=t.en.indexOf('read as the cylinders'),b=t.en.indexOf('body5: the tip of a cone surface was closed onto its apex (16 places'),c=t.en.indexOf('The volume of body5 may be wrong');
 assert.ok(a>0&&b>a&&c>b,t.en);
 assert.equal(t.en.includes('body3:'),false,'only the new body');
 assert.ok(t.ko.includes('body5: 원뿔 면의 끝을 꼭짓점에 맞췄습니다(16곳, 가장 크게 0.00000578 mm).'),t.ko);
 const plain=M.importNotice('stc07.stp',before,after,{bodies:[{id:'body5',import:{}}]});
 assert.equal(plain.en,'Imported 1 solid from stc07.stp into Plate: body5. Each solid is one body; the file is kept in the model.');
});

test('the dialog row keeps the listing solid\'s read fix',()=>{
 const reply={format:'step',schema:'AP242',solids:[{item:12,occurrence:[],closed:true,faces:6,file_faces:6,measure:{volume:1000,area:600},read_fix:[APEX,POLE]},
  {item:40,occurrence:[],closed:true,faces:6,file_faces:6,measure:{volume:8,area:24},read_fix:[]},
  {item:41,occurrence:[],closed:true,faces:6,file_faces:6,measure:{volume:8,area:24}}]};
 assert.deepEqual(D.diagnoseReply(reply).rows.map(r=>r.read_fix),[[APEX,POLE],null,null]);
});
