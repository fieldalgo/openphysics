// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The import's volume check (cad_document_v16.md section 4.10): a solid whose kernel volume and surface volume differ by
// more than the surface's accuracy is a warning in the import dialog and in the import's notice, the part opened
// unchanged; a check not made is said as "not checked", never as a failure; a passing check, an open solid and a
// listing or reply without the key say nothing.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M,D;
test.before(async()=>{M=await import(root+'workspace-cad-import.mjs');D=await import(root+'workspace-cad-import-diagnostics.mjs');});
const WR5={ratio:2.5,exceeds:true,volume_mm3:1015,mesh_volume_mm3:1000,bound_mm3:6};

test('a volume the surface does not confirm is a warning with both volumes, the bound and the share',()=>{
 const t=M.volumeCheckText(WR5,'body3');
 assert.equal(t.warn,true);
 assert.equal(t.en,"body3: its volume from the CAD kernel (1,015 mm³) and from its surface (1,000 mm³) differ by 1.5 %, more than the surface's own accuracy allows (6 mm³). A face may sit slightly off its edges. The part is opened unchanged; results that use the volume, such as mass, weight and heat capacity, may be off by about 1.5 %.");
 assert.equal(t.ko,'body3: CAD 커널이 낸 부피(1,015 mm³)와 표면에서 낸 부피(1,000 mm³)가 1.5 % 달라, 표면 자체의 정확도로 설명되는 차이(6 mm³)보다 큽니다. 어떤 면이 모서리에서 조금 벗어나 있을 수 있습니다. 부품은 그대로 열리며, 부피를 쓰는 결과(질량, 무게, 열용량)가 1.5 %쯤 어긋날 수 있습니다.');
 assert.match(M.volumeCheckText(WR5).en,/^Its volume from the CAD kernel/);
});

test('a check not made says why, quietly; a passing one, an open solid and no key say nothing',()=>{
 const reasons={no_volume:'the CAD kernel gave no volume',no_mesh:'it has no surface mesh',stopped:'the check ran out of time'};
 for(const [reason,en] of Object.entries(reasons)){
  const t=M.volumeCheckText({checked:false,reason},'body3');
  assert.equal(t.warn,false);assert.equal(t.en,`body3: its volume was not checked against its surface: ${en}.`);
  assert.match(t.ko,/^body3: 부피를 표면과 견주어 확인하지 못했습니다: /);
 }
 assert.equal(M.volumeCheckText({checked:false,reason:'open'},'body3'),null);
 assert.equal(M.volumeCheckText({...WR5,ratio:1,exceeds:false},'body3'),null,'r = 1 passes');
 assert.equal(M.volumeCheckText(undefined,'body3'),null);
});

test('the import notice adds the warning of each new body after its own sentence',()=>{
 const before={name:'Plate',commands:[{op:'import',id:'import2',body:'body3'}]};
 const after={name:'Plate',commands:[...before.commands,{op:'import',id:'import4',body:'body5'}]};
 const checked={bodies:[{id:'body3',import:{volume_check:WR5}},{id:'body5',import:{volume_check:WR5}}]};
 const t=M.importNotice('cube.step',before,after,checked);
 assert.ok(t.en.startsWith('Imported 1 solid from cube.step into Plate: body5. Each solid is one body; the file is kept in the model. body5: its volume from the CAD kernel'),t.en);
 assert.equal(t.en.includes('body3:'),false,'only the new body');
 assert.ok(t.ko.includes('body5: CAD 커널이 낸 부피'),t.ko);
 const quiet=M.importNotice('cube.step',before,after,{bodies:[{id:'body5',import:{volume_check:{...WR5,exceeds:false}}}]});
 assert.equal(quiet.en,'Imported 1 solid from cube.step into Plate: body5. Each solid is one body; the file is kept in the model.');
});

test('the dialog row keeps the listing solid\'s check',()=>{
 const reply={format:'step',schema:'AP214',solids:[{item:12,occurrence:[],closed:true,faces:6,file_faces:6,measure:{volume:1015,area:600},volume_check:WR5},
  {item:40,occurrence:[],closed:true,faces:6,file_faces:6,measure:{volume:8,area:24}}]};
 const rows=D.diagnoseReply(reply).rows;
 assert.deepEqual(rows.map(r=>r.volume_check),[WR5,null]);
});
