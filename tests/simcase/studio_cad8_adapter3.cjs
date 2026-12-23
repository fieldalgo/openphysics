// Version 11 section 10: a structural record whose surface splits a bonded contact's rim into one vertex per body
// carries analysis_adapter 3; Studio reads 2 and 3 and writes a record without its maps as 2.
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
(async()=>{
 const st='../../packages/simcase/src/simcase/studio/static/';
 const R=await import(st+'workspace-cad-heat-record.mjs'),V=await import(st+'workspace-model3d-recovery.mjs');
 const records=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8')).records;
 const copy=r=>JSON.parse(JSON.stringify(r)),as=(r,a)=>{const c=copy(r);c.versions.analysis_adapter=a;return c;};
 const two=records.thermo_separated_overlap,one=records.structural_tension;
 assert.ok(R.isCadStructuralRecord(two)&&R.isCadStructuralRecord(as(two,3)),'2 and 3 on two bodies');
 // a split needs two bodies and the surface; any other adapter is refused
 assert.equal(R.isCadStructuralRecord(as(one,3)),false,'one body cannot split');
 const bare=as(two,3);delete bare.field;delete bare.surface;bare.maps='not kept';
 assert.equal(R.isCadStructuralRecord(bare),false,'a record without its surface is 2');
 for(const a of [1,4,'3',null])assert.equal(R.isCadStructuralRecord(as(two,a)),false,String(a));
 // recovery writes the record without its maps as 2, and it reads
 const v=V.valuesOnlyRecord(as(two,3));
 assert.equal(v.versions.analysis_adapter,2);assert.ok(R.isCadStructuralRecord(v));
 // the session round trip with a real version 16 record: test_studio_cad_adapter3.py
 console.log('ok studio_cad8_adapter3');
})().catch(e=>{console.error(e);process.exit(1);});
