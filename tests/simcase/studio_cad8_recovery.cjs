// Stage 8: browser recovery writes CAD study and structural runs values-only (valuesOnlyRecord) when they do not
// fit with their maps; before, every such run threw "Not a thermal-steady3d-run-v1 record with its map."
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
(async()=>{
 const st='../../packages/simcase/src/simcase/studio/static/';
 const V=await import(st+'workspace-model3d-recovery.mjs'),R=await import(st+'workspace-cad-heat-record.mjs');
 const read=r=>R.isCadHeatRecord(r)||R.isCadStudyRecord(r)||R.isCadStructuralRecord(r);
 for(const file of ['cad_structure_records.json','cad_study_records.json']){
  const records=JSON.parse(fs.readFileSync(path.join(__dirname,file),'utf8')).records;
  for(const [name,r] of Object.entries(records)){
   const v=V.valuesOnlyRecord(r);
   assert.equal(v.maps,'not kept',name);assert.ok(!('field' in v)&&!('surface' in v),name);
   assert.deepEqual(v.values,r.values,name);
   // a record its reader takes with its maps it takes without them
   if(read(r))assert.ok(read(v),`${name}: values-only read`);
  }
 }
 // a run on several meshes keeps its meshes' counts without their fields; analysis_adapter 3 (a split surface) is 2
 const r=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8')).records.structural_tension;
 const several={...r,versions:{...r.versions,analysis_adapter:3},meshes:[{parts:['heat'],mesh_key:'a'.repeat(64),settings:{h_mm:2},nodes:4,tetrahedra:1,field:{},surface:{}},
  {parts:['structure'],mesh_key:r.mesh_key,settings:r.settings,nodes:r.mesh.nodes,tetrahedra:r.mesh.tetrahedra}],transfers:[]};
 const v=V.valuesOnlyRecord(several);
 assert.deepEqual(v.meshes.map(m=>Object.keys(m)),[['parts','mesh_key','settings','nodes','tetrahedra'],['parts','mesh_key','settings','nodes','tetrahedra']]);
 assert.equal(v.versions.analysis_adapter,2);assert.equal(several.versions.analysis_adapter,3,'the record itself is unchanged');
 console.log('ok studio_cad8_recovery');
})().catch(e=>{console.error(e);process.exit(1);});
