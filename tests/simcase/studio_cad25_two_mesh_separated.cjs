// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A run on two meshes (cad_document_v15.md section 10) with a separated pair: the mesh that is not the record's own
// one holds its field after the node split at the pair, so its nodes_m counts more nodes than meshes[].nodes, the
// mesh as built, just as the own field holds more than mesh.nodes.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
// real records (see "about"): the second mesh as built has 74 nodes, its field 78
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'cad25_two_mesh_separated_records.json'),'utf8'));
const other=r=>r.meshes.find(m=>m.mesh_key!==r.mesh_key);
const fieldNodes=m=>Buffer.from(m.field.nodes_m,'base64').length/24;

test('the other mesh, parted at the separated pair, reads in a Joule and a thermo-structural record',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 for(const [k,read] of [['joule',H.isCadStudyRecord],['thermo_structural',H.isCadStructuralRecord]]){
  const r=R[k],m=other(r);
  assert.deepEqual([m.nodes,fieldNodes(m)],[74,78],k);
  assert.equal(read(r),true,k);
  const bare=structuredClone(r);delete bare.values.warnings;
  assert.equal(read(bare),true,`${k} without the warning`);
 }
});

test('the other mesh\'s field still has at least the nodes of the mesh as built, in whole nodes',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 for(const [k,read] of [['joule',H.isCadStudyRecord],['thermo_structural',H.isCadStructuralRecord]]){
  const same=structuredClone(R[k]);other(same).nodes=78;
  assert.equal(read(same),true,`${k}: as many nodes as built`);
  const fewer=structuredClone(R[k]);other(fewer).nodes=79;
  assert.equal(read(fewer),false,`${k}: fewer nodes than built`);
  const part=structuredClone(R[k]),f=other(part).field;
  f.nodes_m=Buffer.concat([Buffer.from(f.nodes_m,'base64'),Buffer.alloc(8)]).toString('base64');
  assert.equal(read(part),false,`${k}: a nodes_m of no whole count of nodes`);
 }
});
