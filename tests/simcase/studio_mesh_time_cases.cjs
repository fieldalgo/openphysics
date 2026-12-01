// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page's mesh-time formatter against the case table the Python formatter reads too
// (mesh_time_text_cases.json; test_mesh_time_text.py), so the two cannot drift.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const {cases}=JSON.parse(fs.readFileSync(path.join(__dirname,'mesh_time_text_cases.json'),'utf8'));
test('meshTimeText follows the shared case table',async()=>{
 const {meshTimeText}=await import(STATIC+'workspace-mesh-time.mjs');
 assert.ok(cases.length>=17);
 for(const {seconds,text} of cases){
  const s=typeof seconds==='string'?Number(seconds):seconds;
  assert.equal(meshTimeText(s),text,JSON.stringify(seconds));
 }
});
