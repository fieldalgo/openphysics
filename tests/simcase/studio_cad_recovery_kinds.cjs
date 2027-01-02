// Browser recovery writes every CAD record kind that keeps maps values-only (valuesOnlyRecord) when the text does not
// fit with its maps. A natural-frequency run (cad-modes-v1, cad_document_v17.md section 4) used to throw "Not a
// thermal-steady3d-run-v1 record with its map.", so a recovery save holding one stopped.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const st='../../packages/simcase/src/simcase/studio/static/';
const load=f=>JSON.parse(fs.readFileSync(path.join(__dirname,f),'utf8'));

test('every CAD record kind with maps in the fixtures is written values-only', async()=>{
 const V=await import(st+'workspace-model3d-recovery.mjs');
 const seen=new Set();
 const walk=(o,f)=>{
  if(Array.isArray(o))return o.forEach(x=>walk(x,f));
  if(!o||typeof o!=='object')return;
  if(typeof o.result==='string'&&o.result.startsWith('cad-')&&o.maps==='kept'){
   const v=V.valuesOnlyRecord(o);
   assert.equal(v.maps,'not kept',`${f}: ${o.result}`);
   assert.ok(!('field' in v)&&!('surface' in v),`${f}: ${o.result}`);
   assert.deepEqual(v.values,o.values,`${f}: ${o.result}`);
   assert.equal(o.maps,'kept','the record itself is unchanged');
   seen.add(o.result);
   return;
  }
  Object.values(o).forEach(x=>walk(x,f));
 };
 for(const f of fs.readdirSync(__dirname).filter(f=>/^cad.*\.json$/.test(f)))walk(load(f),f);
 for(const k of ['cad-steady-heat-v4','cad-transient-heat-v2','cad-electric-v2','cad-joule-v2','cad-structural-v2','cad-modes-v1','cad-buckling-v1'])
  assert.ok(seen.has(k),`a fixture holds a ${k} record with maps`);
});

test('a natural-frequency run: values-only, read back, and a recovery text over the limit keeps it', async()=>{
 const V=await import(st+'workspace-model3d-recovery.mjs'),M=await import(st+'workspace-cad-modes.mjs');
 const r=load('cad24_separated_coarse_records.json').modes;
 assert.ok(M.isCadModesRecord(r),'the fixture reads with its maps');
 const v=V.valuesOnlyRecord(r);
 assert.ok(M.isCadModesRecord(v),'values-only reads');
 assert.deepEqual(v.values.modes.map(m=>m.frequency_hz),r.values.modes.map(m=>m.frequency_hz));
 // a limit one byte under the text with the maps: the run is written without them
 const full=V.model3dRecoveryText(r.document,[r]);
 assert.equal(full.ok,true);assert.deepEqual(full.notKept,[]);
 const out=V.model3dRecoveryText(r.document,[r],{limit:full.bytes-1});
 assert.equal(out.ok,true);
 assert.deepEqual(out.notKept,['Run 1']);
 assert.ok(out.bytes<full.bytes);
});
