// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What Studio's multiphysics page makes of the reply of a 3D chain run, as a command, for the pytest checks that
// compare it with the engine's arrays (tests/simcase/test_studio_multiphysics_chain3d_page.py):
//   node multiphysics_chain3d_driver.cjs page     reads {reply, document} on stdin; prints, for every physics and
//                                                 field, the values the picture is drawn from, its colour range,
//                                                 the legend, the extremes and the summary rows, and the rows of
//                                                 the coupling page
//   node multiphysics_chain3d_driver.cjs session  reads {reply, document, change?} on stdin; writes a session file
//                                                 holding the reply as a run, optionally changes one stored value,
//                                                 reads the file back; prints {bytes, same} or {refused}
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from. It lives outside tests/simcase/*.cjs:
// a command, not a test.
const path=require('node:path'),fs=require('node:fs');
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;

(async()=>{
 const [mode]=process.argv.slice(2),input=JSON.parse(fs.readFileSync(0,'utf8')),{reply,document}=input;
 const C=await import(STATIC+'workspace-multiphysics-chain3d.mjs');
 if(mode==='page'){
  const surface=C.surfaceOf(reply.mesh),length=C.lengthUnit(document),out={length,counts:{nodes:surface.nodes,triangles:surface.triangles},origin_m:surface.origin_m,half_extent_m:surface.half_extent_m,positions:[...surface.positions],
   faces:surface.faces.map(f=>({names:f.names,axis:f.axis,plus:f.plus})),physics:{},couplings:C.handedOverRows(reply)};
  for(const [name,p] of Object.entries(reply.physics)){
   out.physics[name]={summary:C.summaryRows(p.type,p.summary),first:C.fieldId(C.fieldOf(p,null)),fields:p.fields.map(field=>{
    const answer=C.viewAnswer(surface,field,length);
    return {id:C.fieldId(field),title:C.fieldTitle(field),location:field.location,values:[...C.decode(answer.temperature)],vertices:answer.counts.vertices,
     range:[answer.temperature_min.value,answer.temperature_max.value],unit:answer.temperature_min.unit,legend:C.legendWords(field),extremes:C.extremeRows(field,length)};})};
   const html=C.physicsResultHtml(reply,name,{length});out.physics[name].html={stage:html.includes('data-mp-chain-stage'),inside:(html.match(/data-inside/g)||[]).length};
  }
  if(reply.physics.structure){const d=C.deformedShift(surface,reply.physics.structure.fields);out.deformed=d&&{scale:d.scale,largest:Math.max(...Array.from({length:surface.nodes},(_,i)=>Math.hypot(d.shift[3*i],d.shift[3*i+1],d.shift[3*i+2]))),diagonal:2*Math.hypot(...surface.half_extent_m)};}
  process.stdout.write(JSON.stringify(out));return;
 }
 if(mode==='session'){
  const S=await import(STATIC+'workspace-multiphysics-session.mjs');
  const run={job:'mp-0123456789ab',number:1,label:'',pinned:false,completedAt:'2026-01-02T03:04:05.000Z',serverVersion:null,doc:document,events:[],order:reply.solve_order,result:reply,maps:'kept',origin:'local'};
  const state={document,runs:[run],baselines:{},selected:run.job,view:{page:'Results',selection:'results:'+Object.keys(reply.physics)[0],index_map:'index',baseline_option:false}};
  const written=S.writeMultiphysicsSession(state);if(!written.ok){process.stdout.write(JSON.stringify({refused:'not written: '+(written.refusal||written.bytes)}));return;}
  const file=JSON.parse(written.text);
  if(input.change){const f=file.runs[0].result.physics[input.change.physics].fields[input.change.field],v=C.decode(f.values).slice();v[input.change.index]=input.change.value;f.values=C.encode(v);
   if(input.change.digest)file.runs[0].digest=S.recordDigest(file.runs[0]);}
  try{const back=S.readMultiphysicsSession(file);
   process.stdout.write(JSON.stringify({bytes:written.bytes,version:file.version,maps:back.runs[0].maps,same:S.digestJson(back.runs[0].result)===S.digestJson(reply),mapBytes:S.mapBytes(run)}));
  }catch(e){process.stdout.write(JSON.stringify({refused:e.message}));}
  return;
 }
 process.stderr.write('unknown mode');process.exit(2);
})().catch(e=>{process.stderr.write(String(e&&e.stack||e));process.exit(1);});
