// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What Studio's multiphysics page writes of a 3D chain with a loop, as a command, for the pytest checks
// (tests/simcase/test_studio_multiphysics_feedback3d.py). Reads {document, order, events?, status?, error?, reply?,
// stored?, stop?} on stdin and prints:
//   rows      the rows of the Study sequence for these events (workspace-multiphysics.mjs progressRows)
//   failure   the words of a failed run and where the page has what they ask to change
//   check     the coupling page of the reply as HTML, and its rows
//   warnings  the warnings of the reply as Messages shows them
//   session   the reply as a run of a session file, written and read back; with `stored`, that the maps of the run
//             stored come back from this reply (null) or why not
//   stop      the notice after Stop for the server's answer
// OPENPHYSICS_STUDIO_STATIC names the Studio static folder to import from. It lives outside tests/simcase/*.cjs:
// a command, not a test.
const path=require('node:path'),fs=require('node:fs');
const STATIC=require('node:url').pathToFileURL(process.env.OPENPHYSICS_STUDIO_STATIC
 ?process.env.OPENPHYSICS_STUDIO_STATIC+path.sep:path.join(__dirname,'../../../packages/simcase/src/simcase/studio/static/')).href;

(async()=>{
 const {document,order,events=[],status='done',error=null,reply=null,stored=null,stop=null}=JSON.parse(fs.readFileSync(0,'utf8'));
 const M=await import(STATIC+'workspace-multiphysics.mjs'),C=await import(STATIC+'workspace-multiphysics-chain3d.mjs'),S=await import(STATIC+'workspace-multiphysics-session.mjs');
 const out={rows:M.progressRows(order,document,events,status,error),iterates:C.iterates(document)};
 if(error)out.failure={text:M.failureText(error,document),fixes:C.loopFixes(error,document)};
 if(stop){const V=await import(STATIC+'workspace-multiphysics-view.mjs');out.stop=V.stopReplyText(stop,null);}
 if(reply){
  out.loops=C.loopsResultHtml(reply);
  if(reply.stopped)out.note=C.stoppedNote(reply);
  else{
   out.check={html:C.couplingsResultHtml(reply),rows:C.handedOverRows(reply)};
   out.warnings=C.runWarningMessagesHtml(reply,{title:'Run 1'});
   const run=result=>({job:'mp-0123456789ab',number:1,label:'',pinned:false,completedAt:'2026-01-02T03:04:05.000Z',serverVersion:null,doc:document,events:[],order:reply.solve_order,result,maps:'kept',origin:'local'});
   const state={document,runs:[run(reply)],baselines:{},selected:'mp-0123456789ab',view:{page:'Results',selection:'results:check',index_map:'index',baseline_option:false}};
   const written=S.writeMultiphysicsSession(state);
   if(!written.ok)out.session={refused:written.refusal||written.bytes};
   else{const file=JSON.parse(written.text);let back=null;try{back=S.readMultiphysicsSession(file);}catch(e){out.session={unread:e.message};}
    if(back)out.session={version:file.version,same:S.digestJson(back.runs[0].result)===S.digestJson(reply)};}
   if(stored){const old={...run(S.valuesOnly(stored)),maps:'not kept',counts:S.meshCounts(stored)};out.session.mismatch=S.recomputeMapsMismatch(old,reply)??null;}
  }
 }
 process.stdout.write(JSON.stringify(out));
})().catch(e=>{process.stderr.write(String(e&&e.stack||e));process.exit(1);});
