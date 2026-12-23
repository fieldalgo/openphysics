// Stage 8 (the structural walk): a CAD model's session file is named after the model, with the date-time.
const assert=require('node:assert/strict');
(async()=>{
 const {cadSessionFile}=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-document.mjs');
 const at=new Date(2026,11,23,1,5);
 assert.equal(cadSessionFile({name:'nist_ctc_01_asme1_rd'},at),'nist-ctc-01-asme1-rd-session-2026-12-23-0105.json');
 assert.equal(cadSessionFile({name:'NIST CTC-01 (rev. B)'},at),'nist-ctc-01-rev-b-session-2026-12-23-0105.json');
 assert.equal(cadSessionFile({name:'Bar'},at),'bar-session-2026-12-23-0105.json');
 assert.equal(cadSessionFile({name:'브래킷'},at),'cad-sketch-session-2026-12-23-0105.json');
 assert.equal(cadSessionFile({},at),'cad-sketch-session-2026-12-23-0105.json');
 assert.equal(cadSessionFile({name:'x'.repeat(80)},at),'x'.repeat(40)+'-session-2026-12-23-0105.json');
 console.log('ok studio_cad8_session_file');
})().catch(e=>{console.error(e);process.exit(1);});
