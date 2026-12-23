// Stage 8 (item 9): one result holds the centre Graphics view at a time.
const assert=require('node:assert/strict');
(async()=>{
 const C=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-centre.mjs');
 assert.equal(C.centreOwner(),null);
 C.claimCentre({kind:'heat',key:'run-a'});
 assert.ok(C.ownsCentre('heat','run-a'));
 // a study map takes the view: the steady heat field no longer holds it
 C.claimCentre({kind:'study',key:'run-b',map:'potential'});
 assert.ok(!C.ownsCentre('heat','run-a'));assert.ok(C.ownsCentre('study','run-b'));
 // releasing another kind or run changes nothing; the holder's release returns to the model
 C.releaseCentre('heat');C.releaseCentre('study','run-c');
 assert.deepEqual(C.centreOwner(),{kind:'study',key:'run-b',map:'potential'});
 C.releaseCentre('study','run-b');assert.equal(C.centreOwner(),null);
 C.claimCentre({kind:'heat',key:'x'});C.releaseCentre();assert.equal(C.centreOwner(),null);
 console.log('ok studio_cad8_centre');
})().catch(e=>{console.error(e);process.exit(1);});
