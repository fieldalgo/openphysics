// Stage 8 (the structural walk): an imported face's words say its surface's kind; nothing else changes.
const assert=require('node:assert/strict');
(async()=>{
 const B=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-boundaries.mjs');
 const en=(e)=>e,ko=(e,k)=>k;
 const doc={commands:[{op:'import',id:'import2'},{op:'extrude',id:'extrude3'}]};
 assert.equal(B.importedFaceLabel('body3/import2/face/297',en,doc,'plane'),'Face 297 · plane');
 assert.equal(B.importedFaceLabel('body3/import2/face/297',ko,doc,'cylinder'),'면 297 · 원기둥');
 assert.equal(B.importedFaceLabel('body3/import2/face/12',en,doc,'bspline'),'Face 12 · B-spline surface');
 // no kind for `other`, a missing surface, or a face that is not imported
 assert.equal(B.importedFaceLabel('body3/import2/face/12',en,doc,'other'),'Face 12');
 assert.equal(B.importedFaceLabel('body3/import2/face/12',en,doc,undefined),'Face 12');
 assert.equal(B.importedFaceLabel('body3/extrude3/sketch1/end',en,doc,'plane'),B.cadFaceLabel('body3/extrude3/sketch1/end',en,doc));
 console.log('ok studio_cad8_face_kind');
})().catch(e=>{console.error(e);process.exit(1);});
