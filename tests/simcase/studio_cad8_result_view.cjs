// Stage 8 (item 9): the centre view's result frame: what it says first of a run that is not the current model's.
const assert=require('node:assert/strict');
(async()=>{
 const V=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-result-view.mjs');
 assert.equal(V.staleResultText({current:true,differs:[]}),null);
 assert.equal(V.staleResultText(null),null);
 assert.match(V.staleResultText({current:false,differs:['geometry','mesh']}).en,/^This result was computed on an earlier shape of the model\./);
 assert.match(V.staleResultText({current:false,differs:['geometry']}).ko,/^이 결과는 모델의 이전 형상에서 계산했습니다\./);
 assert.match(V.staleResultText({current:false,differs:['mesh']}).en,/^This result is of an earlier version of the model \(same shape\)\./);
 // the bar's gradient runs blue to red through Studio's map, five stops
 const css=V.rampCss(300,400);
 assert.match(css,/^linear-gradient\(to right,rgb\(59,76,192\),/);
 assert.match(css,/rgb\(180,4,38\)\)$/);
 assert.equal((css.match(/rgb\(/g)||[]).length,5);
 console.log('ok studio_cad8_result_view');
})().catch(e=>{console.error(e);process.exit(1);});
