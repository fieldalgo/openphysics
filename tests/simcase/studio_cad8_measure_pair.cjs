// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The preview bar's measures before and after a clean-up feature: 4 significant digits, and when those read the same
// but the values differ, as many digits as tell them apart and the relative change. Walking the customer's path, a
// 1 mm fillet removal on NIST CTC-01 (AP203 rd) read "Volume 14640000 → 14640000 mm³", as if nothing had changed.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(base+'workspace-cad-prep.mjs');});

test('a change hidden at 4 digits gets the digits that show it and its relative size',()=>{
 assert.equal(P.measurePair([14638630.12,14638520.5],' mm³'),'14638600 → 14638500 mm³ (−0.00075 %)');
 assert.equal(P.measurePair([808000.4,808003.1],' mm²'),'808000 → 808003 mm² (+0.00033 %)');
});

test('a change seen at 4 digits, no change, a count and a missing side read as before',()=>{
 assert.equal(P.measurePair([5135.04,4990.2],' mm³'),'5135 → 4990 mm³');
 assert.equal(P.measurePair([808000.4,808000.4],' mm²'),'808000 → 808000 mm²');
 assert.equal(P.measurePair([139,138],''),'139 → 138');
 assert.equal(P.measurePair([null,40650],' mm³'),'40650 mm³');
 assert.equal(P.measurePair([40650,null],' mm³'),'40650 mm³ → ?');
 assert.equal(P.measurePair([null,null],' mm³'),null);
});
