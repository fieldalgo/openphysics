// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Compare's relative change printed "-0.0000 %" beside an unsigned Δn_eff "+0.00000000" for a
// tiny negative difference; a value that rounds to zero is now unsigned, as formatDelta's rule.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';

test('a relative change that rounds to zero carries no minus sign',async()=>{
 const C=await import(STATIC+'workspace-compare.mjs'),X=await import(STATIC+'workspace-match.mjs');
 for(const v of [-1e-9,-0.00004,-0,0,1e-9,0.00004])assert.equal(C.formatPercent(v),'0.0000 %',String(v));
 assert.equal(X.formatDelta(-1e-12),'+0.00000000');
 assert.equal(C.formatPercent(-0.00005),'-0.0001 %');assert.equal(C.formatPercent(0.00005),'0.0001 %');
 assert.equal(C.formatPercent(-0.1/2.1*100),'-4.7619 %');
});
