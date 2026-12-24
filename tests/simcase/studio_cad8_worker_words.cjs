// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The server's refusals about its CAD worker in Studio's words: no worker (CAD_WORKER missing) says what to install, and a
// worker of another release (CAD_VERSION worker) or one that lacks a feature (worker_feature) names both sides instead of
// saying the document's version is not supported. A CAD_VERSION without a reason is still the document's.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const INSTALL='Install the openphysics-cad-worker wheel built from the same commit (tools/studio_cad/build_wheel.py), or set OPENPHYSICS_CAD_WORKER to the path of a worker built from these sources (tools/studio_cad/build.py).';

test('no worker, another release, a missing feature: each says what to do, in both languages',async()=>{
 const K=await import(base+'workspace-cad-ko.mjs');
 const missing=K.cadRefusal({code:'CAD_WORKER',params:{reason:'missing'}});
 assert.equal(missing.en,`The CAD worker is not installed on this Studio server. ${INSTALL}`);
 assert.match(missing.ko,/^이 Studio 서버에 CAD 작업기가 설치되어 있지 않습니다\. 같은 커밋으로 지은 openphysics-cad-worker 휠\(tools\/studio_cad\/build_wheel\.py\)을 설치하거나, OPENPHYSICS_CAD_WORKER에/);
 const other=K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker',protocol:3,kernel:'0123456789abcdef0123',expected_protocol:10,expected_kernel:'021f71592a29056834e7'}});
 assert.equal(other.en,`The installed CAD worker does not match this Studio server: it answers protocol 3 and kernel 0123456789ab, and this server needs protocol 10 and kernel 021f71592a29. ${INSTALL}`);
 assert.match(other.ko,/작업기는 프로토콜 3, 커널 0123456789ab로 답하고, 이 서버에는 프로토콜 10, 커널 021f71592a29이\(가\) 필요합니다\./);
 assert.equal(K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker_feature',feature:'edge_points'}}).en,`The installed CAD worker gives no points for curved edges. ${INSTALL}`);
 assert.equal(K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker_feature',feature:'contact_pairs'}}).en,`The installed CAD worker gives no pairs of faces in its contacts. ${INSTALL}`);
 assert.equal(K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker_feature',feature:'plc'}}).en,`The installed CAD worker lacks the planar boundary adapter. ${INSTALL}`);
 assert.equal(K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker_feature',feature:'listing'}}).en,`The installed CAD worker lists a file's solids without the keys of CAD document version 16. ${INSTALL}`);
 // the document's own version, as before
 assert.equal(K.cadRefusal({code:'CAD_VERSION',params:{},path:'/version'}).en,'This CAD document version is not supported.');
 for(const t of [missing,other])assert.doesNotMatch(t.en,/document version/);
});
