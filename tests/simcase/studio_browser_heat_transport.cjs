// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const {test,before} = require('node:test');
const assert = require('node:assert/strict');
let browserHeatTransport;
before(async () => {
  ({browserHeatTransport} = await import('../../packages/simcase/src/simcase/studio/static/workspace-browser-heat.mjs'));
});

function fixture() {
  const workers = [], progress = [];
  const request = browserHeatTransport('/studio/engine/worker.js', {
    makeWorker(url) {
      let last;
      const worker = {
        url, postMessage(message) { last = message; },
        get message() { return last; },
        reply(value) { this.onmessage({data:{id:last.id, ok:true, value}}); },
        fail(message) { this.onmessage({data:{id:last.id, ok:false, error:{message}}}); },
        terminate() { this.terminated = true; },
      };
      workers.push(worker);
      return worker;
    },
    onProgress(stage) { progress.push(stage); },
  });
  return {workers, request, progress};
}

test('capabilities and validation use a single lazily created Worker and keep revision tags', async () => {
  const {request, workers, progress} = fixture();
  assert.equal(workers.length, 0);
  const caps = request('GET', '/api/capabilities');
  const [worker] = workers;
  assert.equal(worker.url, '/studio/engine/worker.js');
  assert.equal(worker.message.op, 'capabilities');
  worker.reply({thermal:{run_enabled:true}});
  assert.deepEqual(await caps, {thermal:{run_enabled:true}});
  const doc = {schema_version:'1.0'};
  const tags = {client_revision:5, request_seq:2};
  const checked = request('POST', '/api/thermal/validate', {doc, ...tags});
  assert.deepEqual(worker.message, {id:2, op:'validate', doc, identity:tags});
  worker.onmessage({data:{id:2, progress:'packages'}});
  worker.onmessage({data:{id:1, ok:true, value:'old call'}});
  worker.reply({valid:true});
  assert.deepEqual(await checked, {valid:true});
  assert.deepEqual(progress, ['packages']);
  assert.equal(workers.length, 1);
});

test('result belongs to the submitted job, and a failed or superseded run cannot replace it', async () => {
  const {request, workers} = fixture();
  const run = seq => request('POST', '/api/thermal/run', {doc:{}, client_revision:3, request_seq:seq});
  const first = await run(1);
  const [worker] = workers;
  assert.deepEqual(worker.message.identity, first);
  const path = '/api/jobs/' + first.job;
  const waiting = request('GET', path);
  worker.fail('Boundary temperatures conflict.');
  assert.deepEqual(await waiting, {...first, status:'error', error:{message:'Boundary temperatures conflict.'}});
  await assert.rejects(request('GET', path + '/result'), /Boundary temperatures conflict/);

  const second = await run(2);
  const newPath = '/api/jobs/' + second.job;
  assert.notEqual(second.result_id, first.result_id);
  const field = {identity:second, temperature_K:[300,315]};
  worker.reply(field);
  await assert.rejects(request('GET', path + '/result'), /Unknown browser heat request/);
  assert.equal((await request('GET', newPath)).status, 'done');
  assert.deepEqual(await request('GET', newPath + '/result'), field);
  await assert.rejects(request('GET', newPath + '/result'), /Unknown browser heat request/);
});

test('a Worker startup failure rejects pending calls and the next request starts a fresh Worker', async () => {
  const {request, workers} = fixture();
  const first = request('GET', '/api/capabilities');
  workers[0].onerror();
  await assert.rejects(first, /could not load/);
  assert.equal(workers[0].terminated, true);
  const next = request('GET', '/api/capabilities');
  workers[1].reply({available:true});
  assert.deepEqual(await next, {available:true});
  await assert.rejects(request('GET', '/api/optical/run'), /Unknown browser heat request/);
});
