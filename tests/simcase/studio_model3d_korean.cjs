// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test = require('node:test');
const assert = require('node:assert/strict');

const assets = '../../packages/simcase/src/simcase/studio/static/';
let korean, model;
test.before(async () => {
  ({korean} = await import(assets + 'workspace-cad-ko.mjs'));
  model = await import(assets + 'workspace-model3d.mjs');
});

test('both built-in 3D model cards have Korean display names', () => {
  for (const card of model.CARDS3D) assert.match(korean(card.title), /구리 비아/);
});

test('the geometry tree keeps user names, counts and units in its Korean labels', () => {
  assert.equal(korean('2 Box Mesh'), '2 직육면체 Mesh');
  assert.equal(korean('4 regions · 22 faces'), '영역 4개 · 면 22개');
  assert.equal(korean('face 4: via.z1'), '면 4: via.z1');
  assert.equal(korean('size 40 µm · Estimate 7,900 tetrahedra · about 5 s'),
    '요소 크기 40 µm · 예상 사면체 7,900개 · 약 5 s');
  assert.equal(korean('  Apply '), '  적용 ');
  assert.equal(korean('stack.oxide.top'), 'stack.oxide.top');
  assert.equal(korean('Unrecognized solver diagnostic.'), 'Unrecognized solver diagnostic.');
});

test('completed heat runs preserve temperature, region and coordinates', () => {
  assert.equal(korean('300 K in Si at (0, 0, 0) µm'), '300 K · 영역 Si · 위치 (0, 0, 0) µm');
  assert.equal(korean('Heat rate through fixed_temperature_7'), 'fixed_temperature_7 경계의 열전달률');
});
