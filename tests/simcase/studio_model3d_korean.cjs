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

test('the Korean CAD path has no English in its messages, footer, refusals and handle labels', () => {
  assert.equal(korean('Choose a model to begin. File › Save keeps every model of this tab in one project file, with the optical and multiphysics runs; heat and Joule heating results stay in this tab.'),
    '모델을 선택하세요. 파일 › 저장은 이 탭의 모든 모델을 광학·다중 물리 해석 결과와 함께 프로젝트 파일 하나에 저장합니다. 열전도·줄 발열 결과는 이 탭에만 남습니다.');
  assert.equal(korean('Opened project plate-demo (plate-demo.json): Blank CAD sketch (3 runs). Results were read from the file, not recomputed; nothing was run.'),
    '프로젝트 열기 · plate-demo (plate-demo.json) · 빈 CAD 스케치 (해석 결과 3개). 결과는 파일에서 읽었으며 다시 계산하지 않았습니다.');
  assert.equal(korean("Project file plate-demo.json sent to your browser's Downloads: Blank CAD sketch (3 runs)."),
    '프로젝트 파일을 브라우저의 다운로드 폴더로 보냈습니다 · plate-demo.json · 빈 CAD 스케치 (해석 결과 3개).');
  assert.equal(korean('Saved Heater study to heater-study.json: Optical waveguide (2 runs, the comparison) and Blank 3D model (no runs).'),
    '저장 완료 · Heater study → heater-study.json · 광 도파로 (해석 결과 2개, 비교), 빈 3D 모델 (해석 결과 없음).');
  assert.equal(korean('3D model saved in the project file'), '3D 모델 · 프로젝트 파일에 저장됨');
  assert.equal(korean('polygon, 6 vertices · z 0–32.4804 mm'), '다각형, 꼭짓점 6개 · z 0–32.4804 mm');
  assert.equal(korean('rectangle 20 × 10 · z 0–5 mm'), '직사각형 20 × 10 · z 0–5 mm');
  assert.equal(korean('trapezoid 20 / 12 × 10'), '사다리꼴 20 / 12 × 10');
  assert.equal(korean('3D model · not saved to a file · updating browser recovery'), '3D 모델 · 파일에 저장되지 않음 · 브라우저 복구본 갱신 중');
  assert.equal(korean('plate-demo · plate-demo.json · opened'), 'plate-demo · plate-demo.json · 열림');
  assert.equal(korean('plate-demo · plate-demo.json · changed since opened · not in browser recovery yet'),
    'plate-demo · plate-demo.json · 연 뒤 변경됨 · 브라우저 복구본 없음');
  assert.equal(korean('Heater study · heater-study.json · changed since downloaded 13:15 · kept for recovery in this browser'),
    'Heater study · heater-study.json · 13:15 다운로드한 뒤 변경됨 · 이 브라우저 복구본에 보관됨');
  assert.equal(korean('Session open failed: Unsupported session format or run count. Current inputs and results kept.'),
    '세션을 열지 못했습니다: 지원하지 않는 세션 형식이거나 해석 결과 수가 맞지 않습니다. 현재 입력값과 결과를 유지합니다.');
  assert.equal(korean('Provide a positive finite conductivity in W/(m K).'), '열전도율은 0보다 큰 유한한 값(W/(m·K))으로 입력하세요.');
  assert.equal(korean('Run 1 has a different mesh: 4,650 tetrahedra (this run 7,367). Run 2 has a different mesh: 6,323 tetrahedra (this run 7,367).'),
    '결과 1의 메시가 다릅니다: 사면체 4,650개 (이 결과 7,367개). 결과 2의 메시가 다릅니다: 사면체 6,323개 (이 결과 7,367개).');
  assert.equal(korean('Surface temperature from 300 K (blue) to 320 K (red)'), '표면 온도 · 300 K(파랑) ~ 320 K(빨강)');
  assert.equal(korean('Resize model tree'), '모델 트리 너비 조절');
  assert.equal(korean('The file will hold Blank CAD sketch (no runs).'), '이 파일에 저장할 모델 · 빈 CAD 스케치 (해석 결과 없음).');
  assert.equal(korean('Study steps appear once you choose an application.'), '모델을 선택하면 해석 단계가 표시됩니다.');
  // Names, face labels and unknown parts are kept as written.
  assert.equal(korean('solid1.bottom · 300 K'), 'solid1.bottom · 300 K');
  assert.equal(korean('Session open failed: A reason Studio has no words for.'), '세션을 열지 못했습니다: A reason Studio has no words for.');
});

test('every refusal of the CAD replay, mesh and heat routes has Korean words', () => {
  const fs = require('node:fs'), path = require('node:path');
  const studio = path.join(__dirname, '../../packages/simcase/src/simcase/studio');
  const messages = new Set();
  for (const name of ['cad_replay.py', 'cad_mesh.py', 'cad_heat.py']) {
    const text = fs.readFileSync(path.join(studio, name), 'utf8');
    for (const m of text.matchAll(/refused\("[A-Z_]+",\s*"([^"]+)"\)|refused="([^"]+)"/g)) messages.add(m[1] ?? m[2]);
  }
  assert.ok(messages.size >= 20, String(messages.size));
  for (const message of messages) assert.match(korean(message), /[가-힣]/, message);
});
