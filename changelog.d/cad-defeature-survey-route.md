# Added

## English

- `simcase`: **Studio's server passes a defeature survey to the CAD worker.** `POST /api/model3d/cad/replay` takes an optional `defeature_survey`, a body's ID, and passes it to the worker as `--defeature-survey=<body>`, so the reply carries the body's hole, fillet and chamfer sizes. A value that is not a body's ID is refused with `CAD_SCHEMA` before the worker runs. Without the key, the replay is unchanged.

## 한국어

- `simcase`: **Studio의 서버는 특징 제거 조사를 CAD 작업기에 넘깁니다.** `POST /api/model3d/cad/replay`는 선택 키 `defeature_survey`(바디의 ID)를 받아 작업기에 `--defeature-survey=<body>`로 넘기므로, 응답이 그 바디의 구멍, 필렛, 모따기 크기를 담습니다. 바디의 ID가 아닌 값은 작업기를 돌리기 전에 `CAD_SCHEMA`로 거부합니다. 키가 없으면 재생은 그대로입니다.
