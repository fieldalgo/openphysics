# Added

## English

- `simcase` Studio: **the replay route takes `"face_geometry": true`** (contract version 16 section 10, a draft). It passes the worker's `--face-geometry` on, so each plane, cylinder, cone and sphere row of the face table carries its `geometry`. `false` or `null` is a plain replay; any other value is refused with `CAD_SCHEMA` at `/face_geometry` before the worker runs. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **재생 경로가 `"face_geometry": true`를 받습니다**(계약 버전 16 10절, 초안). 작업기의 `--face-geometry`를 넘기므로 면 표의 평면, 원기둥, 원뿔, 구 행마다 `geometry`가 붙습니다. `false`나 `null`은 보통 재생이고, 다른 값은 작업기가 돌기 전에 `/face_geometry`에서 `CAD_SCHEMA`로 거부됩니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
