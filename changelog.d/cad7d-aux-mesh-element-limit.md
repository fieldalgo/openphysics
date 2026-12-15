# Added

## English

- `simcase.studio`: **tests that the element limit applies to each auxiliary mesh of a CAD run (CAD document version 15 section 8).** A `joule` study's `electric_mesh` and a `thermo_structural` study's `heat_mesh` are refused with `CAD_MESH_LIMIT` `elements` by the estimate and by the run when their expected tetrahedra (version 6 section 8) exceed the limit, and accepted when only the estimate's reported count (1.85 times the expected, for memory and time) exceeds it. See [the CAD support page](docs/packages/simcase/cad_support.md#meshing).

## 한국어

- `simcase.studio`: **요소 한도가 CAD 실행의 보조 메시마다 적용되는지 확인하는 시험을 추가했습니다(CAD 문서 버전 15 8절).** `joule` 연구의 `electric_mesh`와 `thermo_structural` 연구의 `heat_mesh`는 예상 사면체 수(버전 6 8절)가 한도를 넘으면 추정과 실행 모두 `CAD_MESH_LIMIT` `elements`로 거부되고, 추정이 보고하는 개수(메모리와 시간용으로 예상의 1.85배)만 한도를 넘으면 받아들여집니다. [CAD 지원 범위](packages/simcase/cad_support.md#메시)를 보세요.
