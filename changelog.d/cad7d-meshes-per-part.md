# Added

## English

- `simcase`: **CAD runs resolve a mesh per part and estimate several meshes (CAD document version 15, sections 5 and 8).** Each part of a study (electric, heat, structure) takes its study's `mesh`, `electric_mesh` or `heat_mesh`, else the run's settings, and parts with equal settings share a mesh. A resolved curve tolerance above the resolved size is refused with `CAD_RANGE` at the study's field, before the element limit. The estimate of a study on several meshes applies the element and memory limits per mesh, gives the largest mesh's counts and `memory_mb`, and adds `meshes`. `memory_advice_mb` counts the base once and adds each mesh's largest part term. `time_s` counts the base per mesh. A run without these fields estimates and records as in version 14. See [the CAD support page](docs/packages/simcase/cad_support.md#meshing).

## 한국어

- `simcase`: **CAD 실행이 부분마다 메시를 정하고 메시 여럿을 추정합니다(CAD 문서 버전 15, 5절과 8절).** 연구의 각 부분(전기, 열, 구조)은 그 연구의 `mesh`, `electric_mesh`, `heat_mesh`를, 없으면 실행의 설정을 쓰며, 설정이 같은 부분은 메시를 함께 씁니다. 정해진 곡선 허용오차가 정해진 크기보다 크면 요소 한도보다 먼저 연구의 필드에서 `CAD_RANGE`로 거부합니다. 메시가 여럿인 연구의 추정은 요소와 메모리 한도를 메시마다 적용하고, 가장 큰 메시의 개수와 `memory_mb`를 주며 `meshes`를 덧붙입니다. `memory_advice_mb`는 기본값을 한 번만 세고 메시마다 가장 큰 부분 항을 더합니다. `time_s`는 기본값을 메시마다 셉니다. 이 필드가 없는 실행은 버전 14와 같이 추정하고 기록합니다. [CAD 지원 범위](packages/simcase/cad_support.md#메시)를 보세요.
