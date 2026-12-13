# Changed

## English

- `simcase`: **tests only:** the two tests that compare the 3D steady heat kind, bit for bit, with meshine and galerkin called directly now mesh the reference footprint plate with the kind's candidate order (`simcase.mesh_limits.MESH_ORDER`), not meshine's new default, so they still check that the kind adds nothing to the engines. Expected values and tolerances are unchanged.

## 한국어

- `simcase`: **시험만:** 3D 정상 열 종류를 meshine과 galerkin 직접 호출과 비트 단위로 비교하는 두 시험이 기준 발자국 판을 meshine의 새 기본값이 아니라 종류와 같은 후보 순서(`simcase.mesh_limits.MESH_ORDER`)로 메시합니다. 그래서 종류가 엔진에 아무것도 더하지 않는지를 계속 검사합니다. 기대값과 허용오차는 그대로입니다.
