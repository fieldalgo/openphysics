# Fixed

## English

- `galerkin`: **`region_submesh`, and with it the 2D FSI solvers, refuse a mesh tag named "interface".** The tag is reserved for the edges between regions, which `region_submesh` tags itself. A user's own "interface" tag was overwritten without a word. [2D FSI](docs/packages/galerkin/fsi.md#inputs).

## 한국어

- `galerkin`: **`region_submesh`와 이를 쓰는 2D FSI 풀이기가 "interface"라는 격자 태그를 거절합니다.** 이 태그는 영역 사이의 변에 예약되어 있고, `region_submesh`가 직접 붙입니다. 사용자가 붙인 "interface" 태그는 아무 말 없이 덮어써졌습니다. [2D FSI](packages/galerkin/fsi.md#입력).
