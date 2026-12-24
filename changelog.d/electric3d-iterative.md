# Added

## English

- `galerkin`, `simcase`: **3D steady electric conduction can be solved by iteration.** `solve_steady_electric_3d` and `joule.steady3d` documents take `preconditioner`: `"diagonal"`, or `"amg"` with the optional PyAMG (`galerkin[amg]`). The electric solve of 215,475 nodes takes 8 to 11 s instead of 119. An iteration that is not accepted is followed by the factorization, which stays the default. [Usage](docs/packages/simcase/joule_steady3d.md#large-models-by-iteration).

## 한국어

- `galerkin`, `simcase`: **3D 정상 전기 전도를 반복으로 풀 수 있습니다.** `solve_steady_electric_3d`와 `joule.steady3d` 문서가 `preconditioner`를 받습니다. `"diagonal"`이거나, 선택 설치 PyAMG(`galerkin[amg]`)를 쓰는 `"amg"`입니다. 절점 215,475개의 전기 풀이가 119초에서 8-11초로 줄었습니다. 받아들여지지 않은 반복 뒤에는 분해하며, 기본값은 그대로 분해입니다. [사용법](packages/simcase/joule_steady3d.md#큰-모델을-반복으로-풀기).
