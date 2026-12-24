# Added

## English

- simcase: **`mechanics.cohesive2d` documents** — cohesive-zone delamination of the interface between two regions of a `2d` component through `galerkin.cohesive_zone2d`, without Python: the mixed-mode law, initial cracks along the interface, supports by component, load and control patterns on boundaries, and a path of controlled displacements with unloading. A crack end that is not on an interface node is refused, not moved. A path that stops keeps its converged steps (`E-PATH-STOPPED`). The summary gives the energy balance after each step and the engine's warnings about it. One registered check is not met and is on the page: beam theory's error does not fall with the mesh at the first growing step. One example. Not in Studio. [2D delamination](docs/packages/simcase/mechanics_cohesive2d.md).
- physmat: `load_pattern_weight` (documents), document and result places for the cohesive law's constants, and a document place for `control_displacement`.

## 한국어

- simcase: **`mechanics.cohesive2d` 문서** — `2d` 구성 요소의 두 영역 사이 계면의 응집 영역 박리를 Python 없이 `galerkin.cohesive_zone2d`로 풉니다. 혼합 모드 법칙, 계면을 따른 초기 균열, 성분별 지지, 경계의 하중·제어 패턴, 되돌림을 포함한 제어 변위 경로를 받습니다. 계면 절점에 있지 않은 균열 끝은 옮기지 않고 거부합니다. 멈춘 경로는 수렴한 걸음을 남깁니다(`E-PATH-STOPPED`). 요약에 걸음별 에너지 균형과 그에 대한 엔진의 경고가 있습니다. 등록한 검사 하나는 충족하지 못했고 문서에 있습니다. 보 이론과의 오차가 첫 진전 걸음에서 메시에 따라 줄지 않습니다. 예제 하나. Studio에는 없습니다. [2D 박리](packages/simcase/mechanics_cohesive2d.md).
- physmat: `load_pattern_weight`(문서), 응집 법칙 상수의 문서·결과 자리, `control_displacement`의 문서 자리.
