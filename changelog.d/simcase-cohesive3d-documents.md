# Added

## English

- simcase: **`mechanics.cohesive3d` documents** — cohesive-zone delamination of the interface between two layers of a `3d` component through `galerkin.cohesive_zone3d`, without Python. Initial cracks are pairs of regions, so the crack front is a drawn edge that the mesh follows; `front` gives the delaminated length in strips across the width. Energies, the work balance after each step and the engine's warnings are in the summary. Examples: `cohesive3d_double_cantilever_beam.json`, `cohesive3d_end_loaded_split.json`. [Delamination of a 3D interface](docs/packages/simcase/mechanics_cohesive3d.md).
- physmat: registry names `delaminated_length_increase`, `delaminated_area_increase`, `front_spread`, `strip_edges` and `strip_count`.

## 한국어

- simcase: **`mechanics.cohesive3d` 문서** — `3d` 구성 요소의 두 층 사이 계면의 응집 영역 박리를 Python 없이 `galerkin.cohesive_zone3d`로 풉니다. 초기 균열은 영역 쌍으로 주므로 균열 앞면은 그려 둔 모서리이고 메시가 그 선을 따릅니다. `front`는 폭을 나눈 띠마다 박리 길이를 줍니다. 요약에 에너지, 걸음마다의 일 수지, 엔진의 경고가 있습니다. 예제: `cohesive3d_double_cantilever_beam.json`, `cohesive3d_end_loaded_split.json`. [3D 계면의 박리](packages/simcase/mechanics_cohesive3d.md).
- physmat: 등록부 이름 `delaminated_length_increase`, `delaminated_area_increase`, `front_spread`, `strip_edges`, `strip_count`.
