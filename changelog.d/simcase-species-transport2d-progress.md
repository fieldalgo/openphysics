# Added

## English

- simcase: `solve_species_transport2d(doc, meshed, progress=...)` passes an optional `progress(t, accepted, rejected)` to galerkin's solve of a study in time, called after each accepted step; it only reads, and the arrays and summary are the same with or without it. `run` is unchanged. [Species transport](docs/packages/simcase/species_transport2d.md#mesh-once-solve-on-it-python).

## 한국어

- simcase: `solve_species_transport2d(doc, meshed, progress=...)`가 선택 인자 `progress(t, accepted, rejected)`를 시간 해석의 galerkin 풀이에 넘겨 받아들인 걸음마다 부릅니다. 읽기만 하므로 배열과 요약은 있든 없든 같습니다. `run`은 바뀌지 않습니다. [화학종 수송](packages/simcase/species_transport2d.md#격자를-한-번-만들고-그-위에서-풀기python).
