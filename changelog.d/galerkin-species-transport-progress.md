# Added

## English

- galerkin: `solve_species_transport` takes an optional `progress(t, accepted, rejected)`, called after each accepted step of a run in time with the time reached and the step counts so far; it only reads, and the result is the same with or without it. [Species transport](docs/packages/galerkin/species_transport.md#api).

## 한국어

- galerkin: `solve_species_transport`가 선택 인자 `progress(t, accepted, rejected)`를 받습니다. 시간 해석에서 받아들인 걸음마다 도달한 시각과 그때까지의 걸음 수로 부르며, 읽기만 하므로 결과는 있든 없든 같습니다. [화학종 수송](packages/galerkin/species_transport.md#api).
