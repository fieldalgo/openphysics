# Changed

## English

- `simcase`: `mechanics.phase_field_fracture2d` documents save `initial_damage` (N,), the damage the path starts
  from (1 on the nodes the initial cracks hold, 0 elsewhere), in `fields.npz` in place of the index array
  `held_damage_nodes`, so every saved array is a registered quantity with its unit.
  [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: `mechanics.phase_field_fracture2d` 문서는 `fields.npz`에 색인 배열 `held_damage_nodes` 대신 경로가
  시작하는 손상 `initial_damage`(N,)(초기 균열이 묶는 절점에서 1, 나머지 0)를 저장합니다. 이제 저장되는 배열은 모두
  단위가 있는 등록 물리량입니다. [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
