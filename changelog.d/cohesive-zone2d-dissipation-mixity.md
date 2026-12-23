# Fixed

## English

- `galerkin`: **the dissipated energy of a 2D cohesive interface is right in mixed mode.** `dissipated_energy_per_depth` of `solve_cohesive_zone_2d` was integrated at the mode mixity of each substep's end alone, which made it 1.5–2.6 % low in a double cantilever beam with only one arm loaded in 10 µm steps. It now averages the mixity where a point's damage last grew and the one at the end, and external work minus strain energy matches it within 0.10–0.22 % there. Values change where the mixity changes with the damage; the tables list them before and after. Force, damage, displacement and every other field are bit-identical. [Dissipated energy in mixed mode](docs/packages/galerkin/cohesive_zone2d.md#dissipated-energy-in-mixed-mode).

## 한국어

- `galerkin`: **혼합 모드에서 2D 응집 계면의 소산 에너지가 맞습니다.** `solve_cohesive_zone_2d`의 `dissipated_energy_per_depth`는 하위 단계 끝의 모드 혼합비 하나로 적분해서, 한쪽 팔에만 10 µm 단계로 하중을 준 DCB에서 1.5–2.6 % 작게 나왔습니다. 이제 점의 손상이 마지막으로 자란 때와 끝의 혼합비로 구한 값을 평균하고, 거기서 외부 일에서 변형 에너지를 뺀 값과 0.10–0.22 % 안에서 맞습니다. 손상과 함께 혼합비가 바뀌는 곳의 값이 바뀌며, 문서의 표에 전과 후를 적었습니다. 힘, 손상, 변위와 나머지 결과는 비트까지 같습니다. [혼합 모드의 소산 에너지](packages/galerkin/cohesive_zone2d.md#혼합-모드의-소산-에너지).
