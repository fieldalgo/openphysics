# Added

## English

- simcase: **fatigue life of a crack (`results.crack_growth`)** — a `mechanics.crack3d` document grows its crack to a length you give: the run solves several lengths and integrates the Paris law over the mean K_I along the front. For a crack across the whole width or a circular one inside the box. It checks that K_I stays even along the front, always states what it assumes, and gives the life from the largest K_I beside it. Constants that look like another unit give one `W-CRACK-GROWTH-SCALE`. Surface cracks and ellipses are refused, because they need two lengths. Not in Studio. [Fatigue life of a crack](docs/packages/simcase/crack_life.md).
- physmat: stress intensity takes `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)` and `ksi in^(1/2)`. Spellings such as `ksi√in` and `MPa sqrt(m)` are refused with the right one. [Units](docs/packages/physmat/units.md).

## 한국어

- simcase: **균열의 피로 수명(`results.crack_growth`)** — `mechanics.crack3d` 문서의 균열을 정한 길이까지 키웁니다. 실행이 여러 길이를 풀고, 앞면을 따른 K_I의 평균에 Paris 법칙을 적분합니다. 폭 전체를 지나는 균열과 상자 안에 묻힌 원형 균열에 씁니다. K_I이 앞면을 따라 고른지 검사하고, 가정을 늘 적으며, 가장 큰 K_I로 구한 수명도 함께 줍니다. 다른 단위로 보이는 상수는 `W-CRACK-GROWTH-SCALE`로 한 번 알립니다. 표면 균열과 타원은 길이가 둘 필요하므로 거부합니다. Studio에는 없습니다. [균열의 피로 수명](packages/simcase/crack_life.md).
- physmat: 응력 확대 계수에 `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)`, `ksi in^(1/2)`를 쓸 수 있습니다. `ksi√in`이나 `MPa sqrt(m)` 같은 꼴은 맞는 꼴을 알려 주며 거부합니다. [단위](packages/physmat/units.md).
