# Changed

## English

- `galerkin`: **Axisymmetric TM0 solves on graded meshes no longer spend minutes in the factorization.** The sparse factor of `solve_axisymmetric_tm0` and `sweep_axisymmetric_tm0` now uses SuperLU's symmetric mode with its symmetric ordering. Without it SuperLU stored seven times the entries on a mesh with 28,025 unknowns, and one frequency took more than five minutes at 107,836 unknowns. Results change by rounding: S by at most 3.0e-12 in 139 solves from 1 Hz to 600 GHz, with the same refusals beside resonances. [Axisymmetric TM0](docs/packages/galerkin/axisymmetric_tm0.md).

## 한국어

- `galerkin`: **크기가 고르지 않은 메시의 축대칭 TM0 풀이가 더는 분해에 몇 분씩 쓰지 않습니다.** `solve_axisymmetric_tm0`와 `sweep_axisymmetric_tm0`의 희소 분해가 대칭 순서와 함께 SuperLU의 대칭 모드를 씁니다. 이것이 없으면 SuperLU는 미지수 28,025개인 메시에서 일곱 배 많은 자리를 저장했고, 107,836개에서는 진동수 하나에 5분이 넘게 걸렸습니다. 결과는 반올림만큼 바뀝니다. 1 Hz부터 600 GHz까지 139번의 풀이에서 S의 변화는 최대 3.0e-12이고, 공진 옆의 거부는 같습니다. [축대칭 TM0](packages/galerkin/axisymmetric_tm0.md).
