# Changed

## English

- `simcase`, `galerkin`: **the ports of `em.driven3d` absorb higher modes by their own constants, and scattering matrices change where a port is near an obstacle.** They were absorbed with the constant of TE10. On new guides with a slab over a part of the width the largest error fell from 0.30 to 0.10, and near the next cutoff from 0.12 to 0.02; with far ports S changes by less than 1e-4. A guide without loss now keeps its power to 1e-11. Lossless runs take from 24 % less to 20 % more time; with loss, an absorbing face or a matched layer 30 to 71 % more. Metal within 0.05 widths of a port can still make S wrong (`W-PORT-NEAR`, whose limit is now 0.02). `scattering_matrix_3d` and `solve_time_harmonic_electric_field_3d` take `higher_modes=True` for it; their default and its results are unchanged. [Is a port far enough from the dielectric?](docs/packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric).

## 한국어

- `simcase`, `galerkin`: **`em.driven3d`의 포트가 고차 모드를 저마다의 상수로 흡수하며, 포트가 물체에 가까우면 산란 행렬이 바뀝니다.** 전에는 TE10의 상수로 흡수했습니다. 너비의 일부를 채운 판이 든 새 도파관에서 가장 큰 오차가 0.30에서 0.10으로, 다음 차단 가까이에서는 0.12에서 0.02로 줄었습니다. 포트가 멀면 S는 1e-4 안에서만 바뀝니다. 손실이 없는 도파관은 이제 전력을 1e-11까지 보존합니다. 손실이 없으면 시간이 24 % 줄거나 20 %까지 늘고, 손실, 흡수면, 정합층이 있으면 30–71 % 늡니다. 금속이 포트에서 너비의 0.05배보다 가까우면 S가 여전히 틀릴 수 있습니다(`W-PORT-NEAR`, 문턱은 이제 0.02). `scattering_matrix_3d`와 `solve_time_harmonic_electric_field_3d`는 이를 위해 `higher_modes=True`를 받으며, 기본값과 그 결과는 그대로입니다. [포트가 유전체에서 충분히 먼가?](packages/simcase/em_driven3d.md#포트가-유전체에서-충분히-먼가).
