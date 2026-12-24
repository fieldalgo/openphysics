# Added

## English

- `galerkin`: **the heat solves say when strong convection on a coarse mesh makes their numbers wrong.** Beside a held edge the convective heat was +8.6 % too high at h dx/k = 1 and above +100 % at 50 in every engine measured, and P1 and hexahedral surfaces went up to 36 K past the ambient temperature, without a word. `solve_steady_heat`, `solve_transient_heat`, `solve_steady_heat_3d`, `solve_transient_heat_3d` and `solve_steady_heat_hex_3d` now issue `galerkin.TemperatureBoundWarning` after the solve: when a temperature leaves the range of its prescribed, ambient and start temperatures (naming the causes: obtuse angles, convection, radiation, the consistent mass), when no bound exists and the solve may overshoot, and when the surface temperature bends within the face elements on P1 faces, so that the heat is probably not mesh-converged. The result's new `temperature_bounds` records the bounds, the causes, the largest h dx/k of each convective tag and the bending indicator. Results are unchanged. [Strong convection on coarse meshes](docs/packages/galerkin/thermal_flux_robin.md).

## 한국어

- `galerkin`: **열 풀이가 거친 망의 강한 대류로 수가 틀릴 때 알립니다.** 고정 모서리 옆의 대류 열이 잰 모든 엔진에서 h dx/k = 1일 때 +8.6 %, 50일 때 +100 % 넘게 컸고, P1과 육면체 표면은 주변 온도를 36 K까지 넘었는데 아무 말이 없었습니다. 이제 `solve_steady_heat`, `solve_transient_heat`, `solve_steady_heat_3d`, `solve_transient_heat_3d`, `solve_steady_heat_hex_3d`는 풀이 뒤에 `galerkin.TemperatureBoundWarning`을 냅니다. 온도가 고정·주변·시작 온도의 범위를 벗어날 때(원인: 둔각, 대류, 복사, 일관된 질량), 범위가 없고 넘칠 수 있을 때, 그리고 P1 면에서 표면 온도가 면 요소 안에서 휘어 열이 망에 수렴하지 않았을 때입니다. 결과의 새 `temperature_bounds`에 범위, 원인, 대류 태그마다 가장 큰 h dx/k와 휨 지표를 기록합니다. 결과는 바뀌지 않습니다. [거친 망에서의 강한 대류](packages/galerkin/thermal_flux_robin.md).
