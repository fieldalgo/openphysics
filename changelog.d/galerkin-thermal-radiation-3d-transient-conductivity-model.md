# Added

## English

- `galerkin`: **transient 3D heat takes a `ThermalConductivityModel` together with `radiation`.** `solve_transient_heat_3d` used to refuse the pair; the radiating faces now enter the model's Newton solve of every interval (outward rate in the residual, 4 ε σ T³ in the exact tangent), and the result has `thermal_conductivity`, `outward_radiative_heat_rate` and the Newton records. Constant emissivity and ambient only (a `callback(time)` ambient with a model is refused); thermal contact stays refused. Checked against the lumped closed form (first order, 9.8e-4 of the drop at 400 steps), the steady 3D model solve at long time (1.3e-16), the interval balance (2.7e-16), Newton order 2.06 and scikit-fem (2.3e-15); a manufactured slab misses its registered order 1.8 (0.99, 1.06) on a one-cell-thick column, and its registered retry refined in all directions still misses it (1.35, 1.56, 1.66); both are recorded so. [Transient 3D with a conductivity model](docs/packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model).

## 한국어

- `galerkin`: **과도 3D 열이 `ThermalConductivityModel`과 `radiation`을 함께 받습니다.** 전에는 `solve_transient_heat_3d`가 둘을 함께 거부했습니다. 이제 복사 면이 구간마다 모델의 Newton 풀이에 들어가고(잔차에 바깥 열률, 정확한 접선에 4 ε σ T³), 결과에 `thermal_conductivity`, `outward_radiative_heat_rate`, Newton 기록이 있습니다. 방사율과 주변 온도는 상수만 받고(모델과 `callback(time)` 주변 온도는 거부), 열접촉은 계속 거부합니다. 집중 닫힌 해(1차, 400걸음에서 낙차의 9.8e-4), 긴 시간 끝의 정상 3D 모델 풀이(1.3e-16), 구간 열수지(2.7e-16), Newton 차수 2.06, scikit-fem(2.3e-15)과 대조했습니다. 제조해 슬래브는 한 칸 두께 기둥에서 등록한 차수 1.8에 못 미쳤고(0.99, 1.06), 모든 방향으로 세분한 등록 재시도도 못 미쳐(1.35, 1.56, 1.66) 둘 다 그대로 기록했습니다. [열전도율 모델과 함께 쓰는 과도 3D](packages/galerkin/thermal_radiation.md#열전도율-모델과-함께-쓰는-과도-3d).
