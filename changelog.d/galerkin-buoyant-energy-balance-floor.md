# Fixed

## English

- `galerkin`: **`solve_buoyant_flow` and `solve_low_mach_buoyant_flow` no longer report a closed cavity at one temperature as 100 % out of balance, and `thermal.buoyant2d` no longer warns `W-ENERGY-BALANCE` for it.** With both walls at one temperature every heat rate is rounding (about 1e-27 W/m), and `relative_energy_balance`, the net over the largest term, came out 1.0. Its scale now holds the heat rows' rounding, eps · sum(|A| |T|) / 1e-3, as the transient engine's warnings; the air cavity now reads 6e-20, and the side-heated example is unchanged (5.9e-15). [Buoyant flow](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **`solve_buoyant_flow`와 `solve_low_mach_buoyant_flow`가 한 온도인 닫힌 공동을 100 % 어긋났다고 더는 내지 않고, `thermal.buoyant2d`도 그 경우에 `W-ENERGY-BALANCE`를 더는 내지 않습니다.** 두 벽이 한 온도이면 모든 열 유량이 반올림이고(약 1e-27 W/m), 순 수지를 가장 큰 항으로 나눈 `relative_energy_balance`가 1.0으로 나왔습니다. 이제 그 크기에 과도 엔진의 경고처럼 열 행의 반올림 eps · sum(|A| |T|) / 1e-3이 들어갑니다. 공기 공동은 6e-20으로 나오고, 옆면 가열 예제는 그대로입니다(5.9e-15). [부력 유동](packages/galerkin/buoyant_flow.md).
