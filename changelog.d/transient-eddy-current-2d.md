# Added

## English

- `galerkin`: **2D transient (time-domain) eddy currents.** `solve_transient_eddy_current` (planar `A_z`) and `solve_transient_axisymmetric_eddy_current` (`A_phi`) integrate `K A + M_sigma dA/dt = sources` from rest with BDF2 (one backward-Euler start) or backward Euler on a uniform time grid. Planar conductors are current- or voltage-driven and flux walls may vary in time; stranded coils are current- or voltage-driven through a winding resistance. Results are time series of the potential, flux density, current density, currents, voltages, Joule loss and magnetic energy. Sixteen gates were registered before the code: flux steps against Fourier, `erfc` and Bessel series, time orders, sinusoidal steady states against the frequency-domain solvers, an RL step, voltage round trips, energy balance, injected faults, determinism and refusals. All are met except the cylinder's spatial order (1.36 against 1.8, registered, not met; its error, 3.6e-5, meets the 1e-3 gate). [2D transient eddy currents](docs/packages/galerkin/transient_eddy_current.md#validation).

## 한국어

- `galerkin`: **2D 과도(시간 영역) 와전류.** `solve_transient_eddy_current`(평면 `A_z`)와 `solve_transient_axisymmetric_eddy_current`(`A_phi`)가 균일한 시간 격자에서 정지 상태부터 `K A + M_sigma dA/dt = 원천`을 BDF2(후진 Euler 한 걸음으로 시작) 또는 후진 Euler로 적분합니다. 평면 도체는 전류 또는 전압으로 구동하고 자속벽은 시간에 따라 바뀔 수 있으며, 권선 코일은 권선 저항을 거쳐 전류 또는 전압으로 구동합니다. 결과는 퍼텐셜·자속 밀도·전류 밀도·전류·전압·줄 손실·자기 에너지의 시계열입니다. 코드보다 먼저 판정 16개를 등록했습니다: 자속 계단을 푸리에·`erfc`·베셀 급수와 비교, 시간 차수, 주파수 영역 풀이기와 비교한 정현 정상 상태, RL 계단, 전압 왕복, 에너지 수지, 주입 결함, 결정성, 거부. 원통의 공간 차수(1.36, 기준 1.8, 등록했으나 미충족)를 빼고 모두 충족합니다. 그 오차 3.6e-5는 기준 1e-3을 충족합니다. [2D 과도 와전류](packages/galerkin/transient_eddy_current.md#검증).
