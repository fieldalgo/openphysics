# Added

## English

- `galerkin`: **3D induction heating** (`galerkin.induction_heating3d`). `induction_loss_density_3d` gives the time-averaged induced loss of every tetrahedron of a 3D eddy-current solve, from the exact Whitney mass, with no quadrature; its volume integral equals the solve's loss to rounding. `solve_steady_induction_heat_3d` heats a 3D steady heat solve on the same tetrahedra with it, and reports the temperature, the total loss and the loss in each region. `solve_steady_temperature_induction_heat_3d` iterates `sigma(T)` by relaxed Picard steps at fixed port currents or voltages. Validated against closed forms for a cylinder in a solenoid and for a long wire, against the axisymmetric engine on the same radial grid, against an independent 1D `sigma(T)` reference, and against stored scikit-fem 12.0.2 values. Total loss and temperature converge at second order. The element loss density converges at first order, which misses its registered bound (a property of lowest-order Nédélec fields). One twin comparison misses its bound by 4 %. [3D induction heating](docs/packages/galerkin/induction_heating_3d.md).

## 한국어

- `galerkin`: **3D 유도 가열**(`galerkin.induction_heating3d`). `induction_loss_density_3d`는 3D 와전류 풀이의 사면체마다 시간 평균 유도 손실을 정확한 Whitney 질량으로 구한다(구적 없음). 체적 적분은 풀이의 손실과 반올림 수준에서 같다. `solve_steady_induction_heat_3d`는 이 손실로 같은 사면체의 3D 정상 열을 풀고, 온도·총 손실·영역별 손실을 낸다. `solve_steady_temperature_induction_heat_3d`는 고정된 포트 전류나 전압에서 `sigma(T)`를 완화 Picard로 반복한다. 솔레노이드 속 원통과 긴 도선의 닫힌 꼴, 같은 반지름 격자의 축대칭 엔진, 독립 1차원 `sigma(T)` 기준, scikit-fem 12.0.2 저장값과 비교해 검증했다. 총 손실과 온도는 2차로 수렴한다. 요소 손실 밀도는 1차로 수렴해 등록 기준에 미달한다(최저차 Nédélec 장의 성질). 쌍둥이 비교 하나는 기준을 4 % 넘는다. [3D 유도 가열](packages/galerkin/induction_heating_3d.md).
