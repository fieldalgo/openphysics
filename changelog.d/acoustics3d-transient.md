# Added

## English

- `galerkin`: **transient 3D acoustics with absorbing boundaries.** `solve_acoustic_transient_3d` integrates the wave equation in time on P1 and P2 tetrahedra, from an initial pressure (`initial_acoustic_pressure`, a new registry quantity in Pa), boundary velocities given as numbers or functions of time, and first-order absorbing faces (`specific_acoustic_impedance`). The trapezoidal rule uses one sparse LU factorization. `AcousticTransient3DResult` returns the pressure at every time and the discrete energy. Registered before the code:
  - d'Alembert's duct pulse to 7.3e-3 (P2);
  - the absorbing end leaves 3.9e-4 ρcV0;
  - energy is conserved to 3.7e-12 and balances the boundary loss to 6.8e-14;
  - the transfer function converges to the frequency-domain solve at second order (1.6e-3 at dt = 2 µs).

  **Registered, not met:**
  - C1-a, the duct orders (P1 1.34, P2 1.25), limited by the sin² pulse's jump in second derivative; a sin⁴ pulse gives 1.89 and 1.97 (post hoc);
  - C3, the rigid-box Gaussian at dt = h/(2c) (0.39 at m = 8), limited by the trapezoidal phase error;
  - C5-a, the exact discrete identity with the anechoic end alone (5.0e-6), whose record cannot decay to 1e-14 because transverse modes trapped by the rigid side walls persist. With absorbing side walls it holds to 5.0e-9 (post hoc).

  [3D acoustics](docs/packages/galerkin/acoustics3d.md#transient-waves-time-domain-with-absorbing-boundaries).

## 한국어

- `galerkin`: **흡수 경계가 있는 3D 과도 음향이 생겼습니다.** `solve_acoustic_transient_3d`는 P1·P2 사면체에서 파동 방정식을 시간 적분합니다. 입력은 초기 압력(`initial_acoustic_pressure`, Pa 단위의 새 레지스트리 양), 수나 시간 함수로 준 경계 속도, 1차 흡수 면(`specific_acoustic_impedance`)입니다. 사다리꼴 규칙은 희소 LU 분해 하나를 씁니다. `AcousticTransient3DResult`는 각 시각의 압력과 이산 에너지를 돌려줍니다. 코드보다 먼저 등록한 기준대로:
  - 관의 d'Alembert 펄스와 7.3e-3(P2) 안에서 일치합니다;
  - 흡수 끝은 3.9e-4 ρcV0만 남깁니다;
  - 에너지는 3.7e-12까지 보존되고 경계 손실과 6.8e-14까지 맞습니다;
  - 전달 함수는 주파수 영역 풀이로 2차 수렴합니다(dt = 2 µs에서 1.6e-3).

  **등록, 미충족:**
  - C1-a, 관의 수렴 차수(P1 1.34, P2 1.25). sin² 펄스의 2계 도함수 불연속에 묶이며, sin⁴ 펄스는 1.89, 1.97입니다(사후 분석);
  - C3, dt = h/(2c)의 강체 상자 가우스 분포(m = 8에서 0.39). 사다리꼴 규칙의 위상 오차에 묶입니다;
  - C5-a, 무반사 끝만 있을 때의 정확한 이산 항등식(5.0e-6). 강체 옆벽에 갇힌 가로 모드가 남아 기록이 1e-14까지 줄지 않습니다. 옆벽도 흡수하면 5.0e-9로 성립합니다(사후 분석).

  [3D 음향](packages/galerkin/acoustics3d.md#과도-파동-흡수-경계가-있는-시간-영역).
