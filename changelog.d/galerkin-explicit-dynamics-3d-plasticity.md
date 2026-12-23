# Added

## English

- `galerkin`: **J2 plasticity in explicit dynamics.** `solve_explicit_dynamics_3d(model=J2Plasticity(...))` runs finite-strain J2 plasticity (F = Fe Fp, Hencky elasticity, the backward exponential map of `finite_strain_plasticity3d`) with `LinearHardening`, `VoceHardening` or `TabularHardening`, together with contact. The default `nodal_volume=True` averages the volumetric part over nodal volumes (Bonet and Burton's average nodal pressure, written as an energy), so linear tetrahedra do not lock in plastic flow: the thick-cylinder limit pressure is within 0.2 % on 8 × 16 cells, against 3.8 % without it. A run with `nodal_volume=False` that yields ends with a `PlasticLockingWarning`. The stable-step bound covers the nodal volume by Cauchy–Schwarz and holds at plastic states. The energy balance books the plastic work exactly. An inverted element stops the run with its number. New results: `plastic_dissipated_energy`, `equivalent_plastic_strain`, `pressure`; new registry quantities `flow_stress`, `saturation_stress`, `saturation_rate`, `plastic_dissipated_energy`. Registered before the code:
  - the point update matches the implicit engine's to 6.7e-14 on 200 paths;
  - a thick cylinder matches the implicit solver within 0.12 %;
  - plastic waves in uniaxial strain within 0.25 % on the finest mesh;
  - the Taylor bar within 0.7 % in length and 3.8 % in foot radius on the coarsest mesh;
  - energy balances ≤ 7.8e-4.

  **Registered, not met:**
  - P1-b: Voce and table hardening in slow uniaxial tension, 1.04e-3 and 1.63e-3 against 1e-3 (linear 5.6e-4);
  - P4: the plateau and plastic-wave-speed errors do not decrease monotonically against the small-strain theory, being smaller than its finite-strain correction; against the finite-strain solution they do;
  - P7: on the Taylor bar the step estimate is 0.367 of the true step against at least 0.4, on the safe side: a plastic run costs up to 2.7 times the steps;
  - P9: two of seven injected defects are not caught by the registered criteria (a step bound without its volumetric part, a wrong Voce derivative); two fast checks added after the judgement catch them.
  - P11: the two slow test files take 1,100 s against 900 s, measured beside three other runs.

  Without bulk viscosity (an option, added separately) the ringing behind a strong shock is locked into the plastic strain (Limits), and an initial displacement beyond yield is returned at the start.

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#j2-plasticity).

## 한국어

- `galerkin`: **양해법 동역학에 J2 소성이 생겼습니다.** `solve_explicit_dynamics_3d(model=J2Plasticity(...))`는 유한 변형 J2 소성(F = Fe Fp, Hencky 탄성, `finite_strain_plasticity3d`의 후진 지수 사상)을 `LinearHardening`, `VoceHardening`, `TabularHardening`과 함께, 접촉과도 함께 돌립니다. 기본값 `nodal_volume=True`는 부피 부분을 절점 부피에 걸쳐 평균하므로(Bonet와 Burton의 평균 절점 압력을 에너지로 쓴 꼴) 선형 사면체가 소성 흐름에서 잠기지 않습니다: 두꺼운 원통의 극한 압력이 8 × 16 셀에서 0.2 % 안이며, 없으면 3.8 %입니다. `nodal_volume=False`로 항복한 실행은 `PlasticLockingWarning`으로 끝납니다. 안정 간격 한계는 Cauchy–Schwarz로 절점 부피를 포함하며 소성 상태에서도 성립합니다. 에너지 수지는 소성 일을 정확히 장부에 넣습니다. 뒤집힌 요소는 그 번호와 함께 실행을 멈춥니다. 새 결과: `plastic_dissipated_energy`, `equivalent_plastic_strain`, `pressure`; 새 레지스트리 양 `flow_stress`, `saturation_stress`, `saturation_rate`, `plastic_dissipated_energy`. 코드보다 먼저 등록한 기준대로:
  - 점 갱신이 경로 200개에서 암시 엔진과 6.7e-14까지 맞습니다;
  - 두꺼운 원통이 암시 풀이와 0.12 % 안에서 맞습니다;
  - 단축 변형 소성파가 가장 고운 메시에서 0.25 % 안입니다;
  - Taylor 막대가 가장 성긴 메시에서 길이 0.7 %, 발 반지름 3.8 % 안입니다;
  - 에너지 수지 ≤ 7.8e-4.

  **등록, 미충족:**
  - P1-b: 느린 단축 인장에서 Voce와 표 경화가 1e-3 기준에 1.04e-3과 1.63e-3입니다(선형 5.6e-4);
  - P4: 평탄부와 소성파 속도 오차가 유한 변형 보정보다 작아 작은 변형 이론에 대해 단조롭게 줄지 않습니다. 유한 변형 해에 대해서는 줄어듭니다;
  - P7: Taylor 막대에서 간격 추정이 적어도 0.4 기준에 참 간격의 0.367이며, 안전한 쪽입니다: 소성 실행은 단계를 최대 2.7배 씁니다;
  - P9: 등록한 기준은 주입한 결함 일곱 중 둘(부피 부분 없는 간격 한계, 틀린 Voce 도함수)을 잡지 못합니다. 판정 뒤에 더한 빠른 확인 둘이 이들을 잡습니다.
  - P11: 느린 시험 파일 둘이 900 s 기준에 1,100 s이며, 다른 실행 셋 옆에서 잰 값입니다.

  체적 점성(따로 더한 옵션) 없이는 강한 충격파 뒤의 울림이 소성 변형률에 굳어지며(한계), 항복을 넘는 초기 변위는 시작에서 복귀합니다.

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#j2-소성).
