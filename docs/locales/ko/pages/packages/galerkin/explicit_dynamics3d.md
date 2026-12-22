# 3D 양해법 유한 변형 동역학(중앙 차분, 집중 질량)

[English](../../../../../packages/galerkin/explicit_dynamics3d.md)

`galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d`는 초탄성 고체의 운동을 양해 중앙 차분법으로 시간
적분합니다. 충격, 응력파, 낙하, 빠른 과도 현상처럼 파동을 분해하는 시간 간격이 안정 간격과 비슷한 문제에
맞습니다. 한 단계에 내부력 계산이 한 번 들고 선형 풀이는 없습니다. 재료 법칙은
[3D 초탄성](hyperelasticity3d.md)의 것(기본 Neo-Hookean, Mooney–Rivlin, Ogden)이라 응답은 기하와 재료 양쪽으로
비선형입니다. 큰 시간 간격으로 작은 진동을 풀 때는 음해법 [구조 과도 해석](structural_transient3d.md)을 쓰십시오.

```python
import numpy as np
from galerkin.explicit_dynamics3d import solve_explicit_dynamics_3d
from galerkin.mesh3d import box_mesh

# a 1 m steel bar, struck on x = 0 by a 0.1 ms velocity pulse of 0.5 m/s peak; the far end is free
mesh = box_mesh(1.0, 0.05, 0.05, 20, 1, 1)
c = np.sqrt(200e9 / 7800.0)                                  # bar wave speed, m/s
tau = 0.5 / c
pulse = lambda t: 0.5 * np.sin(np.pi * t / tau) ** 4 if t <= tau else 0.0
struck = [int(k) for k in np.flatnonzero(mesh.nodes[:, 0] == 0.0)]
velocity = {(k, 0): pulse for k in struck}
velocity.update({(k, j): 0.0 for k in struck for j in (1, 2)})
result = solve_explicit_dynamics_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.0, mass_density=7800.0,
                                    time=np.linspace(0.0, 1.8 / c, 91), prescribed_velocity=velocity)
far = np.flatnonzero(mesh.nodes[:, 0] == 1.0)
print(f"steps {result.step_count}, peak far-end velocity {result.velocity[:, far, 0].max():.3f} m/s "
      f"(2 x 0.5 m/s for a free end), energy balance {abs(result.energy_balance_error).max():.2e} J")
```

출력은 `steps 90, peak far-end velocity 0.955 m/s (2 x 0.5 m/s for a free end), energy balance
3.37e-03 J`입니다. 20칸의 성긴 메시에서는 반사된 정점이 4.5 % 낮고, 아래 C1 사다리는 160칸에서 0.02 %에
이릅니다.

## 기법

- **전체 Lagrange, 선형 사면체.** `Mesh3D`는 적분점 하나의 P1 사면체입니다. `F = I + grad_X u`일 때 내부력은
  `f_int = sum_e V_e B_e^T P(F_e)`이고, `P`는 고른 모델의 제1 Piola 응력입니다.
- **집중 질량.** 일관 질량의 행 합, 요소 절점마다 `rho V_e / 4`입니다. `M`이 대각이라 갱신에 풀이가 없습니다.
- **중앙 차분(속도 Verlet).**

      v_(n+1/2) = v_n + dt/2 M^-1 (f_ext(t_n) - f_int(u_n))
      u_(n+1)   = u_n + dt v_(n+1/2)
      v_(n+1)   = v_(n+1/2) + dt/2 M^-1 (f_ext(t_(n+1)) - f_int(u_(n+1)))

  2차이고 심플렉틱입니다. 감쇠가 없으면 에너지 오차는 유계로 남고 표류하지 않습니다.
- **감쇠.** `mass_proportional_damping_coefficient` alpha(1/s)는 자유 성분에 `-alpha M v`를 더하며, 각 반 단계
  안에서 시간 중심으로 둡니다: `(1 + alpha dt/4) v' = (1 - alpha dt/4) v + dt/2 M^-1 r`. alpha = 0이면 감쇠 없는
  기법과 정확히 같습니다.
- **지정 운동.** `prescribed_velocity`는 그 이력에서 반 단계와 단계 끝의 속도를 정합니다.
  `prescribed_displacement`는 `u_(n+1)`을 정하고, 그 속도는 이력의 중앙 차분
  `(d(t + dt/2) - d(t - dt/2)) / dt`(2차)입니다.
- **하중.** `body_force_density`(기준 부피 m^3당 N)와 `traction`(`{외부 면 태그: 기준 면적당 Pa}`)은 벡터이거나
  기준 절점 위치와 시간의 함수 `field(points (P, 3), t)`입니다. 사하중이며 질량처럼 집중합니다. 요소 절점마다
  V/4, 면 절점마다 A/3입니다.
- **반력.** `reaction_force`는 지정 성분에서 마지막 반 단계로 구한 `M a - (f_ext - f_int)`입니다.

## 안정 간격

중앙 차분은 `dt <= 2 / omega_max`에서 안정합니다. `omega_max^2`은 `M^-1 K_t`의 가장 큰 고유값이고, `K_t`는 현재
상태의 접선 강성입니다. 간격은 요소별로 묶습니다:

    omega_e^2 = (4 / rho_e) lambda_max((I ⊗ G_e^(1/2)) A_e (I ⊗ G_e^(1/2))),    G_e = sum_a g_a g_a^T,

`A_e = dP/dF`는 요소의 `F`에서 구하고, `g_a`는 형상 함수 기울기입니다. 적분점 하나의 P1 요소에서는 정확합니다
(`K_e = V B^T A B`, `B B^T = I ⊗ G_e`). 그래서 늘어나거나 눌린 요소의 기하 강성도 들어갑니다. 요소 한계는 전체
`omega_max^2`의 상한이므로 `dt_est = 2 / sqrt(max_e omega_e^2)`은 참 한계를 넘지 않습니다(C5-c).

- `time_step=None`(기본값)은 `safety_factor * dt_est`를 쓰고(`safety_factor = 0.9`), `ESTIMATE_INTERVAL = 20`
  단계마다와 각 출력 시각에서 다시 추정합니다.
- 각 출력 구간은 그 간격을 넘지 않는 같은 크기의 단계로 나눕니다. 온전한 단계 옆의 짧은 마지막 단계는 매개
  불안정성을 일으키므로(아래 결함) 쓰지 않습니다.
- 다시 추정한 값이 마지막 점검 뒤에 쓴 간격보다 작으면 그 점검 상태로 돌아가 새 추정값으로 이어 갑니다.
  `ROLLBACK_LIMIT = 8`번 연달아 돌아가면 멈춥니다.
- 고정 `time_step`이 처음 추정값보다 크면 거부하고, 나중 추정값보다 크면 실행을 멈춥니다.
- `det F <= 0`인 요소가 생기면 실행을 멈춥니다.

두 멈춤 모두 `ExplicitDynamicsError`를 일으킵니다. 그 `result`에는 도달한 출력과, 맨 끝에 마지막 유효 상태가
들어 있고, `element`는 뒤집힌 사면체이거나 None입니다.

## 결과

`ExplicitDynamics3DResult`는 각 출력 시각(S개 출력, N개 절점)에서 다음을 담습니다:

- `time` (S,) s; `displacement`와 `velocity` (S, N, 3), m와 m/s; `reaction_force` (S, N, 3) N;
- `kinetic_energy`, `strain_energy`, `external_work`(하중과 반력, 시간에 사다리꼴), `dissipated_energy`,
  `energy_balance_error = K + W - W_ext + D - (K + W)(t_0)`, 모두 (S,) J;
- `linear_momentum` (S, 3) kg m/s, 원점에 대한 `angular_momentum` (S, 3) kg m^2/s, 가한 힘과 반력의 `impulse`
  (S, 3) N s;
- `stable_time_step`과 `time_step` (S,) s; `step_count`와 `rollback_count`.

배열은 읽기 전용입니다. 단위는 모두 SI이고, 문자열 양과 JAX나 PyTorch 값은 거부합니다.

## 검증

기준은 코드보다 먼저 등록했습니다. 판정 실행 전에 쓴 수정안이 C1 펄스, C3 끝 시각과 시간 사다리 메시, C5의
"유계"와 "증가"의 뜻, C5-d 점검, C6 구간, C7-c 실행을 바꾸고 C12와 C13을 더했습니다. 개발 중의 탐색 실행은
수정안과 함께 공개했습니다. 시험: `tests/galerkin/test_explicit_dynamics3d.py`(사례는
`tests/galerkin/explicit_dynamics_cases.py`). OpenBLAS 스레드 하나로 측정했습니다.

| | 점검 | 기준 | 측정 |
|---|---|---|---|
| C1 | 강철 막대 1 × 0.05 × 0.05 m(ν = 0), x = 0에 속도 펄스 V0 sin⁴(πt/τ), τ = 0.5 L/c, V0 = 0.5 m/s, 1.8 L/c까지 d'Alembert와 비교; n × n/20 × n/20칸 | a: n = 160(자유 끝)에서 rel ≤ 2e-2; b: 80 → 160 차수 ≥ 1.8; c: 끝 속도 2V0의 2 % 안; d: 고정 끝 응력 2ρcV0의 2 % 안; e: 중앙 정점 시각 1 % 안 | a: 0.109, 0.032, 8.7e-3(n = 40, 80, 160); b: 1.78, 1.87; c: 0.99983(면 위 퍼짐 0.9 %); d: 0.99925; e: 3.3e-4 |
| C2 | x = 0에 고정한 막대, 1차 모드 초기 속도, 20주기, n = 80 | a: 이산 고유 진동수 대비 ≤ 1e-3; b: c/(4L) 대비 ≤ 5e-3; c: 이산 모드 다섯 개, 정확해 대비 ≤ 2e-2 | a: 3.4e-6; b: 1.3e-5; c: ≤ 1.3e-3 |
| C3 | 단위 정육면체의 제조 유한 변형 운동(회전 0.3 sin ωt에 0.15 sin ωt g(X), \|F − I\| 0.5까지), 모든 면 지정, 1.25주기까지 | a: 공간 차수 ≥ 1.8(n = 4, 8, 16); b: 시간 차수 ≥ 1.9(n = 8, Δt₀/16 대비); c: n = 16에서 뒤집힘 없음, 에너지 ≤ 1e-3 | a: l2 8.4e-3, 2.0e-3, 5.1e-4, 차수 2.07, 1.97; b: 차수 2.01, 2.08(운동을 따라 가장 작은 추정값에서 정한 간격, 사후, 아래); c: 뒤집힘 없음, 에너지 2.4e-7 |
| C4 | 전단파 속도의 1 %로 도는 자유 0.2 m 정육면체, 10회전 | a: 각운동량 ≤ 1e-10, 선운동량 ≤ 1e-12; b: 변형 에너지 ≤ 1e-4 K0; c: \|K + W − K0\| ≤ 1e-4 K0 | a: 2.6e-14, 1.9e-15; b: 2.0e-5; c: 1.5e-7 |
| C5 | 막대 n = 40, 정육면체 n = 4, 절점을 0.2 h 흔든 정육면체; eigsh로 Δt_true = 2/√λmax(K, M) | a: 0.99 Δt_true로 5000단계: 선형 보존 에너지 상승 ≤ 1e-4; 1.01 Δt_true에서는 증가; b: 감쇠(α = 0.1 ω)에서 상승 없음; c: Δt_est ≤ Δt_true, 정규 메시에서 ≥ 0.5 Δt_true; d: 요소 한계와 유한 차분 접선 ≤ 1e-6; e: 압축한 정육면체가 되돌아가고 끝까지 감 | a: 셋 모두 상승 ≤ 1.3e-6; 1.01 실행은 모두 요소가 뒤집혀 멈춤; b: 상승 0; c: 비 0.849, 0.730, 0.396(흔든 메시, 보고만); d: 3.3e-11; e: 1번 되돌아가고 끝남 |
| C6 | x = 0에 고정하고 x = L에 1e3 Pa 가로 견인 계단을 준 막대, ν = 0.3, 12 ms까지, `solve_structural_transient_3d`(일관 질량, Newmark, Δt_est/2)와 비교 | n = 80에서 끝 이력 rel ≤ 3e-2, n = 40보다 작음 | 4.3e-4(n = 80), 2.4e-3(n = 40) |
| C7 | 장부 | a: energy_balance_error가 max(K + W + \|W_ext\|)의 1e-3 이하(C1 n = 160, C3 n = 16), 1e-4 이하(C4); b: 운동량 변화와 충격량 ≤ 1e-9; c: n = 20에서 C2 200주기, 에너지 표류 ≤ 1e-4 | a: 3.5e-5, 2.4e-7, 1.5e-7; b: 4.7e-14; c: 1.7e-8 |
| C8 | 멈춤과 거부 | 0.3 c_d 충격은 요소를 뒤집고 마지막 유효 상태와 함께 오류를 냄; ν > 0.45, ν ≤ −1, Δt_est를 넘는 간격, 문자열과 live 입력, 두 번 지정한 성분, 증가하지 않는 시각, (0, 1] 밖의 safety_factor를 거부 | 모두 등록대로 |
| C9 | 사본에 결함 여섯 개 주입 | 지정한 기준이 각각 실패 | 여섯 개 모두 잡힘(아래) |
| C10 | 두 번 실행; OpenBLAS 커널 | 비트 단위 동일; Haswell과 SkylakeX에서 C1, C3, C5 성립 | 비트 단위 동일; C1, C3, C5 시험과 느리지 않은 시험이 두 커널에서 모두 통과 |
| C11 | 비용 | 느리지 않은 시험 ≤ 60 s; 느린 사다리 합계 ≤ 20분; 10⁵ 사면체에서 한 단계 ≤ 0.5 s | 느리지 않은 시험 13 s; 105,456 사면체에서 한 단계 0.34 s; 느린 실행: **등록, 미충족**, 프로세스 시간 43.5분(아래) |
| C12 | scikit-fem 12.0.2 내부력(자체 Neo-Hookean 형식)과 질량, 시험 자체의 leapfrog; 1 × 0.2 × 0.2 상자를 15 × 3 × 3칸, 400단계, 끝 이동 0.29 m, 전단 0.64까지 | 변위 이력이 정점의 1e-12 이하 | 1.0e-14 |
| C13 | Mooney–Rivlin(c01 비율 0.3)과 Ogden((1, 1.3), (0.2, 5), (−0.05, −2)) | a: 내부력과 에너지의 유한 차분 ≤ 1e-7; b: 접선 점검 ≤ 1e-6; c: n = 2에서 C4 회전 한 바퀴: 각운동량 ≤ 1e-10, 에너지 ≤ 1e-4 | MR a 1.6e-10, b 3.7e-11, c 4.8e-14, 5.8e-7; OG 2.1e-10, 6.3e-11, 3.0e-14, 5.8e-7 |

**C3, 간격의 사후 변경.** 등록은 시간 사다리에 Δt₀ = 0.8 Δt_est, 공간 사다리에 Δt = 0.5 Δt_est를 정했지만 어느
상태의 추정값인지는 정하지 않았습니다. 변형 전 시작 상태에서 잡으면 n = 4 시간 사다리의 고정 간격이 실행 뒤쪽의 변형된 물체의
추정값을 넘었고, 솔버는 C8대로 실행을 멈췄습니다. 물체는 변형하면서 뻣뻣해지며, 정확한 운동을 따라 가장 작은 추정값은
처음 값의 0.79(n = 4), 0.77(n = 8)입니다. 이제 두 사다리 모두 정확한 운동의 101개 상태에서 가장 작은 추정값을 씁니다. 판정
C3 실행은 이 선택을 썼습니다. 주입 실행이 멈춤에 걸린 뒤에 정했으므로 사후로 표시합니다.

**C11, 등록, 미충족.** 판정 느린 실행은 프로세스 시간으로 모두 43.5분이 걸려 20분을 넘었습니다. C3 17.2분(n = 16 공간
사다리 8.0분, n = 8 시간 사다리 7.4분), C1 8.8분(n = 160에서 4.6분과 3.9분), C6와 C7-c 8.7분(n = 80에서 양해 5.2분, 음해
2.9분), C2, C4, C5, C12, C13 8.5분(n = 80의 C2 6.1분)입니다. 프로세스 네 개로 나누면 벽시계 시간은 17.2분이었습니다. 등록의
비용 표는 초당 단계 수를 낮게 잡았습니다. n = 160의 C1을 1–2분으로 추정했습니다. 다음 조치는 여기서처럼 느린 사례를 병렬
프로세스로 돌리거나, C3의 시간 사다리를 n = 4로 옮기는 것입니다.

**C6.** 두 엔진은 같은 P1 이산화를 쓰므로, 비교는 공간 오차가 아니라 집중 질량과 시간 기법을 잽니다. 이 메시에서
P1 사면체는 굽힘에 뻣뻣합니다. 끝 처짐의 정점은 n = 40에서 8.5 ms에 7.8e-6 m, n = 80에서 11.4 ms에 1.24e-5 m입니다.

**첫 판정 실행에서 찾은 결함.** 첫 판은 온전한 단계들 뒤에 짧은 단계 하나로 각 출력 시각에 내려앉았습니다. n = 80의
C2(주기당 출력 50개)에서 짧은 단계와 긴 단계가 번갈아 가장 짧은 모드에 에너지를 밀어 넣었고, 약 7주기 뒤에 요소가
뒤집혔습니다. 이제 각 출력 구간을 같은 크기의 단계로 나눕니다. `test_equal_steps_keep_dense_outputs_stable`(n = 40의
C2, 8주기, 주기당 출력 50개)은 옛 방식에서 실패하고 지금은 통과합니다. 판정 실행은 고친 뒤 다시 시작했고, 앞선 수치는
버렸습니다.

**주입(C9).** 각각 모듈 사본에 손으로 넣었습니다:

| 주입한 결함 | 측정 | 주입 | 정상 |
|---|---|---|---|
| (a) 집중 질량을 절반으로 | C1-e 정점 시각(n = 40, 고정 끝); C2-b(n = 40) | −0.194; 요소가 뒤집힘 | 5.9e-3; −5.1e-5 |
| (b) 둘째 반 단계에 첫 반 단계의 힘 | C3-b 시간 사다리(n = 4, 8), C7-a(C1 n = 40, C3 n = 8) | 모든 실행에서 요소가 뒤집힘 | n = 4에서 차수 1.97, 2.06 |
| (c) 추정값의 접선을 F = I에서(기하 강성 없음) | C5-d | 0.336 | 3.3e-11 |
| (d) 견인 부호를 반대로 | C6 rel(n = 20) | 2.0 | 7.5e-3 |
| (e) 응력에서 −μ ln J 항을 뺌 | n = 4, 8의 C3-a l2 | 1.43e-2, 8.6e-3(차수 0.73) | 8.4e-3, 2.0e-3 |
| (f) W_ext에서 반력 일을 뺌 | C7-a(C1 n = 40) | 1.0 | 5.9e-4 |

## 한계

- **선형 사면체만.** `QuadraticMesh3D`는 거부합니다. P1 사면체는 성긴 메시에서 굽힘에 잠기고 ν가 0.5에 다가가면
  부피로 잠깁니다. ν가 0.45를 넘으면 거부합니다(`MAX_POISSON_RATIO`). 감차 적분, 모래시계 제어, 혼합 정식화는
  없습니다.
- **작은 변형에서 변형 에너지의 반올림.** `hyperelasticity3d`의 에너지 함수를 그대로 씁니다.
  `W = mu/2 (tr C - 3) - mu ln J + ...`는 O(eps^2)까지 상쇄하므로 W에는 약 eps_mach/eps^2의 상대 반올림 오차가
  있습니다. 변형 1e-7에서 약 1e-2입니다. 힘에는 영향이 없지만, 변형이 약 1e-4보다 작으면 에너지 수지를 판정할 수
  없습니다.
- **뒤틀린 메시에서 추정값은 보수적입니다.** 요소 한계는 C5 막대에서 참 한계의 0.85, 정규 정육면체에서 0.73,
  절점을 흔든 정육면체에서 0.40입니다. 그래서 뒤틀린 메시는 필요보다 단계를 더 씁니다.
- 사하중만(종동 압력 없음), 접촉 없음, 소성이나 속도 의존성 없음, 열 연성 없음, 질량 스케일링과 부분 순환 없음.
  감쇠는 질량 비례뿐입니다.
- 프로세스 하나, 요소 반복은 스레드 하나(NumPy 벡터화): 4코어 Linux 기계에서 105,456 사면체에 재추정을 포함해
  단계당 약 0.34 s입니다.
