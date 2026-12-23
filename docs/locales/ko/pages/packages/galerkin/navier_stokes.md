# 2D 정상 Navier–Stokes 유동(Taylor–Hood)

[English](../../../../../packages/galerkin/navier_stokes.md) | **한국어**

`galerkin.navier_stokes`는 정상 비압축성 Navier–Stokes 유동을 2D, 깊이 1 m당, SI 단위로 풉니다. 요소는
Taylor–Hood 삼각형(2차 P2 속도, 1차 P1 압력)입니다. [`galerkin.stokes`](stokes.md)에 대류항을 더한 것입니다.

```text
rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.navier_stokes import solve_navier_stokes
```

## 입력

`dynamic_viscosity`, `prescribed_velocity`, `traction`, `body_force_density`, `element_order`는
[`solve_stokes`](stokes.md)와 같습니다. 경계 처리, 구석 허용, 압력 게이지도 같습니다. 나머지 입력은 다음과 같습니다.

| 인자 | 뜻 |
|---|---|
| `mass_density` | `rho`, kg/m³. `>= 0`인 실수 스칼라 또는 정확한 영역 표. `0`이면 Stokes 유동입니다. |
| `initial_velocity` | `None`이면 Stokes 해에서 시작합니다. 아니면 P2 자유도 위치의 `(N + E, 2)` 배열이며 `NavierStokesResult.velocity`와 같은 형태입니다(예: 더 낮은 레이놀즈 수의 해). 지정 자유도 값은 지정값으로 바뀝니다. |

`traction`은 `sigma n`이며, 대류 형식의 do-nothing 조건입니다. 역류 안정화는 없어서, 출구로 유입이 생기면 수렴하지
않을 수 있습니다.

## 결과

`NavierStokesResult`는 `StokesResult`의 필드(`velocity`, `edges`, `pressure`, `volumetric_flow_rate_per_depth`,
`wall_shear_stress`, `viscous_dissipation_per_depth`)에 세 필드를 더 갖습니다.

- `newton_residuals`: 비선형 단계마다의 정규화 잔차. Picard 단계가 먼저, 그다음 Newton.
- `iteration_count`: 그 단계 수.
- `rounding_level`: 받아들인 반복값에서 절대 압력 수준의 반올림이 멈춤을 제한한 배수(무차원, [압력 기준](#압력-기준-2026-12-23)).

## 풀이

대류항은 대류 형식 `c(w; u, v) = int rho (w . grad) u . v`이고, 6×6 곱 규칙이 정확히 적분합니다. 반복은 세
단계로 진행합니다.

1. Stokes 해 또는 `initial_velocity`에서 시작합니다.
2. Picard(Oseen) 단계 `(A + C(u_k)) u_{k+1} + B^T p = f`를 상대 속도 갱신이 `1e-2` 미만이 될 때까지, 최대
   5회 합니다.
3. 정확한 Jacobian `A + C(u) + N(u)`로 Newton 단계를 정규화 잔차가 `1e-10` 이하가 될 때까지, 최대 25회
   합니다. `N(u)`의 원소는 `int rho N_i N_j du_c/dx_d`입니다.

모든 선형 풀이는 `galerkin.stokes`와 같습니다(희소 LU와 반복 개선 2회). 상한에 닿거나 잔차가 정체하면(Newton 5회
연속으로 감소율이 0.9보다 큼) `NavierStokesConvergenceError`가 나고, 그 `history`에 잔차가 담깁니다. 더 높은
레이놀즈 수로 가려면 낮은 레이놀즈 수에서 풀고, 그 속도를 `initial_velocity`로 넘깁니다.

## 검증

사례, 기준, 결과 전 수치(보간 오차, `beta_h`)는 2026-12-07 결과 전에 등록했습니다. 시험은
`tests/galerkin/test_navier_stokes_solver.py`이고, 닫힌 꼴은 `tests/galerkin/navier_stokes_cases.py`에 있습니다.
수렴 열은 속도 L2 / 속도 H1 / 압력 L2의 마지막 차수이며, 등록 요구는 `>= 2.8 / 1.8 / 1.8`입니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| N1 Poiseuille, `Re = rho U_mean H / mu` = 1, 100 | 정확해, 그리고 `solve_stokes`와 `1e-12` | 통과 |
| N2 `annulus_mesh(1, 2)` 위 Taylor–Couette, `Re = rho Omega_o r_o (r_o - r_i) / mu` = 1, 50 | 마지막 차수 | 3.00 / 2.00 / 2.00(Re 1); 3.15 / 2.09 / 2.00(Re 50) |
| N3 `[-0.5, 1] × [-0.5, 1.5]` 위 Kovasznay, Re 10, 40 | 마지막 차수. 최세 속도 H1·압력 L2가 보간 상한의 `C`배 안(`C` = 3, 10) | 3.01 / 2.00 / 2.04, 3.00 / 2.00 / 2.07. 최세 `2.70e-2 <= 7.41e-2`, `3.31e-3 <= 3.79e-2`(Re 10), `1.04e-2 <= 1.07e-1`, `8.68e-5 <= 7.32e-3`(Re 40) |
| N4 traction 경계가 있는 제조해, `mu = 0.05` | 마지막 차수 | 2.99 / 2.00 / 2.00 |
| Jacobian 대 중앙차분(2차 잔차에서 정확) | `1e-10` | 통과 |
| 뚜껑 구동 공동, Re 100, `16 × 16`, 같은 메시에서 독립 scikit-fem Taylor–Hood Newton 풀이의 저장값과 비교(맹검 계산; `tests/galerkin/test_crosscheck_navier_stokes.py`) | 모든 P2 자리 속도와 꼭짓점 압력이 `max(1e-10, 10 ×` 두 반올림 바닥`)` = `1e-10` 안 | 속도 `9.24e-13`, 압력 `3.62e-13` |
| Newton 2차 수렴(Kovasznay Re 40, `n = 32`) | `1e-12` 위 마지막 두 단계에서 `log r_{k+1} / log r_k >= 1.8` | **등록 미달**: 1.57, 1.77(잔차 `5.5e-3, 8.9e-4, 1.7e-5, 3.5e-9, 7e-16`) |
| `rho = 0`과 `solve_stokes`; 작은 `rho` | `1e-12`; Stokes와의 차가 `rho`에 선형(`1e-3`) | 통과 |
| 이산 에너지 항등식 `a(u, u) + c(u; u, u) = 하중 . u + 반력 . 지정값`, 네 설정 | `1e-10` | 통과 |
| 거부, 수렴 실패와 정체 | 지정한 오류 | 통과 |

**등록 미달: Newton 2차 수렴.** 등록 지표 `log r_{k+1} / log r_k >= 1.8`이 판정한 마지막 두 단계에서 1.57,
1.77이 나왔습니다. 판정을 대신하지 않는 사후 진단을 보면 `r_{k+1} / r_k²`가 29.9, 20.8, 12.8입니다. 2차 수렴이
요구하는 대로 이 비는 유계입니다. log 비 지표는 그 상수가 1에 가깝다고 가정하는데, 여기서는 잔차가 `1e-3`–`1e-5`
범위밖에 안 됩니다. 기준은 등록대로 두고 미달로 기록합니다. 실행 전에 등록한 두 번째 시도는 새 사례(`24 × 24`
격자의 Re 100 제조 유동, Stokes 해에서 바로 Newton)에서 `1e-10 < r_k < 1e-2`인 단계의 `K_k = r_{k+1} / r_k²`로
`max K / min K <= 10`과 `K_max <= 10`을 판정했습니다. `K`는 4.5, 24.1, 14.5(잔차 `7.9e-3, 2.8e-4, 1.9e-6, 5.1e-11`)로,
퍼짐 5.33은 충족했지만 `K_max` 24.1이 넘어 이것도 **미충족**입니다. Jacobian을 Picard 행렬로 바꾸면 퍼짐이
`1.3e8`이 되어 지표가 선형 수렴은 잡아냅니다. 두 시도 모두 시험에서 단언하지 않고 측정값을 보고하며, 기준은 완화하지
않습니다.

## 잔차 척도 (2026-12-22)

`solve_navier_stokes`, `solve_navier_stokes_3d`, `solve_transient_navier_stokes`,
`solve_transient_navier_stokes_3d`, `solve_two_phase_flow`의 정규화 잔차는 부분마다 자기 척도로 나눈 뒤 가장 큰
비를 씁니다. 부분은 자유 속도 성분의 운동량, 연속 방정식, 그리고 닫힌 흐름이면 압력 게이지입니다. 한 부분의 척도는
그 부분을 이루는 항의 크기 합 가운데 가장 큰 값입니다. 그래서 멈춤이 단위에 따라 달라지지 않습니다. 이번 변경 전에는
모든 부분에 한도 하나를 썼습니다. 그래서 점성이 영역 크기에 비해 작으면(방 안의 공기처럼 mu / L이 1e-6 이하이면)
연속 방정식의 척도가 운동량 잔차를 가렸습니다. 풀이가 일찍 멈춰, 다른 단위로 쓴 같은 문제와 무차원으로 1e-7에서
6e-6까지 차이 났고, mu / L = 1e-9에서는 1e-5에서 7e-2까지 차이 났습니다.

변경 전에 등록했습니다(`tests/galerkin/test_flow_residual_scales_*.py`). 한계 수치는 시험판 결과를 본 뒤 정했습니다.

부분별 멈춤만으로는 작은 mu / L에서 3D GMRES 경로가 이를 맞추지 못했습니다. GMRES는 운동량 행과 연속 행을 하나의 상대
2-노름으로 줄이는데, 연속 행이 그 노름을 채웠기 때문입니다. 이제 두 3D GMRES 해석기는 연속 행에
`c = max|F_ij| / max|B_ij|`(풀고 있는 행렬의 속도 블록 대 발산 블록)를 곱합니다. 이 값은 운동량 행 대 연속 행의
단위를 가집니다. 선조건기는 가중하지 않은 잔차에 적용하고, forcing 규칙, 반복 상한, 허용 오차는 그대로입니다
([3D 반복 풀이](navier_stokes3d.md#반복-풀이gmres)). "GMRES 행 가중" 줄은 그 변경 전에 등록했습니다.

| 점검 | 결과 |
|---|---|
| S1: 같은 무차원 문제(Re 100)를 단위 축척 다섯 가지(mu / L 1e-9에서 1e6)로 풂. direct는 기준과 같은 반복 수, 1e-12 안; gmres는 자기 기준과 1e-9 안, direct와는 약속 안 | 충족: direct 최대 3.7e-15, 정상 3D gmres 최대 1.9e-10 |
| S1, 과도 3D gmres, 질량 단위를 1e-7배로 한 채널 시작 | 아래 GMRES 행 가중 뒤 충족: 질량 단위 1과 1.3e-12 안, 1e-4배와 같은 GMRES 반복 수. 전에는 부분별 멈춤이 있든 없든 거부: GMRES가 1/k로 커지는 수준에서 정체(k = 1e-7에서 커널에 따라 2.0e-9에서 2.4e-9) |
| S3: 예전 공통 한도로 되돌림 | 다섯 해석기 모두에서 잡힘(21개 실패) |
| S3: 멈춤 판정에서 연속 방정식을 뺌 | **registered, not met**: S1과 S2 시험 가운데 실패하는 것이 없음. 선형 풀이마다 연속 방정식이 반올림 수준으로 남아, 이 경우들에서는 그 부분이 멈춤을 정하지 않음. 그 뒤에 더한 도우미 단위 시험(post hoc, `test_flow_residual_helper.py`)이 이를 잡음 |
| S4: 움직이는 시작값에서 정지한 흐름, Stokes 시작값의 크리핑 유동 | 충족: 속도 0, 거부 없음(이전과 같음) |
| GMRES 행 가중, R1: 닫힌 3D Couette u = (y, 0, 0), rho = 10 mu, mu = 1e-6과 1e-8, 0과 Stokes 시작값, gmres가 direct와 1e-7 안; 정지 상태에서 시작한 과도 판은 1e-8 안 | 충족: 최대 3.1e-9(정상), 3.8e-11(과도). 전에는 거부(Newton 정체, 2.3e-2)되거나, 부분별 멈춤 전에는 direct와 3.0e-5 차이로 받아들여짐; 과도는 거부 |
| GMRES 행 가중, R2: 3D lid 공동, rho = 100 mu, 같은 점성과 시작값, direct와 1e-7 안 | 충족: 최대 4.7e-11. 전에는 0 시작값에서 4.6e-6과 3.1e-6 |
| GMRES 행 가중, R3: S1 다섯 축척의 정상 3D gmres, 선형 풀이마다 GMRES 반복 수가 기준과 1 안 | 충족: 같음 |
| GMRES 행 가중, 자기 정상 해에서 시작한 과도 3D Couette | **registered, not met**: 전후 모두, mu = 1을 포함한 모든 mu에서 거부됨(GMRES가 상대 잔차 0.2에서 1,000회에 닿음, 목표 1e-12). 그 단계의 우변이 반올림 수준이고 forcing 하한 1e-12가 그 우변에 대한 상대값이기 때문 |
| GMRES 행 가중을 뺌(c = 1) | 잡힘: R1과 질량 단위 1e-7배가 실패(6개 실패) |

## 압력 기준 (2026-12-23)

**멈춤 규칙.** 정규화 잔차의 운동량 부분은 기준에서 잰 압력으로 측정합니다. p_ref는 연결된 유체 영역마다 그 압력
절점에서 압력 반복값의 중앙값이고, l' = load - B^T (p_ref 1)은 옮긴 하중입니다. 잔차 자체는 그대로입니다. 동적
척도 S_dyn은 자유 속도 행에서 |A| |u| + |C| |u| (+ 과도 유동이면 c |M| |u| + |history|) + |B^T| |p - p_ref| + |l'|의
최댓값이고, S_abs는 절대 수준에서 잰 같은 척도입니다(마지막 두 항 자리에 |B^T| |p| + |load|). 운동량 부분은
max|r| <= max(1e-10 S_dyn, F)에서 멈춥니다. F = 100 eps S_abs는 행 자체의 반올림입니다(`galerkin._rounding_floor`).
연속 방정식과 게이지는 전과 같습니다. 이번 변경 전에는 척도가 S_abs였습니다. 견인력 -p0 n으로 준 일정한 압력 p0은
잔차에서는 상쇄되지만 척도를 채우므로, 멈춤이 풀리지 않은 속도를 아무 말 없이 받아들였습니다. 4 x 1 m 채널(32 x 8
칸, rho = 1 kg/m^3, mu = 0.01 Pa s, 미끄럼 없는 벽, 입구 견인력 p0 + 0.48 Pa, 출구 p0)에서 속도는 p0 = 1e3과 1e5 Pa에서
1.4e-6, 1e7 Pa에서 1.8e-2, 1e9와 1e11 Pa에서 0.75 차이 났고, 1e9 Pa 이상에서는 Stokes 시작값이 그대로 통과했습니다(Newton
0단계).

**구간.** 받아들인 반복값에서 L = F / (1e-10 S_dyn)은 반올림이 멈춤을 제한하는 배수입니다. 결과의 `rounding_level`이
이 값입니다(무차원, 과도 유동이면 단계 중 최댓값, S_abs = 0이면 0.0).

- L <= 1: 멈춤이 제한되지 않습니다.
- 1 < L <= 100: 결과를 조용히 돌려줍니다. 속도는 동적 항의 약 1e-10 L <= 1e-8까지 풀려 격자 오차보다 작습니다(채널에서
  대략 대기압인 p0 = 1e5 Pa일 때 L = 11).
- 100 < L <= 1e4: 결과를 `FlowRoundingWarning`(`UserWarning`, 풀이마다 한 번)과 함께 돌려줍니다. 경고는 압력 수준,
  S_dyn, 도달한 상대 수준 1e-10 L, 해결책을 알립니다.
- L > 1e4: 같은 문장의 `ValueError`로 풀이를 거부합니다.
- 정지: 구동 max(|l'| + |B^T| |p - p_ref|)가 F 이하이면(모든 견인력이 -p0 n이고 체적력과 움직이는 벽이 없으면) L과 관계없이
  경고 없이 받아들입니다. 이때 속도는 반올림 크기입니다.

상수는 `galerkin._rounding_floor`의 `FLOW_WARN_EXCESS = 100`과 `FLOW_REFUSE_EXCESS = 1e4`입니다. `FlowRoundingWarning`은
한 클래스이며 `galerkin.navier_stokes`, `galerkin.non_newtonian`, `galerkin.navier_stokes3d`,
`galerkin.transient_navier_stokes`, `galerkin.transient_navier_stokes3d`, `galerkin.level_set`이 내보냅니다. 3D direct
선형 풀이도 운동량 행을 같은 한도로 점검합니다(전에는 모든 행에 한도 하나).

**해결책.** 게이지 압력으로 푸십시오. 견인력에서 기준 압력을 빼고(견인력 -p n은 -(p - p_ref) n이 됨) 결과 압력에
p_ref를 더하십시오.

**정수압(한계).** 기준은 일정한 압력을 빼지만, 중력과 균형을 이루는 선형 정수압은 빼지 않습니다. H5(보고, 관문 없음):
1 m 깊이 방향으로 중력을 주고 rho = 1e3 kg/m^3인 채널(mu = 10 Pa s와 480 Pa 압력 차로 Reynolds 수와 속도를 유지), 견인력에
rho g (1 - y)를 넣은 경우 L = 4.4e-4로 보통이고, 중력이 없는 같은 흐름과 속도가 e_u = 4.4e-14까지 같습니다. 더 깊은
기둥이나 더 큰 정수압은 L을 S_abs / S_dyn에 비례해 키웁니다.

**측정(H4, Haswell, 스레드 하나; SkylakeX에서도 L, 단계, 결과가 같고 e_u와 e_p는 같은 크기).** p0은 모든 견인력 태그에 -p0 n으로 더했고, e_u와 e_p는 p0 = 0 해와 비교한 값입니다.

| 해석기 | 사례(시험에서 가장 작은 견인력 사례) | p0 (Pa) | L | 단계 | e_u | e_p | 결과 |
|---|---|---|---|---|---|---|---|
| `navier_stokes` | 위의 채널(등록, 1절) | 0 | 2.2e-4 | 7 | 0 | 0 | 보통 |
| | | 1e3 | 0.11 | 7 | 7.8e-12 | 3.3e-12 | 보통 |
| | | 1e5 | 11 | 7 | 6.1e-10 | 2.7e-10 | 조용함 |
| | | 1e7 | 1.1e3 | 6 | 1.4e-6 | 6.8e-7 | 경고 |
| | | 1e9 | 1.1e5 | - | - | - | 거부 |
| | | 1e11 | 1.1e7 | - | - | - | 거부 |
| `navier_stokes`, 축대칭 | 제조해 A3, rho 1, 8 x 8, z = 1에 견인력 | 0 | 2.3e-4 | 6 | 0 | 0 | 보통 |
| | | 1e3 | 0.047 | 6 | 1.7e-13 | 7.2e-13 | 보통 |
| | | 1e5 | 4.6 | 5 | 2.2e-8 | 3.1e-8 | 조용함 |
| | | 1e7 | 4.6e2 | 5 | 2.1e-8 | 3.3e-8 | 경고 |
| | | 1e9 | 4.6e4 | - | - | - | 거부 |
| | | 1e11 | 4.6e6 | - | - | - | 거부 |
| `non_newtonian` | 결과 표면 시험의 Bingham 채널(가로 8칸, 기어가는 흐름) | 0 | 2.2e-4 | 7 | 0 | 0 | 보통 |
| | | 1e3 | 2.6e-4 | 7 | 3.7e-13 | 4.4e-13 | 보통 |
| | | 1e5 | 7.4e-3 | 7 | 2.1e-11 | 3.2e-11 | 보통 |
| | | 1e7 | 0.73 | 7 | 1.5e-9 | 3.0e-9 | 보통 |
| | | 1e9 | 73 | 6 | 2.3e-7 | 3.3e-7 | 조용함 |
| | | 1e11 | 7.3e3 | 5 | 9.7e-6 | 5.6e-5 | 경고 |
| `navier_stokes3d`, direct | V2의 평면 Poiseuille P, 4 x 2 x 1칸, rho 0 | 0 | 2.5e-4 | 0 | 0 | 0 | 보통 |
| | | 1e3 | 0.051 | 0 | 6.5e-13 | 3.4e-13 | 보통 |
| | | 1e5 | 5.0 | 0 | 5.3e-11 | 4.4e-11 | 조용함 |
| | | 1e7 | 5.0e2 | 0 | 6.6e-9 | 4.7e-9 | 경고 |
| | | 1e9 | 5.0e4 | - | - | - | 거부 |
| | | 1e11 | 5.0e6 | - | - | - | 거부 |
| `navier_stokes3d`, gmres | Krylov 시험의 평면 Poiseuille, 8 x 8 x 8칸, rho 1 | 0 | 2.2e-4 | 1 | 0 | 0 | 보통 |
| | | 1e3 | 6.1e-3 | 5 | 2.0e-8 | 6.5e-9 | 보통; **등록했으나 미충족**: H1은 1e-8을 요구(gmres는 direct 풀이와 1e-7을 약속) |
| | | 1e5에서 1e11 | - | - | - | - | **등록했으나 미충족**: GMRES 선형 풀이가 멈춤(1,000회 반복에서 상대 잔차 0.99에서 9e4), 이번 변경 전후 모두; 결과도 거부도 없음 |
| `transient_navier_stokes3d` | Beltrami TB, n = 2, 4단계, z1에 견인력 | 0 | 2.3e-4 | 3 | 0 | 0 | 보통 |
| | | 1e3 | 1.6e-3 | 3 | 3.0e-14 | 2.1e-14 | 보통 |
| | | 1e5 | 0.15 | 3 | 3.1e-12 | 1.6e-12 | 보통 |
| | | 1e7 | 15 | 2 | 6.8e-9 | 1.0e-8 | 조용함 |
| | | 1e9 | 1.5e3 | 2 | 1.8e-7 | 2.6e-7 | 경고 |
| | | 1e11 | 1.3e5 | - | - | - | 거부 |
| `transient_navier_stokes` (고정 격자와 움직이는 격자) | 없음: 시험에 견인력 사례가 없음 | - | - | - | - | - | - |
| `level_set` (2상) | 없음: `solve_two_phase_flow`는 견인력을 받지 않음 | - | - | - | - | - | - |
| `fsi` (정상과 비정상) | 없음: 연성 해석기는 견인력을 받지 않음 | - | - | - | - | - | - |
| `buoyant_flow` (운동량 부분) | 여기서 바꾸지 않음 | - | - | - | - | - | - |

**관문.** 변경 전에 등록했습니다. 시험은 `tests/galerkin/test_flow_pressure_reference.py`(기본 실행의 채널과 3D direct 사례)와
`test_flow_pressure_reference_table.py`(느린 시험, 나머지 행과 H5)입니다. L <= 1인 행에서는 속도와 p0을 뺀 압력이 p0 = 0
해와 1e-8까지 같고(H1), 1 < L <= 100이면 경고가 없고 `rounding_level`이 해석기 배열로 계산한 L과 같으며
max(1e-8, 1e-8 L)까지 같고(H1'), 100 < L <= 1e4이면 L을 적은 `FlowRoundingWarning`이 한 번 나고 같은 한도 안이며(H2),
1e4를 넘으면 `ValueError`입니다(H3). 정지 상태(H8: 두 견인력이 모두 -p0 n인 채널의 모든 p0, 3D direct 사례의 0, 1e5,
1e11 Pa)에서는 오류도 경고도 없고, 자유 행에서 max|u| <= 10 F / min diag(A)입니다.

| 점검 | 결과 |
|---|---|
| 위 표에서 견인력 사례가 있는 모든 행의 H1, H1', H2, H3 | 충족. 단 gmres의 `navier_stokes3d`는 제외(그 행에 이유) |
| H8, 정지한 채널, p0 0에서 1e11 Pa | 충족: max\|u\|가 1e3 Pa에서 6.7e-12, 1e11 Pa에서 7.1e-4이고, 각각 10 u_F(1.2e-9에서 0.12) 안 |
| H8, 0, 1e5, 1e11 Pa에서 정지한 3D direct 사례 | 충족 |
| H5, 정수압(보고) | L 4.4e-4, 보통, e_u 4.4e-14(위 참조) |
| j1: p_ref = 0(옛 척도) | 잡음: 채널에서 1e3 Pa부터 H1 실패(e_u 1.4e-6; 1e7에서 1.8e-2, 1e9와 1e11에서 0.75), 3D에서 1e11(7.5e-5) |
| j2: 바닥값 제거(F = 0) | 잡음: H3이 거부를 요구하는 곳에서 Newton이 정체(채널 정규화 잔차 1.0e-9, 3D 1.3e-6); H8 실패 |
| j3: 경고를 내지 않음 | 잡음: H2, L = 1.1e3에서 경고 없음 |
| j4: S_dyn에서 \|l'\| 대신 \|load\| | 잡음: 채널에서 1e5 Pa부터 H1 실패(1e7에서 6.1e-3, 1e11에서 0.75), 3D에서 1e11 |
| j5: 정지 규칙 제거 | 잡음: H8, 정지한 채널이 1e3 Pa부터 거부(rounding_level 3e10), 3D 사례는 1e5와 1e11에서 |

**기존 사례(H6).** 이 해석기들의 시험 파일 73개(느린 시험 포함 537개, 풀이 1,236번)의 모든 유동 풀이를 이번 변경 전후로
기록했습니다(Haswell, 스레드 하나). 풀이마다(시간 단계마다) Newton 단계 수, 잔차 계산 수, 속도입니다. 1,227번은 그대로이고,
아래 9번이 바뀌었습니다(허용 오차는 그대로).

| 시험 | 전 | 후 |
|---|---|---|
| `test_fsi_turek_hron_transient.py::test_cfd3_start_regression_values`(과도 유동, 300단계) | 94, 95, 132, 133, 134단계에서 Newton 풀이 1번; 잔차 계산 557번; 항력 365.690697296 N/m | 각각 2번; 562번; 속도가 1.9e-9 움직이고 항력 365.690697294 N/m(시험의 관문, 365.690697296에 대한 상대 1e-6은 지켜짐) |
| `test_non_newtonian_newton.py::test_two_starts_reach_the_same_solution`과 `test_non_newtonian_newtonian_identity.py::test_g1_stokes_bit_for_bit`(법칙 하나, 영역 표) | 기어가는 Newtonian 경로는 잔차를 계산하지 않음 | `rounding_level`을 위해 한 번; 답은 비트까지 같음 |
| `test_flow_residual_scales_transient3d_gmres.py::test_s1_transient3d_gmres_does_not_depend_on_the_mass_unit`(1e-4, 풀이 두 번; 1e-7), `test_transient_navier_stokes3d_gmres.py::test_t1_agreement_with_the_direct_solve`(K), `test_navier_stokes3d_krylov.py::test_k1_gmres_matches_direct` | 같은 단계 수 | 같은 단계 수; 속도가 1.8e-11에서 2.2e-11(과도), 3.9e-12(정상) 움직임: GMRES forcing이 정규화 잔차를 따름 |

시험 하나는 이 기계에서 이번 변경과 무관한 이유로 전후 모두 실패합니다. 단위 점검은 JAX가 필요합니다.

## 축대칭 형식

`coordinate_system="axisymmetric"`은 [`galerkin.stokes`](stokes.md#축대칭-형식)와 같이 적용됩니다. 선회가 없어
원심항이 없으므로 대류항에는 무게 `2 pi r`만 필요합니다. 결과는 `AxisymmetricNavierStokesResult`로, 한 바퀴 전체 값에
`newton_residuals`와 `iteration_count`가 더해집니다. 검증은 Stokes 형식과 함께 적었습니다.

## 한계

- 정상, 층류, 비압축성, 뉴턴 유체, 평면 2D만 다룹니다. 시간 의존, 난류 모델, 축대칭·3D, 자유 표면은 없습니다.
- 안정화(SUPG/PSPG, 역류)가 없습니다. 높은 레이놀즈 수에서는 `initial_velocity`로 이어 풀어야 할 수 있습니다.
  다중해·분기는 추적하지 않습니다.
- 직선 변 삼각형만, NumPy만, 미분 없음.
