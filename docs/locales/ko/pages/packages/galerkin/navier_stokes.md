# 2D 정상 Navier–Stokes 유동(Taylor–Hood)

[English](../../../../../packages/galerkin/navier_stokes.md) | **한국어**

처음이라면 따라 하기 예제부터 보세요: [첫 냉각 해석: 공기 채널 속의 칩](conjugate_heat_tutorial.md).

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
`wall_shear_stress`, `viscous_dissipation_per_depth`, 여기서는 비선형 식에 대한 `pressure_error_estimate`: [압력의 오차](stokes.md#압력의-오차))에 두 필드를 더 갖습니다.

- `newton_residuals`: 비선형 단계마다의 정규화 잔차. Picard 단계가 먼저, 그다음 Newton.
- `iteration_count`: 그 단계 수.

## 풀이

대류항은 대류 형식 `c(w; u, v) = int rho (w . grad) u . v`이고, 6×6 곱 규칙이 정확히 적분합니다. 반복은 세
단계로 진행합니다.

1. Stokes 해 또는 `initial_velocity`에서 시작합니다.
2. Picard(Oseen) 단계 `(A + C(u_k)) u_{k+1} + B^T p = f`를 상대 속도 갱신이 `1e-2` 미만이 될 때까지, 최대
   5회 합니다.
3. 정확한 Jacobian `A + C(u) + N(u)`로 Newton 단계를 정규화 잔차가 `1e-10` 이하이고
   [속도도 수렴](#속도의-수렴)할 때까지, 최대 25회 합니다. `N(u)`의 원소는 `int rho N_i N_j du_c/dx_d`입니다.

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

## 속도의 수렴

잔차만으로는 너무 일찍 멈출 수 있습니다. 길고 얇은 채널로 유체를 밀어내면 압력 항이 다른 항보다 훨씬 커서, 대류를 빼고 푼
Stokes 속도도 `1e-10`을 만족했습니다. 2026-12-23 전에는 평범한 레이놀즈 수에서 가장 큰 속력의 `9e-4`까지 틀린 답을 아무 말
없이 돌려주었습니다.

그래서 잔차를 만족한 상태에 속도도 묻습니다. 그 상태가 식에 남긴 잔차를 마지막 선형 풀이의 분해로 되풀면 속도의 오차가
추정됩니다. 이것이 가장 큰 속력의 `1e-8`을 넘으면 Newton 단계를 더 밟습니다. 더 밟아도 추정이 절반으로 줄지 않으면 계의 반올림
수준에 닿은 것입니다. 그때는 [Stokes 유동](stokes.md#단위와-얇은-영역)처럼 `1e-4`까지 받아들이고, 넘으면 거부합니다. 2D, 축대칭, 3D 직접,
비뉴턴 정상 풀이가 이렇게 합니다. 3D 반복 풀이(`solver="gmres"`)는 분해가 없어 잔차만으로 멈추며, 난류, 과도, 2상 유동도 그렇습니다.

| 검사(2026-12-23, 재기 전에 등록) | 기준 | 측정 |
|---|---|---|
| 먼저 찾은 셋과 고정한 무작위 60개: 길이 1–100, 높이 `1e-3`–`1e-1`인 채널이 붙은 덩어리, Re 0.1–32, 밀어내거나 덮개로 끔. 3D 셋, Carreau 유체 셋 | Newton을 여덟 단계 더 푼 속도와 `1e-7`, 또는 반올림 수준의 열 배 이내 | 69개 모두, 최대 `9e-9`: 충족. 전에는 2D 63개 가운데 13개가 벗어났고 최대 `9e-4` |
| 같은 사례 | 거부 0, 더 밟는 단계 3 이하 | 거부 0, 최대 2: 충족 |
| 오차가 `1e-11`을 넘는 곳에서 추정/오차 | 0.05–20 | 충족 |
| 이 규칙을 끔 | 먼저 찾은 셋 가운데 적어도 둘이 실패 | 셋 모두: 충족 |
| 2의 거듭제곱만큼 다른 단위 | 단계 수와 비트가 같음 | 충족 |

## 축대칭 형식

`coordinate_system="axisymmetric"`은 [`galerkin.stokes`](stokes.md#축대칭-형식)와 같이 적용됩니다. 선회가 없어
원심항이 없으므로 대류항에는 무게 `2 pi r`만 필요합니다. 결과는 `AxisymmetricNavierStokesResult`로, 한 바퀴 전체 값에
`newton_residuals`와 `iteration_count`가 더해집니다. 검증은 Stokes 형식과 함께 적었습니다.

## 한계

- 정상, 층류, 비압축성, 뉴턴 유체, 평면 2D만 다룹니다. 시간 의존, 난류 모델, 축대칭·3D, 자유 표면은 없습니다.
- 안정화(SUPG/PSPG, 역류)가 없습니다. 높은 레이놀즈 수에서는 `initial_velocity`로 이어 풀어야 할 수 있습니다.
  다중해·분기는 추적하지 않습니다.
- 직선 변 삼각형만, NumPy만, 미분 없음.
