# 3D 정상 Navier–Stokes 유동(Taylor–Hood 사면체)

[English](../../../../../packages/galerkin/navier_stokes3d.md) | **한국어**

`galerkin.navier_stokes3d`는 3D 정상 비압축 Navier–Stokes 유동을 SI 단위로 풉니다. 요소는 Taylor–Hood 사면체이고,
속도는 2차(P2), 압력은 1차(P1)입니다. [`galerkin.stokes3d`](stokes3d.md)에 대류항을 더한 것이며, 풀이 절차는 2D
[`galerkin.navier_stokes`](navier_stokes.md)와 같습니다.

```text
rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_navier_stokes_3d(
    mesh, mass_density=1.0, dynamic_viscosity=1e-2,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (0.02, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.newton_residuals
```

네 꼭짓점이 모두 완전 지정 면 위에 있는 사면체는 [`solve_stokes_3d`](stokes3d.md)와 같이 거부됩니다. 그런 사면체는
먼저 나누어야 합니다. 시험에서는 무게중심 분할을 씁니다.

## 입력

`dynamic_viscosity`, `prescribed_velocity`, `traction`, `body_force_density`, `element_order`는
[`solve_stokes_3d`](stokes3d.md)와 같고, 경계 처리, 거부와 압력 게이지도 같습니다. 전 경계에서 모든 성분을 지정하면
압력은 평균 0으로 맞춥니다. 나머지 입력은 다음과 같습니다.

| 인자 | 뜻 |
|---|---|
| `mass_density` | kg/m³ 단위의 `rho`: `>= 0`인 스칼라 또는 `{영역: rho}`. `0`이면 Stokes 유동입니다. |
| `initial_velocity` | `None`이면 Stokes 해에서 시작합니다. 아니면 `NavierStokes3DResult.velocity`와 같은 꼴의 P2 절점 `(N + E, 3)` 배열입니다. 예를 들어 더 낮은 Reynolds 수의 해를 넘깁니다. 지정 성분의 값은 지정값으로 바뀝니다. |

`traction`은 `sigma n`이며, 대류 형식의 do-nothing 조건입니다. 역류 안정화는 하지 않으므로, 유출 경계로 유입이
생기면 수렴하지 않을 수 있습니다.

## 결과

`NavierStokes3DResult`는 `Stokes3DResult`의 필드(`velocity`, `edges`, `pressure`, `volumetric_flow_rate`,
`wall_shear_stress`, `viscous_dissipation`)에 두 필드를 더합니다.

- `newton_residuals`: 비선형 단계마다의 정규화 잔차입니다. Picard 단계가 먼저, 그다음 Newton 단계입니다.
- `iteration_count`: 그 단계의 수입니다.

## 풀이

대류항은 대류 형식 `c(w; u, v) = int rho (w . grad) u . v`로 둡니다. 접힌 4×4×4 Gauss 규칙은 곧은 사면체에서 이를
정확히 적분합니다(차수 5). 반복은 2D 솔버와 같습니다.

1. Stokes 해 또는 `initial_velocity`에서 시작합니다.
2. 속도 갱신의 상대 크기가 `1e-2` 아래가 될 때까지 Picard(Oseen) 단계 `(A + C(u_k)) u_{k+1} + B^T p = f`를 밟습니다.
   최대 5회입니다.
3. 정확한 Jacobian `A + C(u) + N(u)`로 Newton 단계를 밟습니다. `N(u)`의 성분은 `int rho N_a N_b du_i/dx_j`입니다.
   정규화 잔차가 `1e-10` 이하가 될 때까지, 최대 25회입니다.

선형계는 모두 비대칭이며, 희소 LU(COLAMD)와 반복 개선 2회로 풉니다. 미지수가 300,000을 넘으면 거부합니다. 단계 한도에
닿거나 잔차가 정체하면(Newton 5회 연속으로 감소가 0.9배에 못 미침) `galerkin.navier_stokes.NavierStokesConvergenceError`를
냅니다. 그 `history`에 잔차가 담깁니다.

## 검증

사례, 기준과 측정 정의는 2026-12-15에 코드와 결과보다 먼저 등록했습니다. 시험은 `tests/galerkin/test_navier_stokes3d.py`이고, V1 차수는
`test_navier_stokes3d_orders_manufactured.py`와 `test_navier_stokes3d_orders_beltrami.py`에 있습니다.
오차는 닫힌 꼴에 대한 상대 오차(속도 L2, 속도 H1 반노름, 압력 L2)이며, 접힌 5×5×5 규칙으로 잽니다. 차수는 연속한 비의
밑 2 로그입니다.

| 점검 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| V1 차수, n = 2, 4, 8 | M: 3D Stokes 제조해에 원천항 `rho (u . grad) u`를 더한 것, rho = 1 | 마지막 쌍 `>= 2.8 / 1.8 / 1.8` | 3.01 / 1.94 / 2.90 |
| | M, rho = 20 | 같음 | 3.03 / 1.94 / 2.90 |
| | B: 정상 Beltrami 유동(t = 0의 Ethier–Steinman 장, a = pi/4, d = pi/2, [-1, 1]³, `f = mu d² u`, `p = -rho |u|²/2`), rho = 1 | 같음 | 3.03 / 2.00 / 2.24 |
| | B, rho = 10 (Re ≈ 50) | 같음 | 3.62 / 2.53 / 2.20 |
| V2 Re → 0 | M n = 4, 압출 평면 Poiseuille, 정사각 덕트 n = 4, rho = 0 | 속도와 압력이 `solve_stokes_3d`와 `1e-12` 안 | 같음(0) |
| | M n = 2, rho = 1e-2, 1e-4, 1e-6 | 보고만: `max |u_NS - u_S| / rho` | 셋 모두 7.0906e-4 |
| V3 Jacobian | M n = 2, rho = 20: Stokes 상태와 무작위 상태 둘, 방향 셋 | 중앙 차분과 `J delta`의 차 `1e-10` 이하(잔차가 2차식이라 차분이 정확) | 2.5e-16 |
| V3 2차 수렴 | M n = 4, rho = 20; B n = 4, rho = 10 | `r_k <= 1e-2`, `r_k+1 >= 1e-14`인 쌍마다 `r_k+1 <= 100 r_k²`; Newton 8회 이하 | 비 0.60; 14.6, 16.6 |
| V3 판별력 | M n = 4, rho = 20에서 `N(u)`를 뺀 반복(Oseen 단계) | 쌍 규칙이 깨져야 함 | 비 2.4e3–2.2e8 |
| V4 독립 도구 | scikit-fem 12.0.2 저장값(같은 메시, 체적력·traction 자료 없음): 발달 덕트 유동, Re 50 | 속도와 압력이 저장 필드 최댓값의 `1e-10` 안 | 2.6e-15 / 2.7e-15 |
| | 매끈한 덮개 공동, Re 100, 평균 0 압력 | 같음 | 1.1e-11 / 6.8e-12 |
| V5 정확 유동 | 압출 평면 Poiseuille(상자 2 × 1 × 0.5, 미끄럼 옆벽), rho = 1, 100 | 최대 속도와 압력 강하의 `1e-10` 안 | 2.4e-15 / 5.6e-16 |
| | 정사각 덕트, n = 4, 8, rho = 1, 100 | 보고만: 급수와 3D Stokes 대비 유량 | n = 8: 급수 대비 −3.6e-4; rho = 100에서 Stokes 대비 −3.2e-7 |
| V6 항등식 | M n = 4, rho = 20 | 약발산 `<= 1e-12` | 1.0e-16 |
| | 매끈한 덮개 공동(Re 100) | 경계에서 0인 `v`에 대해 `v^T C(w) v = -1/2 int rho (div w) |v|²`, `1e-12` 안 | 5.6e-18 |

scikit-fem 값(`tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py`)은 이 솔버가 있기 전에 저장했습니다.
scikit-fem 자체 형식으로 독립 조립하고, Picard 뒤 Newton으로 정규화 잔차 약 1e-16까지 푼 값입니다. 작성자가 이 솔버의
작성자와 같으므로, 맹검은 순서로만 지켰고 사람으로는 지키지 못했습니다. 공동의 차이가 반올림 바닥(2.8e-15)보다 큰 것은
이 솔버가 잔차 1.7e-12에서 멈추기 때문입니다. 저장한 풀이보다 Newton 한 단계 앞입니다.

시험은 거부(P1–P1, 음수이거나 문자열인 밀도, 잘못된 `initial_velocity`, 미지수 300,000 초과, 닫힌 경계의 알짜 유량,
잠긴 사면체), 이력을 담은 수렴 오류, 수렴한 속도에서의 재시작, 읽기 전용 결과도 확인합니다.

정사각 덕트는 보고만 합니다. 이산 단면 유동이 정확히 단방향이 아니어서 대류항이 0이 아니기 때문입니다. n = 8, rho = 100에서
유량은 상대 3.2e-7 움직입니다.

## CI가 돌리지 않는 행

아래 행은 `OPENPHYSICS_NS3D_HEAVY=1`일 때만 정의되며, 이 변수를 설정하는 CI 작업은 없습니다. 2026-12-15에 로컬에서 돌렸습니다.
환경은 Linux, Python 3.12, BLAS 1 스레드이고, 행마다 별도 프로세스로 실행했습니다.

| 행 | 문턱 | 측정 |
|---|---|---|
| V1 차수 n = 16까지, M rho = 1 | 마지막 쌍(8 → 16) `>= 2.8 / 1.8 / 1.8` | 3.03 / 1.98 / 2.92 |
| V1 차수 n = 16까지, M rho = 20 | 같음 | 3.03 / 1.98 / 2.93 |
| V1 차수 n = 16까지, B rho = 1 | 같음 | 3.00 / 2.00 / 2.09 |
| V1 차수 n = 16까지, B rho = 10 | 같음 | 3.53 / 2.43 / 2.06 |
| V5 정사각 덕트, n = 8 | 보고만 | 위 표와 같음 |

rho = 20 제조해 사례의 크기와 시간입니다(모두 비선형 4단계).

| n | 미지수 | 시간 | 최대 메모리(RSS) |
|---|---|---|---|
| 4 | 2,984 | 2 s | 0.15 GiB |
| 8 | 16,908 | 33 s | 0.44 GiB |
| 12 | 51,280 | 6.2분 | 2.0 GiB |
| 16 | 115,700 | 49분 | 9.2 GiB |

rho = 10의 Beltrami 속도 차수는 n = 16까지도 공칭 3과 2보다 높습니다. 이 메시들에서는 대류 사례가 아직 점근 영역에 들지
않았다는 뜻이며, 문턱은 그대로 충족합니다.

실용 크기는 직접 인수분해가 정합니다. 미지수 116,000에서 약 10 GiB가 들므로, 300,000 미지수 한도보다 훨씬 앞에서
메모리가 모자랍니다.

## 한계

- 정상 유동만 다룹니다. 난류 모델과 traction 경계의 역류 안정화는 없습니다.
- 곧은 사면체만 다룹니다. 대류 구적은 아핀 요소에서만 정확합니다.
- 희소 LU 직접 풀이뿐이라 메모리가 메시에 따라 빠르게 늘어납니다. 미지수가 300,000을 넘으면 거부합니다.
- Stokes에서 시작한 Newton은 높은 Reynolds 수에서 실패할 수 있습니다. 그때는 `initial_velocity`로 Reynolds 수를
  이어 올립니다.
