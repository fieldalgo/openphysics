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
| `solver` | `"direct"`(기본): 희소 LU, 미지수 300,000까지. `"gmres"`: 블록 전처리 GMRES, 미지수 1,000,000까지. 선택 PyAMG extra(`pip install "galerkin[amg]"`)가 필요하며, 없으면 `AMGUnavailableError`를 냅니다. |
| `schur_complement` | `"gmres"`에서만 씁니다. `"lsc"`(`None`일 때 기본) 또는 `"pressure_mass"`입니다. `"direct"`에 주면 거부합니다. |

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

### 반복 풀이(GMRES)

`solver="gmres"`이면 비선형 반복과 그 정지 규칙은 그대로이고, 선형계 `K = [[F, B^T], [B, 0]]`만 오른쪽 전처리 GMRES로
풉니다. 재시작은 50이고 GMRES 잔차가 곧 참 잔차이며, 선형계마다 최대 1,000회입니다. 전처리는 블록 상삼각
`P = [[F^, B^T], [0, -S^]]`입니다.

- `F^-1`: 속도 블록 전체(대류와 Newton 부분 포함)에 PyAMG 평활 집계 V-cycle을 1회 적용합니다. 3 × 3 절점 블록과 세 평행
  이동을 근사 영공간으로 씁니다. 모든 옵션을 고정하고 난수를 쓰지 않으므로 결과가 비트 단위로 재현됩니다.
- `S^-1`: 두 가지 중 하나입니다.
  - `"lsc"`: scaled least-squares commutator `(B D^-1 B^T)^-1 (B D^-1 F D^-1 B^T) (B D^-1 B^T)^-1`입니다.
    `D`는 속도 질량의 대각이고, 압력 라플라스 `B D^-1 B^T`는 꼭짓점 크기라 희소 LU로 풉니다.
  - `"pressure_mass"`: 집중 압력 질량을 점성으로 나눈 것입니다.

각 선형계는 상대 잔차 `max(1e-12, min(1e-4, 1e-2 r))`까지 풉니다. `r`은 그 단계 직전의 비선형 잔차입니다(부정확
Newton; Stokes 시작 풀이는 `1e-8`). 1,000회 안에 닿지 못하면 `NavierStokesConvergenceError`를 냅니다. 반복 풀이는
Re = 100까지 검증했습니다.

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
| G1 반복 풀이 정확도 | `solver="gmres"` 대 `"direct"`: M n = 4, B n = 4, 발달 덕트, 덮개 공동, 평면 Poiseuille, 덕트 n = 4 | 최종 잔차 `<= 1e-10`; 속도와 압력이 `1e-7` 안 | 충족: 최대 1.7e-10 |
| G1 차수 | `"gmres"`로 M rho = 20, B rho = 10, n = 2, 4, 8 | V1 문턱; direct 차수와 0.01 안 | 충족: 6e-9 안 |
| G2 메시 독립성 | 선형 풀이당 평균 GMRES 반복(Stokes 시작 제외), M rho = 20과 B rho = 10, n = 4, 8 | `it(8)/it(4) <= 1.5` | **등록했으나 미달**: 84.8/46.0 = 1.84(M), 67.0/40.3 = 1.66(B) |
| G3 Reynolds 수 | 덮개 공동 n = 8, Re = 1, 10, 50, 100(이어 풀기), `"lsc"` | `it(100)/it(1) <= 3.0` | 충족: 69.8/84.7 = 0.82 |
| G4 판별력 | 같은 사다리를 `"pressure_mass"`로 | Re 100에서 `it_lsc <= 0.5 it_pressure_mass` | **등록했으나 미달**: 69.8 대 65.3 |
| | M n = 8에서 `S^-1`을 단위로 바꿈 | 1,000회 상한에 닿아야 함 | 충족: 1,000회에서 오류 |
| G6 범위 밖 | 반복 상한을 10으로 낮춤; 미지수 상한 | 이력을 담은 수렴 오류; 거부 | 충족 |
| G7 구조 | 거부, 두 번 실행, PyAMG 없음 | 거부; 비트 동일; `AMGUnavailableError` | 충족 |
| V6 항등식 | M n = 4, rho = 20 | 약발산 `<= 1e-12` | 1.0e-16 |
| | 매끈한 덮개 공동(Re 100) | 경계에서 0인 `v`에 대해 `v^T C(w) v = -1/2 int rho (div w) |v|²`, `1e-12` 안 | 5.6e-18 |

scikit-fem 값(`tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py`)은 이 솔버가 있기 전에 저장했습니다.
scikit-fem 자체 형식으로 독립 조립하고, Picard 뒤 Newton으로 정규화 잔차 약 1e-16까지 푼 값입니다. 작성자가 이 솔버의
작성자와 같으므로, 맹검은 순서로만 지켰고 사람으로는 지키지 못했습니다. 공동의 차이가 반올림 바닥(2.8e-15)보다 큰 것은
이 솔버가 잔차 1.7e-12에서 멈추기 때문입니다. 저장한 풀이보다 Newton 한 단계 앞입니다.

GMRES 행은 `test_navier_stokes3d_krylov.py`, `_krylov_mesh.py`, `_krylov_reynolds.py`, `_krylov_pressure_mass.py`, `_krylov_orders.py`,
`_krylov_orders_beltrami.py`에 있습니다. 미달한 두 문턱은 그곳에서 단언하지 않고 보고만 합니다.

다음은 등록된 점검이 아닌 사후 진단입니다.
- 속도 블록을 정확히 풀면 제조해의 반복 수는 n = 4에서 18.8, n = 8에서 24.8(1.32배)입니다. 따라서 증가의 대부분은 P2 속도
  블록에 건 평활 집계 V-cycle 1회에서 옵니다.
- 이 Reynolds 범위에서는 압력 질량 근사가 나빠지지 않았습니다(Re 1에서 69회, Re 100에서 65회). 그래서 LSC는 이점을
  보이지 않았습니다.

`solver` 인자는 direct 풀이의 결과를 바꾸지 않습니다(사례 6개에서 바이트 동일).

시험은 거부(P1–P1, 음수이거나 문자열인 밀도, 잘못된 `initial_velocity`, 미지수 300,000 초과, 닫힌 경계의 알짜 유량,
잠긴 사면체), 이력을 담은 수렴 오류, 수렴한 속도에서의 재시작, 읽기 전용 결과도 확인합니다.

정사각 덕트는 보고만 합니다. 이산 단면 유동이 정확히 단방향이 아니어서 대류항이 0이 아니기 때문입니다. n = 8, rho = 100에서
유량은 상대 3.2e-7 움직입니다.

## 단일 V-cycle 다음에 시도한 속도 블록

P2 속도 블록에 평활 집계 V-cycle을 1회 거는 방식에서는 GMRES 반복 수가 메시에 따라 늘었습니다(위 G2). 그래서 더 강한
속도 블록 두 가지를 등록하고 시도했습니다. 바깥은 둘 다 flexible GMRES입니다. 둘 다 등록한 메시 독립성 문턱을 넘지 못했으므로
내부 시험 훅(`galerkin._navier_stokes3d_krylov.INJECT["method"]`)으로만 남깁니다. `solver="gmres"`는 단일 V-cycle을 비트
단위로 그대로 씁니다.

- **내부 GMRES**(`"inner"`): `F^-1`을 `F`에 대한 오른쪽 전처리 GMRES(같은 V-cycle을 전처리로 씀)로 풀며, 상대 잔차
  `1e-2` 또는 30회에서 멈춥니다.
  - 첫 등록은 이 내부 풀이를 SciPy `gmres`로 적었습니다. 그런데 SciPy의 허용치는 적어 둔 상대 잔차가 아니라 왼쪽
    전처리 잔차에 걸립니다.
  - 이것은 판정 전에, 공개한 디버그 실행을 본 뒤 고쳤습니다. SciPy 형태는 보고 행으로 남겼습니다.
- **P2 → P1 두 수준**(`"p_multigrid"`): 블록 Gauss-Seidel 2회, P1 꼭짓점 속도의 거친 보정(P2 보간 `P`, `P^T F P`에
  V-cycle 1회), 다시 2회입니다. 내부 GMRES가 문턱에 못 미친 뒤 같은 기준으로 시도했습니다.

측정량은 첫 Newton 계(direct Stokes 해에서)를 `1e-6`까지 풀 때의 바깥 반복 수입니다.

| 점검 | 문턱 | 내부 GMRES | P2 → P1 두 수준 |
|---|---|---|---|
| K2' it(8)/it(4) | `<= 1.3`, 제조해와 Beltrami | **미달**: 84/29 = 2.90, 55/29 = 1.90 | **미달**: 30/23 = 1.304, 35/32 = 1.09 |
| K2' it(16)/it(8)(스위치 행) | `<= 1.2` | 돌리지 않음 | **미달**: 49/30 = 1.63, 65/35 = 1.86 |
| K2' 판별력 | 더 약한 속도 블록이면 n = 4 → 8 문턱이 깨져야 함 | 내부 1회: 79/37 = 2.14(제조해); Beltrami는 1,000회 상한에서 끝남(1.78e-6 > 1e-6) | 평활만: 1.74, 1.83: 충족 |
| K1' direct 대비(사례 6개) | `<= 1e-7`; 차수는 0.01 안 | 충족: 3.6e-9; 1.4e-8 | 충족: 1.1e-9; 9e-9 |
| K4' 덮개 공동 Re 400, LSC 대 압력 질량 | `it_lsc <= 0.5 it_pm` | n = 8: **미달**, 48 대 77(0.62) | n = 8: 충족, 46 대 146(0.32); n = 16: **미달**, 76 대 144(0.528) |
| K5' 크기, 제조해 rho = 20 | n = 16 `<= 3 GiB, 20분`; n = 24 `<= 8 GiB, 120분` | 돌리지 않음 | 충족: 2.2 GiB, 2.7분; 7.2 GiB, 12.6분 |

공동 사다리는 모든 실행에서 Re 400까지 갔습니다. Re 200과 300에서 두 수준 방식의 반복 수는 다음과 같습니다.
- n = 8: 36 대 71, 41 대 95.
- n = 16: 63 대 79, 69 대 107.

K2' n = 4, 8 밖의 행은 `OPENPHYSICS_NS3D_HEAVY=1`일 때만 정의됩니다(`tests/galerkin/test_navier_stokes3d_fgmres.py`,
`test_navier_stokes3d_pmg.py`). n = 24 메모리는 다시 단독으로 쟀습니다. 첫 연속 실행에서는 앞 행의 최대 메모리에 가려졌기
때문입니다.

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
| G2 n = 16까지, `"gmres"` | `it(16)/it(8) <= 1.3` | **등록했으나 미달**: 124.8/84.8 = 1.47(M), 124.3/67.0 = 1.86(B) |
| G5 크기, `"gmres"`, n = 16 | 최대 메모리 `<= 3.0 GiB`, 시간 `<= 20분` | 충족: 2.2 GiB, 3.6분 |
| G5 크기, `"gmres"`, n = 24 | `<= 8 GiB`, `<= 120분` | 충족: 7.2 GiB, 16.4분. 16 → 24 차수(보고만): 3.02 / 1.99 / 2.90 |
| G6 덮개 공동 Re 200, `"gmres"` | 보고만(검증 범위 밖) | 수렴; 선형 풀이당 GMRES 63.6회 |

rho = 20 제조해 사례의 크기와 시간입니다(모두 비선형 4단계).

| n | 미지수 | direct 시간 | direct 최대 메모리 | GMRES(`"lsc"`) 시간 | GMRES 최대 메모리 | GMRES 평균 반복 |
|---|---|---|---|---|---|---|
| 4 | 2,984 | 2 s | 0.15 GiB | 3 s | 0.16 GiB | 46 |
| 8 | 16,908 | 33 s | 0.44 GiB | 25 s | 0.44 GiB | 85 |
| 12 | 51,280 | 6.2분 | 2.0 GiB | — | — | — |
| 16 | 115,700 | 49분 | 9.2 GiB | 3.6분 | 2.2 GiB | 125 |
| 24 | 373,084 | —(한도 초과) | — | 16.4분 | 7.2 GiB | 198 |

rho = 10의 Beltrami 속도 차수는 n = 16까지도 공칭 3과 2보다 높습니다. 이 메시들에서는 대류 사례가 아직 점근 영역에 들지
않았다는 뜻이며, 문턱은 그대로 충족합니다.

`"direct"`의 실용 크기는 직접 인수분해가 정합니다. 미지수 116,000에서 약 10 GiB가 들므로, 300,000 미지수 한도보다
훨씬 앞에서 메모리가 모자랍니다. `"gmres"`는 n = 24(미지수 373,084)를 7.2 GiB로 풉니다. 다만 반복 수가 메시에 따라 늘어
(위 표) 시간은 미지수보다 빠르게 늘어납니다.

## 한계

- 정상 유동만 다룹니다. 난류 모델과 traction 경계의 역류 안정화는 없습니다.
- 곧은 사면체만 다룹니다. 대류 구적은 아핀 요소에서만 정확합니다.
- `"direct"`: 메모리가 메시에 따라 빠르게 늘어나며, 미지수가 300,000을 넘으면 거부합니다.
- `"gmres"`: 반복 수가 메시에 따라 늘어납니다(등록한 메시 독립성 문턱은 미달). Re = 100까지 검증했고, 미지수가
  1,000,000을 넘으면 거부합니다.
- Stokes에서 시작한 Newton은 높은 Reynolds 수에서 실패할 수 있습니다. 그때는 `initial_velocity`로 Reynolds 수를
  이어 올립니다.
