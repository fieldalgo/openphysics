# 3D 과도 Navier–Stokes 유동(Taylor–Hood 사면체, BDF2)

[English](../../../../../packages/galerkin/transient_navier_stokes3d.md) | **한국어**

`galerkin.transient_navier_stokes3d`는 3D 과도 비압축성 Navier–Stokes 유동을 SI 단위로 풉니다.
공간 이산은 [`galerkin.navier_stokes3d`](navier_stokes3d.md)와 같습니다.
- Taylor–Hood 사면체(P2 속도, P1 압력)를 씁니다.
- 대류 형식을 정확히 적분합니다.
- 경계 조건, 압력 게이지, 거부 규칙은 [`galerkin.stokes3d`](stokes3d.md)와 같습니다.

시간 이산은 2D [`galerkin.transient_navier_stokes`](transient_navier_stokes.md)와 같습니다.

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 8, 4, 2)
result = solve_transient_navier_stokes_3d(
    mesh, mass_density=1.0, dynamic_viscosity=1e-2, time=np.linspace(0.0, 2.0, 21),
    initial_velocity=lambda x: np.zeros((len(x), 3)),                    # start from rest
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": lambda x, t: np.tile([0.02*min(t, 1.0), 0.0, 0.0], (len(x), 1)),   # ramped pressure drop
              "x1": (0.0, 0.0, 0.0)})
result.velocity[-1], result.pressure[-1], result.wall_force["y0"][-1]
```

네 꼭짓점이 모두 완전 지정 면에 있는 사면체는 [`solve_stokes_3d`](stokes3d.md)처럼 거부합니다.
먼저 그런 사면체를 나누십시오. 시험은 중심 분할을 씁니다.

문서로는 [과도 유동 문서(`flow.transient_navier_stokes3d`)](../simcase/transient_flow.md)에서 풉니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `mesh` | `Mesh3D`(P2로 올림) 또는 `QuadraticMesh3D` |
| `mass_density`, `dynamic_viscosity`, `element_order` | [`solve_navier_stokes_3d`](navier_stokes3d.md)와 같음 |
| `time` | s 단위 `(S+1,)` 시각. 엄격히 증가하고 균일 간격([반올림까지](transient_eddy_current.md#시간-격자))이며 `S >= 1` |
| `initial_velocity` | P2 절점의 `(N + E, 3)` 배열(결과의 `velocity[0]`과 같은 배치) 또는 거기서 계산하는 콜백 `points (n, 3) -> (n, 3)`. 주어진 그대로 쓰고, 이산 무발산 장으로 투영하지 않습니다. |
| `prescribed_velocity`, `traction`, `body_force_density` | [`solve_stokes_3d`](stokes3d.md)와 같고, 콜백은 `(points, t)`를 받습니다. 상수는 시간에 대해 상수입니다. 지정 성분은 모든 시각에 같아야 하고, 경계 전체에 속도를 지정하면 모든 시각에 알짜 유량이 0이어야 합니다([무엇을 0으로 보는가](stokes.md#입력)). |
| `solver` | `"direct"`(기본값): 희소 LU, 미지수 300,000개까지. `"gmres"`: 블록 전처리 GMRES, 미지수 470,799개까지. 선택 의존성 PyAMG(`pip install "galerkin[amg]"`)가 필요하고, 없으면 `AMGUnavailableError`입니다. |
| `schur_complement` | `"gmres"`에서만: `"lsc"`(`None`일 때 기본값) 또는 `"pressure_mass"`. `"direct"`와 함께 주면 거부합니다. |

## 결과

`TransientNavierStokes3DResult`의 필드:

- `time` `(S+1,)`.
- `velocity` `(S+1, N+E, 3)`. `velocity[0]`은 쓴 그대로의 초기 속도입니다.
- `edges`.
- `pressure` `(S, N)`. **`pressure[k]`는 `time[k+1]`의 압력**입니다. `time[0]`에는 속도만 주어지므로
  압력을 정의하지 않습니다.
- `wall_force`: `prescribed_velocity` 태그마다 `(S, 3)`, 단위 N.
  - `time[k+1]`에서 유체가 그 경계 부분에 주는 힘입니다.
  - 태그의 지정 성분에서 일관 반력 `M du/dt + A u + C(u) u + B^T p - f`를 더한 값에 부호를 바꾼 것입니다.
  - 두 태그가 공유하는 절점은 둘 다에 들어갑니다. 그래서 모서리를 공유하는 태그들의 합은 합집합의 힘과 다릅니다.
    합집합의 힘이 필요하면 그 합집합을 한 태그로 지정하십시오.
- `volumetric_flow_rate`: 메시의 면 태그마다 `(S+1,)`, 단위 m³/s. `time[0]`을 포함한 모든 시각의 바깥 방향 유량
  `∫ u · n dA`입니다. 측정(2026-12-22 등록, `tests/galerkin/test_transient_navier_stokes_boundary_fields.py`): 면별
  Beltrami 정확 유량 대비 `4 → 8`에서 차수 4.01(오차 `3.10e-4` → `1.92e-5`, 기준 `>= 2.8`), `x`에 선형인 속도
  `u = (a + b x, -b y/2, -b z/2)`에서 `1e-12` 안에서 정확.
- `newton_residuals` `(S,)`: 단계마다의 최종 정규화 잔차.
- `iteration_count`: 모든 단계의 Newton 풀이 수.
- `rounding_level`: 받아들인 반복값에서 절대 압력 수준의 반올림이 멈춤을 제한한 배수(무차원, [압력 기준](navier_stokes.md#압력-기준-2026-12-23)). 단계 중 최댓값.

배열은 읽기 전용입니다.

## 풀이

- 시간 적분: 첫 단계는 후진 Euler이고, 그 뒤는 BDF2 `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`입니다.
- 단계마다 질량항을 포함한 정확 Jacobian Newton으로 풉니다.
  - 시작값은 외삽 `2 u^n - u^{n-1}`이고, 첫 단계에서는 `u^0`입니다.
  - 단계마다 Newton 풀이를 최소 한 번 합니다. 정규화 잔차 `1e-10`에서 멈추고, 최대 10번 풉니다.
  - 그 안에 수렴하지 않으면 `TransientNavierStokes3DConvergenceError`가 그 단계의 `time_index`와 잔차를 줍니다.
- 선형계는 모두 희소 LU로 풉니다. 미지수 300,000개를 넘으면 거부합니다.
- `solver="gmres"`에서도 시간·Newton 방식과 멈춤 규칙은 같습니다. 질량항을 포함한
  `F = c rho M + A + C(u) + N(u)`의 Newton 계 `[[F, B^T], [B, 0]]`을
  [`solve_navier_stokes_3d(solver="gmres")`](navier_stokes3d.md#반복-풀이gmres)의 우전처리 GMRES로 풉니다(속도 블록 전체에
  smoothed aggregation V-cycle 한 번, `"lsc"` 또는 `"pressure_mass"` Schur 보수의 블록 상삼각 전처리).
  - 풀이마다 현재 반복값(속도와 압력; 단계 첫 풀이는 시작 속도와 앞 단계 압력, 첫 단계 전에는 0)에서의 Newton 보정을 풀고,
    그 보정 계의 상대 잔차 `max(1e-12, min(1e-4, 1e-2 r))`에서 멈춥니다. `r`은 반복값의 정규화 잔차입니다(비정밀 Newton).
  - 1,000회 안에 닿지 못하면 그 단계의 `TransientNavierStokes3DConvergenceError`를 냅니다. 안내는 `solver="direct"`를
    권합니다. 어떤 사면체의 가장 긴 모서리가 가장 짧은 모서리의 4배를 넘으면, 더 작은 시간 간격 대신 셀이 늘어났다는
    사실을 알립니다.
  - 결과는 직접 풀이와 압력 규모의 약 `1e-9` 이내로 일치합니다(검증 참고).
  - 13 GiB·1시간 안에서 잰 가장 큰 크기인 미지수 470,799개를 넘으면 거부합니다.

비용(한 스레드): 선형 풀이 한 번에 미지수 2,984개(정육면체 `box_mesh` n = 4)에서 약 0.35 s,
16,908개(n = 8)에서 약 5.4 s 걸립니다. 단계마다 풀이는 1~3번입니다.

정규화 잔차는 운동량, 연속 방정식, 압력 게이지를 각각 자기 척도로 나누므로 멈춤이 단위에 따라 달라지지 않습니다
([잔차 척도](navier_stokes.md#잔차-척도-2026-12-22)).

## 검증

사례, 기준, 위험은 2026-12-15 결과 전에 등록했습니다. 시험은 다음 세 파일에 있습니다.
- `tests/galerkin/test_transient_navier_stokes3d.py`
- `test_transient_navier_stokes3d_time.py`
- `test_crosscheck_skfem_transient_navier_stokes3d.py`

주 사례는 Ethier–Steinman(1994)의 시간 의존 Beltrami 유동입니다.
- 영역은 `[-1, 1]³`이고 `a = pi/4`, `d = pi/2`, `rho = 10`, `mu = 1`, `T = 1`이며 체적력은 없습니다.
- 정확해는 `u = U(x) exp(-nu d² t)`, `p = -rho |U|²/2 exp(-2 nu d² t)`입니다.
- 다섯 면에는 정확 속도를, `z = 1`에는 정확 traction을 줍니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| 공간 차수, `n = 2, 4, 8`, `dt = T / round(4 (n/2)^(3/2))`(4, 11, 32 단계) | 쌍 `4 → 8`: 속도 L2 `>= 2.8`, H1 `>= 1.8`, 압력 L2 `>= 1.8` | `4 → 8`: 3.72 / 2.49 / 2.20(`2 → 4` 보고: 2.54 / 1.80 / 1.85; `n = 8` 오차 `1.5e-3`, `2.1e-2`, `1.4e-2`) |
| 시간 차수: `n = 4`, `dt = T/4 ... T/64`, `T`에서 연속 반감 해의 차이 | 마지막 차수 `>= 1.8`, 속도·압력 | 2.10(속도), 1.96(압력) |
| 3D 정상 Navier–Stokes 해를 초기 속도로 두고 10단계 | `1e-9` 안에 유지 | 속도 `1.6e-10`, 압력 `1.9e-10` |
| `rho = 0`: 모든 시각을 [`solve_stokes_3d`](stokes3d.md)와 비교 | `1e-12` | 0 |
| 한 단계 Jacobian 대 중앙 차분; 단계마다 잔차 | `1e-10` | `3.4e-16`; 통과 |
| 단계마다 약발산 | `1e-12` | `1.2e-16` |
| 지정 다섯 면의 벽 힘 대 정확 `-∫ σ n` | 쌍 `4 → 8` 차수 `>= 1.8` | `4 → 8`: 3.49(`2 → 4` 보고: 2.15; `n = 8` 오차 `9.8e-4`) |
| 충격 출발 매끈한 덮개 공동, Re 100, 단위 정육면체 `n = 4`, `0.05` 간격 20단계, 독립 scikit-fem 풀이와 비교 | `t = 1`의 속도·꼭짓점 압력이 `1e-10` 안 | 등록 미충족: 대류항을 덜 적분한 첫 독립 실행과 `4.3e-4` / `1.0e-3`. 사후: 같은 도구를 정확한 규칙으로 다시 돌린 값과 `4.0e-14` / `3.8e-14` |
| 거부, Newton 실패 | 지정한 오류 | 통과 |

쌍 `4 → 8`의 공간 차수와 벽 힘 차수는 한 코어에서 264초 걸렸습니다(2026-12-15).
`OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES=1`일 때만 정의되며, pull request CI는 돌리지 않고 main 전용 job
`galerkin-order-gates`([개발 안내](../../development.md))가 돌립니다.

보고만 하기로 등록한 두 항목은 아직 재지 않았습니다.
- Beltrami 사례의 운동 에너지 감쇠를 정확값 `exp(-2 nu d² t)`와 비교하는 것.
- `n = 2, 4, 8`에서 단계당 시간과 최대 메모리 크기 표. 풀이 절에는 풀이 한 번의 시간만 있습니다.

등록한 3D Taylor–Green 감쇠 검사는 해당 없음입니다. 3D Taylor–Green 와류는 Navier–Stokes 방정식의 정확해가 아니기 때문입니다.
대신 위의 시간 의존 Beltrami 유동이 3D 정확해의 감쇠를 검사합니다.

### 반복 풀이(GMRES)

`solver="gmres"`는 코드보다 먼저 등록했습니다(T1–T5). vCPU 4개·15 GiB Linux 컨테이너, BLAS 1스레드, 측정마다 새
프로세스입니다. 등록 전 탐침은 방법을 고르는 데만 썼습니다. 사례: 위의 Beltrami 유동 TB와 채널 시동 K(2 × 1 × 0.5,
y 점착, z 미끄럼, rho = 1, mu = 0.1, 정지 상태에서 G = 1 평면 Poiseuille 견인, 간격 0.05).

| 검사 | 기준 | 첫 형태(2026-12-19) | 보정 형태(2026-12-20) |
|---|---|---|---|
| T1 직접 풀이 대비: TB n = 4(T/8 8단계), TB n = 8(T/16 4단계), K n = 4(6단계) | 모든 단계 `<= 1e-10`; 모든 시각의 속도·압력·벽 힘 최대 차이가 규모의 `1e-8` 이하 | 속도 `<= 1.1e-9`, 벽 힘 `<= 1.8e-9`; 압력 K `5.6e-10`, TB에서 **등록, 미충족**: `1.2e-8`(n = 4), `1.7e-8`(n = 8) | 잔차 `<= 5.2e-11`; 속도 `<= 7.7e-10`; 벽 힘 `<= 8.3e-10`; 압력 `1.0e-11`(TB n = 4), `1.1e-9`(TB n = 8), `7.3e-12`(K): **충족** |
| T2 시간 차수, TB n = 4, `dt = T/4 ... T/64` | 마지막 차수 `>= 1.8`; 직접 풀이와 0.01 안 | 2.10 / 1.96, `3.5e-5` 안 | 2.10 / 1.96, `1.1e-4` 안: 충족 |
| T3a 반복 증가, `dt = T/(2n)`, 첫 3단계, 풀이당 평균 GMRES 반복 | `it(16)/it(8) <= 1.5` | 29.2 / 34.6 / 42.8: 1.24 | 26.4 / 31.7 / 43.5: 1.37, 충족 |
| T3b `dt ∝ h²`(T/32, T/128, T/512), 3단계 | `it(16)/it(8) <= 1.3` | 21.6 / 24.9 / 24.4: 0.98 | 20.0 / 23.5 / 20.8: 0.88, 충족 |
| T4 크기: K n = 26, 미지수 470,799개, 3단계 | 최대 `<= 13 GiB`, 벽시계 `<= 3,600 s`, 모든 단계 수렴 | 2,116 s, 9.28 GiB, Newton 10번: 충족 | 1,331 s, 9.29 GiB, Newton 7번, 풀이당 평균 GMRES 반복 110: 충족 |
| T5 항등 Schur 보수, TB n = 8, T/16 2단계 | LSC 반복의 `>= 3`배 | LSC 평균 3배 상한에서 정체 | 기본 상한 1,000에서 정체(LSC 풀이당 32): 충족 |
| GMRES 경로의 Newton 풀이 수, T1 사례 | 직접 풀이 수 + 단계당 1 이하 | 25 대 18(TB n = 4) | 18 / 8 / 14, 직접과 같음: 충족 |

- **첫 형태가 T1을 놓친 이유와 고침(2026-12-20, 변경 전에 등록).** Newton 계를 새 반복값 전체로 0에서 풀었고 허용치는 우변 전체
  기준이었습니다. 수렴 근처에서 허용된 선형 오차가 Newton 보정보다 훨씬 컸고, 가장 덜 정해지는(압력) 방향에 남았습니다. 직접
  경로도 정확하지는 않지만(마지막 잔차 약 `7e-12`), `1e-13`까지 수렴시킨 직접 풀이 대비 `3.6e-11`(TB n = 4), `4.2e-10`(n = 8)
  차이라 `1e-8` 기준은 타당합니다. 보정을 풀면 허용치가 현재 잔차 기준이 되어, 그 기준 해 대비 GMRES 경로 차이는 `3.9e-11`,
  `1.4e-9`입니다. 등록한 효과 기준은 이전보다 100배 이상 작아질 것을 요구했는데, n = 4는 322배, **n = 8은 12배(등록, 미충족)**
  이고, 두 경우 모두 등록한 직접 경로 자체 차이의 10배 안입니다. 시험은 이제 등록한 `1e-8`을 단언합니다.
- 시험은 `tests/galerkin/test_transient_navier_stokes3d_gmres.py`와 `test_transient_navier_stokes3d_gmres_n8.py`(T1, T5, Schur 옵션, 거부)에 있고, T2–T4는 연구 실행입니다.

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
| `transient_navier_stokes3d` | Beltrami TB, n = 2, 4단계, z1에 견인력 | 0 | 2.3e-4 | 3 | 0 | 0 | 보통 |
| | | 1e3 | 1.6e-3 | 3 | 3.0e-14 | 2.1e-14 | 보통 |
| | | 1e5 | 0.15 | 3 | 3.1e-12 | 1.6e-12 | 보통 |
| | | 1e7 | 15 | 2 | 6.8e-9 | 1.0e-8 | 조용함 |
| | | 1e9 | 1.5e3 | 2 | 1.8e-7 | 2.6e-7 | 경고 |
| | | 1e11 | 1.3e5 | - | - | - | 거부 |

관문, 주입 시험, 기존 사례 비교는 [전체 절](navier_stokes.md#압력-기준-2026-12-23)에 있습니다.

## 한계

- 균일 시간 간격만 다룹니다. 가변 간격 BDF2와 적응 간격은 없습니다.
- 투영·분할법과 안정화가 없습니다. 각 단계는 완전 결합 Newton 풀이입니다.
- 직접 희소 LU는 한 코어에서 미지수 17,000개에 풀이 한 번이 약 5 s 걸리므로, 고운 메시의 긴 실행은 느립니다.
  미지수 300,000개를 넘으면 거부합니다. `solver="gmres"`는 470,799개까지 풉니다. 메모리가 거의 선형으로 늘어
  (115,700개에 2.3 GiB, 470,799개에 9.3 GiB) 미지수 약 100만 개면 약 20 GiB가 필요하며, 시도하지 않았습니다.
- 초기 속도를 이산 무발산으로 만들지 않으므로, 첫 단계 압력에 초기층이 생길 수 있습니다.
- 모든 단계를 저장하며, 출력 간격 선택은 없습니다.
