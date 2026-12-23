# 2D 과도 Navier–Stokes 유동(Taylor–Hood, BDF2)

[English](../../../../../packages/galerkin/transient_navier_stokes.md) | **한국어**

`galerkin.transient_navier_stokes`는 과도 비압축성 Navier–Stokes 유동을 2D, 깊이 1 m당, SI 단위로 풉니다. 공간
이산은 [`galerkin.navier_stokes`](navier_stokes.md)와 같습니다. Taylor–Hood P2 속도와 P1 압력, 대류 형식, Stokes의
경계 조건과 압력 게이지를 씁니다.

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
```

`mesh_displacement`를 주면 격자가 시간에 따라 움직입니다. [움직이는 격자 위의 유동](ale_navier_stokes.md)을 보십시오.

문서로는 [과도 유동 문서(`flow.transient_navier_stokes2d`)](../simcase/transient_flow.md)에서 풉니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `mass_density`, `dynamic_viscosity`, `element_order` | [`solve_navier_stokes`](navier_stokes.md)와 같음 |
| `time` | s 단위 `(S+1,)` 시각. 엄격 증가, 균일 간격([반올림까지](transient_eddy_current.md#시간-격자)), `S >= 1` |
| `initial_velocity` | P2 자유도 위치의 `(N + E, 2)` 배열(결과의 `velocity[0]`과 같은 형태), 또는 그 위치에서 보간하는 콜백 `(x, y) -> (..., 2)`. 주어진 그대로 쓰며, 이산 무발산장으로 투영하지 않습니다. |
| `prescribed_velocity`, `traction`, `body_force_density` | [`solve_stokes`](stokes.md)와 같되 모든 콜백이 `(x, y, t)`를 받습니다. 상수는 시간에 대해 일정합니다. |

## 결과

`TransientNavierStokesResult`의 필드는 다음과 같습니다.

- `time` `(S+1,)`.
- `velocity` `(S+1, N+E, 2)`. `velocity[0]`은 실제로 쓴 초기 속도입니다.
- `edges`.
- `pressure` `(S, N)`. **`pressure[k]`는 `time[k+1]`의 압력**입니다. `time[0]`에는 속도만 주어지므로 압력을 정의하지
  않습니다.
- `wall_force_per_depth`: `prescribed_velocity` 태그마다 `(S, 2)`, 단위 N/m.
  - `time[k+1]`에서 유체가 그 경계 부분에 주는 깊이 1 m당 힘입니다.
  - 태그 변의 속도 자유도(절점과 변 중점)에서 일관 반력 `M du/dt + A u + C(u) u + B^T p - f`를 더한 값에 부호를
    바꾼 것으로, 3D `wall_force`와 같습니다.
  - 두 태그가 공유하는 자유도(모서리 절점)는 둘 다에 들어갑니다. 그래서 모서리에서 만나는 태그들의 합은 합집합의
    힘과 다릅니다. 합집합의 힘이 필요하면 그 합집합을 한 태그로 지정하십시오.
  - `mesh_displacement`가 있으면 같은 합을 단계의 이동한 형상에서, 대류 속도 `u − w`로 단계 자체의 계에서 구합니다.
- `volumetric_flow_rate_per_depth`: 메시의 경계 변 태그마다 `(S+1,)`, 단위 m²/s. `time[0]`을 포함한 모든 시각의
  바깥 방향 유량 `∫ u · n ds`이며, P2 속도에 대해 정확히 적분합니다. `mesh_displacement`가 있으면 그 시각의 메시에서
  구합니다.
- `newton_residuals` `(S,)`: 단계마다의 최종 정규화 잔차.
- `iteration_count`: 모든 단계의 Newton 풀이 수.
- `rounding_level`: 받아들인 반복값에서 절대 압력 수준의 반올림이 멈춤을 제한한 배수(무차원, [압력 기준](navier_stokes.md#압력-기준-2026-12-23)). 단계 중 최댓값.

## 풀이

시간은 후진 Euler 시작 단계 한 번 뒤 BDF2 `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`로 적분합니다. 시작 단계의
국소 오차가 `O(dt²)`이므로 전역 차수는 2를 유지합니다.

단계마다 질량항을 포함한 정확 Jacobian으로 Newton을 풉니다. 시작값은 외삽 `2 u^n - u^{n-1}`이고, 첫 단계는
`u^0`입니다. 외삽하는 것은 속도뿐이고, 압력은 Newton 풀이마다 새로 풉니다. 단계마다 Newton을 최소 1회 하며, 정규화
잔차가 `1e-10`이 되면 멈춥니다(최대 10회). 수렴하지 않으면 `TransientNavierStokesConvergenceError`가 그 단계의
`time_index`와 잔차를 알려 줍니다.

초기 속도를 투영하지 않으므로 첫 단계들의 압력에 초기층이 생길 수 있습니다.

정규화 잔차는 운동량, 연속 방정식, 압력 게이지를 각각 자기 척도로 나누므로 멈춤이 단위에 따라 달라지지 않습니다
([잔차 척도](navier_stokes.md#잔차-척도-2026-12-22)).

## 검증

사례, 기준, 위험은 2026-12-07 결과 전에 등록했습니다. 시험은 `tests/galerkin/test_transient_navier_stokes_solver.py`에
있습니다. 주 사례는 `[0, pi]²` 위 Taylor–Green 와류(`rho = 1`, `nu = 0.1`, `T = 1`)이고, 경계 전체에 시간 의존 정확
속도를 줍니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| 공간 차수: `n = 8 ... 64`, `dt = T / round(8 (n/8)^(3/2))`(8, 23, 64, 181 단계). `dt²` 시간 오차가 `h³`로 줄도록 맞춤 | `T`에서 마지막 차수 속도 L2 `>= 2.8`, H1 `>= 1.8`, 압력 L2 `>= 1.8` | 2.99 / 2.00 / 2.01(`n = 64` 오차 `6.59e-6`, `7.27e-4`, `1.80e-4`) |
| 시간 차수: `n = 32`, `dt = T/8 ... T/128`, `T`에서 연속 반감 해의 차이(공간 오차 상쇄) | 마지막 차수 `>= 1.8`, 속도·압력 | 2.05(속도), 2.00(압력). 정확해 대비 오차는 공간 오차(속도 L2 `5.24e-5`, 압력 L2 `7.26e-4`)에서 멈춤(보고) |
| 정상 공동 해(Re 100)를 초기 속도로 두고 10단계 | `1e-9` 안에 유지 | 통과 |
| Jacobian 대 중앙차분; 단계마다의 잔차 | `1e-10` | 통과 |
| 충격 출발 뚜껑 구동 공동, Re 100, `16 × 16`, `0.05` 간격 20단계, 같은 메시에서 독립 scikit-fem 풀이의 저장값과 비교(맹검 계산, 양쪽 Newton `1e-12`; `tests/galerkin/test_crosscheck_skfem_transient_navier_stokes.py`) | `t = 1`의 속도와 꼭짓점 압력이 `max(1e-10, 10 ×` 두 반올림 바닥`)` = `1e-10` 안 | 속도 `5.22e-14`, 압력 `9.11e-15` |
| 거부, Newton 실패 | 지정한 오류 | 통과 |

두 경계 필드는 2026-12-22 코드보다 먼저 등록했습니다(`tests/galerkin/test_transient_navier_stokes_boundary_fields.py`).

| 사례 | 기준 | 측정 |
|---|---|---|
| `wall_force_per_depth` 대 Taylor–Green 와류의 변별 정확값 `-∮ σ n ds`(`T`), `n = 16 → 32`(`dt`는 공간 차수와 같음) | 차수 `>= 1.8` | 3.01(오차 `1.58e-4` → `1.96e-5`) |
| `volumetric_flow_rate_per_depth` 대 변별 정확 유량, Taylor–Green, `n = 16 → 32` | 차수 `>= 2.8` | 4.00(오차 `5.17e-7` → `3.23e-8`) |
| `x`에 선형인 정상 속도 `u = (a + b x, -b y)`를 모든 변에 지정(P2 공간 안) | 변마다 유량이 정확 유량과 최대값의 `1e-12` 안에서 일치 | 통과 |
| 태그별 힘 대 지정 자유도 전체의 반력(태그가 공유하는 모서리 절점은 한 번만) | 반력 크기 합의 `1e-12`(전체 값 자체는 대칭으로 약 `1e-15`) | 통과 |
| 사후(2026-12-22, 이동 메시가 엔진에 들어온 뒤): `wall_force_per_depth` 대 같은 태그의 `galerkin.fsi.fluid_boundary_force_history`, 체적력 없는 뚜껑 구동 상자, 고정 메시와 이동 메시 | 가장 큰 힘의 `1e-10` | `1.2e-15`(고정), `1.1e-15`(이동), 힘 `0.44` N/m 대비 |

공간 차수 시험은 한 코어에서 약 한 시간 걸리고, 거의 전부가 181단계인 `n = 64`입니다.
`OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1`일 때만 정의되며, main 전용 job `galerkin-order-gates`가 main push마다와
수동 dispatch에서 필수 검사 `tests` 안에서 실행합니다([개발 안내](../../development.md)).
pull request CI는 이 시험을 돌리지 않고, 파일의 다른 시험을 돌립니다.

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

관문, 주입 시험, 기존 사례 비교는 [전체 절](navier_stokes.md#압력-기준-2026-12-23)에 있습니다.

## 한계

- 균일 시간 간격만 다룹니다. 가변 간격 BDF2와 적응 간격은 없습니다.
- 투영·분할법과 안정화가 없습니다. 각 단계는 완전 결합 Newton 풀이입니다.
- 초기 속도를 이산 무발산으로 만들지 않습니다.
- 모든 단계를 저장하며, 출력 간격 선택은 없습니다.
- 직선 변 삼각형만, NumPy만, 미분 없음.
