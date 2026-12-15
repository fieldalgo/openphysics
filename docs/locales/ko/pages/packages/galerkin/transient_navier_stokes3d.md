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

## 입력

| 인자 | 뜻 |
|---|---|
| `mesh` | `Mesh3D`(P2로 올림) 또는 `QuadraticMesh3D` |
| `mass_density`, `dynamic_viscosity`, `element_order` | [`solve_navier_stokes_3d`](navier_stokes3d.md)와 같음 |
| `time` | s 단위 `(S+1,)` 시각. 엄격히 증가하고 균일 간격(상대 `1e-12`)이며 `S >= 1` |
| `initial_velocity` | P2 절점의 `(N + E, 3)` 배열(결과의 `velocity[0]`과 같은 배치) 또는 거기서 계산하는 콜백 `points (n, 3) -> (n, 3)`. 주어진 그대로 쓰고, 이산 무발산 장으로 투영하지 않습니다. |
| `prescribed_velocity`, `traction`, `body_force_density` | [`solve_stokes_3d`](stokes3d.md)와 같고, 콜백은 `(points, t)`를 받습니다. 상수는 시간에 대해 상수입니다. 지정 성분은 모든 시각에 같아야 하고, 경계 전체에 속도를 지정하면 모든 시각에 알짜 유량이 0이어야 합니다. |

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
- `newton_residuals` `(S,)`: 단계마다의 최종 정규화 잔차.
- `iteration_count`: 모든 단계의 Newton 풀이 수.

배열은 읽기 전용입니다.

## 풀이

- 시간 적분: 첫 단계는 후진 Euler이고, 그 뒤는 BDF2 `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`입니다.
- 단계마다 질량항을 포함한 정확 Jacobian Newton으로 풉니다.
  - 시작값은 외삽 `2 u^n - u^{n-1}`이고, 첫 단계에서는 `u^0`입니다.
  - 단계마다 Newton 풀이를 최소 한 번 합니다. 정규화 잔차 `1e-10`에서 멈추고, 최대 10번 풉니다.
  - 그 안에 수렴하지 않으면 `TransientNavierStokes3DConvergenceError`가 그 단계의 `time_index`와 잔차를 줍니다.
- 선형계는 모두 희소 LU로 풉니다. 미지수 300,000개를 넘으면 거부합니다.

비용(한 스레드): 선형 풀이 한 번에 미지수 2,984개(정육면체 `box_mesh` n = 4)에서 약 0.35 s,
16,908개(n = 8)에서 약 5.4 s 걸립니다. 단계마다 풀이는 1~3번입니다.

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

## 한계

- 균일 시간 간격만 다룹니다. 가변 간격 BDF2와 적응 간격은 없습니다.
- 투영·분할법과 안정화가 없습니다. 각 단계는 완전 결합 Newton 풀이입니다.
- 직접 희소 LU만 씁니다. 한 코어에서 미지수 17,000개에 풀이 한 번이 약 5 s 걸리므로, 고운 메시의 긴 실행은 느립니다.
  미지수 300,000개를 넘으면 거부합니다. 반복 풀이는 아직 제공하지 않습니다.
- 초기 속도를 이산 무발산으로 만들지 않으므로, 첫 단계 압력에 초기층이 생길 수 있습니다.
- 모든 단계를 저장하며, 출력 간격 선택은 없습니다.
