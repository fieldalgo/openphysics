# 주어진 3D 장 속 입자 추적

[English](../../../../../packages/galerkin/particle_tracing.md) | **한국어**

`galerkin.particle_tracing`은 정전기·정자기·유동 풀이 등으로 이미 아는 장 속에서 사면체 메시를 지나는 입자를 따라갑니다.

- `trace_charged_particles_3d`: 진공의 전기장·자기장 속 전하
- `trace_drag_particles_3d`: 유동 속 작은 구. 항력, 중력, 부력과 선택으로 전기력을 받습니다.

결합은 한 방향입니다. 입자는 장을 바꾸지 않고 서로 만나지 않습니다.

```python
import numpy as np
from galerkin.electrostatics3d import solve_electrostatics_3d
from galerkin.mesh3d import box_mesh
from galerkin.particle_tracing import trace_charged_particles_3d

mesh = box_mesh(0.01, 0.01, 0.01, 4, 3, 3)                       # metres
plates = solve_electrostatics_3d(mesh, relative_permittivity=1.0, ground=mesh.boundary["x0"],
                                 conductors={"anode": (mesh.boundary["x1"], 100.0)})
paths = trace_charged_particles_3d(
    mesh, position=[[1e-5, 0.004, 0.006]], initial_velocity=(0.0, 0.0, 0.0),
    particle_charge=-1.602e-19, particle_mass=9.109e-31, time=np.linspace(0.0, 5e-9, 6),
    steps_per_interval=200, electric_field=plates.electric_field, wall_actions={"x1": "stop"})
paths.status, paths.wall_tag, paths.end_time                     # stopped at x1 after about 3.4 ns
```

## 장

`electric_field`, `magnetic_flux_density`, `advection_velocity`(유체의 속도)는 각각 다음을 받습니다.

| 형식 | 뜻 |
|---|---|
| 숫자 셋 | 균일한 장 |
| 함수 `f(points, time)` | 점 (P, 3) m와 시각 (P,) s를 받아 값 (P, 3)을 돌려줌 |
| 배열 (T, 3) | 사면체마다 상수. `solve_electrostatics_3d`의 `electric_field`, `solve_magnetostatics_3d`의 `magnetic_flux_density` 형식 |
| 배열 (N, 3) | 꼭짓점 값. 사면체 안에서 선형 |
| 배열 (N + E, 3) | P2 절점 값. `solve_navier_stokes_3d`의 `velocity` 형식 |
| `ParticleField(values, location, time=None)` | 위치(`"element"`, `"vertex"`, `"p2_node"`)를 직접 밝힘. 위 길이 둘이 같을 때 필요하고, 시간 표본도 담을 수 있음 |

시간 표본은 `time` (S,)과 (S, M, 3) 값이며 사이를 선형으로 잇습니다. 그래서 `solve_transient_navier_stokes_3d`의
이력을 쓸 수 있습니다. 표본은 추적 구간을 모두 덮어야 합니다. 외삽하지 않습니다.

## 방법

- **입자 찾기.** 출발 사면체는 [`galerkin.coupling.transfer3d`](coupling.md)의 격자 검색으로 찾습니다. 그다음은 경로의
  직선 조각을 요소 면에서 면으로 걸어가므로 처음 닿는 벽을 정확히 찾습니다.
- **전하.** `m dv/dt = q (E + v x B)`. 한 단계는 반 이동, 중간 위치의 장을 쓰는 Boris 속도 갱신, 반 이동입니다. 2차 정확도이고,
  E가 없으면 어떤 B에서도 속력을 반올림 오차 안에서 지킵니다.
- **항력.** `dv/dt = k (u - v) + (1 - rho_f/rho_p) g + q E/m`, `k = 18 mu f/(rho_p d²)`. `f`는 `drag_law="stokes"`에서 1,
  기본값 `"schiller_naumann"`에서 `1 + 0.15 Re^0.687`이고 `Re = rho_f |u - v| d/mu`입니다. 2단 지수 적분이 k를 고정하고 유동과
  힘을 선형으로 보므로, 단계가 이완 시간 1/k보다 훨씬 길어도 됩니다.

`time`은 출력 시각이고 구간마다 `steps_per_interval`개의 같은 단계로 나눕니다. 결과의 `step_resolution`으로 단계가 충분히
고운지 봅니다. 전하는 한 단계의 최대 회전각 |q| B dt/m(1보다 훨씬 작아야 함), 항력은 이완 시간당 최소 단계 수입니다.
`step_velocity_change`는 한 단계의 최대 |q| E dt/m(m/s, 항력은 0)이며, 공간에서 변하는 장에서는 속력보다 훨씬 작게
하십시오. 풀이는 둘 다 검사하지 않습니다. 요소마다 준 장은 단계 가운데에서 한 번만 읽으므로, 얇은 층을
건너뛴 단계는 두 값에 드러나지 않습니다. 한 단계(속력 곱하기 dt)를 가장 얇은 층보다 짧게 하거나, `m v²/2 + q phi`가 경로를
따라 일정한지 보십시오. 균일한 B에서 끝점은 한 바퀴에 회전 반지름의 0.5 %(0.1 rad), 12 %(0.5 rad)만큼
어긋나고, 오차는 단계의 제곱으로 줄어듭니다.

## 벽과 끝 상태

벽은 바깥 면입니다. `wall_actions`는 면 태그를 `"escape"`, `"stop"`, `"reflect"`로 잇고, 나머지는 `default_wall_action`(`"escape"`)을
따릅니다. 영역 사이의 면은 그대로 지나갑니다. 반사는 법선 속도를 뒤집습니다. 그 뒤 전하는 남은 반 이동을 마저 가고, 항력 입자는
남은 시간을 벽에서 새 단계로 다시 풉니다.

입자마다 `status` 하나로 끝납니다.

| `status` | 뜻 |
|---|---|
| `completed` | 마지막 시각까지 따라감 |
| `stopped`, `escaped` | `end_time`에 `wall_tag` 벽에서 끝남 |
| `reflection_limit` | 한 단계에 벽을 100번 넘게 만남. `RuntimeWarning`으로 알림 |
| `speed_limit` | 전하가 광속의 10분의 1을 넘으려 함. 그 단계 직전의 상태를 남기고 `RuntimeWarning`으로 알림. 다른 입자는 계속함 |
| `lost` | 메시 안 걷기가 실패함. `RuntimeWarning`으로 알림 |

`end_time` 뒤의 `position`과 `velocity`는 마지막 값을 유지합니다.

## 한계

- **모델에 없는 것:** 공간 전하, 충돌, 입자 접촉, 난류 분산, 상대론, 항력과 자기력의 동시 적용(거부). 3D만 지원합니다.
- **가벼운 입자.** 부가 질량, 이력력(Basset), 유체 가속도의 힘, 양력, 브라운 운동이 없습니다. 기포처럼 유체보다 가벼운 입자는
  거부합니다. 밀도가 유체의 10배보다 작으면 빠진 부가 질량의 크기를 경고로 알립니다. 정상 침강 속도에는 영향이 없습니다.
- **항력 법칙**은 Schiller–Naumann이 Re = 1000, Stokes가 0.1(이때 3% 작음)까지 유효합니다. 넘으면 같은 식을 쓰면서 경고합니다.
  입자별 최댓값은 `maximum_reynolds_number`에 있습니다.
- **속력.** 광속의 10분의 1을 넘는 속력으로 출발하는 전하는 거부합니다. 도중에 가속되어 넘는 전하는 `speed_limit`으로 끝납니다.
- **뻣뻣한 Schiller–Naumann 항력.** 단계가 이완 시간보다 훨씬 길고 입자가 미끄러지며 출발하면, 풀리지 않은 출발 구간 때문에
  1차 정확도가 됩니다.
- **장 속의 반사.** 전하의 반사는 반 이동의 일정한 속도를 쓰므로 반사 뒤의 경로는 1차 정확도입니다.
- **거울 벽 위에 가라앉는 입자.** 항력이 있으면 반사 벽에 눌린 입자는 점점 잦게 튀다가 `reflection_limit`으로 끝납니다. 입자가 멎어야
  하는 곳에는 `"stop"`을 쓰십시오.
- **단계가 너무 길면 말없이 틀린 경로가 나옵니다.** `check_steps=True`를 주면 모든 단계를 반으로 줄여 한 번 더 추적하고(비용은 모두
  세 배), 그 차이를 `half_step_change`로 줍니다. 경로가 자기 크기의 2 %보다 많이
  움직이거나 2 %보다 이르거나 늦게 끝나면 경고합니다. 크기는 출발점에서 가장 멀리 간 거리와, 처음 속도로 곧게 날아간 길에서 가장 멀리 벗어난 거리
  가운데 작은 쪽입니다. 간 거리의 백만분의 1보다 작은 차이는 보지 않습니다. 무작위 문제 120개(가둠 전기장, 회전,
  흔들리는 유동, 도는 유동, 굴절률이 변하는 봉, 짧은 렌즈 장을 지나는 빔)에서 5 % 넘게 틀린 78개 중 1개(진폭의 5.1 % 어긋난 봉 속 광선)를
  놓쳤고, 1 % 안에서 맞은 25개에는 경고하지 않았습니다. 두 실행이 모두 건너뛰는 얇은 층은 보지 못합니다.
- **기체 속의 작은 입자.** 항력은 연속체의 것이며 미끄럼 보정(커닝엄)이 없습니다. 상온 공기에서 5 µm 구는 약 3 %, 1 µm는 15 %, 0.5 µm는
  25 %, 0.1 µm는 66 % 느리게 가라앉습니다. 평균 자유 행로를 입력받지 않으므로 경고하지 않습니다.
- **사면체마다 상수인 장**에서는 정확도가 메시로 제한됩니다. 굽은 벽은 평면 삼각형입니다.

## 검증

기준은 코드를 쓰기 전에 정했고 모두 충족했습니다.

| 확인 | 기준 | 측정 |
|---|---|---|
| 규칙·불규칙 메시를 지나는 선분 112,000개(꼭짓점·모서리·면을 겨눈 것 포함) | 잃은 것 없음, 끝점의 무게중심 좌표 ≥ −1e-12, 출구가 닫힌 꼴과 1e-12 이내¹ | 0개, −2.0e-15, 6.0e-15 |
| 장 평가: P1은 선형 장, P2는 2차 장, P1은 `interpolate_points`와도 비교 | 1e-12 | 1e-15 |
| 사이클로트론 1,000바퀴, 바퀴당 20단계 | 반지름·에너지 1e-11, 단계당 `2 atan(ω dt/2)` 위상 1e-10, 차수 ≥ 1.9 | 6.5e-14·1.2e-13, 1.1e-12, 2.00 |
| E × B 표류 | 1e-12 | 4.4e-15 |
| Penning 트랩, 닫힌 꼴 | 차수 ≥ 1.9, 끝의 에너지 오차가 처음의 1.1배 이하 | 1.99, 1.00 |
| 기울기가 있는 자기장, SciPy DOP853과 비교 | 차수 ≥ 1.9, 속력 1e-11 | 2.00, 2.3e-15 |
| 균일 유동의 Stokes 항력, 단계당 이완 시간 0.05~40배 | 1e-11 | 1.7e-15 |
| Schiller–Naumann 침강 속도를 힘의 평형과 비교, dt ≤ τ/4에서 차수 | 1e-10, ≥ 1.8 | 3.3e-16, 1.95 |
| Poiseuille 유동 속 침강, τ/dt = 10과 1e-3 | 차수 ≥ 1.8 | 2.00, 2.00 |
| `solve_electrostatics_3d` 평행판 사이의 비행 시간과 충돌 속력 | 1e-6 | 3.1e-8, 3.1e-8 |
| `solve_navier_stokes_3d` 유동 속 침강을 정확한 P2 장과 비교 | 1e-8 | 2.2e-16 |
| 조화 전위, 사면체마다 상수인 E, 메시 네 단계 | h에 대한 차수 ≥ 0.9 | 1.57 이상 |
| 거울 반사 165회를 펼친 직선과 비교 | 위치 1e-10, 속력 1e-12 | 3.2e-13, 8.9e-16 |
| VTK 9.7.3 `vtkLagrangianParticleTracker`, 같은 메시와 항력 법칙, 양쪽 모두 시간 수렴 | 경로 길이의 1e-4 | 2.2e-5 |
| PlasmaPy 2026.2.0 `BorisIntegrator`, 같은 단계 | 1e-10 | 7.4e-15 |
| 입자의 경로가 함께 추적한 다른 입자와 무관함(배열 장) | 비트 단위 | 같음 |

¹ 선분의 약 2%는 벽을 따라 미끄러지거나 벽에서 1e-9 안에서 끝납니다. 출구가 하나로 정해지지 않아 나머지 두 기준만 확인합니다.

기준 없이 보고하는 값:

- **장 속 반사 뒤의 차수**(입자 40개, 각각 한두 번 반사): 전하 0.75~1.16, 항력 1.95~2.02.
- **비용:** 입자 10,000개, 1,000단계, 사면체 105,456개, Linux 1스레드에서 전하 14 s, 항력 20 s, 최대 메모리 0.35 GB.

PlasmaPy도 Boris 단계를 쓰므로 구현을 확인하고, 방법은 닫힌 꼴과 DOP853이 확인합니다. VTK는 요소 찾기, 보간, 시간 적분이 모두
독립입니다. 둘 다 저장값이며(`tests/galerkin/reference_values/vtk/particle_drag.json`,
`tests/galerkin/reference_values/plasmapy/particle_boris.json`), 옆에 있는 생성기로 Linux에서 만들었습니다.
