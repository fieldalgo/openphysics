# 형상 미분: 설계 변수로 메시 움직이기

[English original](../../../../../packages/galerkin/shape_derivative.md)

[galerkin 개요](overview.md) · [JAX·PyTorch로 미분하기](differentiation.md)

`galerkin.shape`는 층 두께나 구멍 반지름처럼 메시를 움직이는 설계 변수에 대한 미분을 줍니다. 정상 열
(`galerkin.thermal.solve_steady_heat`, Cartesian 2026-11-09, 축대칭 2026-11-21), 정상 전기 전도(`galerkin.electric.solve_steady_electric`, 2026-11-10),
선형 탄성(`galerkin.elasticity.solve_elasticity`, 2026-11-10), 열탄성(`galerkin.thermoelasticity.solve_thermoelasticity`와
`galerkin.thermal_mechanical.solve_steady_thermoelasticity`, 2026-11-10), 과도 열(`galerkin.transient_heat.solve_transient_heat`, Cartesian
2026-11-10, 축대칭 2026-11-21), 도파관 모드(`galerkin.kernels.solve_modes`, 2026-11-11; modal PML과 함께 2026-11-21)를 다룹니다. 다른 솔버는 같은 틀로 뒤에 잇습니다. 3D에서는 정상 열(`galerkin.thermal3d.solve_steady_heat_3d`, 2026-11-21)을 다룹니다.

## 무엇을 미분하나

설계 변수 t가 모든 노드를 움직입니다: **X(t) = X₀ + t·W**.
- **W**는 (N, 2) 모양(`Mesh3D`에서는 (N, 3))의 고정된 NumPy 메시 속도 `MeshMotion.design_velocity`입니다(`t`처럼 키워드 전용). t 한 단위당 노드가 메시 길이 단위로 움직이는 양입니다.
- **t**만 live 값입니다(JAX·PyTorch 스칼라). 그 수치는 풀이가 이루어지는 스텝이며, 보통 0(주어진 메시)입니다.
- 연결·태그·영역은 고정입니다.

미분은 그 움직이는 메시 위 이산 해의 정확한 미분입니다. 노드를 ±h·W만큼 옮겨 다시 풀면 유한차분 절단 오차 안에서 같은
값이 나옵니다.

풀이는 옮겨진 메시에서 일반 솔버로 한 번 돌기 때문에, 모든 입력 검사·잔차 허용치·열수지가 그대로 적용됩니다. 그다음
live 풀이 한 번이 미분을 붙입니다: T = T₀ + A(t)⁻¹ (b(t) − A(t) T₀)이며, 아래 오프셋에 대한 증분으로 계산합니다. A(t)와 b(t)는 X₀ + t·W로 live 라이브러리에서 조립하며
(P1 강성, 영역 열원, 움직이는 변의 flux·Robin 항), T는 반올림 안에서 T₀와 같습니다. `temperature`·`heat_flux`·
`generated_heat_rate_per_depth`·`reaction_heat_rate_per_depth`·`residual_heat_rate_per_depth`가 미분을 나릅니다.
솔버처럼 온도를 각 성분의 오프셋(첫 Dirichlet 값, 없으면 h > 0인 첫 convection 변의 ambient)에 대한 값으로 다루므로, 큰 공통
온도가 반력·convection·유속과 그 미분에 섞이지 않습니다(S9).

```python
import jax
import jax.numpy as jnp
import numpy as np
from galerkin import annulus_mesh
from galerkin.shape import MeshMotion, admissible_interval, extend_velocity
from galerkin.thermal import solve_steady_heat

jax.config.update("jax_enable_x64", True)
mesh = annulus_mesh(0.01, 0.02, 10, 64)                    # 뜨거운 관 벽. 설계 변수가 바깥 반지름을 옮긴다
k, hot, outer = 15.0, mesh.boundary["inner"], mesh.boundary["outer"]
dirichlet = {**{int(n): 400.0 for n in hot}, **{int(n): 300.0 for n in outer}}
on_curve = np.zeros(mesh.num_nodes, dtype=bool)
on_curve[hot] = on_curve[outer] = True
boundary_velocity = np.zeros((mesh.num_nodes, 2))
boundary_velocity[outer] = mesh.nodes[outer] / 0.02        # t가 1 늘 때 바깥으로 1 m
W = extend_velocity(mesh, boundary_velocity, on_curve)   # (N, 2)
lo, hi = admissible_interval(mesh, design_velocity=W)                    # lo < t < hi에서 뒤집히는 요소 없음


def heat_in(t):
    r = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=dirichlet,
                          motion=MeshMotion(design_velocity=W, t=t))
    return jnp.sum(r.reaction_heat_rate_per_depth[hot])


dQ = jax.grad(heat_in)(jnp.asarray(0.0))
```

PyTorch는 `torch.tensor(0.0, dtype=torch.float64, requires_grad=True)`를 넘기고 `.backward()`를 부릅니다.

## 정상 전기 전도

`solve_steady_electric(mesh, ..., motion=MeshMotion(design_velocity=W, t=t))`도 같은 방식입니다.
- 옮겨진 메시에서 일반 풀이가 돌고, 잔차·전류 수지·전력 수지 검사를 그대로 거칩니다.
- live 풀이 한 번이 X₀ + t·W로 시스템을 다시 조립합니다: 영역 전도도를 쓴 P1 강성, 움직이는 변의 전류밀도
  (열과 같이 내향 값을 motion 적용 전에 한 번 부호 반전한 값).
- 모든 필드가 d/dt를 나릅니다: `electric_potential`·`electric_field`·`current_density`·`electrical_conductivity`·
  `joule_power_density`·`generated_heat_rate_per_depth`·`joule_power_per_depth`·`reaction_current_per_depth`·
  `outward_prescribed_current_per_depth`·`residual_current_per_depth`·`inward_electric_power_per_depth`.
  `result.mesh`는 옮겨진 메시의 NumPy 스냅샷이라, 그 좌표에는 미분이 없습니다.
- 지정 전압과 `reference_electric_potential` 게이지(전류 자료만 있는 성분)를 모두 받습니다. 게이지 성분에서는 이동이 알짜
  주입 전류를 0으로 유지해야 합니다(예: 전류가 흐르는 변의 길이를 유지). 그렇지 않으면 t 근처에 해가 없으므로 거부합니다.
- 전류 밀도는 `callback(position, outward_normal)`이어도 됩니다(2026-11-22). 일반 4점 Gauss 변 규칙의 live 점과 법선으로 한 번
  더 부르므로, 받은 JAX·PyTorch 점으로 계산해야 합니다. 지정 전압이 없는 성분(게이지 성분)의 콜백 전류는 이름을 밝혀
  거부합니다. 위의 검사가 상수 전류 밀도만 다루기 때문입니다. `tests/galerkin/test_shape_derivative_electric_callbacks.py`에
  EE1–EE7이 있습니다. 모든 필드가 이동 메시 일반 풀이와 1e-12 이내, 전력 미분이 Richardson 차분과 1e-8 이내(기울어지는 변의
  법선 의존 전류도), JAX와 PyTorch가 1e-12 이내, 자라는 변의 전류 J0·y가 닫힌 식 반력 −J0·H²/2와 그 미분에 1e-10 이내로 맞습니다.
- 솔버처럼 전압을 각 성분의 오프셋에 대한 값으로 다루므로, 큰 공통 전압이 전력이나 그 미분에 섞이지 않습니다.
- 이산 전력 항등식(Joule 전력 = 공급 전력)이 미분에서도 성립합니다(검증 E5).

## 선형 탄성

`solve_elasticity(mesh, ..., motion=MeshMotion(design_velocity=W, t=t))`는 plane stress·plane strain, 스칼라 또는 영역별 영률·푸아송비,
일정 체적력, 경계 태그의 일정 traction(변과 함께 움직임), 처방 변위 `{(node, component): value}`를 받습니다. 변위·변형률·
응력과 깊이당 부하·반력·잔차가 d/dt를 나릅니다.
- Dirichlet 값은 노드에 붙어 노드와 함께 움직입니다.
- 큰 강체 변위 오프셋(탄성 변형보다 훨씬 큰 Dirichlet 값)은 솔버 자체에서처럼 결과와 그 미분의 정밀도를 떨어뜨립니다.
- 체적력은 `callback(points) -> (Q, 2)`, traction은 `callback(points, outward_normals) -> (Q, 2)`이어도 됩니다(2026-11-22).
  일반 규칙(6 × 6 Duffy, 변 4점 Gauss, 단위 바깥 법선)의 live 점으로 한 번 더 부르므로, 받은 JAX·PyTorch 점으로 계산해야
  합니다. 아래 열탄성 풀이는 여전히 상수만 받습니다. `tests/galerkin/test_shape_derivative_elastic_callbacks.py`에 EL1–EL7이
  있습니다. 모든 필드가 이동 메시 일반 풀이와 1e-12 이내, 미분이 Richardson 차분과 1e-8 이내(기울어지는 변의 압력도), JAX와
  PyTorch가 1e-12 이내, 고정 체적력과 자라는 변의 traction이 닫힌 식 작용력과 그 미분에 1e-10 이내로 맞습니다.

## 열탄성

`motion=`을 받는 경로는 둘이고, 온도장이 메시와 함께 움직이는 방식이 다릅니다.
- **정해진 온도**, `solve_thermoelasticity(mesh, snapshot, ..., motion=MeshMotion(design_velocity=W, t=t))`:
  - 스냅샷은 주어진 메시(X₀)의 것이며, motion이 없을 때처럼 그 메시에 대해 검사합니다.
  - 노드 온도는 Dirichlet 변위처럼 노드에 붙어 함께 움직입니다. 그래서 미분은 기하(변형률 행렬·요소 넓이·하중 변
    길이)에서만 옵니다.
  - 선형 탄성이 받는 것에 더해 스칼라 또는 영역별 열팽창 계수와 기준 온도를 받습니다.
- **열 뒤 기계 워크플로**, `solve_steady_thermoelasticity(..., motion=MeshMotion(design_velocity=W, t=t))`:
  - 일반 워크플로를 옮겨진 메시에서 한 번 돌려 모든 단계 검사와 manifest를 얻습니다.
  - 그 뒤 열 단계를 움직이는 메시에서 다시 풀고(위 정상 열과 같음), 그 live 온도로 live 기계 단계를 풉니다. 그래서
    미분에 온도장의 변화가 들어갑니다.
  - `result.heat`와 `result.mechanics` 모두 d/dt를 나릅니다.
  - `result.reference_mesh`, `result.temperature_snapshot`, manifest는 옮겨진 메시를 기술하며 미분을 나르지 않습니다.
- 두 경로 모두 변위, 세 변형률, 응력, `stress_zz`, `strain_zz`, 깊이당 외부·열 하중, 반력, 잔차, 변형 에너지가 d/dt를 나릅니다.
  `result.temperature_snapshot`은 옮겨진 메시의 스냅샷입니다.
- 공간에 고정된 온도장을 움직이는 노드에서 다시 샘플링하는 방식은 제공하지 않습니다. 좌표 콜백이 필요하기 때문입니다(아래
  거부).

## 과도 열

`solve_transient_heat(mesh, ..., motion=MeshMotion(design_velocity=W, t=t))`는 영역별 전도도와 열용량, 일정 또는 영역별 열원, 경계 태그의
내향 열유속(inward heat flux)과 convection(변과 함께 움직임), Dirichlet 값을 받습니다.
- 일반 backward-Euler 풀이를 옮겨진 메시에서 한 번 돌려 모든 스텝 검사를 거칩니다.
- 그 뒤 각 스텝에 X₀ + t·W에서 조립한 질량·강성·Robin 행렬과 하중으로 live 보정을 한 번 붙입니다. 모든 이력이 d/dt를
  나릅니다: 온도, 열유속, 열원 하중, 반력, 잔차, 저장률, 열량, 이차 범함수, prescribed·convective outward.
- 초기 온도와 Dirichlet 값은 열탄성처럼 노드에 붙어 함께 움직입니다.
- 시간만의 콜백 `callback(time)`은 Dirichlet 값, 내향 열유속, convection의 h와 ambient에 쓸 수 있습니다. 노드 위치와
  무관하기 때문입니다. 시간 콜백은 NumPy 숫자를 돌려줘야 하고 순수해야 합니다. 일반 풀이에 한 번, 미분에 한 번 더
  불리기 때문입니다. (live 값을 돌려주는 시간 의존 h는 솔버 자체의 live 시간 의존 h 거부를 받습니다.)
- 좌표 콜백도 받습니다(2026-11-22). 열원 `callback(position, time)`, 경계 `callback(position, outward_normal)`(한 번
  표본), `callback(position, outward_normal, time)`(일반 풀이처럼 스텝 끝마다 표본)입니다. 정상 열(다음 절)처럼 live 점과
  법선으로 한 번 더 부르므로, 받은 JAX·PyTorch 점으로 계산해야 합니다. `tests/galerkin/test_shape_derivative_transient_callbacks.py`에
  ET1–ET7이 있습니다. 모든 이력이 이동 메시 일반 풀이와 1e-12 이내, 미분이 Richardson 차분과 1e-8 이내, JAX와 PyTorch가
  1e-12 이내, 시간에 따라 바뀌는 고정 열원과 자라는 변의 필드 열유속이 닫힌 식의 비율·미분과 1e-10 이내입니다.
  Dirichlet 값의 좌표 콜백은 계속 거부합니다.
- motion과 함께 쓰는 `checkpoint_every`는 거부합니다. 모든 스텝을 보관합니다.

## 정상 열의 좌표 콜백

`solve_steady_heat`는 motion과 함께 좌표 콜백을 받습니다(Cartesian과 축대칭, 2026-11-22). 열원 `callback(points)`, 내향 열유속
`callback(points, normals)`, convection의 h와 ambient `callback(points, normals)`이며, 단독으로도 convection 쌍 안에서도 됩니다.
- 콜백은 공간에 고정된 장을 나타냅니다. 표본점이 메시와 함께 움직이므로 미분에는 motion을 따른 콜백 자체의 변화 ∇f·W가 들어갑니다.
- 이동 메시의 일반 풀이가 NumPy 점으로 한 번 부릅니다. live 조립은 같은 구적(삼각형 6 × 6 Duffy, 변 4점 Gauss)의 live 점과
  단위 바깥 법선으로 한 번 더 부르며, 이들은 JAX 배열이나 PyTorch 텐서입니다. `coordinate_system="axisymmetric"`이면
  일반 풀이처럼 가중치에 live 점의 2πr이 곱해집니다.
- 그래서 콜백은 받은 점으로 배열 연산을 해야 하고 순수해야 합니다. live 점에 NumPy 숫자를 돌려주거나(`np.asarray`,
  `np.ones(len(p))`) live 점에서 예외가 나는 콜백은 이름을 밝힌 `TypeError`로 거부합니다.
- 아직 다루지 않는 것: 열탄성의 좌표 콜백과 콜백인 계수(전도도 등)나 Dirichlet 값.

`tests/galerkin/test_shape_derivative_callbacks.py`에 2026-11-22에 사전 등록한 E1–E7이 있습니다. 수치가 이동 메시 일반
풀이와 1e-12 이내(E1); 세 종류 콜백을 모두 쓴 반력·온도 목적함수의 미분이 Richardson 중앙 차분과 1e-8 이내(E2), 법선
방향으로 움직이는 변의 열유속 콜백도 같음(E5); JAX와 PyTorch가 1e-12 이내(E3); 고정 열원 Q0·x인 띠에서 x = 0의 해석
dQ/dL = −Q0·L·H/3과 1e-10 이내(E4); NumPy만 쓰는 콜백은 이름을 밝혀 거부(E6); motion 없는 호출은 그대로(E7).
`tests/galerkin/test_shape_derivative_callbacks_axisymmetric.py`에 축대칭 풀이의 EA1–EA7이 같은 기준으로 있습니다. EA4는
z = 0 외에는 단열인 속이 빈 원통에서, 열 균형이 주는 반력과 그 길이·바깥 반지름 미분의 닫힌 식과 1e-10 이내인지 봅니다.

## 축대칭 열

`coordinate_system="axisymmetric"`인 `solve_steady_heat`와 `solve_transient_heat`도 Cartesian 풀이와 같은 입력으로 motion을
받습니다(2026-11-21). 좌표는 (r, z)이고 2πr 측도가 노드와 함께 움직입니다. r이 각 삼각형과 변에서 선형이므로 live
조립은 구적 없이 정확한 식을 씁니다:
- 강성 k(bbᵀ + ccᵀ)/(4A) · 2πr̄, r̄는 세 꼭짓점 반지름의 평균;
- 영역 열원 2πQA(2rᵢ + rⱼ + rₖ)/12;
- 변 열유속과 대류 주변 항 2πgL(2rₐ + r_b)/6;
- Robin 변 행렬 2πhL/12 · [[3rₐ + r_b, rₐ + r_b], [rₐ + r_b, rₐ + 3r_b]];
- 일관 질량 2πcA Σₘ rₘ ∫φᵢφⱼφₘ/A, NumPy 질량과 같은 3차 moment.

대칭축(걸음 t에서 r = 0) 위 노드는 축에 머물러야 합니다. 그곳에 반지름 방향 성분이 있는 설계 속도는 이름을 밝혀 거부합니다. 음의 반지름과 축
위에만 있는 Dirichlet 값은 이동 메시의 보통 풀이가 그대로 거부합니다. 결과는 한 바퀴 전체에 대한 W 단위 비율을 가진 축대칭 클래스이며,
Cartesian 풀이처럼 미분을 실어 나릅니다.

`tests/galerkin/test_shape_derivative_axisymmetric.py`에 A1–A8이 있습니다(2026-11-21 구현 실행 전 사전 등록, 같은 날 측정):

| 검사 | 기준 | 결과 |
|---|---|---|
| A1 수치 | motion의 온도와 비율이 이동 메시의 보통 풀이와 상대 1e-12 이내 | 5.3e-16 |
| A2 정상 일관성 | 열원·유입 열유속·움직이는 변의 대류가 있는 r–z 단면: dT/dt가 이동 메시 중앙 차분 Richardson(h = 2e-3)과 1e-8 · max \|dT/dt\| 이내 | 3.1e-12 |
| A3 라이브러리 | JAX와 PyTorch가 1e-12 이내 | 1.9e-15 |
| A4 z 방향 강체 이동 | dT/dt = 0, 1e-10 · max \|T\| 이내 | 2.3e-16 |
| A5 속 빈 원통 | a = 1, b = 2, T(a) = 400, T(b) = 300: 안쪽 벽 열량의 b 미분을 −2πkH(T₁ − T₂)/(b ln²(b/a))와 비교; 차수 ≥ 1.5, 가장 고운 메시 1 % 이내 | 반지름 셀 8, 16, 32에서 8.6e-4, 2.2e-4, 5.4e-5; 차수 1.99, 2.00 |
| A6 과도 | 같은 단면, 후진 Euler 5 step: 마지막 온도를 A2처럼 | 2.4e-10 |
| A7 거부 | 축 위 반지름 방향 속도(정상·과도), live 전도도, 모르는 좌표계 | 통과 |
| A8 불변 | motion 없이 풀면 main `54485b12`과 같음 | 정상·과도 sha256 같음(한 기계에서 측정); `motion=None`이 키워드 없는 호출과 같음(시험) |

## 도파관 모드

공개 함수 `galerkin.solve_waveguide_modes(mesh, *, ..., motion=MeshMotion(design_velocity=W, t=t))`는
변환한 입력과 함께 motion을 커널에 넘깁니다. `Bend`와 motion을 함께 주거나, motion과 함께
live 재료나 live 파장을 주면 거부합니다(`ModalPML`은 층을 제자리에 두는 motion을 받습니다, 아래 참고). 커널은 다음과 같습니다.

`solve_modes(mesh, eps_r, k0, n_target, ..., motion=MeshMotion(design_velocity=W, t=t))`는 스칼라 또는 요소별 배열(실수·복소)인 eps_r·mu_r,
motion이 없을 때와 같은 PEC 노드·변, 숫자인 k0·n_target을 받습니다.
- NumPy 고유값 풀이를 옮겨진 메시에서 합니다.
- 그 뒤 모드마다 live 입력 경로의 경계 Newton 한 번을 합니다
  ([도파관 모드](differentiation.md#도파관-모드-고유값-필드-축퇴-모드)). A(t)와 B(t)는 X₀ + t·W에서 조립합니다: Nédélec
  curl-curl·질량·결합 블록과 P1 강성·질량.
- `n_eff`, `et`, `ez`가 d/dt를 나릅니다. 장은 같은 게이지(2-노름 1, 가장 큰 성분이 양의 실수)를 지키므로 게이지와 무관한
  양은 게이지와 무관한 미분을 가집니다. 돌려주는 공간은 옮겨진 메시의 것입니다.
- `eval_edge_field(space, et[i])`는 공간의 NumPy 기하를 쓰므로, motion이 있으면 무게중심 장은 계수 쪽 미분만 나르고
  움직이는 기저 함수 쪽 미분은 빠집니다. 계수의 양(n_eff, et·ez로 만든 겹침 등)을 미분하십시오.
- 축퇴 모드는 재료 미분처럼 값은 정확히 주고 미분은 NaN과 `DegenerateModeWarning`입니다(2026-11-11 결정). 두 모드가
  교차하는 곳에서 정렬된 모드는 미분이 없습니다. 정사각 실리콘 코어(실리카 속 0.3 × 0.3 µm, λ = 1.55 µm, 3 × 3 µm PEC 창,
  메시 크기 0.02 µm, 2차 한쪽 차분; 유한차분 모드 solver modesolverpy는 0.01 µm 격자에서 2.25와 5.53)에서 위쪽 모드의 폭에
  대한 한쪽 기울기는 2.28과
  5.70 µm⁻¹입니다.
- 교차점을 지나는 각 분기는 매끄러우며, `galerkin.waveguide.degenerate_branch_derivatives(mesh, *, ..., motion,
  relative_tolerance=DEGENERATE_GAP)`가 그 기울기를 줍니다(2026-11-21 결정). motion을 준 `solve_waveguide_modes`의 인수를 받습니다.
  서로 `relative_tolerance` 안에 있는 반환 모드 묶음에서 V를 그 고유벡터라 하면:
  - M = Vᵀ(dA/dt − λ dB/dt)V, N = VᵀBV(켤레 없음);
  - (M, N)의 일반화 고유값이 분기의 dλ/dt이고, dn_eff/dt = −dλ/dt / (2 k0² n_eff);
  - 그 고유벡터는 반환 모드를 분기 모드로 엮습니다.

  묶음마다 `DegenerateModeBranches(mode_index, effective_index, effective_index_derivative, mode_combination)` 하나 또는 빈 목록을
  돌려줍니다. 기울기는 큰 것부터이고, exp(−iωt) 기준으로 t 한 단위당 NumPy 수입니다. dA/dt와 dB/dt는 t의 라이브러리에서 구합니다.
- 이름을 밝혀 거부하는 경우:
  - 반환되지 않은 구성원이 있는 묶음(`search_mode_count`를 늘리십시오);
  - 구성원끼리 `relative_tolerance`보다 멀리 이어진 묶음;
  - (0, 1e-3] 밖의 `relative_tolerance`;
  - 실수 문제의 복소 기울기.

  motion의 `ElementInversion`은 그대로 전달합니다.
- `DEGENERATE_GAP`보다 큰 `relative_tolerance`는 메시가 조금 갈라 놓은 대칭 쌍처럼 거의 축퇴인 모드도 묶습니다. 그 기울기는 정확 축퇴
  극한의 기울기로, 간격보다 훨씬 큰 걸음에서 모드가 따르는 값입니다. 반환 모드 각각의 t에서의 미분이 아닙니다. 그 미분은 간격이
  `DEGENERATE_GAP`보다 크면 motion을 준 `solve_waveguide_modes`가 NaN 없이 줍니다. D6 메시(간격 3.1e-5)에서 분기는 5.696, 2.280 µm⁻¹이고,
  정렬 모드의 t = 0 미분은 2.300(위), 5.676(아래)이며 합은 같습니다(2026-11-21 독립 검토). 유한 차분은 걸음 1e-5 µm 근처에서 한 체제에서
  다른 체제로 넘어갑니다.
- modal PML은 층을 제자리에 두는 motion을 받습니다(2026-11-21): `solve_waveguide_modes(..., pml=ModalPML(...), motion=)`, 또는
  `solve_modes`의 `coordinate_factors`.
  - 인자가 1이 아닌 요소의 모든 노드에서 설계 속도는 0이어야 합니다. 아니면 이름을 밝혀 거부합니다.
  - `ModalPML`이 있으면 바깥 면은 제자리에 있어야 합니다. 왼쪽·오른쪽·아래·위 면 노드의 법선 방향 속도는 이름을 밝혀 거부합니다.
    면을 움직이면 층에 필요한 직사각형 창이 깨지고, t ≠ 0인 모든 곳에서 풀이가 정의되지 않습니다(2026-11-21 독립 검토).
  - 커널에서 `solve_modes(..., coordinate_factors=f, motion=)`는 f를 걸음 t의 메시의 인자로 보고 고정해 둡니다. 위 규칙이 적용되며
    f는 미분을 갖지 않습니다.
  - 그러면 PML 요소는 중심이 움직이지 않으므로 인자도 그대로입니다. 물리 창의 인자는 1이고, profile(차수 ≥ 2)은 창이 끝나는 곳에서
    평평합니다. 따라서 인자는 미분을 갖지 않습니다.
  - 공개 함수는 걸음 t의 메시에 층을 놓습니다. 움직이는 pencil은 인자를 수로 두고, 정적 조립과 같은 계수로 블록에 가중을 줍니다.
  - 굽힘도 motion을 받습니다(2026-11-22). 창 요소(sx = sy = 1)는 움직일 수 있고, 그 굽힘 인자 h = 1 + (중심 − origin)/R은 live 중심을
    따릅니다. PML 요소는 모든 노드가 제자리에 있으므로 복소 인자가 그대로입니다. 이를 위해 커널 `solve_modes`가 motion과 함께
    `coordinate_bend=(radius, axis, origin)`을 받습니다. `tests/galerkin/test_shape_derivative_bend.py`에 BD1–BD6이 있습니다(2026-11-22
    사전 등록, 반지름 2 µm 굽은 실리콘 막, 막 두께 motion):

    | 검사 | 기준 | 결과 |
    |---|---|---|
    | BD1 수치 | 반환된 모든 n_eff가 이동 메시의 보통 굽힘 풀이와 1e-12 이내 | 통과. 같은 Newton 단계로 다듬은 기준(잔차 ≤ 2e-13)과 비교. 고유값 풀이기의 원래 수치와는 처음에 실패했음: PML 후보 1.85e-12, 물리 모드 1.2e-15 |
    | BD2 일관성 | 복소 dn_eff/dt가 이동 메시 중앙 차분 Richardson과 1e-7 이내 | 5.7e-11 |
    | BD3 라이브러리 | JAX와 PyTorch가 1e-12 이내 | 1.3e-15 |
    | BD4 Bessel–Hankel 극점 | 굽은 막 해석 극점의 dn/dd: 메시 0.04, 0.02, 0.01 µm에서 오차가 줄고, 가장 고운 메시 2e-2, 허수부 5e-2 이내 | 2.4e-3, 6.2e-4, 1.6e-4; 허수부 9.4e-3 |
    | BD5 거부 | PML 노드의 속도, 바깥 면 법선 방향 속도 | 통과 |
    | BD6 불변 | `motion=None`이 키워드 없는 호출과 비트까지 같음 | 통과 |

  `tests/galerkin/test_shape_derivative_pml.py`에 P1–P7이 있습니다(2026-11-21 구현 실행 전 사전 등록, 같은 날 측정):

  | 검사 | 기준 | 결과 |
  |---|---|---|
  | P1 수치 | n_eff가 이동 메시의 보통 PML 풀이와 상대 1e-12 이내 | 3.9e-15 |
  | P2 PML 창 안의 strip | 0.6 × 0.2 µm Si strip, 사방 PML 0.5 µm, 코어 폭 motion: 복소 dn_eff/dt가 이동 메시 중앙 차분 Richardson과 1e-7 이내 | 8.5e-10 (1.9426 + 2.5e-6i) |
  | P3 라이브러리 | JAX와 PyTorch가 1e-12 이내 | 6.9e-16 |
  | P4 거부 | PML 노드의 속도(2026-11-22부터 굽힘과 함께도); 처음 P4는 굽힘과 motion을 거부했음 | 통과 |
  | P5 불변 | motion 없이 `motion=None`이 키워드 없는 호출과 비트까지 같음 | 통과 |
  | P6 누설 slab | PML 시험의 외향 TE 극점, 첫 코어 두께 d₁ = 0.22 µm(기판은 0.47 µm에 그대로): dn/dd₁을 해석 근의 미분과 비교; 메시 0.04, 0.02, 0.01 µm에서 오차가 줄고, 가장 고운 메시 2e-2 이내, 허수부 5e-2 이내 | 6.2e-3, 1.8e-3, 4.7e-4(3.3319 − 0.01428i 대 3.3303 − 0.01427i); 허수부 1.1e-3 |
  | P7 층 독립성 | 메시 0.02에서 PML 두께 0.75, 1.5 µm와 강도 2, 6의 기울기가 기본값과 1e-2 이내 | ≤ 3.2e-6 |

  해석 기울기는 커널의 exp(+iωt) 규약이고 공개 지수는 그 켤레입니다. P6은 처음에 실패했습니다(2026-11-21). 기준 근은 간격을 0.25 µm로
  두었지만, motion은 기판을 0.47 µm에 둡니다. 근이 움직인 기하(간격 0.47 − d₁)를 쓰자 사전 등록한 기준을 충족했습니다.

## 3D 정상 열

`solve_steady_heat_3d(mesh3d, ..., motion=MeshMotion(design_velocity=W, t=t))`는 (N, 3) 설계 속도의 `Mesh3D`와 솔버 자신의
입력을 받습니다. 그 입력은 영역 또는 스칼라 전도도, 영역 또는 스칼라 열원, 노드에 붙은 Dirichlet 값, 그리고 외부 면 태그마다
상수인 `inward_heat_flux`와 `convection`입니다.
- 수치는 움직인 `Mesh3D`에서 보통 풀이가 줍니다.
- live 보정은 live 좌표로 P1 계를 조립합니다. 무게중심 기울기는 여인수 행 (e₂ × e₃, e₃ × e₁, e₁ × e₂)/det이고 부피는 det/6입니다.
  강성은 kV GGᵀ, 열원 하중은 QV/4입니다.
- 열유속과 대류(2026-12-07)는 자기 삼각형과 함께 움직입니다. live 꼭짓점의 면적 A(t) = |e₁ × e₂|/2, 절점마다 열유속 하중
  qA/3, Robin 행렬 hA/12·(1 + δᵢⱼ), 주변 하중 hT∞A/3입니다. 대류로만 잡힌 성분은 일반 풀이처럼 주변 온도를 기준으로
  씁니다. 접촉, 복사, 자연 대류는 motion과 함께 거부합니다.
- 2D처럼 보정은 각 성분의 첫 Dirichlet 값에 대한 증분으로 풀고, 일반 풀이처럼 열전도율이 같은 영역마다
  자기 기준을 씁니다(고정 절점이 없는 영역은 기준 풀이에서의 평균 온도). 그러면 보정이 고전도 영역에서 저장된
  온도가 반올림으로 잃은 값을 되찾습니다. 열전도율 비 1e8에서 반력, 열류, 반력의 미분이 직렬 열저항 값과
  2e-15 이내입니다(성분마다 기준 하나일 때 1.4e-8, 4.9e-8, 5.5e-7;
  [시험](../../../../../../tests/galerkin/test_shape_derivative_3d_high_contrast.py)).
- `admissible_interval`과 `extend_velocity`가 `Mesh3D`를 받습니다.
  - 사면체 부피는 t의 3차식이며, Newton 단계로 다듬은 실근이 구간을 정합니다(사면체 전체에 벡터화). 균일 축척처럼 근이 몰려 있으면
    반올림 때문에 실근 하나와 거의 실수인 복소 쌍으로 갈라집니다. 그 실수부도 후보로 넣으므로 그때 구간은 보수적입니다(참 구간 안쪽).
    움직인 부피도 직접 검사하므로 뒤집힌 걸음은 항상 거부합니다.
  - 확장은 성분마다 3D P1 Laplace 문제를 풉니다(`"stiffened"`는 부피로 나눔).
- (T, 3) 중심의 열원 콜백을 motion과 함께 받습니다(2026-11-22). live 중심에서 한 번 더 부르므로, 받은 JAX·PyTorch 배열로
  계산해야 합니다. 그러면 결과의 `heat_source_density`도 미분을 나릅니다. `tests/galerkin/test_shape_derivative_3d_callbacks.py`에
  E3D1–E3D6이 있습니다. 모든 필드가 이동 메시 일반 풀이와 1e-12 이내, 미분이 Richardson 차분과 1e-8 이내, JAX와 PyTorch가
  1e-12 이내, 늘인 상자의 고정 열원 Q0·x가 닫힌 식 열률과 그 미분에 1e-10 이내로 맞습니다.

`tests/galerkin/test_shape_derivative_3d.py`에 T1–T10이 있습니다(2026-11-21 구현 실행 전 사전 등록, 같은 날 측정):

| 검사 | 기준 | 결과 |
|---|---|---|
| T1 수치 | 온도·비율·열유속이 이동 메시의 보통 풀이와 상대 1e-12 이내 | 5.7e-14 |
| T2 일관성 | 열원이 있는 두 영역 상자, 내부 bump와 움직이는 면: dT/dt가 이동 메시 중앙 차분 Richardson(h = 2e-3)과 1e-8 · max \|dT/dt\| 이내 | 1.2e-10 |
| T3 라이브러리 | JAX와 PyTorch가 1e-12 이내 | 2.3e-16 |
| T4 강체 운동 | 평행 이동과 무한소 회전 ω × x: dT/dt = 0, 1e-10 · max \|T\| 이내 | 1.5e-16, 5.4e-17 |
| T5 두 층 상자 | dQ/dL₁ = −AΔT (1/k₁ − 1/k₂)/R², 상대 1e-10 | 4.7e-15 |
| T6 속 빈 원통 | 안쪽 반지름 a를 2πkH(T₁ − T₂)/(a ln²(b/a))와 비교; 차수 ≥ 1.5, 가장 고운 메시 1e-2 이내 | 4 × 16, 8 × 32, 16 × 64 셀에서 9.7e-3, 2.4e-3, 5.9e-4; 차수 2.03, 2.01 |
| T7 뒤집힘 구간 | 각 끝의 (1 − 1e-9)에서 부피가 모두 양수, (1 + 1e-9)에서 어떤 부피 ≤ 0; 구간 밖 걸음은 거부 | 통과; 삼중근(균일 수축)은 고윳값 풀이가 그것을 가르는 근들의 퍼짐만큼 안으로 옮겨 근보다 1.8e-5 안쪽 경계를 주고(전에는 4e-6, macOS에서는 바깥쪽 3.4e-6) 근을 넘는 걸음은 거부(독립 검토) |
| T8 확장 | harmonic: 선형 자료를 1e-12 이내로 재현 | 흔든 메시에서 통과; `"stiffened"`는 상수를 재현하고 그 메시에서 harmonic과 다름(설계상 선형 자료는 재현하지 않음) |
| T9 거부 | 2열 속도, live 전도도·Dirichlet 값, 열원 콜백, NumPy t | 통과 |
| T10 불변 | `motion=None`이 키워드 없는 호출과 비트까지 같음 | 통과 |

`tests/galerkin/test_shape_derivative_3d_boundaries.py`에 열유속과 대류의 검사가 있습니다(2026-12-07 구현 실행 전에 정함):

| 검사 | 기준 | 결과 |
|---|---|---|
| 닫힌 꼴 | 길이로 늘린 슬래브 상자(T(L), Q, dT/dL, dQ/dL)와 폭으로 늘린 상자(dQ/dw = Q/w, d(q″A)/dw = q″w, dT/dw = 0), 상대 1e-10 | 통과, JAX와 PyTorch |
| Richardson | 두 영역 상자, 두 면의 대류, 유입 열유속, 열원, 매끄러운 내부 속도: 가중 온도와 대류 열류 합 1e-8 이내 | 통과 |
| 차수 | 걸음 1e-3, 5e-4, 2.5e-4에서 중앙 차분 오차의 차수가 [1.8, 2.2] | 가중 온도: 통과. 대류 열류 합: 1.996과 2.301, **등록 미달(registered, not met): 2.301 > 2.2**(단언하지 않음): 마지막 걸음이 H T − hT∞A/3로 계산한 열류의 반올림 가까이에 있습니다(걸음 4e-3~5e-4에서는 2.000, 1.996, 1.994). 그 미분은 Richardson 줄이 확인합니다 |
| 수치 | 모든 필드를 이동 메시 일반 풀이와 비교, 1e-12 | 통과 |
| 직접법 | 수반을 부피·기울기·면적의 닫힌 꼴 미분(SciPy로 푼 접선계)과 비교 1e-12; JAX와 PyTorch 1e-12 | 통과 |

motion gradient의 시간과 최대 상주 메모리(x로 늘린 단위 상자, Dirichlet, 대류, 유입 열유속, 열원; 경우마다 별도 프로세스,
BLAS 스레드 하나; Linux, JAX 0.12.0.1, PyTorch 2.14.1 CPU; 유휴 프로세스가 그중 360–690 MiB). 미분 풀이는 크기와 상관없이
계 전체를 분해합니다.

| 절점 | 일반 풀이(motion 없음) | JAX gradient | PyTorch gradient |
|---|---|---|---|
| 1,331 | 0.12 s, 368 MiB | 5.3 s, 551 MiB | 0.18 s, 393 MiB |
| 9,261 | 0.61 s, 456 MiB | 7.0 s, 821 MiB | 1.8 s, 619 MiB |
| 50,653 | 1.7 s, 652 MiB | 82 s, 3,538 MiB | 75 s, 2,963 MiB |
| 103,823 | 3.8 s, 956 MiB | 356 s, 8,562 MiB | 351 s, 7,590 MiB |

## 메시 속도

형상의 곡선 위 노드는 설계가 움직이는 대로 움직입니다. 버전 1 형상 문서라면 `simcase.geometry_velocity.design_velocity(document,
p).node_velocity(meshine_mesh)`가 그 값을 줍니다([설계 속도](../simcase/geometry_engine.md#설계-속도-4단계)). 그 `values`는 무차원이므로
(∂x/∂p, x와 p 모두 문서 단위), 이때 t는 메시 길이 단위로 나타낸 파라미터 변화입니다. `galerkin.interop.from_mesher`는 meshine
노드 순서를 유지합니다. runner가 메시를 만드는 정상 열 문서라면 `simcase.shape_derivative.shape_problem(document, p)`가 이
단계를 한 번에 잇습니다([문서의 형상 미분](../simcase/geometry_engine.md#문서의-형상-미분)).

`extend_velocity(mesh, values, known, method="harmonic")`가 나머지 노드를 움직입니다. 같은 메시에서 성분별 라플라스 문제를
풀며, known 노드의 값이 Dirichlet 자료입니다.
- `"harmonic"`(기본)은 확산계수 1을 씁니다. 아핀 이동을 정확히 재현합니다.
- `"stiffened"`는 확산계수를 요소 넓이로 나눠, 작은 요소가 더 강체처럼 움직이게 합니다.

이 선택은 이산 미분을 이산화 수준에서만 바꾸며, 그 차이는 메시를 세분하면 사라집니다(아래 검증 S4). 주로 요소가 뒤집히기
전까지 스텝이 얼마나 갈 수 있는지를 정합니다.

같은 known 노드에 여러 속도(예: 설계 매개변수마다 하나)를 한 번에 확장할 수 있습니다. (S, N, 2) 묶음(`Mesh3D`에서는
(S, N, 3))을 넘기면 같은 모양으로 돌려받습니다. 라플라스 행렬은 한 번 조립되고, SuperLU가 모든 속도의 모든 성분을 위해 한 번
인수분해합니다. 열은 여전히 하나씩 풀므로 s번째 항목은 `extend_velocity(mesh, values[s], known)`과 비트 단위로 같습니다(여러
열을 한 번에 푸는 SuperLU 풀이는 반올림이 달라집니다). 한 번의 호출도 두세 성분을 한 번의 인수분해로 풀며, 그 값은 이전의
성분별 `spsolve`와 같습니다. 120×60 직사각형에서 속도 열 개가 이 변경 전 호출 열 번으로 0.79 s, 지금 호출 열 번으로 0.39 s,
묶음 호출 한 번으로 0.065 s 걸렸습니다(Linux, 1스레드).

## 요소 뒤집힘과 재메시

X₀ + t·W에서 각 요소의 부호 넓이는 t의 이차식입니다. `admissible_interval(mesh, design_velocity=W)`는 모든 요소에서 양쪽으로 가장 가까운
근을 돌려줍니다. 그 열린 구간 안에서는 어떤 요소도 뒤집히지 않습니다. 구간 밖 스텝에서 풀면 구간을 밝히는
`galerkin.shape.ElementInversion`이 납니다. t = 0의 미분은 언제나 정의됩니다.

galerkin은 재메시하지 않습니다. 미분은 그것을 계산한 메시에 속합니다. 호출자가 새 파라미터 값에서 형상으로부터 메시를 다시
만듭니다. 권장 기준은 스텝이 허용 구간의 절반을 넘거나, 최소각이 메셔의 `min_angle` 아래로 떨어질 때입니다. 재메시를 건너면
범함수와 그 미분이 이산화 수준, 즉 아래 수렴 오차 정도만큼 바뀝니다.

## 거부

각 거부는 이유를 밝힙니다.
- NumPy `t`(`TypeError`): NumPy는 미분하지 않습니다. 옮겨진 메시에서 풀려면 노드를 옮겨 그 메시를 푸십시오.
- 실수 float64 스칼라가 아닌 `t`(`TypeError`, dtype을 밝힘): 복소 `t`는 허수부를 잃고, float32·float16·bfloat16 `t`는
  승격하지 않으므로 미분이 다른 정밀도로 계산되는 일이 없습니다. `jax_enable_x64`가 꺼진 JAX는 원래의 거부(`ValueError`)를 그대로 받습니다.
- live 메시 속도; 모양이 틀리거나 유한하지 않은 속도.
- 허용 구간 밖 스텝(`ElementInversion`).
- 열원·경계 열유속·convection·전류밀도·체적력·traction의 좌표 콜백(convection 쌍 안의 것 포함),
  `ElementHeatSource`와 `ElementConductivity`: 표본점이 메시와 함께 움직입니다. 과도 열에서는 시간만의 콜백을 받고,
  정상·과도·3D 열, 전류 밀도, 탄성에서는 live 점으로 계산하는 좌표 콜백을 받습니다(위).
- 콜백인 계수나 Dirichlet 값(과도 열의 시간 콜백 제외): motion은 상수를 받습니다.
- motion과 함께 쓰는 live 전도도·열원·경계값·Dirichlet·기준 전위·탄성 상수·열팽창 계수·기준 온도·체적력·traction·열용량·초기 온도·유전율·투자율·파수·`n_target` 값:
  그런 호출에서 live 입력은 t 하나입니다.
- 다른 메시(옮겨진 메시 포함)의 온도 스냅샷: 스냅샷은 주어진 메시의 것입니다.
- `coordinate_system="axisymmetric"`에서 대칭축 위의 반지름 방향 설계 속도; 과도 열의 `checkpoint_every`; 도파관 모드에서 PML 요소 위나 바깥 면 법선 방향의 설계 속도.
- 다른 솔버의 `motion=`: 그 솔버에는 이 키워드가 없습니다.
- 2차 미분: 모든 galerkin 풀이처럼 JAX 전진 모드와 PyTorch `create_graph=True`는 오류를 냅니다
  ([거부 목록](differentiation.md#근사하지-않고-거부하는-것)).

## 검증

`tests/galerkin/test_shape_derivative.py`에 구현 전에 사전 등록한 검사 S1–S8이 있습니다. 2026-11-09에 Linux, JAX 0.12.0.1,
PyTorch 2.14.1+cpu로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| S1 이산 일관성 | 움직이는 변에 열원·convection·flux가 있는 문제에서, 탐침 온도·Dirichlet 열량·평균 온도의 미분 vs 옮긴 메시 중심차분(h = 1e-4); 상대 1e-6, JAX·PyTorch | 1.7e-9, 9.2e-10, 4.1e-9 |
| S2 두 층 평판 | dR/dL₁ = 1/k₁ − 1/k₂, 상대 1e-10 | 약 1e-14까지 정확 |
| S3 환형 | 형상 엔진 노드 속도로 안 반지름; dQ/da = 2πk/(a ln²(b/a)); 관측 차수 ≥ 1.5, 최세 1e-3 이내 | 크기 0.8·0.4·0.2에서 8.1e-3, 2.1e-3, 5.8e-4; 차수 1.97·1.84 |
| S4 확장 무관성 | 조화 vs 강화 미분 차이: 차수 ≥ 1, 최세 1e-3 이내 | 2.4e-4, 5.4e-5, 1.6e-5; 차수 2.1·1.8 |
| S5 강체 이동 | dJ/dt = 0, 1e-12 · \|J\| 이내 | 통과 |
| S6 뒤집힘 한계 | 구간이 정확한 근과 같음; 넘는 스텝은 거부 | 통과 |
| S7 무변경 | `motion` 없이 결과가 이전 코드와 같음 | 결과 배열 sha256이 main `627eb28`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| S8 거부 | 위 목록대로 | 통과 |
| S9 큰 온도 오프셋(2026-11-21) | 오프셋 300 K, 1e6 K, 1e9 K. Dirichlet 양쪽, Dirichlet과 convection, convection만: t = 0 반력·convection·유속이 일반 풀이와 가장 큰 값의 1e-12 이내; dQ/dt가 오프셋 없는 값과 1e-9 이내; JAX·PyTorch | 통과(약 1e-15). 수정 전 오차는 ε·c로 커졌음: 1e9 K에서 유속 2e-8, dQ/dt 7e-8 |

`tests/galerkin/test_shape_derivative_electric.py`에 정상 전기 전도의 검사 E1–E8이 있습니다. 2026-11-10에 사전 등록하고 같은 날
같은 버전으로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| E1 이산 일관성 | 영역 전도도와 움직이는 변의 전류밀도가 있는 문제에서, 탐침 전위·단자 전류·Joule 전력의 미분 vs 옮긴 메시 중심차분(h = 1e-4); 상대 1e-6, JAX·PyTorch | 7.2e-10, 1.9e-9, 1.2e-9 |
| E2 두 층 저항 | dR/dL₁ = (1/σ₁ − 1/σ₂)/H, 상대 1e-10 | 통과 |
| E3 동축 도체 | 형상 엔진 노드 속도로 안 반지름; dI/da = 2πσΔV/(a ln²(b/a)); 관측 차수 ≥ 1.5, 최세 1e-3 이내 | 크기 0.8·0.4·0.2에서 8.1e-3, 2.1e-3, 5.8e-4 |
| E4 강체 이동 | dJ/dt = 0, 1e-12 · \|J\| 이내(전력, 전위 합) | 통과 |
| E5 전력 항등식 | d(Joule 전력)/dt = d(공급 전력)/dt, 상대 1e-10 | 9e-14(JAX), 5e-14(PyTorch) |
| E6 무변경 | `motion` 없이 결과가 이전 코드와 같음 | 결과 배열 sha256이 main `a0a432b`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| E7 게이지 성분 | 전류 자료와 `reference_electric_potential`만 있는 성분: E1 기준 | 통과 |
| E8 거부 | 위 목록대로 | 통과 |

그 뒤 독립 검토가 회귀 시험을 더했습니다: 1e9 V까지의 공통 전압(E5 기준), 전류만 있는 성분의 수지를 바꾸는 이동(거부).

`tests/galerkin/test_shape_derivative_elasticity.py`에 선형 탄성의 검사 M1–M8이 있습니다. 2026-11-10에 사전 등록하고 같은 날
같은 버전으로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| M1 이산 일관성 | 두 재료·중력·움직이는 변의 traction이 있는 문제에서, 끝 변위·고정변 반력·변형 에너지의 미분 vs 옮긴 메시 중심차분(h = 1e-4), plane stress·plane strain; 상대 1e-6, JAX·PyTorch | 2.6e-10 ~ 9.6e-9 |
| M2 일축 봉 | dδ/dL = σ/E, 상대 1e-10 | 통과 |
| M3 직렬 두 재료(ν = 0) | dδ/dL₁ = σ(1/E₁ − 1/E₂), 상대 1e-10 | 통과 |
| M4 두꺼운 원통(plane strain) | 형상 엔진 노드 속도로 안 반지름, 그 위에 반지름 방향 변위 U₀, 바깥 자유; Lamé 해의 dF/da와 비교; 관측 차수 ≥ 1.0, 최세 1e-2 이내 | 크기 0.4·0.2·0.1에서 4.4e-2, 1.0e-2, 2.6e-3(차수 약 2) |
| M5 강체 이동 | dJ/dt = 0, 1e-12 · \|J\| 이내(변형 에너지, 변위 합) | 통과 |
| M6 에너지 항등식 | d(½∫σ:ε)/dt = d(½ load · u)/dt, 상대 1e-10 | 통과 |
| M7 무변경 | `motion` 없이 결과가 이전 코드와 같음 | 결과 배열 sha256이 main `6f80a73`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| M8 거부 | 위 목록대로 | 통과 |

`tests/galerkin/test_shape_derivative_thermoelastic.py`에 열탄성의 검사 T1–T8이 있습니다(경로 1: 정해진 스냅샷, 경로 2:
워크플로). 2026-11-10에 T3의 메시 크기까지 사전 등록하고 같은 날 같은 버전으로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| T1 이산 일관성 | 두 재료·불균일 온도·중력·(경로 1) 움직이는 변의 traction이 있는 문제에서, 끝 변위·고정변 반력 합·물리 탄성 에너지(경로 2는 평균 온도도)의 미분 vs 옮긴 메시 중심차분(h = 1e-4), plane stress·plane strain; 상대 1e-6, JAX·PyTorch | 경로 1: 1.9e-9 ~ 4.9e-8; 경로 2: 2.6e-10 ~ 2.0e-8, plane strain 반력 합은 예외(아래) |
| T2 자유 열팽창 | dδ/dL = αΔT(plane stress), (1+ν)αΔT(plane strain), 상대 1e-10 | 통과 |
| T3 두꺼운 원통, 열 연쇄(경로 2) | 형상 엔진 노드 속도로 안 반지름; 두 면 사이 로그 정상 온도, 안쪽 고정, 바깥 자유, plane strain; 안쪽 반지름 방향 반력의 dF/da를 닫힌 해와 비교; 크기 0.4·0.2·0.1; 관측 차수 ≥ 1.0, 최세 1e-2 이내 | 1.4e-1, 3.4e-2, 8.8e-3(차수 2.1, 1.9) |
| T4 양끝 고정 두 재료 봉(ν = 0) | σ = −ΔT(α₁L₁ + α₂L₂)/(L₁/E₁ + L₂/E₂)의 dσ/dL₁, 상대 1e-10 | 통과 |
| T5 강체 이동 | dJ/dt = 0, 1e-12 · \|J\| 이내(에너지, 변위 합), 두 경로 | 통과 |
| T6 온도 변화 없음 | T = T_ref이면 미분이 선형 탄성과 같음, 상대 1e-12 | 통과 |
| T7 무변경 | `motion` 없이 두 경로 결과가 이전 코드와 같음 | 결과 배열(과 manifest) sha256이 main `e9bb438`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| T8 거부 | 위 목록대로 | 통과 |

T1 경로 2에서 고정변 반력 합은 10 800 N/m(체적력 × 넓이)이지만, 더하는 반력 하나하나는 약 1e7 N/m입니다. 일반 워크플로
자체의 반올림이 t = 0과 t = 1e-12의 두 풀이 사이에서 이 값을 약 2e-6 N/m 움직이고, 미분은 t 단위당 약 1.2e3 N/m입니다.
그래서 사전 등록한 h = 1e-4에서는 plane strain 중심차분이 미분과 4.2e-6 달라 1e-6을 넘습니다(plane stress: 2.0e-8).
h를 키우면 차이가 줄고(h = 1e-2: 4.8e-9), 미분은 평형값 d(ΣR_y)/dt = −f_y dA/dt와 1.2e-10 ~ 4.5e-10으로 같습니다. 그래서
시험은 이 합의 중심차분을 두 평면 모두 h = 1e-2에서 잡고 평형 검사를 더합니다. 사전 등록한 스텝과 다른 점이며, 여기에
적었습니다. 사전 등록하지 않은 모멘트 검사도 같게 다루고(h = 1e-4에서 plane strain 7.0e-6, plane stress 4.5e-7),
평형값(f_y × Σ 넓이 · 무게중심 x의 미분)과도 비교합니다.

사전 등록은 M4의 기준을 정했고 메시 크기는 정하지 않았습니다. 크기 0.8·0.4·0.2로 처음 돌리면 1.6e-1, 4.4e-2, 1.016e-2로 차수는 약
2지만 최세가 1e-2를 조금 넘었습니다. 시험은 한 단계 더 고운 세 크기를 쓰며, 기준은 그대로입니다.

`tests/galerkin/test_shape_derivative_transient_heat.py`에 과도 열의 검사 H1–H8이 있습니다. 2026-11-10에 H3의 메시·스텝 수까지
사전 등록하고 같은 날 같은 버전으로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| H1 이산 일관성 | 두 재료·열원·불균일 초기 온도·시간에 따라 변하는 Dirichlet 변과 경계 열유속·움직이는 변의 convection이 있는 문제에서, 최종 탐침 온도·최종 Dirichlet 반력 합·최종 열량·온도 이력 전체의 가중합의 미분 vs 옮긴 메시 중심차분(h = 1e-4); 상대 1e-6, JAX·PyTorch | 1.2e-11 ~ 3.5e-9 |
| H2 균일 해 | 단열, 균일 초기 온도와 열원: 이산 해는 어떤 메시에서도 T₀ + Q t_n/c이므로 dC_n/dt = (c T₀ + Q t_n) dA/dt; 상대 1e-10 | 통과 |
| H3 사인 감쇠, 막대 길이 | 양끝 Dirichlet, 노드에 붙인 초기 sin(πx/L), 막대 늘림; 최종 열량의 d/dL을 닫힌 식과 비교; (nx, 스텝) = (10, 10), (20, 40), (40, 160); 관측 차수 ≥ 1.0, 최세 1e-2 이내 | 2.0e-2, 5.1e-3, 1.3e-3(차수 2.0, 2.0) |
| H4 정상 극한 | 해가 정상에 이른 뒤 탐침 미분이 정상 열의 미분과 같음, 상대 1e-8 | 통과 |
| H5 강체 이동 | dJ/dt = 0, 1e-12 · \|J\| 이내(열량, 온도 합) | 통과 |
| H6 열수지 | 최종 스텝 d(Σ 반력)/dt = d(Σ 저장 − Σ 하중 + Σ outward)/dt, 상대 1e-10 | 통과 |
| H7 무변경 | `motion` 없이 결과가 이전 코드와 같음 | 결과 배열 sha256이 main `3afaaa6`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| H8 거부 | 위 목록대로 | 통과 |

`tests/galerkin/test_shape_derivative_modes.py`에 도파관 모드의 검사 W1–W8이 있습니다. 2026-11-11에 W2의 메시 단계까지
사전 등록하고 같은 날 같은 버전으로 측정했습니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| W1 이산 일관성 | 실리콘 띠 도파관의 가장 낮은 두 모드에서 n_eff(실부, 흡수 코어는 허부도)와 게이지 무관 장 비율의 미분 vs 옮긴 메시 중심차분(h = 1e-4); 상대 1e-6, JAX·PyTorch | Richardson 외삽 차분 대비 3.0e-12 ~ 6.1e-10(아래) |
| W2 빈 PEC 도파관 TE10 | 폭 a 늘림; dn/da = λ²/(4a³ n_eff); nx = 8, 16, 32; 관측 차수 ≥ 1.0, 최세 1e-2 이내 | 1.3e-2, 3.4e-3, 8.4e-4(차수 2.0, 2.0) |
| W3 독립 모드 solver | 띠 폭 미분을 저장한 modesolverpy 0.4.4 값(유한차분, 격자 0.005 µm)과 비교, 3% 이내 | 9.8e-3 |
| W4 강체 이동 | dn_eff/dt = 0, 1e-10 · \|n_eff\| 이내 | 통과 |
| W5 균일 축척 | X(t) = (1 + t) X₀이면 dn_eff/dt = k0 ∂n_eff/∂k0(k0 미분 경로), 상대 1e-8 | 4.2e-16(JAX), 2.1e-15(PyTorch) |
| W6 축퇴 모드 | 정사각 대칭 메시에서 기본 짝은 NaN과 경고; 같은 호출의 비축퇴 모드는 유한 | 통과 |
| W7 무변경 | `motion` 없이 결과가 이전 코드와 같음 | 실수·흡수 코어에서 n_eff·et·ez sha256이 main `e6c5826`과 같음(측정); `motion=None`과 키워드 없음이 같음(시험) |
| W8 거부 | 위 목록대로 | 통과 |

`tests/galerkin/test_degenerate_branches.py`에 분기 검사 D1–D9가 있습니다(D7–D9는 독립 검토 뒤 2026-11-21 사전 등록, 같은 날 위와 같이 측정; 마이크로미터 메시와
rad/µm k0이므로 기울기는 마이크로미터당).

| 검사 | 기준 | 결과 |
|---|---|---|
| D1 대칭 정사각(W6 문제) | 정렬 기울기가 양쪽에서 정렬 지수의 한쪽 차분(Richardson 두 단계, h = 5e-4)과 1e-6 이내 | 단위당 5.6403, 2.2760; ≤ 3.2e-9 |
| D2 매끄러운 합 | 기울기의 합이 n₁ + n₂의 중앙 차분(Richardson 한 단계)과 1e-6 이내 | 통과(h = 5e-4의 단순 중앙 차분은 절단 오차로 2.2e-6 차이) |
| D3 비축퇴 strip | 묶음 없음 | 통과 |
| D4 거부 | 반환되지 않은 짝; 0인 `relative_tolerance` | 통과 |
| D5 라이브러리 | JAX와 PyTorch가 1e-12 이내 | 통과 |
| D6 2026-11-11 정사각(형상 엔진 motion, 메시 0.02 µm, 짝 간격 3.1e-5, tolerance 1e-4) | 그날 galerkin 차분(5.70–5.82, 2.276–2.283 µm⁻¹)과 3 %, modesolverpy(5.53–5.63, 2.251–2.254)와 5 % 이내 | 5.696, 2.280 µm⁻¹(축퇴 극한, 위 참고) |
| D7 불완전·이어진 묶음(검토 뒤 사전 등록) | 삼중 고유값 중 2개 묶음, tolerance 1e-3에서 1, 1 + 6e-4, 1 + 1.2e-3을 거부 | 통과 |
| D8 거부 | `relative_tolerance` 2e-3·`None`, `motion=None`을 이름 밝혀 거부; t = 2는 `ElementInversion`을 그대로 | 통과 |
| D9 손실 코어(공개 ε = 3.48² + 0.01i) | 공개 기울기가 양쪽에서 공개 지수의 한쪽 차분(Richardson 두 단계, h = 5e-4)과 1e-6 이내 | 단위당 5.6403 + 0.0059i, 2.2760 + 0.0022i; ≤ 3.2e-9 |

W1: 사전 등록은 h = 1e-4의 단순 중심차분을 정했습니다. 흡수 모드 0의 허부에서는 그 절단 오차가 1.5e-6입니다(2계 미분이
큼). h를 1e-2에서 1e-4로 줄이면 미분으로 수렴하고, h와 h/2의 Richardson 외삽은 6.1e-10으로 맞습니다. 시험은 모든 경우에
외삽 차분을 씁니다(단순 차분: 7.1e-9 ~ 1.5e-6). 기준은 그대로입니다. 이 차이는 여기에 적었습니다. W3의 저장값은
등록 전에 측정한 것입니다(그 측정의 기록이며, 기준을 미리 정한 독립 검사는 W2입니다).

## 플랫폼 한계

보고 전용 플랫폼 실행 49356487510(main `edf38e58d`)에서 기록했습니다. 문턱은 바꾸지 않았고 시험도 그대로라서, 아래에 적은 플랫폼은 보고 전용 실행에서 실패로 남습니다.
`tests/galerkin/test_shape_derivative_3d.py::test_review_a_clustered_root_never_admits_an_inverted_step`는 모든
부피가 t = 1e-3에서 사라지는(삼중근) 균일 수축의 허용 구간 끝이 (1e-3 (1 - 1e-4), 1e-3] 안이라고 단언합니다. 측정한 끝: Linux 9.99996e-4, macOS-15
1.0000034e-3(근보다 상대 3.4e-9 뒤). 그 실행에서 Windows-2022는 충족했습니다.
