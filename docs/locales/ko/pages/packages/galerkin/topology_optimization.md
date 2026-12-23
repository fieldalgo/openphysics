# 2D 위상 최적화: 최소 순응도

[English](../../../../../packages/galerkin/topology_optimization.md) | **한국어**

처음이라면 따라 하기 예제부터 보세요: [첫 배치 최적화: 단단한 외팔보](topology_optimization_tutorial.md).

[galerkin 개요](overview.md)

`galerkin.topology_optimization`은 주어진 재료 양으로 하중에 대해 가장 단단한 평면 탄성체가 되도록 재료를 어디에
둘지 찾습니다. SIMP 강성 법칙, 물리 반지름이 고정된 밀도 필터, 최적성 기준(OC) 갱신을 쓰는 밀도법 위상 최적화입니다.
galerkin의 P1 평면 탄성 위에 놓인 엔진 도구이며 새 물리가 아닙니다. NumPy 값만 받고, 의존성은 numpy와 scipy뿐입니다.

```python
from galerkin.mesh import rectangle_mesh
from galerkin.topology_optimization import optimize_compliance

mesh = rectangle_mesh(2.0, 1.0, 80, 40)                        # 왼쪽을 고정한 외팔보
r = optimize_compliance(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress",
                        prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                        traction={"right": (0.0, -1e6)}, volume_fraction=0.4, filter_radius=0.05)
r.filtered_density          # (T,) 삼각형마다 재료 밀도, 0 = 빈 곳, 1 = 고체
r.compliance_per_depth      # (n+1,) J/m: 시작과 매 갱신; r.reason, r.iteration_count
```

## 계약

**설계와 밀도.** 삼각형마다 설계 변수 x_e ∈ [0, 1] 하나. 물리 밀도는 걸러진 설계
rho_i = sum_j w_ij A_j x_j / sum_j w_ij A_j이고 원뿔 가중치는 w_ij = max(0, r − |c_i − c_j|)입니다(c는 삼각형
무게중심, A는 넓이, r = `filter_radius` m). 반지름이 물리 길이이므로 메시를 세분해도 설계의 길이 척도는 바뀌지
않습니다. 가장 가까운 무게중심 거리보다 작은 반지름은 아무것도 거르지 않습니다.

**강성 법칙.** E(rho) = E_min + rho^p (E_0 − E_min), E_0 = `youngs_modulus`, E_min =
`minimum_stiffness_ratio` · E_0(기본 1e-9), p = `penalization_exponent`(기본 3; p = 1은 볼록한 가변 두께 판 문제).
`poisson_ratio`는 어디서나 같습니다. 재료는 고체 하나이며 영역 표는 거절합니다.

**상태와 목적 함수.** [`solve_elasticity`](elasticity2d.md)의 평면 응력·평면 변형률 P1 문제로, 같은
`body_force_density`(N/m³)와 `traction`(Pa) 입력, 같은 변형률 행렬·구성 법칙·일관 하중을 씁니다.
`prescribed_displacement`는 같은 절점·변 태그 키를 받지만 값은 모두 0이어야 합니다(지지, 강제 변위 아님). 목적
함수는 하중이 한 일인 순응도 C = F · u(깊이 1 m당 J)입니다. 도함수는 자기 수반입니다:
dC/drho_e = −E′(rho_e) u_eᵀ k_e u_e, k_e는 단위 탄성 계수의 요소 행렬이며 필터를 거쳐 연쇄됩니다.

**최적화.** `optimize_compliance`는 rho의 넓이 가중 평균을 `volume_fraction`으로 유지하고 어디서나
x = `volume_fraction`에서 시작합니다. 갱신은 최적성 기준 걸음
x_new = clip(x (max(−dC/dx, 0) / (lambda dV/dx))^(1/2), x − m, x + m)을 [0, 1] 안에서 하며, m = `move_limit`(기본
0.2), lambda는 걸러진 체적이 목표와 반올림 수준까지 같도록 이분법으로 찾습니다. 한 갱신의 최대 설계 변화가
`relative_tolerance`(기본 1e-2) 이하가 되거나 `iteration_limit`(기본 200)번 갱신하면 멈추고, `reason`이 어느 쪽인지
알려 줍니다. 갱신마다 희소 직접 풀이 한 번(자유 변위에 SciPy SuperLU)과 이분법이 돌며, 무작위 요소가 없어 두
실행 결과가 비트 단위로 같습니다. `move_limit`가 `relative_tolerance` 이하이면 거부합니다. 모든 갱신이 수렴으로 읽히기 때문입니다.

**다른 최적화기와 함께.** `evaluate_compliance(..., design_density=x, filter_radius=...)`는 설계 하나의 순응도,
필터를 거친 dC/dx(`compliance_sensitivity_per_depth`, J/m), 걸러진 밀도, 그 체적 분율, 변위를 돌려주어 다른 갱신
규칙(MMA, 경사법)을 쓸 수 있게 합니다.

**결과.** `TopologyOptimizationResult`: `design_density`(x), `filtered_density`(rho), 마지막 설계의 `displacement`
(N, 2) m, 이력 `compliance_per_depth`와 `volume_fraction`(시작과 매 갱신), `relative_update`(갱신마다 최대 설계 변화),
`optimality_residual`(시작과 매 갱신의 상대 1차 최적성 잔차, [3D](topology_optimization3d.md)와 같은 식이며 실행을 멈추지는 않음),
`iteration_count`, `reason`(`STOP_REASONS` 중 하나). 양은 평면 밖 깊이 1 m당입니다.

## 검증

판정 기준과 임계값은 엔진이 생기기 전에 등록했습니다(등록, 판정 스크립트, 첫 실행은 비공개 연구 기록에 있습니다).
모든 기준은 숫자입니다.

| id | 내용 | 임계값 | 측정 | 판정 |
|---|---|---|---|---|
| T1 | 왼쪽을 고정한 2 m × 0.5 m 띠, 균일 축 방향 체적력, ν = 0, p = 1: 모든 반복이 이산 하계 C_LB(V) = (b H L²/2)² / (E_0 V + E_min (L H − V)) 위에 있음(운동학 장 ε₀ x eₓ가 체적 V인 모든 설계에 주는 하계) | C ≥ C_LB (1 − 1e-12) | min C/C_LB − 1 = 6.5e-6 … 2.8e-5 | 충족 |
| T2 | 그 최적해 rho*(x) = 2 f (1 − x/L), C* = b² H L³ / (4 E_0 f) = 12.5 J/m(2D 연속체에서도 정확: 응력 b (L − x)는 모든 설계에 허용되고 rho*의 변형률은 균일); r = 2h, 메시 h = 0.05, 0.025, 0.0125 | abs(C/C* − 1) ≤ 1e-2, 최세 ≤ 최조 | 2.8e-5, 1.9e-5, 6.5e-6 | 충족 |
| T3 | 같은 문제, 밀도를 rho*와 비교 | h = 0.0125에서 상대 L1 ≤ 5e-2 | 1.2e-4 | 충족 |
| T4 | 무작위 설계의 삼각형 12개에서 dC/dx를 중앙 차분(걸음 1e-6)과 비교; dV/dx도 같이 | ≤ 1e-6; ≤ 1e-10 | 1.6e-4; 1.7e-7 | **등록, 미충족** |
| T5 | galerkin의 기존 미분 경로와 비교: 삼각형마다 영역 하나인 `solve_elasticity`에 JAX 영역 표로 탄성 계수를 주고 F · u의 `jax.grad` | C ≤ 1e-12; dC/drho ≤ 1e-8 | 5.7e-12; 1.9e-11 | **순응도 부분 등록, 미충족**; 감도 충족 |
| T6 | 엔진 전에 쓴 scikit-fem 12.0.2(BSD-3-Clause) 저장값과 비교: 그 자신의 P1 조립과 요소 에너지, 고정 밀도장 | C ≤ 1e-10; dC/drho ≤ 1e-9 | 5.1e-12; 1.6e-11 | 충족 |
| T7 | 반쪽 MBB 보 3 m × 1 m(메시 60 × 20, 120 × 40, p = 3, f = 0.5, r = 0.08 m): 반복 사이 순응도가 상대 1e-9보다 더 오르지 않음 | 모든 반복 | 최대 변화 −3.6e-6(오름 없음) | 충족 |
| T8 | 같은 문제: 체적 제약 | abs(V − f) ≤ 1e-6 | ≤ 1.1e-16 | 충족 |
| T9 | 같은 문제: 300번 안에 설계 변화 ≤ 1e-2로 수렴 | 두 메시 | 60 × 20: 244번; 120 × 40: 300번에서 미수렴 | **등록, 미충족**(세밀 메시) |
| T10 | r = 0.08 m 고정 메시 독립성: 두 메시의 순응도와 밀도 | ≤ 5e-2; 평균 절대 밀도 차 ≤ 0.10 | 1.24e-2; 0.031 | 충족 |
| T11 | 결정성: 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 | 충족 |

사후 확인(첫 실행 뒤; 판정은 바꾸지 않음): T4의 중앙 차분 오차는 걸음 1e-7에서 1e-3까지 1/걸음으로 줄고(8.1e-4에서
1.3e-7) 1e-2에서 다시 커집니다(절단 오차). 정확히 선형인 체적도 같은 1/걸음 반올림을 보입니다. 등록한 걸음 1e-6은
반올림이 지배하는 구간이고, 독립 미분 두 가지(T5, T6)는 해석 감도와 2e-11까지 맞습니다. 시험은 감도를 걸음
1e-3에서, 체적 기울기를 걸음 0.5에서 사후 검사로 확인합니다. T5 순응도 차(5.7e-12)는 scikit-fem과의 일치(5.1e-12)와
같은 크기이며, 시험은 사후 상한 1e-10으로 잡습니다. 측정 환경: Linux x86_64, Python 3.12, NumPy 2.5.4, SciPy 1.18.1,
JAX 0.12.0.1(2026-12-16).

`tests/galerkin/test_topology_optimization.py`는 T1–T3을 세 메시 모두에서, T7–T9와 T11(같은 프로세스)을 60 × 20 MBB
보에서, T5를 15 × 5 보에서(등록한 60 × 20 경우는 JAX로 약 90초), T4 사후 검사를 돌립니다.
`test_crosscheck_skfem_topology_optimization.py`는 T6을 돌립니다. T10과 120 × 40 실행(약 31초)은 시험 묶음에 없습니다.

## 한계

- 평면 탄성, P1 삼각형, 등방 고체 재료 하나와 빈 곳; 체적 제약 하나의 최소 순응도만(응력·변위·진동수 목적 함수,
  여러 하중 경우, 고체나 빈 곳으로 고정한 수동 영역 없음).
- 0인 지정 변위만; 하중은 설계에 따라 바뀌지 않음(rho에 비례하는 자중 없음).
- 밀도 필터가 경계를 r 정도 흐리게 하므로 설계에 회색(중간) 밀도가 남습니다. MBB 보에서 측정한 회색도
  4 · mean(rho (1 − rho)) = 0.28. 투영(Heaviside) 단계와 p 연속법이 없어, 선명한 0/1 설계는 순응도를 바꾸는 후처리
  (문턱값)가 필요합니다.
- 고정 이동 한계의 최적성 기준 갱신은 순응도가 더 줄지 않는데도 회색 영역에서 설계가 진동할 수 있습니다
  (120 × 40 보에서 T9 미충족). `iteration_limit`을 올리거나 `relative_tolerance`를 느슨하게 하고, 수렴은
  `compliance_per_depth`로도 판단하십시오.
- 갱신마다 강성을 새로 분해합니다: 120 × 40 보(삼각형 9600개)에서 갱신 한 번에 약 0.1초.
- p > 1이면 비볼록 문제의 국소 최적해이며 필터 반지름, 이동 한계, 시작점에 따라 달라집니다.
- NumPy만: JAX나 PyTorch 입력 없음. JSON 문서: [`mechanics.topology2d`](../simcase/mechanics_topology2d.md)(`optimize_compliance`만).
- macOS와 Windows에서 확인하지 않았습니다.
