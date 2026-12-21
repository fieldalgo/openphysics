# 3D 위상 최적화: 최소 순응도

[English](../../../../../packages/galerkin/topology_optimization3d.md) | **한국어**

[galerkin 개요](overview.md)

`galerkin.topology_optimization3d`는 주어진 재료 양으로 하중에 대해 가장 단단한 고체가 되도록 재료를 어디에 둘지
찾습니다. [2D 도구](topology_optimization.md)의 방법을 P1 사면체에서 씁니다. SIMP 강성 법칙, 물리 반지름이 고정된
밀도 필터, 최적성 기준(OC) 갱신을 쓰는 밀도법 위상 최적화입니다. galerkin의 P1 사면체 탄성 위에 놓인 엔진 도구이며
새 물리가 아닙니다. NumPy 값만 받고, 의존성은 numpy와 scipy뿐입니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.topology_optimization3d import optimize_compliance_3d

mesh = box_mesh(3.0, 1.0, 0.5, 24, 8, 4)                       # x = 0을 고정한 외팔보
clamp = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
r = optimize_compliance_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=clamp,
                           traction={"x1": (0.0, -1e6, 0.0)}, volume_fraction=0.3, filter_radius=0.15)
r.filtered_density          # (T,) 사면체마다 재료 밀도, 0 = 빈 곳, 1 = 고체
r.compliance                # (n+1,) J: 시작과 매 갱신; r.reason, r.iteration_count
```

## 계약

**설계와 밀도.** 사면체마다 설계 변수 x_e ∈ [0, 1]가 하나 있습니다. 물리 밀도는 걸러진 설계
rho_i = sum_j w_ij V_j x_j / sum_j w_ij V_j입니다. 원뿔 가중치는 w_ij = max(0, r − |c_i − c_j|)이고, c는 사면체
무게중심, V는 부피, r = `filter_radius`(m)입니다. 가장 가까운 무게중심 거리보다 작은 반지름은 아무것도 거르지
않습니다.

**강성 법칙.** E(rho) = E_min + rho^p (E_0 − E_min)이며:
- E_0 = `youngs_modulus`;
- E_min = `minimum_stiffness_ratio` · E_0(기본 1e-9);
- p = `penalization_exponent`(기본 3).

`poisson_ratio`는 어디서나 같습니다. 재료는 고체 하나이며 영역 표는 거절합니다.

**상태와 목적 함수.** 상태는 [`solve_elasticity_3d`](elasticity3d.md)의 P1 사면체 문제이고, 그 요소 강성과 일관
하중을 씁니다.
- `body_force_density`는 상수 직교 벡터(N/m³)입니다.
- `traction`은 외부 면 태그를 상수 직교 벡터(Pa)로 대응시킵니다. 호출 가능한 값은 거절합니다.
- `prescribed_displacement`는 성분 0, 1, 2의 `{(node, component): 0.0}`을 받습니다. 모든 강체 모드를 잡아야 하고
  값은 모두 0이어야 합니다(지지, 강제 변위 아님).

목적 함수는 하중이 한 일인 순응도 C = F · u(J)입니다. 도함수는 자기 수반입니다:
dC/drho_e = −E′(rho_e) u_eᵀ k_e u_e이고, k_e는 단위 탄성 계수의 요소 행렬이며 필터를 거쳐 연쇄됩니다.

**최적화.** `optimize_compliance_3d`는 rho의 부피 가중 평균을 `volume_fraction`으로 유지합니다. 어디서나
x = `volume_fraction`에서 시작하고 2D 함수의 최적성 기준 규칙으로 갱신합니다(이동 한계 `move_limit`, 걸러진
체적이 목표와 반올림 수준까지 같도록 승수를 이분법으로 찾음). 한 갱신의 최대 설계 변화가 `relative_tolerance`(기본
1e-2) 이하가 되거나 `iteration_limit`(기본 200)번 갱신하면 멈추고, `reason`이 어느 쪽인지 알려 줍니다. 갱신마다
희소 직접 풀이 한 번(자유 변위에 SciPy SuperLU)과 이분법이 돕니다. 무작위 요소가 없어 실행 결과가 비트 단위로
같습니다.

**다른 최적화기와 함께.** `evaluate_compliance_3d(..., design_density=x, filter_radius=...)`는 설계 하나에 대해
다음을 돌려줍니다:
- 순응도(J);
- 필터를 거친 dC/dx(`compliance_sensitivity`, J);
- 걸러진 밀도와 그 체적 분율;
- 변위 (N, 3) m.

**결과.** `TopologyOptimization3DResult`에는 다음이 있습니다:
- `design_density`(x)와 `filtered_density`(rho);
- 마지막 설계의 `displacement` (N, 3) m;
- 시작과 매 갱신의 이력 `compliance`(J)와 `volume_fraction`;
- `relative_update`, 갱신마다 최대 설계 변화;
- `iteration_count`와 `reason`(`STOP_REASONS` 중 하나).

## 검증

판정 기준과 임계값은 엔진이 생기기 전에 등록했습니다. 등록과 결과는 비공개 연구 기록에 있습니다. 모든 기준은
숫자입니다. "Kuhn 상자"는 `galerkin.mesh3d.box_mesh`(정육면체마다 사면체 6개)입니다.

| id | 내용 | 임계값 | 측정 | 판정 |
|---|---|---|---|---|
| Q1 | 무작위 설계의 사면체 12개에서 dC/dx를 중앙 차분(걸음 1e-3)과 비교, 3D 외팔보 24 × 8 × 4, r = 0.15 m | 최댓값의 1e-6 이하 | 1.1e-7 | 충족 |
| Q1 | 같은 상자에서 dV/dx를 정확히 선형인 기울기(걸음 0.5)와 비교 | 상대 1e-12 이하 | 8.3e-13 | 충족 |
| Q1 | 같은 비교를 절점 간격이 등급화된 상자에서(사면체 부피 차이가 3배 넘음) | 상대 1e-12 이하 | 5.7e-12 | **등록, 미충족** |
| Q2 | x0을 고정한 2 × 0.5 × 0.5 m 막대, 축 방향 체적력, ν = 0, p = 1: 모든 반복이 C_LB(V) = (b A L²/2)² / (E_0 V + E_min (L A − V)) 위에 있음 | C ≥ C_LB (1 − 1e-12) | 두 상자 모두 모든 반복에서 성립 | 충족 |
| Q3 | 그 최적해 rho*(x) = 2 f (1 − x/L), C* = b² A L³ / (4 E_0 f), f = 0.5, r = 2h; Kuhn 상자 20 × 5 × 5와 40 × 10 × 10 | abs(C/C* − 1) ≤ 1e-2, 최세 ≤ 최조; L1 밀도 ≤ 5e-2(최세) | 5.1e-5, 1.9e-5; 9.9e-4 | 충족 |
| Q4 | scikit-fem 12.0.2(BSD-3-Clause) 저장값과 비교: 그 자신의 P1 사면체 조립, 면 하중, 요소 에너지, 고정 밀도장, 24 × 8 × 4 | C ≤ 1e-10; dC/drho ≤ 1e-9 | 1.2e-12; 2.7e-12 | 충족 |
| Q5 | 사면체마다 영역 하나인 `solve_elasticity_3d`(24 × 8 × 4)와 비교; JAX 영역 표로 그 경로를 지나는 F · u의 `jax.grad`(6 × 2 × 2) | C ≤ 1e-10; dC/drho ≤ 1e-8 | 7.2e-14; 2.2e-13 | 충족 |
| Q6a | 3D 외팔보 24 × 8 × 4, 3 × 1 × 0.5 m, x0 고정, x1에 견인력 (0, −1e6, 0) Pa, f = 0.3, p = 3, r = 0.15 m: 모든 반복의 체적(등급화된 상자에서도) | abs(V − f) ≤ 1e-6 | 6.7e-16 | 충족 |
| Q6b | 같은 문제: 순응도가 오르지 않음 | 상대 1e-9 이하 | 최대 변화 −8.2e-6(오름 없음) | 충족 |
| Q6c | 같은 문제: 300번 안에 설계 변화 ≤ 1e-2로 수렴 | 300번 | 미수렴: 최소 변화 0.0136(235번째), 300번째 0.0150 | **등록, 미충족** |
| Q6d | 같은 문제: 고정단에서 위아래 4분의 1 구간의 걸러진 밀도에서 가운데 절반을 뺀 값 | ≥ 0.2 | 0.543(x ≤ L/8); 0.566(x ≤ L/4) | 충족 |
| Q7 | 두께 방향으로 정육면체 하나인 3 × 1 × 0.05 m 판(60 × 20 × 1), ν = 0, 모든 곳 u_z = 0, 2D 반쪽 MBB 보의 지지와 하중: 2D 함수 값에 t를 곱한 것과 비교 | 최적화 ≤ 5e-2; 균일 ≤ 1e-2 | 6.6e-3; 5.2e-4 | 충족 |
| Q8 | Q6를 48 × 16 × 8과 24 × 8 × 4에서 비교(r 고정) | 순응도 ≤ 5e-2; 정육면체 평균 밀도 차의 평균 절댓값 ≤ 0.10 | 1.01e-1; 0.060; 두 메시 모두 300번 안에 미수렴(세밀: 최소 변화 0.0162) | **순응도 부분 등록, 미충족**; 밀도 충족 |
| Q9 | Q6를 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 | 충족 |
| Q10 | 이름으로 거절: 0이 아닌 지지, (0, 1) 밖 분율, 반지름 ≤ 0, p < 1, 문자열 값, 길이가 틀린 설계, 자유 변위에 걸리지 않는 하중, 다른 차원의 메시 | 거절 | 거절 | 충족 |

사후 확인(첫 실행 뒤; 판정은 바꾸지 않음):
- **등급화된 상자의 체적 도함수.** 0.6 근처 두 체적 분율의 차분 몫은 eps 하나 정도로 반올림됩니다. 등급화된
  상자의 가장 작은 체적 기울기는 3e-5 정도라서 상대 1e-12는 반올림 아래에 있습니다. 절대 오차는 최대 0.99 eps였고,
  시험은 4 eps로 잡습니다.
- **Q6d 영역.** 등록은 "고정단" 영역을 정하지 않았습니다. 시험은 x ≤ L/8을 쓰고 x ≤ L/4도 보고합니다.
- **Q6c와 Q7 판.** 외팔보의 설계 변화는 300번 뒤에도 0.015 정도였고, 마지막 50번 동안 순응도 변화는 상대
  5.6e-4였습니다. Q7 판도 반복 한계에서 멈췄고, 2D 보는 262번에 수렴했습니다.
- **Q8.** 두 메시 모두 수렴하지 않아 순응도 차는 미수렴 설계 둘을 비교한 값입니다.
- **Q4 생성기 순서.** scikit-fem 생성기는 등록한 "엔진 전"과 달리 엔진 뒤에 썼습니다. openphysics에서 아무것도
  가져오지 않습니다.

측정 환경: Linux x86_64, Python 3.12, NumPy 2.5.4, SciPy 1.18.1, JAX 0.12.0.1(2026-12-20). Q6는 약 24 s(갱신당
0.08 s) 걸립니다.

각 기준을 돌리는 곳:
- `tests/galerkin/test_topology_optimization3d.py`가 Q1–Q3, Q5–Q10을 돌리며, 40 × 10 × 10의 Q3와 Q8은 slow로
  표시합니다. Q8은 약 30분 걸리며, 등록한 15분을 넘습니다.
- `test_crosscheck_skfem_topology_optimization3d.py`가 Q4를 돌립니다.
- scikit-fem 생성기는 `tests/galerkin/reference_values/scikit-fem/generate_topology_optimization3d.py`입니다.

## 한계

- **범위.**
  - `galerkin.Mesh3D`의 P1 사면체만: 육면체와 2차 사면체는 없습니다.
  - 등방성 고체 재료 하나와 빈 곳.
  - 체적 제약 하나의 최소 순응도만: 응력·변위·진동수 목적 함수, 여러 하중 경우, 수동 영역이 없습니다.
- **하중과 지지.** 0인 지정 변위만 받습니다. 하중은 설계에 따라 바뀌지 않고(rho에 비례하는 자중 없음), 상수
  견인력만 받습니다.
- **회색 밀도.** 밀도 필터가 경계를 r 정도로 흐리게 해 설계에 회색 밀도가 남습니다(Q6 외팔보에서 측정한 회색도
  4 · mean(rho (1 − rho)) = 0.41). 투영 단계와 p의 연속법은 없습니다.
- **수렴.** 이동 한계가 고정된 최적성 기준 갱신은 순응도가 자리 잡은 뒤에도 회색 영역에서 계속 진동할 수
  있습니다(Q6c 미충족). 수렴은 `compliance`로도 판단하세요.
- **비용.** 갱신마다 희소 직접 풀이로 강성을 새로 분해합니다. 큰 메시를 위한 반복 풀이는 없습니다.
- **국소 최적.** p > 1이면 결과는 비볼록 문제의 국소 최적입니다. 필터 반지름, 이동 한계, 시작점에 따라
  달라집니다.
- **인터페이스.** NumPy만 받습니다: JAX·PyTorch 입력은 없습니다. MMA는 없습니다(`evaluate_compliance_3d`를 다른
  최적화기와 쓰세요). 문서로는 [`mechanics.topology3d`](../simcase/mechanics_topology3d.md).
- **플랫폼.** macOS와 Windows에서는 확인하지 않았습니다.
