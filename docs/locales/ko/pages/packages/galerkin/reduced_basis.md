# 축소 기저 정상 열(영역별 전도도 파라미터 스윕)

[English](../../../../../packages/galerkin/reduced_basis.md) | **한국어**

`galerkin.reduced_basis`는 이름 붙은 영역의 열전도도만 다르고 나머지는 같은 정상 열 풀이를
여러 번 해야 할 때 쓴다. 축소 모델을 만드는 오프라인 단계는 전체 풀이 몇 번이면 된다. 그 뒤로는
전도도 표 하나마다 메시 크기와 무관한 작은 밀집 풀이(온라인)로 답하며, 정해 둔 범위 안의 모든
표에서 성립하는 오차 한계를 함께 낸다.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.reduced_basis import AffineSteadyHeat, reduce_steady_heat

base = rectangle_mesh(0.03, 0.02, 30, 20)                  # 받침 위, 두 껍질 사이의 발열 코어
x, y = base.nodes[base.triangles].mean(axis=1).T
regions = np.select([y < 0.005, x < 0.01, x < 0.02], [3, 1, 0], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions,
            ["core", "shell_a", "shell_b", "base"])
cold_nodes = [int(n) for n in base.boundary["bottom"]]
problem = AffineSteadyHeat(mesh, thermal_conductivity={"core": (0.1, 1.0),
                                                       ("shell_a", "shell_b"): (1.0, 10.0),
                                                       "base": 150.0},
                           prescribed_temperature={node: 300.0 for node in cold_nodes},
                           heat_source_density={"core": 1e6, "shell_a": 0.0, "shell_b": 0.0, "base": 0.0})
training = [[core, shell] for core in np.geomspace(0.1, 1.0, 8) for shell in np.geomspace(1.0, 10.0, 8)]
model = reduce_steady_heat(problem, training, method="greedy", relative_tolerance=1e-5, iteration_limit=60)
solution = model.solve(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})
solution.temperature             # (N,) K, 전체 결과와 같은 노드 순서
solution.relative_error_bound    # X 노름 상대 오차의 한계
check = model.check(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})
check.relative_error, check.effectivity   # 전체 풀이를 한계와 나란히
problem.solve(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})    # 공개 전체 풀이. 그 결과를 그대로 돌려준다
```

## 입력

- `mesh`: `regions`와 `region_names`를 가진 평면 `Mesh` 또는 `Mesh3D`.
- `thermal_conductivity`: 영역마다, 또는 한 값을 함께 쓰는 영역 튜플마다 항목 하나. 값이 W/(m K)
  단위의 `(lower, upper)` 쌍(0 < lower ≤ upper)이면 그 항목은 파라미터이고, 숫자면 고정값이다.
  파라미터는 하나 이상 있어야 한다.
- `prescribed_temperature`: {노드: K}. 공개 풀이와 규칙이 같다(3D는 바깥 노드만 받는다).
- `heat_source_density`: 없음, 스칼라, 또는 영역별 값(W/m³).
- `training`: 전도도 표들, 또는 `problem.parameter_keys` 순서의 (M, Q) 배열. 모두 범위 안이어야 한다.
- `method="greedy"`: 약한 greedy. 빈 기저에서 시작해, 훈련 표 가운데 상대 오차 한계가 가장 큰 표의
  전체 해를 하나씩 더한다. 그 한계가 `relative_tolerance` 이하가 되거나, 기저가 `iteration_limit`
  개가 되거나, 새 해가 이미 기저 안에 있으면 멈춘다. `greedy_bounds`는 매번 더하기 전의 최대 한계와
  마지막 값을, `greedy_parameters`는 고른 표를 담는다.
- `method="pod"`: 훈련 표를 모두 풀고, 특잇값이 최댓값의 `relative_tolerance`배보다 큰 X-직교정규
  POD 모드를 최대 `iteration_limit`개 남긴다. 모드는 스냅숏의 X-직교정규 QR(Gram–Schmidt 두 번 적용,
  앞선 스냅숏들이 펼치는 공간 밖에 X 노름의 1e-10 미만만 남는 스냅숏은 열을 더하지 않음)과 그 R의 SVD로
  구한다. `singular_values`에는 그 QR의 열마다 값이 하나씩 있다. 반올림이 최댓값의 ε 배 수준이므로,
  허용치 위에서 남기는 모드 수가 플랫폼의 BLAS·LAPACK에 따라 달라지지 않는다.
- `solve`와 `check`는 표 하나를 받는다. 파라미터 키의 매핑이나 (Q,) 수열로 주며, 범위 밖 값은
  거부한다.

이 버전에서 받지 않는 것: `inward_heat_flux`, `convection`, `radiation`, `natural_convection`,
`enclosure_radiation`, `thermal_contact_conductance`, `motion`, 축대칭 `coordinate_system`(각각
이름을 밝힌 ValueError로 거부), 전도도 모델 k(T), 콜백, JAX·PyTorch 값, 2차 요소, 모델 파일 저장.

## 방법

강성은 파라미터에 아핀이다: K(μ) = K₀ + Σ μ_q K_q. K_q는 항목 q의 영역에만 단위 전도도를 둔 P1
강성이고, K₀는 고정 영역의 강성이다. 둘 다 `assemble_stiffness`(평면)나 `assemble_stiffness_3d`로
조립한다. 평면 하중은 `assemble_load`로 만든다. 3D 하중은 사면체마다 열원의 V/4를 네 꼭짓점에
나눠 주며, 열원이 상수면 정확하다. 지정 온도는 우변으로 옮기므로 우변도 μ에 아핀이다.

오차는 자유 노드의 X 노름 ‖v‖_X = (vᵀ X v)^½로 잰다. X = K_ff(μ_ref)이고, μ_ref는 각 파라미터
범위의 기하 평균이다. K_q가 모두 양의 준정부호이므로 α(μ) = min_q μ_q / μ_ref,q(고정 영역이 있으면
최솟값에 1 포함)는 강제성 상수의 정확한 하한이다(min-theta 하한). 같은 식에서 min을 max로 바꾼
γ(μ)는 연속성의 상한이다. 한계는 Δ(μ) = ‖r(μ)‖_X′ / α(μ) ≥ ‖T_h(μ) − T_N(μ)‖_X이고, 효율
Δ/‖e‖_X는 [1, γ/α] 안에 든다. `relative_error_bound`는 Δ / ‖T_N‖_X이다.

잔차 쌍대 노름은 아핀 항 각각의 Riesz 표현자를 오프라인에서 X-직교정규화해(X의 희소 분해 한 번)
구한다. 온라인에서는 작은 행렬–벡터 곱의 유클리드 노름이다. 그래서 반올림의 제곱근이 아니라
반올림 수준의 상대 정확도를 낸다.

기저는 X-직교정규이며 Gram–Schmidt를 두 번 적용해 만든다. 온라인 비용은 축소계 조립 O(Q N²),
N × N 밀집 풀이, 한계 계산 O(Q² N²)로, 메시와 무관하다. `check`는 조립한 아핀 계를 직접 풀어 실제
상대 오차, 한계, 효율, 가장 큰 노드 차이를 돌려준다.

## 검증

판정 기준은 구현 전에 정했다. 아래 결과는 Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1에서 얻었다.
시험은 `tests/galerkin/test_reduced_basis.py`와
`tests/galerkin/test_crosscheck_pymor_reduced_basis.py`이다. `OPENPHYSICS_REDUCED_BASIS_FULL=1`일
때만 도는 행은 그렇게 적었다.

| | 사례와 기준 | 결과 |
|---|---|---|
| R1 | thermal block: 2 × 2 영역, k ∈ [0.1, 1]⁴, 경계 T = 0, Q = 1, 64 × 64 메시. 훈련 500(시드 0), 시험 200(시드 1, 겹침 없음). greedy 1e-5에서 N ≤ 60, 시험 최대 상대 X 오차 ≤ 1e-4, 그리고 N = 1일 때의 1e-3배 이하 | N = 20, 3.8e-7, N = 1에서 8.4e-1. 통과 |
| R1 (FULL) | N = 1…20의 감소 곡선, greedy와 나란한 POD, 32²·64²·128² 메시의 N(보고만) | 아래 |
| R2 | 한계: 오차 ≥ 1e-8인 모든 점에서 효율이 1e-6 여유로 [1, γ/α] 안. R1의 N = 1과 최종 N, 3D R4의 모든 N, R1의 모든 N(FULL)에서 확인 | 위반 없음 |
| R3a | 아핀 계 대 공개 `solve_steady_heat`(thermal block, 표 20개)와 `solve_steady_heat_3d`(영역 셋인 상자, 8³ 칸, 표 20개): max \|T\|의 1e-12 이하 | 평면 9.8e-14, 3D 6.2e-14. 통과 |
| R3b | 자유 공간 전체를 덮는 기저(16 × 16 thermal block, 단위 벡터 225개): 공개 풀이 대비 max \|T\|의 1e-10 이하, 상대 한계 1e-6 이하 | 5.0e-15, 한계 2.7e-12. 통과 |
| R4 | 세 층 직렬 전도(0.3, 0.5, 0.2 m, k ∈ [0.1, 10]³, 양끝 300 K·400 K, P1에서 정확), 평면과 3D: greedy 1e-9가 N ≤ 3에서 멈추고, 시험 표 50개에서 모든 노드가 해석해와 1e-9 × 100 K 이내 | 둘 다 N = 3. 평면 3.8e-11 K, 3D 2.3e-11 K. 통과 |
| R5 | pyMOR 2026.2.0(BSD-2-Clause AND BSD-3-Clause). R1 연산자로 별도 프로세스에서 만든 저장값. (a) 최댓값의 1e-6 이상인 POD 특잇값이 1e-8 이내 일치. (b) 같은 기저에서 축소 해 1e-10, 한계 1e-6 이내. (c) pyMOR 자체 greedy의 N이 ±3 이내, 그 시험 오차 ≤ 1e-4 | (a) **등록 기준 미달**: 5.1e-6(아래). (b) 1.4e-15, 1.2e-7. 통과. (c) N 20 대 20, 1.8e-7. 통과 |
| R6 (FULL) | 온라인 속도: 3D 상자 30³ 칸(노드 29,791), 2 × 2 × 1 영역, k ∈ [0.1, 1]⁴, z = 0에서 T = 0, Q = 1. 표 200개로 greedy 1e-5. 공개 전체 풀이 5회 중앙값 ÷ 온라인 풀이 50회 중앙값 ≥ 10 | N = 36. 전체 0.93 s, 온라인 0.28 ms, 비 3.3e3. 통과. 오프라인 226 s. 기계: Intel Xeon @ 2.30 GHz, CPU 4개, Linux. OpenBLAS(SciPy 휠) 기본 4스레드, 스레드 환경 변수 없음. 다른 기계·OS는 재지 않았다 |

R5a 자세히: 최댓값의 1.9e-4 이상인 특잇값 16개는 pyMOR와 6.3e-10 이내로 같다. 최댓값의 3.2e-6–6.0e-6인
네 개는 9.1e-7–5.1e-6만큼 다르다. pyMOR는 스냅숏의 X Gram 행렬로 POD를 구하는데(method of snapshots),
그 반올림이 특잇값 σ_i를 상대 ε (σ₁/σ_i)² 정도 움직인다. σ_i = 1e-5 σ₁이면 2e-6이다. 제품도 2026-12-16까지
같은 방법을 썼다. 지금은 입력 절에 적은 QR을 쓰며, 여기 적은 정밀도에서 차이가 그대로이므로 이 차이는
pyMOR 쪽 반올림이다. 등록 기준은 단언하지
않는다. 시험은 그 값을 출력하고, 사후(post hoc)로 최댓값의 1e-4 이상인 값만 1e-8 이내로 단언한다.

`OPENPHYSICS_REDUCED_BASIS_FULL=1`의 R1: greedy 기저의 시험 최대 오차는 N = 1의 8.4e-1에서 5.2e-2(N = 9),
8.9e-4(N = 14), 5.3e-5(N = 16)를 거쳐 N = 20에서 3.8e-7로 줄었다. 같은 훈련 해 500개의 POD는 같은 크기에서
7.0e-1, 2.8e-2, 1.2e-3, 2.0e-5, 1.3e-7이다. greedy는 32 × 32, 64 × 64, 128 × 128 메시 모두에서 N = 20에서
멈췄다. R2는 (표, N) 3,998점을 확인했고, 효율은 1.05에서 0.95 γ/α 사이였다. 64 × 64 메시의 오프라인 시간은
0.53 s였다.

pyMOR 저장 기록은 `tests/galerkin/reference_values/pymor/thermal_block_reduced_basis.json`이다. 생성기는
별도 환경에서 pyMOR를 돌렸으며 비공개 연구 저장소에 있다. pyMOR greedy는 절대 추정량으로 멈추므로,
생성기는 상대 허용치 1e-5를 atol = 1e-5 × (훈련 집합에서 가장 작은 ‖T_h‖_X)로 옮겼다. 이렇게 하면 모든
상대 한계가 1e-5 이하가 되는 충분조건이 된다. 기록은 이를 `not_matched`에 적어 둔다.

## 한계

- 이산화 오차는 한계에 들지 않는다. 축소 모델은 주어진 메시의 P1 해를 근사하며, 그 해의 정확도는
  [정상 2D 열](thermal_steady2d.md)과 [정상 3D 열](thermal3d.md) 같은 열 문서가 다룬다.
- 한계는 파라미터 범위 안에서 성립하고, 범위 밖 값은 거부한다. 훈련 표는 나중에 풀 범위를 덮어야 한다.
  훈련 집합 밖에서 greedy가 보장하는 것은 없고 한계만 남는다.
- 오프라인 단계는 직접 풀이(SciPy SuperLU)를 greedy면 기저 열마다, POD면 훈련 표마다 한 번 한다.
  3D 메시에서는 이것이 오프라인 비용을 정한다.
- Linux에서만 확인했다. macOS와 Windows는 돌리지 않았다.
