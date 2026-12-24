# 균열 끝 J 적분과 응력 확대 계수 (2D)

[English original](../../../../../packages/galerkin/fracture2d.md)

`galerkin.fracture.crack_tip_integrals`는 [2D 탄성](elasticity2d.md) 결과를 균열 끝에서 후처리합니다. 적분 고리마다 다음을 돌려줍니다.

- J 적분(N/m)
- 응력 확대 계수 K_I(열림)과 K_II(미끄럼). 단위는 N/m^(3/2)이며 Pa·m^(1/2)와 같습니다.
- 둘로 구한 에너지 해방률 (K_I^2 + K_II^2) / E'

하위 모듈은 명시적으로 불러옵니다.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(2.0, 2.0, 40, 40)
nodes, triangles = grid.nodes - 1.0, grid.triangles.copy()
slit = np.flatnonzero((np.abs(nodes[:, 1]) < 1e-12) & (nodes[:, 0] < -1e-12))     # 균열: y = 0 위의 x < 0
copy = np.arange(len(nodes))
copy[slit] = len(nodes) + np.arange(len(slit))                                    # 아래 면에 따로 절점을 줌
below = nodes[triangles].mean(axis=1)[:, 1] < 0
triangles[below] = copy[triangles[below]]
nodes = np.vstack([nodes, nodes[slit] - [0.0, 1e-9]])
edges = {side: grid.boundary_edges[side] for side in ("bottom", "top")}
mesh = Mesh(nodes, triangles, {side: np.unique(e) for side, e in edges.items()}, edges, grid.regions, grid.region_names)

right = int(np.argmin(np.hypot(*(nodes - [1.0, 0.0]).T)))
upper = int(np.argmin(np.hypot(*(nodes - [1.0, 1.0]).T)))
supports = {(right, 0): 0.0, (right, 1): 0.0, (upper, 0): 0.0}                    # 강체 운동만 막음
loads = {"top": (0.0, 1e6), "bottom": (0.0, -1e6)}
result = solve_elasticity(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
                          prescribed_displacement=supports, traction=loads)
tip = crack_tip_integrals(result, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                          youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
                          integration_annulus_radii=[(0.2, 0.6)], traction=loads)
tip.j_integral, tip.opening_stress_intensity_factor, tip.sliding_stress_intensity_factor
```

## 메시 안의 균열

균열은 메시의 일부입니다. 두 균열면은 경계 변이고, 두 면의 절점은 서로 다릅니다. galerkin의 2D 메시 검사는 겹친 절점을 거부하므로, 겹친 절점으로 만든 슬릿은 풀기 전에 거부됩니다. **노치로 주십시오:** 한쪽 면의 절점을 다른 면에서 작은 거리 δ만큼 옮깁니다. 두 면은 공유하는 끝 절점에서 만납니다.

- 아래 검증은 δ = 물체 크기의 1e-9를 씁니다.
- 끝 뒤의 균열선에서 끝 요소 크기의 1e-6 안에 있는 경계 변을 균열면으로 봅니다.
- 메시 검사가 슬릿을 받도록 바꾸는 일은 여기서 하지 않은 별도 변경입니다.

## 식

균열 끝 좌표(x1은 `crack_direction` 방향, x2는 그 왼쪽)에서 가중치 q를 씁니다. q는 r_in 안에서 1, r_out 밖에서 0, 그 사이에서 선형이고, 절점값의 P1 보간입니다.

    J   = 삼각형 합 넓이 * (sigma_ij du_i/dx1 - W delta_1j) dq/dxj,   W = sigma : epsilon / 2
    I_m = (sigma_ij du^aux_i/dx1 + sigma^aux_ij du_i/dx1 - sigma : epsilon^aux delta_1j) dq/dxj 의 적분
    K_I = E' I_1 / 2,  K_II = E' I_2 / 2,  E' = E(평면 응력) 또는 E / (1 - nu^2)(평면 변형률)

- 보조장은 단위 K_I과 단위 K_II의 Williams 균열 끝 장입니다. κ = 3 − 4ν(평면 변형률) 또는 (3 − ν)/(1 + ν)(평면 응력)입니다.
- P1 삼각형에서 응력, 변형률, 변위 기울기는 상수이고 q의 기울기도 상수입니다. **그래서 삼각형마다 한 점으로 J가 정확히 적분됩니다.**
- 보조장은 dq/dx가 0이 아닌 곳(r_in ≤ r ≤ r_out)에서 매끄럽고, Dunavant 7점 5차 규칙으로 적분합니다.

## 확인하는 것(`ValueError`로 거부)

- `position`은 메시 절점이어야 하고, `crack_direction`은 단위 벡터(1e-12까지)여야 합니다.
- r_in은 끝에 붙은 삼각형의 가장 긴 변보다 커야 하고, r_out은 r_in보다 커야 합니다.
- 고리는 균열면에서만 경계에 닿을 수 있습니다. 끝 뒤에서 두 면이 모두 r_out까지 이어져야 합니다.
- 물성: r_out 안에 절점이 있는 모든 삼각형에서, 결과의 응력이 주어진 E, ν, 평면 상태와 변형률의 곱과 그곳 최대 응력의 1e-9 안에서 같아야 합니다. J의 경로 독립에 필요한 조건이며, 다음을 거부합니다.
  - 다른 물성의 영역(E가 1e-6만 달라도)
  - 다른 평면 상태로 푼 결과
  
  영역 수는 세지 않습니다. 노치 메시는 흔히 한 물성의 두 영역이기 때문입니다.
- 하중: 하중 정의를 `solve_elasticity`와 같은 꼴의 `body_force_density`, `traction`으로 주면, r_out 안 삼각형의 0이 아닌 체적력이나 r_out 안 균열면의 0이 아닌 견인력을 거부합니다. 둘 다 주지 않으면 결과에 `loads_checked=False`로 적힙니다.

문자열 물리량, JAX·PyTorch 값, 3D 메시는 `TypeError`입니다.

## 열변형

`result`로 [`solve_thermoelasticity`](thermoelastic_tutorial.md) 결과도 받으며, 다른 인자는 필요 없습니다. 온도 상승 θ = T − T_ref(스냅숏의 절점값)와 α는 결과에서 읽습니다. `youngs_modulus`, `poisson_ratio`, `plane`은 결과의 것과 같아야 하고, 영역 표는 거부합니다. J와 상호 적분에 각각 열항이 더해집니다.

    J = ∫ (σ_ij ∂u_i/∂x1 − W δ_1j) ∂q/∂x_j dA + ∫ α σ_kk ∂θ/∂x1 q dA,   W = ½ σ_ij ε^m_ij,  ε^m = ε − α θ δ_ij
    I = ∫ (σ_ij ∂u^aux_i/∂x1 + σ^aux_ij ∂u_i/∂x1 − σ_kl ε^aux_kl δ_1j) ∂q/∂x_j dA + ∫ α σ^aux_kk ∂θ/∂x1 q dA

- 열항에는 ∂q/∂x가 아니라 q 자체가 곱해집니다. 그래서 ∂q/∂x ≠ 0인 고리만이 아니라 끝에 붙은 삼각형까지 포함한 원판 r < r_out 전체(q > 0인 절점이 있는 모든 삼각형)에서 적분합니다. 고리에서만 적분하면 J가 경로에 따라 달라집니다.
- r_in 안에서 보조장 대각합 σ^aux_kk는 r^(−1/2)처럼 커집니다. 그곳에서 7점 규칙의 적분은 근사이며, 검증이 재는 이산화 오차에 포함됩니다.
- σ_kk는 3D 대각합입니다. 평면 변형률에서는 σ_zz와 W의 zz 항이 들어갑니다.
- 응력이 삼각형 안에서 선형이므로 모든 항을 Dunavant 7점에서 계산합니다.
- 재료 검사는 응력 = D (ε − ε^th)로 바뀝니다.
- 유도는 모듈 docstring에 있습니다: J 피적분 함수의 발산, 그리고 검증에 쓴 균일 열유속 속 단열 균열의 닫힌 꼴 K_II = −√π E α q0 a^(3/2) / (4k)(평면 변형률은 1 − ν로 나눔).

열 경로 자체의 한계:
- 아래 면이 균열선에서 δ 떨어진 노치 메시에서는 균일 온도 변화(자유 팽창: 면내 응력은 없고, 평면 변형률에서는 σ_zz = −E α θ)도 0을 주지 않습니다. 검증용 원판(h = R/32와 R/64)에서 잰 값입니다.
  - 평면 변형률의 J: 에너지 밀도의 zz 항 W = ½ E (α θ)²에 끝에서 아래 면 첫 조각의 기울기를 곱한 J = W δ입니다. E′ (α θ)² R의 ½(1 − ν²) δ/R이고, ν = 0.3에서 0.455 δ/R입니다. 평면 응력의 J는 반올림 크기입니다.
  - K_II: 노치 면에 걸리는 보조장 견인력과 자유 팽창 변위 기울기의 곱으로, E′ α |θ| √R의 0.65 δ/R(평면 응력)에서 0.85 δ/R(평면 변형률)입니다. K_I은 반올림 크기입니다.
  - 둘 다 δ에 비례하며, δ = 1e-9 R에서는 그 크기의 1e-9보다 작습니다.
- 두 하중의 K가 부분적으로 상쇄되는 경우 J와 (K_I² + K_II²)/E′의 차이가 몇 퍼센트가 될 수 있습니다. 작은 J에 대한 상대값이기 때문입니다.

## 메시가 충분히 촘촘한가

`crack_tip_error_estimate(result, mesh, position=..., crack_direction=..., youngs_modulus=..., poisson_ratio=..., plane=...,
integration_annulus_radii=..., prescribed_displacement=supports)`는 메시 때문에 K_I과 K_II가 얼마나 틀렸는지 어림합니다. (고리 수, 2) 모양의
배열 둘을 N/m^(3/2)로 돌려주며, 열은 K_I과 K_II입니다.

- K는 변위의 선형 범함수입니다. 그래서 K의 오차는 두 오차의 에너지 곱입니다. 하나는 풀이의 오차, 다른 하나는 그 범함수를 하중으로 준 풀이의
  오차입니다. 둘 다 응력의 절점 평균에서 응력을 뺀 것으로 잡습니다.
- 첫 배열 `sums`는 모든 삼각형의 곱을 더한 값입니다. 부호는 정확한 값에서 계산한 값을 뺀 것과 같습니다.
- 둘째 배열 `sizes`는 그 절댓값을 더한 값입니다. `sums`의 여러 배이면 오차의 몫끼리 지워지는 것이고, `sums`가 말해 주는 것이 적습니다.
- 지표이지 상한이 아닙니다. [`edge_crack` 문서](../simcase/mechanics2d.md#균열에-비해-성긴-격자)의 모서리 균열에서 K_I의 오차는 하중 아홉 가지의
  224개 가운데 80 %에서 `sums`의 1.4–2.2배였고, 하중이 서로 지워지거나 비스듬한 검토의 141개 가운데 90 %에서는 0.55–3.6배였습니다. 그 문서는 1.5 |`sums`| + 0.4 `sizes`로 경고합니다.
- 몸 전체의 강성을 한 번 더 분해합니다. 몸 전체가 한 재료이고 열변형이 없어야 합니다.

## 한계

- 2D, P1, 작은 변형, 끝 둘레의 균질 등방 선형 탄성, 고리 안의 곧은 균열입니다.
- 계면(이종 재료) 균열, 곧 박리의 경우는 다루지 않습니다.
- 여기에는 균열 진전이 없습니다. [crack_growth](crack_growth.md)가 K 표를 받습니다.
- 2D 전용입니다. 3D 균열 앞면은 [fracture3d](fracture3d.md)를 쓰십시오.
- 준균일 메시에서 J와 K는 h에 대해 1차로 수렴합니다. 균열 끝 특이점이 어느 요소 차수든 제한합니다. 1/4점 요소나 보강 요소는 제공하지 않습니다.

## 검증

판정 기준은 결과 전인 2026-12-08에 정했습니다.

- **수정 경계층:** 반지름 R인 원판에 θ = π를 따라 노치를 두고, 바깥 절점에 모드 I, II, 혼합의 Williams 변위를 주었습니다. 평면 변형률과 평면 응력 모두입니다.
  - h = R/128, 고리 (0.2 R, 0.6 R)에서:
    - J, K_I, K_II가 정확해와 1 % 안
    - 혼합 모드의 위상각이 0.5° 안
    - 가짜 모드가 다른 모드의 1 % 안
  - 고리 셋이 서로 1 % 안
  - J와 (K_I^2 + K_II^2)/E'의 차가 1e-2 안
  - R/64와 R/128 사이 J 오차의 관측 차수가 [0.75, 1.35]
- **비교:** 중앙 균열 판을 Tada–Paris–Irwin 핸드북 식과 견줍니다(보고만). 같은 메시에서 저장된 scikit-fem 값과 하는 맹검 비교도 시험 모음에서 돌립니다(아래 참고).

`tests/galerkin/test_fracture2d.py`는 전체 실행마다 R/128 판정을 돌립니다(`slow` 표시, 한 스레드에서 약 70초). 매 실행에서 다음을 확인합니다.
- 보조장이 구성 법칙을 따르는지
- 적분 규칙
- 거부
- 두 프로세스가 같은 바이트를 주는지

R/128에서 J, K_I, K_II는 정확해와 0.39 % 안, 혼합 모드의 위상각은 0.002° 안, 가짜 모드는 다른 모드의 1.2e-5 이하, 고리 셋은 서로 2.5e-6 안, J와 (K_I^2 + K_II^2)/E'의 차는 모든 메시에서 6.3e-4 안, J 오차의 관측 차수는 1.06(평면 변형률과 평면 응력)입니다. `tests/galerkin/test_crosscheck_skfem_fracture2d.py`는 J, K_I, K_II를 저장된 scikit-fem 값(독립 P1 풀이와 자체 적분, 시험은 scikit-fem을 불러오지 않음)과 같은 메시에서 비교합니다. 메시는 meshine `candidate_order="canonical"`로 다시 만들고 먼저 SHA-256으로 확인합니다. 기준은 비교 전에 정한 1e-10입니다. 일치는 2.4e-13입니다(2026-12-13, Linux x86_64에서 numpy의 AVX-512, AVX2, 기본 커널 모두 같음. macOS와 Windows는 측정하지 않았고, 메시가 다르게 나오는 플랫폼은 해시 확인에서 실패합니다). 첫 비교(2026-12-08, 1.04e-12)는 meshine의 이전 후보 순서로 만든 메시를 썼는데, 그 메시가 CPU의 SIMD 수준에 따라 달라 시험 모음에서 돌릴 수 없었습니다. 저장값은 관리자 승인 뒤 canonical 메시에서 다시 생성했고 기준은 그대로입니다. 위 기준은 모두 충족했습니다.

열 경로의 판정 기준은 결과 전인 2026-12-08에 정했고, `tests/galerkin/test_fracture2d_thermal.py`가 확인합니다. 충족:
- 균일 열유속 속 단열 균열, h_tip = a/128: K_II가 닫힌 꼴과 0.33 % 안(기준 3 %), 가짜 K_I은 K_II의 2e-6 미만
- a/64와 a/128 사이 K_II 오차의 관측 차수: 0.80(평면 변형률), 0.78(평면 응력), 구간 [0.6, 1.4]
- a/64에서 고리 셋이 서로 1.03e-3 안(기준 1 %)
- 열 하중 더하기 전단 하중에서 K의 선형성 1e-10
- 열항의 부호 뒤집기, 두 배, 누락을 각각 검출

미달(단언하지 않고 보고만 함):
- 노치 메시의 자유 팽창이 J와 K에 척도의 4.6e-10에서 8.5e-10을 줍니다. 등록 기준은 1e-10입니다(노치 면의 어긋남, 열 경로의 한계 참고).
- K_II가 부분적으로 상쇄되는 열 더하기 전단 하중에서 평면 변형률의 J와 (K_I² + K_II²)/E′ 차이가 2.4e-2로, 등록 기준 2e-2를 넘습니다.

두 번째 등록도 결과 전에 정했고 `tests/galerkin/test_fracture2d_thermal_retry.py`가 확인합니다. 위의 두 미달 항목을 대신하지 않습니다.
- 슬릿 극한(충족): 노치 폭 1e-9, 1e-10, 1e-11 R의 자유 팽창을 최소제곱으로 폭 0에 외삽하면 J와 K가 척도의 2.84e-12 이하로, 기준 1e-10 안입니다.
- 더해지는 하중(미달): 전단을 뒤집어 열과 전단의 K_II가 더해지게 하면 J와 (K_I² + K_II²)/E′ 차이가 2.51e-3(평면 변형률), 3.92e-3(평면 응력)으로 2e-2 안이지만, 평면 변형률에서 열항을 두 배로 하면 9.47e-3에 그쳐 2e-2를 넘지 않으므로 이 검사로는 그 오류를 검출하지 못합니다.

이 검사가 그 오류를 보지 못하는 까닭(결과 뒤에 잰 것): 평면 변형률의 더해지는 하중에서 열항을 두 배로 하면 J는 올바른 J의 0.620배만큼, (K_I² + K_II²)/E′는 0.633배만큼 함께 커져 둘의 차이가 거의 변하지 않습니다. 같은 오류는 첫 등록의 검사가 검출합니다. 그 검사에서 K_II는 닫힌 꼴과 66 % 어긋나고(기준 3 %), 고리 사이의 차이는 49 %입니다(기준 1 %).

## 플랫폼 한계

보고 전용 플랫폼 실행 49446883313에서 기록했습니다. 시험은 바꾸지 않았으므로 macOS와 Windows에서는 보고 전용 실행에서 실패로 남습니다.
`tests/galerkin/test_crosscheck_skfem_fracture2d.py::test_stored_skfem_crack_tip_integrals`는 먼저 원판 메시가 저장한 scikit-fem
적분을 계산한 메시와 같은지 확인합니다. macOS-15의 원판 메시는 절점 25,174개, Windows-2022는 25,075개로 Linux의 25,083개와 다르고 삼각형과
영역 태그도 달라서, 적분을 비교하기 전에 메시 확인에서 실패합니다.
