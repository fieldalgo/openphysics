# 주기 단위 셀: 유효 전도도와 평면 강성

[English](../../../../../packages/galerkin/homogenization.md) | **한국어**

[galerkin 개요](overview.md)

`galerkin.homogenization`은 P1 삼각형(평면 강성) 또는 P1 사면체(3D 강성 전체)로 메시한 단위 셀 하나에서 주기 미세 구조의
유효(균질화) 열전도도 텐서와 유효 강성을 계산합니다. 적층, 단면의 섬유·비아 배열, 충전 복합체 등에 씁니다. NumPy 값만 받고 의존은 numpy·scipy뿐입니다.

```python
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, mirror_quarter_cell
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(0.5, 0.5, 16, 16)           # 셀의 1/4. 개재물은 셀 가운데의 정사각형
inclusion = (grid.nodes[grid.triangles].mean(axis=1) > 0.25).all(axis=1)
quarter_mesh = Mesh(grid.nodes, grid.triangles, grid.boundary, grid.boundary_edges,
                    inclusion.astype(int), ["matrix", "inclusion"])
cell = mirror_quarter_cell(quarter_mesh)          # 왼쪽 아래 4분의 1 셀의 아무 메시(예: meshine)
k = homogenize_conductivity(cell, thermal_conductivity={"matrix": 0.3, "inclusion": 400.0})
k.thermal_conductivity                            # (2, 2) W/(m K): 평균 열유속 = -K 평균 기울기
c = homogenize_elasticity(cell, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                          poisson_ratio={"matrix": 0.35, "inclusion": 0.22}, plane="strain")
c.elasticity_tensor                               # (3, 3) Pa, [eps_xx, eps_yy, gamma_xy]
```

## 계약

**셀과 메시.** 셀은 메시 노드의 축 정렬 경계 상자이고 삼각형이 이를 채워야 합니다(빈 곳은 거부; 작은 전도도나 강성을
주십시오). `periodic_node_map(mesh)`는 오른쪽 변의 노드를 같은 y의 왼쪽 변 노드에, 위 변 노드를 같은 x의 아래 변 노드에,
네 꼭짓점을 왼쪽 아래 꼭짓점에 묶습니다. 맞은편 변의 노드가 상자 대각선의 1e-9 안에서 짝을 이루지 않으면 짝 없는 노드 수와
최대 거리를 적은 `ValueError`를 냅니다. 구조 격자(`rectangle_mesh`, `layered_rectangle_mesh`)는 그대로 맞습니다. 일반 메셔는
`mirror_quarter_cell(mesh)`로 왼쪽 아래 4분의 1 메시를 오른쪽·위 변에 대해 반사해 쓰면 노드가 짝을 이루고 영역과 영역 이름이
유지됩니다(두 거울 선에 대칭인 미세 구조용). 그 밖의 2D 셀에는
[`meshine.generate(periodic=...)`](../meshine/overview.md#짝을-맞춘-변)이 마주 보는 변에 같은 절점을 둡니다.

**열.** 거시 기울기 G에서 온도는 G·x + χ(χ 주기), 모든 주기 v에 대해 ∫ k (G + ∇χ)·∇v = 0. 단위 기울기마다 한 번 풀어
K_ij = (x_i + χ_i)ᵀA(x_j + χ_j)/|Y|(A는 P1 강성). `thermal_conductivity`는 스칼라나 대칭 양의 정부호 (2, 2) 텐서
(W/(m K)) 또는 영역 이름별 그 값입니다. 결과는 `thermal_conductivity` (2, 2), `temperature` (2, N) K — x·y 방향 1 K/m
기울기의 요동 χ, 넓이 가중 평균 0 — 와 `heat_flux` (2, T, 2) W/m²(원소 플럭스 −k(G + ∇χ), 넓이 평균이 −K G)입니다.

**탄성.** u = E·x + ũ(ũ 주기), 단위 거시 변형률 ε_xx = 1, ε_yy = 1, γ_xy = 1(`galerkin.elasticity.constitutive_matrix`의
Voigt 순서); C_IJ = U_IᵀAU_J/|Y|라 평균 응력은 C E. `youngs_modulus`·`poisson_ratio`는 스칼라 또는 영역 사상(영역마다 등방),
`plane`은 "strain" 또는 "stress". 결과는 `elasticity_tensor` (3, 3), `displacement` (3, N, 2) m(요동, 성분별 평균 0),
`stress` (3, T, 3) Pa(넓이 평균이 C의 열)입니다.

상수(강체 이동) 모드를 없애려고 노드 하나를 고정한 뒤 요동을 평균 0으로 옮깁니다. 축소 계 PᵀAP(P는 묶기 행렬)를 희소 LU로
한 번 분해해 모든 하중을 풉니다. 원시(온도·변위) 정식화이므로 주어진 형상에서 텐서는 정확값 이상입니다(에너지 오차가 양수).

**위치.** 거시 장은 셀의 아래 모서리에서 재므로 셀의 위치는 결과에 들어가지 않습니다. (절대 좌표를 쓰던 이전에는 원점에서 100 mm 떨어져 그린 10 µm 셀이 자릿수를 잃어 열전도도가 6.5e-4까지 틀렸습니다.) 정확히 옮긴 메시는 1e-12 안에서 같은 텐서와 장을 줍니다. 원점에서 멀면 좌표 자체가 반올림되며, 100 mm에서는 이런 셀의 텐서에 4e-12까지, 1 m에서는 2.4e-11까지 남았습니다. 그래서 십진 좌표를 쓰는 셀의 시험은 1e-10까지 허용하고, 정확히 옮긴 셀만 1e-12로 봅니다.

**3차원.** P1 사면체 `Mesh3D`는 상자 셀입니다. x1·y1·z1 면을 x0·y0·z0에, 모서리와 꼭짓점을 합성으로 아래 꼭짓점에 묶고,
`mirror_octant_cell`은 아래 8분의 1 메시를 위쪽 세 면에 대해 반사합니다. `homogenize_conductivity`는 (3, 3) 텐서(영역마다 스칼라
또는 (3, 3) 전도도), `homogenize_elasticity`(`plane` 없이; 3D 셀은 거부)는 `ElasticityHomogenization3DResult`를 돌려줍니다:
`elasticity_tensor` (6, 6) Pa, Voigt [ε_xx, ε_yy, ε_zz, γ_yz, γ_xz, γ_xy](공학 전단), `displacement` (6, N, 3) m, `stress`
(6, T, 6) Pa(같은 순서). 선형 풀이는 희소 직접 LU이고 비용이 빨리 늡니다: 32³ 정육면체 셀(노드 35 937, 탄성 미지수 107 811)은
1 스레드에서 약 21분·6 GB, 24³는 약 3분.

**열팽창(3D 셀).** `homogenize_thermal_expansion`은 평균 응력이 없는 셀이 1 K마다 자유롭게 늘어나는 변형률을 줍니다. 지역마다 두 탄성
상수와 `linear_expansion_coefficient`(1/K) 하나를 받습니다.

```python
from galerkin.homogenization import homogenize_thermal_expansion, mirror_octant_cell
cell = mirror_octant_cell(octant_mesh)
r = homogenize_thermal_expansion(cell, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                                 poisson_ratio={"matrix": 0.35, "inclusion": 0.22},
                                 linear_expansion_coefficient={"matrix": 60e-6, "inclusion": 5e-6})
r.linear_expansion_coefficient                    # (6,) 1/K, [xx, yy, zz, yz, xz, xy], 공학 전단
r.elasticity_tensor                               # (6, 6) Pa, homogenize_elasticity와 비트까지 같음
```

요소마다 β = (3λ + 2μ)α라 하면, 평균 변형률을 0으로 잡고 1 K 데운 셀의 평균 응력은 −Γ이고 Γ_I = ⟨β tr ε_I⟩(ε_I는 단위 변형률 해),
팽창은 C⁻¹Γ입니다. 같은 분해로 열 하중을 한 번 더 풀어 `displacement`(N, 3) m(자유 변형률에 대한 주기 요동)와 `stress`(T, 6)
Pa(1 K 데운 셀의 미세 응력, 평균 0)를 줍니다. 계수는 상수이고 지역의 α는 음수나 0이어도 됩니다.
`homogenize_elasticity_and_expansion`은 같은 인수를 받아 `homogenize_elasticity`와 `homogenize_thermal_expansion`의 결과를 한 번의 분해로
함께 줍니다. 둘을 따로 부른 것과 비트까지 같습니다.

**열팽창에 쓸 메시 고르기.** 열팽창의 메시 오차는 강성의 몇 배가 될 수 있습니다. [E8](#열팽창)의 정육면체 포함체에서는 체적 탄성률
오차의 약 세 배였습니다. 한 변을 8·16·24로 나눌 때 4.4·1.5·0.78 %이고 체적 탄성률은 1.5·0.50·0.26 %입니다(n = 24는 E8 판정 뒤에
돌림). 직접 만든 셀에서도 두 메시를 비교하십시오. [단위 셀 튜토리얼](unit_cell_tutorial.md)에 예가 있습니다.

2D 메시는 거부합니다. 평면 변형 셀의 면내 값에는 구속이 섞여 있어(한 재료이면 1 + ν배) 뒤의 평면 변형·3D 풀이에서 두 번 세게
됩니다. 단면을 요소 한 층으로 돌출해 쓰십시오.

**다루지 않는 것.** 평행사변형 등 상자 아닌 셀, 짝 없는 면, 빈 곳, 2차 요소, 강성·열팽창의 이방성 지역, 압전 균질화, 비선형 재료, 반복 풀이,
JAX·PyTorch 값.

## 검증

아래 기준은 첫 결과 전에 정했고 그 구현에서 한 번 판정했습니다. 기준값은 `refsol.homogenization`([문서](../galerkin-refsol/homogenization.md)).
시험: `tests/galerkin/test_homogenization2d.py`; 더 촘촘한 단계, 기울기, 최세 오차는 `OPENPHYSICS_HOMOGENIZATION_FULL=1`일 때.

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| H1 | 단일 재료 k = 3.7과 이방 텐서; E = 70 GPa, ν = 0.33; 구조 메시와 반사한 meshine 메시 | 텐서 오차 ≤ 1e-12, 요동 ≤ 대각선의 1e-12 | ≤ 7.9e-15 |
| H2 | 세 층 k = (1, 10, 3), (E, ν) = (1, 0.30), (10, 0.25), (3, 0.40) GPa, 비 (0.2, 0.5, 0.3): x 적층, y 적층, 45° 띠 | 오차 ≤ 1e-11 (정확: 조각별 1차 장) | ≤ 1.2e-14 |
| H3 | 체커보드 k = 1, 10; 십자 메시 n = 8–128 | 대칭 1e-12; √10 위에서 감소; 차수 2λ ± 0.15; 외삽 ≤ 2e-3 | ≤ 3.4e-15; 3.757, 3.495, 3.352, 3.271, 3.225; 차수 0.790 (2λ = 0.780); 3.4e-4 |
| H4 | 원 f = 0.2, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005 | 모든 단계에서 Hashin–Shtrikman 경계 안 | **registered, not met** (f = 0.2): h = 0.04, 0.02 (k = 10), h = 0.04–0.01 (k = 0.1)이 상대 2.5e-5–2.0e-3만큼 밖; f = 0.5와 h = 0.005에서는 충족 |
| H4b | 실행 전 2026-12-23에 등록: 원 f = 0.2, 0.3, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005 | 모든 단계에서, 메시가 실제로 담은 분율의 Hashin–Shtrikman 경계 안 | **registered, not met** (f = 0.2, k = 0.1): h = 0.04와 0.02가 위 경계를 상대 6.5e-4, 7.7e-5만큼 넘음; 나머지 24개 중 22개는 충족 |
| H5 | 같은 경우, Rayleigh 다중극 해 대비 | 최세 오차 ≤ 5e-4; 로그 기울기 [1.6, 2.4]; K_xy ≤ 1e-12 | 9.4e-6–4.3e-5; 1.98–2.00; ≤ 2.5e-14 |
| H6 | f = 0.3, 같은 μ = 1 GPa, λ = 1·10 GPa (Hill 정확 결과) | 편차 부분 ≤ 1e-11; 체적 부분 최세 ≤ 5e-4, 기울기 [1.6, 2.4] | ≤ 2.0e-13; 1.1e-5 (변형), 5.1e-6 (응력); 1.88, 1.93 |
| H7 | f = 0.3, (3 GPa, 0.35)와 (70 GPa, 0.22) | Reuss와 Voigt 사이(고윳값 ≥ −1e-12 ‖C‖) | 여유 ≥ +1.06e-2 |
| H8 | 위 전부 | 대칭 ≤ 1e-12, 평균 플럭스 = 에너지 텐서 ≤ 1e-11, 주기 잔차 ≤ 1e-12, 양의 정부호 | ≤ 8.0e-14, ≤ 2.0e-13, ≤ 1.6e-15 |
| H9 | f = 0.5, k = 10, h = 0.005 | 묶인 값이 같음; 왼쪽·오른쪽 변 순 플럭스 상쇄 1e-12 | 0; ≤ 1.5e-13 |
| H10 | 40 × 40 격자; 원 계단과 체커보드(k = 1, 10), 원 평면 변형 | scikit-fem 12.0.2 저장값(자체 주기 메시와 P1) 대비 ≤ 1e-10 | 1.9e-14, 5.1e-14, 8.7e-14 |

### 3차원

T1–T7 기준은 첫 3D 결과 전에 정했고 한 번 판정했습니다. 시험 `tests/galerkin/test_homogenization3d.py`(n = 24, 32는
`OPENPHYSICS_HOMOGENIZATION_FULL=1`, 1 스레드 약 45분).

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| T1 | 단일 재료(k = 3.7, 이방 텐서, E = 70 GPa, ν = 0.33): `box_mesh`와 내부 노드를 흔든 8분의 1 반사 | ≤ 1e-12 | ≤ 4.0e-15 |
| T2 | H2의 층을 x·y·z로 적층, xy 평면 45° 띠(평면 x − y = c가 Kuhn 사면체의 면) | ≤ 1e-11 | ≤ 6.0e-15 |
| T3 | H5 원 셀(f = 0.3)을 삼각기둥 한 층으로 돌출: 3D 해가 z 불변 | 전도도: 면내 블록 = 2D, K_zz = ⟨k⟩, 결합 0; 강성: (xx, yy, xy) 블록 = 2D 평면 변형; 면외 전단 C44 = K_yy, C55 = K_xx, C45 = K_xy(k = μ인 2D 전도도 풀이; 사상은 결과 전 고정) — ≤ 1e-11(K_zz·결합은 1e-12) | 2.7e-14, 1.9e-15, 6.4e-15; 4.6e-14; 1.2e-14 |
| T4 | 가운데 정육면체 포함체(변 0.5), 같은 μ = 1 GPa, λ = 1·10 GPa, n = 8–32 | 편차 부분 ≤ 1e-11; 정수압 강성이 Hill 값 이상이고 중첩 메시에서 감소; n = 32에서 5e-3 안 | ≤ 7.7e-13; +1.46e-2, +4.99e-3, +2.57e-3, +1.59e-3 |
| T5 | 같은 정육면체, k = 1, 10과 (3 GPa, 0.35)/(70 GPa, 0.22) | Wiener·Reuss/Voigt 경계; K_xx가 n = 8, 16, 32에서 감소 | 여유 ≥ 1.30e-2; 1.38224, 1.35859, 1.34956 |
| T6 | 위 전부 | 대칭 ≤ 1e-12, Hill–Mandel ≤ 1e-11, 주기 잔차 ≤ 1e-12, 독립 노드 n³ | ≤ 4.6e-15, ≤ 5.4e-14, ≤ 4.6e-15; 8, 27, 512 |
| T7 | 8³ Kuhn 격자: 정육면체(등방·이방 기지), 계단 구 f = 0.2 탄성 | scikit-fem 12.0.2 저장값(MeshTet P1 조립, 주기 묶기는 따로 작성) 대비 ≤ 1e-10 | 2.9e-14, 1.0e-14, 5.5e-14 |

모두 충족. T4 체적 오차는 n = 16과 32 사이에서 h^1.65로 줄어듭니다(정육면체 모서리·꼭짓점 특이), h²가 아닙니다.

### 열팽창

E1–E9 기준은 첫 결과 전에 정했고 한 번 판정했습니다. 시험 `tests/galerkin/test_homogenized_expansion3d.py`. 응력 척도는 지역들의
β = Eα/(1 − 2ν) 중 가장 큰 값입니다.

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| E1 | 단일 재료(70 GPa, 0.33, 23 ppm/K): `box_mesh`와 내부 노드를 흔든 8분의 1 반사 | 팽창 ≤ 1e-12, 응력 ≤ 척도의 1e-11 | ≤ 1.8e-15; 충족 |
| E2 | H2의 층에 α = 5, 17, −2 ppm/K, x·y·z 적층과 45° 띠, 시험에 따로 쓴 자유 적층 닫힌 식 대비 | 팽창 ≤ 1e-11, 층 응력 ≤ 척도의 1e-11 | ≤ 1.2e-14, ≤ 6.3e-15 (x·y·z); 충족 |
| E3 | 두 상 (3 GPa, 0.35, 60 ppm/K), (70 GPa, 0.22, 5 ppm/K): 가운데 정육면체와 대칭 없는 무작위 복셀, 계산한 강성을 넣은 Levin 정확 관계 대비 | ≤ 1e-10 | ≤ 4.1e-15 |
| E4 | 강성 셋에 α 하나, 무작위 복셀 | 그 α ≤ 1e-11, 응력 ≤ 척도의 1e-11 | 4.1e-15, 7.2e-15 |
| E5 | 세 상 무작위 복셀: 자유 셀의 평균 응력, 열 하중 해의 평균 응력과 −C α | ≤ 척도의 1e-11; 묶인 값이 같음 | 2.3e-16; 충족; 같음 |
| E6 | 세 상 무작위 복셀 8분의 1: 여섯 면을 롤러로 잡고 1 K 데운 반력(`solve_thermoelasticity_3d`, 주기 풀이 없음)과 반사한 셀의 Cα | ≤ 1e-9 | 6.5e-16 |
| E7 | `elasticity_tensor`와 `homogenize_elasticity`; 변경 전후 2D·3D 전도도·강성 셀의 모든 배열 | 비트까지 같음 | 비트까지 같음 |
| E8 | 가운데 정육면체, 같은 μ = 1 GPa, λ = 1·10 GPa, α = 5·40 ppm/K, Hill 체적 탄성률을 넣은 Levin 관계 대비, n = 8, 16 | 등방 1e-11; 오차 감소; n = 16에서 5e-3 안 | 4.6e-14; +4.36e-2, +1.51e-2: n = 16에서 **등록, 미충족** |
| E9 | 무작위 복셀을 이진수로 정확한 거리만큼 옮김 | ≤ 1e-12 | 0 |

**E8.** Levin 관계에서 팽창 오차는 1/K 오차의 (α₂ − α₁)/(1/K₂ − 1/K₁)배이고, 이 경우 팽창의 상대 오차가 체적 탄성률 상대
오차(T4와 같이 n = 16에서 +4.99e-3)의 세 배가 됩니다. 한도를 T4에서 이 배수 없이 가져왔습니다. 판정 뒤에 돌린 n = 24는
+7.80e-3이고, T4의 n = 32 값 +1.59e-3의 세 배는 +4.8e-3입니다(실행하지 않음). 기준은 바꾸지 않았고 시험은 감소와
등방성만 단언합니다. 다음 조치: 열팽창을 쓰기 전에 직접 만든 셀에서 두 메시를 비교하십시오.

**H3 지수.** 체커보드 모서리에서 해는 r^λ로 행동합니다. (φ, k∂θφ)를 전달 행렬 [[c, s/(kλ)], [−kλs, c]]
(c = cos λπ/2, s = sin λπ/2)로 네 사분면에 걸쳐 옮기고 기울기 꼴 해가 반 바퀴 뒤 부호를 바꾸도록 하면 tr(T₂T₁) = −2, 곧
sin(λπ/2) = 2√r/(1 + r)(r = k₂/k₁; 동치 cos(λπ/2) = |r − 1|/(r + 1))입니다. r = 10이면 λ = 0.390이고 에너지인 K의 오차는
h^{2λ} = h^0.78로 줄어듭니다.

**H4.** 메시는 원을 내접 다각형으로 근사하므로 포함체가 O(h²)만큼 작습니다(h = 0.04에서 0.5 대신 0.49920). f = 0.2에서
정사각 배열 값은 Hashin–Shtrikman 경계와 1.1e-4 안에 있고(k = 10: 1.39146 대 1.39130, k = 0.1: 0.71867 대 0.71875), 그 넓이
오차(h = 0.04에서 5.9e-4, 2.1e-3)가 거친 단계를 경계 밖으로 보냅니다. 기준은 바꾸지 않았고 시험은 충족한 곳에서만 경계를
단언합니다.

**H4b.** 경계를 다각형 자신의 분율(h = 0.04에서 f = 0.2보다 0.41 % 작음)로 계산하면 k_i/k_m = 10인 경우는 모두 안에 듭니다. f = 0.2, k = 0.1에
남는 것은 이산화 오차입니다. P1 온도는 전도도를 크게 어림하는데, 이 경우 정확한 값이 위 경계에서 1.1e-4 안에 있습니다. 메시를 줄이면 없어져
h = 0.01과 0.005는 안에 듭니다. 분율이 +1 % 틀리면 f = 0.2와 0.3은 모든 단계에서 밖으로 나갑니다.

Linux, Python 3.12, 고정한 NumPy·SciPy, 1 스레드에서 측정. 실행하지 않음: macOS, Windows.
