# 주기 단위 셀: 유효 전도도와 평면 강성

[English](../../../../../packages/galerkin/homogenization.md) | **한국어**

[galerkin 개요](overview.md)

`galerkin.homogenization`은 P1 삼각형으로 메시한 단위 셀 하나에서 주기 2D 미세 구조의 유효(균질화) 열전도도 텐서와
유효 평면 강성을 계산합니다. 적층, 단면의 섬유·비아 배열, 충전 복합체 등에 씁니다. NumPy 값만 받고 의존은 numpy·scipy뿐입니다.

```python
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, mirror_quarter_cell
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
유지됩니다(두 거울 선에 대칭인 미세 구조용). meshine 자체에는 주기 옵션이 없습니다.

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

**다루지 않는 것.** 평행사변형 등 직사각형 아닌 셀, 짝 없는 경계, 빈 곳, 2차 요소, 3차원, 결합(열탄성·압전) 균질화, 비선형
재료, JAX·PyTorch 값.

## 검증

아래 기준은 첫 결과 전에 정했고 그 구현에서 한 번 판정했습니다. 기준값은 `refsol.homogenization`([문서](../galerkin-refsol/homogenization.md)).
시험: `tests/galerkin/test_homogenization2d.py`; 더 촘촘한 단계, 기울기, 최세 오차는 `OPENPHYSICS_HOMOGENIZATION_FULL=1`일 때.

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| H1 | 단일 재료 k = 3.7과 이방 텐서; E = 70 GPa, ν = 0.33; 구조 메시와 반사한 meshine 메시 | 텐서 오차 ≤ 1e-12, 요동 ≤ 대각선의 1e-12 | ≤ 7.9e-15 |
| H2 | 세 층 k = (1, 10, 3), (E, ν) = (1, 0.30), (10, 0.25), (3, 0.40) GPa, 비 (0.2, 0.5, 0.3): x 적층, y 적층, 45° 띠 | 오차 ≤ 1e-11 (정확: 조각별 1차 장) | ≤ 1.2e-14 |
| H3 | 체커보드 k = 1, 10; 십자 메시 n = 8–128 | 대칭 1e-12; √10 위에서 감소; 차수 2λ ± 0.15; 외삽 ≤ 2e-3 | ≤ 3.4e-15; 3.757, 3.495, 3.352, 3.271, 3.225; 차수 0.790 (2λ = 0.780); 3.4e-4 |
| H4 | 원 f = 0.2, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005 | 모든 단계에서 Hashin–Shtrikman 경계 안 | **registered, not met** (f = 0.2): h = 0.04, 0.02 (k = 10), h = 0.04–0.01 (k = 0.1)이 상대 2.5e-5–2.0e-3만큼 밖; f = 0.5와 h = 0.005에서는 충족 |
| H5 | 같은 경우, Rayleigh 다중극 해 대비 | 최세 오차 ≤ 5e-4; 로그 기울기 [1.6, 2.4]; K_xy ≤ 1e-12 | 9.4e-6–4.3e-5; 1.98–2.00; ≤ 2.5e-14 |
| H6 | f = 0.3, 같은 μ = 1 GPa, λ = 1·10 GPa (Hill 정확 결과) | 편차 부분 ≤ 1e-11; 체적 부분 최세 ≤ 5e-4, 기울기 [1.6, 2.4] | ≤ 2.0e-13; 1.1e-5 (변형), 5.1e-6 (응력); 1.88, 1.93 |
| H7 | f = 0.3, (3 GPa, 0.35)와 (70 GPa, 0.22) | Reuss와 Voigt 사이(고윳값 ≥ −1e-12 ‖C‖) | 여유 ≥ +1.06e-2 |
| H8 | 위 전부 | 대칭 ≤ 1e-12, 평균 플럭스 = 에너지 텐서 ≤ 1e-11, 주기 잔차 ≤ 1e-12, 양의 정부호 | ≤ 8.0e-14, ≤ 2.0e-13, ≤ 1.6e-15 |
| H9 | f = 0.5, k = 10, h = 0.005 | 묶인 값이 같음; 왼쪽·오른쪽 변 순 플럭스 상쇄 1e-12 | 0; ≤ 1.5e-13 |
| H10 | 40 × 40 격자; 원 계단과 체커보드(k = 1, 10), 원 평면 변형 | scikit-fem 12.0.2 저장값(자체 주기 메시와 P1) 대비 ≤ 1e-10 | 1.9e-14, 5.1e-14, 8.7e-14 |

**H3 지수.** 체커보드 모서리에서 해는 r^λ로 행동합니다. (φ, k∂θφ)를 전달 행렬 [[c, s/(kλ)], [−kλs, c]]
(c = cos λπ/2, s = sin λπ/2)로 네 사분면에 걸쳐 옮기고 기울기 꼴 해가 반 바퀴 뒤 부호를 바꾸도록 하면 tr(T₂T₁) = −2, 곧
sin(λπ/2) = 2√r/(1 + r)(r = k₂/k₁; 동치 cos(λπ/2) = |r − 1|/(r + 1))입니다. r = 10이면 λ = 0.390이고 에너지인 K의 오차는
h^{2λ} = h^0.78로 줄어듭니다.

**H4.** 메시는 원을 내접 다각형으로 근사하므로 포함체가 O(h²)만큼 작습니다(h = 0.04에서 0.5 대신 0.49920). f = 0.2에서
정사각 배열 값은 Hashin–Shtrikman 경계와 1.1e-4 안에 있고(k = 10: 1.39146 대 1.39130, k = 0.1: 0.71867 대 0.71875), 그 넓이
오차(h = 0.04에서 5.9e-4, 2.1e-3)가 거친 단계를 경계 밖으로 보냅니다. 기준은 바꾸지 않았고 시험은 충족한 곳에서만 경계를
단언합니다.

Linux, Python 3.12, 고정한 NumPy·SciPy, 1 스레드에서 측정. 실행하지 않음: macOS, Windows.
