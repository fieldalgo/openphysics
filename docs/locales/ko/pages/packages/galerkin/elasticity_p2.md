# 2차(P2) 평면 탄성, 직선 변 또는 곡선 변

[English](../../../../../packages/galerkin/elasticity_p2.md) | **한국어**

`element_order=2`는 [평면 탄성](elasticity2d.md)(평면변형률 또는 평면응력)을 2차 Lagrange
삼각형으로 풉니다. `curved_edges`는 원 경계를 따라 놓인 삼각형을 등매개 요소로 만들며, 약속은
[곡선 P2 정전기](electrostatics_p2.md#곡선-변)와 같습니다. 기본값 `element_order=1`은 1차 P1
해석이며 비트까지 그대로입니다.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(1.0, np.pi/2, 4, 8)                  # 반지름 1 m와 2 m인 고리의 1/4로 휨
radius, angle = 1.0 + grid.nodes[:, 0], grid.nodes[:, 1]
tags = {"inner": "left", "outer": "right", "bottom": "bottom", "left": "top"}
mesh = Mesh(np.column_stack([radius*np.cos(angle), radius*np.sin(angle)]), grid.triangles,
            {new: grid.boundary[old] for new, old in tags.items()},
            {new: grid.boundary_edges[old] for new, old in tags.items()}, grid.regions, grid.region_names)
result = solve_elasticity(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
    prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0},   # (경계 태그, 성분)
    traction={"inner": lambda points, normals: -1e8*normals},            # 구멍의 압력
    element_order=2,
    curved_edges={"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 2.0)},
)
```

## 범위

| | P2 (`element_order=2`) |
|---|---|
| 평면 | `"strain"`과 `"stress"` |
| 재료 | 스칼라 또는 `{영역 이름: 값}`의 `youngs_modulus`, `poisson_ratio` |
| 체적력 | 상수 `(2,)` 또는 삼각형마다 사상된 36개 적분점에서 부르는 콜백 |
| 경계 자료 | `prescribed_displacement`, `traction`(`(2,)` 또는 콜백 `(points, outward_normals) -> (Q, 2)`) |
| 거부 | `motion`, JAX·PyTorch 값 |

## 이산화

- **미지수.** 메시 절점과 메시 변마다 한 점(변의 중점, 곡선 변이면 원 위)의 변위 두 성분입니다.
- **요소.** 모든 삼각형이 2차 사상을 씁니다. 강성 `B^T D B`와 체적력은 사상된 점에서 6×6
  Gauss–Duffy 규칙으로 적분하며, 적분점에서 Jacobian이 양이 아닌 삼각형은 거부합니다.
- **견인.** 2차 변을 따라 6점 Gauss–Legendre 규칙으로 적분하고 가중치는 `|x'(s)|`입니다. 콜백은 그
  점들과 `x'(s)`의 바깥 단위 법선을 받으므로 압력 `-p n`이 곡선 변을 따라갑니다.
- **지정 변위.** `(절점, 성분)` 키는 그 절점을 고정합니다. 양 끝점이 같은 성분으로 고정되었고 어느
  태그에도 없는 변은 두 값의 평균으로 고정합니다. 스칼라 또는 콜백 `(points) -> (Q,)`를 값으로 하는
  `(태그, 성분)` 키는 태그 변들의 모든 절점과 변 미지수를 그 점의 값으로 고정합니다. 한 미지수의 두
  다른 값은 거부합니다(두 값의 차가 큰 쪽의 `1e-12` 안이면 같은 값이고, 0 근처에서는 주어진 변위 가운데
  가장 큰 값의 `1e-12`, 그 값이 1 m보다 크면 1 m의 `1e-12`를 씁니다). P1처럼 연결 성분마다 평면 강체 운동 셋을 막아야 합니다. 태그 키는
  `element_order=1`에서도 쓸 수 있고(절점 키로 펼침) `motion`과 함께면 거부합니다.

## 결과

`ElasticityResult`는 P1의 모양을 유지합니다. `displacement` (N, 2)는 절점에서의 P2 해이고,
`strain`과 `stress` (M, 3)는 각 삼각형의 (사상된) 무게중심 값이며 장은 삼각형 안에서 변합니다.
가한 힘·반력·잔차 (N, 2)는 변 미지수의 힘을 양 끝점에 반씩 나누므로 지지 반력 같은 절점 합이
정확합니다.

## 검증

```sh
python -m pytest -q tests/galerkin/test_elasticity_p2_curved.py tests/galerkin/test_elasticity_p2_patch.py
```

기준은 결과 전에 등록했습니다. Linux x86_64, Python 3.12, NumPy 2.5.4, SciPy 1.18.1, 한 스레드;
E = 200 GPa, nu = 0.3. 오차는 모든 P2 미지수로 계산한 이산 영역에서의 상대 L2와 `H^1` 반노름
오차입니다.

### 닫힌 꼴과 제조해

| 경우(평면변형률; 평면응력은 아래) | 곡선 P2: L2; 차수 | 곡선 H1 차수 | 직선 변 P2: L2; 차수 |
|---|---|---|---|
| E-1 Lamé 원통 1..2, 안쪽 압력 100 MPa, n = 2–16 | 4.23e-3 … 7.83e-6; 3.05, 3.02, 3.00 | 1.88, 1.96, 1.98 | 2.35e-2 … 3.30e-4; 2.11, 2.04, 2.01 |
| E-2 Kirsch 판, `r < 1`을 뺀 사분 `[0, 4]²`, 바깥 변에 정확한 견인, n = 2–32 | 3.54e-2 … 1.73e-5; 1.74, 2.58, 3.26, 3.42 | 1.12, 1.47, 1.76, 1.91 | 4.32e-2 … 4.71e-5; 1.77, 2.48, 2.89, 2.71 |
| E-3 제조해 `u = 1e-3 (sin 0.7x cos 0.4y, cos 0.7x sin 0.4y)`, 체적력, 태그 콜백 변위, 바깥의 정확한 견인, n = 2–16 | 2.21e-3 … 3.74e-6; 3.09, 3.08, 3.04 | 2.02, 2.03, 2.02 | 3.09e-3 … 2.20e-5; 2.79, 2.27, 2.07 |

평면응력: E-1 곡선 7.36e-6(차수 3.06, 3.03, 3.01), E-2 1.59e-5(H1 마지막 1.75, 1.91), E-3 3.74e-6.

| 기준 | 문턱 | 결과 |
|---|---|---|
| G-1 | 곡선: 마지막 두 쌍에서 L2 차수 ≥ 2.7, H1 차수 ≥ 1.8, 두 평면 | E-1, E-3 충족; E-2 L2 충족(3.26, 3.42; 3.26, 3.39), H1은 쌍 (8, 16)에서 **등록했으나 미충족**: 1.76(변형률), 1.75(응력); (16, 32)는 1.91 |
| G-2 | 가장 고운 곡선 L2 ≤ 5e-5, H1 ≤ 5e-3 | 충족(최대 1.73e-5, 2.10e-3) |
| G-3 | 가장 고운 곡선 L2가 직선의 1/10 이하, 마지막 차수 0.5 이상 높음 | E-1 충족(42배, 42배); 차수 부분은 모두 충족; 비율은 E-2(2.7, 2.9배)와 E-3(5.9, 4.8배)에서 **등록했으나 미충족** |
| G-9 | 자유 잔차 ≤ 가장 큰 가한 힘의 1e-9; 성분마다 가한 힘 + 반력 = 0, 1e-10 이내 | 충족(최대 3.4e-13, 1.3e-13) |

**G-3의 비율은 곡선 요소의 결함이 아니라 메시 단계를 따릅니다**(결과 뒤에 잰 것, 평면 변형률). 직선 변의 오차는 2차로, 곡선 변의
오차는 3차로 줄어 둘의 비율이 단계마다 약 두 배가 되고, 10배를 넘는 단계는 사례마다 다릅니다. 한 단계 더 간 n = 32에서 E-3은 11.8배입니다.
E-2는 n = 32에서 2.7배, n = 64에서 5.2배이며, 이때 곡선 오차는 정확한 변위의 P2 절점 보간 오차의 1.10배입니다(n = 8에서는 2.78배).

Kirsch 판에서는 이 단계들에서 두 풀이 모두 아직 점근 차수 전입니다. 직선 변 L2 차수는 2.89까지
올랐다가 2.71로 내려가고, 곡선 H1 차수는 (16, 32)에서야 1.8에 닿습니다. 원인은 더 조사하지
않았습니다.

### 패치, Jacobian, 그대로인 P1, 거부

| 기준 | 문턱 | 결과 |
|---|---|---|
| G-5 사분 원환과 Kirsch 판, 곡선, n = 2, 4, 8, 두 평면: 선형 변위를 모든 곳의 태그 변위로, 또는 직선 변의 태그 변위와 호의 견인 `sigma.n`으로 | 모든 미지수 `1e-11 max|u|` 이내, 무게중심 응력 `1e-10 max|sigma|` 이내 | 충족: 최대 1.3e-14, 3.9e-14 |
| G-6 231점 격자의 모든 곡선 삼각형 | `det J > 0` | 사분 원환 0.804, 0.913, 0.959, 0.980; Kirsch 0.909, 0.965, 0.985, 0.993, 0.997; 접힌 메시는 거부 |
| G-7 `element_order=1`과 인자 없는 호출 | 모든 결과 배열이 같음 | 충족 |
| G-10 거부 | 예외 | 충족: `motion`, JAX 값, `element_order` 0, 3, `True`, `2.0`, `"2"`, 1차에서의 `curved_edges`나 잘못된 형식, 0·1 밖 성분, 막지 않은 강체 운동, 한 미지수의 두 값 |

### 독립 대조

결과 전에 등록했고, 저장값은 이 경우의 galerkin 값보다 먼저 만들었습니다. scikit-fem 12.0.2
(BSD-3-Clause) `MeshTri2` 등매개 P2로 같은 메시·곡선 사상·36점 Duffy 규칙·6점 변 규칙에서 평면변형률
E-1을 n = 2, 4, 8, 16, 곡선과 직선 변으로 풀었습니다(`tests/galerkin/test_crosscheck_skfem_heat_elasticity_p2_curved.py`,
기록 `curved_p2_elasticity_xe_lame.json`). 먼저 메시가 같은지 보고, 꼭짓점 변위는 가장 큰 값의
`1e-10` 이내, 에너지 `U^T K U`와 안쪽 평균 반지름 변위는 상대 `1e-10` 이내: 모든 단계에서 충족,
최대 3.9e-13, 2.4e-13, 9.5e-14.

## 한계

- **원만.** 열·정전기처럼 다른 곡선은 다각형으로 남습니다.
- **무게중심 응력.** P2 응력은 삼각형 안에서 변하지만 결과는 무게중심 값만 줍니다.
- **선형만.** 형상 미분과 JAX·PyTorch 입력은 `element_order=1`이 필요합니다.

## 간극수압과의 결합

[`galerkin.poroelasticity`](poroelasticity.md)는 이 P2 골격을 P1 간극수압과 결합합니다(Biot, 평면
변형). `biot_coefficient=0`이면 `solve_elasticity(element_order=2)`를 1e-12까지 재현합니다.
