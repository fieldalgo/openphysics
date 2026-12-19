# 약형식으로 쓰는 사용자 정의 PDE

[English](../../../../../packages/galerkin/weak_form.md) | **한국어**

`galerkin.weak_form`은 약형식으로 쓴 선형 PDE를 조립하고 풉니다. 연속 Lagrange 공간을 고르고, 쌍선형 항과
선형 항을 나열하고, Dirichlet 값을 줍니다. galerkin의 물리 모듈이 다루지 않는 PDE에 쓸 수 있으며, 정상
열전도와 선형 탄성 엔진을 재현합니다. 하위 모듈을 명시적으로 import하십시오. `galerkin`은 이 모듈을 다시
내보내지 않습니다.

## 예제: 이류·확산·반응

단위 정사각형에서 다음을 만족하는 u를 구합니다.

    -div(k grad u) + beta . grad u + c u = f
    왼쪽·아래 변에서 u = 0
    오른쪽 변에서 k grad u . n + h u = h u_a (Robin)
    위 변에서 k grad u . n = 0

u를 지정하는 곳에서 0인 시험 함수 v를 곱하고, 확산 항을 부분 적분합니다. 그러한 모든 v에 대해 약형식은
다음과 같습니다.

    int k grad u . grad v + int (beta . grad u) v + int c u v + int_right h u v
        = int f v + int_right h u_a v

적분 하나가 항 하나입니다.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.weak_form import (Advection, BoundaryMass, BoundarySource, Diffusion, FunctionSpace, Mass,
                                Source, solve)

mesh = rectangle_mesh(1.0, 1.0, 32, 32)
V = FunctionSpace(mesh, element_order=2)
k, beta, c = 0.05, np.array([1.0, 0.5]), 0.2
h, ambient = 2.0, 0.1


def f(x):
    return np.exp(-20.0 * ((x[:, 0] - 0.3) ** 2 + (x[:, 1] - 0.5) ** 2))


bilinear = [Diffusion(coefficient=k), Advection(coefficient=beta), Mass(coefficient=c),
            BoundaryMass(coefficient=h, boundary_tags="right")]
linear = [Source(coefficient=f), BoundarySource(coefficient=h * ambient, boundary_tags="right")]
u = solve(V, bilinear, linear, prescribed_values={"left": 0.0, "bottom": 0.0}).values
print(f"{V.size} unknowns, u from {u.min():.4f} to {u.max():.4f}")
```

위 변에는 항이 없으므로 그 변의 플럭스는 0입니다(자연 조건). `u`는 자유도마다 값 하나를 가지며, 번호는
[공간과 자유도 번호](#공간과-자유도-번호)를 따릅니다. `V.points`는 그 자유도의 좌표입니다.
`tests/galerkin/test_weak_form_docs.py`는 영문과 한국어 페이지에서 이 코드 블록을 실행하고, 두 배와 네 배
고운 메시에서 다시 풀어 절점 값이 적어도 2차로 수렴하는지 확인합니다.

## 공간과 자유도 번호

`FunctionSpace(mesh, *, element_order=1, components=1)`:

| 인자 | 값 |
|---|---|
| `mesh` | `galerkin.Mesh`(2D 삼각형) 또는 `galerkin.Mesh3D`(3D 사면체), 직선 변 |
| `element_order` | 1(선형 P1) 또는 2(2차 P2) |
| `components` | 1(스칼라장) 또는 메시 차원(벡터장, 예: 변위) |

자유도 번호는 계약의 일부입니다.

- **P1.** 자유도는 메시 절점이며 메시 순서를 따릅니다.
- **P2.** 자유도는 메시 절점, 그다음 고유한 메시 변마다 하나이며, 변의 정렬된 절점 쌍 순서를 따릅니다.
  galerkin의 P2 풀이와 `QuadraticMesh3D`도 같은 방식으로 번호를 매깁니다. 변 자유도의 점은 변의
  중점입니다.
- **벡터장.** 자유도는 절점별로 번갈아 놓입니다: `components * scalar_dof + component`.
  `solve_elasticity`, `solve_elasticity_3d`와 같습니다. `values.reshape(-1, components)`는 스칼라 자유도마다
  한 행을 줍니다.

속성은 `size`, `cells`, `points`, `dimension`, `components`, `element_order`입니다. `cells`의 모양은
(셀, 국소 자유도)이며, 국소 스칼라 자유도 `a`의 국소 색인은 `components * a + c`입니다.
`boundary_dofs(tags)`는 태그가 붙은 경계 면 조각의 자유도를 정렬해 돌려줍니다.

## 항

u는 시행 함수, v는 시험 함수입니다. 벡터장에서 점은 성분에 대한 합입니다.

| 항 | 적분 | 계수 모양 |
|---|---|---|
| `Mass(coefficient=1.0)` | `int c u.v`. 반응 항이기도 합니다. | 스칼라 |
| `Diffusion(coefficient=1.0)` | 스칼라장: `int grad v . K grad u`, 벡터장: `int C[i,j,k,l] d_l u_k d_j v_i` | 스칼라장: 스칼라 또는 (d, d)(대칭이 아니어도 됨). 벡터장: 스칼라(성분마다 Laplacian) 또는 (d, d, d, d)(예: `sigma_ij = C[i,j,k,l] eps_kl`인 선형 탄성) |
| `Advection(coefficient=beta)` | `int (beta . grad u) v`(스칼라장만) | (d,) |
| `BoundaryMass(coefficient=h, boundary_tags=...)` | `int_Gamma h u.v`, Robin 조건의 행렬 부분 | 스칼라 |
| `Source(coefficient=f)` | `int f.v` | 스칼라장: 스칼라, 벡터장: (d,) |
| `BoundarySource(coefficient=g, boundary_tags=...)` | `int_Gamma g.v`: Neumann 플럭스 `g = K grad u . n`, 견인력 `sigma n`, 또는 Robin 조건의 우변 `h u_a` | 스칼라장: 스칼라, 벡터장: (d,) |

계수는 네 가지로 줄 수 있습니다.

- 수, 또는 표의 모양을 가진 배열;
- 셀마다 값 하나인 배열 (셀, *모양). 경계 항이면 경계 면 조각마다 값 하나이며, 순서는 태그들의 면 조각을
  이어 붙인 순서입니다;
- `mesh.region_names`의 모든 항목을 적은 `{영역 이름: 값}` 매핑(셀 항만);
- 물리 좌표 (M, d) 배열을 받아 (M,) 또는 (M, *모양) 값을 돌려주는 호출 가능 객체.

`boundary_tags`는 `mesh.boundary_edges`(2D) 또는 `mesh.tagged_faces`(3D)의 태그 하나 또는 여러 개입니다.

## 조립

- `assemble_matrix(space, bilinear)`는 SciPy `csr_array`를 돌려줍니다. 행 i는 자유도 i의 시험 함수, 열
  j는 자유도 j의 시행 함수입니다. 항들은 더해집니다.
- `assemble_vector(space, linear)`는 NumPy 배열을 돌려줍니다.

**닫힌 형식.** 셀마다 일정한 계수의 P1 `Mass`, `Diffusion` 항과, 상수 또는 면 조각별 계수의 2D P1
`BoundaryMass` 항은 galerkin의 닫힌 형식 요소 행렬을 씁니다. 이런 항 하나는 같은 커널로 조립한 galerkin
행렬과 비트까지 같습니다.

**구적.** 나머지 항은 구적으로 적분합니다. 셀마다 일정한 계수이면 직선 변 셀에서 정확한 가장 낮은 차수의
규칙을 씁니다.

- 2D: 1, 3, 6, 12점(차수 1, 2, 4, 6);
- 3D: 1점, 4점, 또는 4x4x4 축약 Gauss 규칙(차수 1, 2, 5).

호출 가능 계수는 삼각형에서 차수 6, 사면체에서 차수 5 규칙을 씁니다. 경계 면 조각은 변에서 4점
Gauss–Legendre 규칙, 면에서 Dunavant 12점 규칙을 씁니다.

## 지정 값과 풀이

`solve(space, bilinear, linear, *, prescribed_values=None, solver="direct")`는 다음 필드를 가진
`WeakFormSolution`을 돌려줍니다.

- `values`: 해, 자유도마다 값 하나;
- `solver`: 요청한 대로 `"direct"` 또는 `"amg"`;
- `iterations`: 켤레기울기 반복 수(직접 풀이는 0);
- `fallback`: `"amg"`를 요청했지만 직접 풀이가 값을 낸 경우 True;
- `details`: 반복 수 내역.

`prescribed_values`는 키마다 Dirichlet 값을 줍니다.

| 키 | 값 |
|---|---|
| 경계 태그 | 스칼라장: 수, 또는 자유도 점 (M, d)를 받아 (M,)를 돌려주는 호출 가능 객체. 벡터장: (d,) 벡터, 또는 (M, d)를 돌려주는 호출 가능 객체. |
| `(tag, component)` | 벡터장: 수, 또는 (M,)를 돌려주는 호출 가능 객체 |
| 정수 자유도 색인 | 수 |

태그는 먼저 면 조각 태그에서 찾습니다: 2D는 `mesh.boundary_edges`, 3D는 `mesh.tagged_faces`. 면 조각
태그가 아니면 P1에서만 `mesh.boundary`의 절점 집합을 씁니다. 면 조각 태그는 그 면 조각의 절점을 고정하고,
P2에서는 변 자유도도 고정하며 변 자유도는 변 중점의 값을 받습니다. 여러 키가 같은 자유도를 가리키면 마지막
키의 값을 씁니다.

**풀이기.**

- `solver="direct"`는 자유 블록을 SuperLU로 분해합니다.
- `solver="amg"`는 smoothed-aggregation V-cycle 한 번을 전처리로 쓰는 galerkin의 켤레기울기 경로를
  돌립니다. 선택 의존성 PyAMG가 필요합니다: `pip install "galerkin[amg]"`.
  - 3D 열·탄성 풀이처럼, 보정이 가장 큰 미지수의 1e-10 이하일 때 결과를 받아들입니다.
  - 3D 벡터장은 강체 모드 여섯 개를 근사 영공간으로 씁니다.
  - 반복이 받아들여지지 않으면 직접 풀이가 값을 내고 `fallback`이 True가 됩니다.
  - 형식이 대칭이어야 합니다. `Advection`이 있는 형식이나, 가장 큰 성분의 1e-12까지 대칭이 아닌 행렬은
    ValueError로 거부합니다.

**값의 종류.** 값은 NumPy 실수 float64여야 합니다. JAX·PyTorch 값, 복소수 값, str은 TypeError로
거부합니다. 모양이 틀린 계수, 알 수 없는 태그, 영역을 빠뜨린 영역 매핑은 ValueError로 거부하며, 메시지가
인자 이름을 밝힙니다.

## 단위와 API 안정성

이 모듈은 단위에 무관합니다. 계수, 원천, 지정 값은 사용자 PDE의 일관된 단위로 준 수이며, 해는 형식이
일관되게 되는 단위를 가집니다. 예를 들어 SI 단위의 전도율, 원천, 온도로 `Diffusion` + `Source`를 풀면
온도가 K로 나옵니다.

`FunctionSpace`, 항 클래스 여섯 개, `WeakFormSolution`, `assemble_matrix`, `assemble_vector`, `solve`는
galerkin의 공개 API이며 공개 API 단위 검사에 등록되어 있습니다. 이름, 키워드 시그니처, 자유도 번호는
galerkin의 릴리스 정책을 따릅니다. 바뀌면 그 버전의 변경 기록에 적힙니다. galerkin 버전이 0.0.x이므로
그런 변경은 어느 버전에서든 있을 수 있습니다.

## 범위 밖

이 모듈은 다음을 지원하지 않습니다.

- 곡선(등매개) P2 셀;
- 혼합 공간(Stokes 같은 안장점 문제), Nédélec 등 Lagrange가 아닌 공간;
- 비선형 형식과 시간 적분;
- 복소수 값;
- 이 API를 통한 JAX·PyTorch 미분;
- 축대칭 측도;
- 사각형·육면체 셀;
- 내부 면(DG) 항;
- 벡터장의 이류.

이런 문제에는 물리 모듈을 쓰십시오.

## 검증

기준은 코드보다 먼저 등록했습니다. "rel"은 max |차이| / max |기준값|입니다. 테스트:
`tests/galerkin/test_weak_form.py`, `test_weak_form_convergence.py`, `test_weak_form_docs.py`.

| | 기준 | 등록한 한계 | 측정값 |
|---|---|---|---|
| C1 | P1 `Diffusion`/`Mass`/`BoundaryMass`(2D·3D, 스칼라·셀별·영역별·텐서 계수)와 `assemble_stiffness`, `assemble_mass`, `assemble_boundary_mass`, `assemble_stiffness_3d`, `assemble_mass_3d` 비교 | 비트 동일 | 비트 동일 |
| C2 | 2D P1 정상 열전도(영역별 k, Dirichlet, 플럭스, 대류)와 `solve_steady_heat` 비교 | rel ≤ 1e-12 | 8.5e-16 |
| C3 | 같은 문제 P2와 `element_order=2` 비교(절점 값) | rel ≤ 1e-12 | 7.3e-15 |
| C4 | 3D P1 정상 열전도와 `solve_steady_heat_3d` 비교 | rel ≤ 1e-12 | 1.3e-15 |
| C5 | 2D P1 탄성, 평면변형률/평면응력, 영역별 E·ν, 체적력, 견인력, `solve_elasticity`와 비교 | rel ≤ 1e-12(변위와 강성) | 2.0e-14 / 2.8e-14, 강성 3.3e-16 / 1.9e-16 |
| C6 | 2D P2 탄성(2 x 0.5 외팔보, 8 x 3 셀)과 `element_order=2` 비교 | rel ≤ 1e-12 | **등록, 미충족: 1.02e-11** |
| C7 | 3D P1 탄성과 `solve_elasticity_3d` 비교 | rel ≤ 1e-12 | 3.5e-13 |
| C8 | 2D 스칼라 제조해: 비대칭 가변 K, 이류, 반응, Dirichlet·Neumann·Robin 변, n = 4…32 | P1 L2 ≥ 1.9, H1 ≥ 0.9; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 2.00 / 1.00, P2 2.99 / 1.99 |
| C9 | 같은 문제 3D, n = 2, 4, 8 | P1 L2 ≥ 1.85, H1 ≥ 0.9; P2 L2 ≥ 2.8, H1 ≥ 1.85 | P1 1.93 / 0.97, P2 2.97 / 1.95 |
| C10 | 2D 등방 탄성 제조해, n = 4…32 | P1 L2 ≥ 1.9, H1 ≥ 0.9; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 1.97 / 1.06, P2 3.02 / 2.00 |
| C11 | 3D 탄성 P1, n = 2, 4, 8 | L2 ≥ 1.85, H1 ≥ 0.9 | **등록, 미충족: L2 1.61**(H1 0.99) |
| C12 | 교란 메시에서 선형(P2는 2차도) patch 시험, 스칼라·벡터, 2D·3D | 최대 오차 ≤ 1e-12 max\|u\| | 충족 |
| C13 | 경계 합: 길이/넓이, ∫x ds, ∫g ds | rel ≤ 1e-14 | 충족 |
| C14 | `"amg"`와 `"direct"`, 3D P1 Poisson, 자유 미지수 14,375개 | rel ≤ 1e-9, fallback 없음 | 5.8e-15, 반복 40회 |
| C15 | 3D P1 탄성, 자유 미지수 10,890개 | rel ≤ 1e-9, fallback 없음 | 2.5e-13, 반복 77회 |
| C16 | 거부(비대칭 형식의 amg, live·복소수·str 값, 태그, 영역, 모양, components, element_order) | 예외 발생 | 충족 |

충족하지 못한 두 기준에 대한 설명입니다.

- **C6.** 강성만 보면(끝 변위 지정, 하중 없음) 엔진과 4.6e-13까지 일치합니다. 하중이 있을 때의 차이는
  외팔보의 조건수가 키운 반올림 오차입니다. 자유 블록의 2-노름 조건수가 약 1.05e5이고 eps × cond =
  2.3e-11입니다. 사후 테스트가 차이를 4 eps cond(K_ff)로 제한합니다. 그 테스트는 C6가 아닙니다.
- **C11.** n = 2, 4, 8 메시는 성깁니다. 관측한 L2 차수는 1.23과 1.61입니다. 사후에 한 단계 고운
  n = 4, 8, 16에서는 L2 1.61과 1.86, H1 0.99와 1.03입니다. slow 테스트가 그 메시에서 등록한 한계를
  확인합니다.

이 테스트들은 OpenBLAS의 Haswell·SkylakeX 커널(스레드 1개)에서도 통과하며, 두 커널 모두에서 C1이 비트
동일합니다.
