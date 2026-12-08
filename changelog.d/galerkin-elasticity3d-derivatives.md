# Added

## English

- `galerkin`: **`solve_elasticity_3d` takes JAX or PyTorch materials and loads.** On a P1 `Mesh3D` without interfaces, `youngs_modulus` and `poisson_ratio` (scalars or region tables), `body_force_density`, each `traction` vector and the `prescribed_displacement` values may be JAX or PyTorch values; displacement, strain, stress and the nodal forces come back in that library with reverse-mode derivatives. The ordinary NumPy solve still gives every number and every check, and one sparse-LU correction solve attaches the derivative. Quadratic meshes, interfaces, 3D thermoelasticity and structural modes keep refusing live values. Checked against closed forms of a uniaxial bar, Richardson differences, the direct method and JAX against PyTorch; two registered criteria miss on the total x reaction, which equilibrium makes independent of E and ν. [Derivatives with JAX and PyTorch](docs/packages/galerkin/differentiation.md#3d-linear-elasticity).

## 한국어

- `galerkin`: **`solve_elasticity_3d`가 JAX·PyTorch 재료와 하중을 받습니다.** 접촉면이 없는 P1 `Mesh3D`에서 `youngs_modulus`와 `poisson_ratio`(스칼라 또는 영역표), `body_force_density`, 각 `traction` 벡터, `prescribed_displacement` 값을 JAX·PyTorch 값으로 줄 수 있고, 변위·변형률·응력·절점 힘이 그 라이브러리로 역방향 미분과 함께 돌아옵니다. 모든 숫자와 검사는 여전히 일반 NumPy 풀이가 내고, 희소 LU 보정 풀이 한 번이 미분을 붙입니다. 2차 메시, 접촉면, 3차원 열탄성, 구조 모드는 계속 살아 있는 값을 거부합니다. 단축 막대의 닫힌 식, Richardson 차분, 직접법, JAX 대 PyTorch로 확인했고, 평형 때문에 E·ν와 무관한 전체 x 반력에서 등록된 기준 두 개가 맞지 않습니다. [JAX·PyTorch로 미분하기](packages/galerkin/differentiation.md#3차원-선형-탄성).
