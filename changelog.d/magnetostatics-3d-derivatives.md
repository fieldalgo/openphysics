# Added

## English

- `galerkin`: **linear 3D magnetostatics takes JAX or PyTorch permeability, current and wall field.** On `solve_magnetostatics_3d`'s linear path, `relative_permeability`, `current_density` and the values of `wall_vector_potential` may be JAX or PyTorch arrays. The vector potential, flux density, load, energy and source work then come back in that library with reverse-mode derivatives. The NumPy solve still gives every number and check; one sparse-LU correction solve attaches the derivative. Live inputs with nonlinear materials or magnets, and live inputs of `inductance_matrix_3d` (which converted them silently before), are refused. Most registered checks are met. The fixed-current identity on the toroid, the live flux density against NumPy and the derivatives with respect to the large μ_r = 1 region miss their 1e-12 thresholds, at 1.2e-12 to 1.2e-10, and the layered-box closed forms could not be decided at that conditioning. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md#derivatives-jax-pytorch).

## 한국어

- `galerkin`: **선형 3D 정자기가 JAX·PyTorch 투자율, 전류, 벽 자장을 받습니다.** `solve_magnetostatics_3d`의 선형 경로에서 `relative_permeability`, `current_density`, `wall_vector_potential`의 값을 JAX·PyTorch 배열로 줄 수 있습니다. 그러면 벡터 퍼텐셜, 자속 밀도, 하중, 에너지, 원천 일이 그 라이브러리로 역방향 미분과 함께 돌아옵니다. 모든 숫자와 검사는 여전히 NumPy 풀이가 내고, 희소 LU 보정 풀이 한 번이 미분을 붙입니다. 비선형 재료나 자석과 함께 준 살아 있는 입력, `inductance_matrix_3d`의 살아 있는 입력(전에는 조용히 숫자로 바꿨습니다)은 거부합니다. 등록된 검사는 대부분 충족합니다. 토로이드의 고정 전류 항등식, 살아 있는 자속 밀도 대 NumPy, 넓은 μ_r = 1 영역에 대한 미분은 1e-12 문턱을 1.2e-12–1.2e-10으로 넘지 못했고, 층 상자의 닫힌 꼴은 그 조건수에서 판정할 수 없었습니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md#미분-jax-pytorch).
