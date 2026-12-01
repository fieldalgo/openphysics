# Changed

## English

- `galerkin`: **the internal sparse solves build SciPy sparse arrays (`csr_array`, `coo_array`) instead of sparse matrices**, the first step away from the `*_matrix` classes that the SciPy 2.0 development release deprecates. `CooMatrix.matvec`, the NumPy path of the Dirichlet solve and its LU factor, and the Robin matrix of the steady, transient and temperature-dependent Joule heat solvers now use arrays; a new internal `CooMatrix.to_scipy_array()` gives the CSR array. Over the non-slow galerkin and simcase tests every solve and product is bit-for-bit the same on SciPy 1.18.1, and the code runs on SciPy 1.11.2, the lowest supported version. The public assembly functions (`assemble_stiffness`, `assemble_mass` and the others in `galerkin.kernels`) still return `csr_matrix`. The internal `scalar_boundary_system` now returns a `csr_array` with the same values; its index arrays stay 64-bit, where `csr_matrix` stored them as 32-bit. [Development guide](docs/development.md).

## 한국어

- `galerkin`: **내부 sparse 풀이가 SciPy sparse 행렬 대신 sparse 배열(`csr_array`, `coo_array`)을 만듭니다.** SciPy 2.0 개발판이 폐기 예고한 `*_matrix` 클래스에서 벗어나는 첫 단계입니다. `CooMatrix.matvec`, Dirichlet 풀이의 NumPy 경로와 그 LU 분해, 정상·과도·온도 의존 Joule 열 풀이의 Robin 행렬이 이제 배열을 쓰며, 새 내부 메서드 `CooMatrix.to_scipy_array()`가 CSR 배열을 줍니다. galerkin·simcase의 non-slow 시험에서 모든 풀이와 곱이 SciPy 1.18.1에서 비트 단위로 같고, 지원 하한인 SciPy 1.11.2에서도 돌아갑니다. 공개 조립 함수(`assemble_stiffness`, `assemble_mass`와 `galerkin.kernels`의 다른 조립 함수)는 여전히 `csr_matrix`를 돌려줍니다. 내부 `scalar_boundary_system`은 이제 같은 값의 `csr_array`를 돌려주며, `csr_matrix`가 32비트로 저장하던 색인 배열은 64비트로 남습니다. [개발 안내](development.md).
