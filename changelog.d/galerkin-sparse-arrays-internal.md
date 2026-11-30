# Changed

## English

- `galerkin`: **the remaining internal uses of `CooMatrix.to_scipy()` now build SciPy sparse arrays**, the second step away from the `*_matrix` classes that the SciPy 2.0 development release deprecates. The transient heat solver, the electrostatic, steady electric and steady heat checks, the mechanics solution check and the Joule heat operator call `to_scipy_array()`, and `scipy_solve_dirichlet` views a sparse matrix it is given as the sparse array of the same format, sharing its data, so a caller's `csr_matrix` raises no SciPy deprecation warning inside the solve. Over the non-slow galerkin, simcase and meshine tests every solve, product and LU solve is bit-for-bit the same on SciPy 1.18.1, and the code runs on SciPy 1.11.2, the lowest supported version. The public assembly functions and `CooMatrix.to_scipy()` still return `csr_matrix`, and the waveguide mode system is unchanged. [Development guide](docs/development.md).

## 한국어

- `galerkin`: **남아 있던 내부 `CooMatrix.to_scipy()` 사용처가 이제 SciPy sparse 배열을 만듭니다.** SciPy 2.0 개발판이 폐기 예고한 `*_matrix` 클래스에서 벗어나는 둘째 단계입니다. 과도 열 풀이, 정전기·정상 전류·정상 열 점검, 역학 해 점검, Joule 열 연산자가 `to_scipy_array()`를 부르고, `scipy_solve_dirichlet`은 받은 sparse 행렬을 데이터를 공유하는 같은 형식의 sparse 배열로 보므로 호출자의 `csr_matrix`가 풀이 안에서 SciPy 폐기 경고를 내지 않습니다. galerkin·simcase·meshine의 non-slow 시험에서 모든 풀이·곱·LU 풀이가 SciPy 1.18.1에서 비트 단위로 같고, 지원 하한인 SciPy 1.11.2에서도 돌아갑니다. 공개 조립 함수와 `CooMatrix.to_scipy()`는 여전히 `csr_matrix`를 돌려주며, 도파로 모드 계는 바뀌지 않았습니다. [개발 안내](development.md).
