# Added

## English

- Tests: **stored basix values for the second-order 3D driven lossy waveguide.** A record in `tests/galerkin/reference_values/fenics-basix/` (with an NPZ payload) holds S11, S21 and E at every tetrahedron centroid on the m = 4 Kuhn mesh (TE10 drive at 10 GHz, ε_r = 2.0 + 0.1i block, first-order port conditions) for second-order Nédélec elements, solved with basix 0.11.0's degree-2 basis tables and an independent assembly and direct solve. basix (PyPI distribution `fenics-basix`) is listed as a stored-only reference tool; it is not a dependency. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **2차 3D 구동 손실 도파관의 basix 저장값.** `tests/galerkin/reference_values/fenics-basix/`의 레코드(NPZ 페이로드)에 m = 4 Kuhn 메시(10 GHz TE10 구동, ε_r = 2.0 + 0.1i 블록, 1차 포트 조건)의 2차 Nédélec 요소 S11, S21과 모든 사면체 중심의 E를, basix 0.11.0의 2차 기저표와 독립 조립·직접 풀이로 계산한 값을 담았습니다. basix(PyPI 배포 `fenics-basix`)는 저장값 전용 레퍼런스 도구로 목록에 올렸고 의존성이 아닙니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
