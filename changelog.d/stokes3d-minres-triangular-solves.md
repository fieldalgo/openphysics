# Changed

## English

- `galerkin`: `solve_stokes_3d(solver="minres")` is about five times faster at 115,700 unknowns, with the same results to the bit. Its triangular factors are sorted once and components that share a factor are solved together; SciPy copied and sorted them again at every iteration. [3D Stokes flow](docs/packages/galerkin/stokes3d.md).

## 한국어

- `galerkin`: `solve_stokes_3d(solver="minres")`가 115,700 미지수에서 약 5배 빨라졌고 결과는 비트까지 같습니다. 삼각 인자를 한 번만 정렬하고, 인자를 함께 쓰는 성분은 한꺼번에 풉니다. 전에는 SciPy가 반복마다 복사해 다시 정렬했습니다. [3D Stokes 유동](packages/galerkin/stokes3d.md).
