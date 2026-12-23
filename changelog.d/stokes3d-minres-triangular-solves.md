# Changed

## English

- `galerkin`: `solve_stokes_3d(solver="minres")` sorts its triangular factors once and solves the velocity
  components that share a factor together, instead of having SciPy sort them again at every iteration. The
  iteration counts, residuals and results are the same to the bit; applying the preconditioner is about eight
  times faster at n = 8. [3D Stokes flow](docs/packages/galerkin/stokes3d.md).

## 한국어

- `galerkin`: `solve_stokes_3d(solver="minres")`가 삼각 인자를 한 번만 정렬하고, 인자를 함께 쓰는 속도
  성분을 한꺼번에 푼다. 전에는 SciPy가 반복마다 다시 정렬했다. 반복 수, 잔차, 결과는 비트까지 같고
  n = 8에서 전처리 적용이 약 8배 빠르다. [3D Stokes 유동](packages/galerkin/stokes3d.md).
