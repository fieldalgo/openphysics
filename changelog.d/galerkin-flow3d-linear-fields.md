# Added

## English

- `galerkin`: **The 3D flow results report their linear solves.** `Stokes3DResult` gains `linear_iterations` and `linear_relative_residual` (the MINRES count and true relative residual of `solver="minres"` and `"minres-amg"`), and `NavierStokes3DResult` and `TransientNavierStokes3DResult` gain `linear_iterations` (the GMRES count of every linear solve of `solver="gmres"`, in order). All are `None` for the direct solve, whose results are unchanged bit for bit. [3D Stokes](docs/packages/galerkin/stokes3d.md), [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md).

## 한국어

- `galerkin`: **3D 유동 결과가 선형 풀이를 보고합니다.** `Stokes3DResult`에 `linear_iterations`와 `linear_relative_residual`(`solver="minres"`·`"minres-amg"`의 MINRES 반복 수와 실제 상대 잔차)이, `NavierStokes3DResult`와 `TransientNavierStokes3DResult`에 `linear_iterations`(`solver="gmres"`의 선형 풀이마다의 GMRES 반복 수, 차례대로)가 생깁니다. 직접 풀이에서는 모두 `None`이고 결과는 비트 단위로 그대로입니다. [3D Stokes](packages/galerkin/stokes3d.md), [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md).
