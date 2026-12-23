# Fixed

## English

- `galerkin`: **`solve_st_venant_kirchhoff_2d` gives the same answer in any length unit.** Its round-off floor was 1e-13 E times the area, which does not have the units of the residual. In millimetres a small load fell below it at the start guess and returned exactly zero; in metres the same cantilever deflects by −5.37e-8 m. The floor is now the round-off level of the internal forces, 1e3 eps (λ + 2μ) ∫ |∇N|, and it applies only after one Newton update. This also affects the solid of `solve_fsi_steady_2d`. [2D FSI](docs/packages/galerkin/fsi.md#discretization-and-solution).

## 한국어

- `galerkin`: **`solve_st_venant_kirchhoff_2d`가 어떤 길이 단위에서도 같은 답을 줍니다.** 반올림 바닥값이 1e-13 E에 면적을 곱한 값이었는데, 이 값은 잔차와 단위가 다릅니다. 그래서 밀리미터 단위에서는 작은 하중이 시작 추정에서 이미 이 값 아래에 들어 정확히 0을 돌려주었습니다. 같은 외팔보가 미터 단위에서는 −5.37e-8 m 처집니다. 이제 바닥값은 내부 힘의 반올림 수준, 곧 1e3 eps (λ + 2μ) ∫ |∇N|이며, Newton 갱신을 한 번 한 뒤에만 적용합니다. 이 수정은 `solve_fsi_steady_2d`의 고체에도 해당합니다. [2D FSI](packages/galerkin/fsi.md#이산화와-풀이).
