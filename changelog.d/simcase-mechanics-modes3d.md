# Added

## English

- `simcase`: **`mechanics.modes3d`, the lowest natural frequencies and mass-normalized mode shapes of a supported `3d` component** (kind `mechanics3d`, beside `mechanics.elasticity3d`). Each material gives E, ν and `mass_density`; supports are those of the 3D mechanics kinds; `mode_count` is 1 to 100. It solves `galerkin.solve_structural_modes_3d` on linear tetrahedra and adds `solve_modes3d`, `modes3d_supports` and `check_modes3d`. On a rod whose 3D solution is exact, the axial frequencies converge at second order and stay above the exact values; scikit-fem on the same mesh gives the same frequencies to 6e-14. [Reference comparison](docs/reference-comparisons.md#3d-structural-modes).

## 한국어

- `simcase`: **`mechanics.modes3d`, 지지된 `3d` 구성 요소의 가장 낮은 고유진동수와 질량 정규화 모드 형상**(종류 `mechanics3d`, `mechanics.elasticity3d`와 나란히). 재료마다 E, ν, `mass_density`를 주고, 지지는 3D 역학 종류와 같으며, `mode_count`는 1–100입니다. 선형 사면체에서 `galerkin.solve_structural_modes_3d`를 풀고 `solve_modes3d`, `modes3d_supports`, `check_modes3d`를 더합니다. 3D 해가 정확한 막대에서 축 진동수가 2차로 수렴하고 정확한 값보다 위에 머물며, 같은 메시의 scikit-fem과 6e-14까지 같은 진동수를 냅니다. [참조 비교](reference-comparisons.md#3d-구조-모드).
