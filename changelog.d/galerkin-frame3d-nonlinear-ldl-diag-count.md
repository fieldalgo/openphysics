# Changed

## English

- galerkin: **above 3000 free unknowns the large-displacement frame solver counts negative eigenvalues from an LDLᵀ with diagonal pivots first.** SuperLU with a symmetric ordering in its symmetric mode (the new `core.solve.diagonal_pivot_factor`, beside `spd_splu`) gives the count as the negative pivots when it kept the diagonal, no pivot is zero, the pivot growth is at most 1e8 and a random solve has a backward error of at most 1e-10 (`inertia_method` "ldl-diag"); otherwise, or when SuperLU reports that factor exactly singular, the verified Lanczos count. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **자유 미지수 3000개 위에서 큰 변위 골조 풀이는 음의 고유값 수를 먼저 대각 피벗 LDLᵀ에서 셉니다.** 대칭 순서와 대칭 모드의 SuperLU(새 `core.solve.diagonal_pivot_factor`, `spd_splu` 옆)가 대각을 지켰고, 0인 피벗이 없고, 피벗 증가가 1e8 이하이며, 무작위 풀이의 후방 오차가 1e-10 이하이면 음의 피벗 수가 개수입니다(`inertia_method` "ldl-diag"). 그렇지 않거나 SuperLU가 그 분해를 정확히 특이하다고 하면 확인된 Lanczos 개수를 씁니다. [3D 골조](packages/galerkin/frame3d.md).
