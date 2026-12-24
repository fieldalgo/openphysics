# Fixed

## English

- galerkin: **above 3000 free unknowns, a negative-eigenvalue count that cannot be verified is "not determined", not a number.** `solve_frame_3d_nonlinear` counts the negative eigenvalues of K_s there among the 12 eigenvalues nearest zero; when all 12 are negative (or the eigensolver fails) the count used to be silently too small. Such a state now has count −1 and the new per-state flag `negative_eigenvalue_count_determined` False, and its critical points are found from the sign of det K alone. Dense counts are unchanged. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **자유 미지수 3000개 위에서 확인할 수 없는 음의 고유값 수는 숫자가 아니라 "정해지지 않음"입니다.** `solve_frame_3d_nonlinear`는 그곳에서 0에 가장 가까운 고유값 12개 가운데 K_s의 음의 고유값을 셉니다. 12개가 모두 음수이면(또는 고유값 풀이가 실패하면) 개수는 말없이 너무 작았습니다. 이제 그런 상태는 개수 −1과 새 상태별 표시 `negative_eigenvalue_count_determined` False를 가지며, 임계점은 det K의 부호만으로 찾습니다. 밀집 개수는 그대로입니다. [3D 골조](packages/galerkin/frame3d.md).
