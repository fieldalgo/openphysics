# Fixed

## English

- `galerkin`: **reduced-basis POD keeps the same number of modes on every platform.** `reduce_steady_heat(..., method="pod")` took its singular values from the eigenvalues of the snapshot Gram matrix. There, a mode that is not present at all (true singular value about 6e-16 of the largest) came out as rounding of about √ε, 5.4e-9 of the largest on Linux. On Windows it rose above a tolerance of 1e-8, so a fourth mode was kept where Linux and macOS kept three. POD now orthonormalizes the snapshots in the X inner product (Gram–Schmidt twice; a snapshot already in the span adds no column) and takes the SVD of the small R. That rounding is of order ε, and a snapshot set of rank 3 gives exactly three singular values. Accuracy results and the pyMOR comparison are unchanged at their stated digits. [Reduced-basis steady heat](docs/packages/galerkin/reduced_basis.md#inputs).

## 한국어

- `galerkin`: **축소 기저 POD가 모든 플랫폼에서 같은 수의 모드를 남깁니다.** `reduce_steady_heat(..., method="pod")`는 특잇값을 스냅숏 Gram 행렬의 고윳값에서 구했습니다. 그 방식에서는 실제로 없는 모드(실제 특잇값이 최댓값의 약 6e-16)가 √ε 수준의 반올림, Linux에서 최댓값의 5.4e-9로 나왔습니다. Windows에서는 이 값이 허용치 1e-8을 넘어, Linux·macOS가 세 개를 남길 때 네 번째 모드를 남겼습니다. 이제 POD는 스냅숏을 X 내적으로 직교정규화하고(Gram–Schmidt 두 번, 이미 펼쳐진 공간 안의 스냅숏은 열을 더하지 않음) 작은 R의 SVD를 구합니다. 그 반올림은 ε 수준이며, 계수가 3인 스냅숏 집합은 특잇값을 정확히 세 개 줍니다. 정확도 결과와 pyMOR 비교는 적어 둔 자릿수에서 그대로입니다. [축소 기저 정상 열](packages/galerkin/reduced_basis.md#입력).
