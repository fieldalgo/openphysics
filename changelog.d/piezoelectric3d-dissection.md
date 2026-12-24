# Changed

## English

- `galerkin`: **3D piezoelectric solves factor faster, into smaller factors.** The static, harmonic and modal matrices are symmetric; except on small and slender meshes they are now factored with diagonal pivots in a nested-dissection order made from the node positions, once for all the frequencies of a harmonic solve. The second-order manufactured case with 48,668 unknowns, with its half-size mesh, went from 70 to 17 s, and one factor of 18,207 unknowns with losses from 42 to 18 million entries. Results change by rounding (at most `1.4e-13` of the largest value in the static tests; the non-zero natural frequencies by `1.5e-11`; more in thin plates, where both solutions are less accurate: `4e-9` at a length of 100 thicknesses). A factor that fails its pivot test or check solve is made again as before. Small and slender meshes keep the previous factor and the same bits. [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md).

## 한국어

- `galerkin`: **3D 압전 풀이가 더 빨리, 더 작은 인자로 분해됩니다.** 정적·조화·모드 풀이의 행렬은 대칭입니다. 작거나 가는 메시가 아니면 이제 절점 위치로 만든 중첩 분할 순서와 대각 피벗으로 분해하며, 조화 풀이에서는 모든 주파수에 순서를 한 번만 만듭니다. 미지수 48,668개인 2차 제조해와 절반 크기 메시의 시험이 70초에서 17초로, 손실이 있는 미지수 18,207개의 인자 하나가 4,200만에서 1,800만 성분으로 줄었습니다. 결과는 반올림만큼 바뀝니다(정적 시험에서 가장 큰 값의 `1.4e-13` 이하, 0이 아닌 고유 진동수는 `1.5e-11` 이하. 두 풀이 모두 덜 정확한 얇은 판에서는 더 커서, 길이가 두께의 100배일 때 `4e-9`). 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 방식으로 다시 합니다. 작거나 가는 메시는 이전의 분해와 비트를 그대로 둡니다. [3D 압전](packages/galerkin/piezoelectric3d.md).
