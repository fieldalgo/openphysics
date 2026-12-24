# Changed

## English

- `galerkin`: **first-order hexahedral solves that are factorised take half the memory and about a quarter of the time or less on large grids.** From about 7,000 cells on, couplings that are exactly zero were left out of the stiffness, which spoiled the elimination order. A bar of 36,663 unknowns went from 58 s to 4 s. Displacements agree to 1e-12.
- `simcase`: **`results.mesh_check` on hexahedra refuses fewer slender bodies.** Where the memory estimate by size does not fit, the entries of the factors are counted. A bar of 4,320 cells was refused as needing 6.6 GB; its check takes 2.3 GB and 28 s.

## 한국어

- `galerkin`: **분해로 푸는 차수 1 육면체의 큰 격자가 메모리는 절반, 시간은 4분의 1쯤이나 그 아래로 풀립니다.** 셀이 7,000개쯤을 넘으면 정확히 0인 결합이 강성 행렬에서 빠져 소거 순서를 망쳤습니다. 미지수 36,663개인 봉은 58초에서 4초가 되었습니다. 변위는 1e-12까지 같습니다.
- `simcase`: **육면체의 `results.mesh_check`가 긴 물체를 덜 거부합니다.** 크기로 낸 메모리 어림이 맞지 않으면 분해의 항을 셉니다. 셀 4,320개인 봉은 6.6 GB가 든다며 거부했지만, 검사에 2.3 GB와 28초가 듭니다.
