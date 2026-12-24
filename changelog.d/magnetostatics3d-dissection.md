# Changed

## English

- `galerkin`: **direct 3D magnetostatic solves and their derivatives factor faster and in less memory.** On all but small, thin and slender meshes the cotree block is factored in a nested-dissection order made from the edge midpoints, in the linear solve, in every Newton step and in both passes of the JAX and PyTorch derivatives. On a toroid of 94,080 tetrahedra a solve went from 26 to 6.7 s and its JAX gradient from 164 to 35 s. Results change by rounding, at most `3.5e-11` of the largest value in the tests except for a permeability ratio of `1e6` (`8.6e-7` in the potential), where both solutions are less accurate than `1e-10`. A factor that fails its pivot test or check solve is made again as before. Small, thin and slender meshes keep the previous factor and the same bits. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md).

## 한국어

- `galerkin`: **3D 정자기의 직접 풀이와 그 미분이 더 빨리, 더 적은 메모리로 분해됩니다.** 작거나 얇거나 가는 메시가 아니면 선형 풀이, 모든 뉴턴 걸음, JAX와 PyTorch 미분의 두 풀이에서 코트리 블록을 모서리 중점으로 만든 중첩 분할 순서로 분해합니다. 사면체 94,080개의 토로이드에서 풀이가 26초에서 6.7초로, JAX 기울기가 164초에서 35초로 줄었습니다. 결과는 반올림만큼 바뀝니다. 시험에서 가장 큰 값의 `3.5e-11` 이하이고, 투자율 비가 `1e6`인 시험만 퍼텐셜이 `8.6e-7` 다릅니다. 이 시험에서는 두 풀이 모두 `1e-10`보다 부정확합니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 방식으로 다시 합니다. 작거나 얇거나 가는 메시는 이전의 분해와 비트를 그대로 둡니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md).
