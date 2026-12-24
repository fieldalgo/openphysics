# Changed

## English

- `galerkin`: **large 3D transient eddy currents driven by a circuit factor two to eighteen times faster.** With a current-driven conductor or a voltage-driven coil, `solve_transient_eddy_current_3d` now factors its step and Newton matrices in a nested-dissection order with diagonal pivots, from 12,000 unknowns and about 7 cells through the thinnest direction on. Order and checks included, one factorization was 2.0 to 17.7 times as fast on 17 matrices, 5.0 in the median. A factor that fails its checks is made again with partial pivoting. Smaller and thinner meshes keep their bits. In the compared solves edge values change by at most 3.6e-10 of the largest, conductor voltages and coil currents by at most 2.3e-7. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md).

## 한국어

- `galerkin`: **회로로 구동하는 큰 3D 과도 와전류의 분해가 2~18배 빨라집니다.** 전류로 구동하는 도체나 전압으로 구동하는 코일이 있을 때, `solve_transient_eddy_current_3d`가 걸음 행렬과 뉴턴 행렬을 중첩 분할 순서와 대각 피벗으로 분해합니다. 미지수 12,000개 이상이고 가장 얇은 방향이 약 7칸 이상일 때입니다. 순서와 검사까지 넣은 분해 한 번이 행렬 17개에서 2.0~17.7배, 가운뎃값 5.0배 빨랐습니다. 검사에 떨어진 분해는 부분 피벗으로 다시 합니다. 더 작거나 얇은 메시는 비트까지 그대로입니다. 견준 풀이에서 모서리 값은 가장 큰 값의 3.6e-10 이하, 도체 전압과 코일 전류는 2.3e-7 이하로 바뀝니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md).
