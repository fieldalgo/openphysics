# Changed

## English

- `galerkin`: **3D transient eddy currents driven by a circuit factor many times faster.** `solve_transient_eddy_current_3d` now factors every step and Newton matrix with diagonal pivots, in a nested-dissection order on larger meshes, also with a current-driven conductor or a voltage-driven coil. A voltage-driven coil with 23,384 cotree unknowns factors in 0.53 s instead of 13 s, with 7.6 instead of 35 million stored entries. Smaller meshes gain a factor of about two. A factor that fails its checks is made again with partial pivoting, as before. Edge values change by at most 4.3e-9 of the largest, conductor voltages and coil currents by at most 2.1e-7, in the compared solves. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md).

## 한국어

- `galerkin`: **회로로 구동하는 3D 과도 와전류의 분해가 여러 배 빨라집니다.** `solve_transient_eddy_current_3d`가 걸음 행렬과 뉴턴 행렬을 모두 대각 피벗으로 분해합니다. 큰 메시에서는 중첩 분할 순서를 쓰며, 전류로 구동하는 도체와 전압으로 구동하는 코일이 있어도 같습니다. 코트리 미지수 23,384개인 전압 구동 코일의 분해가 13초에서 0.53초로, 저장하는 자리가 3,500만에서 760만으로 줄었습니다. 작은 메시는 약 2배 빨라집니다. 검사에 떨어진 분해는 전처럼 부분 피벗으로 다시 합니다. 견준 풀이에서 모서리 값은 가장 큰 값의 4.3e-9 이하, 도체 전압과 코일 전류는 2.1e-7 이하로 바뀝니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md).
