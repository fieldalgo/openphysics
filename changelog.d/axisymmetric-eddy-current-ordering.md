# Changed

## English

- `galerkin`: **axisymmetric eddy-current solves need about a third of the factor memory.** Their symmetric matrices are factored with the symmetric ordering and diagonal pivots; on the coil-over-plate mesh with 105,000 unknowns the factor has 6.1 instead of 17.6 million nonzeros and takes about a quarter of the time. A solution whose backward error is above `1e-12` is solved again with the previous ordering and pivoting. Where the platform has extended precision (x86 Linux and Intel Macs) the solution is refined once with it, and the error of the solve falls from at most 3.4e-14 to 1.0e-16 in 300 cases from 0 to 100 MHz with relative permeability up to 1e4. [Axisymmetric eddy currents](docs/packages/galerkin/eddy_current_axisymmetric.md).

## 한국어

- `galerkin`: **축대칭 와전류 풀이의 인자 메모리가 약 3분의 1로 줄었습니다.** 대칭 행렬을 대칭용 순서와 대각 피벗으로 분해합니다. 미지수 105,000개인 판 위 코일 메시에서 인자의 0 아닌 수가 1,760만에서 610만으로 줄고, 분해 시간은 약 4분의 1입니다. 답의 후방 오차가 `1e-12`를 넘으면 이전 순서와 피벗으로 다시 풉니다. 확장 정밀도가 있는 플랫폼(x86 Linux, Intel Mac)에서는 그것으로 해를 한 번 정제합니다. 0~100 MHz, 비투자율 1e4까지의 300가지 경우에서 풀이의 오차가 최대 3.4e-14에서 1.0e-16으로 줄었습니다. [축대칭 와전류](packages/galerkin/eddy_current_axisymmetric.md).
