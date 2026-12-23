# Changed

## English

- `galerkin`: **axisymmetric eddy-current solves need about a third of the factor memory.** Their symmetric matrices are factored with the symmetric ordering and diagonal pivots; on the coil-over-plate mesh with 105,000 unknowns the factor has 6.1 instead of 17.6 million nonzeros and takes about a quarter of the time. A solution whose backward error is above `1e-12` is solved again with the previous ordering and pivoting. Results change by rounding: tested potentials agree with the previous ones to relative `1.3e-11`, most of them to `1e-12`; the largest differences are at relative permeability 100, where the previous solution is itself up to `9e-12` from the refined one. [Axisymmetric eddy currents](docs/packages/galerkin/eddy_current_axisymmetric.md).

## 한국어

- `galerkin`: **축대칭 와전류 풀이의 인자 메모리가 약 3분의 1로 줄었습니다.** 대칭 행렬을 대칭용 순서와 대각 피벗으로 분해합니다. 미지수 105,000개인 판 위 코일 메시에서 인자의 0 아닌 수가 1,760만에서 610만으로 줄고, 분해 시간은 약 4분의 1입니다. 답의 후방 오차가 `1e-12`를 넘으면 이전 순서와 피벗으로 다시 풉니다. 결과는 반올림만큼 바뀝니다. 시험한 퍼텐셜은 이전 값과 상대 `1.3e-11` 안, 대부분 `1e-12` 안에서 같습니다. 차이가 가장 큰 곳은 비투자율 100이며, 거기서는 이전 답도 반복 보정한 답과 최대 `9e-12` 다릅니다. [축대칭 와전류](packages/galerkin/eddy_current_axisymmetric.md).
