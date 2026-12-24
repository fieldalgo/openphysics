# Changed

## English

- `galerkin`: **2D Navier–Stokes flows spend less time on assembly.** The 2D flow solvers keep the sparsity of the convection matrices and the absolute values of the matrices that do not change, instead of making them again for every Newton solve and residual. The published square cylinder (`examples/simcase/published_square_cylinder_shedding.json`) steps about a sixth faster. The answers keep their bits.

## 한국어

- `galerkin`: **2D Navier–Stokes 유동의 조립 시간이 줄어듭니다.** 2D 유동 풀이가 대류 행렬의 희소 구조와 바뀌지 않는 행렬의 절댓값을 Newton 풀이와 잔차마다 다시 만들지 않고 간직합니다. 발표된 사각 기둥 문제(`examples/simcase/published_square_cylinder_shedding.json`)의 시간 단계가 6분의 1쯤 빨라집니다. 답은 비트까지 같습니다.
