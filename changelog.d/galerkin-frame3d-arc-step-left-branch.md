# Fixed

## English

- galerkin: **an arc-length step of `solve_frame_3d_nonlinear` that left its branch at a critical point is repeated shorter.** A step whose critical-point indicators changed is repeated at half the arc length (down to `minimum`) when no arc-length state exists halfway along its chord, the first state the placement bisects to. On a shallow parabolic arch the default steps used to leave the branch there (an unplaced critical point, then limits at 1.04, −2.66, 2.69 and −1.13 and λ = 1 reached); they now give its one limit point, 0.893092, as short steps do. Paths without such a step are unchanged. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **임계점에서 가지를 떠난 `solve_frame_3d_nonlinear`의 호장법 걸음은 짧게 다시 풉니다.** 임계점 지표가 바뀐 걸음은, 위치 정하기가 처음 이분하는 곳인 현의 중간에 호장법 상태가 없으면 호장 절반으로(`minimum`까지) 다시 풉니다. 얕은 포물선 아치에서 기본 걸음은 그곳에서 가지를 떠났습니다(위치를 정하지 못한 임계점, 이어서 1.04, −2.66, 2.69, −1.13의 극한점과 λ = 1 도달). 이제는 짧은 걸음처럼 극한점 하나 0.893092를 줍니다. 그런 걸음이 없는 경로는 그대로입니다. [3D 골조](packages/galerkin/frame3d.md).
