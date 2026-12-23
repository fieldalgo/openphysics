# Added

## English

- `galerkin`: **a straight interface for the 2D FSI solvers.** With `straight_interface=True`, `solve_fsi_steady_2d` and `solve_transient_fsi_2d` tie the solid's interface edge midpoints to their chords by reducing its degrees of freedom. The solid's interface trace is then the fluid's, and the fluid's force reaches the solid through the transpose of the velocity transfer, which does no work of its own. `solve_st_venant_kirchhoff_2d` gains `straight_edges` for the same tie on any boundary tags. Off by default; the default results are unchanged bit for bit. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **2D FSI 풀이기에 곧은 경계면을 더했습니다.** `straight_interface=True`이면 `solve_fsi_steady_2d`와 `solve_transient_fsi_2d`가 고체의 자유도를 줄여 경계면 변 중점을 현에 묶습니다. 그러면 고체의 경계면 흔적이 유체의 것과 같아지고, 유체의 힘은 속도 전달의 전치를 거쳐 고체에 걸립니다. 이 전달 자체는 일을 하지 않습니다. `solve_st_venant_kirchhoff_2d`에는 아무 경계 태그에나 같은 묶음을 거는 `straight_edges`가 생겼습니다. 기본은 꺼짐이며, 기본 결과는 비트까지 그대로입니다. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
