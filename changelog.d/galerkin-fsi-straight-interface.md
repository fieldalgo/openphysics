# Added

## English

- `galerkin`: **a straight interface for the 2D FSI solvers.** With `straight_interface=True`, `solve_fsi_steady_2d` and `solve_transient_fsi_2d` tie the solid's interface edge midpoints to their chords by reducing its degrees of freedom. The solid's interface trace is then the fluid's, and the fluid's force reaches the solid through the transpose of the velocity transfer, which does no work of its own. `solve_st_venant_kirchhoff_2d` gains `straight_edges` for the same tie on any boundary tags. Validated as an option: the energy no longer grows when the time step is refined (E stable down to Δt 0.0003125), M within 0.63 % and FSI1 within its tolerances. Its cost is a linear trace of the solid's interface, small on square cells (0.58 % at four elements through the thickness) and 22 % on the 4:1 plate of the plate cavity; it warns above an aspect ratio of 2 of a wetted solid triangle. Use it for time-dependent runs with square wetted cells. Off by default; the default results are unchanged bit for bit. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **2D FSI 풀이기에 곧은 경계면을 더했습니다.** `straight_interface=True`이면 `solve_fsi_steady_2d`와 `solve_transient_fsi_2d`가 고체의 자유도를 줄여 경계면 변 중점을 현에 묶습니다. 그러면 고체의 경계면 흔적이 유체의 것과 같아지고, 유체의 힘은 속도 전달의 전치를 거쳐 고체에 걸립니다. 이 전달 자체는 일을 하지 않습니다. `solve_st_venant_kirchhoff_2d`에는 아무 경계 태그에나 같은 묶음을 거는 `straight_edges`가 생겼습니다. 선택지로 검증했습니다. 시간 간격을 줄여도 에너지가 더는 커지지 않고(E가 Δt 0.0003125까지 안정), M은 0.63 % 이내, FSI1은 허용 오차 안입니다. 대가는 고체 경계면 흔적이 선형이 된다는 점으로, 정사각 요소에서는 작고(두께 방향 요소 넷에서 0.58 %) 판-공동 사례의 4:1 판에서는 22 %입니다. 젖은 고체 삼각형의 가로세로비가 2를 넘으면 경고합니다. 정사각 젖은 요소로 시간에 따른 계산을 할 때 쓰십시오. 기본은 꺼짐이며, 기본 결과는 비트까지 그대로입니다. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
