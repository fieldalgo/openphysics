# Added

## English

- `galerkin`: **Large-displacement frame paths can report progress and be ended by the caller.** `solve_frame_3d_nonlinear` takes `on_state`, a callable called as `on_state(index, load_factor)` after each converged state is kept. A non-empty string it returns ends the path there with `stop_reason` `"caller"` and every state so far kept; on the last state of a path the return value is ignored. Paths are the same with or without it. [Frames in 3D](docs/packages/galerkin/frame3d.md#geometrically-nonlinear-statics).

## 한국어

- `galerkin`: **큰 변위 골조의 경로가 진행 상황을 알리고, 호출한 쪽이 경로를 끝낼 수 있습니다.** `solve_frame_3d_nonlinear`가 `on_state`를 받습니다. 수렴 상태를 하나 보관할 때마다 `on_state(index, load_factor)`로 부르는 함수입니다. 비어 있지 않은 문자열을 돌려주면 경로가 거기서 끝나고 `stop_reason`은 `"caller"`이며 그때까지의 상태는 모두 남습니다. 경로의 마지막 상태에서는 돌려준 값을 무시합니다. 있든 없든 경로는 같습니다. [3D 골조](packages/galerkin/frame3d.md#기하-비선형-정해석).
