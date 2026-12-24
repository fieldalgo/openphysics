# Added

## English

- galerkin: **`solve_frame_3d_nonlinear` tells a closed loop from a path that doubled back.** When the doubling-back test fires on an arc-length path (state i back at state j), the engine logs one line and runs the path again from the start with half the step (half the first run's first, smallest and largest arc lengths), up to 2 i states. When the negative-eigenvalue counts at i and j agree and the rerun comes back too, within 0.25 of the step of state j, the return is a confirmed closed loop and the warning is taken out; otherwise it stands, with the reason. The record, with the rerun's time, factorizations and states, is `path_return`; the returned states are unchanged. `confirm_returns=False` switches the rerun off. `mechanics.frame_large_displacement3d` gives `I-PATH-CLOSED-LOOP` for a confirmed loop. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **`solve_frame_3d_nonlinear`가 닫힌 고리와 되돌아간 경로를 가립니다.** 호장법 경로에서 되돌아감 검사가 걸리면(상태 i가 상태 j로 돌아옴) 엔진은 한 줄을 기록하고, 걸음을 반으로 줄여(첫 풀이의 첫, 가장 작은, 가장 큰 호장의 절반) 최대 2 i 상태까지 경로를 처음부터 다시 풉니다. i와 j의 음의 고유값 수가 같고 다시 푼 경로도 상태 j의 걸음 0.25 안으로 돌아오면 확인된 닫힌 고리이며 경고를 뺍니다. 그렇지 않으면 경고가 이유와 함께 남습니다. 다시 풀기의 시간, 분해 수, 상태 수를 담은 기록은 `path_return`이고, 돌려주는 상태는 바뀌지 않습니다. `confirm_returns=False`로 끕니다. `mechanics.frame_large_displacement3d`는 확인된 고리에 `I-PATH-CLOSED-LOOP`을 냅니다. [3D 골조](packages/galerkin/frame3d.md).
