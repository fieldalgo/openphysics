# Added

## English

- galerkin: **`solve_frame_3d_nonlinear` reruns a path that doubled back with half the step and says what it found.** When the doubling-back test fires on an arc-length path (state i back at state j) and the negative-eigenvalue counts at i and j agree, the engine logs one line and runs the path again from the start with half the step (half the first run's first and smallest arc lengths and its largest up to state i), up to 2 i states. The warning always stays and ends with the outcome: the rerun came back too, within 0.25 of the step of state j with the same count (the path may be a closed loop; not proved), or why not. With counts that differ no rerun is made. The record, with the rerun's time, factorizations and states, is `path_return`; the returned states are unchanged. `confirm_returns=False` switches the rerun off. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **`solve_frame_3d_nonlinear`가 되돌아간 경로를 반 걸음으로 다시 풀고 찾은 것을 말합니다.** 호장법 경로에서 되돌아감 검사가 걸리고(상태 i가 상태 j로 돌아옴) i와 j의 음의 고유값 수가 같으면, 엔진은 한 줄을 기록하고 걸음을 반으로 줄여(첫 풀이의 첫 호장과 가장 작은 호장, 그리고 상태 i까지의 가장 큰 호장의 절반) 최대 2 i 상태까지 경로를 처음부터 다시 풉니다. 경고는 언제나 남고, 결과로 끝납니다: 다시 푼 경로도 같은 수로 상태 j의 걸음 0.25 안으로 돌아왔음(닫힌 고리일 수 있으나 증명은 아님), 또는 그렇지 않은 까닭. 수가 다르면 다시 풀지 않습니다. 다시 풀기의 시간, 분해 수, 상태 수를 담은 기록은 `path_return`이고, 돌려주는 상태는 바뀌지 않습니다. `confirm_returns=False`로 끕니다. [3D 골조](packages/galerkin/frame3d.md).
