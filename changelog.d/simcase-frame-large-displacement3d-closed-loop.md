# Added

## English

- simcase: **`mechanics.frame_large_displacement3d` tells a closed loop from a path that doubled back.** When the engine's rerun with half the step confirms a return of an arc-length path (the same negative-eigenvalue count, the rerun back at the same state), the kind gives `I-PATH-CLOSED-LOOP` (info) at `physics.<e>.path`: "the path closes on itself at state i (back at state j): confirmed with half the step; a closed loop of the equilibrium path", with the rerun's cost. Otherwise `W-PATH-DOUBLED-BACK` stands and says why the rerun did not confirm it. The rerun's line is in the run's log. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **`mechanics.frame_large_displacement3d`가 닫힌 고리와 되돌아간 경로를 가립니다.** 엔진이 걸음을 반으로 줄여 다시 푼 경로가 호장법 경로의 돌아옴을 확인하면(같은 음의 고유값 수, 다시 푼 경로도 같은 상태로 돌아옴), 이 종류는 `physics.<e>.path`에 `I-PATH-CLOSED-LOOP`(정보)를 다시 풀기의 비용과 함께 냅니다: "the path closes on itself at state i (back at state j): confirmed with half the step; a closed loop of the equilibrium path". 그렇지 않으면 `W-PATH-DOUBLED-BACK`이 남고 다시 풀기가 왜 확인하지 못했는지 말합니다. 다시 풀기의 줄은 실행 기록에 있습니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md).
