# Added

## English

- simcase: **`mechanics.frame_large_displacement3d` says what a rerun with half the step found after a doubling back.** `W-PATH-DOUBLED-BACK` is always given when the engine's doubling-back test fires, and ends with the rerun's outcome and cost: it came back too (the path may be a closed loop of the equilibrium path; this does not prove it), it did not and why, or no rerun was made because the negative-eigenvalue counts of the two states differ. The rerun's line is in the run's log. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **`mechanics.frame_large_displacement3d`가 되돌아감 뒤에 반 걸음으로 다시 푼 경로가 찾은 것을 말합니다.** 엔진의 되돌아감 검사가 걸리면 `W-PATH-DOUBLED-BACK`이 언제나 나오며, 다시 풀기의 결과와 비용으로 끝납니다: 다시 푼 경로도 돌아옴(평형 경로의 닫힌 고리일 수 있으나 증명은 아님), 돌아오지 않음과 그 까닭, 또는 두 상태의 음의 고유값 수가 달라 다시 풀지 않음. 다시 풀기의 줄은 실행 기록에 있습니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md).
