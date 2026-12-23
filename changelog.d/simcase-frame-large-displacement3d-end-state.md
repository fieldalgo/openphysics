# Added

## English

- simcase: **`mechanics.frame_large_displacement3d` says whether the end state is stable.** The record gains `negative_eigenvalue_count` (S,), the summary `end_state` (`"stable"`, `"unstable"` or `"not determined"`, never stable when unknown) with a note in English and Korean, and the headline the same words. An arc-length path that reaches its stop condition or the full load on an unstable state, having started stable, warns `W-PATH-END-UNSTABLE`: "the final state is unstable: a real structure held by this load would not stay there; the path may also have changed branch"; an end count that could not be verified says that the final state's stability was not determined. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md#results).

## 한국어

- simcase: **`mechanics.frame_large_displacement3d`가 끝 상태가 안정한지 말합니다.** 기록에 `negative_eigenvalue_count` (S,)가, 요약에 `end_state`(`"stable"`, `"unstable"`, `"not determined"`; 모르면 안정으로 세지 않음)와 영어·한국어 노트가, 첫 줄에 같은 말이 더해집니다. 안정하게 시작한 호장법 경로가 불안정한 상태로 멈춤 조건이나 전체 하중에 이르면 `W-PATH-END-UNSTABLE`을 냅니다: "마지막 상태가 불안정함: 이 하중을 받는 실제 구조는 그 상태에 머물지 않음. 경로가 가지를 바꾸었을 수도 있음". 끝의 개수를 확인할 수 없으면 마지막 상태의 안정성이 정해지지 않았다고 말합니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md#결과).
