# Added

## English

- `simcase.richards2d_mesh` and `simcase.solve_richards2d`: the mesh that `run` meshes for a `flow.richards2d` document, checked after meshing as `run` checks it, and the solve on it (the resolution check's second solve included), so that a caller can bound the mesh before solving. The arrays equal `run`'s bit for bit, and the summary equals it but for the timing.

## 한국어

- `simcase.richards2d_mesh`와 `simcase.solve_richards2d`: `run`이 `flow.richards2d` 문서에 만드는 메시(메시를 만든 뒤 `run`처럼 확인함)와 그 위의 풀이(해상도 점검의 두 번째 풀이 포함)입니다. 부르는 쪽이 풀기 전에 메시의 크기를 제한할 수 있게 합니다. 배열은 `run`의 것과 비트까지 같고, 요약은 시간만 빼고 같습니다.
