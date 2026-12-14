# Added

## English

- `meshine`: `generate(..., on_progress=callback)` reports each refinement round (from 1) and the current vertex count before its triangulation, and `max_points=None` turns the point cap off for that call. The defaults are unchanged (`max_points=300_000`, no callback), and a callback does not change the mesh under any `candidate_order`. A callback that is not callable raises `ValueError`; an exception it raises stops meshing. [Meshine overview](docs/packages/meshine/overview.md).

## 한국어

- `meshine`: `generate(..., on_progress=callback)`이 세분 단계(1부터)마다 삼각분할 전에 단계 번호와 현재 꼭짓점 수를 알려 주고, `max_points=None`은 그 호출에서 점 수 상한을 끕니다. 기본값은 그대로이고(`max_points=300_000`, 콜백 없음), 콜백은 어느 `candidate_order`에서도 메시를 바꾸지 않습니다. 호출할 수 없는 콜백은 `ValueError`를 내고, 콜백이 낸 예외는 메시 생성을 멈춥니다. [Meshine 개요](packages/meshine/overview.md).
