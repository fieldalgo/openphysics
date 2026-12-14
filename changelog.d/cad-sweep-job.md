# Added

## English

- Studio CAD: **sweep runs** (CAD document version 12, draft). `POST /api/model3d/cad/runs` with a sweep's ID runs its points in the order of their values: each point is checked, meshed (reusing a mesh with the same key) and solved with its own 900 s limit. A refused point is recorded with its code, path and params, and the next one runs. The status adds `point` and `points`. Cancelling keeps the finished points and marks the rest `cancelled`; with no finished point, nothing is kept. The `cad-sweep-v1` record holds each point's value, status, mesh key, mesh counts and summary, with `measured` per point.

## 한국어

- Studio CAD: **스윕 실행** 추가(CAD 문서 버전 12 초안). `POST /api/model3d/cad/runs`에 스윕 ID를 주면 값 순서대로 점을 실행합니다. 점마다 검사하고, 메시하고(같은 키의 메시는 재사용), 900 s 한도로 풉니다. 거부된 점은 코드·경로·params와 함께 기록하고 다음 점을 실행합니다. 상태에 `point`와 `points`가 더해집니다. 취소하면 끝난 점은 남기고 나머지를 `cancelled`로 표시하며, 끝난 점이 없으면 아무것도 남기지 않습니다. `cad-sweep-v1` 기록은 점마다 값·상태·메시 키·메시 수·요약을 담고, 점별 `measured`를 둡니다.
