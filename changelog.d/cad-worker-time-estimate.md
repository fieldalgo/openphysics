# Fixed

## English

- Studio CAD: meshing refuses a model whose holes and pattern copies have more than 400 curved faces with `CAD_MESH_LIMIT` (`reason` `time`, with the `estimate` and the `limit`), as CAD document version 9 decided, instead of running into the worker's timeout. The worker counts the cylinders, cones, spheres and tori of each hole's tools and each pattern copy's before its boolean, in a replay for meshing only; free-form faces are not counted.

## 한국어

- Studio CAD: 구멍과 패턴 사본의 곡면이 400개를 넘는 모델은 메시 전에 `CAD_MESH_LIMIT`(`reason` `time`, `estimate`와 `limit` 포함)로 거부합니다. 작업기 시간 초과에 걸리기를 기다리지 않으며, CAD 문서 버전 9에서 정한 동작입니다. 작업기는 메시용 재생에서만 구멍 도구와 패턴 사본마다 불리언 전에 원통·원뿔·구·토러스를 셉니다. 자유 곡면은 세지 않습니다.
