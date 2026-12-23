# Fixed

## English

- simcase: **a condition on a face the volume mesh gives no triangle is refused by name** (CAD document version 16 section 11). The refusal is `CAD_MESH_UNSUPPORTED` `no_triangle`, with the face and the condition, after meshing and before the solve, on the steady heat route and every study run at element order 1 and 2. Before, the solve failed and the user read "The steady heat worker did not finish." with no face named. It covers the conditions of the parts a run solves: electric, heat and structure.

## 한국어

- simcase: **볼륨 메시가 삼각형을 주지 않는 면의 조건은 이름을 대어 거부됩니다**(CAD 문서 버전 16 11절). 거부는 면과 조건을 담은 `CAD_MESH_UNSUPPORTED` `no_triangle`이며, 메시 뒤 풀이 전에, 정상 열 경로와 요소 차수 1과 2의 모든 연구 실행에서 일어납니다. 전에는 풀이가 실패해 사용자가 면 이름 없이 "The steady heat worker did not finish."를 보았습니다. 실행이 푸는 부분, 곧 전기, 열, 구조의 조건을 검사합니다.
