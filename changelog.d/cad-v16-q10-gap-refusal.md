# Changed

## English

- The CAD document version 16 draft answers Q10 with the user's decision: two bodies without contact whose outer faces face each other closer than 0.1 times the smaller of their mesh sizes are refused before meshing with `CAD_MESH_UNSUPPORTED` `gap` (`bodies`, `gap_mm`, `limit_mm`, `area_mm2`, `faces`), and the message says to close the gap or set a mesh size that fits it. The check takes at most 200 000 surface samples per pair. A gap meant to be there is refused too; thin-film and gap elements are out of scope.

## 한국어

- CAD 문서 16판 초안이 사용자 결정으로 Q10에 답합니다: 접촉이 없는 두 바디의 바깥 면이 두 메시 크기 가운데 작은 것의 0.1배보다 가깝게 마주 보면 메시 전에 `CAD_MESH_UNSUPPORTED` `gap`(`bodies`, `gap_mm`, `limit_mm`, `area_mm2`, `faces`)으로 거부하며, 메시지는 틈을 닫거나 틈에 맞는 메시 크기를 정하라고 적습니다. 검사는 쌍마다 표면 표본을 많아야 200 000개 씁니다. 일부러 둔 틈도 거부하며, 박막 요소와 간극 요소는 범위 밖입니다.
