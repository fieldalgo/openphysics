# Changed

## English

- The CAD document version 16 draft answers Q4: `defeature` finds holes, fillets and chamfers by the worker's rules on the pinned kernel's public face classification (`common_axis`, `edge_circle`, `classify_point` to tell a hole from a boss, a normal comparison for tangency), removes each group with one `delete_faces` call, leaves spline-face features, variable-radius fillets, bosses, ribs and slots out of scope, and stores absolute sizes that Studio may propose from the mesh size (by default 0.05 h). The angle tolerance and the axis point stay open as Q4a.

## 한국어

- CAD 문서 16판 초안이 Q4에 답합니다: `defeature`는 고정 커널의 공개 면 분류 위의 작업기 규칙(`common_axis`, `edge_circle`, 구멍과 보스를 가르는 `classify_point`, 접함을 보는 법선 비교)으로 구멍, 필렛, 모따기를 찾고, 묶음마다 `delete_faces`를 한 번 불러 지우며, 스플라인 면의 형상, 가변 반지름 필렛, 보스, 리브, 슬롯은 범위 밖으로 둡니다. 크기는 절대 크기로 저장하며 Studio는 메시 크기에서 제안할 수 있습니다(기본 0.05 h). 각 허용오차와 축 위 점은 Q4a로 열어 둡니다.
