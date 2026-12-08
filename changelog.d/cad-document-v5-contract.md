# Added

## English

- Docs: **the planned CAD document version 5 contract** for stage 3 of Studio CAD, basic parametric modelling. It extends version 4 with sketches on built-in, explicit and face-attached planes with offsets; circles, arcs, construction curves and more constraints, with diagnostics that name free entities and conflicting or redundant constraints; an ordered feature list with extrude, revolve, hole and boolean features and new, join, cut and intersect operations; face sources and references for the new features through the kernel's exact face history (worker protocol 4); feature tree edits, moves, deletions and face drags, each one undo step; new refusal codes; upgrades from versions 1–4; and which files each implementation track owns. Meshing keeps the version 4 shape class and refuses other models with `CAD_MESH_UNSUPPORTED`. Studio does not read or write version 5 yet. [CAD document version 5](docs/packages/simcase/cad_document_v5.md).

## 한국어

- 문서: Studio CAD 3단계(기본 파라메트릭 모델링)를 위한 **계획된 CAD 문서 버전 5 계약**을 적었습니다. 버전 4에 내장·명시·면 위 평면과 띄운 거리 위의 스케치, 원·원호·보조 곡선과 더 많은 구속(자유로운 개체와 충돌·중복 구속을 알려 주는 진단 포함), 돌출·회전·구멍·불리언 피처와 새로 만들기·합치기·빼기·교집합 연산을 가진 순서 있는 피처 목록, 커널의 정확한 면 이력을 통한 새 피처의 면 출처와 참조(작업기 프로토콜 4), 실행 취소 한 단계씩인 피처 트리 편집·옮기기·지우기·면 끌기, 새 거부 코드, 버전 1–4에서 올리기, 구현 갈래별로 맡는 파일을 더합니다. 메시 생성은 버전 4의 형상 범위를 유지하고 다른 모델은 `CAD_MESH_UNSUPPORTED`로 거부합니다. Studio는 아직 버전 5를 읽거나 쓰지 않습니다. [CAD 문서 버전 5](packages/simcase/cad_document_v5.md).
