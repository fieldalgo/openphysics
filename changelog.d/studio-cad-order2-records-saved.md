# Fixed

## English

- Studio: **a project with a second-order structural run can be saved and opened.** Studio's record reader refused every order 2 record (its edge-node table, its longer displacement array and its `solver`), so saving such a project failed with "CAD sessions cannot contain incompatible solver runs." It now reads them as version 16 section 15.5 writes them, and still refuses a record whose arrays do not match its mesh or that has a key it does not know.

## 한국어

- Studio: **2차 구조 실행이 있는 프로젝트를 저장하고 열 수 있습니다.** Studio의 기록 판독기가 모든 2차 기록(모서리 절점 표, 더 긴 변위 배열, `solver`)을 거부해, 그런 프로젝트를 저장하면 "CAD sessions cannot contain incompatible solver runs."로 실패했습니다. 이제 버전 16 15.5절이 쓰는 대로 읽고, 배열이 메시와 맞지 않거나 모르는 키가 있는 기록은 여전히 거부합니다.
