# Added

## English

- `simcase`: **Studio resolves each part's mesh settings of a CAD document version 15 run in one place.** `cadResolvedMeshSettings(doc, study, run)` gives, in the order electric, heat, structure, each part's target size and curve tolerance: its study's field where given, else the run's. It names the study each value comes from (a thermo-structural study's named heat study, a Joule study for its electric part) and whether it comes from the study or the run. A sweep resolves as the study it runs.

## 한국어

- `simcase`: **Studio가 CAD 문서 버전 15 실행의 부분마다 메시 설정을 한곳에서 정합니다.** `cadResolvedMeshSettings(doc, study, run)`는 전기, 열, 구조 순서로 각 부분의 목표 크기와 곡선 허용치를 줍니다. 스터디의 필드가 있으면 그것을, 없으면 실행의 것을 씁니다. 값이 오는 스터디(열-구조 스터디가 지정한 열 스터디, 전기 부분은 줄 발열 스터디)와 그 값이 스터디와 실행 가운데 어디서 왔는지도 밝힙니다. 훑기는 그것이 돌리는 스터디처럼 정해집니다.
