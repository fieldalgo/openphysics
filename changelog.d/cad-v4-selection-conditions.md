# Added

## English

- `simcase`: **Studio's version 4 face selections and fixed-temperature conditions over face sets**, ready for when Studio reads version 4. A click selects a face and Shift, Ctrl or Cmd adds or removes one, in the 3D view and in the face list; one Apply puts one temperature on the selection. A split or merge transfers conditions with rules 1–5 of the contract in the same step, maps earlier candidates through the change and drops vanished ones. A face in two conditions is refused with `CAD_CONDITION_OVERLAP`. An unresolved item is resolved onto selected faces or, by an explicit choice, onto all its candidates; deleting a condition is always possible and removes its unresolved items. An unresolved condition refuses meshing and solving in Studio and on the heat route with `CAD_UNRESOLVED`, naming the condition and face. Version 1–3 documents behave as before. A randomized check of 300 split, merge, apply, resolve and delete sequences confirms that no condition ever covers surface the user did not choose. [CAD document version 4](docs/packages/simcase/cad_document_v4.md#6-conditions-and-their-face-sets).

## 한국어

- `simcase`: **Studio의 버전 4 면 선택과 면 집합 위의 고정 온도 조건**을 준비했습니다. Studio가 버전 4를 읽게 되면 쓰입니다. 3D 보기와 면 목록에서 클릭은 면 하나를 선택하고 Shift, Ctrl, Cmd를 누른 클릭은 면을 더하거나 뺍니다. 적용 한 번으로 선택한 면에 온도 하나를 줍니다. 분할이나 병합은 같은 단계에서 계약의 규칙 1–5로 조건을 옮기고, 이전 후보를 변경에 따라 옮기며 사라진 후보는 버립니다. 한 면이 두 조건에 들어가면 `CAD_CONDITION_OVERLAP`으로 거부합니다. 미해결 항목은 선택한 면으로, 또는 명시적으로 고를 때 후보 면 모두로 해결합니다. 조건 삭제는 언제나 할 수 있고 그 미해결 항목도 함께 지웁니다. 미해결 조건이 있으면 Studio와 열해석 경로가 메시 생성과 해석을 `CAD_UNRESOLVED`로 거부하고 조건과 면을 알려 줍니다. 버전 1–3 문서는 예전처럼 동작합니다. 분할·병합·적용·해결·삭제를 섞은 무작위 순서 300개로 어떤 조건도 사용자가 고르지 않은 면을 덮지 않음을 확인했습니다. [CAD 문서 버전 4](packages/simcase/cad_document_v4.md#6-조건과-면-집합).
