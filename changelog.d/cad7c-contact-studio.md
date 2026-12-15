# Added

## English

- `simcase`: **Studio lists the contact pairs after a part is replaced or a STEP file imported again, and warns before a run while any is unconfirmed.** Replacing an instance's part or a kept STEP file (the new Replace… beside each file) lists every contact pair with its status, the state the next run will use and both areas, `changed` and `ambiguous` rows first, each with Keep separated and Make bonded; choosing either confirms the row. On opening a document, every interface entry whose bodies no longer touch is listed `inert`, with Remove. While pairs are unconfirmed, the study panel shows `CAD_CONTACT_UNCONFIRMED`, for example "ambiguous → bonded (default)", beside the estimate; it never blocks the run, and the run's record keeps the pairs. A `changed` row that is not confirmed before saving is not flagged again after a reopen, and Studio says so. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **부품을 교체하거나 STEP 파일을 다시 가져온 뒤 Studio가 접촉 쌍을 적고, 확인하지 않은 쌍이 있으면 실행 전에 경고합니다.** 인스턴스의 부품이나 문서에 담긴 STEP 파일(파일마다 새로 생긴 교체… 버튼)을 바꾸면 모든 접촉 쌍을 상태, 다음 실행이 쓸 상태, 전후 넓이와 함께 적습니다. `changed`와 `ambiguous` 행이 먼저 오고, 행마다 분리 유지와 접합을 고를 수 있으며 어느 쪽을 골라도 그 행은 확인됩니다. 문서를 열면 두 몸체가 더는 닿지 않는 경계면 항목을 `inert`로 적고 제거를 제공합니다. 확인하지 않은 쌍이 있는 동안 스터디 패널은 추정 옆에 `CAD_CONTACT_UNCONFIRMED`를 보입니다(예: "모호함 → 접합(기본값)"). 실행을 막지 않으며, 실행 기록은 그 쌍을 남깁니다. 저장 전에 확인하지 않은 `changed` 행은 다시 열면 다시 표시되지 않으며, Studio가 이를 알려 줍니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
