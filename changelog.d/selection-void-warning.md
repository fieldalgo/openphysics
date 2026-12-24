# Added

## English

- `simcase`: **`W-SELECTION-VOID` reports the faces that a selection `{"between": [A, "exterior"]}` leaves out.** `"exterior"` is the outside of the domain, so faces of A on void (a background or feature with `material: null`) were left out without a word: a block in an empty background, cooled on its "exterior", was cooled on 4 of its 24 mm². The warning gives the share left out and a selector that takes those faces too; `accept` on the component acknowledges it. The selection and all results are unchanged ([selector rules](docs/packages/simcase/geometry_document.md#selector-rules-frozen)).

## 한국어

- `simcase`: **선택 `{"between": [A, "exterior"]}`가 빼놓는 면을 `W-SELECTION-VOID`로 알립니다.** `"exterior"`는 도메인의 바깥이라, 빈 공간(`material: null`인 배경이나 피처)에 닿은 A의 면은 알림 없이 빠졌습니다. 빈 배경에 놓인 블록의 «바깥»을 냉각하면 24 mm² 중 4 mm²만 냉각됐습니다. 경고는 빠진 몫과, 그 면까지 고르는 선택을 적습니다. 구성 요소의 `accept`로 확인했다고 적을 수 있습니다. 선택과 결과는 그대로입니다([선택자 규칙](packages/simcase/geometry_document.md#선택자-규칙동결)).
