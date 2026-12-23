# Fixed

## English

- `simcase`: **`thermal.buoyant2d` and `thermal.transient_buoyant2d` report an inlet that carries less than its velocity prescribes.** With one element across a duct between two solids a third of the flow was missing without notice. The warning `W-PRESCRIBED-FLOW` now says so, as on the flow documents, and the summary gives `prescribed_flow` (`requested` and `actual`). The solutions do not change. [Page](docs/packages/simcase/buoyant_flow.md#diagnostics-and-errors).

## 한국어

- `simcase`: **`thermal.buoyant2d`와 `thermal.transient_buoyant2d`가 지정한 속도보다 적게 들어오는 입구를 알립니다.** 두 고체 사이의 덕트를 요소 하나가 가로지르면 유량의 3분의 1이 아무 말 없이 사라졌습니다. 이제 유동 문서처럼 `W-PRESCRIBED-FLOW` 경고가 이를 알리고, 요약이 `prescribed_flow`(`requested`와 `actual`)를 줍니다. 해는 바뀌지 않습니다. [문서](packages/simcase/buoyant_flow.md#진단과-오류).
