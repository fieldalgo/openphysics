# Fixed

## English

- `simcase`: **`flow.transient_navier_stokes2d` and `flow.transient_navier_stokes3d` report an inlet that carries less than its velocity prescribes.** An inlet written after the walls lost 21 to 67 % of a duct's flow (two elements across it to one) at every time without notice. The warning `W-PRESCRIBED-FLOW` now says so with the time, and the summary gives `prescribed_flow` (`requested` and `actual` at every step). The solutions do not change. [Page](docs/packages/simcase/transient_flow.md#results).

## 한국어

- `simcase`: **`flow.transient_navier_stokes2d`와 `flow.transient_navier_stokes3d`가 지정한 속도보다 적게 들어오는 입구를 알립니다.** 벽보다 나중에 적은 입구는 덕트 유량의 21–67 %(가로지르는 요소가 두 개에서 한 개)를 모든 시각에 아무 말 없이 잃었습니다. 이제 `W-PRESCRIBED-FLOW` 경고가 시각과 함께 알리고, 요약이 `prescribed_flow`(단계마다의 `requested`와 `actual`)를 줍니다. 해는 바뀌지 않습니다. [문서](packages/simcase/transient_flow.md#결과).
