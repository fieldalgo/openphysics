# Fixed

## English

- `simcase`: **The backflow warning no longer blames a side around an inlet or around openings.** `W-BACKFLOW-TEMPERATURE` of `thermal.buoyant2d`, `thermal.transient_buoyant2d` and `thermal.conjugate2d` judged every boundary name, so a geometry side around a selection counted the air a fan blows in through that selection (`left` around a fan), or the air through two openings that both have a temperature (`top` around them), as fluid entering without a temperature. It now judges the names the document gives a flow condition (a traction or a prescribed velocity), on their edges that no prescribed temperature covers, so a side around selections is judged through them. Fluid coming back in through an open outlet without a temperature, or through a velocity boundary without one, is still warned. `thermal.conjugate3d` judges its names as a whole. Results are unchanged. [Diagnostics](docs/packages/simcase/buoyant_flow.md#diagnostics-and-errors).

## 한국어

- `simcase`: **역류 경고가 더는 입구나 열림을 둘러싼 옆변을 탓하지 않습니다.** `thermal.buoyant2d`, `thermal.transient_buoyant2d`, `thermal.conjugate2d`의 `W-BACKFLOW-TEMPERATURE`는 모든 경계 이름을 판정했기 때문에, 선택을 둘러싼 형상의 옆변이 그 선택으로 팬이 불어 넣는 공기(팬을 둘러싼 `left`)나 둘 다 온도가 있는 두 열림으로 드나드는 공기(그것을 둘러싼 `top`)를 온도 없이 들어오는 유체로 셌습니다. 이제 문서가 유동 조건(견인력이나 지정 속도)을 준 이름을, 지정 온도가 덮지 않는 그 변에서 판정하므로 선택을 둘러싼 옆변은 그 선택으로 판정합니다. 온도 없는 열린 출구나 속도 경계로 되돌아 들어오는 유체는 여전히 경고합니다. `thermal.conjugate3d`는 이름을 통째로 판정합니다. 결과는 바뀌지 않습니다. [진단](packages/simcase/buoyant_flow.md#진단과-오류).
