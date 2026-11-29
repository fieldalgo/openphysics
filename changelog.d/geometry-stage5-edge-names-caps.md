# Fixed

## English

- `simcase`: **a polygon edge is not named like a cap in 3D** (stage 5, slice 2). Where a polygon is an extrude's profile, an edge named `bottom` or `top` is refused at parse (`E-VALUE-FORM`, at the edge): such a side carried the cap's name, so a selection on `p.top` took the cap and that side. A footprint polygon keeps any edge name: its sides are named one level deeper than the layer's caps. An edge named `z0` or `z1` now names its own side (`p.z0`); it was renamed to the cap's name. A 2D polygon keeps any edge name. [Profile parts in an extrude](docs/packages/simcase/geometry_document.md#25d-inside-a-3d-component).

## 한국어

- `simcase`: **3D에서 다각형 변이 뚜껑 이름을 갖지 않음**(5단계 슬라이스 2). 다각형이 압출의 프로파일이면 `bottom`이나 `top`이라는 변은 읽을 때 거부합니다(변에서 `E-VALUE-FORM`). 그런 옆면이 뚜껑 이름을 지녀 `p.top` 선택이 뚜껑과 그 옆면을 함께 골랐습니다. 발자국의 다각형은 어떤 변 이름이든 유지합니다. 그 옆면은 층의 뚜껑보다 한 단계 더 깊게 이름 붙습니다. `z0`나 `z1`라는 변은 이제 자기 옆면을 가리킵니다(`p.z0`). 예전에는 뚜껑 이름으로 바뀌었습니다. 2D 다각형은 어떤 변 이름이든 유지합니다. [압출의 프로파일 부분](packages/simcase/geometry_document.md#25d3d-구성-요소-안).
