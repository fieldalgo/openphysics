# Added

## English

- `simcase`: **the CAD worker gives the patch of each contact (worker protocol 10).** Each touching pair in a part document's or an assembly's reply now carries `patches`, one per face of the first body touching a face of the second, in the order of that body's faces: its exact area, its area centroid in the model's coordinates, its normal (a plane's outward normal from the first body, a cylinder's axis, otherwise the area-weighted mean outward normal or `null` where it cancels) and its surface kind (`plane`, `cylinder` or `other`). Studio needs it to match the contacts of an assembly before and after a part is replaced (CAD stage 7c). Model replies move from protocols 8 and 9 to 10; the STEP requests keep protocol 8. Checked against closed forms: a partial plane contact, an L touching a box on two faces, a shaft in part of a hole (centroid on the axis), a frustum in a conical seat (mean normal on the axis, centroid at h(r₁+2r₂)/(3(r₁+r₂))) and a placed assembly. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **CAD 작업기가 접촉마다 그 접촉 패치를 줍니다(작업기 프로토콜 10).** 부품 문서와 조립체 응답의 접촉 쌍마다 이제 `patches`가 있습니다. 첫 몸체의 면이 둘째 몸체의 면과 닿는 곳마다 하나씩, 첫 몸체의 면 순서로 정확한 넓이, 모델 좌표의 넓이 중심, 법선(평면은 첫 몸체에서 바깥으로 향하는 법선, 원통은 축, 그 밖에는 넓이 가중 평균 바깥 법선이고 상쇄되면 `null`), 곡면 종류(`plane`, `cylinder`, `other`)를 줍니다. Studio는 부품을 교체하기 전과 뒤의 조립체 접촉을 맞추는 데 이것을 씁니다(CAD 7c단계). 모델 응답은 프로토콜 8과 9에서 10으로 바뀌고, STEP 요청은 프로토콜 8을 유지합니다. 닫힌 꼴과 비교했습니다: 부분 평면 접촉, 상자와 두 면에서 닿는 L자, 구멍 일부에 들어간 축(중심이 축 위), 원뿔 자리에 놓인 원뿔대(평균 법선이 축 방향, 중심 h(r₁+2r₂)/(3(r₁+r₂))), 배치한 조립체. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
