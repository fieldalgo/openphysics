# Fixed

## English

- `simcase`: on a `3d` component that holds only a `layers` feature, `I-THIN-LAYER`'s hint named `mesh.controls`, which acts on no such component. It now names what works there: "…set mesh.element_size or the layers feature's element_size to at most half that thickness (0.25 mm) to add elements through it". Following the hint removes the report on both routes (tested); the words on the meshloom route are unchanged. [Limits](docs/packages/simcase/geometry_engine3d.md#limits).

## 한국어

- `simcase`: `layers` 피처 하나만 있는 `3d` 구성 요소에서 `I-THIN-LAYER`의 안내 문구가 그런 구성 요소에는 듣지 않는 `mesh.controls`를 가리켰습니다. 이제 거기서 듣는 것을 가리킵니다. "…set mesh.element_size or the layers feature's element_size to at most half that thickness (0.25 mm) to add elements through it". 두 경로 모두에서 안내를 따르면 알림이 사라집니다(시험함). meshloom 경로의 문구는 그대로입니다. [한계](packages/simcase/geometry_engine3d.md#한계).
