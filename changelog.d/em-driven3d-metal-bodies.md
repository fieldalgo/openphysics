# Added

## English

- `simcase`: **`em.driven3d` takes metal inside the guide, and makes the mesh small at its sharp edges by itself.** A box, slab layer or rect extrude with `"material": null` is a perfect conductor: a post, an iris, a step, a window. At a sharp edge the field is unbounded and even elements converge slowly, so the elements there are 1/8 of the element size (`mesh.conductor_edge_size` changes it). In five registered obstacles the scattering matrix came within 0.009 of mode matching on 4 mm elements in a 20 mm guide; without the grading it was off by up to 0.036. New diagnostics: `I-MESH-CONDUCTOR-EDGES` and `W-EDGE-ORDER` (order 1 beside a sharp edge, off by up to 0.14). New example `em_driven3d_inductive_window`. Studio's result panel says what the lost power fraction means. [Metal inside the guide](docs/packages/simcase/em_driven3d.md#metal-inside-the-guide).

## 한국어

- `simcase`: **`em.driven3d`가 도파관 안의 금속을 받고, 날카로운 모서리의 메시를 스스로 잘게 합니다.** `"material": null`인 상자, 판 층, 사각형 압출은 완전 도체입니다. 기둥, 조리개, 계단, 창을 이렇게 씁니다. 날카로운 모서리에서는 장이 끝없이 커져 고른 요소가 천천히 수렴하므로, 그곳의 요소를 요소 크기의 1/8로 줄입니다(`mesh.conductor_edge_size`로 바꿈). 등록한 장애물 다섯 개에서 산란 행렬은 너비 20 mm 도파관의 4 mm 요소로 모드 정합과 0.009 안에서 맞았고, 이 기능이 없으면 0.036까지 틀렸습니다. 새 진단은 `I-MESH-CONDUCTOR-EDGES`와 `W-EDGE-ORDER`(날카로운 모서리 곁의 1차, 0.14까지 틀림)입니다. 새 예제는 `em_driven3d_inductive_window`입니다. Studio의 결과 창이 손실 전력 비율의 뜻을 알려 줍니다. [도파관 안의 금속](packages/simcase/em_driven3d.md#도파관-안의-금속).
