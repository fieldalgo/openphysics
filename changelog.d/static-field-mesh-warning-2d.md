# Added

## English

- `simcase`: **`em.electrostatics2d` and `em.magnetostatics2d` say when their mesh is too coarse**, `W-FIELD-RESOLUTION`, with an element size to use. In random documents of each kind, 20 of 20 that had a charge, a flux linkage or an energy more than 5 % off gave no warning; on 150 new documents of each, 27 of 27 and 23 of 24 are told, and none that is right within 1 %. The summary has `estimated_mesh_error` and `estimated_mesh_error_of`; the results themselves do not change. [2D electrostatics](docs/packages/simcase/em_electrostatics2d.md#warning-a-coarse-mesh), [2D magnetostatics](docs/packages/simcase/em_magnetostatics2d.md#warning-a-coarse-mesh).

## 한국어

- `simcase`: **`em.electrostatics2d`와 `em.magnetostatics2d`가 메시가 너무 거칠면 알립니다**(`W-FIELD-RESOLUTION`). 쓸 요소 크기도 적습니다. 무작위 문서에서 전하, 자속 쇄교, 에너지 가운데 하나가 5 %보다 많이 틀린 문서는 종류마다 20개 중 20개가 말이 없었습니다. 새 문서 150개씩에서 이제 27개 중 27개, 24개 중 23개를 알리며, 1 % 안에서 맞은 문서에는 하나도 알리지 않습니다. 요약에 `estimated_mesh_error`와 `estimated_mesh_error_of`가 생기고 결과 값은 바뀌지 않습니다. [2D 정전기](packages/simcase/em_electrostatics2d.md#경고-거친-메시), [2D 정자기](packages/simcase/em_magnetostatics2d.md#경고-거친-메시).
