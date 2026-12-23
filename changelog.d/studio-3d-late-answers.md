# Fixed

## English

- `simcase` Studio, 3D models of every kind: a mesh whose start is answered after another document was opened is cancelled instead of being drawn in that document; a late section, cut or probe no longer writes to it; pressing Mesh or Run twice starts one. Values written with an accepted warning (`{"value": …, "accept": …}`) show as the value instead of `[object Object]` or *stepped in time*, and keep their reason until the value is changed. [Run](docs/packages/simcase/studio_3d.md#run).
- `simcase`: when the solution of a thermoelectric document leaves a property's table, the refusal no longer suggests that the temperature it reached was degrees Celsius written as kelvin; it names an ambient temperature that looks so. [Temperature tables](docs/packages/simcase/thermoelectric3d.md#temperature-tables).
- `simcase.estimate_mesh3d`, `build_thermal3d_mesh` and Studio's check take `mesh.element_size` written `{"value": …, "accept": …}` on the extrude route; they ended in a `TypeError`. `simcase.run` took it before.

## 한국어

- `simcase` Studio, 모든 종류의 3D 모델: 다른 문서를 연 뒤에 시작 답이 온 메시는 그 문서에 그리지 않고 취소합니다. 늦게 온 단면과 점 값도 그 문서에 쓰지 않습니다. 메시나 실행을 두 번 눌러도 하나만 시작합니다. 경고를 받아들인 값(`{"value": …, "accept": …}`)은 `[object Object]`나 «시간에 따라 바뀜» 대신 값으로 보이고, 값을 바꿀 때까지 까닭을 지닙니다. [실행](packages/simcase/studio_3d.md#실행).
- `simcase`: 열전 문서의 풀이가 물성의 표를 벗어났을 때, 닿은 온도가 섭씨를 켈빈으로 적은 것이라고 권하지 않습니다. 그렇게 보이는 주위 온도가 있으면 그 자리를 밝힙니다. [온도 표](packages/simcase/thermoelectric3d.md#온도-표).
- `simcase.estimate_mesh3d`, `build_thermal3d_mesh`와 Studio의 검사가 압출 경로에서 `{"value": …, "accept": …}`로 적은 `mesh.element_size`를 받습니다. 전에는 `TypeError`로 끝났습니다. `simcase.run`은 전에도 받았습니다.
