# Added

## English

- `simcase`: **`simcase.stack.read_stack` hands a document's layer stack and material values to another program.** The program uses the exact dimensions and property values simcase solves with. Layer heights and the footprint come in metres, taken from the document's 1 pm grid. Material values are the ones the reader holds. A `physmat:` record gives its constants and temperature tables, evaluated at a temperature and refused outside the table. Scope: one `3d` component with one `layers` feature of slab layers. Every refusal is coded (`StackError`). [Layer stack](docs/packages/simcase/stack.md).

## 한국어

- `simcase`: **`simcase.stack.read_stack`이 문서의 층 적층과 재료 값을 다른 프로그램에 넘깁니다.** 그 프로그램은 simcase가 푸는 데 쓰는 치수와 물성 값을 그대로 씁니다. 층 높이와 풋프린트는 문서의 1 pm 격자에서 가져와 미터로 줍니다. 재료 값은 리더가 담은 값입니다. `physmat:` 기록은 상수와 온도 표를 주며, 온도 표는 주어진 온도에서 계산하고 표 밖이면 거부합니다. 범위: 슬래브 층의 `layers` 특징 하나를 가진 `3d` 구성 요소 하나. 거부마다 코드가 붙습니다(`StackError`). [층 적층](packages/simcase/stack.md).
