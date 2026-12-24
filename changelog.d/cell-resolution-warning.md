# Fixed

## English

- `simcase`, `galerkin`: **homogenization documents say when their elements are too few across a gap or a thin wall.** An effective shear modulus or conductivity came out up to 40 % too large without a word about it. The run now estimates the error of every effective value and reports `W-CELL-RESOLUTION` when one is about 5 % too large or more; `galerkin.stress_recovery.recovered_cell_tensor` gives the tensor without the estimated error. No result changes. [Elements too coarse for the cell](docs/packages/simcase/homogenization.md#elements-too-coarse-for-the-cell).

## 한국어

- `simcase`, `galerkin`: **균질화 문서가 틈이나 얇은 벽에 요소가 너무 적을 때 알립니다.** 유효 전단 계수나 전도율이 아무 말 없이 최대 40 % 크게 나왔습니다. 이제 실행이 유효 값마다 오차를 추정해 하나라도 5 %쯤 이상 크면 `W-CELL-RESOLUTION`을 냅니다. `galerkin.stress_recovery.recovered_cell_tensor`는 추정한 오차를 뺀 텐서를 줍니다. 결과는 바뀌지 않습니다. [셀에 비해 너무 굵은 요소](packages/simcase/homogenization.md#셀에-비해-너무-굵은-요소).
