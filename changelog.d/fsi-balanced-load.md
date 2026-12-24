# Added

## English

- `galerkin`, `simcase`: **A steady fluid–structure run says when the loads on a solid's two sides almost cancel** (`I-FSI-BALANCED-LOAD`). The displacement of a plate along the flow is then a small difference, and was up to 27 % off without a warning on meshes that mostly gave the drag within about 1 %. The results are unchanged. [Loads that cancel](docs/packages/simcase/fsi2d.md#loads-that-cancel).

## 한국어

- `galerkin`, `simcase`: **정상 유체–구조 실행이 고체의 양쪽을 미는 힘이 거의 지워지면 알립니다**(`I-FSI-BALANCED-LOAD`). 이때 흐름에 나란한 판의 변위는 작은 차이이고, 항력이 대개 약 1 % 안에서 맞는 메시에서도 경고 없이 27 %까지 틀렸습니다. 결과는 그대로입니다. [지워지는 힘](packages/simcase/fsi2d.md#지워지는-힘).
