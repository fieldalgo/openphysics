# Fixed

## English

- `galerkin`, `simcase`: **two boundaries of `species.transport2d` that meet at one prescribed concentration divide the node between them; their separate `diffusive_inflow` changes, the sum does not.** It counted whole for the first by name: two equal boundaries side by side, 0.5 mm each with 0.25 mm elements, read 0.999 and 0.721 nmol/(m s) and read 0.860 and 0.860 now. Concentrations, and boundaries that do not touch, are unchanged bit for bit. [Species transport](docs/packages/galerkin/species_transport.md#formulation).

## 한국어

- `galerkin`, `simcase`: **같은 지정 농도로 맞닿은 `species.transport2d`의 두 경계가 절점을 나누어 갖습니다. 각각의 `diffusive_inflow`가 바뀌고 합은 그대로입니다.** 지금까지는 이름순으로 첫 경계에 모두 세어, 나란한 같은 경계 둘(각 0.5 mm, 요소 0.25 mm)이 0.999와 0.721 nmol/(m s)로 나왔고, 이제는 0.860과 0.860입니다. 농도와 서로 닿지 않는 경계의 값은 비트까지 그대로입니다. [화학종 수송](packages/galerkin/species_transport.md#정식화).
