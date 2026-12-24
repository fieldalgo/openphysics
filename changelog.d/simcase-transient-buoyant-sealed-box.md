# Changed

## English

- `simcase`: **`thermal.transient_buoyant2d` accepts a domain whose sides are all flux or insulated.** It was refused with "a steady region document requires a prescribed-temperature or positive-convection anchor". In time the problem is well posed: the initial temperature and the stored heat set its level. A sealed air box heated through one wall stores the heat put in, to 5.6e-5 on 8 × 8 over 12 steps. `thermal.buoyant2d` keeps its refusal. [transient buoyant flow documents](docs/packages/simcase/transient_buoyant_flow.md).

## 한국어

- `simcase`: **`thermal.transient_buoyant2d`가 모든 변이 열유속이거나 단열인 영역을 받아들입니다.** 전에는 "a steady region document requires a prescribed-temperature or positive-convection anchor"로 거부했습니다. 시간 속에서는 문제가 잘 정의됩니다: 초기 온도와 저장된 열이 그 수준을 정합니다. 한 벽으로 데우는 밀폐 공기 상자는 넣은 열을 8 × 8, 12걸음에서 5.6e-5까지 저장합니다. `thermal.buoyant2d`는 계속 거부합니다. [과도 부력 유동 문서](packages/simcase/transient_buoyant_flow.md).
