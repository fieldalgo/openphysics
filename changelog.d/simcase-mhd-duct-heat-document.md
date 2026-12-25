# Added

## English

- `simcase`: **Heat in liquid-metal ducts, as a document.** `thermal.mhd_duct2d` takes the section, field, walls and flow of `flow.mhd_duct2d` with heated walls, sources and the flow's own heat, and gives the temperature far from the inlet, from the inlet on, or with buoyancy in a vertical duct. Heating at which a vertical duct loses its one developed flow is refused with `E-MHD-CRITICAL-HEATING`, and the message says how much is admissible. Warnings name an outlet that is not developed, positions too close to the inlet for the model or the mesh, and heating near the critical one. No comparison with an experiment; no buoyancy in the entry. [Heat in liquid-metal ducts](docs/packages/simcase/mhd_duct_heat2d.md).

## 한국어

- `simcase`: **액체금속 관로의 열을 문서로 풉니다.** `thermal.mhd_duct2d`는 `flow.mhd_duct2d`의 단면, 자기장, 벽, 유동에 가열되는 벽, 발열원, 유동 자신의 발열을 더해 입구에서 먼 곳, 입구에서부터, 또는 부력이 있는 수직 관로의 온도를 줍니다. 수직 관로의 발달한 유동이 하나로 정해지지 않는 가열은 `E-MHD-CRITICAL-HEATING`으로 거부하고 얼마까지 가능한지 알립니다. 발달하지 않은 출구, 모델이나 메시에 비해 입구에 너무 가까운 자리, 임계에 가까운 가열을 경고합니다. 실험과 비교한 것은 없고, 입구 상태에는 부력이 없습니다. [액체금속 관로의 열](packages/simcase/mhd_duct_heat2d.md).
