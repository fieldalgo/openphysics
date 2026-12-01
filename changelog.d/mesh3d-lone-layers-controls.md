# Changed

## English

- `simcase`: a `3d` component that holds only a `layers` feature (the extrude route) refuses every `mesh.controls` entry by name on `estimate_mesh3d`, `build_thermal3d_mesh` and the run: "mesh.controls[i]: a 3d component that holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers feature's element_size, or add a feature" (`E-CONTRACT`). Before, an `element_size` control, and a control on a name that does not exist, were accepted and ignored there: the mesh was the one without the entry. No shipped document has such an entry. [thermal.steady3d](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- `simcase`: `layers` 피처 하나만 있는 `3d` 구성 요소(압출 경로)는 `estimate_mesh3d`, `build_thermal3d_mesh`, 실행에서 `mesh.controls` 항목을 모두 이름을 밝혀 거부합니다. "mesh.controls[i]: a 3d component that holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers feature's element_size, or add a feature"(`E-CONTRACT`). 이전에는 `element_size` 제어와 없는 이름에 대한 제어를 받아들이고 무시했습니다. 메시는 그 항목이 없을 때와 같았습니다. 배포된 문서 가운데 그런 항목이 있는 것은 없습니다. [thermal.steady3d](packages/simcase/thermal_steady3d.md).
