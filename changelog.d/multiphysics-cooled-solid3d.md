# Added

## English

- A multiphysics document now carries the temperature of a part that a flowing fluid cools to its thermal stress: `thermal.conjugate3d` → `mechanics.thermoelastic3d`, one way, on one `3d` component, with `"transfer": "same_mesh"`. The structure is the solid regions only. Both ends cut them out of their own mesh and the two parts are compared exactly; nothing is interpolated. A fluid needs no elastic properties, supports hold the outer faces of solids, and every such document notes that the fluid's pressure does not load the solid (`I-DEFAULT-BOUNDARY` at `physics.<name>.supports.interface`). The mesh, temperature, displacement and stress are those of `region_submesh_3d` and `solve_thermoelasticity_3d` bit for bit. One registered criterion is not met: the stress of a plate with a linear temperature converges with order 0.88 on the extrude route, against 0.9, with and without the fluid. The example is `python -m simcase example multiphysics_cold_plate3d`; Studio does not run it. See [a part that a fluid cools](docs/packages/simcase/multiphysics_document.md#a-part-that-a-fluid-cools).

## 한국어

- 다중물리 문서가 이제 흐르는 유체가 식히는 부품의 온도를 그 열응력에 넘깁니다: `thermal.conjugate3d` → `mechanics.thermoelastic3d`, 한 방향, `3d` 성분 하나, `"transfer": "same_mesh"`. 구조는 고체 영역만입니다. 양쪽이 저마다 자기 메시에서 고체를 떼고 두 부분을 정확히 견주며, 보간은 없습니다. 유체에는 탄성 물성이 필요 없고, 지지는 고체의 바깥 면을 잡으며, 이런 문서는 모두 유체의 압력이 고체에 걸리지 않는다고 알립니다(`physics.<이름>.supports.interface`의 `I-DEFAULT-BOUNDARY`). 메시, 온도, 변위, 응력은 `region_submesh_3d`와 `solve_thermoelasticity_3d`의 것과 비트 단위로 같습니다. 등록한 기준 하나를 충족하지 못했습니다: 선형 온도인 판의 응력이 extrude 경로에서 차수 0.88로 수렴합니다(기준 0.9). 유체가 있든 없든 같습니다. 예제는 `python -m simcase example multiphysics_cold_plate3d`이며, Studio는 실행하지 않습니다. [유체가 식히는 부품](packages/simcase/multiphysics_document.md#유체가-식히는-부품)을 보십시오.
