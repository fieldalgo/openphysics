# Added

## English

- A multiphysics document now carries the temperature of a part that a flowing fluid cools to its thermal stress in 2D too: `thermal.conjugate2d` → `mechanics.thermoelastic2d`, one way, on one planar `2d` component, in plane stress or plane strain. The structure is the solid regions only, cut out of the same mesh exactly as in 3D; nothing is interpolated. In a sweep the flow is solved again only where something that it reads has changed. The fluid's pressure is not carried in 2D, and the document says so. Example: `multiphysics_cooled_chip2d`. See [a cooled part in 2D](docs/packages/simcase/multiphysics_document.md#a-cooled-part-in-2d).

## 한국어

- 다중물리 문서가 이제 2D에서도 흐르는 유체가 식히는 부품의 온도를 그 열응력에 넘깁니다: `thermal.conjugate2d` → `mechanics.thermoelastic2d`, 한 방향, 평면 `2d` 성분 하나, 평면응력이나 평면변형. 구조는 고체 영역만이며, 3D와 똑같이 같은 메시에서 정확히 떼고 보간은 없습니다. sweep에서는 유동이 읽는 것이 바뀐 지점에서만 유동을 다시 풉니다. 2D에서는 유체의 압력이 넘어가지 않으며 문서가 그렇게 알립니다. 예제: `multiphysics_cooled_chip2d`. [2D의 식힌 부품](packages/simcase/multiphysics_document.md#2d의-식힌-부품)을 보십시오.
