# Added

## English

- `galerkin`, `simcase`: **reading a mesh file warns of volume that flat faces cut off a round shape.** Meshes of round shapes made by another mesher lost up to 53 % of their volume, and of the heat, charge or mass in it, without a word. `read_msh` (3D), `read_abaqus`, `read_nastran` and `read_exodus` now raise `RoundSurfaceWarning` from 2 % of a region. It names the sphere, cylinder or cone on which the nodes lie, or says that it estimates from the angles between the faces. The file does not say what was meant, so a regular polygon of 10 or more sides with one element per side is reported too. The arrays read are unchanged ([round surfaces in a mesh file](docs/packages/galerkin/mesh3d_format.md#round-surfaces-in-a-mesh-file)).

## 한국어

- `galerkin`, `simcase`: **메시 파일을 읽을 때, 평평한 면이 둥근 도형에서 잘라낸 부피를 알립니다.** 다른 메셔로 만든 둥근 도형의 메시는 부피와 그 안의 열, 전하, 질량을 많게는 53 % 잃어도 아무 말이 없었습니다. 이제 `read_msh`(3D), `read_abaqus`, `read_nastran`, `read_exodus`가 영역의 2 %부터 `RoundSurfaceWarning`을 냅니다. 절점이 놓인 구, 원기둥, 원뿔의 이름을 적거나, 면 사이의 각도로 어림했다고 적습니다. 파일은 무엇을 그리려 했는지 말해 주지 않으므로, 한 변에 요소 하나인 10각 이상의 정다각형에도 납니다. 읽은 배열은 그대로입니다([메시 파일의 둥근 곡면](packages/galerkin/mesh3d_format.md#메시-파일의-둥근-곡면)).
