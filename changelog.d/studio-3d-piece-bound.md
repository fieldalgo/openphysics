# Changed

## English

- `simcase` Studio: **the 3D routes refuse a 3d component of more than 256 pieces before reading it.** A box counts 1, each slab layer 1, an extrude of an n-point polygon n − 2 and of a rect or trapezoid 2; cylinders and spheres are not counted. A block is counted whenever the reader takes it as version 1 (`1`, `1.0` or `true`). Check, display, section, selection, the mesh estimate, mesh and run answer `E-DOMAIN` at the component's features, in each route's existing refusal form: "component 'c': 257 pieces (boxes, slab layers, and extrude profile points minus 2 each); Studio's 3D view takes at most 256 per component." The constant is `MAX_PIECES_PER_COMPONENT` in the new `simcase.studio.limits`. Python and the command line are not bounded. Below the limit, a component of many slab layers with many boxes can still take minutes to check (the engine's mesh estimate, unchanged here). [3D view, limits](docs/packages/simcase/studio_3d.md#limits).

## 한국어

- `simcase` Studio: **3D 경로가 조각이 256개를 넘는 3d 구성 요소를 읽기 전에 거부합니다.** 상자는 1, 슬래브 층은 하나마다 1, 점 n개 polygon의 extrude는 n − 2, rect나 trapezoid의 extrude는 2로 세며, 원통과 구는 세지 않습니다. 블록은 reader가 버전 1로 받는 한(`1`, `1.0`, `true`) 셉니다. check, display, section, selection, 메시 추정, mesh, run은 각 경로의 기존 거부 형식으로 구성 요소의 features에서 `E-DOMAIN`을 답합니다: "component 'c': 257 pieces (boxes, slab layers, and extrude profile points minus 2 each); Studio's 3D view takes at most 256 per component." 상수는 새 `simcase.studio.limits`의 `MAX_PIECES_PER_COMPONENT`입니다. Python과 명령줄에는 이 한계가 없습니다. 한계 아래에서도 슬래브 층이 많고 상자가 많은 구성 요소는 검사에 몇 분이 걸릴 수 있습니다(엔진의 메시 추정이며 여기서 바꾸지 않습니다). [3D 보기, 한계](packages/simcase/studio_3d.md#한계).
