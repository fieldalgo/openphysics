# Added

## English

- `simcase`: **`em.electrostatic_actuation2d` says when its mesh is too coarse for the limit voltage**, `W-ACTUATION-MESH`. Short, thin beams with one or two elements through their thickness gave a limit up to 96 % too high, on the unsafe side, and called it pull-in: they give way at their supports first, which such a mesh does not see. The run now follows the curve a second time on a mesh split in four and warns when the limit falls by more than 1.5 %. On finer meshes limited by short waves, where 13 of 15 limits had been 5 to 28 % too high, only the elements at the held corners are split. A missing limit is said to be missing on this mesh. No value changes. [Electrostatic actuation documents](docs/packages/simcase/em_electrostatic_actuation2d.md#a-mesh-too-coarse-for-the-limit).

## 한국어

- `simcase`: **`em.electrostatic_actuation2d`가 한계 전압을 내기에 메시가 너무 거칠면 알립니다**(`W-ACTUATION-MESH`). 두께에 요소가 한둘인 짧고 얇은 보에서 한계가 최대 96 % 높게, 곧 위험한 쪽으로 나오면서 풀인이라고 적혔습니다. 실제로는 받침에서 먼저 무너지는데 그런 메시는 이를 보지 못합니다. 이제 삼각형을 넷으로 나눈 메시에서 곡선을 한 번 더 따르고, 한계가 1.5 % 넘게 내려가면 경고합니다. 짧은 물결이 한계인 더 촘촘한 메시에서는(한계 15개 중 13개가 5~28 % 높았음) 고정된 모서리의 요소만 나눕니다. 한계를 못 찾으면 이 메시에서 못 찾은 것이라고 적습니다. 값은 바뀌지 않습니다. [정전 구동 문서](packages/simcase/em_electrostatic_actuation2d.md#한계를-내기에-너무-거친-메시).
