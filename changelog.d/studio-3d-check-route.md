# Changed

## English

- Studio and simcase: `simcase.thermal3d_mesh_route(document, component=None)` names the mesh route `build_thermal3d_mesh` takes (`extrude`, `builder` or `meshloom`) without meshing, and `/api/model3d/check` answers it as `route`, also while the mesh size is refused. The 3D page groups, edits and deletes fixed temperatures and names picked faces by that route only; until the current document's check answers, the tree lists each fixed-temperature key as written and the Fixed temperature page says *Wait for the check to answer, then edit this fixed temperature.* A face can now be placed by Use for → Fixed temperature while the mesh size is refused. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio와 simcase: `simcase.thermal3d_mesh_route(document, component=None)`가 메시하지 않고 `build_thermal3d_mesh`가 쓰는 메시 경로(`extrude`, `builder`, `meshloom`)를 답하고, `/api/model3d/check`가 메시 크기가 거부된 동안에도 이를 `route`로 답합니다. 3D 페이지는 고정 온도의 묶음, 편집, 삭제와 고른 면의 이름을 이 경로로만 정합니다. 현재 문서의 검사가 답하기 전에는 트리가 고정 온도 키를 쓰인 그대로 보이고 Fixed temperature 페이지는 *Wait for the check to answer, then edit this fixed temperature.*를 보입니다. 이제 메시 크기가 거부된 동안에도 Use for → Fixed temperature로 면을 놓을 수 있습니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
