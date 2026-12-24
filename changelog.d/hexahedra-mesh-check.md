# Added

## English

- `simcase`: **`results.mesh_check` works on hexahedra.** `mechanics.elasticity3d` with `mesh.element_type: "hexahedron"` is solved again with every cell halved each way. The summary says how much the displacement changed and whether a finer grid would settle the largest stress at the corners of the cells; along a sharp edge or the border of a support it never does (`W-PEAK-UNBOUNDED`). That of the cell means is told beside it. The key was ignored without a word before ([mesh check on hexahedra](docs/packages/simcase/mesh_check.md#on-hexahedra)).

## 한국어

- `simcase`: **육면체에서도 `results.mesh_check`를 씁니다.** `mesh.element_type: "hexahedron"`인 `mechanics.elasticity3d`를 모든 셀을 방향마다 반으로 나누어 다시 풉니다. 변위가 얼마나 달라졌는지와, 격자를 더 곱게 하면 셀 모서리의 최대 응력이 자리 잡을지 요약에 적습니다. 날카로운 모서리선이나 지지의 경계선에서는 자리 잡지 않습니다(`W-PEAK-UNBOUNDED`). 셀 평균의 최대값도 옆에 적습니다. 전에는 이 키를 말없이 무시했습니다([육면체의 메시 검사](packages/simcase/mesh_check.md#육면체에서)).
