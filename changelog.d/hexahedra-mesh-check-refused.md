# Fixed

## English

- `simcase`: **`results.mesh_check` on hexahedra is refused by name.** A document with `mesh.element_type: "hexahedron"` and `"mesh_check": true` ran without the check and without a word. Compare a run with a smaller `mesh.element_size` instead ([limits](docs/packages/simcase/mechanics_elasticity3d.md#hexahedra)).

## 한국어

- `simcase`: **육면체 문서의 `results.mesh_check`를 이름을 대고 거부합니다.** `mesh.element_type: "hexahedron"`과 `"mesh_check": true`를 함께 쓴 문서는 확인 없이, 말없이 풀렸습니다. 대신 `mesh.element_size`를 줄여 다시 풀어 견주십시오([한계](packages/simcase/mechanics_elasticity3d.md#육면체)).
