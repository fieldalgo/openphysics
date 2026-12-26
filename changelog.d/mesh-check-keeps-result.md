# Changed

## English

- `simcase`: **a document whose mesh check cannot be made keeps its result.** Where the second mesh of `results.mesh_check` would need too much memory or too many elements, or its solve fails for any reason, the run was refused after the document's own solve was finished, and the result was lost. Now `W-MESH-CHANGE` says that the mesh was not checked and why, in 2D, in 3D and on plates and shells; `--strict` still stops at it. [Mesh check](docs/packages/simcase/mesh_check.md).

## 한국어

- `simcase`: **메시 검사를 할 수 없는 문서도 결과를 남깁니다.** `results.mesh_check`의 두 번째 메시가 메모리나 요소를 너무 많이 쓰거나 그 풀이가 어떤 까닭으로든 실패하면, 문서 자신의 풀이가 끝난 뒤에 실행을 거부해 결과가 사라졌습니다. 이제 `W-MESH-CHANGE`가 메시를 검사하지 않았다는 것과 까닭을 알립니다. 2D, 3D, 판과 셸이 같고, `--strict`는 여전히 여기서 멈춥니다. [메시 검사](packages/simcase/mesh_check.md).
