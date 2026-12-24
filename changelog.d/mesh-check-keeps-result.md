# Changed

## English

- `simcase`: **a 3D document whose mesh check does not fit keeps its result.** Where the finer mesh would need too much memory or its solve fails, `results.mesh_check` refused the run after the document's own solve was finished, and the result was lost. Now `W-MESH-CHANGE` says that the mesh was not checked and why, on tetrahedra and hexahedra; `--strict` still stops at it. The same holds, in 2D, 3D and on shells, when the second solve fails for any reason, memory included.

## 한국어

- `simcase`: **메시 검사를 할 수 없는 3D 문서도 결과를 남깁니다.** 더 고운 메시가 메모리를 너무 많이 쓰거나 그 풀이가 실패하면, `results.mesh_check`는 문서 자신의 풀이가 끝난 뒤에 실행을 거부해 결과가 사라졌습니다. 이제 `W-MESH-CHANGE`가 메시를 검사하지 않았다는 것과 까닭을 알립니다. 사면체와 육면체가 같고, `--strict`는 여전히 여기서 멈춥니다. 두 번째 풀이가 메모리 부족을 포함해 어떤 까닭으로 실패해도, 2D와 3D, 쉘에서 똑같이 결과를 남깁니다.
