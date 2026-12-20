# Fixed

## English

- Tests: the Studio 3D structure fixture test and the 3D recovery values-only test clear the server's kept meshes and runs, before and after, so a mesh kept by an earlier test file in the same process is no longer reused and `mesh.reused` no longer depends on test order. No fixture value changes.

## 한국어

- 시험: Studio 3D 구조 고정물 시험과 3D 복구 값 전용 시험이 서버가 보관한 메시와 실행을 앞뒤로 비웁니다. 같은 프로세스에서 앞선 시험 파일이 보관한 메시를 더 이상 재사용하지 않아 `mesh.reused`가 시험 순서에 따라 달라지지 않습니다. 고정물 값은 바뀌지 않습니다.
