# Changed

## English

- `galerkin`: **3D phase change on up to 10,000 free nodes solves its Newton steps nearly twice as fast.** `solve_phase_change_heat_3d` factors them with diagonal pivots in the order for a symmetric pattern: 0.10 s instead of 0.18 s at 4,632 free nodes. In 123 compared solves temperatures change by at most 1.4e-13 of the largest; four of them take one or two Newton iterations more or fewer in a step, as they do when the last digit of the mesh changes. [3D phase change](docs/packages/galerkin/phase_change3d.md).
- `simcase`: a parameter fit reads the results of its runs a little faster: each result path is parsed once. No value changes.

## 한국어

- `galerkin`: **자유 노드 10,000개까지의 3D 상변화가 뉴턴 단계를 거의 2배 빠르게 풉니다.** `solve_phase_change_heat_3d`가 대칭 무늬의 순서와 대각 피벗으로 분해합니다. 자유 노드 4,632개에서 0.18초 대신 0.10초가 걸립니다. 견준 풀이 123개에서 온도는 가장 큰 값의 1.4e-13 이하로 바뀝니다. 그중 4개는 한 시간 단계의 뉴턴 반복이 한두 번 달라지며, 메시의 마지막 자리를 바꿔도 그렇게 달라집니다. [3D 상변화](packages/galerkin/phase_change3d.md).
- `simcase`: 매개변수 맞춤이 실행 결과를 조금 더 빨리 읽습니다. 결과의 경로마다 한 번만 해석합니다. 값은 바뀌지 않습니다.
