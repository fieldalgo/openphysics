# Added

## English

- `simcase`: `electrochemistry2d_mesh(document)` and `solve_electrochemistry2d(document, meshed)` are exported. They are the mesh that `run` builds for an `electrochemistry.secondary2d` or `electrochemistry.tertiary2d` document and the solve on it, so a caller can bound the mesh before solving. On the three shipped examples, every result array equals `run`'s bit for bit, and the summary is equal but for the timing.

## 한국어

- `simcase`: `electrochemistry2d_mesh(document)`와 `solve_electrochemistry2d(document, meshed)`를 내보냅니다. `run`이 `electrochemistry.secondary2d`나 `electrochemistry.tertiary2d` 문서에 만드는 메시와 그 위의 풀이이므로, 부르는 쪽이 풀기 전에 메시 크기를 제한할 수 있습니다. 배포 예제 셋에서 결과 배열은 `run`의 것과 비트 단위로 같고, 요약은 시간 기록을 빼고 같습니다.
