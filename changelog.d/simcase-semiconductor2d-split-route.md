# Added

## English

- `simcase`: `semiconductor2d_mesh(document)` and `solve_semiconductor2d(document, meshed)` are exported. They are the tensor grid that `run` meshes for a `semiconductor.steady2d` document and the bias sweep on it, so a caller can bound the grid before solving. Every result array equals `run`'s bit for bit, and the summary and `iv.csv` are equal but for the timing, on both shipped examples.

## 한국어

- `simcase`: `semiconductor2d_mesh(document)`와 `solve_semiconductor2d(document, meshed)`를 내보냅니다. `run`이 `semiconductor.steady2d` 문서에 만드는 텐서 격자와 그 위의 바이어스 훑기이므로, 부르는 쪽이 풀기 전에 격자 크기를 제한할 수 있습니다. 두 예제 모두에서 결과 배열은 `run`의 것과 비트 단위로 같고, 요약과 `iv.csv`는 시간 기록을 빼고 같습니다.
