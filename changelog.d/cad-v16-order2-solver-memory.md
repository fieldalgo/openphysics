# Changed

## English

- `simcase`: **The CAD document version 16 contract gives the measured solver path, unknowns estimate and memory model of second-order elements.** An order 2 structural solve iterates first and factorizes, as at order 1, where its memory model fits the run's limit. The unknowns before meshing come from a fit to the calibration meshes instead of an estimate that was up to 2.7 times too high. The memory model takes the larger of its per-tetrahedron slope and the factorization's model. The `unsolved` refusal gives the factorization's memory and the limit.

## 한국어

- `simcase`: **CAD 문서 버전 16 계약에 2차 요소의 잰 풀이 경로, 미지수 추정, 메모리 모형을 적었습니다.** 2차 구조 풀이는 1차처럼 반복을 먼저 하고, 메모리 모형이 실행의 한도에 들면 분해합니다. 메시 전 미지수는 최대 2.7배 높던 추정 대신 보정 메시에 맞춘 식에서 옵니다. 메모리 모형은 사면체당 기울기와 분해의 모형 가운데 큰 것을 씁니다. 거부 `unsolved`는 분해의 메모리와 한도를 줍니다.
