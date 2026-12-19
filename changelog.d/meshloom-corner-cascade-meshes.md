# Changed

## English

- tests: **the 0.574° corner of meshloom's defect tests is now expected to mesh, not to be refused.** With the size floor its cascade stops before points meet in doubles. It gives a valid mesh whose smallest dihedral angle is the input's 0.574° and records at least one split stopped at the floor. The test used to expect a `RefineError` naming vertex 615.

## 한국어

- tests: **meshloom 결함 시험의 0.574° 모서리는 이제 거부가 아니라 메시를 기대합니다.** 크기 하한 때문에 폭주가 점들이 doubles에서 만나기 전에 멈춥니다. 최소 이면각이 입력의 0.574°인 유효한 메시가 나오고, 하한에서 멈춘 분할이 하나 이상 기록됩니다. 예전 시험은 꼭짓점 615를 대는 `RefineError`를 기대했습니다.
