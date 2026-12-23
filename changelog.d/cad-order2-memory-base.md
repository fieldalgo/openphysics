# Fixed

## English

- `simcase` Studio: **the order 2 memory estimate has its own base, 190 MB, so small multi-body models fit under it.** A flip-chip package of 1,531 tetrahedra (several bonded bodies) peaked at 199.7 MB, above its estimate of 177 MB. One of 2,523 tetrahedra factored at 0.97 of the factorization's model, with no room for the 22 MB that CI's runner measures above the calibration machine. The order 2 lines and the factorization's term now start from 190 MB: the excess plus those 22 MB, rounded up to 5 MB. Order 1 is unchanged. All 69 measured order 2 runs (the calibration, plus public parts and the package through the job route, straight and curved) are at most 0.90 of their estimate; the package is the closest. At the default limit no run is newly refused: the 820,000-unknown limit comes first. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **2차 메모리 추정이 자기 기준 190 MB를 가져, 작은 여러 바디 모델도 그 아래에 듭니다.** 사면체 1,531개의 플립칩 패키지(접합된 바디 여럿)가 199.7 MB를 써 추정 177 MB를 넘었습니다. 사면체 2,523개짜리는 분해 모형의 0.97로 분해되어, CI 실행기가 보정 기계보다 더 재는 22 MB가 들어갈 여유가 없었습니다. 이제 2차의 선과 분해 항은 190 MB에서 시작합니다. 넘은 양에 그 22 MB를 더해 5 MB 단위로 올린 값입니다. 1차는 그대로입니다. 잰 2차 실행 69개(보정, 그리고 작업 경로로 돌린 공개 부품과 패키지의 곧은·휘어진 요소)는 모두 추정의 0.90 이하이며, 패키지가 가장 가깝습니다. 기본 한도에서는 새로 거부되는 실행이 없습니다. 미지수 820,000개 한도가 먼저입니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
