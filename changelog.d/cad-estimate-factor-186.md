# Changed

## English

- `simcase` (CAD Studio): **the calibrated estimate's factor `ESTIMATE_FACTOR` is 1.86 (was 1.85).** With the MQ4 mesher kernel the largest ratio of meshed to expected tetrahedra over the calibration meshes is 1.854 (bimetal at h 2: 3 504 tetrahedra against an expected 1 890), above 1.85. The factor is that ratio rounded up at the second decimal, as before. The estimate route's `tetrahedra` and `nodes` before meshing rise by 0.54 %, and `memory_mb` and `time_s` by at most that. The memory refusal before meshing of a structural run now starts at about 477 000 expected tetrahedra (was 480 000). The element limit, which compares the expected count, is unchanged. Maintainer decision 2026-12-19.

## 한국어

- `simcase`(CAD Studio): **보정 추정의 배율 `ESTIMATE_FACTOR`를 1.86으로 올렸습니다(이전 1.85).** MQ4 메셔 커널에서 보정 메시의 메시 수 대 예상 수 비의 최댓값이 1.854(h 2의 bimetal: 예상 1 890에 사면체 3 504)로 1.85를 넘습니다. 배율은 전과 같이 그 비를 소수 둘째 자리에서 올린 값입니다. 메시 전 추정 경로의 `tetrahedra`와 `nodes`는 0.54 %, `memory_mb`와 `time_s`는 많아야 그만큼 오릅니다. 구조 실행의 메시 전 메모리 거부는 예상 사면체 약 477 000개부터입니다(이전 480 000). 예상 수를 비교하는 요소 한도는 바뀌지 않습니다. 유지 관리자 결정 2026-12-19.
