# Changed

## English

- Tests: **the CAD memory and time calibration records carry the mesh counts of the MQ4 mesher kernel.** In `tests/simcase/data/cad_memory_calibration.json` (66 runs) and `cad_time_calibration.json` (12 runs), `tetrahedra` and `nodes` are re-meshed with the MQ4 meshloom kernel for all 15 (fixture, h) pairs. 8 pairs change: bimetal at h 2 3 494 → 3 504 tetrahedra, plate at h 0.5 43 175 → 43 430, stacked_bond at h 0.5 85 978 → 86 086, beam at h 1 55 829 → 56 023, and four more by at most 15. The largest ratio of meshed to expected tetrahedra goes from 1.849 to 1.854. Nodes per tetrahedron stay 0.205 to 0.343. `estimate`, `peak_children_mb` and `seconds` are left as measured: they were taken with the earlier kernel on another processor, and a new `measured.counts` note says so. The memory and time models still bound every run.

## 한국어

- 시험: **CAD 메모리·시간 보정 기록이 MQ4 메셔 커널의 메시 수를 담습니다.** `tests/simcase/data/cad_memory_calibration.json`(실행 66개)과 `cad_time_calibration.json`(실행 12개)의 `tetrahedra`와 `nodes`를 15개 (fixture, h) 쌍 모두 MQ4 meshloom 커널로 다시 메시했습니다. 8쌍이 바뀝니다: h 2의 bimetal 3 494 → 3 504, h 0.5의 plate 43 175 → 43 430, h 0.5의 stacked_bond 85 978 → 86 086, h 1의 beam 55 829 → 56 023, 나머지 넷은 많아야 15개입니다. 메시 수 대 예상 수 비의 최댓값은 1.849에서 1.854로 바뀝니다. 사면체당 절점은 0.205–0.343 그대로입니다. `estimate`, `peak_children_mb`, `seconds`는 측정값 그대로 둡니다. 이 값들은 이전 커널로 다른 프로세서에서 잰 것이고, 새 `measured.counts` 메모가 그렇게 적습니다. 메모리·시간 모형은 여전히 모든 실행을 덮습니다.
