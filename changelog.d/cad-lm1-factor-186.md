# Changed

## English

- Tests: **LM1's registered estimate follows the factor 1.86.** The case writes the calibrated estimate of SW2's slab at h = 2 mm exactly. With the factor raised from 1.85 to 1.86 (maintainer decision 2026-12-19), its expectations change from `"calibration": 1.85`, 1 457 tetrahedra and 510 nodes to 1.86, 1 465 and 513, as T = 1.86 × 787.5 = 1 464.75. `memory_mb` stays 148. The refusal at a 10 MB limit and the run at 8 192 MB are unchanged. Changed after the factor, for that reason only.

## 한국어

- 시험: **LM1의 등록 추정이 배율 1.86을 따릅니다.** 이 사례는 h = 2 mm의 SW2 평판 보정 추정을 정확히 적습니다. 배율이 1.85에서 1.86으로 오르면서(유지 관리자 결정 2026-12-19) 기대값이 `"calibration": 1.85`, 사면체 1 457, 절점 510에서 1.86, 1 465, 513으로 바뀝니다. T = 1.86 × 787.5 = 1 464.75이기 때문입니다. `memory_mb`는 148 그대로입니다. 10 MB 한도에서의 거부와 8 192 MB에서의 실행은 바뀌지 않습니다. 배율이 바뀐 뒤, 그 이유만으로 바꾼 기대값입니다.
