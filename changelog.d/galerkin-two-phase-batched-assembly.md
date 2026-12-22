# Changed

## English

- `galerkin`: **`solve_two_phase_flow` assembles its element integrals as batched matrix products** instead of einsum, which cut the time of a step at h = 1/40 by about a third in development timings. The sums are the same but added in a different order, so results with every option, the defaults included, change in the last digits: by up to 6e-13 relative on the stage-1 pinned runs. The stage-2 registration had promised that the defaults stay byte-identical; that promise is registered, not met. The stage-1 pins still hold at their 1e-8 tolerance, a check added after that measurement, and no pin was regenerated. [2D level sets and two-phase flow](docs/packages/galerkin/level_set.md#validation).

## 한국어

- `galerkin`: **`solve_two_phase_flow`가 요소 적분을 einsum 대신 일괄 행렬 곱으로 조립합니다.** 개발 중 잰 시간으로 h = 1/40의 한 걸음 시간이 약 3분의 1 줄었습니다. 같은 합을 다른 순서로 더하므로 기본값을 포함한 모든 선택지의 결과가 마지막 자리에서 바뀝니다. 1단계 고정 실행에서 상대 6e-13까지입니다. 2단계 등록은 기본값이 바이트 단위로 같게 남는다고 약속했으며, 이 약속은 등록, 미충족입니다. 1단계 고정값은 여전히 1e-8 허용오차 안에 있습니다(그 측정 뒤에 더한 검사). 고정값은 다시 만들지 않았습니다. [2D level set과 2상 유동](packages/galerkin/level_set.md#검증).
