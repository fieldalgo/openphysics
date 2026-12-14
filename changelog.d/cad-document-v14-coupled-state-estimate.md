# Changed

## English

- `simcase`: **CAD document version 14 fixes the converged state of a coupled Joule run, the per-time surface of coupled thermo-elasticity and the coupled estimate.** The converged state is the last iteration's temperature with the σ and potential it was solved with, as galerkin returns it, so the power and the heat balance hold exactly. With coupled thermo-elasticity and maps kept, the surface fields are lists per saved time and their ranges span all times. The estimate of a coupled study adds `coupling` with the typical and worst iteration counts and the worst time; an uncoupled estimate is unchanged. Case R5 states that its second order needs refinement in every direction.

## 한국어

- `simcase`: **CAD 문서 버전 14가 연성 Joule 실행의 수렴 상태, 연성 열탄성의 시각별 표면, 연성 추정을 정합니다.** 수렴 상태는 마지막 반복의 온도와 그것을 풀 때 쓴 σ와 전위이며(galerkin이 돌려주는 대로), 그래서 전력과 열 균형이 정확히 성립합니다. 연성 열탄성에서 장을 남기면 표면의 장도 저장 시각마다의 목록이고 그 범위는 모든 시각에 걸칩니다. 연성 스터디의 추정은 보통과 가장 나쁜 반복 수, 가장 나쁜 시간을 담은 `coupling`을 더하며, 연성이 아닌 추정은 바뀌지 않습니다. 사례 R5는 2차 수렴에 모든 방향의 세분이 필요하다고 적습니다.
