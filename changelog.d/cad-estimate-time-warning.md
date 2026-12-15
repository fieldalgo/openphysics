# Added

## English

- `simcase.studio`: **the CAD estimate warns when a run's typical time is over the study time limit.** `POST /api/model3d/cad/estimate` adds `warning` `time_over_limit` with `{time_s, limit_s}` (plus `iterations` for a coupled study, and `points`, the sweep values concerned, for a sweep) when the typical time is over 900 s. Nothing is refused for its estimated time; `CAD_RUN_TIMEOUT` still stops a run that takes longer. [CAD support](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **CAD 추정은 실행의 일반 시간이 연구 시간 한도를 넘으면 경고합니다.** `POST /api/model3d/cad/estimate`는 일반 시간이 900 s를 넘으면 `warning` `time_over_limit`과 `{time_s, limit_s}`를 붙입니다(결합 연구는 `iterations`, 훑기는 해당 점의 값 `points`를 더함). 추정 시간으로는 아무것도 거부하지 않으며, 더 오래 걸리는 실행은 여전히 `CAD_RUN_TIMEOUT`이 멈춥니다. [CAD 지원](packages/simcase/cad_support.md#실행과-한도).
