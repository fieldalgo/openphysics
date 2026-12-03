# Changed

## English

- `simcase` Studio: **Studio takes at most 64 features in a 2D or axisymmetric component.** Evaluating a version 1 component costs about the square of its feature count, and more when the features overlap: 256 overlapping circles took 524 s on `/api/multiphysics/validate` and 128 took 123 s. The limit comes from a rule fixed before measuring (256, then 128, then 64, while a synchronous check at that size took over 60 s); at 64 the slowest check took 28 s. Every Studio route that reads a `{"doc": ...}` body now refuses a larger component first, with *component 'xs': 65 features; Studio takes at most 64 per component.* at `geometry.components.xs.features`, 400 with `E-DOMAIN`. The count is the raw length of `features`. The heat, transient heat and Joule routes keep their own limit of 64 shapes (`geometry_limit_exceeded`, 413). Python and the command line are not limited. [Security](docs/security.md).

## 한국어

- `simcase` Studio: **Studio는 2D와 축대칭 구성 요소의 피처를 최대 64개까지 받습니다.** 버전 1 구성 요소의 계산 비용은 피처 수의 대략 제곱이고 피처가 겹치면 더 큽니다. 겹친 원 256개는 `/api/multiphysics/validate`에서 524초, 128개는 123초가 걸렸습니다. 한도는 측정 전에 정한 규칙(그 크기의 동기 확인이 60초를 넘는 동안 256, 128, 64 순)에서 나왔고, 64개에서 가장 느린 확인은 28초였습니다. 이제 `{"doc": ...}` 본문을 읽는 모든 Studio 경로는 더 큰 구성 요소를 가장 먼저 `geometry.components.xs.features`에서 *component 'xs': 65 features; Studio takes at most 64 per component.*로, `E-DOMAIN`과 함께 400으로 거부합니다. 개수는 `features` 목록 길이 그대로입니다. 열전도, 과도 열전도, Joule 경로는 자기 한도인 도형 64개(`geometry_limit_exceeded`, 413)를 그대로 씁니다. Python과 명령줄은 제한하지 않습니다. [보안](security.md).
