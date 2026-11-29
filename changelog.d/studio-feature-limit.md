# Changed

## English

- `simcase`: **Studio takes at most 256 features in a 2D or axisymmetric component.** Evaluating a version 1 component costs about the square of its feature count, and more when the features overlap. 3000 disjoint rectangles took 205 s on `/api/multiphysics/validate` and on the geometry lab, and 1000 overlapping circles (94 kB) took over 4 minutes. Every Studio route that reads a document now refuses a larger component first, with *component 'xs': 257 features; Studio takes at most 256 per component.* at `geometry.components.xs.features`. The count is the raw length of `features`. The document, mesh, run, multiphysics, geometry lab and 3D model routes answer 400 with `E-DOMAIN`; the heat, transient heat and Joule routes answer `invalid_document`. Python and the command line are not limited. [Documentation](docs/security.md#browser-studio).

## 한국어

- `simcase`: **Studio는 2D와 축대칭 구성 요소의 피처를 최대 256개까지 받습니다.** 버전 1 구성 요소의 계산 비용은 피처 수의 대략 제곱이고, 피처가 겹치면 더 큽니다. 서로 떨어진 사각형 3000개는 `/api/multiphysics/validate`와 형상 실험실에서 205초, 겹치는 원 1000개(94 kB)는 4분 넘게 걸렸습니다. 이제 문서를 읽는 Studio의 모든 경로는 더 큰 구성 요소를 먼저 `geometry.components.xs.features`에서 *component 'xs': 257 features; Studio takes at most 256 per component.*로 거부합니다. 개수는 `features` 목록 길이 그대로입니다. 문서, 메시, 실행, 다중물리, 형상 실험실, 3D 모델 경로는 `E-DOMAIN`과 함께 400으로, 열전도, 과도 열전도, Joule 경로는 `invalid_document`로 답합니다. Python과 명령줄에는 한도가 없습니다. [문서](security.md#브라우저-studio).
