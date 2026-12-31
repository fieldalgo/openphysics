# Changed

## English

- `simcase`: **a load that a transient species step does not resolve is told as `W-LOAD-RESOLUTION`.** The engines' `LoadResolutionWarning` now maps to its own code, which the transient conjugate heat documents brought; transient species documents, which reported it as `W-ENGINE`, give the same code. [Warnings](docs/guide/warnings.md).

## 한국어

- `simcase`: **과도 화학종 단계가 풀어내지 못한 하중을 `W-LOAD-RESOLUTION`으로 알립니다.** 엔진의 `LoadResolutionWarning`이 과도 공액 열전달 문서와 함께 들어온 자신의 코드로 이어지고, 이를 `W-ENGINE`으로 알리던 과도 화학종 문서도 같은 코드를 냅니다. [경고](guide/warnings.md).
