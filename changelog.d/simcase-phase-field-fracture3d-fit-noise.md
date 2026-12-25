# Fixed

## English

- `simcase`: a parameter fit over a `mechanics.phase_field_fracture3d` document takes the noise of an iterative or
  nonlinear solve with no stated tolerance (assumed 1e-6), as for every kind that is not one direct linear solve; the
  kind was missing from `ASSUMED_KINDS`. [Parameter fits](docs/packages/simcase/fit.md).

## 한국어

- `simcase`: `mechanics.phase_field_fracture3d` 문서의 매개변수 맞춤은 직접 선형 풀이 한 번이 아닌 모든 종류처럼, 허용 오차를
  밝히지 않은 반복·비선형 풀이의 잡음(1e-6으로 가정)을 씁니다. 이 종류가 `ASSUMED_KINDS`에 빠져 있었습니다.
  [매개변수 맞춤](packages/simcase/fit.md).
