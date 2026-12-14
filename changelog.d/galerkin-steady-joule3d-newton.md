# Added

## English

- `galerkin`: **Newton's method for steady 3D Joule heating with a temperature-dependent conductivity.** `solve_steady_temperature_joule_heat_3d(..., method="newton")` takes Newton steps of the potential and the temperature together, with the 2D step-halving rule; `"picard"` stays the default and unchanged. Each state is judged by the same stopping test, so the result meets the same bounds as Picard's and keeps its accuracy (including the recorded `joule.steady3d` validation misses). On a 50 K bar the defect falls quadratically in 4 states against Picard's 36, and Newton agrees with Picard to 6e-12 K with convection, flux, contact, region models and several terminals. [Steady 3D Joule heating](docs/packages/galerkin/steady_joule_heat3d.md#newton-method).

## 한국어

- `galerkin`: **온도 의존 전도도의 정상 3D 줄 발열에 Newton 방법을 더했습니다.** `solve_steady_temperature_joule_heat_3d(..., method="newton")`은 전위와 온도를 함께 Newton 스텝으로 풀고, 2D의 스텝 반감 규칙을 씁니다. 기본값 `"picard"`는 그대로입니다. 모든 상태를 같은 멈춤 시험으로 판정하므로 결과는 Picard와 같은 한계를 만족하고 정확도도 같습니다(`joule.steady3d`에 기록한 검증 미달 포함). 50 K 막대에서 결함이 Picard 36회 대비 4개 상태 만에 2차로 줄고, 대류, 열속, 접촉, 영역별 모델, 여러 단자에서 Newton과 Picard가 6e-12 K 안에서 일치합니다. [정상 3D 줄 발열](packages/galerkin/steady_joule_heat3d.md#newton-방법).
