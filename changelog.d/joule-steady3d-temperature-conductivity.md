# Added

## English

- `galerkin`, `simcase`: **steady 3D Joule heating with a temperature-dependent electrical conductivity.** `galerkin.steady_joule_heat3d.solve_steady_temperature_joule_heat_3d` couples the 3D steady electric and heat solves by relaxed Picard iteration with the stopping test of the 2D solver, and `joule.steady3d` takes the `linear_resistivity` model of `joule.temperature2d` with `initial_temperature` and `iteration` (required with a model, refused without one). Documents with constant conductivities keep their results byte for byte. Checked against the Kohlrausch relation and the 2D kind: on the extrude route 4.1e-5 of the 50 K rise and 1.2e-4 in the current, second order; against `joule.temperature2d` 9.4e-5. On the meshloom route the first refinement converges below the registered order (1.49, 1.32) and around a hole the error at 0.25 mm is 6.9e-3 against 5e-3; both are recorded as failed gates. [Steady 3D Joule heating](docs/packages/simcase/joule_steady3d.md#temperature-dependent-conductivity).

## 한국어

- `galerkin`, `simcase`: **온도 의존 전기 전도도의 정상 3D 줄 발열.** `galerkin.steady_joule_heat3d.solve_steady_temperature_joule_heat_3d`가 3D 정상 전기·열 풀이를 2D 솔버와 같은 멈춤 시험의 완화 Picard 반복으로 결합하고, `joule.steady3d`가 `joule.temperature2d`의 `linear_resistivity` 모델을 `initial_temperature`·`iteration`과 함께 받습니다(모델이 있으면 필수, 없으면 거부). 전도도가 상수인 문서의 결과는 바이트 하나 바뀌지 않습니다. Kohlrausch 관계와 2D 종류로 확인: extrude 경로에서 50 K 상승의 4.1e-5, 전류 1.2e-4, 2차; `joule.temperature2d`와 9.4e-5. meshloom 경로의 첫 세분은 등록한 차수보다 낮고(1.49, 1.32) 구멍 둘레의 0.25 mm 오차는 5e-3에 대해 6.9e-3이며, 둘 다 실패한 관문으로 기록합니다. [정상 3D 줄 발열](packages/simcase/joule_steady3d.md#온도-의존-전도도).
