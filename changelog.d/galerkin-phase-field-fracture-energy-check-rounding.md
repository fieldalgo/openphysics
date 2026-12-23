# Fixed

## English

- `galerkin`: the energy-rise checks of `galerkin.phase_field_fracture2d` allow the rounding of the absolute
  energy terms: with a length scale far above the body's size (l = 1 m on a 4 mm bar) the gradient term of a
  nearly uniform damage rounds to about 1e-11 J/m, and the check raised `PhaseFieldConvergenceError` on a step
  that had lowered the energy. In the validation cases the old allowance still governs. The messages print floats.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`의 에너지 증가 검사가 에너지 항 절댓값의 반올림을 허용합니다. 길이 척도가
  몸체보다 훨씬 크면(4 mm 막대에 l = 1 m) 거의 균일한 손상의 기울기 항이 약 1e-11 J/m 반올림되어, 에너지를 낮춘 단계에서
  `PhaseFieldConvergenceError`가 났습니다. 검증 사례에서는 예전 허용값이 그대로 정합니다. 메시지는 실수를 보입니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
