# Fixed

## English

- `galerkin`: `galerkin.phase_field_fracture2d` stops with `PhaseFieldConvergenceError` when a converged step has
  separated (its largest displacement exceeds the body's size): a traction past the peak stress was carried by the
  residual stiffness alone and returned as converged with displacements of 1e3 times the body. The error keeps the
  converged steps; `simcase`'s `E-PATH-STOPPED` then advises a prescribed displacement.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`는 수렴한 단계가 분리되면(가장 큰 변위가 물체 크기를 넘으면)
  `PhaseFieldConvergenceError`로 멈춥니다. 최대 응력을 넘는 견인력이 잔류 강성만으로 버텨 물체의 1e3배 변위로 수렴한
  것처럼 돌아왔습니다. 오류는 수렴한 단계를 남기고, `simcase`의 `E-PATH-STOPPED`는 변위 지정을 조언합니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
