# Fixed

## English

- `galerkin`: `galerkin.phase_field_fracture2d` stops with `PhaseFieldConvergenceError` when a converged step under
  a traction has separated (a loaded part reaches its supports only through broken nodes): a traction past the
  peak stress, or a small one on a through crack, was carried by the residual stiffness alone and returned as
  converged. A large rigid motion now converges (the displacement Newton test counts the rounding of B u). The error keeps the
  converged steps; `simcase`'s `E-PATH-STOPPED` then advises a prescribed displacement.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`는 견인력 아래 수렴한 단계가 분리되면(하중 받는 부분이 부서진 절점을
  거쳐서만 지지에 닿으면) `PhaseFieldConvergenceError`로 멈춥니다. 최대 응력을 넘는 견인력이나 관통 균열의 작은 견인력이
  잔류 강성만으로 버텨 수렴한 것처럼 돌아왔습니다. 큰 강체 운동은 이제 수렴합니다(변위 Newton 판정이 B u의 반올림을 셈). 오류는 수렴한 단계를 남기고, `simcase`의 `E-PATH-STOPPED`는 변위 지정을 조언합니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
