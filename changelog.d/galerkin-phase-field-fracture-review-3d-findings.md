# Changed

## English

- `galerkin`: `galerkin.phase_field_fracture2d` takes four findings of the independent review of the 3D engine that
  hold in 2D. A step whose largest damage driving forces (1 − d) ψ⁺ lie in triangles longer than l/2 now warns
  (`PhaseFieldResolutionWarning`), so a coarse crack tip, which carries a larger load, is no longer silent until the
  crack has run. The length-scale warning fires above a quarter of the body (it was ten times the body): the band
  no longer fits and a crack's energy falls to about size / (2 l) of Gc. A piece held only through broken nodes
  under a traction stops with `PhaseFieldConvergenceError` even when another load stores more energy elsewhere,
  and with `residual_stiffness` 0 always. A singular displacement matrix raises `PhaseFieldConvergenceError` naming
  `residual_stiffness`, with the converged steps kept, instead of a raw SciPy error. The strength warning of the
  3D engine has no 2D counterpart. [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`에 3D 엔진 독립 검토의 지적 가운데 2D에도 해당하는 네 가지를 넣었습니다.
  손상 구동력 (1 − d) ψ⁺가 가장 큰 삼각형이 l/2보다 긴 단계는 이제 경고합니다(`PhaseFieldResolutionWarning`). 더 큰 하중을
  견디는 거친 균열 끝이 균열이 달릴 때까지 조용하지 않습니다. 길이 척도 경고는 몸체의 4분의 1을 넘을 때 납니다(전에는 몸체의
  10배). 띠가 들어가지 않고 균열의 에너지가 Gc의 약 size / (2 l)로 줄어듭니다. 부서진 절점으로만 잡힌 조각이 견인력을 받으면,
  다른 하중이 다른 곳에 더 많은 에너지를 저장해도 `PhaseFieldConvergenceError`로 멈추고, `residual_stiffness`가 0이면 언제나
  멈춥니다. 특이한 변위 행렬은 SciPy 오류 그대로가 아니라 `residual_stiffness`를 말하는 `PhaseFieldConvergenceError`가 되고,
  수렴한 단계는 남습니다. 3D 엔진의 강도 경고는 2D에 대응하는 것이 없습니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
