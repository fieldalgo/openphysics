# Changed

## English

- `galerkin`: `PhaseFieldCrackClosureWarning` now measures the contact a split drops. It warns when, in the broken
  triangles with negative volumetric strain, the compressive energy split "none" or "volumetric-deviatoric" drops
  against the spectral split's is at least 1 % (`CLOSURE_LOSS`) of the strain energy. The earlier rule (the share
  of the broken area compressed beyond twice the body's largest strain) stayed silent where the reaction was 6–17 %
  low. The message advises split "spectral", with `residual_stiffness` 1e-4 if its displacement solve does not
  converge. [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`: `PhaseFieldCrackClosureWarning`이 이제 분할이 버리는 접촉을 잽니다. 부피 변형률이 음수인 부서진 삼각형에서
  분할 "none"이나 "volumetric-deviatoric"이 스펙트럼 분할에 비해 버리는 압축 에너지가 변형 에너지의 1 %(`CLOSURE_LOSS`) 이상이면
  경고합니다. 이전 규칙(몸체 최대 변형률의 두 배를 넘어 압축된 부서진 넓이의 몫)은 반력이 6–17 % 낮은 곳에서 조용했습니다.
  메시지는 분할 "spectral"을 권하고, 그 변위 풀이가 수렴하지 않으면 `residual_stiffness` 1e-4를 권합니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
