# Added

## English

- `galerkin-refsol`: **`refsol.mindlin_plate`, exact plate bending fields.** Hard simply supported rectangles under uniform load (the exact Reissner–Mindlin field w_K + M_K/(kGt) summed as Lévy series), clamped and simply supported circular plates, and Kirchhoff Navier series for uniform and point loads, with deflection, rotation, curvature, moments and shear forces. Checked against the Navier double series and by central differences of the plate equations and supports. physmat gains the outputs `deflection`, `moment_per_width`, `shear_force_per_width` and `transverse_shear_strain`, and `rotation` a result place. [refsol.mindlin_plate](docs/packages/galerkin-refsol/mindlin_plate.md).

## 한국어

- `galerkin-refsol`: **판 굽힘 정확장 `refsol.mindlin_plate`.** 등분포 하중의 hard 단순지지 직사각(정확한 Reissner–Mindlin 장 w_K + M_K/(kGt)를 Lévy 급수로), clamped·단순지지 원판, 등분포·집중하중의 Kirchhoff Navier 급수를 처짐·회전·곡률·모멘트·전단력과 함께 줍니다. Navier 이중 급수와, 판 방정식과 지지 조건의 중앙 차분으로 확인합니다. physmat에 출력 `deflection`, `moment_per_width`, `shear_force_per_width`, `transverse_shear_strain`이 더해지고 `rotation`에 결과 자리가 생깁니다. [refsol.mindlin_plate](packages/galerkin-refsol/mindlin_plate.md).
