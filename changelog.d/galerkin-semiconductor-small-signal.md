# Added

## English

- `galerkin`: **Small-signal AC analysis of the 2D drift–diffusion solver.** `solve_drift_diffusion(..., frequency=f)` linearises each converged bias point and returns the contacts' admittance matrix per depth, `Y = G - i omega C` in `exp(-i omega t)`, with rounding scales, a weighted-residual cross-check, the quasi-static conductance and capacitance, and an optional corner frequency. It is validated against exact RC, depletion, diode and MOS closed forms and the derivatives of DC currents and charges; the registered criteria not met (strong accumulation and the onset of inversion in the MOS C–V) are recorded. [Small-signal AC analysis](docs/packages/galerkin/semiconductor_small_signal.md).
- `physmat`: eight registry outputs for it: `admittance_per_depth`, `small_signal_conductance_per_depth`, `admittance_rounding_scale_per_depth`, `weighted_admittance_per_depth`, `weighted_admittance_rounding_scale_per_depth`, `quasi_static_conductance_per_depth`, `quasi_static_capacitance_per_depth` and `corner_frequency`.

## 한국어

- `galerkin`: **2D drift–diffusion 해석기의 소신호 AC 해석.** `solve_drift_diffusion(..., frequency=f)`는 수렴한 각 바이어스 점을 선형화해, 접촉의 깊이당 어드미턴스 행렬 `Y = G - i omega C`(`exp(-i omega t)`)를 반올림 크기, 가중 잔차 교차 검사, 준정적 컨덕턴스와 정전용량, 선택적 corner frequency와 함께 돌려줍니다. 정확한 RC, 공핍, 다이오드, MOS 닫힌 식과 직류 전류·전하의 도함수로 검증했고, 충족하지 못한 등록 기준(MOS C–V의 강한 축적과 반전 시작)을 기록합니다. [소신호 AC 해석](packages/galerkin/semiconductor_small_signal.md).
- `physmat`: 이를 위한 레지스트리 출력 여덟 개: `admittance_per_depth`, `small_signal_conductance_per_depth`, `admittance_rounding_scale_per_depth`, `weighted_admittance_per_depth`, `weighted_admittance_rounding_scale_per_depth`, `quasi_static_conductance_per_depth`, `quasi_static_capacitance_per_depth`, `corner_frequency`.
