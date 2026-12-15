# Added

## English

- `galerkin`: **3D piezoelectric modes and harmonic response.** `galerkin.piezoelectric3d.solve_piezoelectric_modes_3d` returns the lowest undamped natural frequencies with electrodes shorted (0 V) or open (floating), the potential condensed exactly and the eigenproblem solved densely or by shift-invert Lanczos; mass-normalized displacement and potential shapes. `solve_piezoelectric_harmonic_3d` solves the lossless steady response per frequency in `exp(-i omega t)`, with electrode charges and currents for admittances. Validated against pre-registered criteria: thickness-mode resonance and antiresonance with `k_t` (orders 2 and 4), the 1D admittance, static `k_33`, and blind stored scikit-fem frequencies. [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md).

## 한국어

- `galerkin`: **3D 압전 모드와 조화 응답.** `galerkin.piezoelectric3d.solve_piezoelectric_modes_3d`는 전극을 단락(0 V)하거나 개방(부유)한 채로 감쇠 없는 가장 낮은 고유 진동수를 돌려줍니다. 전위는 정확히 응축하고 고유값 문제는 밀집 행렬이나 shift-invert Lanczos로 풀며, 질량 정규화한 변위·전위 모양을 줍니다. `solve_piezoelectric_harmonic_3d`는 `exp(-i omega t)`에서 진동수마다 무손실 정상 응답을 풀고, 어드미턴스에 쓸 전극 전하와 전류를 줍니다. 사전 등록한 기준으로 검증했습니다: `k_t`를 곁들인 두께 모드 공진·반공진(차수 2와 4), 1D 어드미턴스, 정적 `k_33`, 맹검 scikit-fem 저장 진동수. [3D 압전](packages/galerkin/piezoelectric3d.md).
