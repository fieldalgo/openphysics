# Added

## English

- `galerkin-refsol`: **`refsol.eddy_current`, closed-form 2D time-harmonic eddy-current impedance for grading a planar `A_z` solver with total-current constraints.** Round-wire internal impedance (`q I0(qa)/(2 pi a sigma I1(qa))`), alone or inside an ideal return, a coax whose inner and outer conductors are both skin-affected, and a bar in a slot behind a gap (`q coth(qt)/(sigma w) + i omega mu0 g/w`), each with `A`, `B`, `H` and `J` phasors at points and a `SeriesImpedance` (public `exp(-i omega t)`, `Z = R - i omega L`, with real R and L and the skin depth). Derived without the solver; self-checked by finite differences, `scipy.integrate` loss and inductance, DC limits against `refsol.magnetostatics` and surface-impedance limits. [refsol.eddy_current](docs/packages/galerkin-refsol/eddy_current.md).

## 한국어

- `galerkin-refsol`: **총전류 구속 평면 `A_z` 솔버를 판정할 2D 시간 조화 와전류 임피던스 닫힌 해 `refsol.eddy_current`.** 단독 또는 이상 귀로 안의 둥근 도선 내부 임피던스(`q I0(qa)/(2 pi a sigma I1(qa))`), 속·외도체 모두 표피 효과가 있는 동축, 틈 뒤 슬롯 막대(`q coth(qt)/(sigma w) + i omega mu0 g/w`). 각각 점의 `A`·`B`·`H`·`J` 페이저와 `SeriesImpedance`(공개 `exp(-i omega t)`, `Z = R - i omega L`, 실수 R·L과 표피 깊이)를 줍니다. 솔버 없이 유도했고 유한차분, `scipy.integrate` 손실·인덕턴스, `refsol.magnetostatics`에 대한 직류 극한, 표면 임피던스 극한으로 자체 검사합니다. [refsol.eddy_current](packages/galerkin-refsol/eddy_current.md).
