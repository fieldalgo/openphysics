# Added

## English

- `galerkin-refsol`: **`refsol.eddy_current_3d`, closed-form 3D quasi-static eddy-current references.** In `exp(-i omega t)`: a conducting, permeable sphere in a uniform AC field (fields at points including the vector potential, induced dipole moment, absorbed power; Landau-Lifshitz converted to SI), an infinite cylinder in an axial AC field, the DC mutual inductance of coaxial loops (elliptic integrals) and the self-inductance of a round-wire loop (quadrature). Derived without the solver; self-checked by finite-difference Maxwell equations, loss by quadrature and surface flux, low-frequency and skin limits and two independent loop quadratures. [refsol.eddy_current_3d](docs/packages/galerkin-refsol/eddy_current_3d.md).

## 한국어

- `galerkin-refsol`: **3D 준정적 와전류 닫힌 기준해 `refsol.eddy_current_3d`.** `exp(-i omega t)`로: 균일 교류장 속 투자 도체 구(벡터 퍼텐셜을 포함한 점의 장, 유도 쌍극자 모멘트, 흡수 전력; SI로 옮긴 Landau-Lifshitz), 축 방향 교류장 속 무한 원통, 동축 고리 직류 상호 인덕턴스(타원 적분)와 둥근 도선 고리 자기 인덕턴스(수치 적분). 솔버 없이 유도했고 유한차분 맥스웰, 수치 적분·표면 흐름 손실, 저주파·표피 극한, 서로 다른 두 고리 적분으로 자체 검사합니다. [refsol.eddy_current_3d](packages/galerkin-refsol/eddy_current_3d.md).
