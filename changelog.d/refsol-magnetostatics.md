# Added

## English

- `galerkin-refsol`: **`refsol.magnetostatics`, closed-form 2D magnetostatics for grading a planar `A_z` and axisymmetric `A_phi` solver.** Planar coax (P1, core and dielectric `mu_r`), thick-outer-conductor coax with a natural outer boundary (P2), layered slab (P3) and a sine manufactured field (P4); axisymmetric uniform-B patch (X1), long thick-wound solenoid with a permeable core (X2) and a manufactured `A_phi = r (1 - r) sin(pi z)` (X3). Each gives `A`, `B`, `H` and `J` at points, the stored energy (J/m planar, J axisymmetric) and, where defined, the inductance. Derived without the solver; self-checked by finite differences, interface and boundary conditions and `scipy.integrate` energies. [refsol.magnetostatics](docs/packages/galerkin-refsol/magnetostatics.md).

## 한국어

- `galerkin-refsol`: **평면 `A_z`·축대칭 `A_phi` 솔버를 판정할 2D 정자기 닫힌 해 `refsol.magnetostatics`.** 평면 동축(P1, 심·유전체 `mu_r`), 바깥 자연 경계의 두꺼운 외도체 동축(P2), 층 슬래브(P3), 사인 제조해(P4); 축대칭 균일 B 패치(X1), 투자 심을 가진 두꺼운 권선 긴 솔레노이드(X2), 제조 `A_phi = r (1 - r) sin(pi z)`(X3). 각각 점의 `A`·`B`·`H`·`J`, 저장 에너지(평면 J/m, 축대칭 J), 정의된 경우 인덕턴스를 줍니다. 솔버 없이 유도했고 유한차분, 계면·경계 조건, `scipy.integrate` 에너지로 자체 검사합니다. [refsol.magnetostatics](packages/galerkin-refsol/magnetostatics.md).
