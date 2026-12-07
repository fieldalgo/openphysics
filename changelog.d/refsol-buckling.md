# Added

## English

- `galerkin-refsol`: **`refsol.buckling`, closed-form elastic buckling.** Euler columns with four end conditions, shear-deformable columns in the Engesser and Haringx forms (with the clamped-pinned characteristic equation and the mode shapes), Cowper shear correction factors, and simply supported rectangular plates under uniaxial or biaxial load (Bryan). Derived without the buckling solver; checked by differences of the governing equations in 50-digit arithmetic, an independent Chebyshev collocation eigen solve and classic values. physmat gains `second_moment_of_area`, `cross_section_area`, `shear_correction_factor`, `load_ratio`, `half_wave_count` and the outputs `critical_force`, `critical_force_per_length` and `plate_buckling_coefficient`. [refsol.buckling](docs/packages/galerkin-refsol/buckling.md).

## 한국어

- `galerkin-refsol`: **탄성 좌굴 닫힌 꼴 `refsol.buckling`.** 네 끝 조건의 Euler 기둥, Engesser·Haringx 꼴의 전단 변형 기둥(고정–핀 특성 방정식과 모드 포함), Cowper 전단 보정 계수, 일축·이축 하중의 단순 지지 직사각 판(Bryan). 좌굴 솔버 없이 유도했고, 50자리 산술로 지배 방정식을 차분하고 독립 Chebyshev 콜로케이션 고유값 풀이와 고전 값으로 확인합니다. physmat에 `second_moment_of_area`, `cross_section_area`, `shear_correction_factor`, `load_ratio`, `half_wave_count`, 출력 `critical_force`, `critical_force_per_length`, `plate_buckling_coefficient`가 더해집니다. [refsol.buckling](packages/galerkin-refsol/buckling.md).
