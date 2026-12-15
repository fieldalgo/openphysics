# refsol.homogenization — 주기 2D 복합체의 유효 물성

[English](../../../../../packages/galerkin-refsol/homogenization.md) | **한국어**

[galerkin-refsol 개요](overview.md)

전도도와 평면 탄성의 단위 셀 균질화를 판정할 기준값입니다. 정확해, 엄밀한 경계, 수렴한 급수로 이루어지며
엔진을 import하지 않습니다.

## 규약

SI 단위: W/(m K), Pa, m. 강성 행렬은 Voigt [ε_xx, ε_yy, γ_xy](γ_xy = 2ε_xy)에 작용하며
`galerkin.elasticity.constitutive_matrix`와 순서가 같습니다. `plane`은 "strain" 또는 "stress"입니다. 원 포함체 함수는
한 변 `length`인 정사각 셀 가운데의 반지름 `radius` 원 하나(넓이 비 f = π radius²/length²)를 뜻하고 (기지, 포함체) 쌍을
받습니다. 적층은 x 방향으로 쌓이며(경계 x = 일정) 층마다 `thickness`와 재료 값 하나를 받습니다.

## 함수

| 함수 | 값 |
|---|---|
| `laminate_conductivity` | (2, 2): x 방향 직렬 1/⟨1/k⟩, y 방향 병렬 ⟨k⟩ (정확) |
| `laminate_plane_stiffness` | (3, 3): 층 경계에서 (σ_xx, σ_xy)와 ε_yy 연속 (정확) |
| `checkerboard_conductivity` | 2상 체커보드의 √(k1 k2) I (Keller 1964, Dykhne 1971; 정확) |
| `circle_area_fraction` | f |
| `wiener_conductivity_bounds` | (1/⟨1/k⟩, ⟨k⟩) |
| `hashin_shtrikman_conductivity_bounds` | 2D Hashin–Shtrikman 경계 k_a + f_b/(1/(k_b − k_a) + f_a/(2k_a)) |
| `rayleigh_square_array_conductivity` | 원의 정사각 배열에 대한 Rayleigh 다중극 해 |
| `perrins_square_array_conductivity` | Perrins–McKenzie–McPhedran(1979) 닫힌 근사식(자체 점검용) |
| `plane_constitutive` | 등방 평면 강성 |
| `voigt_reuss_plane_stiffness` | (⟨D⁻¹⟩⁻¹, ⟨D⟩) |
| `equal_shear_plane_stiffness` | 두 상의 μ가 같을 때 Hill의 정확 강성 |
| `laminate_conductivity_3d` | (3, 3): x 방향 직렬, y·z 방향 병렬 |
| `isotropic_stiffness_3d` | (6, 6) 등방 강성 |
| `laminate_stiffness_3d` | (6, 6): 층 경계에서 (σ_xx, σ_xz, σ_xy)와 (ε_yy, ε_zz, γ_yz) 연속 (정확) |
| `cube_volume_fraction` | 정육면체 셀 안 정육면체 포함체의 (length[1]/length[0])³ |
| `wiener_conductivity_bounds_3d` | 정육면체 포함체의 (1/⟨1/k⟩, ⟨k⟩) |
| `voigt_reuss_stiffness_3d` | (⟨D⁻¹⟩⁻¹, ⟨D⟩), (6, 6) |
| `equal_shear_stiffness_3d` | μ가 같은 두 상의 Hill 정확 (6, 6) 강성 |

3D 강성 행렬은 Voigt [ε_xx, ε_yy, ε_zz, γ_yz, γ_xz, γ_xy](공학 전단)에 작용합니다. 3D 적층은 (xx, yy, xy)에서 평면 변형 적층으로
줄어들며, 시험이 1e-14로 확인합니다.

## 유도

**적층 강성.** 적층 법선이 x이면 견인력 성분 σ_n = (σ_xx, σ_xy)과 접선 변형률 ε_t = ε_yy는 모든 층에서 같고
ε_n = (ε_xx, γ_xy)은 층마다 다릅니다. 층마다 σ_n = D_nn ε_n + D_nt ε_t, ⟨ε_n⟩ = E_n에서
σ_n = ⟨D_nn⁻¹⟩⁻¹(E_n + ⟨D_nn⁻¹D_nt⟩E_t), σ_t = ⟨D_tn ε_n + D_tt E_t⟩. 두 부분을 따로 계산하고 대칭을 1e-14로 확인합니다.

**Rayleigh 방법.** 원기둥 하나 둘레의 퍼텐셜은 Σ (A_l r^l + B_l r^−l) cos lθ(홀수 l)입니다. 경계 조건에서
B_l = −β a^{2l} A_l(β = (k_i − k_m)/(k_i + k_m))이고, 원기둥에서 정칙인 장은 가해진 장과 다른 모든 원기둥의 다중극을
정사각 격자합 S_n = Σ′ p^−n으로 전개한 합입니다:
−B_m/(β a^{2m}) + Σ_l C(l+m−1, m) S_{l+m} B_l = δ_{m1}, S_2 = π(이때 가해진 장이 셀 평균). 격자합은 정사각 격자의
바이어슈트라스 재귀(G_4 = Γ(1/4)⁸/(960π²), G_6 = 0, c_k = (2k−1)G_{2k},
c_k = 3/((2k+1)(k−3)) Σ_{m=2}^{k−2} c_m c_{k−m})로 얻습니다. 평균 플럭스 − 평균 장은 (k_i − k_m)/|Y| × 원판 위 장의
적분이므로 K/k_m = 1 − 2πB_1. 홀수 차수 41까지와 61까지로 풀어 차가 1e-12를 넘으면 `ValueError`(거의 닿는 원;
f = 0.6까지 확인).

**Hill 동일 전단 결과.** 두 상의 μ가 같으면 u = E x + ∇ψ, (λ + 2μ)Δψ + λ tr E = 일정(분포 의미)이 평형과 경계 조건을
만족하고 주기 ψ에서 ⟨∇∇ψ⟩ = 0입니다. 평균 응력은 λ* tr E I + 2μE, λ* = ⟨λ/(λ+2μ)⟩/⟨1/(λ+2μ)⟩이며 미세 구조와
무관합니다. 평면 응력은 λ 대신 2λμ/(λ + 2μ). 편차 부분 2μ는 메시 위에서도 정확합니다(u = E x가 이산 해).

## 검사

`tests/refsol/test_homogenization_refsol.py`: 적층 극한(단일 재료, ν = 0 분리, 대칭, Voigt/Reuss 안), Wiener 경계 사이의
체커보드, f = 0.05–0.6·k_i/k_m = 0.1, 10, 100에서 Wiener ⊇ HS ∋ Rayleigh, 격자합 대 직접 합, Rayleigh 대 Perrins 근사식
(f = 0.2에서 4e-8, 0.5에서 2e-4)과 f = 1e-4의 Maxwell Garnett 극한, Voigt/Reuss 안의 Hill 식과 단일 재료에서 D.
