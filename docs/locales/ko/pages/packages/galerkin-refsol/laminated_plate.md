# refsol.laminated_plate — 적층 강성과 적층 판 정확장

[English](../../../../../packages/galerkin-refsol/laminated_plate.md) | **한국어**

[galerkin-refsol 개요](overview.md)

적층 판 솔버 판정용 적층 강성 행렬과 1차 전단 변형(FSDT) 정확장. 엔진을 import하지 않습니다.

## 함수

| 함수 | 결과 |
|---|---|
| `layer(thickness, youngs_modulus=(E1, E2), poisson_ratio, shear_modulus=(G12, G13, G23), linear_expansion_coefficient=(α1, α2), rotation=θ)` | 직교 이방 층 하나(레코드); θ는 x에서 섬유 축까지 rad |
| `isotropic_layer(thickness, youngs_modulus, poisson_ratio, linear_expansion_coefficient)` | 등방 층 하나 |
| `laminate(layers, shear_correction_factor)` | `Laminate`: `extensional_stiffness` A, `coupling_stiffness` B, `bending_stiffness` D, `transverse_shear_stiffness` A_s |
| `cross_ply_navier(points, layers, length=(a, b), shear_correction_factor, gauge_pressure, temperature_change, temperature_gradient, distribution, terms, kirchhoff)` | 단순지지(SS-1) 직교 적층 직사각의 `LaminateFields`: 처짐, 회전, 면내 변위, 곡률, 기준면 변형률, 막 합력, 모멘트, 전단력 |
| `free_plate_thermal(layers, temperature_change, temperature_gradient)` | 균일 온도 변화 아래 자유 적층의 (변형률, 곡률) |

층은 아래(z = −h/2)부터 적고 기준면은 중앙입니다. 규약은 `galerkin.laminated_plate`와 같습니다:
u_a(z) = u_a − z β_a, N = A ε⁰ − B κ − N_T, M = B ε⁰ − D κ − M_T(M = ∫ z σ dz), Q = A_s (∇w − β),
B = ½ Σ Q̄ (z²ₖ₊₁ − z²ₖ)(J. N. Reddy, *Mechanics of Laminated Composite Plates and Shells*, 2판, CRC 2004,
식 3.3.17). `gauge_pressure`는 윗면에 작용합니다(+z 방향 q = −p).

## 유도

- **강성.** Q̄ = Tᵀ Q T(T는 섬유 축으로의 공학 변형률 변환); Q̄ₛ = Rᵀ diag(G13, G23) R; 판 축의 α = T⁻¹ (α1, α2, 0).
  층별 1, z, z² 적분(열 합력은 ΔT0 + g z)은 정확합니다.
- **직교 적층 Navier(SS-1).** 모든 층이 0° 또는 90°라 A16 = A26 = B16 = B26 = D16 = D26 = 0이고 A_s는 대각. x = 0, a에서
  w = 0, β_y = 0, u_y = 0, N_xx = M_xx = 0(y = 0, b도 같음). 모드 u_x = U cos αx sin γy, u_y = V sin αx cos γy,
  w = W sin αx sin γy, β_x = X cos αx sin γy, β_y = Y sin αx cos γy(α = mπ/a, γ = nπ/b)가 이 지지를 만족하고 서로
  분리되어, 진폭 벡터마다 한 모드 에너지의 5 × 5 계를 풉니다. 하중·온도는 사인 한 모드(`distribution="sinusoidal"`)
  또는 균일(홀수 모드 `terms`까지, 계수 16/(π² m n)). `kirchhoff=True`는 β = ∇w(고전 적층 이론).
- **자유 판.** 자유 적층의 균일 ΔT는 N = M = 0인 상수 ε⁰, κ를 줍니다: [A, −B; B, −D] [ε⁰; κ] = [N_T; M_T].

## 확인

`tests/refsol/test_laminated_plate_reference.py`:

- **인쇄값.** [0/90] 흑연/에폭시 적층의 A, B, D가 D. Roylance, *Laminated Composite Plates*, MIT 3.11 강의 노트(2000),
  Example 2의 인쇄값과 각각 마지막 자리 반 단위 안.
- **대칭 적층**은 B = 0.
- **등방 단층** 등분포 하중이 `refsol.mindlin_plate`와 1e-8 이내(급수는 399항에서 자름).
- **판 방정식.** 압력·온도 기울기·평균 온도에서 직교 적층 장의 중앙 차분이 div N = 0, div M = Q, div Q = −q를 만족.
- **대칭 직교 적층에 평균 온도**를 주면 굽지 않음.
- **자유 바이메탈 곡률.** 같은 포아송 비에서 Timoshenko(`refsol.bimetal`) 값과 같고 부호 규약만 반대: 두 층 모두 탄성률이
  E/(1 − ν)로 들어가고 곡률은 그 비에만 의존.
