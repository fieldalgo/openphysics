# refsol.reacting_species — 반응이 있는 희석 화학종의 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/reacting_species.md) | **한국어**

[galerkin-refsol 개요](overview.md)

반응이 있는 희석 화학종 수송 솔버를 판정하는 닫힌 꼴 레퍼런스입니다. 엔진을 import하지 않습니다.
입력은 모두 레지스트리 이름의 키워드 전용 SI 수입니다. `first_order_rate_constant`는 1차 반응의 속도
상수 k(1/s)이고, 그 반응 속도는 부피당 k c입니다. 1차원 레퍼런스는 `advection_velocity = (u, 0)`처럼
x 방향 속도를 받습니다.

## 함수

| 함수 | 결과 |
|---|---|
| `danckwerts_reactor(length, advection_velocity, diffusion_coefficient, first_order_rate_constant, reference_concentration)` | `DanckwertsReactor`: `concentration(points)`, `exit_ratio` c(L)/c_in, `peclet_number` uL/D, `damkohler_number` kL/u |
| `thiele_slab(thickness, diffusion_coefficient, first_order_rate_constant, prescribed_concentration)` | `ThieleSlab`: `concentration(points)`, `thiele_modulus` φ, `effectiveness_factor` tanh φ / φ |
| `thiele_cylinder(radius, diffusion_coefficient, first_order_rate_constant, prescribed_concentration)` | `ThieleCylinder`: 원판 단면의 `concentration(points)`, `effectiveness_factor` 2 I₁(φ) / (φ I₀(φ)) |
| `linear_network_slab(length, diffusion_coefficient=(D_i), first_order_rate_constant=(k_ij), prescribed_concentration=(c_i))` | `LinearNetworkSlab`: `concentration(points)`, 화학종마다 한 행 |
| `fisher_kpp_front_speed(diffusion_coefficient, first_order_rate_constant, time)` | √(Dk) [2 − 3/(2kt) + 3√π/(2(kt)^{3/2})], 단위 m/s |
| `fisher_kpp_front_position(diffusion_coefficient, first_order_rate_constant, time)` | √(D/k) [2kt − (3/2) ln(kt) − 3√π (kt)^{−1/2}], 단위 m, 상수 차이 무시; `time`은 배열도 됨 |
| `taylor_aris_dispersion(gap, diffusion_coefficient, advection_velocity=(U_mean, 0))` | D (1 + Pe²/210), 여기서 Pe = U_mean · gap / D |
| `rotating_gaussian(angular_velocity, diffusion_coefficient, length, position, reference_concentration)` | `RotatingGaussian`: `concentration(points, time=)`와 `centre(time=)` |
| `outflow_layer(points, length, advection_velocity, diffusion_coefficient, prescribed_concentration=(c_0, c_L))` | u c′ = D c″의 정상 분포 |

## 유도와 출처

- **Danckwerts 반응기**(Danckwerts 1953; Levenspiel, *Chemical Reaction Engineering*, 3판, 13장).
  - 방정식은 D c″ − u c′ − k c = 0이고, 경계 조건은 u c_in = u c(0) − D c′(0)와 c′(L) = 0입니다.
  - 해는 c = a e^{m₁(x−L)} + b e^{m₂x}입니다. 여기서 m₁,₂ = u(1 ± q)/(2D), q = √(1 + 4 Da/Pe),
    Pe = uL/D, Da = kL/u입니다. 커지는 항을 x = L에서부터 쓰므로 Pe가 커도 넘치지 않습니다.
  - 출구 비율은 4q e^{Pe/2} / ((1+q)² e^{qPe/2} − (1−q)² e^{−qPe/2})입니다.
- **Thiele**(Thiele 1939; Aris 1975).
  - 평판은 φ = thickness·√(k/D), 원기둥은 φ = radius·√(k/D)입니다.
  - 분포는 평판에서 cosh(φx/L)/cosh φ, 원기둥에서 I₀(φr/R)/I₀(φ)이고, 각각 표면 농도를 곱합니다.
- **선형 반응망.**
  - 각 D_i c_i″ = Σ_j (k_ij c_i − k_ji c_j)이고, k_ij는 화학종 i를 j로 바꿉니다.
  - 해는 diag(1/D) K의 양의 고윳값 λ마다 cosh(√λ (L − x)) 모드 하나, 영 고윳값에는 상수입니다.
  - 닫힌 꼴에는 음이 아닌 실수 고윳값과 독립인 고유 벡터가 필요합니다. 속도가 같은 A → B → C → A 같은
    순환(복소 고윳값)과 결함 행렬(k₁/D_A = k₂/D_B인 A → B → C)은 거절합니다.
- **Fisher–KPP**(Fisher 1937; Kolmogorov, Petrovsky, Piskunov 1937; Bramson 1983; Ebert, van Saarloos 2000).
  - c_t = D c_xx + k c(1 − c/c_ref)의 끌려가는 전선은 2√(Dk)로 움직입니다. Bramson 보정은
    −(3/2)√(D/k)/t이고, Ebert와 van Saarloos는 다음 항 +(3√π/2)√(D/k)/(k^{1/2} t^{3/2})를 줍니다.
  - 위치는 속도의 시간 적분입니다. 측정한 전선의 출력 시각에 대해 위치를 최소제곱으로 맞춘 기울기가
    그 전선 속도의 레퍼런스입니다.
  - 점근 전개이므로 k t ≫ 1에서 성립합니다.
- **Taylor–Aris**(Taylor 1953; Aris 1956; Wooding 1960). 평면 Poiseuille 흐름의 세포 문제에서
  D_eff − D = U²h²/D ∫₀¹ F² dη이고, F(η) = 3η² − 2η³ − η이며 ∫₀¹ F² dη = 1/210은 정확한 값입니다.
- **회전 가우스.**
  - c = c₀ s₀²/(s₀² + 2Dt) exp(−|x − X(t)|² / (2(s₀² + 2Dt)))이고, 중심 X(t)는 ωt만큼 돕니다.
  - u = ω(−y, x)인 c_t + u·∇c = D Δc의 정확해입니다.
- **유출 경계층.**
  - c = c₀ + (c_L − c₀)(e^{Pe x/L} − 1)/(e^{Pe} − 1)입니다.
  - 넘치지 않도록 (e^{Pe(x/L−1)} − e^{−Pe}) / (1 − e^{−Pe})로 계산합니다.

## 큰 매개변수

Pe, φ, √λ L이 커도 모든 분포와 인자를 넘치지 않게 계산합니다.
- Danckwerts 출구 비율은 4q e^{(1−q)Pe/2} / ((1+q)² − (1−q)² e^{−qPe})로 계산합니다.
- 평판과 반응망의 모드는 커지는 지수를 묶어 냅니다.
- 원기둥은 지수로 눈금을 맞춘 Bessel 함수 `i0e`, `i1e`를 씁니다.

`linear_network_slab`에서는 `first_order_rate_constant`가 0이어도 되며, 0은 "그 반응이 없음"을 뜻합니다.
다른 함수에서는 양수여야 합니다.

## 검사

`tests/refsol/test_reacting_species.py`:
- Danckwerts, Thiele, 반응망, 유출 경계층 분포는 SciPy `solve_bvp`(무차원 문제, tol 1e-10)와 1e-10
  이내로 일치합니다. 효율 인자는 `solve_bvp` 분포를 `quad`로 적분한 값과 일치합니다.
- 경우에는 Pe = 200과 400, 화학종 셋의 반응망이 들어 있습니다.
- 원기둥은 r = 0에서 시작하는 `solve_bvp`의 특이항 꼴을 씁니다.
- 회전 가우스의 PDE 잔차는 SymPy에서 0으로 단순화되고, 움직이는 중심 근처의 값은 SymPy 식과 상대
  1e-10 이내로 일치합니다.
- Taylor–Aris의 1/210은 세포 문제의 정확한 적분입니다.
- Fisher–KPP 속도는 발표된 세 항으로, 위치는 차분해서 속도와 맞는지로 검사합니다. 둘 다 수치로 구한 전선과는
  비교하지 않습니다.
- 물리량에 문자열을 주면 `TypeError`이고, x 방향이 아닌 속도는 거절합니다.
