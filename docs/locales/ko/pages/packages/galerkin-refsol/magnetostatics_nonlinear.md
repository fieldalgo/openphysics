# refsol.magnetostatics_nonlinear — 비선형 B-H 정자기 닫힌 해

[English](../../../../../packages/galerkin-refsol/magnetostatics_nonlinear.md) | **한국어**

[galerkin-refsol 개요](overview.md) · [refsol.magnetostatics](magnetostatics.md)

단값·등방 비선형 B-H 곡선을 가진 2D 정자기 기준해입니다. 앙페르 법칙이 재료와 무관하게 H를 정하는 형상이라
B, A, 에너지, 공에너지, 쇄교 자속이 닫힌 꼴입니다. 평가 대상 galerkin 솔버와 독립으로 유도했습니다.

## Froehlich 곡선

`B = mu0 H + H/(alpha + beta |H|)`, `alpha = 1/(mu0 (mu_i - 1))`, `beta = 1/B_s`
(`initial_relative_permeability` mu_i > 1, `saturation_flux_density` B_s > 0). 초기 기울기는 `mu0 mu_i`, 기울기는
mu0로, `B - mu0 H`는 B_s로 갑니다. `x = beta |H|/alpha`로:

- `H(B)`: `mu0 beta H^2 + (mu0 alpha + 1 - beta B) H - alpha B = 0`의 근 `H >= 0`, 상쇄 없는 꼴로 계산.
- 공에너지 밀도 `w'(H) = integral_0^H B dH = mu0 H^2/2 + (alpha/beta^2)(x - ln(1+x))`.
- 에너지 밀도 `w(B) = integral_0^B H dB = B H - w'(H)`.
- `integral_0^H w' dH = mu0 H^3/6 + (alpha^2/beta^3)(x^2/2 - (1+x) ln(1+x) + x)`.
- `integral_0^H t B(t) dt = mu0 H^3/3 + (alpha^2/beta^3)(x^2/2 - x + ln(1+x))`.

`x < 0.1`에서는 괄호를 거듭제곱 급수로 더해 `B_s -> 무한대`(선형 `mu_i`)와 `mu_i -> 1`(진공)에서 상쇄가 없습니다.
`froehlich_curve`는 주어진 B에서 H, w, w', 할선·미분 비투자율을 돌려줍니다.

## 사례

| 함수 | 사례 | 앙페르로 정한 H | 닫힌 꼴 |
|---|---|---|---|
| `slab_fields`, `slab_integrals` | N1 층 `position = (p0, p1, p2)`: p0..p1 선형, p1..p2 Froehlich, 균일 `J_z`, `A(p0) = 0`, 나머지 자연 | `H_y = -J (p2 - x)` | 층마다 `A(x) = sign(J)[w'(U) - w'(u)]/|J|`(`u = |J|(p2 - x)`; `A' = sign(J) F(u)`, `du = -|J| dx`); W', B.H 적분, Lambda는 위 적분으로 |
| `coax_fields`, `coax_integrals` | N2 균일 J의 속도체 `r < a`(선형), Froehlich 고리 `a < r < b`, `A(b) = 0` | `H_phi = I/(2 pi r)` | `u = |I|/(2 pi r)`로 `A = (I/2 pi)[(mu0 + 1/alpha) ln(b/r) - (ln(1+x_r) - ln(1+x_b))/alpha]`; 고리 B.H 적분 `= |I| A(a)`; 고리 W' `= (I^2/2 pi)[((mu0 + 1/alpha)/2) ln(b/a) + (g(x_b) - g(x_a) - (ln(1+x_a) - ln(1+x_b))/2)/alpha]`, `g = (x - ln(1+x))/(2x^2)`; Lambda = 속도체 평균 A `= A(a) + mu_c I/(8 pi)` |
| `solenoid_fields`, `solenoid_integrals` | N3 Froehlich 심의 두꺼운 권선 긴 솔레노이드(권선 a..b, 균일 J_phi) | `H_core = J (b - a)` | `B_core = F(H_core)`; 권선은 선형 X2와 같음; 높이 `length` 구간의 W, W'; 1회 감기 `Lambda = Phi_core + (2 pi mu0 J/d) M` |

`*_integrals`는 에너지 W, 공에너지 W'(`W + W' = integral B.H`), 쇄교 자속 `Lambda = (1/I) integral J A`를
돌려줍니다. 평면은 깊이 미터당(J/m, Wb/m; Lambda는 도체 평균 `A_z`), 축대칭은 주어진 영역(J, Wb;
`I = J (b - a) height`). `dW'/dI = Lambda`.

## 자체 검사

`tests/refsol/test_magnetostatics_nonlinear.py`:
- **곡선:** H(B)가 시험에 따로 적은 곡선의 역함수이고, w·w'가 `scipy.integrate` 수치 적분과 같습니다(1e-10).
  `w + w' = BH`, 할선·미분 투자율, 초기·점근 기울기, `B - mu0 H -> B_s`, 홀함수 대칭, x = 0.1에서 급수·닫힌 꼴 연결을 확인합니다.
- **장:** 지배식(4차 차분으로 `B = curl A`), 경계 조건, 계면의 A·접선 H 연속.
- **적분:** 낮은 포화와 깊은 포화(N1은 `0.5 B_s`, `2 B_s`; N2·N3은 거의 선형부터 `2 B_s` 너머까지)에서 W, W',
  B.H 적분, Lambda를 수치 적분과 대조합니다(1e-9–1e-10). `h = 1e-4 I` 중앙차분으로 `dW'/dI = Lambda`(1e-6).
- **선형 극한:** `mu_i -> 1`, `B_s -> 무한대`에서 `refsol.magnetostatics` P3·P1·X2와 맞습니다(1e-6).
- **거부.**

## 한계

단값, 등방, 이력·자석·온도 의존 없음. 앙페르가 H를 정하는 형상만 다룹니다. 표 B-H 곡선은 없습니다(닫힌 꼴에
Froehlich 적분이 필요).
