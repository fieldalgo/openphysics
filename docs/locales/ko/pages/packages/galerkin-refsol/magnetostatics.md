# refsol.magnetostatics — 2D 정자기 닫힌 해

[English](../../../../../packages/galerkin-refsol/magnetostatics.md) | **한국어**

[galerkin-refsol 개요](overview.md)

선형 2D 정자기의 닫힌 형식 기준해입니다. 평가 대상 galerkin 솔버 없이 유도했습니다. 평면 문제는
깊이 1 m당 `-div((1/mu) grad A_z) = J_z`를 풀고 `B = (dA/dy, -dA/dx)`입니다. 축대칭 문제는 전체 회전에
대해 `curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi`를 풀고 `B = (-dA/dz, (1/r) d(r A)/dr)`,
`A_phi(0, z) = 0`입니다. `mu = mu_0 mu_r`이며 `scipy.constants.mu_0`를 씁니다. `relative_permeability`는
실수 > 0이어야 합니다(복소수는 `ValueError`). 입력은 등록부 이름의 SI 값이며 `points`((x, y) 평면,
(r, z) 축대칭) 뒤는 키워드 전용입니다. `str`은 `TypeError`입니다. 각 `*_fields` 함수는
`MagnetostaticFields`를 돌려줍니다: `magnetic_vector_potential`(Wb/m), (x, y) 또는 (r, z) 성분의
`magnetic_flux_density`(T)·`magnetic_field`(A/m), `current_density`(A/m^2), `relative_permeability`.
에너지는 평면에서 깊이당 J/m, 축대칭에서 주어진 영역의 J입니다.

## 사례

| ID | 함수 | 정의 |
|---|---|---|
| P1 | `coax_fields`, `coax_inductance_per_depth`, `coax_energy_per_depth` | 동축 반지름 (a, b), `r < a`에 균일 `J = I/(pi a^2)`, `r = b`에서 `A = 0`, `relative_permeability = (심, 유전체)` |
| P2 | `thick_coax_fields`, `thick_coax_inductance_per_depth`, `thick_coax_energy_per_depth` | 반지름 (a, b, c), `r < a`에 `+I`, `b < r < c`에 균일 `-I`, `r = c` 자연 경계, 게이지 `A(c) = 0` |
| P3 | `layered_slab_fields`, `layered_slab_energy_per_depth` | 층 `x_0 < ... < x_n`, 층마다 `mu_r`, 균일 `J_z`(하나 또는 층마다), `x_0`에서 `A = 0`, 나머지 자연; 에너지는 높이 `length` 슬래브 |
| P4 | `sine_fields`, `sine_energy_per_depth` | 단위 정사각형, `A = sin(pi x) sin(pi y)`, 경계 `A = 0` |
| X1 | `uniform_patch_fields`, `uniform_patch_energy` | `A_phi = B0 r / 2`, `B = (0, B0)`, `J = 0`; 에너지는 `r <= R`, `length = (R, Z)` |
| X2 | `solenoid_fields`, `solenoid_energy`, `solenoid_inductance` | 무한히 긴 솔레노이드, 권선 반지름 (a, b)에 균일 `J_phi`, 심 `r < a`의 `mu_r`, 나머지 진공; 높이 `length` 구간의 에너지와 1회 감기 인덕턴스 |
| X3 | `axisymmetric_sine_fields`, `axisymmetric_sine_energy` | `[0, 1] x [0, 1]` m, `A_phi = r (1 - r) sin(pi z)`, 경계와 축에서 `A = 0` |

## 유도 요약

- **P1.** 원 위 앙페르: `r < a`에서 `H_phi = I r/(2 pi a^2)`, `a < r < b`에서 `I/(2 pi r)`.
  `B_phi = -dA/dr`, `A(b) = 0`에서 유전체 `A = mu_d I/(2 pi) ln(b/r)`, 심
  `A = mu_d I/(2 pi) ln(b/a) + mu_c I/(4 pi)(1 - r^2/a^2)`. 따라서
  `W' = 1/2 integral(A J) = I^2/2 * mu0/(2 pi) [mu_c/4 + mu_d ln(b/a)]`, 사전 등록 `L'`와 같습니다.
- **P2.** 반지름 r 안의 외도체 전류는 `-I (r^2 - b^2)/(c^2 - b^2)`이므로 그곳에서
  `H_phi = I (c^2 - r^2)/(2 pi r (c^2 - b^2))`, `r = c`에서 0입니다(순전류 0이라 자연 경계가 성립).
  게이지 `A(c) = 0`에서 안쪽으로 `-mu H_phi`를 적분하면 `b < r < c`에서
  `A = mu I/(2 pi (c^2-b^2)) [c^2 ln(c/r) - (c^2-r^2)/2]`, 그 안은 `A(b)`만큼 옮긴 P1 형태입니다.
  모듈은 사전 등록 `L'` 식을 돌려주고, 시험이 장 에너지에서 다시 유도해 대조합니다.
- **P3.** 장은 1차원: `H_y' = J`, `H_y(x_n) = 0`(자연), 따라서 `H_y = -integral_x^{x_n} J ds`
  (균일 J에서 `|H_y| = J (x_n - x)`, 사전 등록의 `H = J(2 - x)`(mm)에 부호를 적은 것),
  `A' = -mu H_y`, `A(x_0) = 0`: 조각별 2차이고 계면에서 `A`·`H_y`가 연속입니다. 층 에너지는
  `H_y`가 선형인 `mu_i/2 integral H_y^2 dx`입니다.
- **P4.** `J = -(1/mu) Laplacian A = 2 pi^2 A / mu`, `W' = pi^2/(4 mu)`.
- **X1.** `(1/r) d(r B0 r/2)/dr = B0`; `A = B0 r/2`에 대해 `A'' + A'/r - A/r^2 = 0`이라 `J = 0`.
  `W = B0^2/(2 mu) pi R^2 Z`. 경계값이 만드는 장이라 `W != 1/2 integral(A J) = 0`입니다.
- **X2.** 한 변이 바깥에 있는 사각형 위 앙페르: `H_z(r) = integral_r^b J ds`(바깥 0, 심에서 일정),
  따라서 `B_z = mu_r mu0 J (b-a)`, `mu0 J (b - r)`, 0. `r A = integral_0^r B_z s ds`(축에서 `A = 0`).
  `d = b - a`로 `W/height = pi a^2 mu_r mu0 J^2 d^2/2 + pi mu0 J^2 (b d^3/3 - d^4/4)`,
  `I = J d height`이면 `L = 2W/I^2 = pi mu0/height [mu_r a^2 + 2(b d/3 - d^2/4)]`.
- **X3.** `f = r(1-r)`이면 `f'' + f'/r - f/r^2 = -3`, 따라서 `J_phi = (3 + pi^2 r(1-r)) sin(pi z)/mu`;
  `B = (-pi r(1-r) cos(pi z), (2 - 3r) sin(pi z))`; `W = pi/(2 mu) (1/4 + pi^2/60)`, `1/2 integral(A J)`와 같습니다.

## 자체 검사

`tests/refsol/test_magnetostatics.py`: 돌려준 `A`의 4차 중앙 차분으로 지배 방정식과 `B = curl A`;
모든 재료 계면에서 `A`·접선 `H` 연속; 각 사례의 경계 조건; `B.H/2`와 `1/2 A J`의 독립
`scipy.integrate` 수치 적분으로 저장 에너지(경계 구동인 X1 외에는 둘이 같음); P1·P2 인덕턴스와
X2 1회 감기 인덕턴스를 `2W/I^2`로 다시 유도; 사전 등록 P3·X2 장 식; 문자열, 0 이하·복소 `mu_r`,
잘못된 반지름, 영역 밖 점의 거부.

## 한계

선형, 실수, 영역별 상수 `mu_r`; 비선형 B-H, 자석, 와전류, 복소 투자율은 없습니다. P4·X3은 단위 영역
고정입니다. P2 퍼텐셜은 게이지 `A(c) = 0`까지 정해지므로, 다른 게이지를 쓰는 솔버와는 에너지, `B`,
퍼텐셜 차이를 비교하십시오.
