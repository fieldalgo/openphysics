# refsol.eddy_current — 2D 와전류 임피던스 닫힌 해

[English](../../../../../packages/galerkin-refsol/eddy_current.md) | **한국어**

[galerkin-refsol 개요](overview.md) · [refsol.magnetostatics](magnetostatics.md)

시간 조화 평면 와전류의 닫힌 형식 기준해입니다. 평가 대상 galerkin 솔버 없이 유도했습니다. 각 도체는
균일한 인가 전기장 `E_k`(미터당 전압)로 구동되고, `E_k`는 도체의 총전류가 주어진 `I`가 되도록 정해집니다.

```text
-div((1/mu) grad A_z) = J_z,   J_z = sigma (E_k - i omega A_z)   (exp(+i omega t)로 적음)
Z = (E_k,1 - E_k,2) / I   (Ohm/m),   B = (dA/dy, -dA/dx)
```

도체 안에서 `Laplacian J = q^2 J`, `q^2 = i omega mu sigma`, `q = (1 + i)/delta`, 표피 깊이
`delta = sqrt(2/(omega mu sigma))`입니다.

**위상 규약.** 공개 복소값은 refsol의 다른 모듈처럼 `exp(-i omega t)`를 따릅니다. 닫힌 식은
`exp(+i omega t)`로 계산하고 `refsol._conventions`에서 한 번 켤레를 취합니다. 따라서 공개 임피던스
(`SeriesImpedance.impedance_per_length`, Ohm/m)는 `Z = R - i omega L`입니다. `SeriesImpedance`는 규약과 무관한 실수 `resistance_per_length`(Ohm/m),
`inductance_per_length`(H/m)와 `skin_depth`도 줍니다. 복소 `current`는 공개 페이저이고 장
(`EddyCurrentFields`: `magnetic_vector_potential`, `magnetic_flux_density`, `magnetic_field`,
`current_density`)은 그에 비례합니다. 페이저는 최댓값이라 미터당 손실은 `Re(Z) |I|^2 / 2`입니다.

입력은 등록부 이름의 SI 값(`radius`, `position`, `thickness`, `length`, `electrical_conductivity`,
`relative_permeability`(실수, > 0), Hz 단위 `frequency`, `current`)이며 `points` 뒤는 키워드 전용입니다.
`str`은 `TypeError`입니다.

## 사례

| 함수 | 형상과 경계 | 닫힌 식 |
|---|---|---|
| `wire_impedance`, `wire_fields` | 반지름 a 둥근 도선, 바깥 진공, 게이지 `A(a) = 0` | `Z_int = q I0(qa) / (2 pi a sigma I1(qa))` |
| `wire_return_impedance`, `wire_return_fields` | `r = b`의 이상 귀로(`A = 0`) 안의 도선, 진공 틈 | `Z = Z_int + i omega mu0 ln(b/a)/(2 pi)` |
| `coax_impedance`, `coax_fields` | `r < a`에 `+I`, 진공 틈, `b < r < c`에 `-I`, 게이지 `A(c) = 0` | `Z = Z_inner + i omega mu0/(2 pi) ln(b/a) + Z_outer` |
| `slot_bar_impedance`, `slot_bar_fields` | 진공 틈 `-g <= x <= 0` 뒤의 폭 w 막대 `0 <= x <= t`(`thickness = t` 또는 `(t, g)`), `x = -g`에서 `A = 0`, 나머지 자연 경계 | `Z = q coth(q t) / (sigma w) + i omega mu0 g / w` |

## 유도 요약

- **전류 방정식.** `E_k`가 상수이므로 `Laplacian J = -i omega sigma Laplacian A = i omega mu sigma J`.
  패러데이 법칙에서 장선을 가로지르는 방향으로 `dJ/dn = q^2 H_t`, 따라서 `H = J'/q^2`.
- **도선.** `J = C I0(qr)`(축에서 정칙), `H_phi = C I1(qr)/q`, `2 pi a H_phi(a) = I`로 C가 정해집니다.
  `A(a) = 0`이면 `E_k = J(a)/sigma`, 따라서 `Z_int = J(a)/(sigma I)`. 교과서 식
  `k J0(ka)/(2 pi a sigma J1(ka))`(`k^2 = -q^2`, `I_n(x) = i^-n J_n(i x)`)과 같습니다. 작은 `qa`:
  `R -> 1/(sigma pi a^2)`, `L -> mu/(8 pi)`; 큰 `qa`: `Z -> (1 + i)/(2 pi a sigma delta)`(내부 규약).
- **동축.** 속도체는 도선과 같습니다. 외도체에서 `J = C1 I0(qr) + C2 K0(qr)`,
  `H = (C1 I1 - C2 K1)/q`, `H(b) = I/(2 pi b)`, `H(c) = 0`(순전류 0). `Z_outer = -J(b)/(sigma I)`.
  틈은 `A(a) - A(b) = mu0 I/(2 pi) ln(b/a)`를 더합니다. 순전류가 0이라 `H_phi(c) = 0`이므로 `r = c`의
  자연 경계와 `A = 0`은 A의 상수만 다른 같은 장, 같은 Z를 줍니다.
- **슬롯 막대.** 1차원: `H_y' = J`, `J' = q^2 H_y`, 자유면에서 `H_y(t) = 0`(자연), 따라서
  `J = C cosh(q (t - x))`, `H_y = -C sinh(q (t - x))/q`; 앙페르 법칙으로 `x = 0`과 틈 전체에서 `H_y = -I/w`,
  틈에서 `A = mu0 I (x + g)/w`. `Z = J(0)/(sigma I) + i omega A(0)/I = q coth(qt)/(sigma w) + i omega mu0 g/w`;
  작은 `qt`: `R -> 1/(sigma w t)`, `L -> mu t/(3 w) + mu0 g/w`. `k = sqrt(-i omega mu sigma)`(`q = i k`)로 쓰면
  도체 항은 `k coth(k t)`가 아니라 `k cot(k t)/(sigma w)`입니다(앞의 것은 음의 L을 줍니다).
- **귀로가 있는 도선.** `r = b`의 `A = 0`은 도선 퍼텐셜을 `mu0 I ln(b/a)/(2 pi)`만큼 옮깁니다. 귀로는
  `J = 0`, `A = 0`이라 `E_k`가 0이고 `Z = E_k,wire / I`입니다.
- **J/Y 형태의 동축.** `k`로 쓰면 `Z_outer = -k [J0(kb) Y1(kc) - Y0(kb) J1(kc)] / (2 pi b sigma [J1(kb) Y1(kc) - Y1(kb) J1(kc)])`;
  앞의 음부호가 필요합니다(없으면 직류 저항이 `R_in - R_out`). 축척하지 않은 `J`/`Y`는 `a/delta = 10` 근처에서
  넘칩니다. 모듈은 축척한 `I`/`K`를 씁니다.
- **수치.** `I_n`·`K_n`은 영역마다 지수를 빼낸 `scipy.special.ive`/`kve`로, `1 - exp(-2qd)`는 작은
  `qd`에서 `2 exp(-qd) sinh(qd)`로 계산해 큰 `a/delta`(`1e5`까지 시험)와 직류 극한 모두 정밀도를 잃지 않습니다.

## 자체 검사

`tests/refsol/test_eddy_current.py`: 공개 장에 대해 4차 중앙 차분으로 `-(1/mu) Laplacian A = J`,
`B = curl A`, 도체마다 `Laplacian J = -i omega mu sigma J`와 하나의 `sigma E_k = J - i omega sigma A`;
`r = a, b`에서 `A`·접선 `H` 연속; 경계 조건; 도체별 총전류; `scipy.integrate`로 손실
`integral |J|^2/(2 sigma) = Re(Z)|I|^2/2`와 인덕턴스 `integral mu |H|^2 / |I|^2 = L`; 장의 `E_k`로 구한 `Z`;
`refsol.magnetostatics`(얇은 귀환의 P1, P2, 틈 층이 있는 P3)와 직류 닫힌 식에 대한 직류 극한; 표면 임피던스 극한;
교과서 `J0/J1`, `J/Y`, `k cot(kt)` 식; 거부.

## 한계

선형, 실수, 영역별 상수 `mu_r`, 사례당 전도도 하나, 틈은 진공; 떨어진 도체 사이 근접 효과,
유한 스트립의 가장자리 효과, 변위 전류는 없습니다.
