# refsol.axisymmetric_tm0 — 축대칭 TM0 닫힌 해

[English](../../../../../packages/galerkin-refsol/axisymmetric_tm0.md) | **한국어**

[galerkin-refsol 개요](overview.md)

`H_phi`, `E_r`, `E_z`만 있고 `phi`에 무관한 주파수 영역 장의 닫힌 해·반해석 기준해입니다. 동축 TEM
선로, 동축 계단, 반경 평행판 선로, 구면 TM 다중극을 다룹니다. 평가 대상 galerkin 솔버와 독립으로 유도했습니다.

**규약.** 공개 복소값은 `exp(-i omega t)`를 따르며 그 규약으로 바로 적었습니다(변환 없음):
`curl E = i omega mu H`, `curl H = -i omega eps E`, 정방향 파는 `exp(i gamma z)`,
`gamma = omega sqrt(mu eps)`, 수동 매질(`Im eps_r >= 0`, `Im mu_r >= 0`; 손실 탄젠트는 `eps_r (1 + i tan d)`)에서
`Im gamma >= 0`. 인덕터 임피던스는 `-i omega L`, 커패시터 어드미턴스는 `-i omega C`입니다. 입력은 등록부 이름의
SI 값이고 `terms`, `l`, `kind`는 구조 이름입니다. `str`은 `TypeError`입니다.

## 함수

| 함수 | 사례 | 결과 |
|---|---|---|
| `coax_cascade` | T1 동축 선로, T2 직렬 구간(반지름 `position = (a, b)`, 구간마다 `length`와 매질) | `CoaxCascade`: `scattering_parameter`(2 x 2), 구간별 `characteristic_impedance`·`propagation_constant`, `reference_impedance` |
| `tm0_cutoff_wavenumbers` | 동축 TM0n 차단 | `J0(x a) Y0(x b) - Y0(x a) J0(x b)`의 근(rad/m) |
| `coax_step` | T3 a 고정, 바깥 반지름 `b1 -> b2` 계단, 계단 면 PEC | `CoaxStep`: 각 쪽 Z0 기준 TEM `scattering_parameter`, `terms`개 TM0n 모드 정합; 선택 포트 면 `length = (L1, L2)` |
| `coax_step_capacitance` | T3 정적 극한 | 별도 라플라스 모드 정합의 분로 커패시턴스(F) |
| `radial_line` | T4 간격 `thickness` d 판, `position = (r1, R)`, `kind` "matched" 또는 "short" | `RadialLine`: `input_impedance`, `wave_impedance`(포트 모드 임피던스), S11 |
| `radial_outgoing_fields` | T4 바깥으로 나가는 반경 파 | `E_z = H0^(1)(kr)`, `H_phi = -(i/eta) H1^(1)(kr)` |
| `tm_multipole_fields`, `tm_multipole_radiated_power`, `tm_multipole_wave_impedance` | T6 TM_l0 다중극, 홀수 l은 PEC 평면 위 반공간 | (r, z)의 장, 전력(전체·반), 구면 DtN |

## 유도 요약

- **TEM 선로.** `V(z) = V+ exp(i gamma z) + V- exp(-i gamma z)`, `I = (V+ e^{i gamma z} - V- e^{-i gamma z})/Z0`,
  `Z0 = sqrt(mu/eps) ln(b/a)/(2 pi)`. 양 끝 사이에서 `V+-`를 지우면 ABCD
  `[[cos t, -i Z0 sin t], [-i sin t/Z0, cos t]]`, `t = gamma L`. 구간은 곱합니다. S는 각 끝 구간 Z0(또는 실수 기준)의
  유사파 `V +- Z_ref I`: 정합 구간은 `S11 = 0`, `S21 = exp(i gamma L)`. 저주파에서 단락 구간은
  `-i omega mu ln(b/a)/(2 pi) L`, 개방 구간은 `-i omega 2 pi eps/ln(b/a) L`.
- **TM0n 모드.** `E_z ~ R_n(r) = J0(kc r) Y0(kc a) - Y0(kc r) J0(kc a)`이고 `kc`가 교차곱의 근이면 두 도체에서 0.
  가로 프로필은 `E_r, H_phi ~ C1(kc r) = J1(kc r) Y0(kc a) - Y1(kc r) J0(kc a)`(TEM: `1/r`), 가중치 r로 직교합니다.
  `beta_n = sqrt(k^2 - kc^2)`, 감쇠 모드는 `beta = i |..|`, 파동 어드미턴스 `omega eps / beta`.
- **계단.** 계단 면에서 `E_r`는 구멍 `a < r < b_narrow`에서 연속이고 계단 면에서 0, `H_phi`는 구멍에서 연속입니다.
  E 조건을 넓은 쪽 프로필에 단면 전체로, H 조건을 좁은 쪽 프로필에 구멍 위로 사영하면
  `(D + M) r = (D - M) e0`, `D = diag(N1 Y1)`, `M = P^T diag(Y2/N2) P`. 겹침 P와 노름 N은 닫힌(Lommel) 꼴입니다. 예:
  `integral_a^b1 r C1(alpha r) D1(beta r) dr = b1 beta C1(alpha b1) D0(beta b1)/(alpha^2 - beta^2)`. 넓은 쪽은
  `ceil(terms (b_wide - a)/(b_narrow - a))`개 모드(모서리 조건 비)를 씁니다. `sqrt(Y N)`로 전력 정규화한 TEM 성분이
  S입니다. TEM만 두면 `(Z2 - Z1)/(Z2 + Z1)`로 줄어듭니다.
- **정적 계단 커패시턴스.** 각 쪽 퍼텐셜은 TEM 퍼텐셜 `ln(b/r)/ln(b/a)`에 `sum c_n R_n(r) exp(-kc_n |z|)`를 더한 것.
  퍼텐셜은 넓은 쪽 단면에서(계단 면은 0), z 미분은 구멍에서 맞춥니다. 적분은 `(r R')' = -kc^2 r R`를 씁니다.
  C는 속도체의 초과 전하 `-2 pi a eps sum c_n R_n'(a)/kc_n`입니다. 동적 정합과 다른 기저·정식화이며 저주파 극한에서 만납니다.
- **반경 선로.** `curl E = i omega mu H`에서 `H_phi = (i/(omega mu)) dE_z/dr`; 나가는 파 `E_z = H0^(1)(kr)`은
  `H_phi = -(i/eta) H1^(1)(kr)`, 정확한 DtN `E_z/H_phi = i eta H0^(1)(kr)/H1^(1)(kr)`. `V = -E_z d`,
  `I = 2 pi r H_phi`(바깥 전력 `1/2 Re(V I*)`)로 정합 입력 임피던스는 `-i eta d H0^(1)(kr1)/(2 pi r1 H1^(1)(kr1))`;
  R의 PEC 단락은 `J0(kr)Y0(kR) - Y0(kr)J0(kR)`를 쓰고 저주파에서 `-i omega mu d ln(R/r1)/(2 pi)`가 됩니다.
- **다중극.** `H_phi = h_l^(1)(k rho) P_l^1(cos theta)`(Condon-Shortley). `(1/sin) d/dtheta (sin P_l^1) = -l(l+1) P_l`로
  `E_rho = -(i/(omega eps)) l(l+1) P_l h_l/rho`, `E_theta = -(i/(omega eps rho)) (h_l + k rho h_l') P_l^1`.
  홀수 l은 `P_l(0) = 0`이라 z = 0에서 `E_rho = 0`. 방사 전력 `pi eta/k^2 * 2 l(l+1)/(2l+1)`(반공간은 절반);
  DtN `E_theta/H_phi = -(i/(omega eps rho))(1 + k rho h_l'/h_l)`.

## 자체 검사

`tests/refsol/test_axisymmetric_tm0.py`:
- **T1:** 진공·손실 유전체·`mu_r = 2`에서 S21이 `exp(i gamma L)`과 같고, 저주파 L·C가 맞습니다.
- **T2:** 직렬 연결이 독립 Fabry-Perot 식과 맞고, 상반성·유니타리가 성립합니다.
- **T3 모드:** 차단은 근이고 빠진 것이 없습니다. Lommel 겹침·노름·직교성이 수치 적분과 1e-10까지 맞습니다.
- **T3 계단:** S가 유니타리·상반(1e-12)이고, 포트를 바꾸면 전치가 되며, 아주 작은 계단은 TEM 극한을 줍니다.
  모드 수를 늘리면 S가 `|dS| <= 1e-6`으로 수렴합니다. 동적 분로 C는 O(k^2)로 주파수에 의존하고, 정적 C는 위에서
  그 값으로 수렴합니다(모드 800개에서 2e-5).
- **T4:** 장이 유한차분으로 맥스웰 방정식을 만족하고 DtN이 맞으며, 높이 미터당 바깥 전력 `2/(k eta)`가 r에 무관합니다.
  단락은 별도 Hankel 구성과 맞고, 저주파 인덕턴스가 맞습니다.
- **T6:** 장이 유한차분으로 두 curl 방정식을 만족하고, 홀수 l은 PEC 평면을 만족하며, 어느 반지름의 구면을 지나는
  전력 흐름도 닫힌 식과 같습니다. 구면 DtN이 맞고 eta로 갑니다.
- **거부.**

## 한계

`coax_step`과 다중극은 무손실 실수 재료만, `coax_cascade`와 `radial_line`은 수동 복소 매질을 받습니다. 복소 기준의
유사파 S는 전력 정규화가 아닙니다. 단락 반경 선로는 실수 기준에서만 완전 반사입니다. phi 의존 모드, 이산 귀환 비아는 없습니다.
