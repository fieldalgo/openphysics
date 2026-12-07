# refsol.eddy_current_axisymmetric — 축대칭 와전류 코일 임피던스

[English](../../../../../packages/galerkin-refsol/eddy_current_axisymmetric.md) | **한국어**

[galerkin-refsol 개요](overview.md) · [refsol.eddy_current_3d](eddy_current_3d.md)

축대칭 시간 조화 와전류 솔버를 판정할 코일 임피던스입니다. 긴 도체 원통을 감은 코일과 층 평판 위 코일(Dodd와
Deeds)을 다룹니다. 솔버와 독립으로 유도했습니다.

**규약.** 공개 `exp(-i omega t)`로 바로 적습니다: `Z = R - i omega L`, `resistance`와 `inductance`는 실수로도 줍니다.
준정적, `k^2 = i omega mu sigma`. **모든 임피던스는 1회 감기 기준**이며, N회 감기는 Z, R, L에 `N^2`를 곱합니다.

## 함수

| 함수 | 사례 | 결과 |
|---|---|---|
| `coil_on_cylinder_impedance`, `coil_on_cylinder_fields` | 반지름 a 원통(sigma, mu_r), 진공 a..b, 높이 `length` h당 1회의 균일 감은 층 b..c, 무한 길이, c 밖 장 없음; `position = (a, b, c)` | `CoilImpedance`(임피던스, 저항, 인덕턴스, 표피 깊이); (r, z)의 장 |
| `coil_above_plate_impedance` | 코일 `position = (r1, r2)`, `length = (l1, l2)`(l1이 들뜸) 아래 판: 위부터 층별 `thickness`(반공간은 빈 값), 층과 맨 아래 반공간의 `electrical_conductivity`·`relative_permeability` | `PlateImpedance`(임피던스 변화, 그 저항과 인덕턴스 변화, 공기 중 코일 인덕턴스) |

## 유도 요약

- **원통 위 코일.** 앙페르 법칙으로 r < b에서 `H_z = H0 = I/h`, 감은 층에서 `H0 (c - r)/(c - b)`입니다.
  원통 안 `H_z = H0 J0(kr)/J0(ka)`이므로 원통 안 자속은 `Phi_cyl = 2 pi a mu H0 J1(ka)/(k J0(ka))`입니다.
  - 감기는 감은 층에 걸친 평균 자속과 쇄교합니다:
    `Lambda/I = [Phi_cyl/H0 + pi mu0 (b^2 - a^2) + 2 pi mu0 M/(c - b)^2]/h`,
    `M = integral_b^c [c(r^2 - b^2)/2 - (r^3 - b^3)/3] dr`.
  - `Z = -i omega Lambda/I`.
- **표피 극한**(결과 전에 유도). `Im z -> 무한대`에서 `J_nu ~ H_nu^(2)/2`, `a_1(0) = -1/8`, `a_1(1) = 3/8`이므로
  `J1(z)/J0(z) = i + 1/(2z) + O(z^-2)`. 따라서
  `Z_cyl = (omega pi a mu delta/h)(1 - i)[1 - (1 + i) delta/(4a) + O((delta/a)^2)]`, 선행 저항은 `2 pi a/(sigma delta h)`입니다.
- **판 위 코일.** 원천 고리는 `A_phi = (mu0 I r'/2) integral J1(alpha r) J1(alpha r') e^{-alpha |z - z'|} d alpha`이고,
  판은 `-z'`의 영상에서 alpha마다 `Gamma(alpha)`로 반사합니다.
  - 두 단면에 대해 적분하면(`n = 1/((r2 - r1)(l2 - l1))`)
    `Delta Z = -i omega pi mu0 n^2 integral P^2/alpha^6 (e^{-alpha l1} - e^{-alpha l2})^2 Gamma d alpha`,
    `L_air = 2 pi mu0 n^2 integral P^2/alpha^5 [(l2 - l1) + (e^{-alpha (l2 - l1)} - 1)/alpha] d alpha`입니다.
  - `P(alpha) = integral_{alpha r1}^{alpha r2} x J1(x) dx`는 Struve 함수로 씁니다.
  - `Gamma`는 층 재귀로 구합니다. `alpha_j = sqrt(alpha^2 - i omega mu_j sigma_j)`에서 A와 `(1/mu) dA/dz`가 연속이므로
    두께 t 층 위의 `Y = (1/mu) A'/A`는 `(alpha_j/mu_j)(y + tanh(alpha_j t))/(1 + y tanh(alpha_j t))`
    (`y = Y_below mu_j/alpha_j`)이고, `alpha_N/mu_N`에서 시작합니다.
  - `Gamma = (alpha/mu0 - Y)/(alpha/mu0 + Y)`.
- **판의 극한.**
  - 반공간: `(alpha - alpha_1)/(alpha + alpha_1)`.
  - 직류 자성 반공간: `(mu_r - 1)/(mu_r + 1)`(영상법).
  - 완전 도체: `-1`(거울 코일).
  - 표피 극한(결과 전에 유도): `Gamma = -1 + (1 + i) alpha delta + O((alpha delta)^2)`.

## Dodd–Deeds 식의 출처

- **원문:** C. V. Dodd, W. E. Deeds, J. Appl. Phys. 39, 2829 (1968) / ORNL-TM-1987 — **읽지 못함**.
- **등급: 2차 전사.** S. K. Lehman 외, *Eddy Current Model of a Coil Over An Infinite Perfectly Electrical Conductor
  (PEC) Half-Plane*, LLNL-TR-830542 (2021), OSTI 1838597, 식 (1)(2층, "[1] Eqn 115"), (6)(반공간), (8)(공기).
  `e^{j omega t}`로 적혀 있고 모든 층의 mu가 같습니다.
- **읽은 곳:** 2026-12-07 https://www.osti.gov/servlets/purl/1838597 에서 내려받아 로컬 텍스트 추출본으로 읽었습니다.
- **쓰는 방법:** 시험은 그 전사식을 자체 구적으로 따로 구현해 대조합니다.

## 자체 검사

`tests/refsol/test_eddy_current_axisymmetric.py`:
- **원통 위 코일:**
  - R·L이 장에서 `|J|^2/sigma`, `mu |H|^2`를 `scipy.integrate`로 적분한 값과 같습니다(1e-9).
  - 지배식, `J = -dH_z/dr`, `B = curl A`, `E = J/sigma`가 4차 차분으로 성립합니다. a, b, c에서 H·A가 연속이고 바깥은 0입니다.
  - 직류 극한(1e-5)이 맞고, R은 omega^2로 늡니다.
  - 표피 극한: `a/delta` 100·1000, mu_r 1·100에서 1차 꼴과 `5 (delta/a)^2` 이내입니다.
  - `a/delta = 1e4`에서 유한합니다.
- **판 위 코일:**
  - 전사식 (1)·(6)이 이 모듈과 맞습니다(적분 1e-10, Gamma 점별 1e-12). 1 mm 판과 반공간, `delta/c` 3·1·0.3에서 확인합니다.
  - `L_air`가 식 (8)의 두 번째 구적(1e-10)과 맞고, Maxwell 타원 M의 `n^2 integral integral M dS dS'`와도 맞습니다(1e-8).
  - 완전 도체 변화는 거울 코일 상호 인덕턴스에 음부호를 붙인 값과 같고(1e-8), 표피 극한은 1차 꼴과 `5 (delta/l1)^2` 이내입니다.
  - sigma = 0이면 변화가 없고, 직류 자성 반공간은 `Delta L = (mu_r - 1)/(mu_r + 1) M_mirror`를 주며, 두꺼운 판은
    반공간과 같고, 비자성 판에서 R > 0, `Delta L < 0`입니다.
  - 두 구적이 1e-10으로 일치합니다.
- **거부.**

## 한계

준정적, 실수 mu_r, 코일 단면 균일 전류(감은 선의 근접·표피 효과 없음), 무한 원통과 무한 판.
