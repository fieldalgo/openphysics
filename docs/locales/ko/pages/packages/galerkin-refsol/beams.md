# refsol.beams — Timoshenko 보 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/beams.md) | **한국어**

[galerkin-refsol 개요](overview.md)

보 요소를 채점하는 기준입니다: 끝 하중 외팔보, 균일 하중 단순 지간, Timoshenko 고유진동수. `galerkin.frame3d`와
따로 유도했으며, `galerkin.frame3d`를 이 기준으로 채점합니다.

## 함수

단면은 EI = `youngs_modulus` × `second_moment_of_area`와
kGA = `shear_correction_factor` × `shear_modulus` × `cross_section_area`로 들어갑니다.

- `cantilever_tip(*, ..., length, force)` → x = 0에서 고정되고 끝 하중을 받는 외팔보의 (끝 처짐 m, 끝 회전 rad):
  v(L) = P L³/(3 EI) + P L/kGA, θ(L) = P L²/(2 EI).
- `simply_supported_midspan(*, ..., length, line_force_density)` → 균일 선 하중을 받는 단순 지간의 중앙 처짐:
  5 q L⁴/(384 EI) + q L²/(8 kGA).
- `frequencies(*, ..., mass_density, length, kind, mode_count, method="closed")` → 회전 관성 ρI를 포함한 가장 낮은
  `mode_count`개 굽힘 진동수(Hz).
  - `kind="pinned-pinned"`와 `method="closed"`: k = nπ/L, w = ω²에 대해
    (ρA w − kGA k²)(ρI w − EI k² − kGA) − (kGA k)² = 0의 작은 근.
  - `method="determinant"`는 두 종류 모두:
    1. 시험 ω마다 특성 다항식의 두 근 s²로 일반해를 만듭니다(s² > 0이면 cosh·sinh, s² < 0이면 cos·sin).
    2. 네 경계 조건이 실수 4 × 4 행렬식을 줍니다. `kind="clamped-free"`는 x = 0에서 v = θ = 0,
       x = L에서 EI θ' = kGA (v' − θ) = 0입니다(Huang, J. Appl. Mech. 28 (1961) 579).
    3. 그 근을 촘촘한 격자에서 가둔 뒤 brentq로 다듬습니다.

  행렬식 경로는 첫 스펙트럼만 따라갑니다. 차단 주파수 √(kGA/(ρI)) 위의 모드는 거부합니다.

## 확인

`tests/refsol/test_beams.py`가 확인하는 것은 다음과 같습니다.
- 외팔보와 지간 식 두 가지;
- L/h = 3, 5, 20에서 행렬식 경로를 양단 핀 닫힌 꼴과 비교, rel ≤ 1e-12;
- L/h = 5000에서 두 종류를 Euler–Bernoulli(βL = nπ, 그리고 1.8751, 4.6941, 7.8548)와 비교, rel ≤ 1e-6;
- 차단 주파수 거부와 인자 거부.
