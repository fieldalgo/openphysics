# refsol.view_factors_2d — 2D 시야 인자 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/view_factors_2d.md) | **한국어**

[galerkin-refsol 개요](overview.md)

무한히 긴(2D) 면 사이의 확산 시야 인자를 판정할 기준해입니다. 볼록 원통 장애물에 의한 가림도 다룹니다. 밀폐 복사
엔진과 독립으로 유도했습니다.

**정의.** `view_factor[i, j]`는 면 i에서 나간 확산 복사 중 면 j에 처음 닿는 비율입니다. 무차원이며 [0, 1] 안에
있습니다. `perimeter[i]`는 깊이 미터당 면 i의 길이입니다. 상호성
`perimeter[i] view_factor[i, j] = perimeter[j] view_factor[j, i]`가 성립하고, 닫힌 밀폐의 각 행은 합이 1입니다.

## 함수

모든 인자는 keyword-only이고, 길이는 m, 각은 rad입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `concentric_cylinders` | `radius = (r1, r2)`: 원통 바깥면과 동심 원통 안쪽면 | `ViewFactors` inner, outer |
| `concentric_arc` | `radius = (r1, r2)`, `arc_angle` β ∈ (0, 2π]: 원통을 둘러싼 바깥 원의 호. 원의 나머지는 열림 면 | `ViewFactors` cylinder, arc, opening |
| `eccentric_cylinder_arc` | `radius = (rc, R)`, 중심 거리 `offset` e, 원 중심에서 원통 쪽 방향부터 잰 `arc_angle = (α1, α2)` | `PairViewFactor` 원통 → 호, 호 → 원통 |
| `parallel_cylinders` | `radius = (r1, r2)`, 표면 간격 `gap` s ≥ 0 | `PairViewFactor` 1 → 2, 2 → 1 |
| `cylinder_strip` | 원통 `radius`, 축에서 `separation`만큼 떨어진 평면, 평판 `offset = (x_lo, x_hi)`. `offset=None`이면 무한 평면 | `PairViewFactor` 원통 → 평판, 평판 → 원통 |
| `parallel_strips` | `length = (w1, w2)`, `separation` h, 평판 2의 중심이 `offset` | `ViewFactors` strip_1, strip_2, opening_left, opening_right |
| `wedge` | 공통 모서리를 가진 `length = (a, b)`, `included_angle` α ∈ (0, π) | `ViewFactors` plate_1, plate_2, opening |
| `strips_with_cylinder` | y = ±`separation`/2에 마주한 폭 `length`인 판 두 장, 두 평면 사이 `position`에 반지름 `radius`인 원통 | `PairViewFactor` 아래 → 위, 위 → 아래 |
| `strips_with_cylinder_enclosure` | 위와 같되 원통이 직사각형 안에 있음 | `ViewFactors` bottom, top, cylinder, opening_left, opening_right |

physmat 등록부는 유한한 수만 받습니다. 그래서 무한 평면은 무한 offset이 아니라 별도 호출(`offset=None`)입니다.

## 유도

- **직선 측도.** 2D에서 확산 방출은 직선의 불변 측도이므로 `L1 F12 = mu/2`입니다. mu는 두 면을 가림 없이 지나는
  직선의 측도입니다. 평평하거나 볼록한 면에서는 `mu = (교차 줄) − (비교차 줄)`(Hottel)입니다. 서로 떨어진 두 원에서는
  교차 벨트와 볼록 껍질이 그 줄입니다.
- **볼록 장애물.** 원판을 비껴가는 직선은 원판의 왼쪽이나 오른쪽으로 지납니다. 각 쪽마다 줄은 원판을 그쪽에 두는
  최단 경로입니다: 직선, 접선–호–접선, 또는 이웃한 두 변의 공통 꼭짓점이 원판 쪽에 있을 때 겹친 두 끝 사이를 한
  바퀴 도는 고리. 두 쪽의 값을 더합니다.
- **면에서 원통으로.** 법선 n인 면 요소는 중심 c, 반지름 a인 원판 전체를 `dF = a n·(c − x)/|c − x|^2`로 봅니다. 이
  식은 평판을 따라 `atan` 차로, 편심 원을 따라 `alpha + atan2(E sin alpha, 1 − E cos alpha)`(E = e/R)로 닫힌 꼴
  적분이 됩니다. 뒤의 식은 카탈로그 C-67에 있는 `tan^-1`의 연속 가지입니다.
- **오목한 호.** 반원까지의 호에서 자기 인자는 `1 − (팽팽한 뚜껑)/(호 길이)`입니다. 뚜껑은 현이고, 현이 원통에
  닿으면(β > 2 acos(r1/r2)) 원통을 도는 접선–호–접선입니다. 반원보다 크면 나머지 호(열림 면)에 이 식을 쓰고,
  나머지는 상호성과 행 합으로 정합니다.

## 출처

Howell 카탈로그 웹판(<https://www.thermalradiation.net/sectionc/C-1.html>과 이웃 페이지, 2026-12-07 열람)의
식만 독립 대조로 씁니다:
- C-1, C-2, C-4, C-62, C-63, C-64, C-65, C-67, C-68, C-69
- C-5: 식 이미지 C-5a를 길이 b인 출발 판 A1에서 길이 a인 판 A2로 가는 `A = a/b`로 읽습니다. 이 방향은 대조 전에
  이중 적분으로 정했습니다.

C-69의 s는 두 면 사이 간격입니다.

## 자체 점검

`tests/refsol/test_view_factors_2d.py`. 한계값은 결과 전에 정했습니다.

- **카탈로그:** 옮겨 적은 식과 상대 1e-13 안에서 맞습니다.
- **상호성과 행 합:** 둘 다 1e-12 안에서 성립합니다. 동심 호는 β 2π까지(뚜껑 두 갈래와 갈래 경계
  β = 2 acos(r1/r2) ± 1e-3), 그리고 모든 밀폐에서 확인합니다.
- **이중 적분:** 독립 구적 `tests/_support/view_factor_quadrature.py`가 `cos theta1 cos theta2/(2 rho)`를 정확한
  가시성으로 적분합니다. 그림자 경계와 공통 접선에서 구간을 나눕니다. 상대 1e-9 안에서 맞고, 차수 n과 2n의 차는
  1e-12 이하입니다. 실측으로 닫힌 꼴과 적분의 차는 최대 2.4e-15, 차수 사이 차는 최대 4.1e-15(절대)입니다. 사례:
  - 동심 호
  - 편심 원통
  - 평행 원통
  - 원통과 평판
  - 어긋난 평판과 쐐기
  - 가림 사례 다섯
  - 원통이 있는 밀폐의 이웃 변
- **극한:**
  - **맞닿은 원통:** (π/2 − 1)/π. s = 1e-8 r에서 차는 1.6e-9입니다.
  - **먼 원통:** `F pi d/r2 → 1`, 오차는 O(1/d^2)입니다.
  - **평판:** h → 0에서 F → 1, 어긋난 평판은 겹친 비율로 갑니다. h → ∞에서 `F 2h/w2 → 1`입니다.
  - **쐐기:** α → 0에서 F12 → min(a, b)/a, α → π에서 → 0입니다.
  - **넓은 평판:** F → 1/2입니다.
  - **판 사이 원판:** 2a > w이면 모든 직선이 막힙니다. h → ∞에서 `F/F_free → (1 − 2a/w)^2`로, 극한 직선 측도가
    균일하기 때문입니다.
- **작은 원판(실측, 등록 판정 미달):** 등록한 판정 "a를 반으로 줄이면 자유 평판과의 차도 반 이하"는 미달입니다.
  실측 비는 0.5105와 0.5052입니다. 막힌 측도가 a에 대해 오목하기 때문입니다. 추가 검사로 1차 항
  `a 2 atan(w/h)/w`를 확인했습니다. 그 상대 보정은 a와 함께 반으로 줄어듭니다(0.040, 0.020, 0.010).
- **거부:** 0 이하이거나 서로 겹치는 형상, 범위를 벗어난 각, 무한 offset, NaN, 부울, 문자열을 거부합니다.

## 한계

회색 확산면, 무한 길이(2D)입니다. 볼록 원통 장애물은 하나까지입니다. 평판과 열림 면은 평평합니다.
