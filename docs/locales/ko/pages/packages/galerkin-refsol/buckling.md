# refsol.buckling — 탄성 좌굴 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/buckling.md) | **한국어**

[galerkin-refsol 개요](overview.md)

선형 좌굴을 판정할 기준해입니다. 다루는 대상은 네 경계 조건의 Euler 기둥, Engesser·Haringx 꼴의 전단 변형
기둥, 단순 지지 직사각 판(Bryan)입니다. 좌굴 솔버와 독립으로 유도했습니다.

## 함수

모든 인자는 keyword-only이고 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `euler_column` | `youngs_modulus`, `second_moment_of_area`, `length`, 끝 조건 `kind` | `ColumnBuckling`: `critical_force`, `mode_symmetry` |
| `shear_column` | 위에 더해 `shear_modulus`, `cross_section_area`, `shear_correction_factor` κ, `shear_model`("engesser" 또는 "haringx") | `ColumnBuckling` |
| `euler_column_mode`, `shear_column_mode` | [0, L] 안의 `points` x에서 모드 | (N, 2) 배열: w(max \|w\| = 1, 가장 큰 처짐이 양수)와 ψL(Euler는 w′L) |
| `cowper_shear_correction` | `poisson_ratio`, `kind` "rectangle" 또는 "circle" | κ |
| `plate_simply_supported` | `youngs_modulus`, `poisson_ratio`, `thickness`, `length = (a, b)`, `load_ratio` β = N_y/N_x | `PlateBuckling`: `critical_force_per_length` N_x,cr, `plate_buckling_coefficient` k, `half_wave_count` (m, n) |
| `plate_mode` | `points` (N, 2), `length`, `half_wave_count` | w = sin(mπx/a) sin(nπy/b) |

끝 조건 `kind`는 "pinned-pinned", "clamped-free"(x = 0에서 고정), "clamped-clamped", "clamped-pinned"(x = 0에서
고정)입니다.

## 유도

- **전단 변형 기둥.** G = κ·shear_modulus·cross_section_area, 회전 ψ, 처짐 w일 때 에너지는
  `Pi = 1/2 int EI psi'^2 + 1/2 int Gt (w' - psi)^2 - 1/2 int P w'^2`입니다.
  - **Engesser**는 Gt = G, **Haringx**는 Gt = G + P입니다.
  - Euler–Lagrange 식은 `EI psi'' + Gt (w' - psi) = 0`과 `(Gt (w' - psi) - P w')' = 0`입니다. 뒤 식의 괄호 Q는
    상수이며, 끝의 횡 반력입니다.
  - ε = P/Gt, μ² = P/(EI(1 − ε))로 두면 `psi'' + mu^2 psi = -mu^2 Q/P`, `w' = (psi + Q/Gt)/(1 - eps)`가 됩니다.
- **특성 방정식**(z = μL):
  - 핀–핀: z = π
  - 고정–자유: z = π/2
  - 고정–고정: z = 2π(대칭) 또는 `tan(z/2) = (z/2)(1 - eps)`(반대칭)
  - 고정–핀: `tan z = z (1 - eps)`

  z가 정해지면 P_z = EI z²/L²로 힘이 바로 나옵니다: `P = P_z/(1 + P_z/G)`(Engesser), `P (1 + P/G) = P_z`(Haringx).
  그래서 앞의 세 경우는 유효 길이의 Euler 하중을 넣은 익숙한 식입니다. 고정–핀 근과 고정–고정 반대칭 근은 구간을
  잡은 근 찾기로 double 정밀도 끝까지 구합니다. ε가 같으면 반대칭 근이 2π보다 크므로, 고정–고정에서는 대칭 모드가
  늘 더 낮습니다. `mode_symmetry`에 이를 기록합니다.
- **Engesser와 Haringx는 2차에서 다릅니다.** x = P_E/G일 때 `P_Haringx − P_Engesser = c1 x² P_E (1 + O(x))`이고,
  Haringx가 더 큽니다. 계수는 유효 길이 세 경우에 c1 = 1, 고정–핀에 c1 = 1 + 2/z0² ≈ 1.0991입니다. 둘 다
  G → ∞에서 Euler로 갑니다.
- **Euler.** 전단이 없으면 임계력은 `EI z^2/L^2`이고, z = π, π/2, 2π, z0입니다. z0 = 4.493409457909064…는
  tan z = z의 첫 양근입니다.
- **Cowper.** κ는 직사각에서 10(1 + ν)/(12 + 11ν), 꽉 찬 원에서 6(1 + ν)/(7 + 6ν)입니다.
- **Bryan 판.** `N_x,cr = pi^2 D min (m^2/a^2 + n^2/b^2)^2 / (m^2/a^2 + beta n^2/b^2)`, D = Et³/(12(1 − ν²))이고,
  분모가 양수인 모드만 봅니다.
  - 분모는 `max(1, beta)(m^2/a^2 + n^2/b^2)` 이하입니다. 그래서 `m^2/a^2 + n^2/b^2 <= max(1, beta) f_best`인
    모드만 최소가 될 수 있고, 탐색은 유한하고 정확합니다.
  - 값이 같으면 작은 (m, n)을 고릅니다.

## 출처

식은 여기서 직접 유도했습니다. 다음 문헌은 같은 결과의 일반 참고문헌으로 이름만 적으며, 이 문서를 쓸 때 열람하지
않았습니다:
- Timoshenko·Gere *Theory of Elastic Stability*(기둥과 판 장)
- Cowper(1966)
- Bažant·Cedolin *Stability of Structures*(기둥의 전단 절)

## 자체 점검

`tests/refsol/test_buckling.py`. 한계값은 결과 전에 정했습니다.

- **지배 방정식.** 시험은 refsol에서 임계력만 받아, 일반해로부터 모드를 mpmath(50자리)로 다시 만듭니다.
  - 원래 결합식(Euler는 `EI w'''' + P w'' = 0`)의 4차 중앙차분(h = L/2000) 잔차는 가장 큰 항의 1e-7
    이하이고, 실측 3.2e-12입니다.
  - 판의 `D nabla^4 w + N_x w_xx + N_y w_yy = 0`도 같은 방식으로 확인합니다.
  - refsol의 double 모드는 1e-12 안에서 맞습니다.
- **경계 조건.** refsol의 힘에서 mpmath 경계 행렬은 특이합니다: σ_min/σ_max ≤ 1e-12, 실측 최대 2e-16입니다.
  자유 끝의 Q = 0을 포함해 모든 조건이 1e-12 안에서 성립합니다.
- **고전 값:**
  - Euler 계수 π², π²/4, 4π², z0²(z0는 mpmath 근과 대조)
  - Bryan: 정수 a/b에서 k = 4, a/b = 0.5에서 6.25, a/b = √2에서 4.5
  - a/b = √(m(m + 1))에서 m과 m + 1의 k가 같음
  - 정사각 등이축 압축에서 k = 2
  - Cowper κ

  모두 1e-13 안에서 맞습니다.
- **전단:**
  - **독립 고유값 풀이.** 결합식의 Chebyshev 콜로케이션 풀이를 모든 끝 조건, 두 꼴, x = 0.01, 0.1, 0.5에서
    돌립니다. double 고유쌍을 50자리로 만든 콜로케이션 행렬에 대해 다듬습니다. 1e-10 안에서 맞고(실측 1.1e-16),
    N = 40과 60은 1e-11 안에서 같습니다.
  - **Euler 극한.** G = 10⁸ P_E에서 Euler와 2e-8 안입니다.
  - **2차 차이.** `(P_H − P_Eng)/(P_E x²)`는 유효 길이 경우에 1과 5x 안, 고정–핀에서 c1과 10x 안입니다. 실측은
    x = 1e-2, 1e-3, 1e-4에서 1.0534, 1.0943, 1.0986입니다.
- **거부:**
  - 0 이하의 강성·형상
  - (−1, 0.5) 밖의 ν
  - 알 수 없는 `kind`·`shear_model`
  - 유한하지 않은 수, 부울, 문자열

## 한계

선형 탄성, 작은 처짐입니다. 기둥은 균일 단면, 판은 등방성입니다. 하중은 보존력인 축·면내 하중입니다. 판은 단순
지지만 다룹니다.
