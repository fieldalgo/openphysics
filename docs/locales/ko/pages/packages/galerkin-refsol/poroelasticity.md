# refsol.poroelasticity — Biot 압밀 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/poroelasticity.md) | **한국어**

[galerkin-refsol 개요](overview.md)

준정적 Biot 압밀 해석기를 채점하는 기준입니다. 옆이 구속된 Terzaghi 기둥과, 마찰 없는 강체 판 사이에 놓인
평면 변형 Mandel 시편입니다. 발표된 급수에서 옮겨 썼으며 어떤 엔진도 import하지 않습니다.

**부호와 기호.** 인장이 양수입니다. 간극 압력 p는 유체가 압축일 때 양수입니다.
- 전응력 `sigma = C eps(u) − alpha p I`. C는 배수 등방성(`youngs_modulus` E, `poisson_ratio` ν)입니다.
- 유체 함량 `zeta = alpha div u + S p`. S는 `storage_coefficient`(1/M)입니다.
- Darcy 유속 `q = −(kappa/mu) grad p`. κ는 `permeability`, μ는 `dynamic_viscosity`입니다.
- 질량 수지 `d zeta/dt + div q = 0`.
- 계수: `G = E/(2(1 + ν))`, `lambda = E ν/((1 + ν)(1 − 2ν))`, 배수 체적 탄성 계수 `K = lambda + 2G/3`, 구속
  탄성 계수 `K_v = lambda + 2G`.

하중은 t = 0의 계단이며, `time = 0`은 비배수 응답을 돌려줍니다.

## 함수

첫 인자는 `points` (N, 2)이고, 나머지는 모두 키워드 전용이며 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `terzaghi_consolidation` | 기둥 0 ≤ y ≤ H(`length`), 바닥은 고정·불투수, 옆은 롤러, 위는 `traction` (0, −σ0) 아래에서 배수 | `TerzaghiConsolidation`: `pore_pressure`, `displacement`, 윗면 `settlement`, `initial_pore_pressure` p0, `consolidation_coefficient` c_v, `terms` |
| `mandel` | 사분면 [0, a] × [0, b](`length` = (a, b)), 사분면에 걸린 판 힘 `force_per_depth` (0, −F)(판 전체는 2F), x = a는 배수·견인력 없음 | `MandelConsolidation`: `pore_pressure`, `displacement`, `initial_pore_pressure`, `consolidation_coefficient` c, `skempton_coefficient` B, `undrained_poisson_ratio` ν_u, `roots` |

## 해

- **Terzaghi.** `D = S K_v + alpha²`, `xi = H − y`, `m_k = (2k + 1) π/2`로 두면:
  - 비배수 압력 `p0 = alpha σ0/D`, 압밀 계수 `c_v = (κ/μ) K_v/D`;
  - `p = Σ_k (2 p0/m_k) sin(m_k xi/H) exp(−m_k² c_v t/H²)`;
  - `u_y = (−σ0 y + alpha Σ_k (2 p0 H/m_k²) cos(m_k xi/H) exp(…))/K_v`, `u_x = 0`;
  - 침하는 `σ0 H S/D`(비배수)에서 `σ0 H/K_v`(배수)로 갑니다.

  S = 0(비압축 유체와 입자)도 허용합니다.
- **Mandel**(Abousleiman, Cheng, Cui, Detournay, Roegiers, *Géotechnique* 46, 1996; Cheng, Detournay,
  *Int. J. Numer. Anal. Methods Geomech.* 12, 1988).
  - 상수: Skempton `B = alpha/(S K + alpha²)`, `K_u = K + alpha²/S`에서 얻는 ν_u;
    `c = 2 (κ/μ) B² G (1 − ν)(1 + ν_u)²/(9 (1 − ν_u)(ν_u − ν))`.
  - 근 α_n은 `tan α_n = (1 − ν)/(ν_u − ν) α_n`을 풀며 (nπ, nπ + π/2)마다 하나 있습니다.
    `e_n = exp(−α_n² c t/a²)`, `d_n = α_n − sin α_n cos α_n`로 씁니다.
  - `p = (2 F B (1 + ν_u)/(3a)) Σ_n (sin α_n/d_n)(cos(α_n x/a) − cos α_n) e_n`.
  - `u_x = [F ν/(2Ga) − F ν_u/(Ga) Σ_n (sin α_n cos α_n/d_n) e_n] x + (F/G) Σ_n (cos α_n/d_n) sin(α_n x/a) e_n`.
  - `u_y = [−F (1 − ν)/(2Ga) + F (1 − ν_u)/(Ga) Σ_n (sin α_n cos α_n/d_n) e_n] y`.
  - t = 0의 비배수 상태: `p = F B (1 + ν_u)/(3a)`, `u_x = F ν_u x/(2Ga)`, `u_y = −F (1 − ν_u) y/(2Ga)`.

**급수.** 다음 항이 그 시간의 첫 항의 1e-16 아래로 내려갈 때까지, 최대 200,000항을 더합니다. 0이 아니면서
무차원 시간 `c t/H²`(또는 `c t/a²`)가 1e-9보다 작으면 거부합니다.

## 자체 검사

`tests/refsol/test_poroelasticity_reference.py`. 각 검사는 급수를, 급수와 공유하지 않는 것과 비교합니다.
- **Terzaghi 극한.** p0, 비배수·배수 침하, c_v를 닫힌 꼴과 1e-14까지 비교합니다. 50 T_c에서 침하는 1e-12까지
  배수값이고 p는 1e-12 p0 아래입니다. S = 0이면 `p0 = σ0`입니다.
- **Terzaghi 점근.**
  - T = 1e-6, 1e-4에서 배수면 근처 압력은 반무한 해 `p0 erf(xi/(2 sqrt(c_v t)))`와 1e-9 p0까지 같고, 침하는
    `s_u + (s_∞ − s_u) 2 sqrt(T/π)`와 1e-9까지 같습니다.
  - T = 2에서 압력은 1e-12까지 한 모드입니다.
- **Terzaghi 변형률.** `du_y/dy = (−σ0 + alpha p)/K_v`(기둥의 평형)를 차분으로 `σ0/K_v`의 1e-5까지 확인합니다.
- **Mandel 근.**
  - 근은 각자의 식을 1e-11까지 풉니다(20,000개).
  - 비배수 항등식 `Σ sin α_n cos α_n/d_n = (ν_u − ν)/(2(1 − ν_u))`는 근 6400개로 1e-4까지 성립하고, 그 오차는
    1/N으로 줄어듭니다(2D 다공탄성 작업의 등록 관문 R1).
  - c의 두 형태는 1e-12까지 같습니다.
- **Mandel 상태.**
  - 초기: 내부 압력이 p0 위로 sqrt(t)에 비례해 고르게 오릅니다(Mandel–Cryer 효과의 시작).
  - T = 40의 배수 극한: p는 1e-12 p0 아래이고, 변위는 배수 평면 변형 값과 1e-12까지 같습니다.
- **Mandel 평형.** T = 0.01, 0.05, 0.2, 1에서 u와 p로부터:
  - `∫_0^a sigma_yy dx = −F`를 1e-6까지;
  - 배수면에서 `sigma_xx = 0`을 F/a의 1e-5까지 확인합니다.
- **Mandel–Cryer 정점.** 중심 압력은 T = 0.0725에서 1.10595 p0으로 정점에 이릅니다(ν = 0.2, M = 1e9 Pa,
  E = 1e7 Pa).
- **거부:**
  - 양의 텍스트;
  - 인장 또는 접선 하중;
  - 영역 밖의 점;
  - 0이 아니면서 1e-9보다 작은 무차원 시간;
  - [0, 1] 밖의 `biot_coefficient`, 또는 alpha와 S가 모두 0.
