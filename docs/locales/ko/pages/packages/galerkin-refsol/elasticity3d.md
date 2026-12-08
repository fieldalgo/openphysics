# refsol.elasticity3d — 3D 선형 탄성 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/elasticity3d.md) | **한국어**

[galerkin-refsol 개요](overview.md)

3D 선형 등방 탄성 솔버를 판정할 기준해입니다. 다루는 사례는 압력을 받는 두꺼운 구각과 두꺼운 원통(Lamé), 무한체의 Kelvin 점하중,
반무한체 표면의 Boussinesq 법선 점하중입니다. 솔버와 독립으로 유도했습니다.

**법칙.** mu = E/(2(1 + nu)), lambda = E nu/((1 + nu)(1 − 2 nu)), K = E/(3(1 − 2 nu)).
`sigma = lambda tr(eps) I + 2 mu eps`이며, 인장이 양수이고 체적력은 없습니다. `gauge_pressure = (p_inner, p_outer)`는 물체를
누릅니다: 각 면에서 sigma n = −p n입니다.

## 함수

첫 인자는 `points`(N, 3)이고, 나머지는 모두 키워드 전용이며 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `spherical_shell` | a ≤ r ≤ b(`radius = (a, b)`), 원점 중심, `gauge_pressure` | `ElasticField3D`: `displacement`, `displacement_gradient`([i, j] = ∂u_i/∂x_j), `strain`, `stress` |
| `thick_cylinder` | z 축 둘레 a ≤ ρ ≤ b, `gauge_pressure`, `ends`("plane strain", "open", "closed") | `CylinderField3D`: 위와 같은 장에 `axial_strain`을 더함 |
| `kelvin_point_force` | 무한체 `position` x0의 `force` F | `ElasticField3D` |
| `boussinesq_point_load` | 반무한체 z ≥ 0, 원점에서 +z로 누르는 법선 하중 P = `force` > 0 | `ElasticField3D` |

## 해

- **구각.** `u = (A + B/r^3) x`, `A = (p_i a^3 − p_o b^3)/(3 K (b^3 − a^3))`, `B = (p_i − p_o) a^3 b^3/(4 mu (b^3 − a^3))`.
  - 응력: `sigma_rr = 3 K A − 4 mu B/r^3`, `sigma_tt = 3 K A + 2 mu B/r^3`.
- **두꺼운 원통.** `C1 = (p_i a^2 − p_o b^2)/(b^2 − a^2)`, `C2 = (p_i − p_o) a^2 b^2/(b^2 − a^2)`.
  - 면내 응력: `sigma_rr = C1 − C2/rho^2`, `sigma_tt = C1 + C2/rho^2`.
  - 나머지는 축 방향 조건이 정합니다:

    | `ends` | sigma_zz | eps_zz | u_r |
    |---|---|---|---|
    | "plane strain" | 2 nu C1 | 0 | ((1 + nu)/E)[(1 − 2 nu) C1 rho + C2/rho] |
    | "open" | 0 | −2 nu C1/E | [(1 − nu) C1 rho + (1 + nu) C2/rho]/E |
    | "closed"(벽이 π a² p_i − π b² p_o를 받음) | C1 | (1 − 2 nu) C1/E | [(1 − 2 nu) C1 rho + (1 + nu) C2/rho]/E |

  - 모든 경우 `u_z = eps_zz z`입니다.
- **Kelvin.** r = x − x0일 때 `u_i = [(3 − 4 nu) delta_ij + r_i r_j/r^2] F_j/(16 pi mu (1 − nu) |r|)`.
  - x0을 포함하지 않는 영역에서는 매끈한 정확해입니다. 모든 경계에 Dirichlet 값으로 씁니다.
- **Boussinesq.** rho = √(x² + y²), R = √(rho² + z²)로:
  - `u_x = (P/(4 pi mu))[x z/R^3 − (1 − 2 nu) x/(R(R + z))]`, u_y도 같은 꼴;
  - `u_z = (P/(4 pi mu))[z^2/R^3 + 2(1 − nu)/R]`;
  - 고전 응력: `sigma_zz = −3 P z^3/(2 pi R^5)`, `sigma_rz = −3 P rho z^2/(2 pi R^5)`;
  - 표면 처짐: `(1 − nu^2) P/(pi E rho)`.

모든 응력은 해석적 변위 기울기에 Hooke 법칙을 적용해 얻습니다.

**출처.** 식 번호를 원문과 대조하지 않아 책, 판, 절 제목만 인용합니다:
- S. P. Timoshenko and J. N. Goodier, *Theory of Elasticity*, 3판(1970): 속 빈 구, 두꺼운 원통;
- M. H. Sadd, *Elasticity*, 3판(2014);
- A. E. H. Love, *A Treatise on the Mathematical Theory of Elasticity*, 4판(1927): Kelvin 문제;
- J. R. Barber, *Elasticity*, 3판(2010);
- K. L. Johnson, *Contact Mechanics*(1985), 3장.

## 자체 검사

`tests/refsol/test_elasticity3d_reference.py`. 기준은 결과보다 먼저 정했습니다.

- **Navier 방정식.** 장을 mpmath(50자리)로 다시 쓰고 4차 차분(h = 길이 척도의 1e-5)으로 미분합니다.
  - div sigma = 0의 잔차: 가장 큰 항의 1e-12 이하.
  - 돌려준 기울기·변형률·응력이 차분한 변위와 Hooke 법칙에 1e-12 이내로 맞습니다.
  - refsol의 double 값이 mpmath 장과 1e-13 이내로 일치합니다.
- **경계 견인력.**
  - 구각·원통: sigma n = −p n이 1e-13 이내.
  - Boussinesq: 하중점 밖의 표면은 견인력이 없습니다.
- **합력.**
  - Kelvin: 반지름 1과 1e-3인 구 위의 견인력 합이 1e-12 이내로 −F(40 × 80점 규칙).
  - Boussinesq: 반구 위의 견인력 합이 1e-12 이내로 (0, 0, −P).
  - 닫힌 원통: 축력이 π a² p_i − π b² p_o와 같습니다.
  - Boussinesq 반구에서 40점과 60점 규칙이 1e-15 P 이내로 일치해야 합니다. 결과를 본 뒤 두 번 고쳤고, 둘 다 코드를 등록의
    "50자리 구적"에 맞추는 고침입니다:
    1. double 장 값, double 규칙: 2.06e-15 P(반지름 1), 2.16e-15 P(반지름 1e-3)로 미달. double 장 값의 반올림이며, 점을
       1 ulp 옮기면 합이 3.7e-16 P, 5.5e-16 P 바뀝니다.
    2. 결과를 본 뒤: 50자리 장 값, double 규칙: 1.227e-15 P, |합 + P e_z| = 1.686e-15 P로 여전히 미달. double 마디와
       가중치가 이 바닥을 정합니다.
    3. 결과를 본 뒤: 등록대로 50자리 장 값, 50자리 규칙. Legendre 근은 numpy의 double 근에서 시작한 mp.findroot로
       구하며 결정적입니다. 1.4e-47 P, 1.2e-46 P로 통과합니다.
    - 한계: 이 규칙에서 double 장 값을 합하면 반올림이 약 2e-15 P 생깁니다.
- **교차 검사.**
  - "plane strain" 원통이 `refsol.elasticity_multilayer`의 단층 Lamé 원통과 1e-13 이내로 일치합니다.
  - Boussinesq: 표면 처짐과 고전 sigma_zz·sigma_rz가 1e-13 이내로 맞습니다.
  - 보고: 얇은 구의 원주 응력(a/t = 1000에서 비 0.9995), nu = 1/2 근처에서도 유한한 Kelvin 장.
- **거부:**
  - E ≤ 0, 또는 (−1, 1/2) 밖의 nu;
  - 안쪽 반지름이 바깥 반지름보다 작지 않음, 벽 밖의 점;
  - 알 수 없는 `ends`;
  - 하중점 위의 점, 반무한체 아래의 점;
  - 유한하지 않은 수, 불리언, 문자열.

## 한계

미소 변형, 등방, 정적이며 체적력이 없습니다. 열하중은 `refsol.thermoelasticity`가 다룹니다.
