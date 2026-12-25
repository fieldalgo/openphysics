# 자연 대류가 있는 용융과 응고(엔탈피–다공성)

[English](../../../../../packages/galerkin/melting_convection.md) | **한국어**

[문서 홈](../../index.md)

**한눈에**

- **하는 일:** `galerkin.melting_convection.solve_melting_convection`은 녹은 액체 속 자연 대류가 있는 2D 용융과
  응고를 계산합니다. 에너지 미지수는 [`galerkin.phase_change`](phase_change.md)의 노드 체적 엔탈피입니다. 녹은
  액체는 Taylor–Hood P2/P1 요소에서 Boussinesq 부력으로 움직이고, Darcy 감쇠항(엔탈피–다공성 방법)이 고체를 멈춰
  둡니다. 후퇴 Euler 각 단계에서 유동과 엔탈피를 하나의 반평활 Newton으로 함께 풉니다.
- **한계:** 재료 하나가 메시 전체를 채우고 경계 전체가 점착(no slip)입니다. 비활성 영역, 열린 경계, 움직이는 벽이
  없고, 경계값은 상수이며 평면만 다룹니다. 다공성 상수에는 기본값이 없습니다.
- **검증:** 중력 0에서 `phase_change`를 반올림 수준으로 재현하고, 상변화 없는 한 단계는 `transient_navier_stokes`의
  후퇴 Euler 단계와 같으며, 열 수지는 단계마다 반올림 수준으로 닫힙니다. 1999년 비교 과제 Case #3(E1)와의 벤치마크는
  등록했지만 **아직 실행하지 않았습니다**. 풀이기의 등록 기준 하나(G1, Newton 차수)는 **미충족**입니다([검증](#검증)
  참고).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.melting_convection import solve_melting_convection

# 무차원 단위, H = k = c = rho = 1; 대각선을 번갈아 두면 모서리 삼각형이 생기지 않음
mesh = rectangle_mesh(1.0, 1.0, 8, 8, diagonals="alternating")
hot, cold = mesh.boundary["left"], mesh.boundary["right"]
initial = np.zeros(mesh.num_nodes)                 # 녹는 온도의 고체
initial[hot] = 1.0
result = solve_melting_convection(
    mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=10.0,   # Ste = 0.1
    solidus_temperature=0.0, liquidus_temperature=0.01,
    mass_density=1.0, dynamic_viscosity=50.0, isobaric_expansion_coefficient=1e-3,             # Pr = 50
    reference_temperature=0.0, gravitational_acceleration=(0.0, -5e11),                           # Ra = 1e7
    porosity_constant=5e9, porosity_offset=1e-6,                                                  # C* = 1e8
    time=np.arange(4) * 2.5e-4, initial_temperature=initial,
    prescribed_temperature={**{int(i): 1.0 for i in hot}, **{int(i): 0.0 for i in cold}})
result.melted_area, result.velocity[-1], result.max_solid_speed
```

이 예제는 거친 메시와 세 단계로 Case #3의 설정을 보여 줍니다. 단위와 입력을 보이는 것이며 그 숫자는 결과가
아닙니다. 정확한 키워드 전용 API는 다음과 같습니다.

```text
solve_melting_convection(
    mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
    solidus_temperature, liquidus_temperature, mass_density, dynamic_viscosity,
    isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration,
    porosity_constant, porosity_offset, time, initial_temperature, prescribed_temperature,
    heat_source_density=None, inward_heat_flux=None, convection=None, stabilization="supg")
```

## 모형

깊이 1 m당, 녹는 재료가 채운 미터 단위의 적합 삼각형 메시 하나에서:

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p + A(f) u = -rho beta (T - T_ref) g      in Omega
div u = 0                                                                                       in Omega
dH/dt + u . grad H - div(k(T) grad T) = Q                                                       in Omega
u = 0 on all of the boundary (no slip)
A(f) = C (1 - f)^2 / (f^3 + b),   C > 0 kg/(m^3 s),   b > 0
```

- **엔탈피 법칙.** H(T), T(H), f(H)와 Kirchhoff 함수 u(H) = ∫ k dT는
  [`phase_change`](phase_change.md#모형)의 것입니다. 고상선 온도의 고체에서 H = 0이고, 등온 변화 또는 선형 mushy
  구간이며, c와 k는 상마다 주고 mushy 구간에서 k는 T에 선형입니다.
- **액상 분율.** f(H)는 H에 대해 구간별 선형이므로(등온 평탄 구간에서 H/L) f를 평활할 필요가 없습니다.
- **이류되는 양.** 체적 엔탈피 H 전체입니다. 일부만 녹은 셀에서는 잠열 부분도 실어 나릅니다.
- **Boussinesq.** rho, mu, beta는 상수(녹은 액체의 값)입니다. 부력은 모든 상에 작용하고, f < 1인 곳에서는 Darcy
  감쇠항이 움직임을 멈춥니다. 압력은 동압입니다(T_ref에서의 정수압 rho g . x는 포함하지 않음). 닫힌 영역에서 부력의
  상수 부분은 압력 기울기이므로 T_ref는 p만 바꿉니다.
- **다공성 상수.** `porosity_constant` C와 `porosity_offset` b에는 기본값이 없습니다. 발표된 값은 자릿수가 다르고
  (C* = C H²/mu가 1e4에서 1e10 넘게까지), 여기서 검증한 값은 없습니다. 결과는 이 값에 따라 달라집니다. C*가 작으면
  경계면 근처 고체가 기어가고 녹은 액체가 더 멀리 움직입니다.

## 이산과 풀이

- **공간.** 속도는 꼭짓점과 변 중점의 P2, 압력은 꼭짓점의 P1, 엔탈피는 꼭짓점의 P1이므로 압력과 엔탈피는 같은
  공간입니다. 세 꼭짓점이 모두 경계에 있는 삼각형(모서리 삼각형)은 거부합니다. 무게중심에서 나누세요. 풀이 중에는
  압력 노드 하나를 고정하고, 결과는 평균이 0입니다.
- **운동량.** rho M2 (u − u_old)/dt + A u + C(u) u + Bᵀ p + D(f_h) u − F_b(T_h). M2, A, C, B는
  `galerkin.navier_stokes`의 Taylor–Hood 연산자입니다(B_kj = −∫ φ_k div ψ_j). D_ij = ∫ A(f_h) ψ_i·ψ_j와
  F_b,i = −∫ rho beta (T_h − T_ref) g·ψ_i는 운동량 구적 규칙으로 적분하며, f_h와 T_h는 노드 f(H)와 T(H)의 P1
  보간입니다. 연속 방정식: B u = 0.
- **에너지.** M (H − H_old)/dt + K1 u(H) + Hc T(H) − Bc + G − F + N(u) H + S(u, H). 앞의 여섯 항은 집중 질량의
  `phase_change` 잔차입니다(변 형태의 전도, 대류·열유속·열원 하중). N_ij = ∫ φ_i (u_h·∇φ_j) dx는 정확히
  적분합니다. `stabilization="supg"`(기본값)에서
  S_i = Σ_K τ_K ∫_K (u_h·∇φ_i)[(H_h − H_h,old)/dt + u_h·∇H_h − Q] dx이고, τ_K는 `galerkin.conjugate_heat`의
  것(1차, k_l과 c_l)으로 현재 반복값에서 계산하고 미분하지 않습니다.
- **열 수지는 연속 행을 빼면 정확합니다.** Σ_i (K1 u)_i = 0(변 형태), Σ_i S_i = 0이고, H_h가 압력 공간에 있으므로
  Σ_i (N H)_i = Σ_j (H_j − H̄)(B u)_j, 곧 H에 적용한 연속 잔차입니다. 따라서
  Σ 저장 = Σ 발생 + Σ 반력 − Σ G − Σ 대류 − Σ_j (H_j − H̄)(B u)_j.
- **Newton.** (u, p, H)의 계 하나를 완전한 Jacobian으로 풉니다(Darcy 항의 dD/dH u, 부력의 dF_b/dH, 이류의
  dN/du H, τ를 고정한 SUPG 항). f, T, u가 H에서 꺾이는 곳에서 노드는 그 단계가 움직이는 쪽의 한쪽 도함수를
  씁니다(`phase_change`의 쪽 규칙, 최대 세 번). 각 단계는 이전 단계의 (u, p, H)에서 시작합니다. g = 0이고 벽이
  움직이지 않으면 u = p = 0이 유동 행을 정확히 풀므로 모든 반복값을 거기에 둡니다.
- **선형 풀이.** S J S의 SuperLU(COLAMD)와 반복 개선 한 번입니다. S = diag(1/√|J_ii|)이고, 압력 행에서는
  1/√(Σ_i B_ki²/|J_ii|)입니다. 정확한 산술에서는 같은 Newton 단계입니다. 이것이 없으면 고체의 Darcy 행
  (A(0) H²/mu = C*/b, E1에서 1e14)이 고체의 압력 피벗을 그 열의 반올림 수준에 남겼고, mu × 100의 E1은 작업 정밀도에서
  인수분해가 특이했습니다.
- **전역화.** 블록별로 척도를 나눈 자유 잔차의 2-노름으로 되짚기 탐색을 합니다(Armijo 1e-4, 반감 최대 20번). 각
  블록은 탐색마다 수 하나로 나눕니다. 반복값과 완전 Newton 단계에서의 척도 중 큰 값입니다. 내려가는 방향이 없으면
  이완 다섯 단계를 둡니다. `phase_change`의 (M/dt + μ K1) ΔH = −R_H(μ ≥ max du/dH) 뒤에 새 H에서 (u, p) 행의
  Newton 풀이 한 번입니다.
- **정지.** 단계는 다음이 모두 성립하면 끝납니다. (1) 에너지 행이 `phase_change`의 규칙을 맞춤(정규화 자유 잔차
  ≤ 1e-12, 또는 항의 반올림 수준에서 ≤ 1e-8이고 더 이상 반으로 줄지 않음, `galerkin._rounding_floor.rounding_stop`을
  거침). (2) 운동량 행과 연속 행이 각자의 척도에서 ≤ 1e-10. (3) 단계의 열 수지가
  |Σ 저장 − (Σ 발생 + Σ 반력 − Σ G − Σ 대류)| ≤ 1e-10 × 한계를 `phase_change`의 반올림 허용과 함께 만족. 한계는
  `phase_change`의 Σ|비율|에 Σ_j |H_j − H̄||(B u)_j|를 더한 것입니다. 한 단계는 1000번에 자유 엔탈피 노드마다 8번을
  더한 만큼 반복할 수 있습니다. 그 상한에 닿거나 하한 위에서 끝나면 `MeltingConvectionConvergenceError`(ValueError)가
  `time_index`, `time`, `history`((에너지, 운동량, 연속) 잔차), `reason`과 함께 발생합니다. 중력 연속법은 없으며
  시간 단계가 연속법입니다.

## 입력과 결과

- 열 입력은 집중 질량의 `phase_change`와 같습니다. k와 c(값 하나 또는 {"solid", "liquid"}), L ≥ 0, 고상선·액상선
  온도, `time`(증가하는 초, 단계가 균일할 필요 없음), `initial_temperature` (N,) K,
  `prescribed_temperature` {노드: K 또는 callback(time)}, 상수 `heat_source_density`, `inward_heat_flux`,
  `convection`.
- 녹은 액체: `mass_density` > 0, `dynamic_viscosity` > 0, `isobaric_expansion_coefficient`,
  `reference_temperature`, `gravitational_acceleration` (2,), `porosity_constant` > 0과 `porosity_offset` > 0(필수).
  속도는 0에서 시작합니다.
- `MeltingConvectionResult`는 `PhaseChangeHeatResult`의 모든 필드를 같은 뜻으로 갖고, 다음을 더합니다.
  - `velocity` (Nt, N + E, 2) m/s, P2 자유도(노드, 다음에 `velocity_edges`의 중점)에서;
  - `pressure` (Nt − 1, N) Pa, `pressure[k]`는 `time[k+1]`의 값, 평균 0;
  - `melted_area` (Nt,) m², 집중 가중치로 Σ w_i f_i;
  - `max_solid_speed` (Nt,) m/s: 모든 삼각형의 모든 꼭짓점에서 f_h ≤ 0.01인 P2 노드들에서 가장 큰 |u|;
  - `advective_heat_rate_per_depth` (Nt − 1, N) W/m: 이류와 SUPG 행. 단계마다 노드에 대해 합하면
    저장 = 발생 + 반력 − G − C − 이류이고, 이류의 합은 Σ_j (H_j − H̄)(B u)_j입니다;
  - `momentum_residuals`와 `continuity_residuals`: 단계마다 `newton_residuals`(에너지 행) 옆에 놓인 그 행들의
    정규화 잔차.

## 검증

2026-12-23, 코드와 이 방식의 어떤 결과보다도 먼저 등록했고, 제품 코드 전에 수정안 두 개를 더했습니다. 판정 E1
메시는 고온 벽 쪽으로 조밀한 1/64g, 경계면 기울기의 기준 E1d, C* = 1e8의 E1, ±10 %의 E1a, g = 0에서 ±1 %의 E1b,
독립 유한 체적 풀이기(E2) 의무화, 모두 고체인 삼각형에서의 `max_solid_speed`, 기본 단계의 부호 검사, 압력 부호
B = −∫ φ div ψ입니다. 아래 기본 단계와 느린 단계 기준은 2026-12-24 Linux(Python 3.12, 스레드 하나)에서 쟀습니다.
시험: `tests/galerkin/test_melting_convection.py`, 사례는 `tests/galerkin/melting_convection_cases.py`.

**공통 설정.**

- rel(X, Y) = max|X − Y| / (max Y − min Y).
- E1은 1999년 비교 과제의 Case #3(Gobin & Le Quéré 2000)을 무차원 단위로 둔 것입니다. H = k = c = rho = 1,
  mu = Pr = 50, beta = 1e-3, Ra = 1e7로 |g| = Ra Pr / beta, L = 10(Ste = 0.1). T_s = T_m = 0, T_l = 0.01, 고온 벽
  x = 0에서 T_h = 1, 저온 벽은 T_s, 위아래는 단열이며, 고체는 고온 벽 노드를 빼고 T_m에서 시작합니다.
  C* = C H²/mu = 1e8, b = 1e-6, SUPG, Δτ = 2.5e-5(ΔFo = 2.5e-4). T_ref = T_m(등록에는 정해져 있지 않음: 닫힌
  공동에서는 압력만 바꿈).
- 메시는 모서리 삼각형을 무게중심에서 나눈 `rectangle_mesh(1, 1, n, n)`이고, 1/ng는 x를 ξ − (1/(2π)) sin(π ξ)로
  옮깁니다(고온 벽에서 열 폭 1/(2n)).

| 기준 | 사례 | 문턱 | 측정 | 판정 |
|---|---|---|---|---|
| A1 (i) | g = 0: `phase_change`의 P2 2상 띠, n = 50, 100 단계(한 칸 띠의 삼각형을 모두 나눔) | rel(T), rel(H), max\|Δf\| ≤ 1e-9; max\|u\| ≤ 1e-12 α_l/L; 단계의 ≥ 95 %에서 반복 횟수가 같음; `phase_change`가 모든 단계를 ≤ 1e-12에서 끝냈을 때만 유효 | rel(T) 2.8e-15, rel(H) 6.1e-15, max\|Δf\| 2.1e-14, max\|u\| 0, 단계의 100 %에서 횟수가 같음; `phase_change`는 모든 단계를 ≤ 7.4e-14에서 끝냄 | 통과 |
| A1 (ii) | 대류·열유속·열원이 있는 P4 직사각형, 10 단계 | (i)과 같음 | 3.4e-15, 2.5e-15, 1.1e-14, 0, 100 %; 유효 | 통과 |
| A1 (iii) | (i)에 0.4 K mushy 구간 | (i)과 같음 | 5.7e-15, 1.5e-14, 1.4e-13, 0, 100 %; 유효 | 통과 |
| A2 | 16 × 16의 E1, 10 단계, C*를 고정하고 mu × 1e2, 1e4, 1e6, 1e8 | d = rel(T, `phase_change`)의 기울기가 d < 1e-9까지 자릿수당 ≤ −0.9; d(1e8 mu) ≤ 1e-8 | d = 1.19e-7, 1.22e-9, 1.22e-11, 1.23e-13; 기울기 −0.994, −1.000, −0.998(첫째를 판정, 나머지는 1e-9 아래); d(1e8 mu) 1.2e-13 | 통과 |
| B1 | 뚜껑 구동 공동 Re 100, 16 × 16, 정지에서 한 단계 Δt = 0.05, β = 0, 전부 액체, `solve_transient_navier_stokes`와 비교 | rel(u), rel(p) ≤ 1e-8(평균 제거); T 변화 ≤ 1e-14 | u 1.30e-10, p 8.76e-11, T 0 | 통과 |
| B2a (1/16, 기본 단계) | 옆면 가열 공동, Pr 0.71, Ra 1e4와 1e5; 기하 단계 20개 Δt = 1e-3 … 1e6 | 정상(마지막 단계가 u와 T를 범위의 ≤ 1e-10만큼 바꿈); (1/32, 1/2)에 가장 가까운 P2 노드의 수직 속도 > 0(수정안 2) | Nu 2.2568(Ra 1e4, Hortmann보다 +0.53 %)과 4.5992(Ra 1e5, +1.71 %), 보고; 마지막 단계 변화 ≤ 1e-19; 수직 속도 10.1과 53.5 α/L | 통과 |
| B2a | 위와 같음, 1/64 | Hortmann et al. 1990의 2.245, 4.522에 대해 \|Nu/ref − 1\| ≤ 1e-2 | 2.24558(+2.6e-4), 4.52692(+1.09e-3) | 통과 |
| B2b | 위와 같음, 1/16, 1/32, 1/64 | \|Nu(h) − Nu(h/2)\|가 ≥ 2배 줄어듦 | Ra 1e4: 2.25682, 2.24787, 2.24558(감소 3.92); Ra 1e5: 4.59925, 4.54247, 4.52692(3.65) | 통과 |
| B2c | 위와 같음, 1/64 | 같은 메시의 `buoyant_flow(stabilization="none")`과의 차이, 보고 | `buoyant_flow` 2.24481과 4.52162: 이 엔진이 +7.7e-4와 +5.3e-3 | 보고 |
| C1 | 16 × 16의 E1 20 단계, 중력이 있는 P4 직사각형; supg와 none | 단계마다 \|불균형\| ≤ 1e-10 × 한계; 이류 나머지 ≤ 단계 Σ\|비율\|의 1e-9 | \|불균형\| / 한계 ≤ 4.5e-14(E1 supg; none 3.3e-16; 직사각형 9.9e-16, 6.6e-16); 나머지 ≤ 비율의 7.7e-17 | 통과 |
| C2 | C1과 같음 | 누적 ≤ 1e-9 | ≤ 3.2e-15 | 통과 |
| C3 | 주입 (a): T(H)의 P2 보간을 이류, E1 사례, none(보고) | — | 단계 불균형이 단계 비율의 1.8e-6에 이름 | 보고 |
| D | 1/32g에서 다공성 상수, 오프셋, mushy 폭(보고) | — | 아직 실행하지 않음(무거운 단계) | — |
| E0 | scikit-fem 교차 검사(선택) | rel ≤ 1e-9 | 실행하지 않음: 엔진 결과 전에 작성한 스크립트 없음 | — |
| E1a | 벽 띠 보정을 더한 ∫₀^{t₄} Nu dτ, 1/64g | 0.19727의 ±10 % 안 | 아직 실행하지 않음(무거운 단계). ±10 % 기준을 정할 때 알던 값: 검토자의 풀이기가 약 0.205(+3.8 %); 실행 전에 알던 값: 유한 체적 도구가 192²에서 0.2086(+5.7 %) | — |
| E1b | g = 0의 f_m(t₂), 1/64g | 0.062230의 ±1 % 안 | 아직 실행하지 않음(무거운 단계) | — |
| E1b-g, E1c, E1e | 중력이 있는 f_m(t₂); f_m(t₁…t₄), Nu(τ), 경계면; 건전한 실행의 max_solid_speed(보고) | — | 아직 실행하지 않음(무거운 단계) | — |
| E1d | t₄에서 x_f(0.9 H) − x_f(0.1 H), 1/64g | > 1/32 | 아직 실행하지 않음(무거운 단계) | — |
| E2 | E1에 대한 독립 유한 체적 풀이기 | \|Δ\| ≤ 3 %(f_m(t₄), ∫Nu), ≤ 0.03 H(x_f(0.5 H)) | 아직 실행하지 않음(무거운 단계): 그 값은 엔진의 E1 실행 전에 저장함 | — |
| E3, E4 | Okada를 따른 옥타데칸; 주석 Case #2 이른 시간(보고) | — | 아직 실행하지 않음(무거운 단계) | — |
| F | 메시(1/16g, 1/32g, 1/64g)와 시간 단계 수렴(보고) | — | 아직 실행하지 않음(무거운 단계) | — |
| G1 | 16 × 16의 E1, none, δ = 0.2 ΔT, 단계 5–15 | 마지막 세 반복에서 활성 집합이 바뀌지 않는 단계에서 마지막 세 잔차의 차수 ≥ 1.5; 그런 단계 5개 이상 | 기준을 따르는 단계 11개; 그중 8개에서 차수 0.83–0.93, 3개에서 3.20, 2.82, 2.62 | **등록, 미충족** |
| G2 | 거부 | 각각 이름을 대며 발생 | 시험에 적은 대로 | 통과 |
| G3 | 반복 두 번만 허용한 16 × 16의 E1 | time_index와 history를 가진 `MeltingConvectionConvergenceError`; 결과 없음 | 요구대로 | 통과 |

**주입**(각각 풀이의 비공개 플래그, 기본값은 꺼짐):

| 주입 | 잡는 기준(등록) | 측정 | 판정 |
|---|---|---|---|
| (a) T(H)의 P2 보간을 이류 | C1 | C1: \|불균형\| / 한계 1.8e-6(문턱 1e-10); C2 5.7e-7 | 잡음 |
| (b) Darcy 항 제거 | E1a와 max_solid_speed > 1e-2 α/H, 1/32g의 E1 | 아직 실행하지 않음(무거운 단계) | — |
| (c) 부력 부호 뒤집기 | 1/32g의 E1d | 아직 실행하지 않음(무거운 단계) | — |
| (d) Jacobian에서 dD/dH 제거 | G1 | G1: 기준을 따르는 10 단계에서 차수 0.95–1.08 | 판정 불가: 주입하지 않은 실행에서 G1이 미충족 |
| (e) u·∇φ_i 대신 SUPG 가중치 φ_i | C1 | C1: 5.2e-4(문턱 1e-10; SUPG의 직사각형); C2 2.1e-4 | 잡음 |

### G1, 등록, 미충족

단계 5–15의 11개 모두가 마지막 세 반복에서 활성 집합을 유지하므로 기준은 판정할 수 있습니다. 단계 5–15에서
마지막 세 잔차의 차수는 0.84, 0.86, 0.83, 0.84, 0.93, 0.85, 0.83, 3.20, 0.86, 2.82, 2.62입니다. 가장 작은 0.83이
등록한 1.5보다 작으므로 G1은 **등록, 미충족**입니다. 1.5 아래인 여덟 단계에서는 마지막 잔차가 반올림 하한에 있습니다
(약 1e-10 다음에 약 1e-16). 이 척도는 Newton의 속도가 아니라 하한을 읽습니다.

결과 뒤의 분석(기준 아님, 결과를 본 뒤에 정함): 마지막 잔차가 1e-13보다 큰 세 단계에서 차수는 3.20, 2.82, 2.62입니다.
주입 (d)에서는 같은 척도가 단계 11과 13–15에서 0.98–1.08을 줍니다. 등록한 G1은 주입한 실행(기준을 따르는 10 단계에서
0.95–1.08)과 건전한 실행 둘 다에서 실패하므로 둘을 가르지 못합니다. 그래서 (d)를 잡았는지는 판정 불가입니다. 수정안
2가 주입하지 않은 실행이 E1d를 통과하지 못할 때 (c)에 대해 정한 것과 같습니다.

### 구현 중에 정한 이탈과 선택

등록은 방식과 모든 기준을 정합니다. 아래는 구현하거나 실행하려고 필요했으나 등록에 정해져 있지 않은 세부입니다.
문턱은 하나도 바꾸지 않았습니다.

- **키워드 이름.** 등록의 입력 초안은 녹은 액체의 팽창 계수를 `volumetric_expansion_coefficient`라고 부릅니다. 단위
  레지스트리는 그 이름을 고체(3α)에 주고 유체 부력의 계수를 `isobaric_expansion_coefficient`라고 부르며, `buoyant_flow`도
  그렇게 받으므로 엔진은 뒤의 이름을 받습니다.
- **선형 풀이.** LU는 J가 아니라 척도를 맞춘 S J S(위)의 것입니다. 이것이 없으면 mu × 1e2의 A2가 특이한 인수분해로
  멈췄습니다. 방법은 같습니다. COLAMD, 반복 개선 한 번, 정확한 산술에서 같은 Newton 단계입니다.
- **중력 0.** g = 0이고 벽이 움직이지 않으면 모든 반복값에서 u = p = 0입니다. `buoyant_flow`가 아무것도 몰지 않는
  유체 부분을 그렇게 둡니다. 등록은 LU 반올림까지 Δu = Δp = 0을 예상했고, 0으로 두면 에너지 행이 정확히
  `phase_change`의 것으로 남습니다.
- **선 탐색 노름.** 블록마다 탐색당 수 하나로 척도를 나눕니다. 반복값과 완전 Newton 단계에서의 척도 중 큰 값입니다.
  연속 행 자신의 척도 |B||u|는 정지 상태에서 0입니다.
- **행 척도.** 운동량 행의 척도는 Darcy 항을 삼각형마다 |D_K||u|의 합으로 세고, 에너지 행의 구동 척도에는 이류의
  |N_ij||H_j − H_i|와 SUPG 항의 크기를 삼각형마다 더합니다. 등록은 허용 오차를 정하고 이 크기는 정하지 않습니다.
- **수지 한계**는 등록대로 Σ_j |H_j − H̄||(B u)_j이며, 연속 잔차 (B u)_j를 씁니다. 등록의 설명은 연속 행의 척도를
  말하지만 식을 따랐습니다.
- **A1 메시.** `phase_change`의 한 칸 띠는 모든 삼각형의 세 꼭짓점이 경계에 있고, 직사각형에는 모서리 삼각형이 두
  개 있습니다. 이를 나누고 `phase_change`도 같은 나눈 메시에서 실행합니다. 직사각형은 `phase_change` P4의 단계
  (0.05 s)로 10 단계입니다.
- **B1**은 움직이는 뚜껑이 필요한데 버전 1에는 그 입력이 없습니다. 시험은 벽 속도를 주는 풀이의 비공개 훅을 씁니다.
- **G2의 "점착이 아닌 경계".** 그런 경계를 줄 입력이 없습니다. `prescribed_velocity`와 `traction`은 그 이름을 대는
  Python의 TypeError를 냅니다.
- **B2a**는 `buoyant_flow` 공동 설정을 stabilization "none", T_s = T_l = −1, L = 0(f = 1이므로 A = 0), C = b = 1로
  쓰고, 정지 상태와 전도 분포 1 − x에서 시작합니다. Nu는 고온 벽의 일관 반력입니다.
- **C1의 직사각형**은 아래로 1e6 m/s²의 중력, rho = mu = 1, beta = 1e-3, T_ref = T_m, 높이 0.5 m에 대해
  C* = C H²/mu = 1e8, b = 1e-6(Ra 약 2e4)입니다. 등록은 사례를 정하고 이 값은 정하지 않습니다.
- **A2의 기울기**는 두 d가 모두 ≥ 1e-9인 이웃한 mu 사이에서 판정합니다.
- **G1의 척도.** 잔차는 세 블록의 정규화 잔차 중 가장 큰 값입니다. 활성 집합은 자유 노드마다 꺾임점에 대한 위치
  (H < 0, = 0, 사이, = 액상선 엔탈피, 위)입니다.
- **주입 (a)와 (e)**는 풀이 자신의 수지 검사를 끄고 실행하여, 풀이가 단계를 거부하는 대신 C1이 결과를 판정하게
  합니다. (a)는 P2 보간의 중점 값을 T((H_a + H_b)/2)로 두고 c_l ∫ φ_i u·∇T₂를 이류합니다. C1의 E1 사례에서 "none"으로
  실행합니다(직사각형에서는 60 s 걸림).
- **phase_change.** 그 법칙, P1 연산자, 입력 검사를 바꾸지 않고 두 엔진이 가져오는 패키지 비공개 모듈로 옮겼습니다.

## 비용(T0)

2026-12-24 Linux에서 스레드 하나로 쟀습니다. 같은 4코어 기계에서 다른 단일 스레드 작업 셋이 함께 돌았으므로 시간은
한가한 기계의 상한 추정입니다. 메시마다 E1 다섯 단계(τ = 1.25e-4까지, t₁보다 훨씬 앞)를 따로 된 프로세스에서
돌렸습니다: `studies/melting_convection_t0.py`.

| 메시 | 미지수 | Newton 반복(5 단계) | 반복당 시간 | 그중 LU | 최대 메모리 |
|---|---|---|---|---|---|
| 1/32 | 10,648 | 19 (4, 4, 3, 5, 3) | 0.33 s | 50 % | 237 MB |
| 1/64 | 41,752 | 22 (5, 5, 4, 4, 4) | 3.03 s | 71 % | 663 MB |
| 1/64g | 41,752 | 25 (8, 4, 5, 4, 4) | 2.91 s | 70 % | 666 MB |

- 등록은 반복당 0.5–0.9 s(1/32)와 3.5–5 s(1/64), 단계당 4번 반복을 추정했습니다.
- 맞춘 지수는 1.62입니다(등록은 1.5를 가정). 균일 1/128(미지수 165,400)은 반복당 28 s(1.5로는 24 s)로 투영되어 등록한
  28–40 s 안입니다. 메모리는 1.9–2.6 GB로 투영됩니다(맞춘 지수 0.75 또는 선형).
- 이 시간과 처음 다섯 단계의 단계당 반복으로 투영한 수정안 1, A4의 무거운 단계(녹은 영역이 넓어지면 반복이 늘 수 있음,
  위험 R1): P1 2.4 h(1/64g의 E1 1.6 h, g = 0의 E1b 0.3 h, 1/32g의 E1과 주입 (b), (c) 0.4 h); P2 4.1 h; P3 1.4 h; P4
  4.4 h(E3, E4는 E1의 반복 횟수로, 재지 않음); P5, 균일 1/128(보고) 13.9 h, 최대 2.6 GB. 수정안 1의 24 h와 3.5 GB 안이므로
  1/64g 판정 뒤에 돌릴 수 있습니다.
- 이 실행은 하나도 하지 않았습니다.
- 기계 세션보다 긴 판정 실행은 체크포인트에서 이어 갑니다. `--checkpoint PATH`는 `--checkpoint-every` 단계(기본 10)마다
  상태를 저장하고, 같은 명령을 다시 시작하면 마지막으로 저장한 단계 뒤부터 계속합니다. 이어 간 실행은 멈추지 않은 실행과
  비트 단위로 같습니다(`tests/galerkin/test_melting_convection_checkpoint.py`, 전선이 절점을 하나 넘은 뒤 재시작, 한
  기계의 한 프로세스에서). 다른 galerkin 코드나 다른 실행의 체크포인트는 거부합니다. 그 줄에는 `resumed_after_step`와
  `segments`(프로세스마다 처음과 마지막 단계, numpy, scipy, BLAS 커널, CPU, 경과 시간)와 `wall_s_total`이 있고, 세그먼트끼리
  이 가운데 하나라도 다르면 `continuation`이 결과가 반올림 수준으로만 같다고 적습니다. `wall_s`와 `peak_rss_mb`는 마지막
  프로세스의 값입니다.

## 한계

- 재료 하나가 메시를 채우고 경계 전체가 점착입니다. 비활성 영역이나 벽(복합 열전달), 여러 재료, k(T) 표, 열린 경계,
  움직이는 벽, 0이 아닌 초기 속도, 시간에 따른 경계값이 없습니다. 정확한 열 수지에 이것이 필요합니다. 비활성 영역이나
  열린 경계는 `buoyant_flow`에서처럼 수지를 깨뜨립니다.
- Case #3(E1) 벤치마크, 다공성 연구(D), 수렴 연구(F), 옥타데칸과 주석 보고(E3, E4), 독립 비교(E2)는 실행하지
  않았습니다. 따라서 풀이기 검사 너머의 결과는 아직 물리적 기준에 대해 검증되지 않았습니다.
- 다공성 상수는 기본값도 검증한 값도 없는 입력이며, 결과가 그에 따라 달라집니다.
- G1은 등록, 미충족입니다. 잰 Newton 차수는 마지막 반복의 반올림 하한에 막힙니다(위 참고). SUPG에서는 τ를 고정하므로
  Newton이 2차가 아닙니다.
- 평면 2D만, Boussinesq(rho, mu, beta 상수). 녹을 때의 밀도 변화, 과냉각, Marangoni 유동, 난류 모형이 없습니다.
  후퇴 Euler만(BDF2, 적응 단계 없음), 일관 질량은 제공하지 않습니다.
- 등온 경계면 근처에서 단계에 많은 Newton 반복이 필요할 수 있고(`phase_change`의 선 탐색), 반복마다 결합 계를
  인수분해합니다(비용 참고).
