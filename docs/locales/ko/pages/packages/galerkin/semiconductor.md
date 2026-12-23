# 2D 반도체 drift–diffusion(정상)

[English](../../../../../packages/galerkin/semiconductor.md) | **한국어**

`galerkin.semiconductor`는 반도체 소자의 정상 drift–diffusion 방정식을 SI 단위, 깊이 1 m당으로 conforming P1 삼각형
위에서 풉니다. 정전 전위의 Poisson 방정식과 전자·정공 연속식, box 방법 위의 Scharfetter–Gummel 흐름, SRH와 Auger
재결합, ohmic 접촉, 절연된 옆면, 절연체 위 게이트를 다룹니다.

```python
from galerkin.semiconductor import solve_drift_diffusion
```

## 한계

모든 곳에서 Boltzmann 통계를 가정합니다. 축퇴된 물질, 즉 실리콘에서 대략 1e25 m^-3 근처와 그 위에서는 맞지
않습니다. 해석기에는 상태 밀도 입력이 없어서 이를 검사할 수 없습니다. 도핑과 운반자 밀도를 그 범위 아래로 두십시오.
다른 한계는 다음과 같습니다.

- **작은 전류.** 접촉 전류는 큰 다수 운반자 흐름의 차입니다. 역방향 누설처럼 `e mu V_T N / h`보다 훨씬 작으면
  반올림에 묶입니다. 1e23 m^-3인 2 um 다이오드의 -2 V 전류는 메시에 따라 약 1e-3만큼 흩어지고, 2D 다이오드의
  -1 V 누설 3.7e-9 A/m는 두 바이어스 경로 사이에서 3e-15 A/m 움직입니다. 결과마다 각 접촉 전류의 반올림 크기
  (`solver["current_rounding_scale_per_depth"]`)를 함께 보고합니다.
- **강한 반전은 수렴하지 않습니다.** MOS 커패시터(1e23 m^-3, 산화막 10 nm)에서 표면이 강하게 반전되면 Newton이
  수렴하지 않습니다. 메시와 산화막에 따라 게이트 바이어스 0.6–1.3 V 사이이고, 메시가 고울수록 더 일찍 실패합니다.
  이때 `DriftDiffusionConvergenceError`가 납니다(아래). 축적, 공핍, 약한 반전은 수렴합니다.
- **메시.** box 방법에는 Delaunay 메시가 필요합니다. galerkin의 구조 사각형 메시는 됩니다. meshine 메시는 최종
  메시에 Delaunay가 아닌 변이 몇 개 남아 있어 지금은 거부되며, 오류가 그 변을 밝힙니다.
- **Gummel**은 전류가 크면 느리게 수렴합니다. 10 um 저항에서 1 V이면 500회 안에 허용오차에 닿지 않습니다.
  기본값은 Newton입니다.

다루지 않는 것: Fermi–Dirac 통계, 불완전 이온화, 전기장에 따른 이동도와 속도 포화, 밴드갭 축소, 이종 접합,
Schottky 접촉, 계면 트랩과 고정 산화막 전하, 터널링, 충돌 이온화, 광 생성, 과도 응답과 소신호 AC, 자기 가열,
축대칭과 3D 소자, JAX와 PyTorch 미분. 물질값은 싣지 않습니다. 모든 수는 입력입니다.

## 방정식

`V_T = k T / e`, `N = N_D - N_A`(절연체에서 0)일 때:

    -div(eps0 eps_r grad psi) = e (p - n + N)
    div J_n =  e R,   J_n = e mu_n (n E + V_T grad n)
    div J_p = -e R,   J_p = e mu_p (p E - V_T grad p),   E = -grad psi
    R = (n p - ni^2) / (tau_p (n + ni) + tau_n (p + ni)) + (C_n n + C_p p)(n p - ni^2)

SRH 트랩은 진성 준위에 있습니다(`n1 = p1 = ni`). 출력에는 준페르미 전위 `phi_n = psi - V_T ln(n/ni)`와
`phi_p = psi + V_T ln(p/ni)`도 있습니다.

## 이산화

- **Box 방법.** 요소와 그 변 `ij`의 결합 계수는 `cot(theta_k)/2`이고, `theta_k`는 마주 보는 각입니다. 변을 공유하는
  요소들에 걸쳐 더하면 쌍대 Voronoi 변 길이를 변 길이로 나눈 값입니다. 절점의 box는 요소로 잘린 Voronoi 셀로, 각
  요소에서 `(h_ij^2 cot theta_k + h_ik^2 cot theta_j)/8`을 받습니다.
- **흐름.** 각 변을 따라 Scharfetter–Gummel을 쓰며, `B(x) = x/(exp(x) - 1)`, `Delta = (psi_j - psi_i)/V_T`입니다:
  `J_n,ij = e mu_n V_T/h_ij [n_j B(Delta) - n_i B(-Delta)]`,
  `J_p,ij = e mu_p V_T/h_ij [p_i B(Delta) - p_j B(-Delta)]`.
  변의 이동도는 그 반도체 요소들의 결합 계수 가중 평균입니다.
- **물질.** 운반자는 반도체 요소만 쓰고, Poisson은 모든 요소를 각자의 유전율로 씁니다. 도핑은 box 부피로
  들어가며, 영역 표나 절점에서 계산하는 callable로 줍니다.
- **Delaunay가 아닌 메시는 거부합니다.** 더한 결합 계수가 음수이면 M-행렬 성질이 깨져 이산 운반자 밀도가 음수가 될
  수 있습니다. 모든 요소나 반도체 요소만의 결합 계수가 가장 큰 값의 `-1e-12`배보다 작거나, box 부피가 양수가
  아니면 ValueError를 내고, 그런 변의 수와 가장 나쁜 변을 밝힙니다. 경계나 영역 경계의 변은 둔각을 마주하면 안
  됩니다.
- **절연체 절점.** 반도체 요소에 닿지 않는 절점에는 운반자가 없습니다. 그곳의 `n`, `p`, 준페르미 전위, `R`은
  NaN이고 `semiconductor_nodes`는 False입니다. 반도체–절연체 경계의 절점은 반도체에 속하며, 반도체 요소에서 온
  부피를 가집니다.

## 접촉과 풀이

- **Ohmic 접촉**은 전하 중성과 평형을 유지합니다: `n p = ni^2`, `n - p = N`, `psi = V + V_T asinh(N/(2 ni))`.
- **게이트**는 절연체 절점에 놓이고 `psi = V_g - phi`를 유지합니다. 여기서 `phi`는 게이트 일함수에서 반도체의 진성
  준위를 뺀 값(q로 나눔)이고, `psi`는 진성 준위에서 재므로 평탄 대역은 `V_g = phi + psi_bulk`,
  `psi_bulk = (kT/q) asinh((N_D - N_A)/(2 ni))`에 있습니다. 교과서의 `phi_ms`(평탄 대역이 `V_g = phi_ms`)와 다르며,
  그것에서 `phi = phi_ms - psi_bulk`입니다. 300 K, 1e17 cm^-3 p 몸체에서 `psi_bulk`는 -0.417 V입니다.
- **다른 경계**는 모두 절연됩니다.
- **전류.** 접촉 전류는 접촉 절점에서 조립한 운반자 잔차에서 얻습니다. 통상 전류가 소자로 들어가면 양수이고,
  게이트에는 전류가 없습니다. 그 합은 반올림 수준으로 0입니다.
- **바이어스 램프.** 평형(모든 접촉 0 V)에서 시작합니다. 그다음 모든 접촉을 한 매개변수에 대해 선형으로 함께
  움직여 요청한 각 바이어스 점에 갑니다. 한 단계에 어떤 접촉도 `bias_step`(기본 0.05 V)보다 많이 움직이지
  않습니다. 수렴하지 않은 단계는 최대 8번 반으로 줄이고, 그다음 `DriftDiffusionConvergenceError`가 바이어스 점,
  전압, 가장 작은 단계, 가장 큰 잔차(그 식과 절점)를 밝힙니다.
- **Newton**(기본)은 스케일한 `(psi/V_T, n/C0, p/C0)`, `C0 = max(ni, max |N|)`에서 작동합니다. 전위 갱신은 `V_T`
  하나를 넘으면 로그로 감쇠하고, 운반자 갱신은 양수가 될 때까지 반으로 줄입니다. 선형 풀이는 행 평형과 함께
  `dn/n`, `dp/p`를 돌려줍니다.
- **Gummel**은 준페르미 전위를 고정한 비선형 Poisson과 두 선형 연속식 풀이를 번갈아 합니다.
- **수렴.** 스케일한 갱신이 모두 1e-10 이하이거나 반올림 바닥에 닿으면 단계가 수렴합니다. 바닥에는 세 가지가 모두
  필요합니다: 갱신이 모두 1e-7 이하일 것, 갱신마다 1e-10 이하이거나 지금까지의 최솟값이 최근 5회 동안 절반으로 줄지
  않았을 것, 모든 절점의 잔차가 그 항 크기 합의 100 eps 안일 것. 결과는 어느 쪽인지(`solver["rounding_floor"]`)와 가장 큰 잔차 비를 보고합니다.

## 입력

| 인수 | 뜻 |
|---|---|
| `mesh` | m 단위 galerkin `Mesh`, Delaunay; 표나 절연체를 쓰면 영역 이름 필요 |
| `relative_permittivity` | 스칼라 또는 모든 영역의 표 |
| `temperature` | K, 스칼라 |
| `intrinsic_carrier_concentration` | m^-3; 스칼라 또는 반도체 표(절점을 공유하는 영역은 같아야 함) |
| `electron_mobility`, `hole_mobility` | m^2/(V s); 스칼라 또는 반도체 표 |
| `donor_concentration`, `acceptor_concentration` | m^-3; 스칼라, 표, 또는 절점에서 계산하는 callable `(x, y) -> values`; None은 0 |
| `electron_lifetime`, `hole_lifetime` | s; 둘 다 주거나 둘 다 생략; 표는 영역을 뺄 수 있음(그곳은 SRH 없음) |
| `electron_auger_coefficient`, `hole_auger_coefficient` | m^6/s; None은 0 |
| `insulator_regions` | Poisson만 푸는 영역 이름 |
| `ohmic_contacts`, `gate_contacts` | `{경계 절점 tag: 전압 또는 전압 시퀀스}`; 시퀀스 길이는 하나 |
| `work_function_difference` | `{게이트 tag: phi}` V, 진성 준위에서 잰 게이트 일함수(접촉 참조) |
| `method`, `bias_step` | `"newton"` 또는 `"gummel"`; V |

이름 있는 오류로 거부하는 것: Delaunay가 아닌 메시; ohmic 접촉 없음; 모르는 tag; 반도체 밖의 ohmic 접촉이나
반도체 위의 게이트; 절점을 공유하는 접촉; 절연체 없는 게이트; 길이가 다른 바이어스 시퀀스; 0 이하의 온도, ni,
이동도, 수명, 유전율; 음수 도핑이나 Auger 계수; 영역이 빠진 표; 공유 절점에서 다른 `ni`; 텍스트, live(JAX/PyTorch)
값(TypeError).

## 결과

`solve_drift_diffusion`은 `DriftDiffusionSweep`을 돌려줍니다: `.equilibrium`과 바이어스 점마다
`DriftDiffusionResult` 하나(인덱스와 반복 가능).

| 필드 | 단위 | 뜻 |
|---|---|---|
| `electrode_potential` | V | 이 점에서 모든 접촉의 전압 |
| `electric_potential` | V | 절점에서 |
| `electron_concentration`, `hole_concentration` | 1/m^3 | 절점에서, 절연체 절점은 NaN |
| `electron_quasi_fermi_potential`, `hole_quasi_fermi_potential` | V | 절점에서 |
| `recombination_rate` | 1/(m^3 s) | 절점에서 box 평균 |
| `semiconductor_nodes` | — | bool 마스크 |
| `inward_electron_current_per_depth`, `inward_hole_current_per_depth`, `inward_current_per_depth` | A/m | 접촉마다; 양수는 소자로 들어감 |
| `current_imbalance_per_depth` | A/m | 접촉에 걸친 합 |
| `solver` | — | 반복 수, 갱신 노름, `rounding_floor`, 잔차 비, 전류 반올림 크기, `e integral(R)` |

## 검증

관문 G1–G14와 주입 J1–J6은 코드보다 먼저 등록했습니다. 수정 1(코드 전)은 G3의 `ni`와 G4의 반올림 한계를 정했고,
수정 2(A8, 반올림 바닥, *사후*)는 바닥 규칙과 그 증거 E1–E4를 더했고, 수정 2.1(*사후*)은 그 평탄 판정을 지금까지의 최솟값으로 정했습니다. Linux 컨테이너, BLAS 스레드 하나;
시험은 `tests/galerkin/test_semiconductor.py`, `test_semiconductor_bvp.py`, `test_crosscheck_devsim_diode.py`에
있습니다. 물질 수치는 시험 입력입니다.

| Id | 경우 | 기준 | 측정 |
|---|---|---|---|
| G1 | 평형의 급격한 pn 띠, `N_A = N_D` = 1e22, 1e24, 1e16(= ni) m^-3, Newton과 Gummel | `n p/ni^2 - 1` ≤ 1e-9; 내장 전위 1e-12 V 안; 전류 ≤ 1e-10 I_s | 최대 1.9e-13; 정확; 최대 4.8e-14 I_s: 충족 |
| G2 | 공핍 폭, `N_A = N_D` = 1e23, 역방향 0, 1, 5, 20 V, 2 V_T 항이 있는 공핍 근사와 비교 | ≤ 1e-3 | 2.1e-4, 9.0e-5, 2.8e-5, 7.8e-6(h = 5 nm; 2차): 충족 |
| G3 | 긴 다이오드의 이상 다이오드 법칙, ni = 1e18, 0.10–0.30 V, ln I 맞춤 | I_0 1e-2 안; `|m - 1|` ≤ 5e-3 | -1.6e-3; 1.4e-4: 충족 |
| G4 | 모든 점의 전류 보존 | `|sum I|` ≤ 1e-12 max I + 64 eps(항 크기 합) | 최대 한계의 0.13: 충족 |
| G5 | 0 바이어스에서 0 전류, 위쪽에 부분 접촉이 있는 2D 다이오드 | ≤ 1e-10 I_s | 구조 메시에서 1.2e-15 I_s: 충족. **meshine 메시: 등록, 미충족(메시가 Delaunay가 아니라 거부됨, 올바른 동작)** |
| G6 | 저항 한계, 균일 n 막대, 0.01, 1, 10 V | 1e-10 안 | Newton 9.9e-15, 2.2e-16, 4.4e-16: 충족; Gummel 0.01 V에서 1.4e-12: 충족. **Gummel 1, 10 V: 등록, 미충족(500회 안에 수렴하지 않음). meshine 메시: 등록, 미충족(거부됨)** |
| G7 | 관찰 차수, 매끈한 주입의 2D 다이오드, h에서 h/8, 0.4 V와 -2 V | ≥ 1.8 | 전류 2.05와 3.09, 전위 2.01과 2.03: 충족 |
| G8 | 같은 1D 방정식의 scipy `solve_bvp`(tol 1e-8), 긴 다이오드(입력은 사후 선택) | 전류 ≤ 1e-3, psi ≤ 1e-4 V, 둘 다 감소 | 0.3 V: 1.9e-5와 2.4e-6 V, h^2로 감소: 충족. **-2, 0, 0.6 V: 등록, 미충족(solve_bvp가 tol 1e-8에 닿지 않음: 잔차 1.5e-6, 7.8e-4, 0.96); 그 해와의 차는 그래도 h^2로 감소(-2 V에서 전류 7.1e-6, 0.6 V에서 2.1e-5)** |
| G9 | 같은 절점의 저장된 DEVSIM 2.13.1 값(아래) | 전류 ≤ 1e-6, psi ≤ 1e-6 V | 1.1e-7(-2 V), 4.6e-11, 1.3e-13; 1.2e-15 V: 충족 |
| G10 | MOS 커패시터, 산화막 10 nm, eps_ox 3.9와 11.7, phi_ms 0과 -0.9 V, Poisson–Boltzmann 첫 적분과 비교; SRH 수명은 사후에 더함 | 가장 고운 메시에서 ≤ 1e-3 V, 감소 | 축적, 공핍, 약한 반전: 2.2e-7–9.6e-4 V, h^2로 감소: 충족. **eps_ox 11.7, -1 V: 1.6e-3 V, 등록, 미충족. 강한 반전(게이트 1, 2 V; phi_ms -0.9 V이면 0.5 V부터): 등록, 미충족(수렴하지 않음)**. A8과 2.1에서(사후): eps_ox 3.9, 1 V는 0 V에서 램프하면 2.2e-3, 6.0e-4, 1.5e-4 V로 수렴하지만(가장 고운 메시는 바닥 규칙으로), -1, 0, 0.5 V를 거쳐 램프하면 가장 고운 메시가 0.98 V에서 실패(가장 큰 잔차 129 eps); 2 V는 여전히 0.98–1.27 V부터 실패 |
| G11 | 거부 | 이름 있는 오류 | 28경우: 충족 |
| G12 | OpenBLAS Haswell, SkylakeX(그리고 Sandybridge) 커널 | G1–G9 시험 통과 | 각 38개 시험: 충족. macOS와 Windows: Platform tests 실행으로 |
| G14 | 바이어스 단계 0.05 대 0.0125 V | 모든 전류 1e-8, psi 1e-8 V_T | 0.3, 0.5 V: 최대 1.9e-9, psi 1.6e-15 V_T: 충족. **-1 V 누설: 7.7e-7, 등록, 미충족(차이 2.9e-15 A/m, 그 반올림 크기의 7000분의 1)** |
| J1–J6 | 주입 | 각각 자기 기준을 실패 | J1 중심 차분: G9 실패(1.4e-1); J2 Einstein × 1.01: G1 실패; J3 정공 재결합 뺌: G4 실패; J4 로그 접촉 전위: G1 실패; J5 Delaunay 검사 끔: G11 실패. **J6 무게중심 부피: G9 통과(7.1e-7), 등록, 미충족**; A3 부피 검사가 잡음(사후) |
| E1–E4 | A8 증거(사후), 수정 2.1과 함께 | E1 1e-9 V, 1e-8, 공통 +10 V 이동 1e-8; E2 1e-6; E3 잔차로 거부; E4 1e-9 | E1, E3, E4: 충족. 1.3 V의 E2: 전하 1.7e-12, 표면 전위 1.3e-12 V: 충족. **2.0 V의 E2: 등록, 미충족(수렴하지 않음)** |

**원인과 다음 단계.**
- 강한 반전(G10, 2 V의 E2): 모든 잔차가 반올림 수준인데 갱신이 V_T의 2e-7–3e-6에서 멈추고, 메시가 고울수록 더 일찍
  실패합니다. Newton 열을 n, p로 스케일하거나 준페르미 갱신을 풀어도 없어지지 않습니다. 다음 단계는 전체를 준페르미
  전위로 푸는 정식화입니다.
- 작은 전류(-1 V의 G14, -2 V의 흩어짐): 접촉 잔차에서 얻는 접촉 전류는 다수 운반자 흐름이 상쇄되므로, 그 정밀도는
  보고한 반올림 크기입니다. 다음 단계는 소자 전체에 걸친 가중 잔차 전류입니다.
- meshine 메시(G5, G6): meshine의 최종 메시에 Delaunay가 아닌 변이 남습니다. 고칠 곳은 meshine입니다.
- 큰 전류의 Gummel(G6): 분리 반복이 느리게 수렴합니다. 기본값은 Newton입니다.
- G8: solve_bvp의 collocation은 -2, 0, 0.6 V에서 tol 1e-8에 닿지 않습니다. 준페르미 형태(접촉에 닿는 소수 운반자가
  그곳 `ln p`에 얇은 층을 만듦)와 Slotboom 변수 모두 그렇습니다. 다음 단계는 자기 오차 추정이 있는 경사 1D 유한 체적
  기준입니다.
- J6: 저장된 띠에서는 무게중심 부피와 Voronoi 부피가 줄마다만 달라, 아래 줄의 전위와 전류가 7.1e-7만큼 움직입니다.
  층마다 간격 비가 1.5인 띠라면 차이가 드러납니다.
- eps_ox 11.7, -1 V의 G10: 강한 축적은 계면에 더 고운 셀이 필요합니다. 오차는 h^2로 줄어듭니다
  (1.2e-2, 4.8e-3, 1.6e-3 V).

**참조 도구.**
- scipy의 `solve_bvp`는 G8 시험에서 직접 실행합니다.
- DEVSIM 2.13.1(Apache-2.0; 휠에 LGPL-2.1인 AMD와 UMFPACK이 들어 있음)은 자기 환경에서 한 번 실행했습니다.
  설치는 생성기 옆의 해시 고정 요구사항으로 했고, 생성기는 `tests/galerkin/reference_values/devsim/`에 있습니다.
  상수는 `scipy.constants`로 맞췄고, BLAS와 LAPACK은 scipy-openblas32 0.3.34.481.7을 썼습니다. 수치만 저장합니다.
  같은 이산화 비교입니다: 직각삼각형 한 줄은 DEVSIM의 1D box 방법과 같은 box 방식입니다.
