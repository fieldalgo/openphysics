# 시간 조화 3D 음향–구조 연성

[English original](../../../../../packages/galerkin/vibroacoustics3d.md)

`galerkin.vibroacoustics3d`는 하나의 일치 사면체 메시에서 선형 탄성 고체와 선형 음향 유체를 결합해
복소 변위 u(m)와 음압 p(Pa)를 함께 풉니다. 복소 진폭은 galerkin 공개 규약 exp(−iωt)를 따릅니다.

`solid_region_names`에 이름을 준 영역은 고체이고 나머지 영역은 모두 유체입니다. u는 고체 사면체의 절점에,
p는 유체 사면체의 절점에 놓이며 접촉면 절점은 둘 다 가집니다. 접촉면 Γ는 고체 사면체와 유체 사면체가
함께 가진 모든 면이고, n_f는 유체에서 나가는 단위 법선입니다.

## 방정식

고체([`structural_harmonic3d`](structural_harmonic3d.md)의 연산자, Rayleigh 감쇠 α(1/s), β(s)):

[K_s(1 − iωβ) − (ω² + iωα) M_s] u − S p = f_s

유체([3D 음향](acoustics3d.md)의 연산자):

−ω² Sᵀ u + [K_f − ω² M_f − iω B_Z] p = iω L_v

접촉면 결합은 S₍(a,d),b₎ = ∫_Γ N_a (n_f)_d N_b dS입니다. 유체 압력은 고체에 견인력 p n_f를 주고,
접촉면은 ρ ∂²u/∂t² = −∇p에서 나온 ∂p/∂n_f = ω²ρ u·n_f로 유체를 움직입니다. 블록 계는 대칭이
아닙니다. 미지수마다 상쇄되지 않은 대각 |K| + ω²|M|로 척도를 맞추고, ω에 가까운 2의 거듭제곱을 압력 행에서
압력 미지수로 옮겨 두 결합 블록 S와 ω²Sᵀ의 크기를 맞춘 뒤 SuperLU로 직접 풉니다. 잔차는 척도를 맞춘 행에서 잽니다.

## API

`solve_vibroacoustic_3d(mesh, *, frequency, solid_region_names, mass_density, youngs_modulus,
poisson_ratio, speed_of_sound, prescribed_displacement=None, body_force_density=None,
traction=None, mass_proportional_damping_coefficient=None,
stiffness_proportional_damping_coefficient=None, prescribed_acoustic_pressure=None,
outward_normal_velocity=None, specific_acoustic_impedance=None)`는 `Vibroacoustic3DResult`를
돌려줍니다.

| 필드 | 모양 | 단위 |
|---|---|---|
| `frequency` | (F,) | Hz |
| `displacement` | (F, N, 3), 고체 사면체가 없는 절점은 0 | m |
| `acoustic_pressure` | (F, N), 유체 사면체가 없는 절점은 0 | Pa |
| `relative_residual` | (F,) | 1 |

N은 메시 공간의 절점 수입니다. `Mesh3D`면 꼭짓점(u와 p 모두 P1), `QuadraticMesh3D`면 꼭짓점과 모서리
중점(둘 다 P2, 직선 변)입니다.

- `frequency`: 양수 하나 또는 양수의 1D 배열(Hz). 행렬은 한 번 조립해 모든 주파수에 씁니다.
- `mass_density`(kg/m³): 스칼라 또는 모든 영역의 `{영역: 값}`. `youngs_modulus`(Pa)와 `poisson_ratio`:
  고체 영역. `speed_of_sound`(m/s): 유체 영역. 맵은 그 매질의 영역을 정확히 이름해야 합니다.
- 구조 조건(고체 절점과 면 태그): `prescribed_displacement` `{(절점, 성분): 0}`, 고체 사면체 위의 일정한
  복소 `body_force_density`(N/m³), `traction` `{태그: 복소 직교 벡터}`(Pa). 태그 없는 고체 면은 견인력이
  없습니다. 지지 없는 고체도 받습니다(유체와 관성이 붙잡음).
- 음향 조건(유체 면 태그), [3D 음향](acoustics3d.md)과 같음: `prescribed_acoustic_pressure`(Pa),
  `outward_normal_velocity`(m/s), `specific_acoustic_impedance`(Pa s/m, 0 아님). 태그 없는 유체 면은 강벽입니다.
- 조건을 받는 면 태그는 모두 한 매질의 사면체 위에만 있어야 합니다. 구조 조건은 고체 면, 음향 조건은 유체 면.

`solve_vibroacoustic_modes_3d(mesh, *, solid_region_names, mass_density, youngs_modulus,
poisson_ratio, speed_of_sound, prescribed_displacement=None, prescribed_acoustic_pressure=None,
mode_count=1)`은 다음의 감쇠 없는 연성 고유 진동수 중 가장 낮은 `mode_count`개를 돌려줍니다.

K x = ω² M x, K = [[K_s, −S], [0, K_f]], M = [[M_s, 0], [Sᵀ, M_f]]

결과는 `VibroacousticModes3DResult`입니다. `frequency`(M,) Hz 오름차순, 실수 오른쪽 고유벡터
`displacement`(N, 3, M)와 `acoustic_pressure`(N, M)(모드마다 최대 |p|가 1 Pa, 압력이 없으면 최대 |u|가
1 m), 그리고 `relative_residual`(M,)는 상쇄되지 않은 크기 ‖|K||x|‖ + ω²‖|M||x|‖에 대한 ‖Kx − ω²Mx‖입니다.
펜슬은 대칭이 아니며, 질량 대각과 같은 2의 거듭제곱 이동으로 균형을 맞추고, 가장 큰 K/M으로 나눈 뒤 0 바로 아래
이동-역 Arnoldi로 풉니다.
`prescribed_acoustic_pressure`는 0만 받습니다. 강벽과 고체로 둘러싸인 유체에는 0 Hz 모드(일정 압력과 그
정적 처짐)가 있습니다.

`ValueError`로 거부: `solid_region_names`의 모르는 이름이나 중복; 고체나 유체 사면체가 없음; 둘이 함께 가진
면이 없음; 틀린 매질이나 두 매질에 걸친 태그; 0이 아닌 지정 변위나 고체 사면체가 없는 절점의 지정 변위;
0 이하 주파수; 감쇠 없는 공진처럼 수치적으로 특이한 계("singular vibro-acoustic system"). 특이성 판정은
반올림 수준의 LU 피벗과, 손실 없는 계에서는 `structural_harmonic3d`의 역행렬 1-노름 추정을 함께 씁니다.
그 추정값의 64 eps배가 1e-4에 이르면 상대 1e-6 높은 주파수에서 모든 성분을 4 eps만큼 흔들어 한 번 더 풀고, 변위나
압력이 1e-3 넘게 달라지면 거부합니다("too close to singular"). 갇힌 유체나 자유로운 고체가 공진하는 0 Hz 근처에도
적용됩니다. 상대 잔차가 1e-8을 넘으면 거부합니다.

## 검증

V1–V6(강제 응답)과 M1–M3(연성 모드) 기준은 연성 풀이를 쓰기 전에 등록했습니다. 등록이 재료, 메시, 주파수, 문턱을 고정합니다. 알루미늄
(E = 70 GPa, ν = 0.33, ρ = 2700 kg/m³), 고분자(3 GPa, 0.35, 1200 kg/m³), 물(1000 kg/m³, 1500 m/s)을
씁니다. 오차는 꼭짓점에 대한 상대 최대 노름입니다. Linux 단일 스레드 실행 시간은 시험 파일마다 8 s 미만입니다.

| 기준 | 참조 | 문턱 | 결과 |
|---|---|---|---|
| V1 알루미늄 막대(0.5 m) + 물기둥(1 m), 0.1 m 정사각 상자, 단면 한 칸, 측면 롤러, x = 0에 견인력 1 Pa, 2000 Hz, 무반사(Z = ρc) 또는 강체 끝; nx = 48, 96 | 1D 닫힌 해(아래) | P1: e(96) ≤ 2e-2 | 충족: e_u / e_p 무반사 1.83e-3 / 1.69e-2, 강체 2.09e-3 / 1.52e-2 |
| V1, P1 | | 차수(48 → 96) ≥ 1.8 | **미충족**: 무반사 1.04 / 1.26, 강체 1.29 / 1.15 |
| V1, P2 | | e(96) ≤ 1e-4, 차수 ≥ 2.7 | **미충족**: e_p 1.46e-4, 1.40e-4; 차수 2.09 / 2.14, 1.90 / 2.12 |
| V2 0.1 < r < 0.2 m 고분자 구각과 0.5 m까지 물 구각, 대칭면이 있는 1/8, 안쪽 면 자유, 바깥 p = 1 Pa, 3400 Hz; (n, m) = (2s, 4s) | 반경 닫힌 해(아래) | P1: 차수(s 2 → 4) ≥ 1.7, e(4) ≤ 5e-2, 접선 ≤ 5e-2 | 충족: 차수 2.12 / 2.12, e_u 4.15e-2, 접선 1.16e-2; **미충족**: e_p 5.85e-2 |
| V2, P2 | | 차수(2 → 4) ≥ 1.7; s = 4에서 P1보다 작은 오차; 접선 ≤ 5e-2 | 충족: u 차수 2.17, 2.76e-3 < 4.15e-2와 5.59e-3 < 5.85e-2, 접선 1.93e-3; **미충족**: p 차수 1.53 |
| V3 독립 조립: 기울인 상자, 고체 둘, 유체 둘, 축에 맞지 않는 접촉면, Rayleigh 감쇠, 복소 하중, 임피던스·속도·압력 면, 900·2300 Hz | scikit-fem 12.0.2(BSD-3), 자체 기저와 면 법선 | ≤ 1e-9, P1·P2 | 충족: ≤ 1.9e-12 |
| V4 일률 수지: 공급(견인력, 체적력, 움직이는 면) = 흡수(임피던스) + Rayleigh 소산 | 이산 항등식 | 상대 ≤ 1e-9, V3(실수 Z)와 V1(a), P1·P2 | 충족. 유체 행의 결합 부호를 뒤집으면 불균형 2.0(판별력 있음) |
| V5 극한: 밀도 1e-9 kg/m³ 유체; 모두 붙잡은 고체 | `solve_structural_harmonic_3d`; `solve_acoustic_pressure_3d` | ≤ 1e-6; ≤ 1e-9 | 충족: 1.2e-14; 3.9e-15 |
| V6 거부, 이산 고유 진동수에서 V1(b) 계의 감쇠 없는 연성 공진 포함 | — | `ValueError` | 충족 |
| M1 연성 모드, V1 상자, x = 0에서 고정된 막대, 강체 기둥 끝; nx = 24, 48, 96 | M k_P cos(k_P L_s) k sin(k L_f) + cos(k L_f) ω²ρ sin(k_P L_s)의 근: 741.558286, 1480.100982, 2206.456604, 2852.147429, 3226.041647 Hz | P1: 최대 오차(nx 96) ≤ 5e-3, 차수(48 → 96) ≥ 1.8; P2: ≤ 1e-4, 차수(24 → 48) ≥ 3.5 | 충족: P1 8.1e-4, 차수 2.01; P2 3.7e-7, 차수 4.06 |
| M2 V3 형상의 연성 모드, 강벽, 고체 지지, 가장 낮은 여섯 | scikit-fem 펜슬(균형)의 조밀 고유값 풀이 | 상대 ≤ 1e-8 | 0이 아닌 다섯 모드 충족: ≤ 3.3e-11(P1, P2). 첫 모드는 0 Hz이며 비교 방법이 등록되지 않아, 첫 실행 뒤 두 값 모두 가장 큰 값의 1e-6 미만으로 정함(사후 해석) |
| M3 돌려준 모든 쌍의 잔차(M1, M2) | — | ≤ 1e-8 | 충족 |

**V1 참조.** M = λ + 2μ, k_P = ω/√(M/ρ_s), k = ω/c일 때 막대는 u = A cos k_P x + B sin k_P x, 기둥은
p = C e^{ik(x−L_s)} + D e^{−ik(x−L_s)}이고, M u′(0) = −1 Pa, M u′(L_s) = −p(L_s), p′(L_s) = ω²ρ u(L_s),
끝에서 p′ = 0(강체) 또는 D = 0(무반사)입니다. 모든 고체 절점의 측면 롤러가 3D 해를 정확히 1D로 만듭니다.

**V2 참조.** 구대칭 변위 u = u_r(r) e_r에서 Navier 방정식은 d/dr[(1/r²) d(r² u_r)/dr] + k_P² u_r = 0이 되고,
구 Bessel 함수 u_r = A j₁(k_P r) + B y₁(k_P r)가 해이며 σ_rr = M u_r′ + 2λ u_r/r입니다(탄성 구의 반경 진동;
예: K. F. Graff, *Wave Motion in Elastic Solids*, 1975, 구의 반경 운동). Helmholtz 방정식의 반경 압력장은
p = C j₀(kr) + D y₀(kr)입니다. 네 조건은 σ_rr(0.1) = 0, σ_rr(0.2) = −p(0.2), p′(0.2) = ω²ρ u_r(0.2),
p(0.5) = 1 Pa입니다. 형상, 하중, 지지가 구대칭이므로 해는 반경 방향이고, 1/8의 대칭면은 고체에 롤러, 유체에
강벽입니다. 3400 Hz는 2800 Hz와 4350 Hz 근처 공진 사이에 있습니다(max |p| = 1.79 Pa). 강벽 해와는 최대
노름으로 153 % 다르므로 유체만이 아니라 연성이 시험됩니다.

**미충족 기준.** 등록 기준은 바꾸지 않았습니다. 시험은 이 값을 재고 보고하며 단언하지 않습니다.

- V1의 차수. 결과 뒤, 같은 단면 한 칸 상자에서 `solve_acoustic_pressure_3d`만 풀어도 같은 1차 수렴이
  나왔습니다(nx = 32, 64, 128에서 3.99e-2, 1.68e-2, 7.75e-3). [3D 음향](acoustics3d.md)이 자기 관에서 이미
  진단한 단면 오차이므로 연성이 원인이 아닙니다. **사후(post hoc)** 로 단면 n칸, 길이 15n칸(P1 n = 2, 4, 8;
  P2 n = 1, 2, 4)이면 마지막 차수가 P1 1.70 / 1.87(무반사), 1.89 / 1.84(강체), P2 2.96 / 2.96, 3.45 / 2.90입니다.
  이것으로 V1이 통과가 되지는 않습니다.
- V2의 P1 압력 오차(5.85e-2, 문턱 5e-2)와 P2 압력 차수(1.53). 곡면 접촉면에서 직선 면이 두 요소의 차수를
  묶습니다.
- V2의 P2 s = 4 풀이는 단일 스레드로 6.4분이 걸려 `OPENPHYSICS_VIBROACOUSTICS3D_FULL=1`일 때만 돕니다(등록이
  이름한 단계). 기본으로는 같은 문턱으로 P2 s = 1 → 2 쌍을 돕니다(차수 2.67 / 2.10).

**부품의 크기(사후, 2026-12-23).** 같은 재료의 같은 문제를 2⁻³⁰–2¹⁰배(약 1 nm–1 km)로 풀면 1e-9 안에서 같아야 하며,
V1(b)의 강제 응답과 M1의 모드에서 같습니다. 이 확인 전에는 결합 블록의 크기가 ω²배 달랐습니다. 강제 응답 풀이는
시도한 문제를 약 30 µm 이하에서 모두, 1 mm에서 일부를 공진이라며 거부했고, 모드 풀이는 1 µm에서 4e-4 어긋난 변위를
돌려줬습니다. 시험의 크기에서 이 변경으로 강제 응답은 최대 1.8e-10 바뀌었습니다.

| 시험 크기에서 답의 변화 | 문턱 | 결과 |
|---|---|---|
| 강제 응답 | 상대 ≤ 1e-9 | 충족: 1.8e-10 |
| 0이 아닌 모드 | 상대 ≤ 1e-9 | **등록, 미충족**: 2.6e-9. 원인은 이전 답의 오차입니다. 40자리로 다듬은 고유쌍과 비교하면 이전 모드는 최대 3.1e-9, 지금 모드는 5.4e-12 어긋납니다 |

**공진 근처(사후, 2026-12-23).** V6의 막대를 같은 이산 계에서 50자리(mpmath)로 풀었습니다. V6이 쓰는 주파수는
2286.6137047899983 Hz의 공진에서 상대 8.8e-11 떨어져 있습니다. 전과 같이 거부합니다.
- 24칸과 48칸에서, 공진에서 1e-15–1e-3 떨어진 곳에서 받아들인 답은 모두 1.6e-7 안에서 맞습니다(전에는 1.6e-6). 약
  1e-9부터 거부합니다(전에는 3e-8).
- 균형만 맞추고 두 번째 풀이가 없었다면, 공진에서 5e-13 안쪽의 답을 최대 2.1e-3 틀린 채 받아들였을 것입니다. 그래서
  두 번째 풀이를 더했습니다.
- **0 Hz 근처에서 바뀐 동작.** 이전 코드는 1.5 m 막대의 1e-4 Hz 변위를 120 % 틀리게 돌려줬습니다. 이제 거부합니다.
  받침 없는 막대의 0.01 Hz도 거부하는데, 그 답은 1.9e-4 안에서 맞았습니다. 틀릴 수 있는 답보다 거부가 낫다고
  보았습니다. 0.02 Hz는 풉니다(5.3e-5 안에서 맞음). 오류 문구는 두 원인, 곧 공진과 0 Hz 근처의 강성 없는 운동을 함께
  말하고, 할 일을 적습니다: 주파수를 바꾸거나 올리기, 고체에 받침을 주기, 유체 면에 압력이나 임피던스를 주기. 이
  막대의 변위는 0 Hz로 가도 F/(ω²m)처럼 커지지 않습니다. 갇힌 유체가 붙잡기 때문이며, 1 Pa에 4.5e-10 m로 일정합니다.
- 확인은 64 eps ‖A⁻¹‖₁ = 1e-4에서 시작합니다. 그 바로 아래인 3e-4 Hz의 변위는 여전히 6.5e-2 틀린 채 돌려줍니다(전과
  같음). 0.01 Hz의 오차는 3.0e-5(24칸)와 5.1e-4(96칸)입니다.

시험: `tests/galerkin/test_vibroacoustics3d_rod.py`(V1, V1(a)의 V4와 부호 시험, V6),
`test_vibroacoustics3d_sphere.py`(V2), `test_crosscheck_skfem_vibroacoustics3d.py`(V3, V4),
`test_vibroacoustics3d_limits.py`(V5), `test_vibroacoustics3d_modes.py`(M1–M3); 메시와 닫힌 해는 `tests/galerkin/vibroacoustics3d_cases.py`.

## 한계

접촉면은 일치해야 합니다(두 매질이 접촉면 절점을 공유). 형상은 직선 변입니다. 진동체 주위 완전 정합층,
평균 유동, 예응력, 쉘·판 구조는 없습니다. 견인력은 태그마다 일정해야 합니다.
