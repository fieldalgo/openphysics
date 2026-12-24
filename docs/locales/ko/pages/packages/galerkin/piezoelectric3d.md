# 3D 압전

[English](../../../../../packages/galerkin/piezoelectric3d.md) | **한국어**

`galerkin.piezoelectric3d`는 3D 선형 정적 압전을 SI 단위로 P1(네 절점) 또는 P2(열 절점) 사면체에서
풉니다. 변위와 전위는 같은 차수를 씁니다. 평면 변형률 솔버 [`galerkin.piezoelectric`](piezoelectric.md)의
3D 짝이며, 경계와 전극 계약을 그대로 따릅니다.

```text
-div sigma = f,     div D = rho,
sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi
```

구성 법칙은 e 꼴이고 Voigt 순서는 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy, 전단은 공학
전단 변형률(`S4 = 2 eps_yz`)입니다. 상수는 **메시 축에서** 받으며 완전 이방성입니다. 대칭 부류를
가정하지 않습니다. `+z`로 분극한 세라믹은 흔한 6mm 상수를 그대로 쓰고, 결정이나 다른 방향으로 분극한
세라믹은 회전한 텐서로 줍니다.

```python
from galerkin.piezoelectric3d import (solve_piezoelectric_3d, solve_piezoelectric_harmonic_3d,
                                      solve_piezoelectric_modes_3d)
```

세 풀이가 아래 입력을 함께 씁니다: 정적 `solve_piezoelectric_3d`, 고유 진동수 `solve_piezoelectric_modes_3d`,
조화 응답 `solve_piezoelectric_harmonic_3d`([모드와 조화 응답](#모드와-조화-응답)).

## 입력

| 인수 | 뜻 |
|---|---|
| `mesh` | `tagged_faces`가 있는 연결된 `galerkin.Mesh3D`, 미터 단위 |
| `elasticity_tensor` | `c^E`, Voigt `(6, 6)`, Pa. 상수 또는 정확한 영역 표. 대칭 양정치. |
| `piezoelectric_stress_coefficient` | `e`, Voigt `(3, 6)`, C/m². 상수 또는 영역 표. |
| `relative_permittivity` | `eps^S / eps0`, `(3, 3)` 또는 등방 스칼라. 상수 또는 영역 표. 대칭 양정치. |
| `electrodes` | `{이름: (where, volts)}`. `where`는 면 태그, 태그 목록, 또는 절점 번호입니다(`element_order=2`이면 두 절점 사이 메시 변의 중점이 함께 들어갑니다. 번호에 변 절점, 곧 `QuadraticMesh3D(mesh)`에서처럼 `mesh.num_nodes`부터의 번호가 있으면 준 절점만 씁니다). `volts`는 실수 스칼라(지정 전위) 또는 `None`: 부유 전극으로, 모든 자유도가 하나의 미지 전위를 나누고 총 전하는 0입니다(개방). 전극끼리 절점을 나눌 수 없습니다. |
| `prescribed_displacement` | `{면 태그 또는 절점 번호: (u_x, u_y, u_z)}`, m. 성분을 `None`으로 두면 자유(롤러), 또는 콜백 `(x, y, z) -> (..., 3)`. 절점 번호는 그 절점 하나만 잡습니다(점 지지. `element_order=2`이면 변 절점도 됨). 지지가 강체 모드 여섯 개를 모두 없애야 합니다. |
| `prescribed_electric_potential` | `{태그: V 또는 콜백 (x, y, z) -> (...)}`: 균일하지 않아도 되는 전위(전하는 보고하지 않음). 전극과 절점을 나눌 수 없습니다. |
| `traction` | `{태그: (3,) Pa 또는 콜백 (x, y, z) -> (..., 3)}`, 바깥 법선 `n`에 대해 `sigma n`. |
| `surface_charge_density` | 전극이나 지정 전위가 아닌 면에 `{태그: C/m² 또는 콜백}`(`-D . n`, `n`은 바깥 법선). |
| `body_force_density` | `f`, N/m³: 상수 3-벡터 또는 콜백. |
| `free_charge_density` | `rho`, C/m³: 상수 또는 콜백. |
| `element_order` | `1` 또는 `2`, 변위와 전위에 같이. |

어느 사상에도 없는 면은 견인력이 없고 법선 `D`가 0입니다. 전위를 고정하려면 전압이 있는 전극이나 지정
전위가 필요합니다. 부유 전극은 전위를 고정하지 않습니다.

## 결과

`Piezoelectric3DResult`(고정, 배열은 읽기 전용, `.units`가 양마다 단위를 줍니다):

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `element_order` | int | 1 또는 2 |
| `dof_coordinates` | `(D, 3)` | m: 메시 절점, 이어서(P2) `galerkin.QuadraticMesh3D` 순서의 변 중점 |
| `displacement` | `(D, 3)` | 자유도 위치의 m |
| `electric_potential` | `(D,)` | 같은 위치의 V |
| `strain` | `(T, 6)` | Voigt `(xx, yy, zz, yz, xz, xy)`, 공학 전단 |
| `stress` | `(T, 6)` | Pa, 같은 순서 |
| `electric_field` | `(T, 3)` | V/m |
| `electric_flux_density` | `(T, 3)` | `D`, C/m² |
| `charge` | dict | `{전극: C}`, 전극마다의 자유 전하(일관 반력). 부유 전극은 반올림 오차 안에서 0 |
| `electrode_potential` | dict | `{전극: V}`, 부유 전극의 풀린 전위 포함 |
| `reaction_force` | `(D, 3)` | 지정 변위 성분의 N, 그 밖은 0 |
| `stored_energy` | float | `1/2 int (sigma:S + D.E)`, J |

요소 장은 P1 사면체에서 상수이고 P2에서는 부피 평균(무게중심 값)입니다. 그래서 P2에서 저장 에너지는
요소 장의 `1/2 V (sigma.S + D.E)` 합이 아닙니다. 자유도 값에서 적분하세요.

## 모드와 조화 응답

`solve_piezoelectric_modes_3d(mesh, *, <재료>, mass_density, electrodes, prescribed_displacement=None,
mode_count=1, element_order=1)`는 감쇠 없는 고유 진동수 중 가장 낮은 `mode_count`개를 돌려줍니다. `0` V
전극은 단락, `volts=None` 전극은 개방(부유)입니다. 다른 전압과 `prescribed_electric_potential`은 거절합니다.
지지는 선택이며 0으로 잡습니다. 움직일 수 있는 물체는 0 Hz 근처에 강체 모드가 나옵니다. 전위는 정확히
응축해 `K* = K + G M^-1 G^T`로 만들고, `K* x = omega² M_u x`(`M_u`는 일관 질량, `mass_density`는 kg/m³,
스칼라 또는 영역 표)를 자유 변위 성분 600개 이하에서는 밀집 행렬로, 그 위에서는 shift-invert Lanczos로
풉니다. 전극을 단락하면 공진 `f_r`, 구동 전극을 열면 반공진 `f_a`가 나옵니다.

`PiezoelectricModes3DResult`: `frequency` `(K,)` Hz 오름차순; `mass_normalized_displacement` `(K, D, 3)`,
`1/kg^(1/2)`(`u^T M_u u = 1`); 같은 배율의 `mass_normalized_electric_potential` `(K, D)`와
`electrode_potential` `{전극: (K,)}`; `relative_residual` `(K,)`,
`|K x + G phi - lambda M x| / (|K x| + (|lambda| + k) |M x|)`, `k = max diag K / max diag M`.

`solve_piezoelectric_harmonic_3d(mesh, *, <재료>, mass_density, frequency, <정적 경계 입력>,
element_order=1)`는 Hz 단위의 비어 있지 않은 1D 진동수 열마다 `[[K - omega² M_u, G], [G^T, -M]]`를 풉니다.
하중과 전압은 `exp(-i omega t)`와 같은 위상의 실수 진폭입니다. 0 Hz보다 크면 지지는 선택입니다. 손실이 없으면
감쇠 없는 공진에서 계가 특이해지므로 거절합니다.

`PiezoelectricHarmonic3DResult`: `frequency` `(F,)`; 복소 `displacement` `(F, D, 3)` m,
`electric_potential` `(F, D)` V, `reaction_force` `(F, D, 3)` N; `charge` `{전극: (F,)}` C,
`electrode_potential` `{전극: (F,)}` V, `electrode_current` `{전극: (F,)}` A(`-i omega charge`, 전극으로
들어가는 전류). 구동 전극의 어드미턴스는 `electrode_current / V`입니다. 손실 없는 재료에서는 페이저가
실수입니다.

**재료 손실.** 키워드 인자 둘이 주파수와 무관한 손실을 더합니다. 각각 스칼라 또는 영역 표이고, 값은 `[0, 1]`,
기본값은 `None`입니다.

- `mechanical_loss_factor` `eta`: `c^E (1 - i eta)`. 기계 품질 계수 `Q_m`의 역수입니다.
- `loss_tangent` `tan delta`: `eps^S (1 + i tan delta)`.

`exp(-i omega t)`에서 수동 손실의 부호입니다. 압전 계수 `e`는 실수로 둡니다. 손실이 있으면 진동수마다
`[[K - i K_eta - omega² M_u, G], [G^T, -(M + i M_delta)]]`를 풉니다. `K_eta`와 `M_delta`는 사면체마다 요소
행렬에 그 영역의 계수를 곱해 다시 조립한 `K`와 `M`입니다. 공진에서도 응답은 유한합니다. 계를 `exp(-i omega t)`에서
바로 조립하므로 어떤 값도 켤레로 바꾸지 않습니다. 두 인자가 모두 `None`이거나 모든 곳에서 0이면 손실 없는 실수
풀이를 그대로 실행하며 비트까지 같습니다.

분해 전에 `ValueError`로 거절하는 것: 음수, 유한하지 않은 값, 복소수, 불리언, 1보다 큰 값, 영역이 빠지거나 더
있는 영역 표. 글자는 다른 모든 인자처럼 `TypeError`로 거절합니다. 모드는 감쇠 없이 둡니다.

## 정식화

약형과 대칭 부정 계 `[[K, G], [G^T, -M]] [u; phi] = [F; -Q]`는 평면 변형률 솔버와 같고 Voigt 변형률만
6성분입니다. 전위는 `s = sqrt(max|c| / max|eps|)`로 비례를 맞추고, 부유 전극은 미지수 하나로 축약하며,
희소 LU(SuperLU, `MMD_AT_PLUS_A` 순서)와 반복 개선 2회, 정규화 잔차 검사(`1e-10`)로 풉니다. 강성 적분은
1점 규칙(P1) 또는 양의 4점 2차 규칙(P2)으로, 요소마다 상수인 재료에서 정확합니다. 하중과 콜백은
접힌 Gauss 규칙을 씁니다: 부피 5차, 면 6차. 전극 전하는 그 자유도에서 `M phi - G^T u - q`의 합이며,
부호는 galerkin 정전기의 도체 전하와 같습니다.

## 검증

사례와 기준은 결과 전, 엔진 코드가 생기기 전에 등록했습니다(2026-12-15 사전 등록). 시험은
`tests/galerkin/test_piezoelectric3d_exact.py`, `test_piezoelectric3d_convergence.py`(느린 P2 파일
`..._p2_dirichlet.py`, `..._p2_mixed.py`), `test_piezoelectric3d_dynamics.py`,
`test_crosscheck_skfem_piezoelectric3d.py`,
`test_piezoelectric3d_inputs.py`에 있습니다. 재료, 메시, 닫힌 꼴은
`tests/galerkin/piezoelectric3d_cases.py`에 있습니다. "회전 PZT-4"는 평면 변형률 문서의 PZT-4를
`(1, 2, 3)/sqrt(14)` 축으로 0.9 rad 텐서 회전한 것이라 Voigt 성분이 모두 0이 아닙니다.

| 행 | 사례 | 기준 | 측정 |
|---|---|---|---|
| S1 | 균일 패치, 회전 PZT-4, P1·P2: (a) 모든 면에 `u`, `phi`; (b) `x = 0`에만, 나머지 면은 견인력과 면전하 | `u`, `phi` `<= 1e-10`; 응력, `D` `<= 1e-9` | 충족; 최악 P2 (b) `9.7e-14` |
| S2 | 상수 체적력과 자유 전하가 있는 2차 패치 | P2 `u`, `phi` `<= 1e-10`; P1 대조 오차 `> 1e-6` | P2 충족(`7.4e-14`); P1 대조 (b) `0.23` 충족; **(a) `1.8e-16`, 미충족**(아래) |
| S2d | 내부 절점 27개를 칸 크기의 0.15배까지 옮긴 `4 × 4 × 4`칸의 S2(a)(S2(a) 뒤 2026-12-22 등록) | P2 `u`, `phi` `<= 1e-10`; P1 대조 오차 `> 1e-6` | 충족: `1.2e-15`, `3.8e-15`; P1 `2.7e-3` |
| S3 | `refsol.thickness_mode`와 두께 모드(전압, 단락, 개방), 옆면 롤러, P1·P2 | `u_z`, `phi`, 윗면 전하, 개방 전위 `<= 1e-10` | 충족; 최악 `9.1e-15` |
| S4 | 전극 부기: 접지 바닥, 50 V와 부유 윗면 전극, 옆면 견인력, P1·P2 | 부유 전위가 정확히 하나; 부유 전하와 전하 균형 `<= 1e-10`; 에너지 항등식 `<= 1e-9`; 요소 장에서 구한 저장 에너지 `<= 1e-9` | 충족(`5.8e-16` 이하); **P2의 요소 장 에너지 `7.1e-2`, 미충족**(아래) |
| S5 | 1 mm 정육면체 제조해, 회전 PZT-4: (a) 모든 면 Dirichlet; (b) `z = L`에 견인력과 면전하; P1 `n = 4, 8, 16`, P2 `n = 3, 6, 12` | 가장 고운 두 메시의 차수: P1 L2 `>= 1.8`, H1 `>= 0.85`; P2 L2 `>= 2.7`, H1 `>= 1.75`(`u`, `phi`) | P1 (a) 1.95 / 1.00 / 1.91 / 1.01, (b) 1.91 / 1.00 / 1.90 / 1.34; P2 (a) 3.03 / 1.99 / 3.36 / 2.20, (b) 3.06 / 1.99 / 3.45 / 2.28 (L2 u, H1 u, L2 phi, H1 phi) |
| S6a | 평면 변형률 극한: `y` 면에 롤러를 둔 판에서 2차 평면 변형률 장, `galerkin.piezoelectric`(P2)과 비교 | 2D 엔진과 닫힌 꼴 대비 `u`, `phi` `<= 1e-10`; `sigma_yy`와 2D `stress_zz` `<= 1e-9` | 충족; 최악 `1.4e-14` |
| S6b | 보고만: 2D 교차검증 띠를 한 칸 두께 판으로 밀어낸 것, 세분 세 단계 | 문턱 없음 | P2 가장 고운 메시: 끝 변위 `6.5e-5`, 전하 `5.2e-6`, 부유 전위 `6.6e-4` 상대 차, 세분할수록 줄어듦 |
| S7 | 같은 메시에서 독립 scikit-fem 12.0.2 혼합 `(u, phi)` 풀이의 저장값(두 영역: PZT-5H 아래 회전 PZT-4; 접지, 100 V, 부유 전극; 견인력과 면전하), 엔진이 생기기 전에 계산 | `u`, `phi`, 전하, 부유 전위 `<= 1e-9` | 충족: P1 `9.5e-15`, `9.9e-16`, `3.1e-15`, `4.0e-16`; P2 `4.0e-13`, `3.2e-14`, `1.1e-14`, `1.3e-14` |
| — | 판별력: 부호를 뒤집은 `e`, `R^T`로 회전한 `e` | S3와 S1(b)가 크게 실패해야 함 | 상대 오차 `2.0`, `0.45` |
| M1 | 자유 `0.25 × 0.25 × 1` mm 기둥(옆면 롤러)의 두께 모드, 개방(`f_a`)과 단락(`f_r`)을 `sqrt(c33^D/rho)/(2t)`와 `k_t²` 관계의 근(`refsol.thickness_mode_resonance`와 `brentq`)에 비교; P1 `nz = 16, 32, 64`, P2 `nz = 4, 8, 16` | P2 `nz = 16`: `f_a`, `f_r` `<= 1e-6`, `(f_r, f_a)`에서 구한 `k_t` `<= 1e-5`; P1 `nz = 64` `<= 1e-3`; 차수 P1 `>= 1.8`, P2 `>= 3.5` | 충족: P2 `5.3e-7`, `4.2e-7`, `k_t` `3.8e-7`, 차수 4.00 / 4.00; P1 `4.6e-5`, `3.6e-5`, 차수 2.00 / 2.00 |
| M2 | 같은 기둥의 조화 어드미턴스를 `f/f_a = 0.3, 0.6, 1.2, 1.5`에서 `i omega C0 / (1 - k_t² tan(g)/g)`에, `f = 1e-3 f_a`에서 정적 정전용량에 비교 | P2 `nz = 16` `<= 1e-5`, P1 `nz = 64` `<= 2e-3`; 정적 `<= 1e-6` | 충족: P2 최악 `1.8e-6`, P1 최악 `1.5e-4`; 정적 `2.9e-7` |
| M3 | `1 × 1 × 4` mm 막대(끝 전극, 끝 견인력)의 두 정적 풀이(단락, 개방)로 구한 `k_33` | `u_top`, `k33²` `<= 1e-10` | 충족: 최악 `1.1e-13` |
| M3 보고 | 자유 막대(종횡비 4)의 첫 길이 모드의 `(f_r, f_a)`로 구한 `k_33` | 문턱 없음 | 동적 `0.695`, 정적 `0.693` |
| M4 | S7 블록의 scikit-fem 저장 진동수(밀집 Schur 보수), 가장 낮은 모드 여섯, drive와 ground 단락, float 개방 | 각각 `<= 1e-8` | 충족: P1 `5.7e-13`, P2 `1.2e-12` |

**등록했으나 미충족.** 두 건 모두 시험이 값을 보고하고 단언하지 않습니다. 문턱은 그대로입니다.

- S2(a)의 P1 대조. 모든 면 Dirichlet인 2차 패치에서 P1 오차는 `1.8e-16`으로 `1e-6`보다 크지 않습니다.
  `3 × 2 × 2` Kuhn 메시에는 내부 꼭짓점이 둘뿐이고, 이 평행이동 불변 메시의 상수 계수 P1 스텐실이 그곳에서
  2차 장을 재현합니다. 혼합 변형 (b)는 P1(`0.23`)과 P2를 가르고, S2d의 흩뜨린 메시도 가릅니다(`2.7e-3`).
- P2의 S4(iv). P2 요소 장은 부피 평균이고 곱의 평균은 평균의 곱이 아니므로, 등록한 지표는 P1에서만
  성립합니다(`4.1e-16`, 충족). 사후로, 같은 적분을 자유도 값에서 구적하면 `1.5e-15`로 일치합니다.

**개발 중 바꾼 것**(판정 전, 기준 불변): 전극이나 지정 전위 위의 면전하를 거절하는 검사가 처음에는
자유도를 비교해, 세 꼭짓점이 이웃 Dirichlet 면에 놓인 면까지 거절했습니다. 이제 면을 비교합니다.

### 재료 손실(2026-12-20 등록)

`tests/galerkin/test_piezoelectric3d_damping.py`. 기준은 복소 상수 `c* = c^E (1 - i eta)`,
`eps^S* = eps^S (1 + i tan delta)`로 쓴 손실 없는 닫힌 꼴이며, 시험에 직접 씁니다.

- 옆면을 롤러로 받친 `0.0625 × 0.0625 × 1` mm PZT-4 기둥의 두께 모드: `Q/V = C0* / (1 - k_t*² tan(g)/g)`.
- 1D 31 길이 막대: `Y = -i omega (w L/t) eps33^T* [1 - k31*² + k31*² tan(kappa L/2)/(kappa L/2)]`.

손실은 `eta = 0.01`, `tan delta = 0.004`입니다. 봉우리는 전도도 `Re Y`의 최댓값이고, 폭은 두 반전력점 사이의
거리입니다.

| 행 | 검사 | 문턱 | 결과 |
|---|---|---|---|
| D0 | `None`, `0`, `0.0`, 모두 0인 표를 손실 인자 없는 호출과 비교, P1·P2, 모든 출력의 SHA-256 | 같음 | 충족 |
| DT1 | `f/f_a = 0.3, 0.6, 1.2, 1.5`와 손실 없는 `f_r`, `f_a`에서 `Q/V`; 경우 `eta`, `tan delta`, 둘 다 | P2 `nz = 16` `<= 1e-5`, 공진점 `<= 5e-4`; P1 `nz = 64` `<= 2e-3`, `<= 5e-2` | 공진 밖 충족: P2 최악 `1.9e-6`, P1 `2.6e-4`; `eta`가 있는 공진점 충족: P2 `9.4e-5`, `1.6e-4`, P1 `1.3e-2`, `2.2e-2` |
| DT2 | `f_r`에서 수렴, `eta`만; P2 `nz = 4, 8, 16`, P1 `16, 32, 64` | 오차가 줄어듦; 차수 P2 `>= 3.5`, P1 `>= 1.8` | 충족: P2 4.17(`3.3e-2`, `1.7e-3`, `9.4e-5`), P1 2.00 |
| DW1 | 두께 모드 봉우리와 폭, 두 손실, P2 `nz = 16` | 봉우리 `<= 1e-5`, 폭 `<= 1e-3` | 충족: `4.5e-7`, `5.7e-7` |
| DW2 | `20 × 2 × 0.5` mm 31 막대의 4분의 1, P2 `h = 0.25` mm, `eta`만, 1D 꼴과 비교(모델 허용 오차); `Delta f / (eta f_peak)` | 봉우리 1 %, 폭 5 %; `1 ± 5 %` | 충족: 0.049 %, 0.049 %; 1D `1.00044`, 3D `1.00044` |
| DR | 두 층 기둥: `{lower: eta, upper: eta}`와 스칼라 `eta` 비교; 아래 절반에만 `eta`를 줄 때 폭을 균일 폭으로 나눈 값 | 같음; `0.4`~`0.6` | 충족; `0.49999` |
| DP | `0.1`~`1.6 f_a`(40개 진동수, P1 `nz = 16`)에서 `Re Y`, `{0, 0.004, 0.01}` 안의 `eta, tan delta` 아홉 쌍 | 손실이 있으면 `> 0`, 없으면 정확히 0 | 충족: 손실이 있을 때 가장 작은 `Re Y / |Y|` `4.4e-4` |
| DI | 분해 전 거절, 인자 이름을 말함 | `ValueError`; 글자는 `TypeError` | 충족 |
| — | 오류 주입: 두 부호 반전, 질량에 준 `eta`, 점성 `eta f / 1 MHz`, 모든 영역에 한 영역의 `eta`, `e`에 준 `tan delta`, `c33`에만 준 `eta` | 각각 어떤 행을 실패시켜야 함 | DT1, DT2, DW1, DW2, DR, DP가 잡음. 0 손실을 복소 경로로 보내면 바이트가 같아 D0가 구별하지 못함(등록 때 예상) |

**등록했으나 미충족.** `tan delta`만 준 DT1의 공진점. `f_r`, `f_a`에서 오차는 P2 `6.1e-3`, `1.1e-3`(문턱 `5e-4`),
P1 `0.64`, `0.15`(문턱 `5e-2`)입니다. 시험이 값을 보고하고 단언하지 않으며, 문턱은 그대로입니다. 유전 손실만으로는
공진이 거의 감쇠되지 않습니다. 닫힌 꼴의 `|d ln(Q/V) / d ln f|`는 `f_r`에서 약 `1.3e4`로, `eta = 0.01`일 때의
약 200보다 훨씬 큽니다. 그래서 이산화의 진동수 오차가 문턱이 가정한 `2/eta`보다 훨씬 크게 증폭됩니다. `f_r`에서
P2 오차는 `nz = 8`에서 `64`까지 4.0차로 줄어듭니다: `1.1e-1`, `6.1e-3`, `3.7e-4`, `2.3e-5`.

기록: `eta = 0.002`(`Q_m = 500`)에서 P2 오차는 `f_r`, `f_a`에서 `nz = 8`일 때 `8.5e-3`, `1.4e-2`, `nz = 16`일 때
`4.7e-4`, `7.8e-4`입니다. 두께 모드 폭을 `eta f_peak`로 나눈 값은 닫힌 꼴과 FE 모두 `0.978`입니다. 압전으로
강화된 모드에 대한 교과서 관계는 주장하지 않습니다.

## 한계

- 선형이며 정적, 모드, 조화 해석을 합니다. 손실은 주파수와 무관한 재료 계수 둘이며 조화 해석에만 씁니다.
  점성(Rayleigh) 감쇠와 압전 손실 계수는 없습니다. 손실 없는 조화 풀이는 감쇠 없는 공진에서 거절됩니다.
  곧은 변 사면체만, NumPy와 SciPy만 쓰며 미분은 없습니다.
- 3D에서 직접 풀이의 채움이 빨리 커집니다. `n = 12` P2 제조해(미지수 48,668개)는 한 스레드에서 SuperLU로
  약 35초, 약 1 GB를 씁니다. 반복 풀이 경로는 없습니다.
- 전극은 메시 자유도의 등전위 집합이며 두께나 강성이 없습니다.
- 유전율이 크게 다르면 전극 전하의 자릿수를 잃으며, 이를 알리는 검사가 없습니다. 압전 결합이 없는 유전체 두 층을
  직렬로 두고 유전율이 큰 층이 구동 전극에 닿을 때(층마다 네 칸), 전하의 상대 오차는 비 `1e4`에서 최대 `2e-11`,
  `1e6`에서 `5e-9`, `1e8`에서 `4e-7`입니다.
