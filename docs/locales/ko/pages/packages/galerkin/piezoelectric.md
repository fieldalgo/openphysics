# 2D 평면 변형률 압전

[English](../../../../../packages/galerkin/piezoelectric.md) | **한국어**

`galerkin.piezoelectric`은 2D 평면 변형률의 선형 정적 압전 문제를 깊이 1 m당, SI 단위로 풉니다. 요소는 P1 또는 P2
삼각형이고, 변위와 전위의 차수는 같습니다.

```text
-div sigma = f,     div D = rho,
sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi
```

구성식은 e-형식이며, Voigt 순서는 재료축 기준 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy입니다. 메시 평면
(x, y)가 재료 (1, 3) 평면이고, 재료축 2가 평면 밖입니다(`S2 = S4 = S6 = 0`, `E2 = 0`). 평면 안 공학 변형률
`(S_xx, S_yy, gamma_xy)`는 `(S1, S3, S5)`이고, 전기장 `(E_x, E_y)`는 `(E1, E3)`입니다. 따라서 `+y`로 분극한
세라믹은 분극축 3이 `y`이고, `-y` 분극은 `e`의 부호로 나타냅니다.

```python
from galerkin.piezoelectric import solve_piezoelectric
```

## 입력

| 인자 | 뜻 |
|---|---|
| `elasticity_tensor` | `c^E`, Voigt `(6, 6)`, Pa. 상수 또는 정확한 영역 표. `(S1, S3, S5)`에서 대칭·양정치여야 합니다. |
| `piezoelectric_stress_coefficient` | `e`, Voigt `(3, 6)`, C/m². 상수 또는 영역 표. |
| `relative_permittivity` | `eps^S / eps0`, `(3, 3)` 또는 등방 스칼라. 상수 또는 영역 표. `(1, 3)`에서 대칭·양정치여야 합니다. `eps0`은 `galerkin.electrostatics`와 같은 `scipy.constants.epsilon_0`입니다. |
| `electrodes` | `{이름: (where, volts)}`. `where`는 경계 태그, 태그 목록, 또는 노드 id입니다(`element_order=2`이면 두 노드 사이 메시 변의 중점도 들어갑니다). `volts`는 실수(전위 지정)이거나 `None`입니다. `None`은 부유 전극으로, 모든 자유도가 미지 전위 하나를 공유하고 총전하가 0입니다(개방 회로). 전극끼리는 노드를 공유할 수 없습니다. |
| `prescribed_displacement` | `{태그: (u_x, u_y)}`, m. 한 성분을 `None`으로 두면 그 성분은 자유입니다(롤러). 콜백 `(x, y) -> (..., 2)`도 받습니다. 두 태그에 걸친 점은 첫 값을 쓰고, 상대 `1e-12`보다 크게 다른 값은 거부합니다. 지지가 강체 모드 세 개를 모두 없애야 합니다. |
| `prescribed_electric_potential` | `{태그: V 또는 콜백 (x, y) -> (...)}`. 균일하지 않아도 되는 전위입니다(전하는 보고하지 않음). 전극과 노드를 공유할 수 없습니다. |
| `traction` | `{태그: (2,) Pa 또는 콜백 (x, y) -> (..., 2)}`, `sigma n`(`n`은 바깥 방향). |
| `surface_charge_density` | `{태그: C/m² 또는 콜백 (x, y) -> (...)}`. 전극이 아닌 경계 변의 자유 전하입니다(`n`이 바깥 방향일 때 `-D . n`). |
| `body_force_density` | `f`, N/m³. 상수 2-벡터 또는 콜백. |
| `free_charge_density` | `rho`, C/m³. 상수 또는 콜백. |
| `element_order` | `1` 또는 `2`. 변위와 전위에 같이 적용됩니다. |

어느 매핑에도 없는 경계는 견인이 없고 `D`의 법선 성분이 0입니다. 전위를 정하려면 전압을 준 전극이나 지정 전위가 하나
있어야 합니다. 부유 전극만으로는 정해지지 않습니다.

## 결과

`PiezoelectricResult`(고정, 배열은 읽기 전용, `.units`가 각 물리량 필드의 단위를 줌):

| 필드 | 형태 | 단위 / 뜻 |
|---|---|---|
| `displacement` | `(N + E, 2)` | 자유도 위치의 변위, m: `N`개 노드, 그다음(P2) `edges` 중점 |
| `electric_potential` | `(N + E,)` | 같은 위치의 전위, V |
| `edges` | `(E, 2)` | 그 중점의 노드 쌍(작은 번호, 큰 번호). P1에서는 비어 있음 |
| `strain` | `(T, 3)` | `(S_xx, S_yy, gamma_xy)` |
| `stress` | `(T, 3)` | Pa, `(sigma_xx, sigma_yy, sigma_xy)` |
| `stress_zz` | `(T,)` | Pa, 평면 밖 수직 응력 `sigma2 = c21 S1 + c23 S3 + c25 S5 - e12 E1 - e32 E3` |
| `electric_field` | `(T, 2)` | V/m |
| `electric_flux_density` | `(T, 2)` | `D`, C/m² |
| `charge_per_depth` | dict | `{전극: C/m}`. 각 전극의 자유 전하(`-int D . n ds`, 일관 반력)이며, 부유 전극에서는 반올림 수준에서 0 |
| `electrode_potential` | dict | `{전극: V}`. 부유 전극에서 푼 전위도 포함 |
| `reaction_force_per_depth` | `(N + E, 2)` | 지정 변위 성분의 반력, N/m. 다른 곳은 0 |
| `stored_energy_per_depth` | float | `1/2 int (sigma:S + D.E)`, J/m |

요소 장은 P1 삼각형에서 상수입니다. P2 삼각형에서는 galerkin 2차 정전의 요소 장과 같이 무게중심 값입니다.

## 정식화

다음 형식들을 씁니다.

- `a(u, v) = int S(v):c S(u)`
- `g(v, phi) = int grad phi . e S(v)`
- `m(phi, psi) = int eps grad phi . grad psi`
- `F(v) = int f.v + int t.v`
- `Q(psi) = int rho psi + int sigma_s psi`

약형은 `a(u, v) + g(v, phi) = F(v)`, `m(phi, psi) - g(u, psi) = Q(psi)`입니다. 전기 행에 `-1`을 곱하면 계가
대칭 부정 행렬이 됩니다: `[[K, G], [G^T, -M]] [u; phi] = [F; -Q]`. `K`는 지지 뒤 양정치이고 `M`은 양정치입니다.

블록 크기를 맞추려고 전위를 `s = sqrt(max|c2| / max|eps2|)`로 척도화합니다. 부유 전극은 전극마다 미지수 하나로
축약합니다. 계는 희소 LU와 반복 개선 2회로 풀고, 정규화 잔차(`1e-10`)를 확인합니다. 요소 적분은 6×6 Gauss–Duffy
곱 규칙을 씁니다(요소별 상수 재료에서 다항식 피적분 함수에 정확). 변 하중은 5점 Gauss로 적분합니다. 전극 전하는
그 자유도에서 `M phi - G^T u - q`를 더한 값이고, 부호는 `galerkin.electrostatics`의 도체 전하와 같습니다.

## 검증

사례와 기준은 결과 전에 등록했습니다(2026-12-07 사전 등록). 시험은 `tests/galerkin/test_piezoelectric_solver.py`에
있고, 재료·메시·닫힌 꼴은 `tests/galerkin/piezoelectric_cases.py`에 있습니다. 재료 입력은 PZT-4형 상수입니다:
`c11 = 139`, `c12 = 77.8`, `c13 = 74.3`, `c33 = 115`, `c44 = c55 = 25.6`, `c66 = 30.6` GPa; `e31 = -5.2`,
`e33 = 15.1`, `e15 = 12.7` C/m²; `eps11/eps0 = 730`, `eps33/eps0 = 635`. 출처는 근거로 쓰지 않으며, 입력값일
뿐입니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| (i) 균일장 패치, 흔든 비구조 메시, P1·P2: (a) 아핀 `u`, `phi`를 경계 전체에 줌, (b) 같은 상태를 견인과 면전하로 주고 변위 세 성분과 전위 노드 하나만 고정 | `u`, `phi`, `S`, `sigma`, `sigma_zz`, `E`, `D`가 `1e-12`까지 정확. 모든 계수(`c11, c13, c33, c55, e31, e33, e15, eps11, eps33`)가 쓰임 | 통과 |
| (ii) `20 mm × 2 mm` 판의 두께 모드, 전극은 `y = 0`(접지)과 `y = h`, P1·P2: T1 전압 구동(롤러), T2 `sigma_yy = -P`에서 단락, T3 `-P`에서 개방(위 부유 전극), T4 횡(31) 모드(옆면 자유) | 닫힌 꼴과 `1e-12`(변위, 응력, `sigma_zz`, 전기장, 전하, 개방 전압) | 통과 |
| (iii) 제조해, 단위 정사각형, `n = 8 ... 64`, P1·P2 | 마지막 차수: P1 L2 `>= 1.8`, H1 `>= 0.9`; P2 L2 `>= 2.8`, H1 `>= 1.8`(`u`와 `phi`). 최세 오차 `<= C` × 보간 오차 | P1: 2.00 / 1.00 / 2.00 / 1.00(L2 u, H1 u, L2 phi, H1 phi); P2: 3.00 / 2.00 / 3.00 / 2.00. 최세 오차는 보간 오차의 0.91–1.29배 |
| (iv) 클라페이롱 `int (sigma:S + D.E) = F.u + Q.phi + sum V_k Q_k + 반력 . 지정값`(네 설정, P1·P2)과 상호성 `(B의 하중 . u_A) = V Q_B` | `1e-10` | 통과 |
| (v) 비결합 극한 `e = 0`: P1 변위·응력·반력을 `galerkin.elasticity`(평면 변형률, 등방 `c`)와, P1·P2 전위·전하를 `galerkin.electrostatics`와 비교 | `1e-12` | 통과 |
| (vi) 거부 | 지정한 오류 | 통과 |
| 같은 메시에서 독립 scikit-fem 혼합 `(u, phi)` 풀이의 저장값, P1과 P2(`20 mm × 2 mm` 띠, 구동·접지·떠 있는 전극, traction과 표면 전하; `tests/galerkin/test_crosscheck_skfem_piezoelectric2d.py`) | 변위, 전위, 전극 전하, 떠 있는 전위: `max |차이| / max |저장값| <= 1e-10` | P1: `8.2e-11`, `3.3e-11`, `5.2e-13`, `5.4e-12`, 충족. P2: 전위 `5.4e-11`, 전하 `3.1e-12`, 떠 있는 전위 `6.8e-12`, 충족; **변위 `1.18e-10`, 미충족**(보고만, 단언 안 함) |

닫힌 꼴(등록한 부호)은 다음과 같습니다.

- T1: `E3 = -V/h`, `S3 = e33 E3/c33`, 위 전하 `Q = L (eps33 + e33²/c33) V/h`.
- T2: `S3 = -P/c33`, `Q_top = +L e33 P/c33`.
- T3: `S3 = -P/(c33 + e33²/eps33)`, 개방 전압 `(e33/eps33) S3 h`.
- T4: `sigma_xx = sigma_yy = 0`에서 `S1`, `S3`를 구하고 `sigma_zz = c12 S1 + c13 S3 - e31 E3`를 확인합니다.

문턱 상수는 `C = max(3, 1/(1 - k²_max)) = 39.61`입니다. `k²_max = 0.975`는 평면 변형률 e-형식 결합
`e²/(c^E eps^S)`의 최대값이며, 전단 항 `e15²/(c55 eps11)`가 지배합니다. 결합 계는 부정 형식이라 Céa 보조정리가
그대로 성립하지 않습니다. 그래서 `C`는 예측이 아니라 상한 추정이고, 실질 판정은 차수가 합니다.

**결과 뒤 변경**(기준과 문턱은 그대로):

1. 정확값이 0인 양은 자기 자신 대신 밝혀 둔 자연 척도와 비교하며, 문턱은 여전히 `1e-12`입니다. 대상은 단락의
   전기장, T4의 `sigma_xx`·`sigma_yy`, `sigma_xy`입니다. 척도는 응력이 `c33 |S3|`, 전기장이 `e33 |S3| / eps33`입니다.
2. (v)의 P2 전위는 메시 노드에서만 비교합니다. `galerkin.electrostatics`가 P2 중점 값을 내놓지 않기 때문입니다.

**저장값 비교, P2 변위 미충족.** 등록 문턱은 고정값 `1e-10`이었습니다. 값을 비교하기 전에 잰 두 풀이의 반올림 바닥은
P2 변위에서 합이 약 `7.6e-11`이라 문턱 여유가 1.3배였습니다. 가장 큰 차이는 자유 모서리의 `7.9e-16` m로 `max |u| = 6.7e-6` m에
비해 그 바닥 크기입니다. 이 설명은 결과 뒤에 나온 것이라 판정을 바꾸지 않습니다. 문턱은 `1e-10`으로 두고 저장값도 그대로이며,
시험은 P2 변위를 단언하지 않고 보고합니다.

## 한계

- 재료 (1, 3) 평면의 선형·정적·평면 변형률만 다룹니다. 평면 응력·일반화 평면 변형률 형식, 분극축의 평면 안 회전,
  동역학, 손실은 없습니다.
- 평면 안 성분과 반평면 성분이 결합하는 재료는 거부합니다(예: 평면 밖으로 분극한 세라믹).
- 직선 변 삼각형만, NumPy만, 미분 없음.
- 전극은 메시 자유도의 등전위 집합이며, 자체 두께나 강성은 없습니다.
