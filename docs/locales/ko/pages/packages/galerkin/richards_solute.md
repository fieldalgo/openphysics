# 변포화 유동의 용질

[English](../../../../../packages/galerkin/richards_solute.md) | **한국어**

`galerkin.richards_solute`는 녹아 있는 비휘발성 용질(염, 추적자, 질산염)을 변포화 토양에서 수송합니다. 물의 흐름은
[Richards 엔진](richards.md) 자신의 해이며, 2D, 깊이 1 m당, SI 단위입니다. 결합은 한 방향입니다: 용질은 흐름을
바꾸지 않습니다.

```text
d[(W + rho_b K_d) c]/dt + div(q c - theta D grad c) = -mu_w W c - mu_s rho_b K_d c
theta D = (alpha_T |q| + D_w theta^(10/3)/theta_s^2) I + (alpha_L - alpha_T) q q^T/|q|
```

`c`는 토양수의 농도(mol/m³), `W`는 흐름이 저장하는 물(`theta + S_s max(h, 0)`), `q`는 흐름의 Darcy 유속, `rho_b`는
건조 겉보기 밀도, `K_d`는 선형 분배 계수, `mu_w`와 `mu_s`는 녹은 용질과 흡착된 용질의 1차 붕괴 속도 상수,
`alpha_L`과 `alpha_T`는 분산 길이, `D_w`는 자유수에서의 확산 계수이며 Millington–Quirk 인자와 토양의 `theta_s`를
공극률로 씁니다. 식은 van Genuchten과 Alves(1982)의 보존형이고, 분산 텐서는 Wexler(1992)가 다시 적은 Bear의
것입니다.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.richards import VanGenuchtenMualem
from galerkin.richards_solute import Solute, solve_richards_solute

mesh = rectangle_mesh(0.5, 1.0, 5, 20)      # m: tags left, right, bottom, top
soil = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                          van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.9e-6)
t = np.linspace(0.0, 86400.0, 25)           # s
salt = Solute(name="chloride", diffusion_coefficient=2.0e-9, longitudinal_dispersivity=0.02,
              transverse_dispersivity=0.002)
res = solve_richards_solute(mesh, solutes=(salt,), initial_concentration={"chloride": 1.0},
                            inflow_concentration={"top": {"chloride": 0.0}},
                            soil=soil, gravity_direction=(0, -1), time=t, initial_pressure_head=-1.0,
                            inward_volumetric_flux={"top": 1e-6}, free_drainage=("bottom",))
res.flow                                   # solve_richards와 비트 단위로 같은 RichardsResult
res.concentration["chloride"]              # (S+1, N) mol/m^3
```

## 방법

- **한 번의 호출.** `solve_richards_solute`는 `solve_richards`의 모든 키워드를 받아 흐름을 `solve_richards`와
  똑같이 풀고(그 결과가 `flow`, 비트 단위로 같음) 받아들인 단계와 부분 단계를 기록합니다. 그다음 그 기록 위에서
  용질을 수송합니다: 흐름의 각 (부분) 단계를 같은 길이의 후진 Euler 수송 부분 단계 `m`개로 나아가며, 저장 `S_i`는
  단계의 두 끝 사이에서 시간에 선형이고 요소 유속, 배수, 하중, 반력은 흐름의 단계처럼 단계 끝 값으로 둡니다. `m`은
  가장 큰 절점 Courant 수가 `maximum_courant_number`(기본 1; `None`이면 부분 단계 하나) 이하가 되는 가장 작은
  수이며, 흐름 단계 하나에 `TRANSPORT_SUBSTEP_LIMIT` = 10000을 넘으면 거부합니다.
- **저장과 이류.** 저장은 흐름의 집중 저장 `S_i = sum_e |e|/3 W_e(h_i)`(비저류 포함)에 흡착 용량
  `P_i = sum_e |e|/3 rho_b K_d`를 더한 것입니다. 이류는 흐름의 요소 항을 중앙 쌍대 쌍 유속 `g_ij = (F_i - F_j)/3`로
  쓰며, 면 값은 상류 절점의 값(`advection="upwind"`, 기본) 또는 두 값의 평균(`"central"`)입니다. 분산은 위 텐서의
  P1 강성입니다.
- **균일 농도.** 모든 유입이 `c0`이고 증발이 없으면 `c = c0`가 모든 부분 단계에서 반올림 오차까지 이산 방정식을
  만족합니다. 저장, 유속, 교환이 흐름 자신의 것이고 흐름 풀이의 자유 행 잔차를 그 자리 농도로 실어 나르기
  때문입니다(`residual_species_rate_per_depth`로 보고).
- **일관 질량**은 거부합니다(용질 행렬이 M-행렬이 아니게 됨). 비정상 해석만 있습니다.

## 경계

| 물의 교환 | 용질 |
|---|---|
| 유입 유속 이름, 지정 수두나 수위에 고정된 절점이 받아들이는 물 | 그 이름의 `inflow_concentration`으로 들어옴 |
| 어떤 이름으로든 나가는 물(바깥 방향 유입 유속은 양수), 배수, 침출 | 그 자리 농도로 나감 |
| 대기 절점 | `J = c_rain min(P, max(a + E, 0)) - c max(-a - E, 0)`: `P`는 비 부분, `E = P - b`는 증발, `a`는 실제 유입 |
| 들어가지 못하고 유출된 비 | `rejected_species_rate_per_depth`로 보고, 수지에는 넣지 않음 |
| 마른 대기 절점에 내린 비 | 퇴적; 아래 참조 |

- **한 단계 안의 비와 증발.** 증발은 순수한 물이므로 비의 염은 모두 남습니다: 하루 3 mm의 비와 2 mm의 증발이면
  염 부하는 `c_rain × 3 mm/day`이지 `× 1`이 아닙니다. 엔진의 잠재 유속은 순 값이므로 비 부분은
  `atmospheric_rain={이름: 비}`(`potential_inward_volumetric_flux`의 형식)로 따로 주거나, 이름을 `"potential"`(순수한
  비) 또는 `0.0`(순수한 증발)으로 선언합니다. 잠재 유속이 상수인 이름은 스스로 선언된 것이며, 그 밖에 항목이 없는
  이름은 거부합니다. 비 부분과 잠재 유속이 어느 절점에서 음의 비나 증발을 주는 단계는 그 절점과 단계를 밝히며
  거부합니다. `inflow_concentration`은 비를 가져오는 이름에만 필요합니다.
- **두 대기 이름이 함께 쓰는 절점**은 각 이름의 농도를 그 절점에서 그 이름 자신의 비로 가중하고, 절점의 유량도 같은
  가중으로 이름들에 나눕니다(사후, 검토: 단순 평균은 큰비 옆 이슬비의 염을 3.5배 세게 들여보냈습니다).
- **퇴적.** 마른 절점(그곳 흙이 `critical_pressure_head`보다 말라 흐름이 물을 받아들이지 않음)에서는 비가 곧바로
  증발하며 염을 지표에 남깁니다: 이것은 퇴적 `D_i`(`deposited_species_per_depth`, 절점별)로 두고 수지에
  셈하며, 그 절점이 더는 마르지 않은 첫 부분 단계에 절점의 물에 녹습니다. 절점이 퇴적을 지닌 동안 그 농도는 정의되지
  않으며 `concentration`은 그곳에 NaN을 둡니다. 최솟값, 최댓값, 음수 개수는 유한한 값으로 셉니다.
- **유입 농도**는 상수, `integral(t0, t1)`을 가진 객체(정확한 단계 평균; simcase는 표를 이렇게 넘김), 또는 단계 평균을
  3점 Gauss–Legendre로 구하는 콜백 `(t)`입니다(사후, 검토: 그 규칙은 점 사이의 짧은 펄스를 놓치거나 여러 번 셉니다. 단순 콜백은 경고 없이 여전히 그러합니다: 한 단계의 0.52–0.58이나 0.20–0.45의 펄스는 0으로, 0.45–0.55의 펄스는 4.4배로 들어옵니다. 단계 안에서 바뀌는 것에는 `integral`을 주십시오). 한 단계에 들어오는 용질은
  `c`의 단계 평균과 물의 단계 평균의 곱입니다: 한 단계 안의 농도 펄스와 비 펄스는 따로 평균됩니다.
- `prescribed_concentration={이름: {용질: 값 또는 콜백 (points[, t])}}`은 그 이름의 절점에서 `c`를 고정합니다(1종
  유입). 이는 그 용질에만 적용됩니다. 들어오는 용질은 그 행들의 잔차이며, 그 이름의 `inward_species_rate_per_depth`가
  되고, 한 절점을 고정하는 이름들이 똑같이 나눕니다(사후, 검토: 한 용질의 고정 이름이 다른 모든 용질을 그곳에서 0으로
  두었고, 그 유입은 어떤 공개 유량에도 들어가지 않았습니다).

## 결과와 경고

`RichardsSoluteResult`는 용질마다 `concentration`, `stored_species_per_depth`(녹은 것과 흡착된 것),
`deposited_species_per_depth`, 이름별 `inward_species_rate_per_depth`, `runoff_species_rate_per_depth`,
`rejected_species_rate_per_depth`, `decay_species_rate_per_depth`, `residual_species_rate_per_depth`,
`relative_species_balance`(SM1)와 `cumulative_relative_species_balance`(SM2), `minimum_concentration`,
`maximum_concentration`, `negative_node_count`, `molecular_diffusion`(`diffusion_coefficient`를 주지 않으면 False:
분자 확산 없음)을 지니고, `transport_substeps`, `maximum_courant_number`, `maximum_numerical_dispersion_ratio`,
`maximum_transverse_numerical_dispersion_ratio`를 지닙니다.

- SM1은 각 단계의 결손을 가장 큰 단계 척도로 나누며, 그 척도는 가장 큰 저장량의 `1e-6`배 이상이고 `|(S_i + P_i) c_i|`
  합의 `100 eps`배 이상입니다.
- **수치 분산.** 상류 기법은 흐름을 따라 대략 `|q| l/2`(`l`은 요소의 유선 길이)를, 후진 Euler는 `|q| |v| delta/2`를
  더합니다. 물리 분산에 대한 그 비를 늘 보고합니다. `NUMERICAL_DISPERSION_RATIO_LIMIT` = 0.22를 넘으면 전선의 퍼짐이
  10 % 넓어지며, `warnings`가 그 수와 함께 말합니다. 한 단계는 풀린 농도의 몸체 범위가 가장 큰 `|c|`의
  `RANGE_TOLERANCE`보다 큰 곳에서만 이 비를 셉니다(사후, 재검토 S6: 균일한 농도에는 퍼질 전선이 없으며, 모든 곳
  3 mol/m^3인 재검토의 도랑은 흐름을 따라 0.507로 경고했습니다). 흐름을 가로질러 상류 기법은 가로 방향 분산을 더합니다. 그 비는
  `CROSSWIND_FACTOR |q| l_perp/(2 (theta D)_T)`, `CROSSWIND_FACTOR` = 0.706이며 한계는 같습니다. 이 비는 풀린 경사로
  `rho_T D_T |g_perp| / (D_L |g_par| + D_T |g_perp|)`처럼 가중하며, 흐름을 가로지르는 경사가 몸체의 가장 큰 경사의
  `TRANSVERSE_GRADIENT_SHARE` = 0.1 이상인 곳에서만 셉니다(사후, 검토: 옆으로 퍼질 것이 없는 수직 기둥이 3.25로
  경고했습니다). 몸체에서 농도의 범위가 가장 큰 `|c|`의 `RANGE_TOLERANCE`보다 작으면(균일한 농도의 경사는 반올림입니다: 두
  번째 검토의 도랑은 모든 곳 3 mol/m^3에서 2.36으로 경고했습니다), 그리고 흐름을 가로지른 몸체의 폭이 요소 폭의 1.5배보다
  넓지 않은 요소에서는(한 요소 폭의 띠에는 퍼질 폭이 없습니다) 0입니다. 퍼짐의 넓어짐은 비 `r`에서 `sqrt(1 + r) - 1`이며 경고는 그 방향을 밝힙니다. 흐름
  방향으로 긴 요소에서는 가로 비가 가로 분산을 약 2배 크게 잡으므로(아래 H2) 경고가 그곳에서는 이르게 나오며, 확인한
  경우에서 늦게 나온 적은 없습니다.
- **증발하는 표면 아래**(사후, 두 번째 검토)에서는 상류 기법이 작은 비에서도 그 아래 쌓인 염을 작게 잡습니다. 쌓인 층은
  염을 두께 `D/v`에 담는데 상류 기법은 그 두께를 약 `r`만큼 넓힙니다. 증발하는 절점의 농도가 주어진 모든 농도보다 높아진
  곳에서 그 종방향 비 `r`(그 요소들 가운데 가장 큰 값)이 `EVAPORATION_LAYER_LIMIT` = 0.1을 넘으면 경고하며, 문장은 그곳의
  염이 최대 약 `EVAPORATION_LAYER_ERROR_SHARE` = 0.5 `r`만큼 낮을 수 있다고 말합니다. 검토자의 기둥 12개(지하수면 위 롬
  0.3–1 m, 하루 0.3–3 mm, 20–400일, `r` 0.094–0.193)에서 표면 염은 0.34–0.51 `r`만큼 낮았고, 5 %를 넘는 오차는 모두
  `r > 0.1`이었습니다. 잘못 읽은 기둥에 맞춘 첫 척도는 거두었습니다. 기둥의 표면 염은 끝 절점에서 폭을 따라 달라지므로
  표면의 평균을 읽으십시오. 예제는 2 × 200 칸을 쓰며 그 표면에서 `r`은 0.07입니다. 표면 아래 쌓이되 주어진 가장 높은
  농도 이하에 머무는 염은 이 경고를 받지 않으나, 상류 기법은 그 층도 같은 식으로 넓힙니다.
- **주어진 범위**(사후, 검토). 증발하는 물도 녹는 퇴적도 없고 (아래쪽 끝에서는) 붕괴도 없으면 농도는 초기·유입·지정 값의
  범위 안에 머뭅니다. 범위의 가장 큰 크기의 `RANGE_TOLERANCE` = 1e-6보다 더 벗어나면 `warnings`가 말합니다. 메시보다
  가파른 전선의 중앙 이류가 이렇게 넘어섭니다(검토의 경우 유입 2에 대해 2.246).
- **음의 농도**는 잘라내지 않습니다. `NegativeConcentrationWarning`(화학종 엔진의 클래스와 허용치, 그 용질의 가장 큰
  |c|의 1e-3)이 그 아래로 내려간 용질을 밝힙니다. 둔각이나 이방성 요소의 분산과 중앙 이류가 음수를 만들 수 있고,
  저장이 있는 상류 이류는 만들지 않습니다.

## 검증

`tests/galerkin/test_richards_solute.py`(기본)와 `tests/galerkin/test_richards_solute_convergence.py`(느림). 관문은
코드보다 먼저 등록했고 그 기준은 탐색 계산으로 정했습니다. 탐색 계산에서 등록 기준에 이르지 않은 항목은 측정값에
여유를 두어 확인하며 아래에 적습니다.

| 관문 | 확인 | 기준 | 측정(탐색) |
|---|---|---|---|
| TU1–TU6 | 비, 배수, 담수, 유출, 삼출, 침출, 수위, 비저류, 나눈 단계와 수송 부분 단계를 지나는 균일 `c`, 두 기법 | `max |c - 1|` ≤ 1e-11 | ≤ 2.1e-13 |
| TM2 | 모든 해석의 SM2 | ≤ 1e-11 | ≤ 2.9e-13 |
| TE1, TE2 | 증발은 염을 남김; 지하수면이 염을 가져옴 | 1e-12; 1e-11 | 4.0e-15; 2.5e-13 |
| TE3 | 한 단계 안의 비와 증발이 비의 염을 모두 남김 | 1e-12; 차수 ≥ 0.9 | 9.7e-15; 1.000 |
| TR1, TR2, TS1, TS2 | 침투, 유출, 삼출, 침출, 배수의 용질을 시험 자신의 조립과 비교 | 1e-12 | ≤ 1.0e-15 |
| TA1, TA2, TK1 | 1종과 3종 유입, 지연, 상류, nz 50–400 | 차수 ≥ 0.8 | 0.92–1.05 |
| TK2, TK3, TK4 | 정상 붕괴 분포; 흡착 붕괴; 닫힌 상자의 붕괴 | 차수 0.8 / 1.6; 1e-12; 1e-12 | 1.04 / 2.20; 3.7e-14; 7.9e-14 |
| TD1, TD2, TD3 | 90°와 30° 회전; Millington–Quirk 확산(차수 ≥ 1.8) | 1e-12; 1.8; 1e-10 | 6.7e-16; 1.996; 7.8e-15 |
| TW1 중앙 | Wexler의 띠 선원(식 91a, 그의 예제 7로 확인) | 차수 ≥ 1.6 | 1.64 |
| TX1, TX1B, TX2 | 침투, 배수, 증발을 독립된 선의 방법 해와 비교 | 차수 ≥ 0.7 | ≥ 0.87 |
| TT1 (a), (c), TT2, TT3 | Courant 한계; 같은 조건끼리; 나눈 단계; 부분 단계 수 | 등록대로 | 충족 |
| TP1 | 마른 절점의 퇴적과 그 용해 | 1e-12 | ≤ 5.6e-16 |
| H1, H3, H4 | 보지 않은 경우에서 가로 비 | 25 % 이내 | −1.4 %, −8.4 %, +3.6 % |

### 등록 기준과 어긋난 항목

용질을 거의 주고받지 않는 해석에서 SM1의 결손은 저장량 자체의 반올림 오차입니다. Courant 한계를 고정하고 흐름
단계를 h에 비례하게 하면 후진 Euler의 오차가 h에 1차이며 고운 메시에서 앞섭니다. 상류 기법의 가로 분산은 TW1과
TW2의 작은 가로 분산보다 크며, 요소의 모양에 따라 달라집니다. 각 항목은 등록한 기준을 그대로 두며, 시험은 측정값을
여유를 두어 확인합니다.

- TM1(SM1 ≤ 1e-11): TE1(5.28e-10)과 nz 100, 200의 TX2(상류 1.03e-11, 1.57e-11; nz 200 중앙 1.30e-11)에서 등록 기준
  미충족. 100 eps 하한은 이 값을 바꾸지 않습니다.
- Courant 0.05의 중앙 이류로 TA1, TA2, TK1: 등록 차수 ≥ 1.6, 미충족(첫 시각 1.33–1.39). 부분 단계를 h²에 비례하게
  하면 차수는 2.03입니다(TA2c).
- 상류 TW1: 등록 차수 ≥ 0.8, 미충족(0.67, 0.61). TW2: 두 가로 퍼짐의 차이 1.83, 등록은 3.78(가장 고운 오차의
  5배)보다 큼, 미충족.
- TT1 (b): 60 s 흐름 단계 해석의 10 % 이내로 등록, 미충족(−18.1 %, −14.7 %; 그 해석의 시간 오차가 더 큼).
- H2(흐름 방향으로 두 배 긴 칸에서 가로 비): 25 % 이내로 등록, 미충족(−49 %).

## 한계

- 한 방향: 용질은 밀도, 점성, 투수 계수를 바꾸지 않습니다. 용해도 한계 없음: 증발은 한없이 농축합니다(가장 큰 농도를
  보고). 지표 저류나 혼합층 없음: 거부된 비는 비의 농도로 유출됩니다.
- 흐름을 따라, 그리고 가로질러 상류 수치 분산; 중앙 이류의 진동; 유속 제한자 없음. 후진 Euler, 시간 1차; 부분 단계는
  오차 추정이 아니라 Courant 한계를 따릅니다.
- `theta_s`를 공극률로 쓰는 Millington–Quirk; 선형 평형 흡착; 딸 생성물 없는 1차 붕괴; 집중 질량만; 공유 절점의
  이름별 유량은 메시에 따라 달라짐(흐름과 같음).
