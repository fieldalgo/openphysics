# 이름 있는 영역별 구간 상수 재료

[English original](../../../../../packages/galerkin/multimaterial.md)

정상·과도 열전도, 정적 탄성, 처방 온도 기계단계, 정상·과도 열→역학 워크플로는 2D
메시의 이름 있는 영역마다 다른 재료를 줄 수 있습니다.
이 문서는 공통 입력 규칙, 각 계약과 그 독립 검증을 담습니다. 다른 물리는 검증되는
대로 이 문서에 추가하며, 그 전까지 각 문서는 균질 재료 하나만 받는다고 적습니다.

## 입력 규칙

각 재료 물성 인자는 다음 중 정확히 하나를 받습니다.

| 형태 | 의미 |
| --- | --- |
| 유한 실수 스칼라 | 균질 재료 하나(원래 계약, 변경 없음) |
| `{영역 이름: 스칼라}` | 영역마다 값 하나. 키는 `mesh.region_names`와 정확히 같아야 함 |

```python
from galerkin.mesh import layered_rectangle_mesh
from galerkin.thermal import solve_steady_heat

mesh = layered_rectangle_mesh([0.02, 0.05], 0.02, [4, 6], 4, ["steel", "foam"])
dirichlet = {int(i): 400.0 for i in mesh.boundary["left"]}
dirichlet.update({int(i): 300.0 for i in mesh.boundary["right"]})
result = solve_steady_heat(
    mesh,
    thermal_conductivity={"steel": 45.0, "foam": 0.04},   # W/(m K)
    heat_source_density={"steel": 2e5, "foam": 0.0},      # W/m^3
    prescribed_temperature=dirichlet,
)
```

- 영역 이름은 `Mesh.region_names`에서 옵니다: `disk_mesh`,
  `layered_rectangle_mesh`, `layered_annulus_mesh`, 또는 gmshio로 읽은 gmsh 물리
  그룹. `mesh.regions`는 삼각형마다 영역 번호 하나를 가집니다.
- 빠진 이름, 모르는 이름, 문자열이 아닌 키, 물성 자체 검사(예: k <= 0)를 통과하지
  못한 값은 해당 영역 이름을 담은 `ValueError`를 냅니다. 영역 정보가 없는 메시에
  매핑을 주면 거부합니다.
- 물리 API는 맨 삼각형별 배열을 받지 **않습니다**. 길이 M 수열은 벡터·텐서 입력과
  구분되지 않고, 원래 계약도 그런 수열을 거부합니다. 저수준 조립 함수
  (`assemble_stiffness`, 전자기 모드 해석기의 `eps_r`)는 지금처럼 삼각형별 배열을
  받습니다.
- 단위는 스칼라 인자의 단위와 같습니다. 매핑은 단위를 바꾸지 않습니다.
- 스칼라 입력은 원래 코드 경로를 따르므로 균질 결과는 비트 단위로 같습니다. 모든
  영역에 같은 값을 준 매핑은 스칼라와 같은 배열을 냅니다(열: 동일, 탄성: 삼각형별
  구성 행렬 축약의 합산 순서가 달라 상대 1e-12 이내).

재료 물성은 삼각형 안에서 상수입니다. 경계면은 요소 변 위에 있어야 합니다(위
생성기들처럼 영역 경계를 따르는 메시). 삼각형을 가로지르는 영역은 표현할 수 없습니다.

## 정상 열전도

`galerkin.thermal.solve_steady_heat`는 영역별 `thermal_conductivity` k > 0(W/(m K))와
영역별 상수 `heat_source_density` Q(W/m^3)를 받습니다. 스칼라와 기존 좌표 콜백 Q는 그대로
입니다. 약형식은 k와 Q가 삼각형마다 상수인 것 말고는 같습니다.

```text
K_ij = sum_e k_e integral_e grad(N_i).grad(N_j) dA,   f_i = sum_e Q_e integral_e N_i dA
heat_flux_e = -k_e grad(T_h) on triangle e
```

온도는 연속입니다(P1). 정확해의 수직 열유속은 경계면에서 연속이고 기울기는 열전도율
비만큼 뜁니다. 요소 상수 P1 열유속은 이를 극한에서만 만족하며 점프는 O(h)입니다.
완전 열접촉을 가정합니다: 접촉 저항도 경계면 열원도 없습니다. 경계 조건, 반력,
수지 검사는 [thermal_steady2d](thermal_steady2d.md)와
[thermal_flux_robin](thermal_flux_robin.md)과 같습니다.

## 독립 정답

`refsol.thermal_multilayer`는 닫힌 형태 두 개를 계산하며 NumPy만 import합니다.

- `layered_slab(points, *, position, thermal_conductivity, prescribed_temperature,
  heat_source_density=None)`: `position` x_0 < x_1 < ... < x_n의 직렬 벽, 층마다 k_i와
  균일 Q_i, x_0와 x_n의 `prescribed_temperature` (T_L, T_R). 열유속 q(x) = q_0 + Q의 적분, T' = -q/k이며 q_0는 T(L)에서
  정해집니다. 열원이 없으면 직렬 열저항 q_0 = (T_L-T_R)/sum(L_i/k_i)입니다.
- `composite_cylinder(points, *, position, thermal_conductivity, prescribed_temperature,
  heat_source_density=None)`: `position` r_0 < ... < r_n의 동심 껍질, k_i와 Q_i,
  r_0와 r_n의 `prescribed_temperature` (T_i, T_o). r q_r = C + Q r dr의 적분이고 각 껍질에서
  T = A_i - (C + offset_i) ln(r)/k_i - Q_i r^2/(4 k_i)입니다.

정답 시험은 유한차분만으로 각 층의 푸리에 법칙과 에너지 수지, 모든 경계면의 온도·
열유속 연속, 경계값, 열원 없는 직렬/로그 열저항 공식, 열유속의 반경 방향, 단일층
교과서 공식을 확인합니다. 선택 인자 `layer=`는 층의 닫힌 형태를 해석적 연장으로
계산하므로, 곡선 경계면 바로 바깥에 놓인 다각형 메시 삼각형의 점을 그 삼각형 자신의
재료로 비교합니다.

## 수용 기준(비교 전에 고정)

`tests/galerkin/test_thermal_multimaterial.py`:

| 경우 | 메시 | 기준 |
| --- | --- | --- |
| 균일 매핑 대 스칼라 | 2영역 사각형 | 모든 결과 배열 동일 |
| 3층 벽, 열원 없음(k 15/0.8/45) | 층상 사각형 | 절점 T 오차 <= 420 K의 1e-10, 모든 층 열유속 같음, 좌우 반력 = 정확한 q·높이(1e-10) |
| 3층 벽, 열원 Q 2e5/-3e4/6e5 | 층상 사각형, n=1,2,4,8 | 마지막 두 구간에서 T L2 차수 >= 1.8, 열유속 L2 차수 >= 0.9, 양쪽에서 잰 변분 경계면 열유량이 정확값의 1e-9 이내 |
| 3껍질 원통, k 50/0.25/16, Q 1e6/0/-2e5 | 층상 원환, n=1,2,4,8 | T L2 차수 >= 1.8, 열유속 L2 차수 >= 0.9, 경계면 열유량 차수 >= 1.8, 평균 수직 열유속 점프 차수 >= 0.9(마지막 두 구간) |
| 잘못된 영역 | — | 빠짐/모름/양수 아님/비유한/복소/불리언/수열 값, 정수 키, 맨 배열, 영역 정보 없음, 범위 밖 영역 번호는 `ValueError` |

오차는 삼각형마다 독립 8x8 Duffy 적분으로 계산합니다. 변분 경계면 열유량은 한쪽
영역 자신의 강성·하중 잔차를 경계면 절점에서 더한 값입니다.

기준을 처음 실행했을 때 관측값(Linux, Python 3.12):

| 양 | n=1 → 2 → 4 → 8 | 차수 |
| --- | --- | --- |
| 벽 T L2 (K m) | 8.77e-3, 2.24e-3, 5.63e-4, 1.41e-4 | 1.97, 1.99, 2.00 |
| 벽 열유속 L2 (W/m) | 26.1, 13.4, 6.76, 3.39 | 0.96, 0.99, 1.00 |
| 벽 경계면 열유량(상대) | 2.5e-13, 2.6e-13, 2.0e-13, 1.5e-13 | 반올림 오차 |
| 원통 T L2 (K m) | 5.40e-2, 1.35e-2, 3.39e-3, 8.47e-4 | 2.00, 2.00, 2.00 |
| 원통 열유속 L2 (W/m) | 19.0, 9.41, 4.70, 2.35 | 1.01, 1.00, 1.00 |
| 원통 경계면 열유량(상대) | 8.5e-3, 2.1e-3, 5.3e-4, 1.3e-4 | 2.00, 2.00, 2.00 |
| 원통 수직 열유속 점프(상대) | 0.186, 0.092, 0.046, 0.023 | 1.01, 1.00, 1.00 |

벽 문제는 y에 무관하므로 P1 절점값과 변분 경계면 열유량이 정확합니다. 원통의 경계면
열유량은 내접 다각형 때문에 2차로 수렴합니다. 실행:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q -s \
  tests/galerkin/test_thermal_multimaterial.py \
  tests/refsol/test_thermal_multilayer_reference.py
```

## 정적 탄성

`galerkin.elasticity.solve_elasticity`는 `youngs_modulus`(Pa)와 `poisson_ratio`를
각각 스칼라 또는 영역 매핑으로 받습니다. 하나는 스칼라, 다른 하나는 매핑이어도 됩니다.
영역마다 E > 0, -1 < nu < 0.5여야 하며 `plane`('stress' 또는 'strain')은 모든 영역에
적용됩니다. 요소 행렬은 영역 자신의 `D_e`로 `K_e = A_e B_e^T D_e B_e`이고, 보고하는
응력은 `D_e` 곱하기 요소 변형률입니다. 체적력, 견인력, 처방 변위, 반력, 잔차 검사는
그대로입니다([elasticity2d](elasticity2d.md), [elasticity_traction](elasticity_traction.md)).
완전 접합을 가정합니다: 변위는 연속이고, 경계면을 가로지르는 견인력 `sigma.n`은 극한에서만
연속입니다(요소 상수 P1 응력의 O(h) 점프). 이종 재료 자유단의 경계면 응력 특이성은
물리적이며 이 요소로 분해하지 않습니다.

`refsol.elasticity_multilayer`(NumPy만 사용)는 정확한 상태 세 가지를 줍니다.

- `laminate_axial(points, *, position, youngs_modulus, poisson_ratio, strain_xx,
  plane)`: 하중 방향에 수직으로 쌓은 층(`position`은 첫 면을 포함한 y_0 < ... < y_n),
  균일 축 변형률, 자유면. 변위는 연속
  구간 선형이고 층마다 sigma_xx = E' eps(평면 응력 E' = E, 평면 변형률 E/(1-nu^2)).
- `series_bar(points, *, position, youngs_modulus, poisson_ratio, stress_xx, plane)`:
  균일 sigma_xx 아래 직렬 층. 모든 층의 측면 변형률이 같을 때만
  정확합니다(평면 응력 nu/E 같음, 평면 변형률 nu(1+nu)/E 같음). 그 밖의 자료는 실제 해가
  경계면 특이성을 가지므로 거부합니다.
- `composite_cylinder(points, *, position, youngs_modulus, poisson_ratio, plane,
  gauge_pressure, linear_expansion_coefficient=None, temperature_change=None)`:
  반지름 `position` r_0 < ... < r_n의 동심 껍질에 (안, 밖) 계기압 쌍을 가함,
  껍질마다 u_r = A_i r + B_i/r,
  변위와 반경 응력 연속. 2n개 계수는 작은 밀집 선형계로 구합니다.

정답 시험은 변위의 중심차분으로 등방 법칙, 응력의 중심차분으로 직교좌표 평형, 경계면의
변위·반경 견인력 연속, 무견인·압력 경계, Voigt 합력, 단일 껍질 교과서 Lamé 공식을
확인합니다.

| 경우 | 메시 | 기준 |
| --- | --- | --- |
| 균일 매핑(둘 다 또는 E만) 대 스칼라 | 2영역 사각형 | 변위·변형률·응력·반력 상대 1e-12 이내 |
| 적층판, E 70/3/200 GPa, nu .33/.4/.29, 두 평면 | 층상 사각형 | 절점 변위 <= eps·H의 1e-10, 응력 <= 1e-9, 위쪽 반력 = Voigt 합력(1e-10) |
| 측면 변형률이 맞는 직렬 막대, 두 평면 | 층상 사각형 | 변위 상대 <= 1e-9, 응력 = (s,0,0)(1e-8) |
| 복합 원통 E 200/3/70 GPa, nu .3/.38/.33, p_i 40 MPa, p_o 5 MPa, 두 평면 | 층상 원환, n=1,2,4,8 | 마지막 두 구간에서 변위 L2 차수 >= 1.8, 응력 L2 차수 >= 0.9, 평균 반경 견인력 점프 차수 >= 0.9; 대칭점 반력 <= 내압 하중의 1e-8 |
| 잘못된 영역 | — | 빠진/모르는 이름, E <= 0, (-1, 0.5) 밖의 nu, 비유한·복소 값, 맨 배열, 잘못된 plane, 영역 정보 없는 매핑은 `ValueError` |

처음 실행했을 때 관측값(n=1 → 8):

| 양 | 평면 응력 | 평면 변형률 |
| --- | --- | --- |
| 변위 L2 (m^2) | 4.17e-8 → 7.06e-10, 차수 1.91, 1.98, 1.99 | 5.33e-8 → 9.35e-10, 차수 1.87, 1.97, 1.99 |
| 응력 L2 (Pa m) | 5.54e5 → 7.28e4, 차수 0.95, 0.99, 1.00 | 6.62e5 → 8.90e4, 차수 0.92, 0.98, 0.99 |
| 반경 견인력 점프(상대) | 1.47 → 0.187, 차수 0.97, 1.00, 1.00 | 1.67 → 0.215, 차수 0.95, 1.00, 1.00 |
| 대칭점 반력(상대) | <= 1.9e-14 | <= 7.2e-15 |

강철과 알루미늄 사이의 무른 에폭시 껍질(E 3 GPa) 때문에 성긴 메시에서 요소 상수 견인력
점프가 크며, 세분할 때마다 절반으로 줄어듭니다.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q -s \
  tests/galerkin/test_elasticity_multimaterial.py \
  tests/refsol/test_elasticity_multilayer_reference.py
```

## 열탄성과 열→역학 연성

`galerkin.thermoelasticity.solve_thermoelasticity`는 `linear_expansion_coefficient`(1/K),
`youngs_modulus`, `poisson_ratio`를 각각 스칼라 또는 영역 매핑으로 받습니다. 매핑이
하나라도 있으면 삼각형 e는 자신의 `D_e`와 열응력 계수(평면 응력 E/(1-nu), 평면 변형률
E/(1-2nu))를 쓰고, 요소 절점의 열 변형률은 `alpha_e (T - T_ref)`입니다. 열 하중, 중심
값, `stress_zz`/`strain_zz`, 축약 물리 에너지도 같은 삼각형별 값을 씁니다. 결과는 각
재료를 float 또는 `{영역 이름: float}` 사본으로 돌려줍니다. 모두 스칼라인 호출은 원래
코드 경로를 그대로 씁니다.

`galerkin.thermal_mechanical.solve_steady_thermoelasticity`는 `thermal_conductivity`,
`youngs_modulus`, `poisson_ratio`, `linear_expansion_coefficient`, 상수 `heat_source_density`에
매핑을 받습니다. `input` 단계에서 검증하고 열·기계 단계로 넘깁니다. manifest는 재료를
정렬된 사전으로, 영역별 열원을 `{'kind': 'per_region', 'value': ...}`로 기록하며 스칼라
재료는 float로 남습니다. `galerkin.transient_thermal_mechanical`도 같은 기계 매핑을
받습니다(영역별 과도 열전도는 별도 단계).

**정답.** 껍질별 `linear_expansion_coefficient`와 `temperature_change` 행 (a_i, b_i), dT = a_i +
b_i ln(r/r_0)를 준 `refsol.elasticity_multilayer.composite_cylinder`: 각 껍질에서
u_r = kappa_i I(r)/r + A_i r + B_i/r, I = s dT ds의 적분,
kappa_i = beta_i/(lambda_i+2 mu_i)(평면 변형률 beta = (3 lambda + 2 mu) alpha,
평면 응력 E alpha/(1-nu)). 정답 시험은 Timoshenko-Goodier 두꺼운 원통 열응력(온도
적분을 독립 Gauss 적분으로 계산), 단일 재료 균일 가열의 무응력, 유한차분 평형·연속을
재현합니다. 열원 없는 정상 열전도는 각 껍질에서 정확히 dT = a_i + b_i ln(r/r_0)이므로
연성 문제는 두 정답으로 만든 정확해를 가집니다.

바이메탈 띠(Timoshenko 1925)는 보 이론 결과입니다. 자기 끝면 표면하중 아래에서만 정확한
평면응력 장이며, [공개 벤치마크](public_benchmarks.md)는 그렇게 수용 기준 정답으로
씁니다(자유단은 끝 영역 밖에서 대조).

| 경우 | 메시 | 기준 |
| --- | --- | --- |
| 균일 alpha 매핑(E, nu는 스칼라 또는 매핑) 대 스칼라 | 2영역 사각형, 비균일 T, 견인력 | 모든 장과 에너지 상대 1e-12 이내 |
| 열팽창 불일치: alpha 12/70/23 x1e-6 1/K, E 200/3/70 GPa, nu .3/.38/.33, 균일 +120 K, 자유면, 두 평면 | 층상 원환, n=1,2,4,8 | 마지막 두 구간에서 변위 L2 차수 >= 1.8, 응력 L2 차수 >= 0.9, 평면 변형률 sigma_zz 차수 >= 0.9; 대칭점 반력 <= 1e-9 |
| 정상 열→역학 연성: k 45/0.25/200 W/(m K), 안 420 K, 밖 300 K, 같은 역학, 두 평면 | 층상 원환, n=1,2,4,8 | 온도 L2 차수 >= 1.8, 변위 >= 1.8, 응력 >= 0.9, 평면 변형률 sigma_zz >= 0.9 |
| 매핑을 쓴 과도 단계 | 2영역 사각형 | 각 단계가 영역별 기계단계 직접 호출과 정확히 같음 |
| 잘못된 영역 | — | 빠진/모르는 이름, 비유한 alpha, E <= 0, nu = 0.5, 잘못된 plane은 `ValueError`; 워크플로는 `input` 단계 `WorkflowStageError` |

처음 실행했을 때 관측값(n=1 → 8):

| 양 | 평면 응력 차수 | 평면 변형률 차수 |
| --- | --- | --- |
| 불일치 변위 L2 | 1.94, 1.98, 2.00 | 1.89, 1.97, 1.99 |
| 불일치 응력 L2 | 0.98, 0.99, 1.00 | 0.96, 0.99, 1.00 |
| 불일치 sigma_zz L2 | —(0) | 0.92, 0.98, 0.99 |
| 연성 온도 L2 | 2.00, 2.00, 2.00 | 2.00, 2.00, 2.00 |
| 연성 변위 L2 | 1.93, 1.98, 2.00 | 1.89, 1.97, 1.99 |
| 연성 응력 L2 | 0.98, 0.99, 1.00 | 0.95, 0.99, 1.00 |
| 연성 sigma_zz L2 | —(0) | 0.93, 0.98, 1.00 |

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q -s \
  tests/galerkin/test_thermoelastic_multimaterial.py
```

## 과도 열전도

`galerkin.transient_heat.solve_transient_heat`는 `thermal_conductivity`(W/(m K)),
`volumetric_heat_capacity`(J/(m^3 K)), 상수 `heat_source_density`(W/m^3)를 스칼라 또는 영역
매핑으로 받습니다. Q 콜백은 그대로입니다. 일관 질량 `M_e = c_e A_e/12 [[2,1,1],[1,2,1],[1,1,2]]`와
강성은 삼각형마다 자기 값을 쓰며, backward Euler, offset, 보정, 모든 잔차·수지 검사는
그대로입니다([transient_heat](transient_heat.md)). 결과는 `thermal_conductivity`와
`volumetric_heat_capacity`를 float 또는 `{영역 이름: float}` 사본으로 기록합니다.

**정답.** `refsol.transient_heat_multilayer.LayeredWall`: 양끝 온도가 고정된 층상 벽,
T = T_s(x) + sum A_m X_m(x) exp(-lambda_m t). X_m은 X와 k X'가 연속인
-(k X')' = lambda c X의 해입니다. m번째 고유값은 전달 행렬 해의 내부 영점 개수로
이분법을 해서 구하며, 영점 개수는 층마다 Prüfer 위상으로 정확히 셉니다(Sturm 진동
정리). 그래서 두 근이 아무리 가까워도 건너뛰지 않습니다. 초기장을 T_s + sum A_m X_m으로
주면 유한 급수가 정확해입니다. 정답 시험은 단일층 사인 고유값, 2층 특성방정식, m번째
모드의 내부 영점이 정확히 m개인지, 독립적인 고운 1D 유한요소 고유값 풀이와의 일치(상대
1e-4; 시험 벽과, 근이 몰리는 폼/구리/폼 샌드위치 k 0.03/400/0.03), c 가중 직교성,
경계면 연속, 유한차분으로 PDE와 푸리에 법칙, 경계값, 정상 극한을 확인합니다.

첫 버전은 고정된 sqrt(lambda) 격자에서 근 구간을 잡았는데, 검토에서 격자 간격보다 가까운
두 근(대비가 큰 샌드위치 벽)을 건너뛸 수 있음이 드러났습니다. 시험 벽은 영향이 없었고
아래 기록 결과도 그대로입니다.

| 경우 | 메시 / 시간 | 기준 |
| --- | --- | --- |
| 균일 매핑(k, c, Q) 대 스칼라 | 2영역 사각형 | 모든 이력 배열 동일 |
| 독립 밀집 영역별 M·K로 본 BE 단계 | 2층 사각형, 다른 시간 간격 | 자유 잔차 <= 1e-9, 반력·열량 일치 |
| 강철/단열재 벽 10 + 20 mm, k 45/0.5, c 3.6e6/1.2e6, 양끝 400/300 K, 모드 셋 A = 60/-25/10 K | 층상 사각형 [n, 2n] x n, n=1,2,4,8; dt = 1/32 s, 120 s까지; 10, 40, 120 s 관측 | 모든 관측 시각에서 마지막 두 구간 T L2 차수 >= 1.8, 열유속 L2 차수 >= 0.9; n=8에서 dt를 절반으로 하면 모든 오차 변화 <= 5% |
| 벽 B: 15 + 15 mm, k 2/1, c 4e6/1e6, 양끝과 모드 동일 | 층상 사각형 [n, n] x n, n=1,2,4,8; 시간과 기준 동일 | 강철/단열재 벽과 같은 기준 |
| 틀린 영역 물성: 벽 B 각 층의 k와 c를 하나씩 두 배 | 벽 B, n=4와 n=8 | 아래 참고 |
| 잘못된 영역 | — | 빠진/모르는 이름, k나 c <= 0, 비유한 Q, 맨 배열, 영역 정보 없는 매핑은 `ValueError`; 실수가 아닌 영역 값은 영역 이름이 붙은 메시지 |

벽 기준의 첫 실행은 [2n, 4n] 분할과 dt = 1/8 s였습니다. 공간 차수는 통과했지만(T
1.84-2.61, 열유속 0.98-1.05) dt/2 비교에서 가장 고운 메시의 온도 오차가 12%, 22%,
35% 바뀌어 시간 오차가 공간 오차와 분리되지 않았으므로 그 구성은 실패입니다. BE 오차가
dt에 비례하므로 메시를 성기게, dt를 1/4로 줄인 현재 구성의 관측값:

| 시각 | T L2 차수(n=1→8) | 열유속 L2 차수 | dt/2 변화(T, 열유속) |
| --- | --- | --- | --- |
| 10 s | 2.10, 1.84, 1.97 | 1.19, 0.99, 1.00 | 0.69%, 0.015% |
| 40 s | 2.15, 1.88, 1.99 | 1.08, 1.03, 1.01 | 1.06%, 0.020% |
| 120 s | 2.12, 1.95, 2.02 | 1.46, 1.05, 1.01 | 1.36%, 0.017% |

이 벽의 강철층은 전도도/두께(k/d = 4500 W/(m^2 K))가 단열재의 180배라 디리클레 온도에
가깝게 머뭅니다. 검토에서 이 기준이 강철 물성에 둔감하다는 점이 드러났습니다. n=4에서
재어 보면 강철 k나 c를 두 배로 해도 온도 오차는 최대 2.4% 바뀌고, 단열재 k나 c를 두 배로
하면 2.1배에서 28배 커집니다. 벽 B(전도도/두께 133과 67 W/(m^2 K), 면적당 열용량 6e4와
1.5e4 J/(m^2 K))가 이 빈틈을 메웁니다. 기준은 첫 실행 전에 정했고 통과했습니다:

| 시각 | T L2 차수(n=1→8) | 열유속 L2 차수 | dt/2 변화(T, 열유속) |
| --- | --- | --- | --- |
| 10 s | 2.16, 1.82, 1.96 | 1.16, 0.95, 0.99 | 0.29%, 0.004% |
| 40 s | 2.36, 1.85, 1.97 | 1.16, 0.99, 1.01 | 0.48%, 0.011% |
| 120 s | 2.31, 1.96, 2.00 | 1.20, 1.01, 1.00 | 0.56%, 0.004% |

벽 B 틀린 물성 검사. 기준 1(첫 실행 전에 고정): n=4에서 어느 관측 시각이든 T 오차가
5배 이상 커질 것. 가벼운 층의 c에서 실패했습니다(2.75배). 그 층은 벽 열용량의 5분의
1만 가지므로, 두 배로 해도 T가 n=4 이산화 오차의 5배만큼 움직이지 않습니다. 기준 2(그
실패 뒤, 실행 전에 고정): 틀린 물성이 마지막 구간의 수렴 기준을 깨고(어느 관측 시각의 T
차수가 1.8 미만) n=8 T 오차를 5배 이상 키울 것. 시험은 네 경우 모두에 기준 2를, 기준 1을
통과한 세 경우에 기준 1을 검사합니다.

| 두 배로 한 물성 | n=4 오차 비(최대) | n=8 오차 비(최대) | 마지막 구간 최저 T 차수 |
| --- | --- | --- | --- |
| k, 무거운 층 | 6.15 | 23.0 | 0.10 |
| k, 가벼운 층 | 22.7 | 88.0 | 0.04 |
| c, 무거운 층 | 16.5 | 69.2 | -0.77 |
| c, 가벼운 층 | 2.75(기준 1 실패) | 12.2 | -0.15 |

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q -s \
  tests/galerkin/test_transient_heat_multimaterial.py \
  tests/refsol/test_transient_heat_multilayer_reference.py
```

## 레퍼런스 도구 비교

수용 여부는 위의 해석 기준이 정합니다. 그와 별도로 같은 문제를 scikit-fem 12.0.2
(BSD-3-Clause)로도 풀었습니다. 두 도구의 일치는 코드 대 코드 근거이지 수렴 근거가 아닙니다.

- CI에서 `tests/galerkin/test_crosscheck_skfem_multimaterial.py`가 세 영역 벽을 같은 메시와 같은
  삼각형별 값으로 두 도구에서 풉니다: 정상 열전도, 두 평면의 탄성과 열탄성, backward Euler
  과도 열전도. 온도·변위·열유속·응력이 1.6e-12 이내로 일치하며 기준은 1e-9입니다
  ([레퍼런스 비교](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/reference-comparisons.md)).
- 별도 연구(2026-10-19)에서 정상 열전도, 탄성, 열탄성, 강철/단열재 벽 과도 기준 문제를 네 메시
  수준 모두에서 반복했습니다. 벽 B와 영점 개수 고유값 탐색을 넣기 전 코드였으므로, 벽 B와 그
  잘못된 물성 검사는 아직 도구 비교가 없습니다. 같은
  메시 P1 필드는 1.4e-12(온도·변위), 6.2e-11(열유속·응력) 이내로 일치했습니다. 같은
  refsol 정답에 대한 scikit-fem P2 결과가 정답을 확인했습니다: 직선 변 고리 메시에서는 다각형
  형상 때문에 P2가 약 2차에 머물고, 곡선 형상의 isoparametric P2는 약 3차에 이릅니다. 열원이
  있는 층상 벽(dt = 1/4 s)에서는 scikit-fem P2도 가장 고운 메시에서 공간 차수를 잃었고 시간
  Richardson 외삽으로 되찾았으므로, 그 구성은 공간 이산화가 아니라 backward Euler 시간 오차가
  지배했습니다.

## 한계

- 영역별 구간 상수만: 영역 안에서 자리에 따라 변하는 열전도율과 이방성 텐서 없음. 열전도율은
  [온도를 따를 수 있음](thermal_nonlinear_conductivity.md).
- 접촉 저항·경계면 열원 없음.
- 혼합 정식화 없음: 균질 해석기처럼 거의 비압축성인 영역은 평면 변형률에서 locking.
- 온도 의존 탄성 물성 없음, 기준 온도는 값 하나.
- simcase 정상·과도 열전도 문서는 이름 있는 재료 영역을 받습니다
  ([thermal_regions2d](../simcase/thermal_regions2d.md)). [탄성·열탄성 문서](../simcase/mechanics2d.md)도 그렇습니다.
