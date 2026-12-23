# 참여 매질의 열복사(2D)

[English](../../../../../packages/galerkin/participating_radiation.md)

`galerkin.participating_radiation`은 복사를 흡수·방출·산란하는 매질 속의 회색 열복사를 단독으로, 또는 정상
열전도와 함께 풉니다. 매질은 셋째 축을 따라 변하지 않지만 복사의 방향은 3차원입니다.

> **굴절률은 1입니다.** 방출은 굴절률의 제곱에 비례합니다. 굴절률이 약 1.5인 유리는 이 모듈의 계산보다 약
> 2.25배 많이 방출합니다. 유리 같은 조밀한 매질에는 쓰지 마십시오.

빈틈을 건너는 표면 사이의 복사는 [함체 복사](enclosure_radiation.md), 주위로 나가는 복사는
[표면 복사](thermal_radiation.md)입니다.

## API와 단위

```python
from galerkin.mesh import rectangle_mesh
from galerkin.participating_radiation import (AngularQuadrature, solve_conduction_radiation,
                                              solve_radiative_transfer)

mesh = rectangle_mesh(1.0, 0.2, 20, 4)      # 1 m between the hot and the cold wall
field = solve_radiative_transfer(
    mesh, absorption_coefficient=1.0, scattering_coefficient=0.5,    # 1/m
    radiative_heat_source_density=0.0,                                # radiative equilibrium
    wall_radiation={"left": (0.8, 1000.0), "right": (1.0, 300.0)},             # (emissivity, K)
    symmetry=("top", "bottom"), method="discrete-ordinates",
    quadrature=AngularQuadrature(polar=4, azimuthal=16))
field.temperature, field.incident_radiation, field.wall_rate("left")

heat = solve_conduction_radiation(
    mesh, thermal_conductivity=0.5, absorption_coefficient=1.0,
    prescribed_temperature={"left": 1000.0, "right": 300.0},
    wall_radiation={"left": 0.8, "right": 1.0}, symmetry=("top", "bottom"), method="p1")
```

| 입력 | 계약 |
| --- | --- |
| absorption_coefficient, scattering_coefficient(기본: 없음) | 열적(전 파장, 회색) 계수, 1/m, `>= 0`, 스칼라 또는 영역별. 한 파장에서의 광학 계수가 아닙니다. 산란은 등방입니다 |
| temperature 또는 radiative_heat_source_density | `solve_radiative_transfer`에서 정확히 하나: 매질의 온도 K(`> 0`, 스칼라 또는 절점 값), 또는 매질이 다른 곳에서 받아 복사에 내주는 열 W/m³(0이면 복사 평형. 이때 온도가 미지수이고 흡수는 `> 0`이어야 합니다) |
| wall_radiation | `{태그: (방사율, 온도)}`, 전도와 함께면 `{태그: 방사율}`이고 벽 온도는 그 절점의 온도입니다. 확산, 회색, 불투명 |
| symmetry | 대칭선의 태그. 구분종좌표에서는 수평 또는 수직만, P1에서는 어느 방향이든 됩니다. 대칭선으로는 열이 지나지 않으므로 그 변에 준 열 조건은 태그 이름이 달라도 거부합니다 |
| 바깥 변 | 모두 벽이거나 대칭선이어야 합니다. 아니면 빠진 태그의 이름을 대며 거부합니다 |
| method | `"p1"` 또는 `"discrete-ordinates"`, 기본값 없음 |
| quadrature | 구분종좌표의 `AngularQuadrature(polar=, azimuthal=)`: 셋째 방향 코사인의 `2 polar`점 Gauss–Legendre 규칙을 반으로 접고, 등간격 방위각 `azimuthal`개(4의 배수)를 곱합니다 |
| thermal_conductivity, prescribed_temperature, heat_source_density, inward_heat_flux, convection | [정상 열전도](thermal_steady2d.md)와 같습니다. 열전도율은 영역별 상수 |

이웃한 두 벽은 모서리 절점을 함께 쓰고, 절점의 온도는 하나입니다. 전도와 함께 풀 때 두 벽의 지정 온도가 다르면 거부하므로,
한쪽 벽은 모서리를 뺀 절점으로 지정하거나 대류로 온도를 잡으십시오.

`wall_radiative_heat_rate_per_depth`는 **벽으로 들어갈 때 양수**입니다. `solve_steady_heat`의
`outward_radiative_heat_rate_per_depth`는 부호가 반대로, 물체를 떠나는 열이 양수입니다.

아무 값도 잘라 내지 않습니다. 불연속 요소는 급한 경계에서 0 아래로 내려갈 수 있습니다. 그러면 결과에
`minimum_incident_radiation`과 `negative_node_count`가 남고 `ParticipatingRadiationWarning`이 나옵니다. 복사
평형에서 방사도(sigma T⁴)이 음수인 절점의 온도는 NaN입니다. 얇은 매질에 P1을 쓸 때(평균 소산 계수 × 평균 광선 길이
4A/P가 1 미만)와 셀이 복사 경계층에 비해 거칠 때(`sqrt(3 kappa beta) h > 0.3`)도 같은 경고가 나옵니다. 뒤의 경고는
벽과 모서리 근처의 값에 관한 것입니다. κL = 10에서 정사각형 모서리의 열유속은 이 값이 0.77일 때 7.1%, 0.38일 때 3.4%
어긋나지만, 평균 벽 열유속은 5e-4 안에서 맞습니다.

## 방법 고르기

- **P1**은 확산 방정식 하나를 풉니다. 값싸고, 두꺼운 매질에서 정확해에 다가갑니다. 얇은 매질과 벽 근처에서는
  메시로 나아지지 않는 근사입니다. 정확한 평판 해보다 벽 열유속이 등온 매질에서 7~15%, 복사 평형에서
  0.8~3.3% 큽니다(아래 표 A6).
- **구분종좌표**는 방향마다 전달 방정식을 풉니다. 오차는 메시와 방향 수에 따라 줄고, 둘 다 늘려야 합니다.

**광선 효과(ray effect)**가 구분종좌표의 한계입니다. 뜨거운 흑체 벽 하나가 있는 투명한 정사각형에서 맞은편 벽의
조사는 국소적으로 뜨거운 벽 방출의 15%(4 × 16 방향), 6.9%(8 × 32), 2.4%(8 × 64)만큼 어긋납니다(32 × 32 셀).
메시를 세분해도 없어지지 않습니다. 오차의 부호가 번갈아 바뀌므로 벽 전체의 합은 훨씬 정확합니다.

## 정식화

E = sigma T⁴, 흡수 kappa, 산란 sigma_s, 소산 beta = kappa + sigma_s, 모든 방향으로 적분한 강도 G에 대해:

- 방향 s의 전달: `s·grad I + beta I = kappa E/pi + sigma_s G/(4 pi)`. 매질은 `kappa (4 E − G)`를 잃습니다.
- 벽: 나가는 강도 `eps E_w/pi + (1 − eps) G_w/D`, G_w는 조사.
- P1: `−div(grad G/(3 beta)) + kappa G = 4 kappa E`, Marshak 벽 `q·n = eps/(2 (2 − eps)) (G − 4 E_w)`.
- 전도: `−div(k grad T) + kappa (4 E − G) = Q`. 벽이 흡수한 양에서 방출한 양을 뺀 것이 벽 절점에 들어갑니다.

P1은 연속 1차 요소를 씁니다. 구분종좌표는 상류 변 플럭스를 쓰는 불연속 1차 요소이고, 방향마다 희소 분해를 하나씩
만들어 그 방향이 삼각형을 지나는 순서로 풉니다. E는 절점 sigma T⁴의 1차 보간입니다. D는 pi 대신 쓰는, 방향
집합 자체의 반구 합 `w s·n`입니다. 그래서 등온 함체가 정확한 해이고 모든 변에서 에너지가 보존됩니다. 방출은
`eps D E_w/pi`이고 D/pi − 1만큼 어긋납니다(4 × 32에서 2.5e-3, 8 × 64에서 5.2e-4).

산란과 반사는 P1 연산자를 전처리로 쓰는 GMRES(상대 잔차 1e-12)로 풉니다. 전도가 있으면 정확한 접선의 Newton법을
더합니다. 이때 미지수는 국소 평형에서 벗어난 편차 G − 4E이고 온도마다 다시 풉니다. 매질은 `−kappa (G − 4E)`를
잃으므로 큰 수끼리 빼지 않습니다. 아무것도 방출하거나 흡수하지 않는 연결된 부분(kappa = 0, 모든 벽의 방사율 0)에서는 임의의 상수 강도가
해이므로 0으로 둡니다.

메모리는 셀 수 × 방향 수로 늘어납니다. 삼각형 32 × 32 × 2개와 8 × 64 방향에서 최대 0.43 GB, 코어 하나로 풀이당
3~4 s였습니다(Linux). 전도와 함께 풀 때는 두껍고 산란이 강한 매질이 가장 비쌉니다. 광학 두께 1e3, 알베도 0.99에서
스윕이 387번 필요했습니다.

## 한계

평면 2D, 정상, 회색, 굴절률 1, 등방 산란, 불투명 확산 벽만 다룹니다. 메시 안의 불투명 고체, 온도 의존 열전도율,
JAX·PyTorch 값은 지원하지 않습니다. Studio 화면은 없습니다. 문서 종류는
[`thermal.participating_radiation2d`](../simcase/participating_radiation2d.md)입니다.

- **매우 두꺼운 셀:** 셀 16개, 광학 두께 1e5(`beta h` = 6e3)에서는 GMRES가 정체해 구분종좌표의 연성 풀이가
  `HeatNewtonError`로 멈춥니다. P1은 이 사례를 풉니다.
- **복사 평형에서는 메시 경고가 나오지 않습니다.** 매질 온도가 미지수이기 때문입니다.
- **P1의 얇은 매질 경고는 메시 전체의 평균을 씁니다.** 두꺼운 영역 옆의 투명한 영역은 잡지 못합니다.
- **대류로 식는 복사 벽:** 절점 온도가 메시의 대각선을 따라 지그재그로 흔들립니다. 세분하면 줄어듭니다.
- **온도는 K입니다.** 섭씨로 적은 값은 알아채지 못합니다.

## 검증

`tests/galerkin/test_participating_radiation.py`의 기준은 해석기를 쓰기 전에 등록했습니다. 정확해는
`refsol.participating_radiation`에 있습니다. **정사각 함체의 공표된 표는 열어 보지 못했습니다.** 원 논문에 접근할
수 없었고, 열린 논문에는 곡선만 있습니다. 정사각형은 정확한 현 적분, 정확한 대칭 항등식, Monte Carlo 해로
판정합니다. S_N 집합은 polar × azimuthal로 적습니다.

| 기준 | 사례와 기준해 | 측정값 | 기준값 |
| --- | --- | --- | --- |
| A1 | S_N 8 × 32, 차가운 흑체 벽 사이 등온 평판, 광학 두께 0.1, 1, 10, 1 − 2 E₃와 비교 | 1.1e-2, 2.2e-3, 1.7e-3 | 1.5e-2, 4e-3, 4e-3 |
| A2 | 같은 사례를, 같은 방향들을 공간에서 정확히 적분한 값과 비교 | 가장 조밀 ≤ 7.7e-9; 차수 2.99 | 1e-3; ≥ 1.8 |
| A3 | S_N 8 × 32, 복사 평형 평판의 열유속, 정확한 적분방정식과 비교 | 8.5e-4, 4.0e-4, 1.0e-4 | 3e-3 |
| A4 | 같은 사례의 안쪽 점과 벽에서의 방사도(sigma T⁴) | ≤ 1.0e-3; ≤ 1.6e-3 | 2e-3; 5e-3 |
| A5 | P1과 그 닫힌 해, 방사율 (1, 1)과 (0.8, 0.3) | 가장 조밀 ≤ 3.0e-4; 차수 1.99–2.00 | 1e-3; [1.8, 2.2] |
| A6 | P1과 정확한 열유속, 등온과 평형 | +8.4, +14.5, +7.2%; +1.6, +3.3, +0.8% | 기록만 |
| B1 | S_N 8 × 64, 등온 정사각형, κL 0.1, 1, 10: 평균 벽 열유속, 현 적분과 비교 | 7.4e-4, 3.1e-4, 4.8e-4 | 5e-3 |
| B2 | 같은 사례의 벽을 따른 최대 오차, κL 0.1과 1, 8 × 16, 8 × 32, 8 × 64 | 3.5e-2 → 1.7e-2 → 6.6e-3; 2.6e-2 → 1.1e-2 → 8.2e-3 | 감소; 2e-2 |
| B2 | 같은 사례, κL = 10, 32 × 32 셀 | **7.5e-2, 미충족**: 모서리의 경계층이 셀보다 얇습니다(16 × 16에서 1.4e-1) | 2e-2 |
| B3 | 복사 평형 정사각형: 중심의 방사도(sigma T⁴)이 네 벽의 평균 | ≤ 8.2e-14 | 1e-10 |
| B4 | 같은 사례, 광학 변 1, S_N 8 × 64: 뜨거운 벽 열유속, Monte Carlo(0.796332, 표준오차 3.7e-5)와 비교 | 3.9e-4 | 5e-3 |
| B5 | 등온 함체, 기운 불규칙 메시, 방사율 0.2–1, 알베도 0–0.9, 두 방법 | 8.3e-14 | 1e-10 |
| C1 | 얇은 정사각형, κL 1e-3 → 1e-4: 1 − 방출/(4 κ E A)가 열 배 감소 | 10.00(P1), 9.99(S_N) | 10 ± 1 |
| C2 | βL 1e2, 1e3, 1e4의 전도와 복사, 셀 16개, 복사가 열유속의 절반, 알베도 0과 0.99, k + 16 sigma T³/(3 beta)와 비교 | S_N ≤ 6.0e-3, 5.3e-4, 3.9e-5; P1 ≤ 5.7e-3, 4.5e-4, 1.4e-5 | 5e-2, 1e-2, 5e-3 |
| C3 | 투명한 정사각형, 회색 벽 넷, S_N 8 × 64, [시야 인자](enclosure_radiation.md)와 비교 | 3.8e-4 | 1e-2 |
| C5 | 광학 두께 1e2와 1e3의 복사 평형, 셀 16개, 알베도 0과 0.99 | S_N 4.2e-5, 5.3e-6(GMRES 34회, 78회); P1 8.6e-4, 8.7e-5 | 2e-3, 1e-3 |
| D1, D2 | 전도와 복사, N = 1, 0.1, 0.01, 흑체, 그리고 방사율 0.5와 알베도 0.5: 열유속과 가운데 온도 | ≤ 2.2e-4; ≤ 8.8e-4 | 5e-3 |
| D3 | 흡수·산란·방출이 없을 때 `solve_steady_heat`의 온도 | 1.1e-15 | 1e-12 |
| D4 | D1과 D2의 Newton: 흑체 벽 N = 0.1, 0.01과 회색 벽 N = 0.01 | ≤ 5걸음; 차수 2.03, 2.03, 2.02 | ≤ 15; ≥ 1.8 |
| D4 | 나머지 셋: N = 1의 두 사례와 회색 벽 N = 0.1 | ≤ 3걸음이지만 **N = 1에서는 관측할 차수가 없고 N = 0.1에서는 차수 1.76, 미충족**: 출발점이 1e-4 안이라 두세 걸음 만에 반올림에 닿습니다 | ≥ 1.8 |
| E1 | 매질 손실 + 벽 이득, 반력 + 원천, 크기 합에 대한 비, 모든 사례. βL = 1e4는 사후에 충족(아래) | ≤ 2.5e-11 | 1e-10 |
| E2 | 방향 집합의 모멘트 0, 1, 2, 일곱 집합(등록 승인 전에 이미 봄) | < 1e-14 | 1e-14 |
| X1–X8 | 주입한 결함: 산란을 2 pi로 나눔, 반사 없음, 반사를 pi로 나눔, 하류 자취, 확산 계수 1/beta, 벽 이득 누락, 방출 1/4, 틀린 접선 | 모두 잡힘 | 기준의 열 배 |

**βL = 1e4의 E1은 사후 결과입니다.** 엔진의 첫 판은 G를 미지수로 풀었고, κ (4E − G)가 큰 두 수의 작은 차이라서 그
기준에 들지 못했습니다(S_N 7.8e-9, P1 1.3e-9). 그 뒤에 등록한 변경은 G − 4E를 미지수로 쓰고 최대 7.2e-14를
냅니다. 다른 기준의 값은 적힌 자릿수까지 그대로이고 D4만 다릅니다. 첫 판에서는 여섯 사례 중 다섯에서 차수가 보였습니다.
평판의 연성 풀이는 이전의 1.1~2배, 알베도 0.99의 두꺼운 매질에서는 최대 3.3배 걸립니다.

정확한 평판 해는 Rutily, Chevallier, Pelkowski의 10자리 표("K. Schwarzschild's problem in radiation transfer
theory", arXiv astro-ph/0601340)로 수렴하며 구간 400개에서 차이가 2.5e-9~6.7e-7입니다. 교과서의 반올림한
열유속(Howell 외, 7판, 온라인 표 C.1)은 최대 2.1e-4 낮습니다.

[`test_crosscheck_skfem_participating_radiation.py`](../../reference-comparisons.md)는 두 방법을 scikit-fem으로 다시
조립하고 복사를 조밀 풀이로 소거합니다. 온도, 입사 복사, 벽 열률이 기준 1e-9 안에서 일치합니다.

모든 값은 기본 커널과 Haswell 커널(AVX-512 끔)에서 적힌 자릿수까지 같습니다(Linux). 다른 운영체제에서는 돌리지
않았습니다.
