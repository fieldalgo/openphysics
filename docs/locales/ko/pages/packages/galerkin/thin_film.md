# Reynolds 방정식의 얇은 막 유동

[English](../../../../../packages/galerkin/thin_film.md) | **한국어**

`galerkin.thin_film`은 폭에 비해 매우 얇은 막의 압력을 계산합니다. 막이 끊어지는 현상(공동)을 포함한 베어링의 기름, 작은 간격에서 미끄럼이 있는 베어링·슬라이더의 기체,
진동하는 MEMS 판 아래에서 눌리는 공기가 대상입니다. 막의 중간면은 평면 삼각형 메시이고 간격은 입력값입니다. SI 단위입니다. JSON 문서로는 [`flow.thin_film2d`](../simcase/thin_film2d.md)가 실행합니다.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thin_film import solve_liquid_film, solve_squeeze_film

pad = rectangle_mesh(0.05, 0.05, 40, 40)                                              # 50 mm x 50 mm
r = solve_liquid_film(pad, gap=lambda p: 40e-6 - 4e-4 * p[:, 0], dynamic_viscosity=0.02,
                      wall_velocity={"lower": (5.0, 0.0)}, cavitation_pressure=0.0,
                      prescribed_pressure=dict.fromkeys(("left", "right", "bottom", "top"), 0.0))
r.force, r.film_friction_force["lower"], r.outward_volumetric_flow_rate

plate = rectangle_mesh(400e-6, 200e-6, 40, 40)                                         # a MEMS plate over a 2 um gap
s = solve_squeeze_film(plate, gap=2e-6, dynamic_viscosity=1.8e-5, absolute_pressure=101325.0, displacement=1e-9, frequency=1e5,
                       vented_tags=("left", "right", "bottom", "top"), slip_model="first-order", mean_free_path=68e-9)
s.film_stiffness, s.film_damping_coefficient
```

## 방정식

간격 `h`, 점성 `mu`, 두 벽의 평균 속도 `U = (U_lower + U_upper)/2`에 대해:

| 함수 | 방정식 |
|---|---|
| `solve_liquid_film`, `solve_transient_liquid_film` | `div(-(h^3/12 mu) grad p + theta h U) + d(theta h)/dt = 0`, `p >= p_c`, `theta <= 1`, `(p - p_c)(1 - theta) = 0` |
| `solve_gas_film` | `div(-(p h^3 Q/12 mu) grad p + p h U) = 0`, 등온 이상 기체 |
| `solve_squeeze_film` | `div((p_a h^3 Q/12 mu) grad p) + i omega (h p + p_a w) = 0`, 페이저 `exp(-i omega t)`, 정지 상태 기준 |

`theta`는 막 채움 비율, 곧 간격 가운데 액체가 채운 부분입니다. `Q`는 Knudsen 수 `Kn = mean_free_path p_a/(p h)`의 미끄럼 계수로 1, `1 + 6 ((2 - a)/a) Kn`(`"first-order"`, `a`는 적응 계수),
또는 `1 + 9.638 Kn^1.159`(`"veijola"`)입니다.

**공동.** `"mass-conserving"`(기본값, Jakobsson·Floberg·Olsson)은 액체를 잃지 않으면서 막이 끊어졌다가 다시 생기게 합니다. `"reynolds"`(Swift·Stieber)는 `p >= p_c`만 지킵니다. 발표된 베어링 표가 이 조건을
쓰지만 끊어진 구역에서 액체를 만들어 내며, 이때 `balance_residual`이 그 양을 알려 줍니다. `"none"`은 어떤 압력이든 허용하고 -101325 Pa 아래에서 경고합니다. 이 한계는 압력을 대기압 기준(게이지)으로 본 것이므로, 절대 압력을 쓰면 음수 값을 직접 확인하십시오.

## 입력

- `gap`: 스칼라, 절점 값, 점의 콜백, 또는 영역별 표. 영역 사이에서 값이 뛸 수 있습니다(계단 베어링). **공간에 고정된 값입니다.** 간격의 변화를 만드는 벽이 그 모양을 지니고 움직이면
  `gap_moves_with="lower"` 또는 `"upper"`로 밝혀야 하며, 그러면 `dh/dt = -U . grad h` 항이 영역 사이 틈의 단차까지 포함해 더해집니다. 밝히지 않으면 부호나 크기가 틀린 답을 얻습니다.
  `film_gap_rate`는 그 밖의 `dh/dt`를 줍니다. 둘 다 한 순간의 해이며, `theta`의 변화를 알 수 없는 `"mass-conserving"`에서는 거부합니다. 이때는 간격을 콜백 `(points, t)`나 시각마다 한 행의 절점 값으로 받는
  `solve_transient_liquid_film`을 쓰십시오.
- `wall_velocity`: `{"lower": (Ux, Uy), "upper": (Ux, Uy)}`, m/s. 빠진 벽은 정지해 있습니다.
- `prescribed_pressure`: 변 태그가 적어도 하나 있어야 합니다. 없으면 압력 수준(과 기름의 양)이 정해지지 않아 호출을 거부합니다. 나머지 바깥 변은 막혀 있습니다.
- 공동 압력보다 높은 변은 완전 유막입니다. **공동 압력인 변은 배출만 합니다.** 그곳의 유일한 공급은 벽이 끌고 들어오는 액체이며, `prescribed_film_fraction`으로 달리 밝히지 않으면 가득 찬 것으로 봅니다.
- `periodic_tags`: 서로 평행 이동한 두 변을 잇습니다. `x = R theta`로 편 온둘레 저널 베어링에 씁니다. `film_resultant(mesh, pressure=, direction=)`에 `direction = (cos theta, sin theta)`를 주면 하중 성분을 얻습니다.
  필름이 고리를 따라 도는데 압력을 준 변이 모두 캐비테이션 압력이면 공급이 없습니다. `"mass-conserving"`에서는 필름이 비어 버리므로 계산을 거부합니다. 홈이나 옆변에 더 높은 압력을 주거나,
  필름이 가득 차 있다고 가정하는 `"reynolds"`를 쓰세요.
- `absolute_pressure`는 기체 막의 주위 압력입니다. `force`는 이 압력을 기준으로 하고, 유량은 이 압력에서 잰 값이며, `mean_free_path`도 이 압력에서의 값입니다.

## 결과

절점별 압력과 막 채움 비율, 태그별 `outward_volumetric_flow_rate`, `force`(압력의 적분)와 `moment`, 두 벽의 `film_friction_force`, `balance_residual`, 그리고 경고의 근거가 되는 수 `validity`를 줍니다.
미끄럼이 있으면 벽이 끄는 기체의 전단은 `mu dU/(h (1 + 2 ((2 - a)/a) Kn))`입니다. `"veijola"`는 압력이 미는 유동만 나타내는 법칙이므로 마찰이 `None`입니다. 압착막에서는
`int p w dA = -(k - i omega c) z`이고 `z`는 가장 큰 변위입니다.

## 얇은 막 가정이 깨질 때

다음 경우 결과를 돌려주면서 경고(`ThinFilmWarning`)합니다.

| 수 | 한계 | 이유 |
|---|---|---|
| 간격의 기울기 | 0.3 | 평면 쐐기에서 모델의 유동 저항은 기울기 0.1에서 0.35 %, 0.3에서 3.1 %, 0.5에서 8.1 %, 1에서 27 % 낮습니다(정확한 방사 Stokes 유동) |
| 간격/폭(2 × 넓이/열린 변의 길이) | 0.025 | 열린 변 바깥의 압력을 무시합니다. 판이 간격의 약 1.3배만큼 넓게 작용한다면 이 값에서 감쇠가 약 10 % 달라집니다. 1.3은 2차 인용으로만 본 값입니다 |
| `rho U h^2/(mu L)` 또는 `rho omega h^2/mu` | 1 | 막의 관성. `mass_density`를 줄 때만 검사하며, 아니면 `None`입니다 |
| `rho U h/mu` | 1000 | 난류 가능성(대략의 크기). 역시 `mass_density`가 필요합니다 |
| Knudsen 수 | 0.01, 0.1, 880 | 미끄럼 없음, `"first-order"`, `"veijola"`. `mean_free_path`를 줄 때 검사합니다 |
| 변위/간격 | 0.1 | 압착막은 선형입니다 |
| 셀 Peclet 수(기체) | 2 | 벽이 끄는 기체 플럭스는 중앙 차분입니다. 운동 방향으로, 뒷전 근처부터 세분하십시오 |

## 방법

절점 중심 검사 체적(중선 쌍대) 위의 P1 압력입니다. 압력 항은 삼각형마다 `h^3`의 정확한 평균을 쓴 P1 강성 행렬이고, 벽이 끄는 플럭스는 `h`를 선형으로, `theta`를 상류 절점 값으로 하여 쌍대 면을 지납니다.
절점은 완전 유막이거나 끊어진 상태이며 활성 집합 반복이 이를 정합니다. 따라서 모든 절점의 수지가 반올림 수준에서 맞습니다. 경계는 반복마다 한 셀씩 움직일 수 있어, 끊어진 구역이 긴 고운 메시에서는 값싼 선형 풀이가 수백 번 필요합니다.
기체 막은 정확한 야코비안의 Newton 법을 쓰고, 필요하면 벽 속도를 서서히 올립니다. 압착막은 복소 선형 풀이 한 번입니다.

## 한계

- 열, 압력에 따른 점성, 탄성 벽, 막의 관성, 구멍 뚫린 판, 열린 변의 보정은 없습니다.
- 시간에 따른 기체 막과 기체 베어링의 동특성 계수는 없습니다. 압착막은 균일한 압력의 정지 상태에 대해 선형화한 것입니다.
- `theta`는 셀 크기의 1차이고 경계는 한 셀 안의 어딘가에 있습니다. 과도 풀이는 시간의 1차입니다.
- 힘은 평평한 중간면에 작용하는 압력과 벽의 전단에서 온 것입니다. 기울어진 벽에서는 압력에도 접선 성분 `int p grad h dA`가 있으며, 이는 포함하지 않습니다.

## 검증

기준 G1–G21은 2026-12-23에 모듈이 있기 전에 등록했고, 독립 검토를 거쳐 실행 전에 한 번 고쳤습니다. G9b와 G3의 두 번째 꼴은 그 실행 뒤 두 번째 검토에서 더했으며, 더한 뒤에 처음 실행했습니다. 시험: `tests/galerkin/test_thin_film.py`, 기준값: `tests/galerkin/thin_film_references.py`.

| 기준 | 기준 해 | 한계 | 측정값 |
|---|---|---|---|
| G1 무한 슬라이더, 64셀 | 닫힌 꼴 | 1e-3; 차수 1.9 | 하중 4.5e-4, 마찰 4.6e-5, 유량 4.3e-5; 차수 2.00 |
| G2 계단 베어링 | 닫힌 꼴 | 1e-10 | 충족 |
| G3 `periodic_tags`로 이은 온둘레 저널, 180셀 | Sommerfeld | 2e-3 | 충족 |
| G4 긴 저널, `"reynolds"`, 360셀 | 1D 구적 | 하중 0.5 %, 자세각 0.3°, 파단 1.5셀 | 2.1e-4, 0.002°, 1.33셀 |
| G5 좁은 극한, L/D = 0.02 | Ocvirk | 1 % | 0.44 %, 0.49 %, 0.67 % |
| G6a 유한 베어링, L/D = 0.5와 1, 28행 | Lund·Thomsen, 표 1 | S 3 %와 반올림, 하중 방향 1°, 측면 유량 3 % | 1.2 %, 0.38°, 2.4 % |
| G6b 그 강성과 감쇠, 48개 값 | 같음 | 5 % 또는 0.1 | 가장 큰 차이 0.02 |
| G7 파단과 재형성, 180–1440셀 | 1D 닫힌 꼴 | 하중 1.2 × 셀 크기, 경계 2셀 | 0.009 × 셀 크기, 0.71셀 |
| G9b 열리는 판, 단위 시간당 1600단계(나중에 추가) | 따로 푼 경계 방정식 | 파단까지 중심 압력이 변 압력의 1 %, 그 뒤 경계 2셀 | 0.48 %, 0.59셀 |
| G8 끊어진 유한 베어링의 액체 수지 | — | 베어링·절점·부분 영역마다 1e-10 | 3e-15, 1e-16, 충족 |
| G10, G20 기체 슬라이더, Lambda 10–1000, 미끄럼 법칙 셋 | 1D 상미분방정식 | 하중과 마찰 0.5 %, 유량 0.1 % | 5.8e-5, 5.4e-6, 1.8e-5 |
| G11 직사각형 판, 압착수 1–100 | Blech 급수 | 0.5 %; 차수 1.9 | 0.23 %; 차수 1.99 |
| G12 넓은 판과 원판 | 닫힌 꼴 | 0.2 %, 0.5 % | 0.024 %, 0.20 % |
| G13 제조해, 찌그러뜨린 메시 | — | 차수 1.9 | 액체와 기체 모두 충족 |
| G14–G16, G18, G19, G21 | 점성으로서의 미끄럼, 단위, 경고, 축, 움직이는 간격, `h^3`의 평균 | 시험 참고 | 충족 |

- **압착수 1000의 G11: 등록, 미충족.** 등록한 64 × 64 균일 셀에서 감쇠가 한계 0.5 %에 대해 1.06 %(정사각형), 2.05 %(2:1) 낮습니다. 강성은 충족합니다. 압력이 변에서 두 셀 안에 주위 압력으로 떨어집니다. 나중에 고른 같은 크기의
  등급 메시는 둘 다 한계를 충족합니다. 압착수가 크면 열린 변 쪽으로 메시를 곱게 하십시오.
- **열리고 닫히는 판 G9: 등록, 미충족.** 액체 수지는 모든 단계에서 1e-14 안이지만, 등록한 400단계에서 경계는 285개 시각 중 3개에서 2셀 넘게, 중심 압력은 96개 중 37개에서 1 % 넘게(최대 7.7 %) 어긋납니다. 후진 Euler가 간격의 속도를 반 단계 늦게
  잡기 때문이며, 막이 막 끊어졌을 때와 판이 멈춰 갈 때 드러납니다. 800단계에서는 경계가 한계를 충족하고 가장 큰 압력 오차가 절반이 됩니다. 과도 결과는 시간 간격을 반으로 줄여 확인하십시오.

유한 베어링의 기준은 J. W. Lund와 K. K. Thomsen, "A calculation method and data for the dynamic coefficients of oil-lubricated journal bearings"(연도 미확인)이며 쪽 그림으로 읽었습니다. 스캔에서 한 값
(L/D = 0.5, 편심비 0.165의 S)이 손상되어 2.534로도 2.634로도 읽힙니다. 실행 전에 열의 흐름을 잇는 2.634로 읽었고, 풀이는 이 값과 0.13 % 차이입니다. 2.534로 읽으면 이 행은 한계 3 %에 대해 약 4 % 어긋납니다. Blech(1983)와 Veijola 등(1995)은 읽지 못했습니다. Blech의 감쇠 급수는 Sumali와 Epp(2007, OSTI 1148221)에서 읽었고, 두 급수를 다시
유도해 넓은 판의 해와 맞춰 보았습니다. Veijola의 법칙은 Sumali와 Epp(2006, OSTI 1264206)에서 읽었습니다. Raimondi와 Boyd의 표는 구하지 못했습니다.
**결과를 본 뒤에 정한 것:**

- 막 채움 비율에 대한 G7의 1 %는 막이 다시 생기기 직전의 마지막 끊어진 절점을 뺍니다. 그 셀 안에 경계가 있으며, 720셀에서 그 절점의 `theta`는 0.57이고 닫힌 꼴은 0.32입니다.
- 시험의 잘못 둘을 고쳤습니다. G8의 부분 영역이 전부 끊어진 구역이었고, 등록 기준이 아닌 부족 공급 시험은 상류 `theta`가 최대 반 셀 어긋나는데도 1e-9를 요구했습니다.
- 기체 막 Newton 반복의 정지 목표가 이제 압력의 반올림을 감안합니다. 그 전에는 G10의 Lambda = 0.01 경우가 해 없이 멈췄습니다.
- 압착수 1000의 등급 메시와 G9의 800단계 실행.

틀린 계수부터 기름을 공급하는 측면 변까지, 일부러 넣은 결함 15개를 각각 그에 대해 등록한 기준이 잡아냅니다.
