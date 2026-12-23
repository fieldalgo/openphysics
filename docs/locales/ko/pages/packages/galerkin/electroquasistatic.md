# 준정전 해석: 전하 이완과 손실 유전체

[English](../../../../../packages/galerkin/electroquasistatic.md) | **한국어**

`galerkin.electroquasistatic`(2D, 깊이 1 m당 평면 또는 한 바퀴 전체의 축대칭)과 `galerkin.electroquasistatic3d`는 전도와
분극을 함께 풉니다. SI 단위이고 P1 삼각형과 사면체를 씁니다. 전압 계단 뒤의 전위, 계면에 모이는 전하, 한 주파수에서 손실
유전체의 어드미턴스와 손실을 구합니다. 한 모형에 금속과 절연체가 함께 있어도 됩니다.

손실이 없는 유전체에는 [정전기](electrostatics.md)([3D](electrostatics_3d.md))를, 정상 전류에는
[전기 전도](electric_steady2d.md)를 쓰세요.

**정전기 풀이가 손실 모형을 거부할 때.** 정전기 풀이도 복소 유전율을 받습니다. 그러나 떠 있는 금속을
`eps' + i sigma/(omega eps0)`로 쓴 것처럼 전도성이 매우 큰 부분이 있으면 "electrostatic solve failed component charge
balance"로 멈춥니다. 그 경우에는 금속의 `electrical_conductivity`를 주고 이 쪽의 풀이를 쓰세요.

## 정식화

```text
div(sigma grad V + d/dt(eps0 eps_r grad V)) = 0,    E = -grad V
```

- **한 주파수**: galerkin의 다른 공개 복소값처럼 `exp(-i omega t)`입니다. `kappa = sigma - i omega eps0 eps_r`로
  `div(kappa grad V) = 0`을 풉니다. 어드미턴스는 `Y = G - i omega C`이므로 축전기는 `Im Y < 0`입니다. (회로 책의
  `exp(+j omega t)` 규약으로는 켤레 복소수를 취하세요.)
- **시간**: 절점 전하 `q = int eps0 eps_r grad V . grad phi_i`가 도체가 붙잡지 않은 모든 절점에서
  `dq/dt = -int sigma grad V . grad phi_i`를 따릅니다.
- 도체는 전위를 지정한 절점 집합입니다. 나머지 경계로는 전류가 흐르지 않습니다.
- 자기 유도는 무시합니다(`curl E = 0`).

### 첫 순간의 상태

과도 결과의 0번은 `time[0]` 직후의 상태입니다. 자유 전하는 0의 시간에 움직일 수 없습니다. 그래서 풀이는 직전 상태의 절점
자유 전하를 그대로 두고, 도체를 `time[0]`의 전위로 옮기고, 분극만 따라가게 합니다. 이 도약이 나른 전하는 `charge`의 0번에
들어 있습니다.

직전 상태는 `initial_electric_potential`(기본값은 모든 곳 0 V)과 `initial_free_charge_density`입니다. 나중 시각의 도약은
그 시각에서 실행을 끝내고, 마지막 전위를 `initial_electric_potential`로 준 새 실행으로 계산하세요. 한 걸음 안의 도약은
분해하지 못합니다. 시간의 함수로 준 전압이 실행 도중에 뛰면 적분법의 차수를 잃는데, 결과만 보고는 알 수 없습니다.

**도약의 에너지.** 자유 전하가 그대로이면 도체가 나르는 전하 `dQ`는 전압에 비례해 늘어납니다. 그래서 저장된 에너지는
정확히 `1/2 sum (V_전 + V_후) dQ`만큼 늘어납니다. 이미 새 전위에 있는 이상적인 전원은 `sum V_후 dQ`만큼 일합니다. 그 차이
`1/2 sum (V_후 - V_전) dQ`는 전원과 배선에서 잃습니다. 이 모형 밖의 손실이라 `joule_power`에 없습니다. 0 V에서 시작하면
전원이 한 일의 절반이고, 축전기를 충전할 때의 잘 알려진 손실입니다. 도약 뒤에는 다음이 성립합니다.

```text
stored_energy(t) + int joule_power dt = stored_energy(0+) + sum int V dQ
```

**첫 순간의 금속.** 0번에서 금속은 유전체처럼 분극만 한 상태이고, 전하는 첫 걸음에 움직입니다. 그래서 두 출력은 처음에 쓸
수 없습니다. 적분법과 상관없고, 실제로 쓰는 걸음이면 모두 그렇습니다.

- 0번의 `joule_power`: 금속이 있는 모든 모델에서 그렇고, 떠 있는 금속도 마찬가지입니다. 손실과 위의 수지는 1번부터 더하세요.
- 0번과 1번의 `current`: 금속에 닿은 도체에서 그렇습니다. 전체 전류는 `charge`의 차이로 구하세요.

구리 0.5 mm와 `sigma = 1e-11 S/m`인 유전체 0.5 mm를 겹치고 100 V, 0.05 s 걸음으로 풀면, 구리 쪽 판의 전도 전류는 정상값에
견주어 0번에서 4.5e18배, 1번에서 -256배(후진 Euler는 54배)이고 2번부터 맞습니다. 손실은 0번에서 정상값의 3.4e18배이고
1번부터 맞습니다. 전위와 `charge`는 모든 번호에서 맞습니다. 경고는 나오지 않습니다.

### 시간 적분

`time_integration="sdirk2"`(기본값)는 `gamma = 1 - 1/sqrt(2)`인 2단 대각 음해법입니다. 2차이고 L-안정이며 한 걸음
방법이라, 시간 간격이 고르지 않아도 되고 재시작에 특별한 출발이 필요 없습니다. `"backward_euler"`는 1차입니다. 절점 전하를
전진시키므로 전하가 보존됩니다. 간격이 같은 구간마다 한 번만 분해합니다. 두 간격의 차이가 그 걸음 시각의 반올림
이내이고 간격의 1e-8을 넘지 않을 때만 같다고 봅니다. `t = 0`에서 멀어 반올림이 그보다 크면 다른 간격마다 분해합니다. 간격이
짧으면 `time`을 0부터 주십시오.

**긴 걸음.** L-안정이라고 단조로운 것은 아닙니다. `tau = eps/sigma`로 이완하는 전하는 길이 `dt`인 SDIRK2 한 걸음 뒤에
`R`배가 됩니다.

| dt/tau | 1 | 2.41 | 4 | 8.24 | 50 | 500 |
|---|---|---|---|---|---|---|
| `R`(SDIRK2) | 0.350 | 0 | -0.139 | **-0.207** | -0.081 | -0.0095 |
| `R`(후진 Euler) | 0.500 | 0.293 | 0.200 | 0.108 | 0.020 | 0.002 |

이완 시간의 2.41배보다 긴 걸음에서 SDIRK2는 전하를 줄이면서 걸음마다 부호를 뒤집습니다. 재료마다 이완 속도가 크게 다르면
쉽게 만나는 일입니다. 어떤 재료의 전하를 1 % 넘게 뒤집는 걸음이 있으면 풀이가 그 걸음과 이완 시간을 적은
`RuntimeWarning`을 냅니다. 그때는 그 재료의 이완 시간 2.4배보다 짧은 걸음을 쓰거나, 1차이지만 전하를 뒤집지 않는
`time_integration="backward_euler"`를 쓰세요. 금속에는 경고하지 않습니다. `dt/tau`가 1e19 근처라 한 걸음 안에 가라앉기
때문입니다. 이 검사는 재료를 하나씩 따로 봅니다. 다른 물질 옆의 얇은 층은 자기만의 속도로 이완할 수 있고, 그것은 보지
못합니다.

### 절연체 옆의 금속

50 Hz에서 구리는 `sigma = 6e7 S/m`, 유전체는 `omega eps`가 `1e-8 S/m` 근처라 비가 1e16에 가깝습니다. 절점 전위로 쓴
행렬에서는 금속 표면 행의 유전체 몫이 반올림으로 사라지고, 도체에 닿지 않은 금속의 알짜 전류 수지도 함께 사라집니다. 잔차는
반올림 수준인데 결과는 수십 퍼센트 틀릴 수 있습니다(아래 측정). 그래서 이 풀이는 다른 미지수를 씁니다.

- 가장 큰 `|kappa|`에서 1e3배씩 내려가며 문턱을 둡니다. 문턱마다 그보다 큰 셀이 이어진 덩어리가 군집이고, 군집은 서로
  포개집니다.
- 군집은 공통 전위를 미지수 하나로 갖고, 그 절점은 공통 전위와의 차이를 갖습니다.
- 군집 안에 온전히 들어간 셀은 처음부터 군집의 열에 넣지 않습니다. 군집의 행은 둘레 물질을 지나는 알짜 전류입니다.
- 장, 전하, 전류는 절점 전압의 차가 아니라 이 미지수에서 계산합니다.

이 계의 **모든 행**에서 `|r_i| <= 1e-10 (|K| |u| + |f|)_i`일 때 해를 받아들입니다. 떠 있는 도체의 수지도 자기 크기에 맞춰
검사합니다. 아니면 `ValueError`를 냅니다.

## API

```python
from galerkin.electroquasistatic import (solve_harmonic_electroquasistatic, admittance_matrix,
                                         solve_transient_electroquasistatic)
from galerkin.electroquasistatic3d import (solve_harmonic_electroquasistatic_3d, admittance_matrix_3d,
                                           solve_transient_electroquasistatic_3d)
```

물리량은 키워드 전용 SI 등록부 이름입니다. NumPy 전용이며 JAX·PyTorch 값은 `TypeError`를 냅니다.

| 인자 | 뜻 |
|---|---|
| `frequency` | Hz, > 0(조화와 어드미턴스) |
| `time` | `(S,)` 순간(s), 증가, 간격은 자유(과도) |
| `relative_permittivity` | 스칼라, `{영역 이름: 값}` 표, 또는 셀마다 하나. 실수 > 0이고, 한 주파수에서는 `Im >= 0`인 복소수도 됨(`eps' (1 + i tan d)`) |
| `electrical_conductivity` | S/m, >= 0, 같은 세 가지 꼴 |
| `conductors` | `{이름: (절점 번호, 전압)}`. 전압은 스칼라 또는 나열한 절점마다 하나. 한 주파수에서는 복소수, 시간에서는 둘 중 하나를 돌려주는 `t`의 함수도 됨. 어드미턴스는 `{이름: 절점 번호}` |
| `ground` | 0 V 절점 번호, 결과에는 `"ground"`. 어드미턴스에는 필수 |
| `initial_electric_potential`, `initial_free_charge_density` | `time[0]` 직전 상태: `(N,)` V, 그리고 C/m³를 스칼라·표·셀마다 하나로 |
| `time_integration` | `"sdirk2"` 또는 `"backward_euler"` |
| `coordinate_system` | 2D만: `"cartesian"` 또는 `"axisymmetric"`((r, z) 절점) |

메시의 이어진 부분마다 도체가 있어야 합니다. 결과 필드는 다음과 같습니다(평면의 적분량은 이름이 `_per_depth`로 끝나고, 배열은
읽기 전용이며, `.units`가 단위를 줍니다).

| 필드 | 조화 | 과도 |
|---|---|---|
| `electric_potential`, `electric_field` | `(N,)` V, `(T, d)` V/m, 복소 최댓값 | `(S, N)`, `(S, T, d)` |
| `current_density` | `kappa E`, 전도와 변위의 합, A/m² | — |
| `current`(시간 해석에 금속이 있으면 0번과 1번 제외) | 도체마다 물체로 넣는 전체 전류, A | **전도** 전류만, 도체마다 `(S,)` |
| `charge` | — | 도체마다 `time[0]` 직전부터 나른 전하, C |
| `free_charge` | — | `(S, N)` C, 도체 절점은 0. 계면 절점에서 더하면 계면 전하 |
| `joule_power`(시간 해석에 금속이 있으면 0번 제외) | 시간 평균 `1/2 int (sigma + omega eps0 Im eps_r) \|E\|²`, W | `int sigma \|E\|²`, `(S,)` |
| `stored_energy` | — | `1/2 int eps0 eps_r \|E\|²`, J |

한 걸음 동안 도체의 평균 전체 전류는 `charge`의 차를 걸음으로 나눈 값입니다. 모든 도체가 나른 전하의 합은
`initial_free_charge_density` 적분의 음수이고, 그것이 없으면 0입니다.

`admittance_matrix`는 S 단위(평면은 S/m)의 `Y`를 돌려줍니다. (i, j)는 도체 j가 1 V이고 나머지가 0 V일 때 도체 i의
전류입니다. 복소 정전용량은 `Y / (-i omega)`입니다.

## 예제

두 층 축전기(맥스웰–바그너)입니다. 계면 전위는 용량 분압에서 시작해 저항 분압으로 끝납니다.

```python
import numpy as np
from galerkin.electroquasistatic import admittance_matrix, solve_transient_electroquasistatic
from galerkin.mesh import layered_rectangle_mesh

mesh = layered_rectangle_mesh([0.5e-3, 1.0e-3], 1.0e-3, 4, 4, region_names=["left", "right"])  # metres
x = mesh.nodes[:, 0]
materials = dict(relative_permittivity={"left": 2.0, "right": 5.0},
                 electrical_conductivity={"left": 1e-10, "right": 3e-11})
driven, grounded = np.flatnonzero(x == 0), np.flatnonzero(x == x.max())
middle = np.flatnonzero(np.isclose(x, 0.5e-3))

tau = 8.8541878188e-12 * (2.0 + 5.0) / (1e-10 + 3e-11)                              # 0.477 s
step = solve_transient_electroquasistatic(mesh, time=np.linspace(0, 10 * tau, 201), ground=grounded,
                                          conductors={"driven": (driven, 100.0)}, **materials)
print(step.electric_potential[0, middle[0]], step.electric_potential[-1, middle[0]])  # 28.571 V, 76.921 V
print(step.free_charge_per_depth[-1, middle].sum())                                  # interface charge, C/m

Y = admittance_matrix(mesh, frequency=1.0, conductors={"driven": driven}, ground=grounded, **materials)
print(Y[0, 0] / (-2j * np.pi))                                                       # complex capacitance, F/m
```

## 검증

기준은 코드보다 먼저 등록했고 문턱은 바꾸지 않았습니다. 2026-12-23, Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1에서
쟀습니다.

```sh
python -m pytest -q -s tests/galerkin/test_electroquasistatic.py tests/galerkin/test_crosscheck_skfem_electroquasistatic.py tests/refsol/test_electroquasistatic_reference.py
OPENPHYSICS_ELECTROQUASISTATIC_GATES=1 python -m pytest -q -s tests/galerkin/test_electroquasistatic.py -k two_shells_3d
```

닫힌 꼴은 엔진을 가져오지 않는 `refsol.electroquasistatic`에 있고, 그 시험은 계면 전하 방정식을 적분해 1e-10까지 다시
만듭니다. «60자리»는 같은 요소 행렬을 mpmath로 소거한 값이며, 대각은 모두 그 행 합의 음수로 만듭니다.

| 기준 | 문턱 | 측정 |
|---|---|---|
| C1 층상 평판 어드미턴스, 2D·3D, 1 mHz–1 MHz, 판 사이에 있거나 판에 닿은 구리 포함 | 1e-12 | 3.6e-15 |
| C2a 두 층 계단: 용량 분압 시작, 60 tau 뒤 저항 분압 | 1e-12; 1e-10 | 2.8e-16; 1.1e-16 |
| C2b tau에서 계면 전하와 나른 전하, tau/20–tau/160 | 차수 1.9(SDIRK2), 0.95(Euler); 가장 잔 것 1e-5 | 2.00, 0.996; 9.2e-7 |
| C2c 사인 전압; 기하급수로 커지는 걸음 | 차수 1.9 | 2.00; 2.01 |
| C2d, 결과를 본 뒤 추가: 1e-13에서 1e4 s까지 시각 341개, 1e6 s에서 끝나는 시각 여섯 개, 0에서 100 s 떨어진 걸음을 적분법 자체의 배율과 비교; 첫째는 닫힌 꼴과도 비교 | 1e-12; 1e-3 | 2.3e-15; 1.2e-4 |
| C3 고른 전하가 도체가 붙잡지 않은 모든 절점에서 적분법 자신의 인자로 줄어듦 | 1e-11 | 2.8e-15 |
| C3, 결과를 본 뒤 추가: 8.24 tau 걸음이 전하를 -0.207배로 뒤집고 경고함; 후진 Euler는 부호 유지 | 1e-11 | 1.2e-15 |
| C4b `-E0 z`로 붙잡은 공 안의 구, 축대칭, 전도도 비 1e-3, 1e3, 구리, 계단 | 차수 1.8; 가장 잔 것 1e-3 | 1.91–1.94; 5.0e-5 |
| C5 떠 있는 덩어리, `sigma` 1e-8–1e12 S/m, 50 Hz와 1 MHz, 2D·3D, 60자리 기준 | 1e-12 | 1.3e-14(V), 2.0e-14(I) |
| C5 앞 재료보다 500배씩 덜 전도하는 다섯 재료, 떠 있는 것과 붙잡힌 것 | 1e-12 | 3.3e-16(V), 6.7e-16(I) |
| C5 떠 있는 구리가 있는 한 걸음, 1 ns·1 ms·1 s | 1e-12 | 1.3e-14 |
| C6 유전체 셀 하나가 분해에서 1e-6 틀림 | 거부 | 거부; 가장 큰 행에 견준 잔차는 1.1e-16 |
| C7 나른 전하의 합 0; 1,000걸음 뒤 떠 있는 구리의 알짜 전하 | 1e-12 | 8.0e-15; 3.0e-15 |
| C7 손실과 `1/2 Re sum V conj(I)`; 시간 에너지 수지 | 1e-10; 차수 1.9 | 2.6e-14; 2.00 |
| C7d, 결과를 본 뒤 추가: 0 V에서, 그리고 1 V에서 3 V로 뛴 도약의 에너지; 첫 도약 전부터의 수지 | 1e-12; 차수 1.9 | 4.3e-16; 2.00 |
| C8 `sigma = 0`의 정전용량 행렬; `omega tau = 1e-7`의 컨덕턴스 | 1e-12; 1e-10 | 7.3e-16; 7.3e-15 |
| C9 같은 메시의 scikit-fem: 조화 V와 Y; Euler 한 걸음; Radau와 320걸음 | 1e-9; 1e-10; 1e-5 | 9.8e-15; 2.4e-15; 4.0e-8 |
| C10 1 nm–1 km의 길이; 전도도 1e±9배와 그만큼 나눈 시간 | 1e-12 | 6.8e-15; 2.2e-16 |
| C11 Y의 대칭; 재시작과 전체 실행 | 1e-12 | 7.9e-17; 2.8e-16 |

**C5의 대조군.** 같은 떠 있는 구리 덩어리를 50 Hz에서 절점 전위로 풀면 1 V 구동에 0.28 V(2D), 0.40 V(3D) 틀리는데 잔차는
반올림 수준입니다.

«결과를 본 뒤 추가»라고 적은 행 가운데 C3과 C7d는 다른 결과가 나온 뒤에 기준의 독립 검토를 받고 더했습니다. C2d는 코드의
독립 검토 뒤에 더했습니다. 늦게 끝나는 격자가 초반의 짧은 걸음을 틀린 길이로, 경고 없이 푸는 것을 찾은 검토입니다. 시각 여섯
개짜리 격자에서 1 V 계단에 0.26 V 틀렸고, 코드를 고쳤습니다. C7의 시간 에너지 수지는 첫
도약 직후의 상태부터 셉니다.

첫 결과를 본 뒤 두 검사를 더 엄격하게 했고, 문턱은 옮기지 않았습니다. C5에는 불규칙 메시와 금속 내부의 전류 밀도(5.8e-15)를
더했습니다. 셀을 자기 군집의 열에서 빼는 규칙을 없애도 규칙 격자 사례가 모두 통과했기 때문입니다. C9의 긴 실행은 재료를
바꿨습니다. 처음 고른 재료는 비교하는 시각에 이미 정상 상태였습니다.

### 세분화에 따른 구(C4a)

반지름 0.5, 0.75, 1 m의 동심 손실 껍질 둘, `eps_r` 2와 5, `sigma` 1e-10과 3e-11 S/m입니다. 세 주파수의 어드미턴스와
`t = tau`까지 나른 전하의 상대 오차입니다.

| 메시 | h (m) | omega tau = 0.1 | 1 | 10 | tau의 전하 |
|---|---|---|---|---|---|
| 축대칭 | 0.05 | 1.60e-3 | 1.88e-3 | 2.13e-3 | 1.89e-3 |
| 축대칭 | 0.035 | 8.15e-4 | 9.63e-4 | 1.091e-3 | 9.66e-4 |
| 축대칭, 결과를 본 뒤 추가 | 0.025 | 4.00e-4 | 4.72e-4 | 5.35e-4 | 4.74e-4 |
| 3D, 25,895절점 | 0.05 | 1.41e-3 | 1.72e-3 | 1.99e-3 | 1.73e-3 |
| 3D, 71,771절점 | 0.035 | 7.24e-4 | 8.91e-4 | 1.033e-3 | 8.96e-4 |

- 0.05–0.035 m의 축대칭 차수: 1.88(문턱 1.8).
- C4a, h = 0.035 m의 축대칭 최종 오차: 문턱 1e-3에 `omega tau = 10`에서 1.091e-3: **등록, 미충족(registered, not met)**. 이 오차는 메시가 정합니다. 같은 메시에서 `galerkin.electrostatics`도 1.093e-3 벗어납니다. 결과를 본 뒤 추가한 h = 0.025 m 메시는 5.35e-4이고, 시험은 바꾸지 않은 문턱을 거기에 적용합니다.
- 0.05–0.035 m의 3D 차수: 1.84–1.88(문턱 1.8). 최종 오차는 등록한 2e-3에 1.033e-3입니다. 이 실행은 함께 쓰는 기계에서
  13분이 걸리므로, 위의 환경 변수를 줄 때만 정의되고 손으로 돌립니다.

## 한계

- **자기 유도가 없습니다.** 파동 전파, 표피 효과, 와전류를 계산하지 않습니다. 크기가 파장 `2 pi / (omega sqrt(mu eps))`보다
  훨씬 작아야 하고, 도체 안의 전류 분포가 중요하면 표피 깊이 `sqrt(2 / (omega mu sigma))`보다도 훨씬 작아야 합니다. 이
  조건이 깨져도 결과는 알려 주지 않습니다.
- **절연 파괴가 없습니다.** 장과 전하를 줄 뿐, 정전기 방전 손상, 절연 파괴, 아크를 예측하지 않습니다.
- 재료는 선형, 등방이고 시간에 따라 바뀌지 않습니다. 복소 유전율은 한 주파수의 값입니다. 시간 영역에서는 손실을 전도도로
  주세요.
- P1뿐이고 열린 경계가 없습니다. 떠 있는 도체를 따로 출력하지 않으니, 그 금속의 아무 절점에서 전위를 읽으세요.
- 재료가 아니라 매우 얇은 셀에서 오는 대비는 군집이 다루지 않습니다.
- 과도 결과는 모든 순간을 담습니다: 수 `S (N + d T + N)`개.
- **3D 모형 크기.** 희소 직접 풀이라서 비용이 절점 수보다 훨씬 빨리 늘어납니다. 정육면체의 조화 풀이 한 번입니다(코어 넷,
  2026-12-23). 균질한 경우와, 떠 있는 구리 덩어리 하나가 대부분을 채운 경우입니다.

| 절점 | 균질: 시간, 분해 성분 수 | 구리 덩어리: 시간, 분해 성분 수 | 최대 메모리 |
|---|---|---|---|
| 9,261 | 0.7 s, 2.5e6 | 1.0 s, 2.9e6 | 0.3 GiB |
| 29,791 | 4.4 s, 1.7e7 | 8.0 s, 1.8e7 | 1.0 GiB |
| 68,921 | 20 s, 5.6e7 | 38 s, 6.6e7 | 3.0 GiB |

덩어리의 공통 전위가 표면의 모든 절점을 묶어서, 분해 성분이 10–18 % 늘고 시간은 최대 두 배가 됩니다. 70,000절점 정도까지로
계획하세요. 더 큰 모형은 재지 않았고, 여기에는 반복 풀이가 없습니다. 복소 유전율의 `solve_electrostatics_3d`는 29,791절점
균질 메시에서 12.0 s 걸립니다.
