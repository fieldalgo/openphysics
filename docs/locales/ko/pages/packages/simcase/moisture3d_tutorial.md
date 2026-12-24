# 첫 수분 문서: 습한 공기 속의 구리 위 플라스틱

[English](../../../../../packages/simcase/moisture3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

플라스틱에 수분이 차는 데 얼마나 걸리는지, 부풀면서 얼마나 휘는지 구합니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 두 실행을 합쳐 약 3초 걸렸습니다. 저장소 루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

칩 패키지는 구리 위에 봉지재(속을 채운 플라스틱) 층을 올린 것입니다. 상대습도 85 %의 습한 공기가 봉지재의 윗면에 닿습니다. 플라스틱은
물을 머금고 부풀지만 구리는 그렇지 않습니다.

| 문서 | 종류 | 푸는 것 |
|---|---|---|
| [`moisture_compound3d.json`](../../../../../../examples/simcase/moisture_compound3d.json) | `moisture.transient3d` | 네 주 동안 1 mm 봉지재로 수분이 스며드는 과정 |
| [`hygrothermal_strip3d.json`](../../../../../../examples/simcase/hygrothermal_strip3d.json) | `mechanics.hygrothermal3d` | 같은 과정과, 한쪽 끝을 붙잡은 6 mm 길이 띠의 휨 |

다음 부분을 읽으세요.

| 부분 | 뜻 |
|---|---|
| `diffusion_coefficient` | 봉지재에서 수분이 퍼지는 빠르기, 10⁻¹² m²/s |
| `saturated_moisture_concentration` | 습도 100 %에서 봉지재가 머금는 양, 4 kg/m³ |
| `impermeable` | 구리는 수분을 머금지 않습니다 |
| `hygroscopic_expansion_coefficient` | 수분에 따른 팽창, 2 × 10⁻⁴ m³/kg |
| `prescribed_relative_humidity` | 윗면 `z1`에 85 %. 나머지 면은 막혀 있습니다 |
| `study.time` | 저장할 시각(시간 단위)과 가장 긴 시간 간격 |

첫 문서는 폭이 0.25 mm뿐인 기둥입니다. 수분이 곧게 아래로만 움직이므로 넓혀도 새로운 것이 없습니다. 값은 근사 예제 입력입니다.

## 2. 손으로 계산하기

```text
time scale     = thickness^2 / D = (1e-3)^2 / 1e-12 = 1e6 s          = 278 h
early uptake   = 2 sqrt(D t / pi) / thickness, after 24 h            = 33 %
final moisture = 0.85 x 4                                            = 3.4 kg/m^3
final swelling = 2e-4 x 3.4                                          = 0.068 %
```

차례로 걸리는 시간의 크기, 초기에 머금은 양, 마지막 수분, 마지막 팽창입니다. 두께가 두 배면 시간은 네 배 걸립니다. 스크립트는 머금은 양의
전체 급수와, 한쪽 재료만 부푸는 얇은 띠의 휨도 계산합니다.

## 3. 실행하고 비교하기

```sh
python -m simcase run examples/simcase/moisture_compound3d.json -o out/moisture
python -m simcase run examples/simcase/hygrothermal_strip3d.json -o out/strip
```

두 실행 모두 경고가 없습니다. [스크립트](../../../../../../examples/simcase/damp_strip.py)는 둘을 실행하고, 손 계산을 하고, 그림을 그립니다.

```sh
python examples/simcase/damp_strip.py --output damp_strip.png
```

![네 주 동안 봉지재의 수분과 띠의 처짐, 실행 결과와 손 계산](../../../../../gallery/damp_strip.png)

| 시간 | 수분: 실행 | 손 계산 | 끝의 처짐: 실행 | 손 계산 |
|---|---|---|---|---|
| 1일 | 33.5 % | 33.2 % | | |
| 4일 | 65.5 % | 65.4 % | | |
| 7일 | 81.7 % | 81.8 % | 10.96 µm | 10.55 µm |
| 14일 | 95.9 % | 95.9 % | | |
| 28일 | 99.8 % | 99.8 % | 12.68 µm | 12.19 µm |

띠는 부푸는 봉지재의 반대쪽인 아래로 휩니다. 실행 결과가 손 계산보다 4 % 더 휘는 까닭은 대부분 붙잡은 끝입니다. 푸아송 비를 0으로 해서 그
영향을 없애면 차이가 1.3 %입니다.

## 4. 메시와 시간 간격 확인하기

첫 순간에 습한 공기가 마른 표면을 만납니다. 이때 요소가 너무 두꺼우면 아직 들어오지 않은 물까지 셉니다.

| `element_size` | `maximum_step` | 1일 뒤의 수분 | 경고 |
|---|---|---|---|
| 0.125 mm | 2 h | 33.5 % | 없음 |
| 0.25 mm | 2 h | 35.3 % | `W-EXPOSURE-MESH` |
| 0.5 mm | 2 h | 41.5 % | `W-EXPOSURE-MESH` |
| 0.125 mm | 24 h | 30.3 % | `W-STEP-UNBOUNDED` |

손 계산은 33.2 %입니다. 오차는 시간이 가면 사라져서 네 주 뒤에는 넷이 0.3 % 안에서 같습니다. 띠의 요소는 0.25 mm이고, 그래서 한 주보다
이른 시각은 저장하지 않습니다.

## 5. 입력 하나 바꾸기

| 바꾼 것 | 결과 | 원래 값 |
|---|---|---|
| 봉지재 두께 2 mm: `thickness` 2, `zmax` 2.5 | 7일 뒤 44 % 참 | 82 % |
| 확산 계수를 네 배로 | 4일 뒤 97 % 참 | 65 % |
| 덜 습한 공기: 60 % | 28일 뒤 끝의 처짐 8.95 µm | 12.68 µm |
| 띠 길이 10 mm: `xmax` 10 | 28일 뒤 끝의 처짐 34.56 µm | 12.68 µm |

**틀리기 쉬운 것**

- **확산 계수를 잘못 고름.** 온도가 오르면 크게 늘어납니다. 시험하는 온도의 값을 쓰세요.
- **띠에 1차 요소를 씀.** `"element_order": 2`가 없으면 끝이 11.32 µm 움직이고 `W-P1-LOCKING` 경고가 나옵니다.
- **최대 응력.** 붙잡은 끝과 두 재료가 만나는 모서리의 값은 메시를 잘게 할수록 커집니다. 인용하지 마세요.

## 6. 한계 알기

- **온도는 고르고 습도는 일정합니다.** 말리는 과정이나 공기의 변화는 다루지 않습니다.
- **증기압과 벗겨짐이 없습니다.** 패키지가 납땜 오븐에서 갈라지는지는 알 수 없습니다.
- **응력은 수분을 움직이지 않습니다.**

이어서 [두 종류의 계약](moisture3d.md), 또는 [첫 3D 열응력 문서](mechanics_thermoelastic3d_tutorial.md)를 보세요.
