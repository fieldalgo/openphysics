# 첫 3D 줄 발열 문서: 232 A가 흐르는 구리 띠

[English](../../../../../packages/simcase/joule3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

도체가 자기 전류로 얼마나 뜨거워지는지, 얼마나 빨리 데워지고 다시 식는지 구합니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 두 실행을 합쳐 약 2초 걸렸습니다. 저장소 루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

길이 100 mm, 폭 10 mm, 두께 1 mm인 구리 띠가 두 단자를 잇습니다. 단자는 띠의 양 끝을 300 K로 붙잡고, 띠에는 40 mV가 걸립니다. 옆면으로는
열이 나가지 않습니다.

| 문서 | 종류 | 푸는 것 |
|---|---|---|
| [`joule_strip3d.json`](../../../../../../examples/simcase/joule_strip3d.json) | `joule.steady3d` | 전류, 그리고 오래 지난 뒤의 온도 |
| [`joule_strip_warmup3d.json`](../../../../../../examples/simcase/joule_strip_warmup3d.json) | `joule.transient3d` | 30초 동안 전류를 흘리고 30초 동안 끕니다 |

다음 부분을 읽으세요.

| 부분 | 뜻 |
|---|---|
| `materials` | 전기 전도도 5.8 × 10⁷ S/m, 열전도율 390 W/(m K). 둘째 문서에는 열용량도 있습니다 |
| `prescribed_electric_potential` | `left` 끝에 40 mV, `right` 끝에 0 V |
| `prescribed_temperature` | 양 끝에 300 K |
| `electric_potential_window` | 둘째 문서: 0초부터 30초까지 전압을 켭니다 |
| `iteration` | 둘째 문서: 걸음마다 전류와 온도가 얼마나 정확히 맞아야 하는지 |

값은 근사 예제 입력입니다.

## 2. 손으로 계산하기

```text
resistance     R = L / (sigma A) = 0.1 / (5.8e7 x 1e-5)       = 172.4 microohm
current        I = V / R         = 0.04 / 172.4e-6            = 232 A
heat           P = V I                                        = 9.28 W
middle - ends    = V^2 sigma / (8 k) = 0.04^2 x 5.8e7 / 3120  = 29.7 K
time constant    = L^2 C / (pi^2 k)  = 0.01 x 3.45e6 / 3849   = 9.0 s
```

차례로 저항, 전류, 열, 가운데와 끝의 온도 차, 시간 상수입니다. 29.7 K에는 길이가 들어가지 않습니다. 같은 전압이면 긴 띠는 전류가 작고,
온도는 똑같이 오릅니다.

## 3. 실행하고 비교하기

```sh
python -m simcase run examples/simcase/joule_strip3d.json -o out/strip
python -m simcase run examples/simcase/joule_strip_warmup3d.json -o out/warmup
```

두 실행 모두 경고가 없습니다. [스크립트](../../../../../../examples/simcase/current_strip.py)는 둘을 실행하고, 손 계산을 하고, 그림을 그립니다.

```sh
python examples/simcase/current_strip.py --output current_strip.png
```

![띠를 따라 본 온도와 시간에 따른 가운데 온도, 실행 결과와 손 계산](../../../../../gallery/current_strip.png)

| 값 | 실행 | 손 계산 |
|---|---|---|
| 전류 | 232.00 A | 232.00 A |
| 만든 열 | 9.280 W | 9.280 W |
| 가운데, 정상 상태 | 329.75 K | 329.74 K |
| 10초 뒤 가운데 | 318.79 K | 319.68 K |
| 전류를 끄는 30초의 가운데 | 328.16 K | 328.66 K |
| 60초의 가운데 | 301.59 K | 301.04 K |

**시간에 따른 실행은 데워질 때도 식을 때도 조금 늦습니다.** 시간 간격의 오차입니다. 간격을 모두 넷으로 나누면 가운데가 10초 뒤 319.45 K,
60초 뒤 301.18 K가 됩니다.

## 4. 입력 하나 바꾸기

정상 상태 문서를 복사해 값 하나를 바꾸고 사본을 실행하세요.

| 바꾼 것 | 전류 | 가운데 | 가운데 손 계산 |
|---|---|---|---|
| 원래 값 | 232 A | 329.75 K | 329.74 K |
| 전압 두 배: 80 mV | 464 A | 418.99 K | 418.97 K |
| 길이 두 배: `xmax` 200 | 116 A | 329.74 K | 329.74 K |
| 절반 두께: `thickness`와 `zmax` 0.5 | 116 A | 329.75 K | 329.74 K |
| 알루미늄: 3.5 × 10⁷ S/m, 235 W/(m K) | 140 A | 329.79 K | 329.79 K |

전압이 정해져 있으면 모양도 금속도 온도를 바꾸지 않습니다. 전기가 잘 통하는 금속은 열도 잘 통하기 때문입니다. **전류가 정해져 있으면 전혀
다릅니다.** 그때는 두께가 절반이면 저항과 전압이 두 배가 됩니다.

**구리는 뜨거워지면 전기가 덜 통합니다.** 전도도를 모델로 주고, 물리 항목에 `"initial_temperature": "300 K"`와
`"iteration": {"temperature_tolerance": "1e-6 K"}`를 더하세요.

```json
"electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m",
  "reference_temperature": "293 K", "resistivity_temperature_coefficient": "0.0039 1/K",
  "valid": {"temperature": ["250 K", "400 K"]}}
```

전류는 211 A로, 가운데는 327.52 K로 내려갑니다. 실온 근처에서도 전류가 9 % 줄어드니 빼놓기에는 큽니다.

## 5. 한계 알기

- **전류가 아니라 전압을 줍니다.** 여기서는 전류와 전압이 비례하므로 전압을 손으로 맞추세요.
- **단자의 접촉 저항이 없습니다.** 실제 이음에서는 띠보다 더 많은 열이 날 수 있습니다.
- **직류입니다.** 빠른 교류는 표면 가까이로 흐릅니다.
- **옆면은 단열입니다.** 공기 중의 띠라면 `z0`, `z1`, `bottom`, `top` 면에 `convection`을 더하세요.

이어서 [`joule.steady3d`](joule_steady3d.md)와 [`joule.transient3d`](joule_transient3d.md)의 계약, 또는
[첫 3D 열 문서](thermal_steady3d_tutorial.md)를 보세요.
