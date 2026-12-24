# 첫 3D 열응력 문서: 두 금속을 붙인 띠

[English](../../../../../packages/simcase/mechanics_thermoelastic3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

부품을 데워 늘어나게 하고, 얼마나 휘는지와 응력이 어디서 오는지 봅니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 약 2초 걸렸습니다. 저장소 루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

1 mm 강철 위에 1 mm 황동을 붙인 띠입니다. 길이는 40 mm, 폭은 4 mm이고 왼쪽 끝을 붙잡았습니다. 293 K에서는 곧고 응력도 없습니다. 이제 50 K
데웁니다. 황동이 강철보다 더 늘어나므로 띠는 황동의 반대쪽인 아래로 휩니다. 옛 온도 조절기가 이렇게 움직입니다.

[`thermoelastic_bimetal3d.json`](../../../../../../examples/simcase/thermoelastic_bimetal3d.json)을 열어 다음 순서로 읽으세요.

| 부분 | 뜻 |
|---|---|
| `length_unit` | mm. `thickness`, `xmax`처럼 단위 없이 적은 형상의 수가 이 단위입니다 |
| `layers` | 강철 1 mm, 그 위에 황동 1 mm |
| `materials` | 영률 200과 100 GPa, 푸아송 비 0.3과 0.34, `linear_expansion_coefficient`(선팽창 계수) 12와 19 ppm/K, 그리고 열전도율 |
| `stress_free_temperature` | 293 K: 아무것도 당기거나 누르지 않는 온도 |
| `prescribed_temperature` | `left` 면에 343 K. 다른 면은 모두 단열이라 띠 전체가 이 온도가 됩니다 |
| `supports` | `left` 면을 모든 방향으로 붙잡습니다 |
| `element_order` | 2: 거친 메시에서도 바르게 휘는 요소 |

실행은 같은 메시에서 온도를 먼저 풀고 응력을 풉니다. 값은 근사 예제 입력입니다.

## 2. 손으로 계산하기

두 금속을 붙인 얇은 띠는 원호 모양으로 휩니다. 두 층의 두께가 같고, 합한 두께가 t = 2 mm,
영률의 비가 n = 200 / 100이면 다음과 같습니다.

```text
curvature = 24 x (difference in expansion) x (warming) / (t x (14 + n + 1/n))
          = 24 x 7e-6 x 50 / (2e-3 x (14 + 2 + 0.5))            = 0.2545 1/m
tip       = curvature x L^2 / 2 = 0.2545 x 0.04^2 / 2           = 203.6 um
```

`curvature`는 휜 정도(곡률), `tip`은 끝의 처짐입니다.

## 3. 실행하고 비교하기

```sh
python -m simcase run examples/simcase/thermoelastic_bimetal3d.json -o out/bimetal
```

실행에 경고는 없습니다. [스크립트](../../../../../../examples/simcase/bimetal_strip.py)는 같은 문서를 실행하고, 손 계산을 하고, 그림을 그립니다.

```sh
python examples/simcase/bimetal_strip.py --output bimetal_strip.png
```

![띠를 따라 본 처짐, 그리고 강철과 황동을 지나는 응력의 실행 결과와 손 계산](../../../../../gallery/bimetal_strip.png)

**왼쪽:** 실행한 띠는 끝에서 211.1 µm 휘어, 손 계산 203.6 µm보다 3.7 % 큽니다. 메시를 잘게 해도 없어지지 않습니다. 실제로 있는 차이이기
때문입니다. 붙잡은 끝은 넓어지지 못하고, 그 탓에 띠가 조금 기웁니다. 띠가 길수록 영향이 작아져 60 mm에서 2.5 %, 80 mm에서 1.9 %입니다.

**오른쪽:** 띠를 당기는 것이 없는데도 안에 응력이 있습니다. 강철은 황동과 만나는 곳에서 늘어나고 황동은 그곳에서 눌립니다. 좁은 띠의
식은 두 금속의 폭이 저마다 자유롭게 변한다고 봅니다. 이 띠에서는 두 금속이 폭 방향으로도 서로 붙잡아 응력이 더 큽니다.

| 높이 | 실행 | 손 계산, 좁은 띠 | 손 계산, 넓은 띠 |
|---|---|---|---|
| 0.25 mm, 강철 | −8.0 MPa | −6.4 MPa | −9.0 MPa |
| 0.63 mm, 강철 | 17.6 MPa | 12.9 MPa | 18.7 MPa |
| 1.25 mm, 황동 | −18.9 MPa | −12.7 MPa | −19.0 MPa |
| 1.63 mm, 황동 | −3.8 MPa | −3.1 MPa | −4.3 MPa |

플러스는 늘어난 것, 마이너스는 눌린 것입니다. "넓은 띠"는 영률을 저마다 (1 − 푸아송 비)로 나눈 계산입니다. 폭이 두께의 두 배인 이 띠는
벌써 넓은 띠에 가깝습니다. **처짐에는 이 차이가 거의 나타나지 않습니다.** 처짐이 맞는다고 응력까지 맞는 것은 아닙니다.

## 4. 입력 하나 바꾸기

JSON 파일을 복사해 값 하나를 바꾸고 사본을 실행하세요.

| 바꾼 것 | 끝의 처짐 | 손 계산 |
|---|---|---|
| 원래 값 | 211.1 µm | 203.6 µm |
| 100 K 데우기: `left`에 393 K | 422.2 µm | 407.3 µm |
| 길이 20 mm: `xmax` | 54.8 µm | 50.9 µm |
| 절반 두께: 두 `thickness` 모두 0.5, `zmax` 1 | 421.6 µm | 407.3 µm |
| 1차 요소: `element_order`를 지움 | 135.2 µm, `W-P1-LOCKING` 경고 | 203.6 µm |

두 배로 데우면 두 배로 휩니다. 두께가 절반이어도 그렇습니다. 마지막 줄의 경고는 꼭 지키세요. 1차 요소는 휘는 얇은 띠에 너무
뻣뻣합니다.

**틀리기 쉬운 것**

- **붙잡은 끝의 최대 응력.** 요약은 그곳의 강철에 215 MPa를 줍니다. 2 mm 요소에서는 173 MPa입니다. 메시를 잘게 할수록 커지므로 인용하지
  마세요. 두 금속이 만나는 선이 바깥 옆면에 닿는 곳도 마찬가지입니다. 두 곳에서 떨어진 곳의 응력을 읽으세요.
- **응력이 없는 온도를 잘못 적음.** 납땜하거나 접착한 부품에서는 실온이 아니라 이음이 굳은 온도에 가깝습니다.
- **열의 길이 없음.** 온도는 주는 값이 아니라 푸는 값입니다. 정한 온도도 냉각도 없으면 실행이 거부됩니다.

## 5. 한계 알기

- **정상 상태의 온도만 씁니다.** 데워지는 동안의 응력은
  [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md)로 계산하세요.
- **작은 처짐만 맞고 항복이 없습니다.** 응력은 데우는 만큼 끝없이 커집니다. 재료의 강도와 비교하세요.
- **이음은 완전합니다.** 두 금속은 미끄러지거나 떨어지지 않습니다.
- **물성은 여기서 일정합니다.** 줄 수 있는 다른 값은 계약 문서에 있습니다.

이어서 [`mechanics.thermoelastic3d` 계약](mechanics_thermoelastic3d.md)과 [검증](mechanics_thermoelastic3d.md#검증), 또는
[첫 3D 진동 문서](mechanics_modes3d_tutorial.md)를 보세요.
