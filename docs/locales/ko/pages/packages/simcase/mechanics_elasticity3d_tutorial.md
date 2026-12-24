# 첫 3D 응력 문서: 하중을 받는 강철 팔

[English](../../../../../packages/simcase/mechanics_elasticity3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

3D 응력 모델을 JSON 파일 하나로 쓰고, 실행하고, 답을 어디까지 믿을 수 있는지 확인합니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 약 2초 걸렸습니다. 저장소 루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

길이 80 mm, 폭 4 mm, 높이 10 mm인 강철 팔의 왼쪽 끝을 붙잡았습니다. 40 N의 하중이 오른쪽 끝을 아래로 누릅니다.

[`elastic_arm3d.json`](../../../../../../examples/simcase/elastic_arm3d.json)을 열어 다음 순서로 읽으세요.

| 부분 | 뜻 |
|---|---|
| `geometry` | 80 × 4 × 10 mm 상자를 채우는 강철 한 층 |
| `materials` | 영률 200 GPa, 푸아송 비 0.3 |
| `supports` | `left` 면(x = 0)은 `fixed`: 어느 방향으로도 움직이지 못합니다 |
| `traction` | `right` 면(x = 80 mm)에 z 방향 −1 MPa. 넓이 40 mm²를 곱하면 아래로 40 N입니다 |
| `mesh.element_size` | 1 mm. 높이 방향으로 요소가 10개입니다 |

`left`와 `right`는 x가 가장 작은 면과 가장 큰 면이고, `bottom`과 `top`은 y, `z0`과 `z1`은 z 방향의 면입니다. 어느 키도 말하지 않은 면은
자유롭습니다.

## 2. 손으로 계산하기

보 이론으로 끝의 처짐과 윗면의 응력을 구합니다.

```text
I     = 4 x 10^3 / 12 = 333.3 mm^4
bend  = F L^3 / (3 E I)              = 102.4 um
shear = F L / (5/6 A G)              =   1.2 um
total                                = 103.6 um
stress at half length = F (L/2) (h/2) / I = 24.0 MPa
```

`bend`는 굽힘, `shear`는 전단에 의한 처짐이고, 마지막 줄은 길이의 절반 되는 곳의 응력입니다.

## 3. 실행하고 비교하기

```sh
python -m simcase run examples/simcase/elastic_arm3d.json -o out/arm
```

실행에 경고는 없습니다. [스크립트](../../../../../../examples/simcase/elastic_arm.py)는 같은 문서를 실행하고, 보 이론을 더해 그림을
그립니다.

```sh
python examples/simcase/elastic_arm.py --output elastic_arm.png
```

![길이 방향 응력으로 칠한 휜 팔과, 보 이론과 비교한 처짐](../../../../../gallery/elastic_arm.png)

- **위:** 위쪽은 늘어나고(빨강) 아래쪽은 눌립니다(파랑). 둘 다 붙잡은 쪽으로 갈수록 커집니다.
- **아래:** 실행한 팔은 보 이론보다 조금 덜 휩니다.

| 값 | 실행 | 보 이론 |
|---|---|---|
| 끝의 처짐 | 99.5 µm | 103.6 µm |
| 길이 절반에서 윗면의 응력 | 22.3 MPa | 24.0 MPa |
| 지지의 힘 | 위로 40.000 N | 40 N |

**힘은 맞는데 처짐은 4 % 작습니다.** 힘이 맞는다고 메시가 충분한 것은 아닙니다. 이 문서 종류의 요소는 굽힘에 너무 뻣뻣하고, 얼마나
그런지는 더 잔 메시로만 알 수 있습니다.

| `element_size` | 높이 방향 개수 | 끝의 처짐 | 차이 | 시간 |
|---|---|---|---|---|
| 5 mm | 2 | 66.1 µm | −36 % | 0.1초 미만 |
| 2.5 mm | 4 | 82.6 µm | −20 % | 0.1초 |
| 2 mm | 5 | 89.9 µm | −13 % | 0.1초 |
| 1 mm | 10 | 99.5 µm | −4 % | 1.2초 |
| 0.8 mm | 13 | 100.7 µm | −3 % | 3.0초 |

처음 세 실행은 `W-P1-LOCKING` 경고를 냅니다. 마지막 둘은 경고가 없지만 아직 몇 퍼센트 틀립니다. 언제나 두 메시를 비교하세요.

## 4. 입력 하나 바꾸기

JSON 파일을 복사해 값 하나를 바꾸고 사본을 실행하세요.

| 바꾼 것 | 끝의 처짐 | 보 이론 |
|---|---|---|
| 원래 값 | 99.5 µm | 103.6 µm |
| 높이 12 mm: `zmax`와 `thickness` | 70.2 µm | 72.4 µm |
| 길이 60 mm: `xmax` | 42.1 µm | 44.1 µm |
| 폭 8 mm: `ymax` (하중도 두 배가 됨) | 99.3 µm | 103.6 µm |
| 알루미늄: 70 GPa | 284.4 µm | 296.1 µm |

높이를 조금만 늘려도 처짐이 크게 줄어듭니다. 알루미늄 팔의 응력은 강철 팔과 같습니다. 재료가 하나이면 응력은 하중과 모양만으로
정해집니다.

**틀리기 쉬운 것**

- **지지에서 나오는 최대 응력.** 요약은 붙잡은 끝에서 최대 폰 미제스 응력 51.1 MPa를 줍니다. 이 값은 메시에 따라 바뀝니다. 완전히 붙잡은
  모서리의 응력에는 상한이 없기 때문입니다. 인용하지 마세요. 지지에서 높이만큼 이상 떨어진 곳의 응력을 읽으세요.
- **응력 자리에 힘을 적음.** `traction`은 넓이로 나눈 힘입니다. 힘을 면의 넓이로 나누세요.
- **지지가 모자람.** 물체가 아직 미끄러지거나 돌 수 있으면 실행이 거부되고, 어떤 움직임이 남았는지 알려 줍니다.

## 5. 한계 알기

- **작은 처짐만 맞습니다.** 팔이 이 이론에 비해 너무 많이 돌면 `W-SMALL-STRAIN` 경고가 나옵니다.
- **항복이 없습니다.** 응력은 하중에 따라 끝없이 커집니다. 재료의 강도와 직접 비교하거나
  [`mechanics.plasticity3d`](mechanics_plasticity3d.md)를 쓰세요. 이 종류에는 거친 메시에서도 바르게 휘는 2차 요소도 있습니다.
- **시간에 따라 변하지 않는 하중만 다룹니다.** 진동은 [`mechanics.modes3d`](mechanics_modes3d.md)로 계산하세요.
- **얇은 판과 긴 골조**는 [쉘](mechanics_shell.md)과 [골조](frame3d.md)가 더 빠르고 정확합니다.

이어서 [`mechanics.elasticity3d` 계약](mechanics_elasticity3d.md)과 [검증](mechanics_elasticity3d.md#검증), 또는
[첫 3D 열 문서](thermal_steady3d_tutorial.md)를 보세요.
