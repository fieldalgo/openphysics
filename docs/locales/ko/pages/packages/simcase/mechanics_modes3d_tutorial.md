# 첫 3D 진동 문서: 강철 팔의 울림

[English](../../../../../packages/simcase/mechanics_modes3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

부품의 고유진동수를 구하고, 진동수마다 어느 쪽으로 움직이는지 봅니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 약 2초 걸렸습니다. 저장소 루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

길이 80 mm, 폭 4 mm, 높이 10 mm인 강철 팔의 왼쪽 끝을 붙잡았습니다. 두드리면 고유진동수로 울립니다. 모터가 그 진동수로 흔들면 다른
진동수일 때보다 훨씬 크게 움직입니다.

[`modes_arm3d.json`](../../../../../../examples/simcase/modes_arm3d.json)을 열어 다음 순서로 읽으세요.

| 부분 | 뜻 |
|---|---|
| `geometry`, `supports` | [첫 3D 응력 문서](mechanics_elasticity3d_tutorial.md)의 팔. `left` 면을 붙잡습니다. 단위 없이 적은 형상의 수는 `length_unit`, 곧 mm 단위입니다 |
| `materials` | 영률 200 GPa, 푸아송 비 0.3, `mass_density` 7850 kg/m³ |
| `mode_count` | 가장 낮은 진동수 여섯 개 |
| `element_order` | 2: 10절점 요소라서 거친 메시에서도 바르게 휩니다 |
| `mesh.element_size` | 2.5 mm |

하중은 없습니다. 고유진동수는 모양, 재료, 지지만으로 정해집니다.

## 2. 손으로 계산하기

보 이론으로 굽힘 진동수를 구합니다. 움직이는 방향의 변 길이가 중요하므로, 위아래(10 mm)보다 옆(4 mm)으로 더 낮게 울립니다.

```text
c        = sqrt(E / density)                          = 5048 m/s
sideways = 1.875^2 / (2 pi L^2) x c x 4 mm / sqrt(12)  =  510 Hz
up, down = 1.875^2 / (2 pi L^2) x c x 10 mm / sqrt(12) = 1274 Hz
```

`sideways`는 옆, `up, down`은 위아래입니다. 1.875 자리에 4.694와 7.855를 넣으면 다음 굽힘 진동이 나옵니다. 스크립트는 가장 낮은 비틀림
6280 Hz도 계산합니다.

## 3. 실행하고 비교하기

```sh
python -m simcase run examples/simcase/modes_arm3d.json -o out/modes
```

실행에 경고는 없습니다. [스크립트](../../../../../../examples/simcase/arm_modes.py)는 같은 문서를 실행하고, 움직임마다 이름을 붙이고, 손 계산과 비교하고, 그림을
그립니다.

```sh
python examples/simcase/arm_modes.py --output arm_modes.png
```

![움직임의 크기로 칠한, 팔의 가장 낮은 여섯 움직임](../../../../../gallery/arm_modes.png)

어두운 곳은 가만히 있고 노란 곳이 가장 크게 움직입니다. 회색 선은 멈춰 있는 팔입니다. 제목의 `sideways`는 옆, `up and down`은 위아래,
`twist`는 비틀림입니다.

| 움직임 | 실행 | 손 계산 | 차이 |
|---|---|---|---|
| 옆 | 512.0 Hz | 509.6 Hz | +0.5 % |
| 위아래 | 1263.5 Hz | 1274.0 Hz | −0.8 % |
| 옆, 멈춘 곳 하나 | 3172.3 Hz | 3193.7 Hz | −0.7 % |
| 비틀림 | 6448.3 Hz | 6280.1 Hz | +2.7 % |
| 위아래, 멈춘 곳 하나 | 7411.1 Hz | 7984.3 Hz | −7.2 % |
| 옆, 멈춘 곳 둘 | 8733.0 Hz | 8942.5 Hz | −2.3 % |

**7 % 차이는 손 계산의 한계입니다.** 손 계산의 보는 휘기만 하고 전단 변형은 하지 않습니다. 얇은 팔의 긴 물결에는 괜찮지만 높은 팔의
짧은 물결에는 잘 맞지 않습니다.

**움직임의 크기에는 뜻이 없습니다.** 모드는 모양과 진동수를 말할 뿐, 팔이 얼마나 움직이는지는 말하지 않습니다. 그것을 알려면 하중과
감쇠가 필요합니다.

## 4. 메시 확인하기

| 요소 | 가장 낮은 진동수 | 경고 | 시간 |
|---|---|---|---|
| `element_order` 2, 5 mm | 513.4 Hz | 없음 | 0.1초 |
| `element_order` 2, 2.5 mm | 512.0 Hz | 없음 | 0.5초 |
| `element_order` 2, 2 mm | 511.8 Hz | 없음 | 2.3초 |
| `element_order` 1, 2.5 mm | 648.5 Hz | `W-P1-LOCKING` | 0.1초 |
| `element_order` 1, 1 mm | 533.0 Hz | 없음 | 2.3초 |

1차 요소(`element_order` 1, 기본값)는 굽힘에 너무 뻣뻣해서 진동수가 높게 나옵니다. 경고가 없는 1 mm 메시도 4 % 틀립니다. 휘는 부품에는
`element_order` 2를 쓰세요.

## 5. 입력 하나 바꾸기

JSON 파일을 복사해 값 하나를 바꾸고 사본을 실행하세요.

| 바꾼 것 | 가장 낮은 진동수 | 손 계산 |
|---|---|---|
| 원래 값 | 512.0 Hz | 509.6 Hz |
| 길이 60 mm: `xmax` | 911.1 Hz | 906.0 Hz |
| 폭 8 mm: `ymax` | 1017.4 Hz | 1019.2 Hz |
| 알루미늄: 70 GPa, 0.33, 2700 kg/m³ | 517.2 Hz | 514.1 Hz |

모터의 진동수에서 멀어지게 하려면 팔을 짧거나 넓게 만드세요. 알루미늄은 거의 도움이 되지 않습니다. 더 무르지만 거의 같은 비율로
가볍기 때문입니다.

**틀리기 쉬운 것**

- **실제보다 뻣뻣한 지지.** 여기서는 끝 면 전체가 움직이지 못합니다. 나사나 용접은 조금 밀리므로 실제 부품은 더 낮게 울립니다.
- **빠진 질량.** 팔에 붙은 것은 모두 진동수를 낮춥니다. 밀도와 함께 형상에 넣으세요.
- **모드가 모자람.** 부품을 흔드는 가장 높은 진동수보다 넉넉히 위까지 모드를 구하세요.

## 6. 한계 알기

- **감쇠가 없습니다.** 팔이 얼마나 오래 울리는지는 알 수 없습니다. 흔드는 하중에 대한 움직임은
  [`mechanics.harmonic3d`](mechanics_harmonic3d.md)로 계산하세요.
- **하중이 없습니다.** 당기면 진동수가 오르고 누르면 내려갑니다. 이때는
  [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md)를, 도는 부품에는
  [`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md)를 쓰세요.
- **부품을 붙잡아야 합니다.** 떠 있는 물체는 거부됩니다.

이어서 [`mechanics.modes3d` 계약](mechanics_modes3d.md)과 [검증](mechanics_modes3d.md#검증), 또는
[하중을 받는 첫 진동 해석](../galerkin/prestressed_modes3d_tutorial.md)을 보세요.
