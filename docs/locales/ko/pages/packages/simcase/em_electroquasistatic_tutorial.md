# 첫 절연 계산: 기름과 프레스보드에 건 직류 전압

[English](../../../../../packages/simcase/em_electroquasistatic_tutorial.md) | **한국어**

[문서 홈](../../index.md)

두 겹의 절연층에 직류 전압을 걸고, 전기장이 한 층에서 다른 층으로 옮겨 가는 모습을 JSON 문서로 계산합니다.

**준비물:** `simcase`. 리눅스 컨테이너의 스레드 하나에서 약 2초 걸렸습니다. 저장소
루트에서 설치합니다.

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. 문제 정하기

두 극판 사이에 기름과 프레스보드(절연 판지)가 1 mm씩 겹쳐 있습니다. 시각 0에 위 극판이 1 kV가 됩니다.

[`em_charging_two_layer_insulation.json`](../../../../../../examples/simcase/em_charging_two_layer_insulation.json)을 여세요.

| 입력 | 기름 | 프레스보드 |
|---|---|---|
| `relative_permittivity` | 2.2 | 4.4 |
| `electrical_conductivity` | 3 × 10⁻⁹ S/m | 1 × 10⁻¹⁰ S/m |

이 값은 예제 입력이고 어떤 제품의 자료가 아닙니다. 시각은 120 ms까지 28개이고, 처음에 촘촘합니다.

**돌리기 전에 생각해 보세요.** 첫 순간에는 층을 건너간 전하가 없으므로, 두 층은 직렬로 이은 축전기처럼 전압을 나눕니다. 유전율이
작은 쪽이 더 받습니다. 오래 지나면 새는 전류만 남아 직렬로 이은 저항처럼 나눕니다. 도전율이 작은 쪽이 더 받습니다. 그 사이에 두 층이
만나는 면에 전하가 모이고, 두께가 같은 두 층이면 시정수는 다음과 같습니다.

```text
tau = eps0 (2.2 + 4.4) / (3e-9 + 1e-10) = 18.9 ms
```

## 2. 실행하고 그림 읽기

문서는 그대로 실행할 수 있습니다.

```sh
python -m simcase run examples/simcase/em_charging_two_layer_insulation.json -o out/insulation
```

[스크립트](../../../../../../examples/simcase/charging_insulation.py)는 같은 문서를 실행해 공식과 비교하고 그림을 그립니다.

```sh
python examples/simcase/charging_insulation.py --output charging_insulation.png
```

![시간에 따른 기름과 프레스보드의 전기장, 그리고 그 사이의 전하](../../../../../gallery/charging_insulation.png)

- **왼쪽:** 전기장이 기름에서 프레스보드로 옮겨 갑니다. 선은 공식, 점은 실행 결과입니다.
- **오른쪽:** 만나는 면의 전하가 늘다가 멈춥니다.

| 출력되는 값 | 프레스보드 | 기름 |
|---|---|---|
| 전압을 건 직후 | 333.3 V | 666.7 V |
| 120 ms 뒤 | 966.7 V | 33.3 V |

프레스보드가 받는 전기장은 첫 순간의 세 배 가까이로 늘어납니다. 정전기 계산은 첫 줄만 주므로 이것을 놓칩니다. 공식과의 가장 큰
차이는 0.44 V이고, 시간 간격의 길이에서 옵니다.

## 3. 입력 하나 바꾸기

스크립트를 복사해 맨 위의 상수 하나를 바꾸세요. 사본은 같은 폴더에 둡니다.

| 바꾼 것 | 시정수 | 120 ms 뒤의 프레스보드 |
|---|---|---|
| 원래 값 | 18.9 ms | 966.7 V |
| `OIL_CONDUCTIVITY = 3e-10` | 146 ms | 566.8 V, 아직 오르는 중 |
| `BOARD_CONDUCTIVITY = 1e-11` | 19.4 ms | 995.4 V |
| `BOARD_CONDUCTIVITY = 3e-9` (기름과 같게) | 9.7 ms | 500.0 V |

첫 순간은 모든 줄에서 333.3 V입니다. 도전율과 상관이 없습니다.

**틀리기 쉬운 것**

- **시간 간격이 너무 김.** 문서의 시각을 0과 120 ms 둘만 두면 프레스보드가 1094.3 V를 받습니다. 건 전압 1000 V보다 크니 있을 수
  없는 값입니다. 실행은 `W-CHARGE-REVERSAL` 경고를 냅니다. 메시지가 말하는 재료의 `ε/σ`(여기서는 기름의 6.5 ms)의 2.4배보다 간격을
  짧게 하세요.
- **너무 일찍 멈춤.** 마지막 값이 아직 변하고 있으면 끝난 상태가 아닙니다. 끝 시각을 시정수와 비교하세요.
- **어림잡은 도전율.** 마지막 전기장은 도전율이 정합니다. 절연물의 도전율은 온도, 수분, 전기장에 따라 열 배, 백 배씩 달라집니다. 예상하는
  범위를 모두 돌려 보세요.

다른 경고는 [실행에 경고가 나왔을 때](../../guide/warnings.md)를 보세요.

## 4. 한계 알기

- **절연 파괴는 다루지 않습니다.** 결과는 전기장입니다. 재료의 절연 내력과는 직접 비교하세요.
- **도전율이 일정합니다.** 여기서는 전기장이나 온도에 따라 바뀌지 않습니다.
- **자기 효과가 없습니다.** 높은 주파수에서 금속에 흐르는 전류는 [와전류](em_eddy_current_tutorial.md)로 계산하세요.
- 모델 안에 금속이 있으면 전류와 손실의 처음 값은 쓸 수 없습니다. 어느 값인지는
  [엔진 문서](../galerkin/electroquasistatic.md#첫-순간의-상태)에 있습니다.

이어서 주파수에서도 푸는 [2D 문서의 계약](em_electroquasistatic2d.md), [3D 문서](em_electroquasistatic3d.md),
[엔진](../galerkin/electroquasistatic.md)을 보세요.
