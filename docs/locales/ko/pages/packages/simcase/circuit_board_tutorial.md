# 회로 기판의 부품은 얼마나 뜨거워질까

[English](../../../../../packages/simcase/circuit_board_tutorial.md) | **한국어**

[문서 홈](../../index.md) · [시작하기](../../getting-started/index.md)

80 × 60 × 1.6 mm 기판에 온전한 구리면 하나가 있고, 2 W 프로세서(15 × 15 mm)와 1 W 레귤레이터(6 × 6 mm)가 25 °C의 잔잔한 공기
속에 있습니다. 설치한 패키지만으로 풀리며, 3D 메셔 `meshloom`은 필요 없습니다.

```sh
python -m simcase example circuit_board_cooling -o board.json
python -m simcase run board.json
```

2초쯤 뒤에 이런 줄이 나옵니다.

```text
highest temperature by region: regulator 356.314 K (83.16 degC), copper_plane 356.251 K (83.1 degC), pcb 356.251 K (83.1 degC), processor 345.661 K (72.51 degC)
```

**손으로 확인하기.** 3 W가 모두 표면으로 나갑니다. 3 W / (10 W/(m² K) × 0.00968 m²) = 31 K이므로 기판은 평균 56 °C입니다. 부품은 이보다 뜨겁고 먼 모서리는 이보다 차가워야 합니다.

## 내 기판 넣기

- **모양.** 부품마다 `box` 하나이고, 모서리 좌표는 mm입니다. `domain`을 기판과 가장 높은 부품이 다 들어가게 잡으십시오. 밖으로 나간 부분은 잘립니다. 상자는 서로 닿아야 합니다. 부품은 기판이 끝나는 높이, 여기서는 1.635 mm에서 시작합니다. 더 낮게 시작한 부품은 그 자리의 구리를 갈음하여 더 뜨거워집니다.
- **전력.** `heat_source_density`는 전력을 부품의 부피로 나눈 값입니다. 2 W / (15 × 15 × 1 mm³) = 8.889e6 W/m³. 부품의 크기를 바꾸면 다시 구하십시오. 실행이 와트를 찍습니다: `heat made in the body: processor 2 W, regulator 1 W; together 3 W`.
- **공기.** `z0`은 밑면, `z1`은 가장 높은 부품들의 윗면, `void`는 기판 윗면의 나머지와 부품의 옆면입니다. 부품의 높이가 다르면 낮은 것의 윗면은 `void`에 듭니다. 기판의 네 옆면은 `x0`, `x1`, `y0`, `y1`이며, 예제는 단열로 둡니다. 여기에도 공기를 대면 레귤레이터가 81.4 °C입니다.
- **구리.** 빼지 마십시오. 구리가 전혀 없는 같은 기판은 약 300 °C로 나옵니다. 맨 FR-4(0.3 W/(m K))는 열을 퍼뜨리지 못하기 때문입니다. 빈 곳이 있는 면이면 덮인 비율만큼 열전도도를 줄이십시오.
- **요소 크기.** 8, 4, 3, 2 mm가 83.0, 83.2, 83.2, 83.3 °C를 줍니다. 더 줄일 필요가 없습니다. 이 구리처럼 얇은 층이 있으면 약 2 mm 아래에서는 뒤따르는 응력이 풀리지 않아 거부됩니다.

답을 가장 크게 좌우하고 스스로 골라야 하는 수가 `heat_transfer_coefficient`입니다.

| 기판 둘레의 공기 | 대략의 값 |
|---|---:|
| 잔잔한 공기, 무광 표면이 내는 복사열 포함 | 10 W/(m² K) |
| 잔잔한 공기, 반짝이는 금속이거나 좁은 케이스 속 | 5 W/(m² K) |
| 팬, 80 mm 기판을 따라 2 m/s | 20 W/(m² K), 복사를 더하면 25 |

어림값입니다. 낮은 값과 높은 값으로 한 번씩 돌려 두 답을 함께 보십시오. 팬의 값은 평판을 따르는 층류의 식 Nu = 0.664 Re^0.5 Pr^0.33입니다.

## 문서에 `thermoelastic`이라고 적힌 까닭

`thermal.steady3d`는 열만 풀지만, 상자로 된 물체의 메시를 `meshloom`으로 만듭니다. `mechanics.thermoelastic3d`는 먼저 같은 정상 열을 풀며, 메셔가 필요 없는 육면체 격자 위에서도 풉니다. 재료의 강성과 팽창,
`stress_free_temperature`, `supports`는 그다음에 푸는 응력을 위한 것입니다. **온도는 이 값들과 무관합니다.** 예제의 응력은 실제
기판의 것이 아닙니다. 기판이 떨어지지 않는 탁자에 놓여 있고, 땜납은 들어 있지 않습니다.

Studio는 아직 이 문서를 실행하지 않으며, 그렇다고 알립니다. `simcase run`으로 실행하십시오.

[`thermal.steady3d`](thermal_steady3d.md)는 `meshloom`이 있어도 이 기판을 거부합니다. 사면체가 0.035 mm 구리만큼 작아야 해서 약 5천만 개가 필요하기 때문입니다. Python에서는
[`meshine.extrude`](../meshine/overview.md)와 `galerkin.thermal3d.solve_steady_heat_3d`가 이 기판에 83.0 °C를 줍니다.
