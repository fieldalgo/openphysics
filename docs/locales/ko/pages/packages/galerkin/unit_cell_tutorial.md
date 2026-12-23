# 셀 하나의 유효 물성과 층판 이론 비교

[English](../../../../../packages/galerkin/unit_cell_tutorial.md) | **한국어**

수지 속에 구리가 든 셀 하나의 열전도도, 강성, 열팽창을 구합니다. 정확한 답이 있는 경우로 먼저 확인하고, 구리를 패드로 나누면 층판
이론이 얼마나 벗어나는지 봅니다.

## 1. 예제 실행

활성화한 Python 3.12 환경의 저장소 루트에서 실행합니다.

```sh
python -m pip install -e packages/galerkin -e packages/galerkin-refsol
python examples/galerkin/unit_cell_laminate.py
```

몇 초 걸리며 다음을 출력합니다.

```text
                            sheet cell    laminate    pad cell   laminate*
k in plane, W/(m K)             160.15      160.15       0.867      102.59
k through, W/(m K)             0.41649     0.41649     0.40821     0.33595
E in plane, GPa                   50.1        50.1       11.45      33.324
E through, GPa                  8.5947      8.5947      7.1262      6.8941
expansion in plane, ppm/K       18.829      18.829      36.664      20.408
expansion through, ppm/K        68.649      68.649      58.414      79.816
* the copper of the pad, spread into a sheet
```

[셀](../../../../../../examples/galerkin/unit_cell_laminate.py)은 가운데에 40 µm 구리층이 든 100 µm 수지 정육면체이고, x·y·z로 끝없이
반복됩니다. 재료 상수는 근사 예제 입력입니다.

| 열 | 구리층 | 방법 |
|---|---|---|
| `sheet cell` | 꽉 찬 판, 구리 40 % | [주기 셀](homogenization.md) |
| `laminate` | 같음 | 평평한 층의 닫힌 식 |
| `pad cell` | 80 µm 정사각 패드, 간격 20 µm, 구리 25.6 % | 주기 셀 |
| `laminate*` | 패드의 구리를 판으로 고르게 편 것 | 평평한 층의 닫힌 식 |

## 2. 답을 아는 경우로 확인하기

꽉 찬 판은 층판이므로 앞의 두 열이 같아야 하고, 실제로 같습니다. 정확한 장이 층마다 1차식이어서, 요소 면이 층을 따르는 메시라면 모두
그렇습니다. 직접 쓸 재료로도 이런 경우를 먼저 돌려 보십시오. 단위를 잘못 쓰거나 지역을 바꿔 넣은 것을 잡아 줍니다. 다만 이 경우에는
메시 오차가 없으므로 메시가 너무 거친 것은 잡지 못합니다.

## 3. 패드 셀 읽기

![패드 셀의 응력과 물성별 층판 대비 비율](../../../../../gallery/unit_cell_laminate.png)

- **면내 열전도도는 103이 아니라 약 1 W/(m K)입니다.** 열이 패드 사이의 수지를 건너야 합니다. 층판에는 이어진 구리 길이 있지만
  패드에는 없습니다.
- **면내 강성은 층판의 약 3분의 1이고 면내 열팽창은 거의 두 배입니다.** 수지 틈이 늘어나므로 구리가 수지를 덜 붙잡습니다.
- **두께 방향은 층판이 더 가깝습니다.** 탄성률은 몇 %, 열전도도는 약 20 %, 열팽창은 27 % 차이입니다. 패드가 고르게 편 판보다 두꺼워
  위아래 수지가 더 얇습니다.

왼쪽 그림은 셀이 자유롭게 늘어나면서 1 K 따뜻해졌을 때 안에 남는 응력입니다. 평균은 0이지만 국소 응력은 0이 아니며 패드 모서리에서
가장 큽니다.

## 4. 메시 확인

그림은 한 변을 10이 아니라 20으로 나눈 결과입니다(약 80초, matplotlib 필요).

```sh
python examples/galerkin/unit_cell_laminate.py --cells 20 --figure unit_cell_laminate.png
```

| 패드 셀 | 한 변 10 | 한 변 20 | 변화 |
|---|---|---|---|
| 면내 k, W/(m K) | 0.867 | 0.823 | −5.1 % |
| 두께 방향 k, W/(m K) | 0.408 | 0.403 | −1.2 % |
| 면내 E, GPa | 11.45 | 10.68 | −6.7 % |
| 두께 방향 E, GPa | 7.13 | 6.84 | −4.0 % |
| 면내 열팽창, ppm/K | 36.7 | 37.4 | +2.0 % |
| 두께 방향 열팽창, ppm/K | 58.4 | 58.2 | −0.4 % |

메시를 나누면 열전도도와 강성은 정확한 값을 향해 내려옵니다. 열팽창은 어느 쪽으로도 움직일 수 있습니다. 이 값들은 1 %까지 수렴하지
않았지만 3절의 결론은 달라지지 않습니다. 패드 모서리의 응력은 메시를 나눌수록 계속 커지므로 최댓값으로 읽지 마십시오.

## 5. 결과 쓰기

구한 텐서로 전체 영역을 한 재료로 보는 3D 풀이를 할 수 있습니다.

```python
import sys
sys.path.insert(0, "examples/galerkin")
from unit_cell_laminate import PAD, cell, solve
_, solid = solve(cell(PAD, 10))
stiffness, expansion = solid.elasticity_tensor, solid.linear_expansion_coefficient
```

[`solve_thermoelasticity_3d`](thermoelasticity3d.md)에 `elasticity_tensor`와 `linear_expansion_coefficient`로 넣습니다. 부품이 셀보다 훨씬
클 때만 뜻이 있습니다. 평균 응력과 변형률을 주며 패드의 국소 응력은 주지 않습니다.
