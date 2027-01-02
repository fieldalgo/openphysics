# 문서의 층 적층과 재료 값(`simcase.stack`)

[English](../../../../../packages/simcase/stack.md) | **한국어**

[형식 0.3 문서](document_format.md)는 이미 층으로 된 부품의 형상과 재료를 적습니다.
`simcase.stack`은 이 둘을 다른 프로그램(전원·신호 무결성 도구 등)에 넘깁니다. 그 프로그램은
simcase가 푸는 데 쓰는 치수와 물성 값을 그대로 씁니다. 사용자는 값을 문서에 한 번만 적습니다.

```python
from simcase.stack import read_stack

stack = read_stack("column.json")       # 경로, JSON 텍스트, dict 또는 simcase.Document
for layer in stack.layers:              # 아래에서 위로
    print(layer.name, layer.material, layer.z0, layer.z1, layer.thickness)   # 미터
(xmin, xmax), (ymin, ymax) = stack.footprint                                  # 미터
sigma = stack.value("plane", "electrical_conductivity", temperature=316.5)    # S/m
eps = stack.value("buildup", "relative_permittivity")                        # (3.3+0j)
```

## 읽는 것

- **먼저 문서 전체.** `read_stack`은 simcase 자신의 리더로 문서를 읽습니다. 그래서 문서를
  받아들이거나 거부하는 것은 `simcase.run`과 똑같습니다. 거부는 진단이 붙은 `DocumentError`입니다:
  모르는 재료, 모르는 `physmat:` 이름, 범위 밖 값, `loss_tangent`처럼 simcase의 어떤 물리도 읽지
  않는 성질.
- **`layers` 특징 하나만 가진 `3d` 구성 요소 하나.** 층은 모두 슬래브(각 층이 `material`을 지정)여야
  합니다. 풋프린트는 구성 요소의 영역 직사각형입니다. 풋프린트 층, 다른 특징, `2d` 구성 요소, 빈 층은
  거부합니다(`E-CONTRACT`).
- **길이**는 문서의 1 pm 격자에서 가져와 미터로 한 번만 반올림합니다: `float(Fraction(pm, 10**12))`.
  압출한 열 메시가 층 경계를 놓는 double과 같은 값입니다.
- **로컬 재료의 값**은 리더가 저장한 SI 값(`Document.si["materials"]`)을 그대로 돌려줍니다.
  `relative_permittivity`처럼 복소수로 담는 성질은 실수로 써도 복소수로 남습니다.
- **`physmat:<이름>` 기록의 값**은 physmat 자신의 것입니다: 상수, 또는
  [온도 표](../physmat/overview.md#온도-표-출처-있음-선형-외삽-없음)(`*_vs_temperature`).
  성질 이름은 physmat의 이름입니다(`thermal_conductivity`, `electrical_conductivity`, `youngs_modulus`,
  `poisson_ratio`, `density`). 표가 아닌 physmat 온도 모델(`Cu`의 Hust–Lankford k(T))은 거부합니다(`E-CONTRACT`).
- **온도 표**는 주어진 온도에서 계산합니다. 로컬 [`temperature_table`](thermal_conductivity_table.md)도
  같습니다. 온도는 K 단위 숫자이거나 `"300 K"` 같은 텍스트입니다. 점 사이는 선형이고, 비저항을 담은
  physmat 표는 비저항에 선형입니다. 표 밖의 온도는 거부합니다. 외삽하거나 끝값으로 자르지 않습니다.
  상수에 준 온도는 확인만 하고 쓰지 않습니다.

## 거부

`StackError`는 `code`와 `path`를 가진 `CodedError`입니다.

| 코드 | 언제 |
|---|---|
| `E-KEY-UNKNOWN` | 적층에 없는 층·재료 이름, 등록부 물리량이 아닌 성질 이름 |
| `E-PROPERTY-MISSING` | 재료가 그 성질을 주지 않음 |
| `E-KEY-MISSING` | 온도 없이 온도 표를 읽음, 구성 요소가 여럿인 문서에서 이름을 주지 않음 |
| `E-DOMAIN` | 표 밖 온도(메시지에 범위), NaN, 0 K 이하 |
| `E-UNIT-DIMENSION`, `E-UNIT-UNKNOWN` | 온도가 아닌 온도 텍스트 |
| `E-CONTRACT` | 위 범위 밖의 형상, 등록부 단위가 아닌 단위의 성질, 표가 아닌 모델 |

## 예와 확인

`tests/simcase/data/layered_column.json`은 다섯 층 패키지 기둥입니다: 코어, 구리 평면
(`physmat:copper_vs_temperature`), 빌드업, 인터포저, 메모리, 11.5 × 7.6 mm. **치수와 값은 가정이며
측정값이 아닙니다.** `thermal.steady3d`로 실행합니다. `tests/simcase/test_stack.py`는 다음을 확인합니다.
- 층 높이는 pm 격자를 한 번 반올림한 값이고, 모든 높이가 열 메시의 노드 높이입니다(비트 동일).
- 로컬 값은 `Document.si`와, 표 값은 physmat의 값과 `float.hex`로 같습니다.
- 열 불균형은 1e-9 W 이하입니다.
- 위의 거부마다 그 코드가 나옵니다.

## 한계

- 패턴은 읽지 않습니다: 평면의 구멍, 기판보다 작은 다이, 풋프린트 층.
- 전력 같은 하중은 적층에 들어가지 않습니다.
- `loss_tangent`은 쓸 수 없습니다. simcase는 자신의 어떤 물리도 읽지 않는 성질을 거부합니다.
- simcase 자신의 물리 가운데 구리의 `electrical_conductivity` 표를 읽는 것은 [Joule](electric_joule.md) 종류와
  [열전](thermoelectric3d.md#온도-표) 종류, 그리고 [열과의 반복](multiphysics_document.md#온도를-따르는-전도도)에서의 `electric.steady3d`이며, 로컬 재료가 그 기록을 이름으로 가리킬 때입니다. `read_stack`은 같은 규칙으로 계산합니다.
