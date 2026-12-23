# layers 구성 요소를 Wavebit RCWA 스택으로 (3단계 첫 변환, 실험 단계)

[English](../../../../../packages/simcase/geometry_wavebit.md) | **한국어**

[문서 홈](../../index.md)

**상태: 실험 단계.** `simcase.geometry_wavebit.rcwa_stack`은 [버전 1 형상 문서](geometry_document.md)의
`3d` 구성 요소 하나를 [Wavebit](https://github.com/fieldalgo/wavebit)의 RCWA 해석기가 받는 스택으로
바꿉니다. 3단계의 첫 조각이며 버전 1이 이미 정의한 것만 씁니다. 계약에 키워드를 더하지 않습니다.
RCWA에 필요하지만 버전 1에 없는 것(스택 위아래의 매질, 재료 이름마다의 광학 재료)은 인자로 받습니다.
보완이 더해야 할 것은 [3단계 미리보기](geometry_document.md#3단계-미리보기-wavebit-동결-아님)에 있고,
그때까지 이 변환이 멈추는 곳은 [거부하는 것](#거부하는-것)에 있습니다.

Wavebit은 simcase의 의존성이 아닙니다. simcase 옆에 따로 설치합니다(`pip install wavebit`). 설치되어
있지 않으면 함수가 이름을 밝혀 거부하고 설치 방법을 알려 줍니다. 이 변환은 Wavebit 0.0.6으로
확인했습니다.

## 사용

```python
import wavebit
from wavebit import rcwa
from simcase.geometry_wavebit import rcwa_stack

document = {"openphysics": "0.3", "geometry": {
    "version": 1,
    "parameters": {"pitch": {"value": "450 nm"}, "dia": {"value": "200 nm"}},
    "components": {
        "cell": {"dimension": "2d", "length_unit": "nm", "depth": None,
                 "domain": {"xmin": "-pitch/2", "xmax": "pitch/2", "ymin": "-pitch/2", "ymax": "pitch/2"},
                 "background": {"material": "air"},
                 "features": [
                     {"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": "dia/2", "material": "TiO2"},
                     {"name": "notch", "type": "rect", "x": 40, "y": -30, "w": 100, "h": 60, "material": "air"}]},
        "meta": {"dimension": "3d", "length_unit": "nm",
                 "domain": {"xmin": "-pitch/2", "xmax": "pitch/2", "ymin": "-pitch/2", "ymax": "pitch/2",
                            "zmin": 0, "zmax": 600},
                 "background": {"material": "air"},
                 "features": [{"name": "stack", "type": "layers", "z0": 0,
                               "layers": [{"name": "pillars", "thickness": 600, "footprint": "cell"}]}]}}}}

materials = {"air": wavebit.Material(epsilon=1.0), "SiO2": wavebit.Material(epsilon=1.45 ** 2),
             "TiO2": wavebit.Material(epsilon=2.4 ** 2)}
lowered = rcwa_stack(document, materials=materials, above="air", below="SiO2")

problem = rcwa.Problem(stack=lowered.stack, units=lowered.units, excitation=rcwa.Excitation(
    wavelength=633.0, sources=(rcwa.PlaneWave(polarization="s"),)))
result = rcwa.run(problem, numerics=rcwa.Numerics(orders=(5, 5)))
print(float(result.R.sum()), float(result.T.sum()))    # 0.01578659763167098 0.9842134023683172
```

마지막 줄의 숫자는 이 예제가 Wavebit 0.0.6(CPython 3.13, NumPy 2.5.5, SciPy 1.18.1)에서 출력한
값입니다. 11 x 11 차수로 한 번 푼 값이며 수렴한 결과가 아닙니다.

`rcwa_stack(document, *, materials, above, below, component=None, length_unit=None)`:

| 인자 | 뜻 |
|---|---|
| `document` | 형식 0.3 문서(dict), `simcase.Document`, 또는 파싱한 `GeometryModel` |
| `materials` | 구조가 쓰는 모든 재료 이름을 Wavebit 재료에 대응시킵니다 |
| `above`, `below` | 마지막 층 위와 첫 층 아래 반공간 매질의 이름(`materials`의 키) |
| `component` | 변환할 `3d` 구성 요소. footprint로 쓰이지 않는 구성 요소가 하나뿐이면 생략할 수 있습니다 |
| `length_unit` | 돌려주는 길이의 Wavebit 단위: `m`, `mm`, `um`, `nm`. 기본값은 구성 요소의 단위이고, 넷에 없으면 가장 가까운 것입니다. `pm`과 `Angstrom`은 `nm`, `mil`은 `um`, `cm`과 `in`은 `mm` |

`RcwaStack`을 돌려줍니다.

| 필드 | 값 |
|---|---|
| `stack` | `wavebit.rcwa.Stack`: 주기, 아래에서 위로 놓인 층, `top`과 `bottom` |
| `units` | `length_unit`의 `wavebit.Units`. 입사파의 파장도 같은 단위로 씁니다 |
| `component`, `length_unit` | 변환한 구성 요소와 길이의 단위 |
| `layers` | 문서의 층 이름. `stack.layers`와 같은 순서 |
| `regions` | 층마다 `stack.layers[i].regions` 뒤에 있는 footprint 피처의 id. 칠하는 순서이며 판 층은 비어 있습니다 |

## 변환하는 것

구성 요소는 `3d`여야 하고, z 범위가 구성 요소의 z 범위와 같은 `layers` 피처를 정확히 하나 가져야
합니다.

| 문서 | Wavebit |
|---|---|
| 구성 요소의 x-y 도메인 | 주기. 축에 나란한 사각 셀입니다. 셀의 중심이 Wavebit의 원점입니다. Wavebit은 도형을 셀 중심에서 재므로 도메인은 어디에 있어도 됩니다 |
| `z0`에서 위로 쌓인 층 | `Stack.layers`, 아래에서 위로 |
| 판 층(`material`) | 균일한 `Layer` |
| footprint 층(`footprint`, `map`) | `Layer` 하나. footprint의 배경이 층의 배경이고, footprint의 피처가 목록 순서대로 층의 영역입니다. 문서의 "나중 것이 이긴다" 규칙이 Wavebit의 칠하는 순서와 같습니다. `map`은 영역이나 `background`의 재료를 바꿉니다 |
| `rect` | `Rectangle(size, center)` |
| `circle` | `Circle(radius, center)` |
| `polygon` | `Polygon(vertices)` |
| `trapezoid` | 꼭짓점 넷의 `Polygon`(Wavebit에는 면 안의 사다리꼴이 없습니다) |

모든 숫자는 한 번만 변환합니다. 리더는 각 길이를 피코미터의 정확한 정수 개수로 갖고 있습니다.
유도값(사각형의 중심, 사다리꼴의 꼭짓점, 셀 중심에 대한 위치)은 정확한 유리수 산술로 계산하고, 그
결과를 단위로 나누어 가장 가까운 배정밀도 수로 한 번에 반올림합니다.

## 거부하는 것

거부는 모두 코드 `E-CONTRACT`의 `GeometryError`이며, 문제가 된 곳의 JSON 경로와 관련된 이름을
담습니다. 이 목록 밖의 것을 말없이 바꾸는 일은 없습니다.

| 거부 | 이유 |
|---|---|
| 도메인 밖으로 나가는 footprint 피처 | 버전 1은 피처를 도메인에서 자르고, 주기 셀은 감습니다. 둘은 다른 구조이며 `periodic`은 예약되어 있습니다. 피처가 안쪽에서 셀 가장자리에 닿는 것은 받습니다 |
| footprint 안의 `path`와 `segment` 피처 | Wavebit 층은 사각형, 원, 다각형을 받습니다. 호에는 정확히 대응하는 것이 없습니다 |
| `imprint`로 마무리한 footprint | Wavebit 층은 나중 것이 이기도록 칠합니다 |
| 피처, `map`, 배경의 void(`null` 재료) | RCWA에는 모든 곳에 매질이 있어야 합니다 |
| `materials`에 없는 재료 이름 | 문서는 재료의 이름만 갖고, 광학 값은 갖지 않습니다 |
| `3d`가 아니거나, `layers` 하나 말고 다른 피처가 있거나, z 범위가 스택과 다른 구성 요소 | 상자, 원통, 구, 압출은 아직 RCWA 층으로 변환하지 않습니다. 스택 밖의 매질은 `above`와 `below`이므로 도메인에 스택 말고 다른 공간이 있으면 안 됩니다 |

아직 없는 것은 다음과 같고, 각각 계약 보완을 기다립니다. 비스듬한 셀과 육각 셀, 타원, 회전한 도형,
기운 옆벽, 문서에 적는 반공간 매질, 셀을 넘어 감기는 피처. FDTD 장면은 변환하지 않습니다.

## 검증

`tests/simcase/test_geometry_wavebit.py`. 기준은 코드를 쓰기 전에 정했습니다.

| 확인 | 기준 | 결과 |
|---|---|---|
| W1: 변환한 스택을, 같은 구조를 Wavebit에서 숫자로 직접 쓴 것과 회절 차수별로 비교, 7 x 7 차수 | 일곱 경우(홈이 있는 원, 두 개의 map이 있는 세 층, 다각형과 사다리꼴, 셀을 가로지르는 선, 원점에서 벗어난 도메인, 마이크로미터 문서를 나노미터로 변환, 매개변수 식으로 쓴 길이)에서 반사율과 투과율의 차이가 정확히 0. 마이크로미터 문서를 마이크로미터로 변환한 경우는 1e-12 이하 | 통과 |
| W2: 시드 문서 25개(층 1~3개, 피처 1~4개, map, 원점에서 벗어난 셀). 변환한 층마다 Wavebit의 `rcwa.sample_structure` 64 x 64 표본을, 적힌 숫자를 읽어 정확한 유리수로 점의 안팎을 판정하고 변환 코드를 공유하지 않는 판정기와 비교 | 판정기에서 네 이웃이 같은 표본 가운데 불일치 0개 | 통과 |
| W3: 거부마다 문서 하나 | 코드, 경로, 메시지 안의 모든 이름 | 통과 |
| W4: 손실 없는 W1 구조의 R + T | 1과의 차이 1e-10 이하 | 통과 |

변환기에 일부러 넣은 결함 다섯 가지(원 중심을 옮기지 않음, `map` 무시, 층 순서 뒤집기, 사각형의
너비와 높이 바꾸기, 도메인 안에 있는지 확인하지 않음)는 각각 이 확인 가운데 하나 이상에서
실패했습니다.

이 근거의 한계: W1과 W2는 변환한 선언이 같은 문서를 보고 사람이 쓸 선언과 같다는 것을 보입니다.
Wavebit의 해석기 자체는 시험하지 않으며, 해석기에는 따로 수용 기준이 있습니다. W2는 경계 바로 옆의
표본을 비교하지 않습니다. 그곳에서는 Wavebit의 렌더러가 값을 섞을 수 있습니다. 확인은 Linux에서
PyPI의 Wavebit 0.0.6으로 실행했고, macOS와 Windows에서는 실행하지 않았습니다.
