# 상태 공간 모델을 파일과 FMU로

[English](../../../../../packages/galerkin/state_space_export.md) | **한국어**

`galerkin.state_space_export`는 [열](state_space3d.md)이나 [구조물](structural_state_space3d.md)의 상태 공간 모델을 파일로 저장하고 다시 읽으며, 시스템 시뮬레이션 도구에서 쓸 FMU(Functional
Mock-up Unit)로 내보냅니다.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.state_space3d import AmbientTemperatureInput, HeatFluxInput, MeanTemperatureOutput, reduce_heat_3d
from galerkin.state_space_export import export_fmu, load_state_space, save_state_space

plate = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)
model = reduce_heat_3d(
    plate, thermal_conductivity=200.0, volumetric_heat_capacity=2.4e6,
    inputs={"flux": HeatFluxInput("z1"), "air": AmbientTemperatureInput("z0", heat_transfer_coefficient=500.0)},
    outputs={"top": MeanTemperatureOutput(faces="z1")}, time_range=(1.0, 1e4), initial_temperature=300.0)

save_state_space(model, "plate.npz")                              # or "plate.mat" for MATLAB
again = load_state_space("plate.npz")
print(np.array_equal(again.decay_rate, model.decay_rate))         # True: bit for bit

export_fmu(model, "plate.fmu", model_name="plate", input_start={"air": 300.0})
```

## NumPy와 MATLAB 파일

`save_state_space`는 모델의 배열을 그 이름으로, 형식과 버전, 모델의 종류, 이름과 단위, 모델에 `notes`가 있으면 그것까지 JSON 텍스트 `metadata`로 저장합니다. MATLAB에서는 `load plate.mat`과 `jsondecode(metadata)`로 모두 읽을 수
있으며, 방정식은 각 모델의 문서에 있습니다.

- `load_state_space`는 모델을 비트까지 똑같이 돌려줍니다. 파일 안의 코드를 실행하지 않으며, 모르는 형식, 버전, 항목, 서로 맞지 않는 내용, SHA-256이
  맞지 않는 파일은 거부합니다. 이 값은 손상을 드러낼 뿐 고의로 고친 것을 막지는 못합니다.
- **`.mat` 파일은 믿을 수 있는 곳에서 온 것만 읽으십시오.** 손상된 파일은 galerkin이 검사하기 전에 SciPy의 읽기 함수가 Python을 멈추게 할 수 있습니다. 모델을 보관할 때는 `.npz`를 쓰십시오.
- 메시의 형상은 저장하지 않으므로 읽어 온 모델에서는 `rebuild`를 쓸 수 없습니다.

## FMU

`export_fmu`는 **Co-Simulation용 FMI 3.0 또는 2.0 FMU를 C 소스만 넣고 실행 파일 없이** 만듭니다. 가져오는 도구가 컴파일할 수 있어야 합니다.

- **도구가 읽으면 기본값인 3.0을, 아니면 `version="2.0"`을 쓰십시오.** 둘은 비트까지 같은 값을 내고 같은 호출을 거부합니다. 2.0 FMU에는 공유 라이브러리를 직접 만드는 명령이 적힌 `documentation/index.html`도
  들어 있습니다. FMI 2.0을 읽는 도구가 모두 소스를 컴파일하지는 않습니다.

- 입력과 출력의 이름과 단위는 모델과 같습니다.
- **입력은 통신 간격 동안 일정합니다.** `simulate(..., hold=True)`와 같습니다. 그러면 간격이 얼마이든, 간격이 변해도 계산은 정확합니다. 매끄럽게 변하는 입력은 그 변화를 따라갈 만큼
  간격이 짧아야 합니다.
- 도구가 정한 종료 시각을 넘는 단계는 표준대로 오류를 돌려줍니다. 간격을 더할 때 생기는 반올림은 봐줍니다.
- `simulate`와 달리 **모델의 범위를 벗어나 써도 FMU는 경고하지 않습니다.** 범위는 FMU의 설명에 적혀 있습니다.
- 모델의 `notes`(경고와 같은 글)도 설명에 들어갑니다: `dataclasses.replace(model, notes=("mesh not checked",))`.
- 유한한 수가 아닌 입력과, FMU가 도달한 시각에서 시작하지 않는 간격은 거부합니다.
- `input_start`는 도구가 값을 주기 전의 입력입니다. 주위 온도에는 반드시 주어야 합니다. 주지 않으면 0 K에서 시작하기 때문입니다. 다른 입력은 0에서 시작합니다.
- C 파일은 C99 수학 함수 말고는 라이브러리가 필요 없습니다. galerkin의 Apache-2.0 고지가 들어 있습니다. 표준이 요구하는 대로 FMI 헤더는 넣지 않습니다.
  FMI 함수의 선언은 FMI 3.0.2의 `fmi3FunctionTypes.h`나 FMI 2.0.5의 `fmi2FunctionTypes.h`(2-Clause BSD)에서 생성했고 그 고지는 C 파일에 있습니다.
  [제3자 구성 요소](../../third-party.md#데이터와-출판-수치)를 보십시오.
- 도구가 디버그 기록을 꺼도 오류는 항상 기록합니다.
- 거부한 호출이나 단계 뒤에도 FMU는 바뀌지 않은 상태에서 계속합니다. 입력 때문에 상태가 무한대나 숫자가 아닌 값이 되면 초기화해야 합니다.
- Model Exchange, 상태 저장과 복원, 도함수는 지원하지 않습니다.

## 검증

판정 기준은 첫 실행 전에 등록했습니다. 시험은 `tests/galerkin/test_state_space_export.py`이고, FMI 2.0은 `test_state_space_export_fmi2.py`입니다.

| 경우 | 측정 | 판정 기준 |
|---|---|---|
| 열, 자유로운 부품, 고정한 부품의 모델을 `.npz`와 `.mat`으로 | 모든 수가 비트까지 같음 | 비트까지 같음 |
| C 텍스트의 모든 수를 Python에서 다시 읽음 | 모델과 같음 | 같음 |
| 컴파일한 C와 `simulate`, 고르지 않은 200단계, 출력마다 그 범위에 대해 | 9.2e-15 | 1e-12 |
| 컴파일한 C, 강체부터 큰 감쇠까지 단일 모드 12개, 간격 10가지, 40자리 계산과 비교 | 6.9e-14 | 1e-12 |
| FMI 2.0, 컴파일한 C와 `simulate`, 고르지 않은 200단계 | 4.7e-15 | 1e-12 |
| FMI 2.0과 3.0, 같은 단계 | 비트까지 같음 | 비트까지 같음 |
| FMPy 0.3.32에서 버전마다 FMU 3개: 검사 | 메시지 없음 | 메시지 없음 |
| 같은 FMU: 고르지 않은 300단계의 시뮬레이션과 `simulate` | 9.8e-15 | 1e-9 |

- **컴파일한 C는 Windows에서 확인하지 않았습니다.** Windows의 시험 환경에는 C 컴파일러가 없습니다. Linux와 macOS에서는 시험이 `cc`로 컴파일해 실행합니다. 지금까지는 Linux에서만
  실행했고(GCC와 Clang), macOS의 실행 결과는 아직 읽지 않았습니다.
- FMPy는 시험이 아니라 별도 연구에서 실행했습니다. XML 파일은 FMI 3.0.2와 2.0.5의 스키마도 통과합니다. 2.0.5의 헤더로 컴파일하면 GCC와 Clang에서 경고가 없고,
  표준의 함수 44개만 정확히 정의합니다.
- `.mat` 파일은 SciPy로만 다시 읽었고 MATLAB으로는 읽어 보지 않았습니다.
- **다른 도구는 시험하지 않았습니다.** Simulink, OpenModelica 등이 소스만 든 FMU를 가져오는지는 확인하지 않았습니다.
