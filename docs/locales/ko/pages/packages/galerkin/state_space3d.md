# 상태 공간 모델: 열 문제를 작은 계로

[English](../../../../../packages/galerkin/state_space3d.md) | **한국어**

`galerkin.state_space3d.reduce_heat_3d`는 3D 메시의 과도 열전도 문제를 상미분방정식 몇 개로 줄입니다. 입력(전력, 공기 온도 등)과 출력(칩의 평균 온도 등)에는 이름이 있습니다. 작은 모델은 입력이
어떻게 변하든 몇 밀리초 만에 답합니다.

```python
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.state_space3d import (AmbientTemperatureInput, HeatRateInput, MeanTemperatureOutput, PointTemperatureOutput,
                                    reduce_heat_3d)

box = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)                     # a plate; the last third of its length is the chip
regions = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.04).astype(int)
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=regions, region_names=["plate", "chip"])
model = reduce_heat_3d(
    mesh, thermal_conductivity={"plate": 200.0, "chip": 120.0}, volumetric_heat_capacity={"plate": 2.4e6, "chip": 1.7e6},
    inputs={"power": HeatRateInput(region="chip"), "air": AmbientTemperatureInput("z0", heat_transfer_coefficient=500.0)},
    outputs={"chip": MeanTemperatureOutput(region="chip"), "corner": PointTemperatureOutput(position=(0.0, 0.0, 0.02))},
    time_range=(1.0, 1e4), initial_temperature=300.0)
print(model.order, model.estimated_relative_error.max())        # states, measured against full solves

time = np.linspace(0.0, 600.0, 601)
power = np.where(time % 200 < 100, 40.0, 0.0)                   # W
history = model.simulate(time=time, inputs={"power": power, "air": 300.0}, hold=True)
print(dict(zip(model.output_names, history.output[-1])))        # K
print(model.rebuild(history.state).max())                       # the largest nodal temperature of the whole history
```

## 모델

    x' = -decay_rate x + input_matrix u,    y = output_matrix x + output_offset

- **입력**은 시간에 따라 변합니다. `HeatRateInput`(W, 면이나 영역), `HeatFluxInput`(W/m²), `HeatSourceInput`(W/m³), `AmbientTemperatureInput`(K, 열전달 계수는 상수)이 있습니다. 물체로
  들어가는 열이 양수입니다.
- **출력**은 `PointTemperatureOutput`과, 면이나 영역의 `MeanTemperatureOutput`이며 단위는 K입니다.
- **상수 자료**의 이름은 [`solve_transient_heat_3d`](transient_heat3d.md)와 같습니다: `prescribed_temperature`, `heat_source_density`, `inward_heat_flux`, `convection`.
- **고정 온도는 입력이 될 수 없습니다.** 열전달 계수가 큰 주위 온도를 쓰십시오.
- **최고 온도는 선형 출력이 아니어서** 거부합니다. `rebuild(state)`가 모든 절점 온도를 주므로 그 최댓값을 쓰십시오.

`simulate`는 주어진 시각 사이에서 선형으로 변하는 입력, 또는 `hold=True`이면 일정한 입력에 대해 방정식을 정확히 풉니다. `frequency_response`는 galerkin의 다른 부분처럼 시간 인자
exp(−iωt)를 씁니다.

## 범위와 정확도

`time_range`는 입력이 바뀐 뒤 응답이 필요한 가장 짧은 시간과 가장 긴 시간입니다. 추정 오차가 `relative_tolerance`(기본 1 %) 이하가 될 때까지 상태를 늘립니다.

- `estimated_relative_error`는 진동수 9개에서 전체 문제를 풀어 주파수 응답을 비교한 값입니다. **그 진동수에서 잰 값이지 상한이 아닙니다.**
  입력이 빠르면 출력이 정상 응답보다 훨씬 작으므로, 1 %는 입력과 출력 쌍마다 그 진동수의 응답에 대한 값입니다. 가장 큰 응답의 1000분의 1보다 작은 응답은
  그 1000분의 1에 대해 판정하므로, **그렇게 작은 출력은 경고 없이 크게 틀릴 수 있습니다**. 검토에서 좁은 범위 1–1.1 s에 추정이 0.4 %인데
  76 % 틀린 출력을 찾았습니다.
- `estimated_relative_error_of_start`는 초기 온도가 사라지는 과정의 차이를 가장 큰 값에 대해 나타냅니다. 초기 온도가 잘게 변하면 상태가 더 필요합니다.
- 정상 응답은 전체 메시와 같고, 어떤 상태도 커지지 않습니다.
- 시작을 포함해 입력이 갑자기 바뀐 뒤 가장 짧은 시간이 지나기 전의 출력은 덜 정확합니다. 다음 경우에 `StateSpaceRangeWarning` 경고를 냅니다. 입력이 가장 짧은 시간 t 안에
  몇 단계로든 자기 변화 범위의 절반보다 많이 변할 때, 입력의 제곱평균제곱근(온도는 변화량의 값)에서 1/(2πt) Hz를 넘는 부분이 10분의 1보다 클 때, 첫 입력으로 유지되지 않는
  시작 직후에 출력 시각이 너무 이를 때, 진동수가 범위를 넘을 때입니다. **이 규칙은 오차를 제한하지 않습니다.**
- 메시 자체의 오차는 들어 있지 않습니다. 전체 해석처럼 메시를 세분해 확인하십시오.

## 검증

판정 기준은 첫 실행 전에 등록했습니다. "전체"는 시험이 직접 조립한 행렬의 전체 이산 문제나 `solve_transient_heat_3d`이고, 나머지 기준값은 엔진을 쓰지 않습니다. 따로 적지 않으면 평판은
40칸이고 상태는 12개입니다.

| 경우 | 기준값 | 측정 | 판정 기준 |
|---|---|---|---|
| 정상 응답, 조건수 1.4e4 | 전체 | 2e-14 | 1e-9 |
| 주파수 응답, 진동수 50개 | 전체 | 가장 큰 응답의 0.0009 %, 위의 더 엄격한 규칙으로 추정 0.88 % | 1 %, 추정의 3배 이하 |
| 같은 응답, 20 / 40 / 80칸 | 닫힌 형태(쌍곡선 함수) | 0.47 / 0.23 / 0.12 % | 가장 고운 메시 1 %, 감소 |
| 열유속과 공기 온도의 계단, 20칸 | 전체 문제의 고유벡터 189개 모두 | 범위의 3e-7 | 1 % |
| 같은 계단, 20 / 40 / 80칸 | 고유함수 급수 | 0.41 / 0.20 / 0.10 % | 가장 고운 메시 1 %, 감소 |
| 입력 없이 사라지는 다섯 가지 시작: 뜨거운 점, 반파장 3개, 뜨거운 층, 균일, 잡음 | 전체 문제의 고유벡터 369개 모두 | 가장 큰 값의 0.20 % 이하 | 1 %, 추정은 위와 같음 |
| 약하게 이어진 두 블록, 비오 수 1e-3 | 두 물체 RC 사슬, 닫힌 형태 | 0.06 % | 1 % |
| 열원의 경사, 사인, 펄스 | `solve_transient_heat_3d`, 2.5 s 간격 | 0.08 / 0.17 / 0.20 % | 1 % |
| 입력 없는 임의의 상자 20개 | 저장된 에너지 | 커지지 않음 | 1e-12 |
| m와 mm, 이름 순서 바꿈 | 자기 자신 | 6e-14, 1e-14 | 1e-9 |
| 범위 1–1000 s: 열유속이 1–100 Hz 사인, 0.01–0.1 s 경사, 0.03–0.3 s에 걸친 3단계 급변 | 전체 문제의 고유벡터 모두 | 모두 경고, 첫 판의 오차 14–18, 15–17, 0.3 % | 경고할 것 |
| 범위 1–1000 s: 1000 s 경사, 1 s 떨어진 두 시각 사이의 급변 | 위와 같음 | 경고 없음, 오차 7e-9, 3e-5 | 경고 없음, 가장 큰 출력의 2 % |
| 범위 1–1000 s: 0.143 Hz와 0.016 Hz 사인, 5 s 경사 | 위와 같음 | 경고 없음, 오차 0.06, 0.0009, 0.004 % | 경고 없음, 가장 큰 출력의 2 % |
| 바로 위 두 행의 출력을 하나씩 | 위와 같음 | 0.07 % 이하 | 그 출력의 가장 큰 값 또는 정상 응답의 100분의 1의 2 % |
| 한 모서리를 가열한 정육면체에 같은 세 입력 | 위와 같음 | 출력마다 0.009 % 이하 | 위와 같음 |
| 다른 진동수 50개에서 추정과 같은 규칙으로 잰 오차, 범위 1–1000 s와 20–1e5 s | 전체 | 추정의 1.0배 | 3배 |

첫 판은 두 사인과 짧은 경사에서 기준을 넘었습니다. 오차는 8.7, 4.4, 3.3 %였습니다. 오차를 입력과 출력 쌍의 가장 큰 응답, 곧 정상 응답에 대해 쟀는데, 이때 출력은 그보다 25–80배 작았기
때문입니다. 그 결과를 본 뒤 규칙을 바꾸었고, 새 기준은 첫 실행 전에 등록했습니다. 범위 1–1000 s에서 평판의 상태는 8개에서 20개로 늘었고, 절점 3,213–18,081개의 메시에서 만드는 시간은 1.0–1.4배입니다.

경사, 사인, 펄스에서는 전체 해석의 시간 간격을 반으로 줄이면 차이도 반이 되므로, 차이의 대부분은 전체 해석의 것입니다.

코어 하나에서 잰 시간(기준 없음, 400단계): 절점 3,213개면 만드는 데 0.6 s, 그 뒤 이력마다 6 ms이고 전체 해석은 0.6 s입니다. 절점 17,589개면 14 s, 그 뒤 6 ms이고 전체 해석은 7.4 s입니다. 만드는
비용은 전체 해석 약 두 번과 같습니다.
속이 찬 정육면체가 비용이 가장 큽니다. 절점 46,656개에 6분과 1.7 GB가 들었고, 132,651개는 25분 안에 끝나지 않았습니다.

## 한계

- 선형 사면체와 상수 물성만 다룹니다. 복사, 자연 대류, 접촉 열저항, 온도에 따라 변하는 열전도율은 없습니다.
- 이어진 부분마다 고정 온도나 대류가 있어야 합니다.
- 열전도율과 열전달 계수는 모델 안에 고정됩니다. 열전도율을 바꿔 가며 풀려면 [축소 기저](reduced_basis.md)를 쓰십시오. 이어 붙인 부품의 진동 모드는 [Craig–Bampton 부분
  구조](substructuring3d.md)가 다룹니다. 그것은 경계면의 모든 절점을 남기고 진동수를 주며, 입력과 출력이 있는 계가 아닙니다.

[파일과 FMU](state_space_export.md) · [구조물](structural_state_space3d.md) · [과도 열전도](transient_heat3d.md) · [정상 열전도](thermal3d.md)
