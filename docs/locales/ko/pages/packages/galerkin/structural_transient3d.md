# 3D 과도 구조동역학

[English](../../../../../packages/galerkin/structural_transient3d.md) | **한국어**

`galerkin.structural_transient3d.solve_structural_transient_3d`는 시간에 따라 힘을
가하거나 초기 변위 상태에서 놓았을 때 고체의 운동을 계산합니다. 미소 변형
등방성 선형탄성, 사면체의 일관 질량 행렬, 선택적 레일리 감쇠를 사용합니다.
짧은 펄스는 여러 고유 모드를 함께 가진할 수 있습니다. 메시는 `Mesh3D`(선형 사면체, 굽힘에
너무 뻣뻣함) 또는 모서리가 곧은 `QuadraticMesh3D`(10절점 사면체)입니다. 후자에서는 N이
모서리 절점도 세고, 지지가 그 절점도 잡아야 하며, 응력은 요소마다의 부피 평균이고,
`section_resultant`는 거부합니다.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.structural_transient3d import solve_structural_transient_3d

mesh = box_mesh(0.12, 0.018, 0.012, 12, 2, 2)
clamp = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
time = np.linspace(0.0, 0.006, 601)
end_area = 0.018 * 0.012

def end_load(t):
    duration = 0.0005
    force = 0.5 * (1.0 - np.cos(2 * np.pi * t / duration)) if t <= duration else 0.0
    return (0.0, 0.0, -force / end_area)  # Pa, 최대 합력 1 N

response = solve_structural_transient_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0., mass_density=2700.,
    prescribed_displacement=clamp, time=time, traction={"x1": end_load},
    mass_proportional_damping_coefficient=16.,
    stiffness_proportional_damping_coefficient=8e-6,
    sample_indices=[0, 50, 100, 300, 600],
)
```

좌표는 m, 탄성계수는 Pa, 질량 밀도는 kg/m³, 시각은 s입니다. 탄성계수·푸아송비·밀도는
재료 영역별로 지정할 수 있습니다. 구속할 절점의 변위 성분은 0으로 고정합니다.
지지 조건이 빈 매핑이면 강체 운동도 가능합니다. 초기 변위 `initial_displacement`와
속도 `initial_velocity`의 모양은 `(절점 수, 3)`이며 생략하면 0입니다. 구속한
성분의 두 초깃값도 0이어야 합니다. 초기 가속도는 첫 시각의 하중을 반영해 질량
평형식으로 구합니다.

`body_force_density`(N/m³)는 부피 전체에 작용하는 균일한 체적력 밀도이고,
`traction`(Pa)은 외부 면 태그별 표면력입니다. 각 하중에는 한 개의 직교좌표
벡터, 시각마다 한 행인 벡터 배열, 또는 입력 시각에 벡터를 반환하는 함수를 넣을
수 있습니다. 하중이 바뀌는 시점을 시간 격자에 포함합니다. 시간 간격은 달라도 됩니다.
저장할 시각을 지정해도 내부에서는 전체 시간 격자를 적분합니다.

| 각 저장 시각의 결과 | 단위 |
| --- | --- |
| 절점 변위·속도·가속도 | m, m/s, m/s² |
| 요소별 응력 텐서 | Pa |
| 절점 외력 및 지지반력 | N |
| 운동 에너지·탄성 변형 에너지·누적 소산 에너지·외력이 한 일 | J |

질량·강성·감쇠 행렬을 **M**, **K**, **C**라 하면 운동방정식은 **M a + C v + K u =
f + 지지반력**입니다. 지지반력에는 관성, 감쇠, 탄성력과 외력이 모두 반영됩니다.
레일리 감쇠는 **C = αM + βK**이며 α의 단위는 1/s, β의 단위는 s입니다.
두 계수를 모두 0으로 두면 비감쇠 운동을 계산합니다.

시간 적분은 평균가속도 Newmark 방법(γ = 1/2, β<sub>N</sub> = 1/4)을 사용합니다.
비감쇠 선형계에서는 이 방법 자체가 수치 감쇠를 가하지 않습니다.
시간 간격을 줄이면서 주기와 진폭 등 관심량의 수렴을 확인합니다.
[Newmark 방법의 시간 갱신식](https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html)

각 저장 시각의 운동 에너지, 탄성 변형 에너지, 누적 소산 에너지의 합은 처음의
운동·탄성 에너지와 그때까지 외력이 한 일의 합과 수치 오차 범위에서 일치합니다.
각 단계에서 양 끝점 외력의 평균과 변위 증분으로 일을 계산하고,
중점 속도와 레일리 감쇠 행렬로 소산 에너지를 계산합니다.
저장 시각 사이의 단계도 이 에너지 수지에 포함합니다.

## 외팔보에 펄스를 가한 뒤의 자유 진동

[실행 예제](../../../../../../examples/galerkin/structural_transient_3d.py)는 길이·폭·두께가
120 × 18 × 12 mm인 외팔보의 한쪽 끝을 고정합니다. 자유단에 0.5 ms 동안 아래쪽으로
최대 1 N의 매끄러운 하중을 가하며, 총 충격량은 0.25 mN·s입니다.
탄성계수 70 GPa, 밀도 2,700 kg/m³, 푸아송비 0, 레일리 감쇠 계수 16 s⁻¹ 및
8 µs를 가정했습니다.

```sh
python examples/galerkin/structural_transient_3d.py --refined
python examples/galerkin/structural_transient_3d.py --undamped
```

Galerkin을 wheel로 설치한 경우 같은 버전의 위 예제 파일 하나를 내려받고,
그 디렉터리에서 `python structural_transient_3d.py --refined`를 실행할 수 있습니다.
예제는 설치된 솔버를 사용합니다.

| 물리량 | 선형 사면체 24,576개 | 독립 2차 요소 기준 |
| --- | ---: | ---: |
| 첫 굽힘 고유진동수 | 703.35 Hz | 680.99 Hz |
| 하중 제거 뒤 끝단 진동의 주기 | 1.4222 ms | 1.4687 ms |
| 최대 아래쪽 끝단 변위 | 저장 시각에서 2.870 µm | 연속 시각에서 2.989 µm |
| 끝단 감쇠 곡선에서 추정한 감쇠비 | 1.948% | 1.899% |
| 8 ms에 남은 역학적 에너지 | 0.402 µJ | 0.436 µJ |
| 8 ms까지 소산된 에너지 | 1.092 µJ | 1.077 µJ |

선형 모델은 펄스를 64개 시간 간격으로 나누며, 저장된 피크를 보간하면 최대 변위는
2.873 µm로 독립 기준보다 3.85% 작습니다. 독립 모델은 2차 요소의 구조 자유도
29,835개와 48개 모드를 사용해 연속 펄스 응답을 계산했습니다. 독립 모델의 마지막
메시 세분화에서 첫 진동수는 0.0013% 변했습니다. 같은 선형 메시에서 독립적으로 모드별 시간 응답을 계산했을 때 최대 변위 차이는
0.034%, 주기 차이는 0.010%였습니다. 두 메시의 주기 차이가 누적되어 8 ms의
아래쪽 끝단 변위는 각각 +0.479 µm와 +1.615 µm였습니다. 여러 모드가 함께 가진되면 끝단
피크에 맥놀이가 나타날 수 있습니다. 무감쇠 해석에서는 하중을 제거한 후의 전체
에너지가 보존되는지도 확인할 수 있습니다.

별도 시험에서는 같은 격자에서 scikit-fem으로 독립 조립한 행렬과 적응형 DOP853
시간 적분 결과를 비교합니다. 해석해로 자유 진동, 강제 진동의 위상·진폭, 지지반력,
펄스가 한 일도 검산합니다. 크기가 교대로 바뀌는 시간 간격을 48, 96, 192개로
늘렸을 때 두 주기 뒤 자유 진동의 위상 오차는 0.1043, 0.0264, 0.00663 rad였습니다.

자유 상태이거나 일부만 지지된 고체가 강체 병진·회전을 하면 탄성 변형률은 0입니다.
해석기는 이 운동을 별도로 표현해 강성 비례 감쇠가 변형 성분에만 작용하도록 합니다.
시험에는 자유 회전, 한 점을 지지한 고체, 강체 회전에 미세한 국부 속도 변화를 더한 경우가 포함됩니다.
해석 초기에는 입력 운동에서 강체 운동을 뺄 때 곱과 합의 중간 정밀도를 높입니다.
선택한 절점 자유도에서 강체 운동을 한 번 보정한 뒤 남은 속도로 강성 감쇠를 계산합니다.

단면이 전달하는 힘과 모멘트를 구하는 방법은 [3D 단면 하중 사용법](solid_section3d.md)에 있습니다.
