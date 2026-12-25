# 3D 소리의 덕트 포트

[English](../../../../../packages/galerkin/acoustic_ports.md)

`galerkin.acoustic_ports.solve_acoustic_ports_3d`는 소음기나 그 밖의 덕트 부품의 산란 행렬과 투과 손실을 구합니다. 열린 끝마다 **포트**를 둡니다. 포트 뒤로는 단면이 같은 곧고 단단한 덕트가 끝없이 이어집니다. 덕트가 나를 수 있는
모든 모양의 소리가 포트로 빠져나갑니다. [임피던스 ρc](wave_cells.md#덕트-끝의-임피던스-ρc)의 끝이 일부를 돌려보내는 차단 주파수 위에서도 그렇습니다.

## 예제

정사각형 확장실의 4분의 1입니다. 테스트가 이 코드를 실행합니다. 모드 정합으로 구한 손실은 8.60, 13.75, 1.30 dB입니다.

```python
import numpy as np
from galerkin.acoustic_ports import solve_acoustic_ports_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# a square chamber of 0.12 m and 0.2 m length between pipes of 0.04 m; by symmetry a quarter of it, in cells of 10 mm
box = box_mesh(0.26, 0.06, 0.06, 26, 6, 6)
x, y, z = box.nodes[box.tets].mean(axis=1).T
keep = ((x > 0.03) & (x < 0.23)) | ((y < 0.02) & (z < 0.02))
used, tets = np.unique(box.tets[keep], return_inverse=True)
nodes, tets = box.nodes[used], tets.reshape(-1, 4)
outer = Mesh3D(nodes, tets.copy()).outward_boundary_faces()
where = nodes[outer][:, :, 0]
tags = {"inlet": np.all(where < 1e-9, axis=1), "outlet": np.all(where > 0.26 - 1e-9, axis=1)}
tags["wall"] = ~(tags["inlet"] | tags["outlet"])
mesh = QuadraticMesh3D(Mesh3D(nodes, tets, tagged_faces={name: outer[on] for name, on in tags.items()}))

result = solve_acoustic_ports_3d(mesh, frequency=[700.0, 1300.0, 3200.0], mass_density=1.2, speed_of_sound=340.0, ports=("inlet", "outlet"))
for f, loss in zip(result.frequency, result.transmission_loss("inlet", "outlet")):
    print(f"{f:6.0f} Hz  {loss:5.1f} dB")
```

## 호출

`solve_acoustic_ports_3d(mesh, *, frequency, mass_density, speed_of_sound, ports, incident=None, specific_acoustic_impedance=None, narrow_regions=None, porous_regions=None, interior_impedances=None)`

| 인수 | 뜻 |
|---|---|
| `mesh` | `QuadraticMesh3D`, 또는 선형 요소의 `Mesh3D`. 선형 요소는 훨씬 촘촘해야 합니다 |
| `frequency` | 하나 또는 여럿 |
| `ports` | 바깥 면 태그의 이름. 포트마다 평평하고, 한 조각이며, 옆벽과 직각이거나 평평한 벽에 난 구멍이어야 합니다 |
| `incident` | (포트, 모드 번호). 음압장을 돌려받을 파 |
| 나머지 | [`solve_acoustic_pressure_3d`](acoustics3d.md)와 같습니다: [흡음재](porous_acoustics.md), [판과 천](perforated_plates.md), 임피던스가 있는 벽. 다른 면은 단단합니다. 움직이는 골격은 다루지 않습니다 |

| 결과의 필드: 주파수 F개, 모드 M개 | 뜻 |
|---|---|
| `scattering_matrix` (F, M, M) | [f, n, m]: 포트 면에서 나가는 모드 n을 들어오는 모드 m으로 나눈 값. 크기의 제곱이 파워의 비가 되도록 맞춥니다. 모드가 지나가지 않으면 nan입니다 |
| `mode_port`, `mode_number`, `cut_on_frequency` (M,) | 가장 높은 주파수에서 지나가는 포트별 모드. 0번이 평면파입니다 |
| `mode_group` (M,) | 한 포트에서 차단 주파수의 차이가 10⁻³보다 작은 모드끼리 같습니다. 둥글거나 정사각형인 덕트의 쌍이 그렇습니다 |
| `absorbed_power_fraction` (F, M) | 흡음재, 얇은 층, 벽이 가져간 몫. 각자의 손실에서 구합니다 |
| `power_balance_error` (F, M) | 1에서 이 모두를 뺀 값. **어떤 메시에서도 반올림 수준으로 맞으므로 메시가 충분한지는 알려 주지 않습니다** |
| `wave_speed_error` (F,) | [셀 크기에서 오는 오차](wave_cells.md#구동한-소리)를 솔버가 추정한 값 |
| `acoustic_pressure` (F, N) | `incident`의 음압장. 그 포트에서 제곱 평균이 1 Pa²입니다 |

`transmission_loss(inlet, outlet, number=0)`는 출구로 나가는 모든 모드를 셉니다. `mode(port, number)`는 M 안에서 모드의 자리입니다.

**모드의 기저와 부호.** 차단 주파수가 같은 쌍은 어떻게 섞어도 모드이므로, 덕트의 성질은 쌍의 파워뿐입니다. 나누는 방식은 메시와 무관하게 같습니다. 축 u와 v는 포트 면 안에 놓이는 좌표축이고 u가 그중 첫째입니다. u를 따라 더 많이 변하는 모드가 먼저 옵니다. cos 2θ와 sin 2θ처럼
똑같이 변하는 쌍은 둘째가 u축에서 0이 되도록 돌립니다. 모드는 포트에서 u + 0.618 v 쪽으로 가장 먼 점에서 양수입니다.

## 한계

- **차단 주파수 가까이에서는** 결과가 빠르게 변하고, 모드를 반대편으로 셀 수 있습니다. 차단 주파수의 0.2 % 안이거나 포트 메시의 추정 오차 안이면 `PortCutOnWarning`이 나오고, 10⁻⁶ 안이면 풀이를 거부합니다.
- **셀.** 산란 행렬에는 위상이 들어 있으므로 여기서는 추정 오차가 3 %를 넘으면 `AcousticCellsWarning`이 나옵니다. 경고가 없어도 복소수 S는 몇 퍼센트 어긋날 수 있고, 대부분 위상입니다. 미리 정해 둔 확장실에서 15 mm 셀을 쓰면 2700 Hz에서 6 %, 크기로는 0.4 %였습니다.
  추정은 파의 속도만 알 뿐 **단차의 날카로운 모서리는 모릅니다**. 그곳의 오차는 셀을 줄여도 천천히 줄어듭니다. 1500 Hz에서 15, 12, 9 mm일 때 2.6, 1.8, 1.3 %였는데 추정값은 0.1 %보다 작았습니다. 모서리부터 촘촘하게 나눈 메시로 비교해야만 알 수 있습니다.
- 포트 뒤의 덕트는 단면이 포트와 같은 채 끝없이 이어집니다. 그 뒤에서 단면이 바뀌는 경우는 모델 밖입니다.
- **둥근 포트**를 곧은 변의 삼각형으로 나누면 차단 주파수가 조금 틀립니다. 변이 40개일 때 둘째 쌍에서 0.15 %입니다.
- 포트는 흡음재, 좁은 영역, 판이나 천, 임피던스가 있는 벽에 닿을 수 없으며, 앞에는 손실 없는 기체 하나만 있어야 합니다. 흡음재를 댄 덕트는 포트 앞에 흡음재 없는 짧은 구간이 필요합니다.
- 포트는 꽉 찬 행렬 블록입니다. 모든 포트의 절점을 합해 5,000개까지입니다. 절점 2,000개인 포트 둘은 코어 하나에서 주파수마다 28초와 1.9 GB가 들었습니다.
- 유동은 없습니다. 기체의 점성·열 손실은 `narrow_regions`로만 다룹니다.

## 식

시간 의존은 exp(−iωt)이고 k = ω/c입니다. 단면의 모드는 테두리가 단단한 −∇²φₙ = κₙ²φₙ의 해입니다. 포트 자신의 요소 위에서 모두 구하며 ∫φₘφₙ = A δₘₙ입니다. kₙ = √(k² − κₙ²), Im kₙ ≥ 0이고 파 a φₘ이 들어오면

(1/ρ) ∂p/∂n = Σₙ (i kₙ/ρ) pₙ φₙ − 2 (i kₘ/ρ) a φₘ

입니다. 나아가지 않는 음장도 합에 들어 있으므로 **포트를 단면이 바뀌는 바로 그 자리에 두어도 됩니다**.

## 검증

기준은 코드보다 먼저 정했습니다. 비교 대상은 모서리의 특이성을 함수에 담은 별도의 모드 정합 코드입니다. 그 코드 자신의 오차는 최대 4·10⁻⁴이며, 솔버가 각 경우를 풀기 전에 적어 두었습니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| P1 곧은 덕트에서 나가는 모드, 차단 주파수의 1.02·1.05·1.2배, 직사각형과 원형, 모드 넷: 돌아오는 몫 | 1e-2, 5e-3, 2e-3 | 4.9e-4, 4.8e-4, 1.7e-4 |
| P1 위상: (1,0), (1,1), 원형의 첫째 쌍 | 5e-2, 2e-2, 1e-2 rad | 5.0e-3, 3.9e-3, 4.6e-3 |
| P1 위상: 원형의 둘째 쌍 | 같음 | 4.8e-2, **3.1e-2, 1.7e-2, 미충족** |
| P1m 메시 자신의 차단 주파수를 쓴 위상, 1.02·1.05배; 1.2배 | 1e-3 rad | 2.9e-4; **1.6e-3, 미충족** |
| P1c 돌아오는 파와 위상의 차수, 2차 요소; 선형 | 3; 1.8 | 3.6, 3.8 (**가장 거친 쌍 2.2, 미충족**); **1.1**, 1.9 (**미충족**) |
| P1n 차단 주파수의 0.98배에서 모드가 줄어드는 정도: 모드 셋; 원형의 둘째 쌍 | 5e-3 | 3.7e-3; **4.5e-2, 미충족** |
| P2 단차 뒤 5 mm의 포트(나아가지 않는 음장이 평면파의 8.8배)를 60 mm 더 물린 포트와 비교 | 5e-3 | 8.6e-4 |
| P2c 확장실 끝벽에 난 포트; 단차 뒤 2 mm의 넓은 포트; 첫 차단 주파수의 0.3·0.6·0.9배 | 5e-3 | 2.7e-3; 2.0e-3 |
| P2d 반지름 30 mm에서 80 mm로 가는 원형 단차의 끝 보정, 100 Hz: 반지름의 0.4185배, 기준은 0.4192배 | 1e-2 | 1.6e-3 |
| P3 정사각형, 원형, 어긋난 직사각형 확장실, 관의 차단 주파수 아래: S | 1e-2 | 4.6e-3 |
| P3 같은 확장실, 그 위인 4500–7300 Hz | 1e-2 | **4.5e-2, 5.9e-2, 0.36, 미충족** |
| P3h 미리 정해 둔 확장실, 900·1500·2300 Hz; 3700 Hz | 1e-2 | 3.3e-3; **3.3e-2, 미충족** |
| P4 원형과 정사각형 덕트의 쌍, 메시를 17° 돌리고 번호를 바꿈: 쌍의 파워; 돌린 뒤의 S | 1e-3; 1e-2 | 2e-6; 2.4e-4 |
| P5 폼을 가득 채운 확장실, 30 mm를 덧댄 확장실 | 1e-2 | 2.4e-3 |
| P6, P7 파워 균형과 S = Sᵀ, 폼과 천이 있을 때도 | 1e-8 | 1e-14 |

- **등록했으나 미충족: 관의 차단 주파수 위의 경우들.** 미리 정한 셀(2–12 mm)에서 나온 값입니다. 셀을 줄이면 내려갑니다. 정사각형 확장실은 8 mm에서 5.9 %가 1.6 %로, 원형은 12·8·6 mm에서 28, 8, 3 %로 줄었습니다. 12 mm에서는 세 확장실 모두에서 솔버가 경고합니다. 미리 정해 둔 확장실에서는 코드 검토자가 따로 만든 모드 정합도 기준값과 일치합니다.
- 등록했으나 미충족: 원형의 둘째 쌍과 P1c. 곧은 테두리와, 폭에 셀이 셋뿐인 메시 때문입니다.
- P2d에 대한 Karal의 선형 근사 8/(3π)·(1 − 1.25 a/b)는 0.451을 줍니다. 가는 관에 맞는 식입니다.
- 흔히 하듯 포트에 지나가는 모드만 남기면 P2의 경우는 5 mm에서 2.9 % 어긋납니다.
- 코드에 넣은 오류는 저마다 어느 검사에선가 걸립니다. 측정값과 비교하지 않았습니다.
