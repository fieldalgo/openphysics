# 타공판과 미세 타공판

[English](../../../../../packages/galerkin/perforated_plates.md)

`galerkin.perforated_plates.PerforatedPlate`는 작고 둥근 구멍이 뚫린 판을 양쪽 기체 사이의 임피던스로 바꿉니다. [`solve_boundary_layer_acoustics`](thermoviscous_acoustics.md)의 `interior_impedances`로 평면이나 축대칭 메시의
안쪽 변에 놓고, [`solve_acoustic_pressure_3d`](acoustics3d.md)의 것으로는 사면체 메시의 안쪽 면에 놓습니다. 구멍은 메시로 나누지 않습니다.

## 예제

구멍 지름 0.8 mm인 판이 강체 벽 앞 50 mm에 있습니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.perforated_plates import (PerforatedPlate, computed_sharp_edge_end_mass_factor,
                                        computed_sharp_edge_end_resistance_factor)
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

air = dict(frequency=800.0, mass_density=1.2043, speed_of_sound=343.2, dynamic_viscosity=1.814e-5,
           thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
plate = PerforatedPlate(hole_diameter=0.8e-3, plate_thickness=0.8e-3, open_area_ratio=0.02, dynamic_viscosity=1.814e-5,
                        end_resistance_factor=computed_sharp_edge_end_resistance_factor,
                        end_mass_factor=computed_sharp_edge_end_mass_factor)

mesh = rectangle_mesh(80e-3, 10e-3, 32, 4)
column = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 30e-3))                   # the plate: the mesh line x = 30 mm
column = column[np.argsort(mesh.nodes[column, 1])]
mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "plate": np.stack([column[:-1], column[1:]], 1)})
result = solve_boundary_layer_acoustics(mesh, **air, outward_normal_velocity={"left": -1e-3},
                                        slip_walls=("bottom", "top", "right"), interior_impedances={"plate": plate})
zc = air["mass_density"] * air["speed_of_sound"]
z = result.acoustic_pressure[:len(result.mesh.nodes)][result.mesh.nodes[:, 0] == 0].mean() / 1e-3
print(f"absorbed share of the sound: {1 - abs((z - zc) / (z + zc)) ** 2:.3f}")                          # 0.654
```

## 판

exp(−iωt), Z = (p₁ − p₂)/v_n입니다. v_n은 1쪽에서 2쪽으로 향하는 속도의 판 전체 평균이며, 두 쪽을 바꿔도 같습니다.

φZ = −iωρh/[1 − 2J₁(b)/(b J₀(b))] + β·½√(2ηωρ) − iωρ m d, b = x√i, **x = d√(ωρ/4η)**.

d는 `hole_diameter`, h는 `plate_thickness`, φ는 `open_area_ratio`입니다. 첫 항은 긴 관의 길이 h에 대한 정확한 임피던스입니다. β인 `end_resistance_factor`는 구멍 양 끝의 마찰이고, m인 `end_mass_factor`는 그 바깥에서 함께 움직이는 기체입니다.

- `end_resistance_factor`는 **필수이며 기본값이 없습니다**. 0 이상의 수, 또는 x를 키워드 `perforation_constant`로 받는 함수를 줍니다.
- `end_mass_factor`는 0 이상의 수, 키워드 `perforation_constant`와 `open_area_ratio`를 받는 함수, 또는 `None`입니다. `None`이면 문헌의 값 0.85ψ(√φ)를 씁니다. ψ는 이웃한 구멍의 상호작용을 나타내는 Fok 급수입니다. 이 값은 좁은 구멍에는 너무 작아서, Z가 x = 3에서 10 %, x = 10에서 5 % 어긋납니다.
- `transfer_impedance(*, frequency, mass_density)`는 Z를 Pa s/m로 돌려줍니다.

## 구멍 끝의 마찰

발표된 값을 모두 이 문서의 β로 옮기면 이렇습니다.

| 출처 | β | 밝힌 조건 | 읽은 곳 |
|---|---|---|---|
| Ingard; Maa 1998 | 1 | | Ruiz 2012 |
| Maa 1997 | 4 | | Li 외 2016 |
| Guo, Allam, Åbom 2008 | 둥근 모서리 4, 날카로운 모서리 8 | 측정에 맞춤 | Bolton과 Kim 2010. 그들의 α = 2, 4는 표면 저항의 두 배에 곱합니다 |
| Bolton, Kim 2010의 맞춤식 | 2(14.1 h/d + 117)/√f | 계산; 날카로운 모서리, d 0.10 ~ 0.61 mm, h 0.10 ~ 0.91 mm, φ 0.5 ~ 4 % | 해당 논문 |

`studies/perforated_plate_ends.py`는 구멍 하나와 그 둘레의 기체를 [`solve_thermoviscous_acoustics`](thermoviscous_acoustics.md)로 풀어 β를 **계산했습니다**.

| x | 날카로운 모서리 | 0.1 d로 둥글린 모서리 |
|---|---|---|
| 0.3 | 43.4 | 34.8 |
| 1 | 13.2 | 10.6 |
| 3 | 5.4 | 4.5 |
| 10 | 3.8 | 3.1 |
| 30 | 3.5 | 2.8 |

- **맞는 상수는 없습니다.** 미리 정한 규칙(계산한 모든 두께와 개구율에서 10 % 이내)으로 보면, 날카로운 모서리에서 4는 x = 10에서만 맞고 1과 8은 어디에서도 맞지 않습니다. 느린 흐름에서 마찰은 6πη/d에 다가가는데, 상수 β로는 나타낼 수 없습니다.
- 판 두께(지름의 0.5 ~ 2배)는 β를 0.4 %, 개구율(1 ~ 4 %)은 2 % 바꿉니다.
- 넓은 구멍에서 중요합니다. 두께 1 mm, 개구율 5 %인 판의 3 mm 구멍은 벽 앞 50 mm에서 최대 흡음 계수가 β = 1이면 0.11, 4이면 0.23, 8이면 0.37, 계산값이면 0.21입니다. 0.3 mm 구멍에서는 모두 약 1입니다.

**고르는 법:** 날카롭고 깨끗한 모서리에는 계산값 함수를 넣으세요. 둥글거나 거스러미가 있거나 칠한 모서리에는 그 판이나 비슷한 판에서 측정한 값을 쓰세요.

`computed_sharp_edge_end_resistance_factor(x)` = √(3.458² + (12.788/x)²)와 `computed_sharp_edge_end_mass_factor(x, φ)` = 0.85ψ + 0.4708/[1 + (x/4.117)^1.502]는 계산 결과와 3 %와 2 % 이내로 맞습니다. x = 0.3 ~ 30, φ = 1 ~ 4 %를
벗어나면 경고합니다. 계산은 h/d = 0.5 ~ 2에서 했습니다. 미리 등록한 형태 β∞ + c/x는 기준 5 %에 대해 최대 17 % 어긋났습니다(미충족). 제곱근 형태는 나중에 찾은 것이며, 새로운 경우 여섯 개(x 0.6 ~ 60, h/d 0.5 ~ 3, φ 0.5 ~ 8 %)로 확인했을 때 1.9 % 이내였습니다.

**다른 계산과도 맞습니다.** Bolton과 Kim의 그림 4에는 d = h = 0.1016 mm, φ = 2 %, 날카로운 모서리에 대한 유동 계산이 있습니다. 그림에서 읽은 유동 저항은 100 ~ 8000 Hz에서 약 450에서 약 500 Pa s/m로 커지고, 같은 구멍을 여기서 풀면 450에서 504입니다. 그들의 맞춤식은 이 판에서
그들 자신의 계산 곡선보다 낮고, 리액턴스는 그들의 값이 여기보다 높습니다(둘 다 그림에서 읽은 것입니다). 리액턴스 차이는 입구와 출구 통로의 기체 때문일 수 있습니다. **측정과는 비교하지 않았습니다.**

## 안쪽 임피던스

`interior_impedances={태그: 판 또는 Z}`의 태그는 `mesh.boundary_edges` 가운데 변이 메시 **안쪽**에 있는 것입니다. Z는 Re Z ≥ 0이고 0이 아닌 복소수입니다. 저항 막은 실수 Z, 면적당 질량 M은 −iωM입니다.

- 솔버는 태그를 따라 메시를 자르며, 결과의 `mesh`는 잘린 메시입니다. 판 위의 절점은 둘로 나뉘고(판 셋이 만나는 곳은 셋), 기체 안에서 끝나는 가장자리는 하나로 남습니다. 이 메시에는 겹친 절점이 있으므로 솔버의 입력으로 쓸 수 없습니다.
- 양 끝이 모두 기체 안에 있는 변 하나짜리 태그는 두 면을 나눌 수 없으므로 거절합니다.
- `interior_impedance_dissipation`(W), 평면에서는 `_per_depth`(W/m)는 {태그: 잃는 시간 평균 파워}이며 파워 수지에 들어갑니다.
- 판의 앞뒤 면에는 따로 경계층 손실을 두지 않습니다. β에 들어 있습니다. 벽이 가깝다는 경고에서는 판도 벽으로 봅니다.

## 판 옆의 흡음재

판에 폼이나 섬유 흡음재가 맞닿으면 구멍 밖에서 움직이는 기체가 흡음재 안에서 움직이므로 저항이 크게 늘어납니다. `porous_contact=True`는 `porous_regions`의 영역이 맞닿은 면마다 다음 항을 Z에 더합니다.

−iω(ρ_흡음재 − ρ)·0.425ψ(√φ) d/φ − ½β·½√(2ηωρ)/φ

ρ_흡음재는 흡음재의 복소 유효 밀도입니다. 18.7 kPa s/m² 폼에서 이 항은 구멍 0.5 mm, 개구율 4 %인 판의 저항을 약 두 배로, 구멍 3 mm, 개구율 8 %인 판의 저항을 9 ~ 22배로 만듭니다.

- `porous_contact`는 `True`, `False`, `None` 가운데 하나입니다. 1 mm 틈은 그림에 보이지 않으므로, 다공성 영역 옆의 판에는 앞의 둘 가운데 하나를 주어야 합니다. `False`는 메시에 그리지 않은, 구멍 지름쯤 또는 그보다 넓은 틈이 있다는 뜻입니다. [움직이는 골격](moving_frame.md#면에-놓은-천이나-판) 위에서는 `frame_contact`와 함께 줍니다.
- 판 옆에 다공성 영역이 없거나, 옆의 흡음재가 판을 따라 달라지면 `True`를 거부합니다. 달라질 때는 부분마다 태그를 따로 주십시오.
- 결과의 `interior_transfer_impedance`는 {태그: 풀이에 쓴 Z}이며 이 항을 포함합니다. 판의 `transfer_impedance`에는 들어 있지 않습니다.
- 첫째 항은 구멍 입구의 속도가 균일한 퍼텐셜 유동에 대한 것이며, 손실 없는 구멍과 그 뒤의 폼을 메시로 푼 값은 이보다 5 ~ 8 % 작습니다. 둘째 항은 그쪽 끝의 마찰을 뺍니다. 그 면을 스치는 자유로운 기체가 없기 때문입니다.
  **벽 손실이 있는 구멍을 메시로 푼 값과 비교하면** 더해지는 저항은 10 % 작은 값에서 16 % 큰 값 사이입니다(구멍 0.5 ~ 4 mm, φ 2 ~ 20 %, 10·40 kPa s/m² 폼, 500·2000 Hz). 마찰을 빼기 전에는 9 ~ 40 % 크다는 검토 결과가 있었고, 그 뒤에 뺐습니다.
  흡음재의 기공만큼 좁은 구멍, 일부만 맞닿은 경우, 접착 필름은 다루지 않습니다.

## 3차원

[`solve_acoustic_pressure_3d`](acoustics3d.md)의 `interior_impedances`는 사면체 메시 안쪽의 면에 같은 값을 받습니다. 태그는
[`Mesh3D(..., interior_faces={이름: (F, 3)})`](mesh3d_format.md#메시-안쪽의-이름-붙은-면)이나 `interface_names`의 이름입니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

box = box_mesh(80e-3, 20e-3, 20e-3, 16, 4, 4)
faces, count = box.faces()
inside = faces[count == 2]                                                     # faces between two tetrahedra
screen = inside[np.isclose(box.nodes[inside][..., 0], 30e-3).all(axis=1)]      # those in the plane x = 30 mm
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, interior_faces={"screen": screen})
result = solve_acoustic_pressure_3d(QuadraticMesh3D(mesh), frequency=800.0, mass_density=1.2043, speed_of_sound=343.2,
                                    outward_normal_velocity={"x0": -1e-3}, interior_impedances={"screen": 400.0})
one, two = result.interior_impedance_faces["screen"]
jump = result.acoustic_pressure[one] - result.acoustic_pressure[two]
print(f"{abs(jump).mean():.3f} Pa, {result.interior_impedance_dissipation['screen'] / 400e-6 * 1e6:.1f} uW/m^2")
```

- **층 위의 절점은 여러 개로 나뉩니다.** 꼭짓점과 변의 중점은 저마다 둘레의 사면체로 판단합니다. 기체 안에서 끝나는 가장자리는 하나, 층 안쪽과 벽에 닿는 곳은 둘, 세 층이 한 선에서 만나는 곳은 셋, 세 평면이 교차하는 점은 여덟입니다.
  `acoustic_pressure[:N]`은 주어진 절점의 값이며 층 위에서는 한쪽의 값입니다. 사본은 그 뒤에 이어집니다. `node_origin`은 값마다 원래 절점, `cells`는 새 번호로 쓴 사면체, `interior_impedance_faces` {태그: (1번 쪽, 2번 쪽)}은 양쪽의
  절점 순서가 같은 면입니다. `interior_impedances`가 없으면 이 셋은 `None`입니다.
- **1번 쪽은 어느 쪽입니까?** 한 태그 안에서 정확히 두 면이 함께 쓰는 변으로 이어진 면들은 방향 하나를 함께 가지며, 태그의 목록에서 그 가운데 첫 면의 방향을 따릅니다. 1번 쪽은 그 방향이 바깥으로 나오는 사면체입니다.
  서로 닿지 않는 조각이나 면 셋 이상이 만나는 변으로만 이어진 조각은 저마다 자기의 첫 면을 따릅니다. `mesh.faces()`가 주는 면은 감는 방향이 섞여 있어, 이 규칙이 없으면 1번 쪽의 평균이 양쪽의 평균이 됩니다. `Mesh3D.interior_faces`는 주어진 감김을 그대로 둡니다.
  뫼비우스 띠처럼 한쪽만 있는 면에는 공통 방향이 없습니다. 이때 풀이는 경고하며, 띠를 따라 쪽이 바뀝니다. 해는 이 규칙에 따라 달라지지 않습니다. 어느 쪽인지 보려면 위 코드에 이어서 다음을 씁니다.

```python
a, b, c = QuadraticMesh3D(mesh).nodes[result.node_origin[one[:, :3]]].transpose(1, 0, 2)
normal = np.cross(b - a, c - a)                                                # one row per face, from side 1 to side 2
```

- `interior_impedance_dissipation` {태그: W}와 `interior_transfer_impedance` {태그: Z}는 2D와 같습니다. 3D 결과에는 입력 파워가 없습니다.
- `mass_density`와 `speed_of_sound`는 영역마다 달라도 됩니다. `PerforatedPlate`의 구멍은 판 옆의 값을 쓰며 양쪽이 같아야 합니다. 다르면 Z를 숫자로 주십시오. 3D 솔버에는 점성 입력이 없으므로, 다른 점성으로 만든 판을 경고하지 않습니다.
- `porous_regions`는 한쪽이나 양쪽에 있어도 되며 `porous_contact`는 위와 같습니다. `narrow_regions` 옆에서는 숫자만 받으며, 관을 곧게 가로지르는 층으로만 확인했습니다.
- `pml`이 있으면 모든 층이 안쪽 상자에 있어야 합니다. `solver="gmres"`, 경계에 있는 태그, 다른 조건에도 있는 태그, 층에서 기체가 점이나 변으로만 만나는 메시는 거절합니다.
- **선형 요소에서는 세 꼭짓점이 모두 가장자리에 있는 삼각형에 압력 차가 생기지 않아** 층이 그곳에서 열려 있습니다. 판 조각의 모서리에서 삼각형 하나이거나 없습니다. 태그 넓이의 5 %를 넘으면 경고하고, 아무것도 나누지 못하는 조각은 거절합니다. 10절점 요소에서는 변의 중점이 나뉩니다.
- **기체 안에서 끝나는 층은 가장자리의 요소가 작아야 합니다.** 압력 차가 가장자리에서 거리의 제곱근으로 줄어들므로, 10절점 요소에서도 오차는 가장자리 요소의 크기에 비례해서만 줄어듭니다. 100 × 80 mm 덕트 안의 60 × 50 mm 막, 1 kHz에서:

| 가장자리 요소 | 구동면 압력 | 1번 쪽 평균 | 2번 쪽 평균 | 층에서 잃는 파워의 몫 |
|---|---|---|---|---|
| 4 mm | 0.33 % 차이 | 0.41 % | 0.58 % | 2.2 % |
| 2 mm | 0.17 % | 0.21 % | 0.29 % | 1.1 % |
| 1 mm | 0.08 % | 0.10 % | 0.15 % | 0.56 % |

  잃는 파워의 몫이 가장 느리게 수렴하며, 1 %에는 판 크기의 약 1/30인 요소가 가장자리에 필요합니다. 4 mm와 2 mm의 값은 아래 검사 G5의 기준 1 %를 넘으며, 그 검사는 1 mm를 씁니다.

## 한계

강체 판, 둥근 구멍, 정지한 기체, 작은 진폭(제트 없음)이며 판을 따라 흐르는 유동은 없습니다. `PerforatedPlateWarning`은 평균 자유 행로의 열 배(0.7 µm)보다 좁은 구멍, 파장의 10분의 1보다 먼 구멍 간격, 구멍 속 파장의 10분의 1보다 두꺼운 판, 풀이와 다른 점성으로 만든 판을 알립니다. 모델에는 열 손실이 따로 없으며,
단열 판으로 바꿔도 계산한 마찰은 최대 0.1 % 달라졌습니다. 전체 열점성 모델, 3D 모드, 3D 과도 파동, `vibroacoustics3d`는 안쪽 임피던스를 받지 않습니다. JSON 문서에서는 [`perforated_plates`](../simcase/acoustics_perforated_plates.md)로 판을 놓습니다.

## 검증

기준은 코드를 쓰기 전에 정했습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| B1 판의 식과 따로 40자리로 쓴 식 | 1e-12 | 충족 |
| B2 판, 공기 또는 폼과 공기(폼 위에서는 Z를 숫자로), 강체 벽; 평면과 축대칭, 500·2000 Hz; 전달 행렬과 비교 | 1e-3 | 7.1e-6 |
| B3 아주 작은 Z와 판이 없는 경우; 아주 큰 Z와 벽 | 1e-7 | 7.4e-9; 2.2e-9 |
| B4 파워 수지; 판의 손실과 ½ Re Z \|v\|² | 1e-10; 1e-6 | 충족 |
| B5 덕트의 흡음재 위에 숫자 Z로 놓은 판, 250 ~ 2000 Hz: 투과 손실과 모드 정합 | 0.1 dB | 0.0008 dB |
| B6 덕트의 절반을 가린 판, 절반 크기 요소와 비교(L2) | 3e-3 | 9.4e-4 |
| B7 만나는 판 셋: 수지; 삼각형 번호를 바꾼 메시 | 1e-10; 1e-9 | 충족 |
| B8 판과 전체 식으로 푼 구멍, x = 3, 10: 두 배 두꺼운 판의 끝 계수; 두 함수 | 5e-2 | 2.9e-4; 3.9e-3 |
| B9 거절과 경고 | 정확히 | 모두 |
| A1 앞, 뒤, 양쪽 흡음재의 항과 따로 쓴 식; 층 구조와 전달 행렬 | 1e-12; 1e-3 | 충족 |
| A2 손실 없는 구멍과 그 뒤의 폼을 메시로 푼 계산, d 0.5·1·3 mm, φ 1·4·8 %, 500·2000 Hz: 폼이 더하는 몫 | 10 % | **registered, not met**: 최대 11.5 %, 18개 가운데 3개가 10 % 초과, 모두 8 %·500 Hz |
| A4 `porous_contact`의 True, False, None; 흡음재가 있을 때와 없을 때 | 정확히 일치 | 모두 |
| B10 `interior_impedances`가 없으면 바뀌지 않음 | 같은 바이트 | 같음 |

- 이 항은 위 기준을 판정한 뒤에 바꾸었습니다(위 설명). A1은 바뀐 항을 따르고, 마찰이 없는 A2에는 이 변경이 나타나지 않습니다.
- 등록한 A2는 구멍 안 기체의 탄성을 판의 임피던스에 넣어 셉니다. 그 탄성을 빼면 18개 모두 8.2 % 이내이고, 뒤에 기체가 있는 같은 구멍의 끝 질량도 주파수에 따라 달라지지 않습니다. 이 변경은 결과를 본 뒤에 했습니다.
  테스트는 이 두 번째 형태를 10 %로 판정하고 첫 번째 값은 출력합니다. 흡음재 항에 일부러 넣은 오류 여섯 개도 모두 검사에 걸립니다.
- 코드에 넣은 오류 여덟 가지는 저마다 검사 하나 이상에서 걸립니다. 그중 p₁ − p₂를 p₁ + p₂로 바꾼 오류는 등록한 검사 B2와 B3을 통과했습니다. 판이 기체를 완전히 나누면 앞쪽의 소리는 뒤쪽의 부호를 알 수 없기 때문입니다. 판 뒤의 압력을 보는 검사를 더했고, 이제 걸립니다.
- 연구 자체의 검사: 느린 흐름과 6πη/d 2.4 %(기준 5 %), 절반 크기 요소 0.4 %(2 %), 둥근 모서리와 벽 조건 4.6 %(5 %).

### 3차원 검증

이 기준도 코드를 쓰기 전에 정했습니다. 따로 적지 않으면 10절점 요소이며, 압력은 층의 앞뿐 아니라 뒤에서도 비교합니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| G1 폼이나 좁은 관의 기체 양쪽에 놓은 서로 다른 Z의 두 층, 다른 기체 뒤에 놓은 판, 강체 벽, 500·2000 Hz: 전달 행렬과 비교; 선형 요소의 차수 | 1e-3; ≥ 1.8 | 5.0e-7; 2.0 |
| G2 아주 작은 Z(1e-9, 1e-14 ρc)와 층이 없는 경우: 막대를 가로지르는 층, 기체 안에서 끝나는 조각, 기체 안의 닫힌 판 상자; 아주 큰 Z와 벽 | 1e-7 | 7.6e-10; 2.2e-9 |
| G3 파워 수지; 허수 Z는 손실 없음 | 1e-10 | 1.8e-13 |
| G4 판의 법선에서 51.7° 기운 파, 세 가지 Z: 구동면, 판 양쪽, 끝의 압력과 R, T를 닫힌 식과 비교 | 5e-3 | 2.8e-3 |
| G5 덕트 모서리의 60 × 50 mm 막(가장자리는 기체 안), 1 kHz, 가장자리 요소 1 mm, 모드 정합과 비교: 구동면과 끝의 압력; 양쪽 평균과 잃는 몫 | 5e-3; 1e-2 | 1.1e-3; 7.5e-3 |
| G6 상자의 옆 공동에 있는 폼 40 mm 위의 막, 1 kHz, 모드 정합과 비교: 구동면 압력, 양쪽 평균, 막이 잃는 몫 | 3e-3 | 1.3e-3 |
| G7a 2D 문제를 셋째 축으로 늘이고 공간에서 돌린 것, 2D 솔버와 비교: 폼 블록의 두 면에 놓은 막, 2 kHz, 요소 4 mm: 바닥의 압력(L2)과 막마다 깊이당 손실 | 1e-3 | **registered, not met**: 압력 2.1e-4, 손실 6.5e-4와 1.7e-3 |
| G7b, c 덕트의 절반을 가린 곧은 막과 25° 기울인 막, 1 kHz | 3e-3 | 1.8e-3 |
| G8 정사각형 덕트의 대각면에 놓은 막, 두 절반을 서로 반대로 구동: 대각면에 Z/2를 준 절반 덕트와 비교; 선형, 10절점 | 1e-10 | 6.4e-15 |
| G9 G4의 파를 공간에서 돌리고 번호를 바꾸고 감김을 무작위로 뒤집은 것 | 1e-9 | 3.7e-14 |
| G10 느린 흐름에서 덕트를 30° 기울여 막은 판 | 1e-4 | 1.7e-5 |
| G11 조각, 교차하는 세 평면, 다른 판에서 끝나는 판의 절점 사본 수; 세 평면의 세 Z, 수지와 번호 바꾸기 | 정확히; 1e-10; 1e-9 | 정확히; 1.0e-15; 1.2e-14 |
| G12 PML 앞의 막, 500 ~ 2000 Hz: 막 앞의 p/v와 Z + ρc, 막 뒤의 p/v와 ρc | 5e-3 | 1.6e-4 |
| G13 행렬 분해 전의 거절, 경고 | 정확히 | 모두 |
| G14 `interior_impedances`가 없으면 바뀌지 않음: 선형, 10절점, 다공성, 좁은 관, PML | 같은 바이트 | 같음 |
| G15 폼 위의 판, 앞·뒤·양쪽, `porous_contact` True와 False: Z와 2D 솔버의 Z; 층 구조와 전달 행렬 | 1e-12; 1e-3 | 4.2e-17, 코드 공유; 2.8e-7 |
| G16 감김이 무작위일 때의 1번 쪽, 판·기울인 판·닫힌 상자·떨어진 두 판: 양쪽 평균을 정돈된 메시의 값과 비교; 한쪽만 있는 띠의 경고 | 1e-12; 정확히 | 2.5e-16; 경고함 |

- G7a: 두 막이 기체 안의 변에서 만나며, 그곳에서 두 솔버의 손실은 메시 오차의 일부만큼 다릅니다. 이 차이는 요소와 함께 줄어듭니다. 결과를 본 뒤에 더한 절반 크기 요소에서는 손실의 차이가 2.7e-4와 7.1e-4입니다. 테스트는 그 메시에서 모두 판정하고, 등록한 메시의 손실은 출력합니다.
- 모드 정합은 이 검사를 위해 솔버와 따로 썼습니다(`tests/_support/plate_mode_matching3d.py`).

코드에 넣은 오류 스물한 가지는 저마다 이 검사 가운데 하나 이상에서 걸립니다. 두 솔버는 판 자체의 코드를 함께 쓰므로, 그 부분은 위의 2D 검사가 확인합니다.

기준값과 비교하지 않은 것: 기체 안의 가장자리에 놓인 선형 요소, 층을 가로지르지 않고 따라 놓인 `narrow_regions`, 3.5 kHz보다 높은 주파수.

## 출처

J. S. Bolton, N. Kim, *Acoustics Australia* **38**, 134 (2010), [PDF](https://www.acoustics.asn.au/journal/2010/2010_38_3_Bolton_Kim.pdf); C. Li, B. Cazzolato, A. Zander, *J. Acoust. Soc. Am.* **139**, 93 (2016), [HAL](https://hal.archives-ouvertes.fr/hal-02345729/file/Li2016.pdf); H. Ruiz Villamil, thesis, Universidad
Politécnica de Madrid (2012), [PDF](https://oa.upm.es/14758/1/HEIDI_RUIZ_VILLAMIL_2.pdf); Fok 급수의 계수는 둥근 관을 막은 벽의 구멍을 지나는 퍼텐셜 유동에서 나오며, 여기서 아홉 자리까지 계산했습니다. A. Javareshkian, thesis, TU Munich (2022)에는 ξ⁸의 계수가 −0.01641이 아니라 −0.01614로 인쇄되어 있습니다. Maa와 Guo의 논문은 구하지 못해 위 글을 통해 인용했습니다.
