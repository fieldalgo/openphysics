# 타공판과 미세 타공판

[English](../../../../../packages/galerkin/perforated_plates.md)

`galerkin.perforated_plates.PerforatedPlate`는 작고 둥근 구멍이 뚫린 판을 양쪽 기체 사이의 임피던스로 바꿉니다. [`solve_boundary_layer_acoustics`](thermoviscous_acoustics.md)의 `interior_impedances`로 평면이나 축대칭 메시의
안쪽 변에 놓으며, 구멍은 메시로 나누지 않습니다.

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

- `porous_contact`는 `True`, `False`, `None` 가운데 하나입니다. 1 mm 틈은 그림에 보이지 않으므로, 다공성 영역 옆의 판에는 앞의 둘 가운데 하나를 주어야 합니다. `False`는 메시에 그리지 않은, 구멍 지름쯤 또는 그보다 넓은 틈이 있다는 뜻입니다.
- 판 옆에 다공성 영역이 없거나, 옆의 흡음재가 판을 따라 달라지면 `True`를 거부합니다. 달라질 때는 부분마다 태그를 따로 주십시오.
- 결과의 `interior_transfer_impedance`는 {태그: 풀이에 쓴 Z}이며 이 항을 포함합니다. 판의 `transfer_impedance`에는 들어 있지 않습니다.
- 첫째 항은 구멍 입구의 속도가 균일한 퍼텐셜 유동에 대한 것이며, 손실 없는 구멍과 그 뒤의 폼을 메시로 푼 값은 이보다 5 ~ 8 % 작습니다. 둘째 항은 그쪽 끝의 마찰을 뺍니다. 그 면을 스치는 자유로운 기체가 없기 때문입니다.
  **벽 손실이 있는 구멍을 메시로 푼 값과 비교하면** 더해지는 저항은 10 % 작은 값에서 16 % 큰 값 사이입니다(구멍 0.5 ~ 4 mm, φ 2 ~ 20 %, 10·40 kPa s/m² 폼, 500·2000 Hz). 마찰을 빼기 전에는 9 ~ 40 % 크다는 검토 결과가 있었고, 그 뒤에 뺐습니다.
  흡음재의 기공만큼 좁은 구멍, 일부만 맞닿은 경우, 접착 필름은 다루지 않습니다.

## 한계

강체 판, 둥근 구멍, 정지한 기체, 작은 진폭(제트 없음)이며 판을 따라 흐르는 유동은 없습니다. `PerforatedPlateWarning`은 평균 자유 행로의 열 배(0.7 µm)보다 좁은 구멍, 파장의 10분의 1보다 먼 구멍 간격, 구멍 속 파장의 10분의 1보다 두꺼운 판, 풀이와 다른 점성으로 만든 판을 알립니다. 모델에는 열 손실이 따로 없으며,
단열 판으로 바꿔도 계산한 마찰은 최대 0.1 % 달라졌습니다. 전체 열점성 모델과 3D는 아직 안쪽 임피던스를 받지 않습니다. JSON 문서에서는 [`perforated_plates`](../simcase/acoustics_perforated_plates.md)로 판을 놓습니다.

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

## 출처

J. S. Bolton, N. Kim, *Acoustics Australia* **38**, 134 (2010), [PDF](https://www.acoustics.asn.au/journal/2010/2010_38_3_Bolton_Kim.pdf); C. Li, B. Cazzolato, A. Zander, *J. Acoust. Soc. Am.* **139**, 93 (2016), [HAL](https://hal.archives-ouvertes.fr/hal-02345729/file/Li2016.pdf); H. Ruiz Villamil, thesis, Universidad
Politécnica de Madrid (2012), [PDF](https://oa.upm.es/14758/1/HEIDI_RUIZ_VILLAMIL_2.pdf); Fok 급수의 계수는 둥근 관을 막은 벽의 구멍을 지나는 퍼텐셜 유동에서 나오며, 여기서 아홉 자리까지 계산했습니다. A. Javareshkian, thesis, TU Munich (2022)에는 ξ⁸의 계수가 −0.01641이 아니라 −0.01614로 인쇄되어 있습니다. Maa와 Guo의 논문은 구하지 못해 위 글을 통해 인용했습니다.
