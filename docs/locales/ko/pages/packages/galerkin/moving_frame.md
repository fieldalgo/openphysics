# 골격이 움직이는 다공성 흡음재

[English](../../../../../packages/galerkin/moving_frame.md)

[등가 유체](porous_acoustics.md)는 폼의 골격을 멈춰 두거나 공기를 따라 떠다니게 둡니다. `galerkin.porous_acoustics.MovingFrame`은 골격에 강성과 질량을 줍니다. 그러면 골격이 공진하고, 진동하는 벽을 따라가고, 붙여 놓은 필름을 떠받칠 수 있습니다.
[`solve_boundary_layer_acoustics`](thermoviscous_acoustics.md)의 `porous_regions`에 넣으며, 기체나 강체·무른 골격 영역과 나란히 둘 수 있습니다. 평면 메시와 둥근 메시(r, z) 모두 됩니다.
[`solve_acoustic_pressure_3d`](acoustics3d.md)에도 넣을 수 있습니다([3차원](#3차원)).

**쓸모 있는 경우:** 골격 공진 근처의 단단한 폼, 흡음재에 붙인 필름과 시트, 흡음재를 얹은 채 진동하는 패널입니다. 멈춰 있는 부드러운 맨 섬유재라면 무른 골격과의 차이가 0.01–0.03입니다([표](porous_acoustics.md#골격이-중요할-때)).
자료표에 잘 나오지 않는 골격의 영률, 푸아송 비, 손실 계수가 필요합니다.

## 예제

공기 10 mm 뒤에 놓인 단단한 폼 50 mm, 골격이 공진하는 367 Hz입니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

gas = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
air = dict(mass_density=1.2043, speed_of_sound=343.2)
pores = JohnsonChampouxAllard(porosity=0.97, airflow_resistivity=57e3, tortuosity=1.54, viscous_characteristic_length=24.6e-6,
                              thermal_characteristic_length=73.8e-6, **gas)
foam = MovingFrame(absorber=pores, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3, mechanical_loss_factor=0.115)

mesh = rectangle_mesh(60e-3, 6e-3, 24, 2)
centre = mesh.nodes[mesh.triangles].mean(axis=1)
sides = {f"{side}:{part}": np.array([e for e in edges.tolist() if (mesh.nodes[e, 0].mean() > 10e-3) == (part == "foam")])
         for side, edges in mesh.boundary_edges.items() if side in ("bottom", "top") for part in ("air", "foam")}
face = np.flatnonzero(np.abs(mesh.nodes[:, 0] - 10e-3) < 1e-9)
face = face[np.argsort(mesh.nodes[face, 1])]
tags = {"left": mesh.boundary_edges["left"], "right": mesh.boundary_edges["right"], **sides, "face": np.column_stack([face[:-1], face[1:]])}
mesh = Mesh(mesh.nodes, mesh.triangles, {}, tags, regions=(centre[:, 0] > 10e-3).astype(int), region_names=["air", "foam"])

zc = air["mass_density"] * air["speed_of_sound"]
for name, material, mounting in (
        ("frame at rest", pores, {}),
        ("moving frame", foam, dict(bonded_walls=("right",), sliding_walls=("bottom:foam", "top:foam"))),
        ("with a film of 0.5 kg/m^2 glued on", foam, dict(bonded_walls=("right",), sliding_walls=("bottom:foam", "top:foam"),
                                                          surface_mass_density={"face": 0.5}))):
    result = solve_boundary_layer_acoustics(mesh, frequency=367.0, **air, **gas, outward_normal_velocity={"left": -1e-3},
                                            slip_walls=("bottom:air", "top:air"), porous_regions={"foam": material}, **mounting)
    z = result.acoustic_pressure[:len(result.mesh.nodes)][result.mesh.nodes[:, 0] == 0].mean() / 1e-3
    print(f"{name}: absorbed share {1 - abs((z - zc) / (z + zc)) ** 2:.3f}")                  # 0.580, 0.285, 0.962
```

## 입력

| 인자 | 뜻 |
|---|---|
| `MovingFrame(*, absorber, frame_mass_density, frame_youngs_modulus, poisson_ratio, mechanical_loss_factor)` | `absorber`: 기공의 `JohnsonChampouxAllard`(자체 `frame_mass_density` 없이). 이어서 마른 골격의 겉보기 밀도(kg/m³), E(Pa), ν(0–0.45), η(0–1, 탄성 계수는 E(1 − iη)). 기본값은 없습니다 |
| `bonded_walls`(태그) | 골격이 접착된 벽. 골격은 벽의 `outward_normal_velocity`를 따라가고 미끄러지지 않습니다 |
| `sliding_walls`(태그) | 골격이 법선 방향으로만 벽을 따라갑니다. 축에 평행해야 합니다. 대칭선은 미끄러지는 벽입니다 |
| `surface_mass_density` {메시 안 변의 태그: kg/m²} | 기체 쪽 면에 접착된, 공기가 통하지 않는 부드러운 시트: 필름, 포일, 얇고 무거운 층 |

- **움직이는 골격이 닿는 벽은 모두 `bonded_walls`나 `sliding_walls`에 있어야 합니다.** 빠진 벽은 이름을 들어 거부합니다. 골격이 공진할 수 있는지는 장착 방식이 정하므로 기본값을 두지 않았습니다. 이 태그는 그 벽의 기체 쪽 조건과 따로 줍니다.
- 기체, 다른 다공성 영역, 압력, 임피던스 쪽에서는 골격이 자유롭고 p와 전체 유량이 이어집니다. **옆에 있는 강체이거나 무른 영역은 골격을 붙들지 않습니다.** 맞닿은 두 움직이는 골격은 서로 접착됩니다.
- 벽에서 떨어진 층은 틈까지 그립니다.
- 둥근 메시에서 축은 적지 않습니다. 골격은 축을 따라서만 움직입니다. 이때 `frame_displacement`는 (u_r, u_z)이고 손실은 W 단위의 `frame_dissipation`입니다.
- 거부하는 것: 움직이는 골격 위에 놓고 맞닿은 방식을 적지 않은 `interior_impedances`의 층([아래](#면에-놓은-천이나-판)), 반대쪽이 기체가 아닌 시트, 기체보다 가벼운 골격.
- 변이 골격에서 가장 느린 파동의 1/|k|보다 길면 `PorousMaterialWarning`이 나옵니다. 가장 느린 것은 전단파이고 소리보다 훨씬 짧습니다. 1000 Hz에서 아래 섬유재는 12 mm, 공기는 343 mm입니다. 영률을 kPa나 MPa 값으로 주면 아주 촘촘한 메시를 요구하게 되며, 경고문이 그 점을 알려 줍니다.
- ρ₁/(1 − φ)가 흔한 어떤 고체보다도 무거운 10⁴ kg/m³를 넘으면 역시 `PorousMaterialWarning`이 나옵니다. `frame_mass_density`는 마른 폼의 **겉보기** 밀도입니다. 46 대신 고체의 1100 kg/m³를 주면 예제의 흡음률은 0.285가 아니라 0.589가 됩니다.

결과에는 `frame_displacement`(m, 복소수, 압력처럼 절점 다음에 변 중점 순서이며 움직이는 골격이 없는 곳은 nan)와 `frame_dissipation_per_depth`(W/m)가 있습니다. 뒤엣것은 `porous_dissipation_per_depth` 가운데 골격 자체의 응력에서 잃는 몫입니다.

## 면에 놓은 천이나 판

움직이는 골격 위에 놓은 `interior_impedances`의 층에는 `frame_contact` {태그: 방식}이 필요합니다. **기본값은 없습니다. 367 Hz에서 단단한 폼에 붙인 판의 저항은 1003 Pa s/m이고, 같은 판을 머리카락 굵기만큼 띄우면 323입니다.**

| `frame_contact` | 층 | 골격의 면 |
|---|---|---|
| `"bonded"` | 멈춰 있음: 숫자, 또는 `porous_contact=True`인 `PerforatedPlate` | 층에 접착되어 고정됨 |
| `"gap"` | 멈춰 있음: 숫자, 또는 `porous_contact=False`인 `PerforatedPlate` | 메시에 그리지 않은 틈 뒤에서 자유로움 |
| `"carried"` | 천: 유동 저항은 실수로, 질량이 있으면 `surface_mass_density`에 같은 태그로 | 천에 접착되어 함께 움직임 |

함께 움직이는 천에서는 공기가 골격에 대해 상대적으로 천을 지나갑니다. p₀ − p = −iωR (W − u)·n이며, 골격이 압력 차이와 천의 질량을 받습니다. `interior_impedance_dissipation`은 면에 걸친 R|ω(W − u)·n|²/2입니다.
다루지 않는 것: 스스로 진동하는 판, 폼에 기대기만 하는 판(밀기만 하고 당기지 않음), 얹혀만 있는 천.

## 3차원

`solve_acoustic_pressure_3d(QuadraticMesh3D(mesh), ..., porous_regions={"foam": MovingFrame(...)}, bonded_walls=..., sliding_walls=..., surface_mass_density=...)`는 같은 재료와 `frame_contact`를 포함한 같은 인자를 받으며, 다음이 다릅니다.

- **10절점 사면체만 받습니다.** 선형 사면체는 골격의 굽힘과 전단에 지나치게 단단하므로 거부합니다.
- 미끄러지는 벽은 평평해야 하고 **방향은 자유입니다.** 태그 하나에 평평한 부분이 여럿 있어도 되고, 굽은 벽은 거부합니다. 골격에 닿는 바깥 면은 태그가 없더라도 모두 적어야 합니다.
- `surface_mass_density`는 `interior_faces`나 `interface_names`의 이름을 받습니다. [타공판](perforated_plates.md#3차원)에서처럼 그곳의 절점은 둘로 나뉩니다.
- 결과에 `frame_displacement`(N, 3)와, `porous_dissipation`의 일부인 `frame_dissipation`(W)이 있습니다.
- `solver="gmres"`나 `pml`과는 함께 쓸 수 없습니다.

**큰 풀이입니다.** 폼의 절점마다 미지수가 넷이고, 코어 하나로 직접 분해합니다. 한 변 50 mm인 폼 정육면체에서 잰 값입니다.

| 미지수 | 메시, 변마다 나눈 수 | 시간 | 메모리 |
|---|---|---|---|
| 16,898 | 규칙, 8 | 3 s | 0.6 GB |
| 56,450 | 규칙, 12 | 29 s | 2.4 GB |
| 133,122 | 규칙, 16 | 159 s | 7.2 GB |
| 17,314 | 비정형, 8 | 7 s | 0.8 GB |
| 44,734 | 비정형, 11 | 50 s | 2.6 GB |
| 91,390 | 비정형, 14 | 214 s | 6.6 GB |
| 89,378 | 규칙 메시의 절점을 12 %까지 옮김, 14 | 390 s | 8.4 GB |

미지수가 **100,000개**를 넘으면 그 수와 필요한 메모리, 시간을 알리고 거부합니다. 두께 50 mm, 폭 200 mm인 폼 패널은 변이 약 12 mm일 때만 들어가는데, 이 크기는 아래 섬유재에는 약 170 Hz, 단단한 폼에는 약 570 Hz까지만 충분합니다(`PorousMaterialWarning`이 알려 줍니다). 대칭면을 미끄러지는 벽으로 두거나(둘이면 패널의 4분의 1),
기체의 메시를 거칠게 하거나, 평면·둥근 모델을 쓰십시오. 미지수는 중첩 분할 순서로 놓습니다. 표에서 환산하면 한도에서 비정형 메시는 약 7.5 GB와 4분, 규칙 메시는 5 GB와 1분 30초가 듭니다. 부분 피벗까지 해도 후방 오차가 1e-10보다 크면 해를 돌려주지 않습니다.

## 식

알갱이가 골격보다 훨씬 단단할 때의 Biot 이론을 골격 변위 u와 기공 압력 p로 씁니다(Atalla, Panneton, Debergue 1998), exp(−iωt):

- ∇·S(u) + ω²r u + g∇p = 0, ∇·W + p/K = 0, 전체 변위 W = ∇p/(ω²ρ) − g u;
- S는 진공에서의 골격 응력, ρ와 K는 골격이 멈춘 같은 기공의 값;
- ρ₂₂ = φ²ρ, ρ₁₂ = φρ₀ − ρ₂₂, ρ₁₁ = ρ₁ − ρ₁₂; r = ρ₁₁ − ρ₁₂²/ρ₂₂, g = φρ₁₂/ρ₂₂ − (1 − φ);
- 둥근 메시에서는 변형률에 둘레 방향 성분 u_r / r이 있고, 축에서 u_r = 0.

u와 p 모두 2차 요소입니다. 면적당 질량 m인 시트 아래에서는 기체, 골격, 기공 공기의 법선 변위가 같고, 골격이 압력 차이와 −ω²m u를 받습니다.

## 모델이 다루지 않는 것

- **골격의 값은 불확실합니다.** 단단한 폼의 공진에서 E가 20–25 % 틀리면 흡음률이 0.06 움직이고, 손실 계수가 절반이거나 두 배이면 −0.07과 +0.10입니다. 5 Hz에서 잰 E는 1000 Hz의 E가 아닙니다. 폼은 주파수가 오르면 뻣뻣해집니다. 푸는 주파수의 값을 주십시오.
- 골격은 등방성입니다. 유리면과 암면은 층을 가로지르는 방향이 더 무릅니다. 탄성체에 접착된 골격은 없습니다. JSON 문서에서는 [`"frame": "moving"`](../simcase/acoustics_porous_regions.md#움직이는-골격)으로 씁니다.
- **이런 층을 잰 측정과는 비교하지 않았습니다.** 기준은 두 변위로 쓴 Biot의 옛 형태이고, 솔버의 계수를 하나도 쓰지 않고 따로 썼습니다. 둘이 함께 쓰는 Biot 이론이나 기공 식의 오류는 드러나지 않습니다. Doutres 등은 진동하는 벽 위의 두 재료 20 mm가 200 Hz와 1000 Hz 근처에서 공진한다고
  보고했고, 기준 해는 222 Hz와 1033 Hz입니다.

## 검증

기준은 코드를 쓰기 전에 정했습니다. 섬유재(58 kg/m³, 17 kPa)와 단단한 폼(46 kg/m³, 214 kPa)은 [Doutres 등](https://arxiv.org/abs/0810.3126)의 재료이고 두께 20 mm와 50 mm, 100–3000 Hz의 다섯 주파수입니다.

| 확인 | 한도 | 측정 |
|---|---|---|
| V1 맨 층: 표면 임피던스; 부호를 포함한 표면 변위 | 5e-3; 1e-2 | 1.4e-6; 1.6e-4 |
| V2 골격을 전단하는, 높이 40 mm 덕트의 가로 모드: 임피던스 | 1e-2 | 4.6e-4 |
| V3 0.1과 0.5 kg/m² 필름: 임피던스; 변위; 가로 모드 아래 | 5e-3; 1e-2; 5e-3 | 3.3e-5; 2.0e-4; 3.5e-4 |
| V4 진동하는 벽: ρc 끝의 음향 파워 | 5e-3 | 6.4e-5 |
| V5 요소를 반으로 줄일 때 V2의 차수 | ≥ 3 | 3.93–4.02 |
| V6 E × 10⁻⁶과 무른 골격 영역; ρ₁ × 10⁶과 강체 영역(모서리의 폼 블록, 2 mm 요소) | 1e-3 | 5.6e-4; 3.1e-8 |
| V7 파워 수지; 골격 손실과 따로 계산한 변형 에너지 | 1e-10; 1e-8 | 충족; 6e-15 |
| V8 폼 블록, 4 mm 요소와 그 절반 크기(L2) | 1e-2 | 5.2e-4 |
| V9 움직이는 골격이 없으면 그대로 | 바이트 동일 | 동일 |
| V10 거부와 경고 | 정확히 | 모두 |

V6은 4 mm 요소에서 1000 Hz의 단단한 폼이 1.1e-3으로 한도를 넘습니다. 차이는 요소 크기와 함께 절반으로 줍니다. 코드에 넣은 오류 열여섯 가지(g의 부호, 빠진 연성 질량, 기공만 움직이는 벽, 질량이 절반인 시트, 미끄러지는 접착 벽 등)는 저마다 어느 확인에선가 걸립니다.
멈춰 있는 맨 층의 임피던스로는 g의 부호를 알 수 없습니다. 필름, 진동하는 벽, 변위가 그것을 드러냅니다.

둥근 메시, 같은 재료. J₁(kR) = 0인 둥근 모드 J₀(kr)의 닫힌 해는 k가 같은 평면 가로 모드의 해입니다.

| 확인 | 문턱 | 측정 |
|---|---|---|
| A1 관 안의 평면파, 맨 층과 필름: 임피던스; 면의 변위 | 5e-3; 1e-2 | 1.5e-5; 5.6e-4 |
| A2 골격을 둘레 방향으로 늘이는 둥근 모드: 임피던스; 변위 | 1e-2; 1e-2 | 4.7e-4; 2.4e-3 |
| A3 A2의 차수 | ≥ 3 | 3.92–4.03 |
| A4 단면보다 1000배 넓은 얇은 고리와 평면 풀이, 붙인 벽 | 5e-3 | 1.1e-3 |
| A5 전력 수지; 골격 손실과 따로 셈한 변형 에너지 | 1e-10; 1e-8 | 충족; 1.1e-9 |
| A6 관에 붙인 폼 마개, 4 mm 요소와 절반 크기(L2) | 1e-2 | 8.7e-4 |

평면파만으로는 모자랍니다. 변형 에너지의 (u_r / r)² 부분이 빠져도 두 재료에서 모두 맞고, u_r / r이 통째로 빠져도 섬유재에서는 맞습니다. 둥근 모드는 둘 다 드러냅니다.

사면체, 같은 재료. 정사각형 덕트의 모드 cos(πx/H) cos(πy/H)의 닫힌 해는 k² = 2(π/H)²인 평면 가로 모드의 해입니다.

| 확인 | 문턱 | 측정 |
|---|---|---|
| B1 평면파, 맨 층과 필름: 임피던스; 면의 변위 | 5e-3; 1e-2 | 1.2e-5; 1.8e-4 |
| B2 정사각형 덕트의 모드, H = 40 mm, 5 mm 요소: 맨 층; 필름 | 1e-2 | 5.8e-3; 9.1e-3 |
| B3 B2의 차수 | ≥ 2.7 | 3.23–3.87 |
| B4 모서리의 폼 블록과 평면 풀이(L2): 압력; 변위 | 5e-3; 1e-2 | 1.5e-4; 3.9e-3 |
| B5 두 축으로 30도 돌린 덕트, 필름이 있을 때와 없을 때 | 1e-9 | 7.7e-14 |
| B6 전력 수지; 골격 손실과 따로 셈한 변형 에너지 | 1e-10; 1e-8 | 4.8e-11; 5.8e-15 |
| B6 움직이는 골격이 없는 3D 풀이 | 바이트 동일 | 동일 |
| B7 순서를 바꾸지 않은 풀이와 비교; 한도 바로 안과 밖 | 1e-9; 정확히 | 6.1e-14; 충족 |
| 폼 아래에서 진동하는 벽: ρc 끝의 음향 파워 | 5e-3 | 6.3e-7 |

B2는 처음에 기체 8 mm를 거쳐 돌렸고 **네 경우 가운데 둘에서 1e-2를 넘었습니다.** 가장 낮은 두 주파수에서 1.2e-2와 2.3e-2였고, 그 뒤 기체를 2 mm로 줄였습니다. 이 모드는 기체를 따라 사라지므로 메시 오차가 커집니다. 8 mm를 거쳐도 요소를 5 mm에서 3.3 mm로 줄이면 2.4e-3과 4.7e-3이 되고 차수는 3.9입니다.

덮개, 평면·둥근 메시와 사면체: 골격과 함께 움직이는 400 Pa s/m, 0.1 kg/m²의 천과, 멈춰 있는 60 − 0.12iω Pa s/m의 층(붙인 것과 띄운 것). 닫힌 해는 덮개마다 Biot 식을 푼 것입니다.

| 확인 | 문턱 | 측정 |
|---|---|---|
| C1 평면파, 여섯 층, 평면과 둥근 메시: 임피던스; 면의 변위 | 5e-3; 1e-2 | 2.1e-6; 6.7e-4 |
| C1 덮개마다 가로 모드와 둥근 모드 | 1e-2 | 1.1e-4 |
| C1 사면체: 평면파; 정사각형 덕트의 모드 | 5e-3; 1e-2 | 7.1e-7; 7.6e-3 |
| C2 R = 10¹²와 공기가 통하지 않는 필름 | 1e-8 | 1.7e-9 |
| C2 질량 없는 R = 10⁻⁵와 맨 면 | 1e-8 | 6.3e-9 |
| C2 E × 10⁶과 강체 골격 위의 같은 천과 판 | 1e-3 | 1.5e-7 |
| C3 양쪽 압력으로 따로 셈한 천의 손실; 전력 수지 | 1e-8; 1e-10 | 2.2e-16; 충족 |

- 맨 면과의 비교는 R = 10⁻⁹로 등록했으나 6.5e-6으로 미충족입니다. 반올림 오차이며, 강체 골격 위에 그렇게 얇은 층을 놓아도 같습니다.
- 코드에 넣은 오류 열네 가지는 저마다 어느 확인에선가 걸립니다. 그중 하나(골격을 당기지 않는 질량 없는 천)는 확인을 더한 뒤에야 걸렸습니다.

문헌: M. A. Biot, *J. Acoust. Soc. Am.* **28**, 168, 1956; N. Atalla, R. Panneton, P. Debergue, *J. Acoust. Soc. Am.* **104**, 1444, 1998.
