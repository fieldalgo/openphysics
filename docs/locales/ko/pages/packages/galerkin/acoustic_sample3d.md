# 유한한 흡음재 시편을 3D 메시로

[English](../../../../../packages/galerkin/acoustic_sample3d.md)

`galerkin.acoustics3d.solve_acoustic_sample_3d`는 크기가 유한한 시편이 주어진 방향의 평면파에서 얼마나 흡음하는지 구합니다. 시편은 단단한 바닥에 면을 맞추어 묻히거나 **가장자리를 드러낸 채 바닥 위에 놓입니다.** 모양은 자유이고, 재료를 여럿 쓰거나 천과
[판](perforated_plates.md)을 넣을 수 있습니다. 모든 방향으로 평균하면 이상적인 확산 음장의 흡음률이 되며, 가장자리 때문에 **1을 넘는 일이 흔합니다.**

면을 맞춘 평평한 직사각형 시편이라면 [`layered_acoustics`](layered_acoustics.md#유한한-시편)가 메시 없이 몇 초 만에 같은 값을 줍니다.

## 예제

0.4 × 0.4 m, 두께 50 mm인 폼을 바닥에 놓고 250 Hz에서 풉니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.acoustics3d import PMLBox, hemisphere_directions, solve_acoustic_sample_3d
from galerkin.mesh3d import Mesh3D, box_mesh, face_owners
from galerkin.porous_acoustics import JohnsonChampouxAllard
from galerkin.quadratic_mesh3d import QuadraticMesh3D

foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, dynamic_viscosity=1.814e-5,
                             thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)

# gas over a floor of 1.6 x 1.6 m, small elements in the foam; the outer 0.4 m are the absorbing layer
half = np.array([0, 0.034, 0.067, 0.1, 0.134, 0.167, 0.2, 0.3, 0.4, 0.6, 0.8])
line, up = np.concatenate([-half[:0:-1], half]), np.array([0, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6])
box = box_mesh(1, 1, 1, 20, 20, 6)
i, j, k = np.rint(box.nodes * [20, 20, 6]).astype(int).T
nodes, tets = np.column_stack([line[i], line[j], up[k]]), box.tets
x, y, z = np.abs(nodes[tets].mean(axis=1)).T
sample = (x < 0.2) & (y < 0.2) & (z < 0.05)
around = (x < 0.3) & (y < 0.3) & (z < 0.1)                       # the sample with some gas about it
faces, count = box.faces()
inner = faces[count == 2]
one, two = (face_owners(tets, len(nodes), inner)[0] // 4).T
mesh = QuadraticMesh3D(Mesh3D(nodes, tets.copy(), regions=sample.astype(int), region_names=["air", "foam"],
                              interior_faces={"around": inner[around[one] != around[two]]}))
sides = ("x0", "x1", "y0", "y1", "z1")
pml = PMLBox(lower_corner_position=(-0.4, -0.4, 0.0), upper_corner_position=(0.4, 0.4, 0.2),
             pml_thickness=dict.fromkeys(sides, 0.4), pml_absorption_rate=dict.fromkeys(sides, 2e4))

directions, weights = hemisphere_directions(floor_normal=(0, 0, 1), polar_count=6, azimuth_count=4, quarter=True)
result = solve_acoustic_sample_3d(mesh, frequency=250.0, mass_density=1.2043, speed_of_sound=343.2, direction=directions,
                                  enclosing_surface="around", pml=pml, porous_regions={"foam": foam})
print(f"absorption coefficient in a diffuse field: {weights @ result.equivalent_absorption_area / 0.4 ** 2:.2f}")
```

## 호출

`solve_acoustic_sample_3d(mesh, *, frequency, mass_density, speed_of_sound, direction, enclosing_surface, pml, porous_regions=None, interior_impedances=None)`

| 인수 | 뜻 |
|---|---|
| `mesh` | `QuadraticMesh3D`, 또는 선형 요소의 `Mesh3D`. 선형 요소는 훨씬 촘촘해야 합니다 |
| `mass_density`, `speed_of_sound` | 하나뿐인 기체의 값 |
| `direction` | (3,) 또는 (D, 3). 파가 나아가는 방향이며 바닥을 향해야 합니다. 한 번의 분해로 모든 방향을 풉니다 |
| `enclosing_surface` | `interior_faces`의 이름. 시편 전체를 감싸고 테두리 전체가 바닥에 닿는 면입니다. 그 바깥에는 기체만 있어야 합니다. 면을 맞춘 시편에서는 열린 면 자체를 써도 됩니다 |
| `pml` | 기체가 계속되는 모든 쪽의 [흡수층](acoustics3d.md#api) |
| `porous_regions`, `interior_impedances` | [`solve_acoustic_pressure_3d`](acoustics3d.md)와 같으며 면 안쪽에 둡니다. 얇은 층은 이 면에 닿을 수 없습니다. [움직이는 골격](moving_frame.md)은 거부합니다 |

바닥은 메시에서 찾습니다. 파가 부딪히는 단단한 평면이 바닥입니다. 바깥 기체에 닿는 다른 단단한 면은 대칭면이나 얇은 판 모양 모델의 옆면처럼 모든 방향이 그 면 안에 놓일 때만 받습니다.

| 결과의 필드(방향마다) | 뜻 |
|---|---|
| `equivalent_absorption_area` (m²) | 흡수한 파워를 파의 세기로 나눈 값. S cos θ로 나누면 그 각도의 흡음률입니다 |
| `equivalent_scattering_area` (m²) | 바닥의 반사 외에 시편이 내보내는 몫 |
| `acoustic_pressure` (Pa) | 1 Pa인 파에 대한 전체 음압. 흡수층 안에서는 nan입니다 |

`hemisphere_directions(*, floor_normal, polar_count, azimuth_count, quarter=False)`는 방향과 가중치를 줍니다. `equivalent_absorption_area`의 가중합을 시편 면적으로 나누면 확산 입사 흡음률입니다. 좌표축을 따라 대칭면이 둘인 시편은 `quarter=True`로
4분의 1만 풀어도 됩니다. 0.6 m 정사각형에서는 1000 Hz까지, 4분의 1에 6개와 4개를 쓴 값이 16개와 10개를 쓴 값과 2·10⁻⁴ 안에서 같습니다. **방향이 모자라도 경고하지 않습니다.** 시편이 크거나 주파수가 높으면 더 필요하니, 두 배로 늘려 비교하십시오.

## 묻힌 시편과 놓인 시편

보고만 하는 값입니다. 50 mm 폼, 0.6 × 0.6 m, 확산 음장입니다. 바닥 위 값에는 따로 비교할 기준값이 없고, 바닥 위에 놓은 해는 반구로 판정합니다(아래 B14).

| f (Hz) | 바닥에 면을 맞춤 | 바닥 위에 놓음 |
|---|---|---|
| 250 | 1.03 | 0.92 |
| 500 | 2.07 | 2.10 |
| 1000 | 1.68 | 2.13 |

1000 Hz에서는 드러난 네 옆면이 4분의 1을 더합니다. 가장 촘촘한 두 메시 사이에서 바닥 위 값은 최대 1.5 % 움직였습니다(250 Hz). **어느 값도 측정값을 예측하지 않습니다.** 실제 잔향실은 이상적으로 확산되지 않고, 시험소마다 값이 다릅니다.

## 메시와 비용

- 요소는 기체에서 변이 파장의 6분의 1 이하인 정육면체를 사면체로 나눈 크기까지, 흡음재에서 1/|k|까지입니다(`PorousMaterialWarning`이 알려 줍니다). 면 둘레에 파장의 약 0.15배인 기체와 0.35배인 흡수층(적어도 0.1 m와 0.15 m)이면 충분했습니다. 더 늘려도 띠의 값은 10⁻⁴보다 적게 바뀌었습니다.
- 500 Hz에서 0.6 m 정사각형은 60 mm 요소로 미지수 39,000개이며 몇 초 걸립니다. 500 Hz에서 3.0 × 3.6 m 시편 위의 공기는 미지수 190,000개로, 분해에 3 GB와 30초가 듭니다.
- 후방 오차가 10⁻¹⁰보다 큰 해는 거부합니다.

## 경고

`AcousticSampleWarning`은 면적을 믿기 어렵게 만드는 원인을 알려 줍니다. 결과는 그대로 돌려줍니다. 한계는 바닥 위 반구의 엄밀한 음장과 비교한 계산에서 정했습니다.

| 징후 | 10절점 요소 | 선형 요소 |
|---|---|---|
| 기체와 흡수층에서 가장 긴 모서리 / 파장 | 0.3 | 0.1 |
| 시편에 닿은 기체 요소의 가장 긴 모서리 / 시편의 가장 긴 치수; 긴 축을 가로지르는 방향으로는 / 시편의 폭 | 0.7 | 0.7 |
| 시편과 흡수층 사이의 기체 / 파장 | 0.1 | 0.1 |
| 흡수층 두께 방향의 요소 수 | 2 | 3 |
| 흡수층의 반사 exp(−2 흡수율 두께 / 3c) | 10⁻³ | 10⁻³ |
| 두께 방향 요소 하나당 2 흡수율 두께 / 3c | 12.5 | 4.5 |
| 흡수층의 두께 / 파장(더 얇은 층은 시험하지 않음) | 0.02 | 0.02 |
| 0보다 작은 흡음 면적이나 산란 면적 | 모두 | 모두 |

모서리는 사면체의 모서리입니다. 정육면체를 사면체로 나누면 변의 1.7배인 대각선이 생기므로, 0.3을 지키려면 정육면체의 변이 파장의 0.17배 이하여야 합니다. 폭은 시편에서 이어진 조각마다 두 번째로 긴 치수입니다. 테두리, 고리, L자 모양에서는 막대의 폭이며, 바닥에 비친 넓이의 두 배를 둘레로 나누어 구합니다. **넓은 시편에 달린 좁은 돌출부는 알아채지 못하므로** 그곳은 직접 촘촘하게 나누십시오.

여기서 시편은 흡음재, 천과 판, 그리고 바닥에 속하지 않는 단단한 면입니다. 흡음재 반구에서 확인한, 이 징후들이 막는 오류는 다음과 같습니다.

- **파장에 비해 긴 기체 요소**, 1000 Hz, 반지름 0.05 m. 파장의 절반인 요소에서는 흡음이 최대 17 % 어긋나고 산란은 0°에서 56배, 80°에서 18배로 나옵니다. 4분의 1이면 3 %와 17 %, 6분의 1이면 1.4 %와 2 %입니다.
- **작은 시편에 비해 긴 기체 요소**, 60 Hz, 반지름 0.05 m. 0.15 m인 요소는 파장의 38분의 1에 지나지 않는데도 흡음이 최대 13 % 어긋납니다. 0.067 m이면 3.6 %, 0.04 m이면 1.2 %입니다.
- **가늘고 긴 시편에서 같은 경우**, 2 m × 60 mm × 50 mm 띠, 60 Hz, 띠를 가로지르는 파. 옆의 요소가 0.45 m이면 흡음이 42–49 % 작게 나오고, 50 mm이면 4–5 % 작게 나옵니다. 폭 60 mm인 막대로 두른 1 × 1 m 테두리는 옆의 요소가 0.22 m일 때 비스듬한 파에서 17–21 % 작게 나옵니다.
- **맞지 않는 흡수층**, 250 Hz, 반지름 0.2 m. 0.05 m 요소 하나로는 산란 면적이 0보다 작게 나오고, 두께 0.5 m에 흡수율 200 1/s이면 산란이 51–71 % 어긋납니다.
- **작은 시편의 근접장 안에 놓인 흡수층**, 60 Hz, 반지름 0.05 m, 시편 둘레의 요소는 촘촘함. 기체가 파장의 0.05배이면 산란 면적이 22–119 % 어긋나고, 0.1배이면 최대 10 %입니다. 흡음은 그대로 맞습니다.

경고가 없다고 해서 옳다는 증명은 아닙니다. 요소를 반으로 줄여 비교하십시오. 방향이 모자라거나 시편의 물성값이 틀린 경우에는 경고하지 않습니다.

## 식

시간 의존은 exp(−iωt)입니다. 면 안쪽의 미지수는 음압 p이고, 바깥쪽은 산란 음장 p_s입니다. p = p_s + p_b이며 p_b는 입사파와 바닥에 비친 그 거울상입니다. 면에서 p와 선속 (1/ρ)∂p/∂n이 이어집니다. 두 쪽의 행렬을 A = K − ω²M이라 하면

(A_in + A_out) p_s = ∫ (1/ρ) ∂p_b/∂n q dS − A_in p_b

입니다. p_b는 면의 절점에서 취하고 n은 바깥을 향합니다. 흡수한 파워는 −Im(p* · A_in p)/(2ω)에 천과 판의 손실을 더한 값입니다.

## 검증

기준은 그것으로 판정할 계산을 돌리기 전에 정했습니다. B11–B18은 검토를 받은 뒤, 결과를 보기 전에 정했습니다. 다만 B14의 첫 행은 오차의 크기를 알고 정했습니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| B1 폭 0.3 m인 폼 띠, 250·500·1000 Hz, 0·45·75°. 따로 작성한 모드 코드와 비교하며, 그 코드는 모드를 쓰지 않는 적분방정식으로 확인함 | 1e-2 | 8e-4 |
| B2 0.6 m 정사각형, 250·500 Hz, 0°와 방위각 셋의 60°; 확산 음장 | 1e-2; 2e-2 | 3.4e-3; 1.5e-3 |
| B4 파워와 재료 자체의 손실 | 1e-8 | 충족 |
| B4 먼 쪽을 지나는 산란 음장의 파워, 20 mm 요소 | 1e-3 | **1.5e-3, 미충족** |
| B4 같은 검사, 그 결과를 본 뒤 고른 10 mm 요소 | 1e-3 | 4.3e-4 |
| B5 띠에서 50 → 25 mm의 차수 | 1.8 | 1.93 |
| B5 같은 검사, 25 → 12.5 mm | 1.8 | **1.48, 미충족** |
| B6 흡수층을 두 배 두껍게; 그 앞의 공기를 더 넓게 | 3e-3 | 4e-5; 2e-5 |
| B7 바닥 위의 폼, 요소 크기를 반으로 줄인 것과 비교 | 1e-2 | 2.6e-3 |
| B9 면을 열린 면에 둘 때와 50 mm 위에 둘 때 | 1e-3 | 7e-7 |
| B10 모델을 옮기고 돌림 | 1e-9 | 충족 |
| B11 폼과 빈 홈, 두 자리에 양쪽에서 오는 파. 두 자리를 함께 푸는 별도의 모드 코드와 비교 | 1e-2 | 8e-3 |
| B12 미리 정해 둔 시편: 0.90 × 0.45 m, 천·섬유재·틈, 630 Hz, 50° | 1e-2 | 2.0e-3 |
| B13 방향을 두 배로 | 3e-3 | 2e-4 |
| B14 **바닥 위에 놓은** 폼 반구를 엄밀한 급수와 비교, 반지름 0.2 m, 500 Hz, 0·45·80°: 흡음; 산란 | 1.5e-2 | 1.4e-3; 1.1e-2 |
| B14 미리 정해 둔 경우: 반지름 0.15 m, 700 Hz, 20·65°. 메시는 경고만 보고 고름 | 1.5e-2 | 1.0e-3; 2.5e-3 |
| B15 틀린 값을 주는 것으로 알려진 메시는 경고하고, 이 표와 예제의 메시는 경고하지 않음 | 모두 | 충족 |
| B16 미리 정해 둔 작은 시편: 반지름 0.04 m(파장의 0.012배), 100 Hz, 20·65° | 3e-2; 1e-1 | 8e-3; 3.2e-2 |
| B17 미리 정해 둔 1.2 m × 80 × 40 mm 띠를 바닥에 놓음, 100 Hz, 가로질러 20·65°, 길이 방향 65°: 요소 크기를 반으로 줄인 것과 비교. 한 번 계산했으며 테스트에는 없음 | 3e-2; 1e-1 | 2.3e-2; 1.8e-2 |
| B18 미리 정해 둔 0.8 m와 0.5 m의 L자, 폭 70 mm, 높이 45 mm, 80 Hz, 대각선 방향 45°: 같은 비교, 한 번 계산함 | 3e-2; 1e-1 | 2.0e-2; 1.5e-2 |

- 등록했으나 미충족: 가장 촘촘한 두 메시에서 B5의 차수는 1.48로, 기준 1.8에 못 미칩니다. 단단한 바닥과 흡음재가 만나는 테두리의 모서리가 차수를 제한합니다. 그 메시의 오차는 4·10⁻⁴입니다.
- 등록했으나 미충족: 20 mm 요소에서 먼 쪽을 지나는 B4의 파워는 1.5·10⁻³으로, 기준 10⁻³을 넘습니다. 테스트가 마지막 요소의 기울기로 구한 선속의 오차이며, 요소 크기의 제곱에 비례해 줄어듭니다.
- 등록했으나 미충족: 폼과 섬유재를 나란히 두었을 때 양쪽에서 오는 파의 흡음이 5 % 넘게 달라야 했으나 0.9 % 달랐습니다. B11의 두 자리가 그 시편을 대신하며, 거기서는 두 배 차이가 납니다.
- B14의 기준은 코드 검토자가 만들었습니다. 단단한 바닥 위의 반구는 거울상과 합치면 입사파와 그 거울상을 받는 유체 구이며, 여기에는 엄밀한 급수가 있습니다. B15, B17, B18이 다루는, 경고 없이 틀린 값이 나오는 경우도 검토자가 찾았습니다.
- 흡음재가 없으면 흡수한 파워는 반올림 수준에서 0입니다. 어떤 파에서도 성립하므로 근거로 세지 않습니다.
- 코드에 넣은 오류 마흔다섯 가지는 저마다 어느 검사에선가 걸립니다.
- 측정값과 비교하지 않았습니다.
