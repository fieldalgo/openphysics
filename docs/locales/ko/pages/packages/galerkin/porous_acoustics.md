# 다공성 흡음재

[English](../../../../../packages/galerkin/porous_acoustics.md)

`galerkin.porous_acoustics`는 폼과 섬유 재료를 등가 유체, 곧 주파수마다의 복소 밀도와 체적 탄성률로 나타냅니다. 두 음압 솔버의 `porous_regions`로 메시 영역에
넣습니다.

- [`galerkin.acoustics3d.solve_acoustic_pressure_3d`](acoustics3d.md): 3D
- [`galerkin.thermoviscous_acoustics.solve_boundary_layer_acoustics`](thermoviscous_acoustics.md): 평면 또는 축대칭

JSON 문서에서는 [`porous_regions`](../simcase/acoustics_porous_regions.md)로 씁니다.

## 예제

강체 벽에 붙은 24 mm 두께의 폼 앞에 공기 26 mm가 있습니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

gas = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
air = dict(mass_density=1.2043, speed_of_sound=343.2)
foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, **gas)

mesh = rectangle_mesh(50e-3, 6e-3, 25, 2)
mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
            regions=(mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 26e-3).astype(int), region_names=["air", "foam"])
result = solve_boundary_layer_acoustics(mesh, frequency=1000.0, **air, **gas, outward_normal_velocity={"left": -1e-3},
                                        slip_walls=("bottom", "top", "right"), porous_regions={"foam": foam})
zc = air["mass_density"] * air["speed_of_sound"]
z = result.acoustic_pressure[:len(mesh.nodes)][mesh.nodes[:, 0] == 0].mean() / 1e-3
print(f"absorbed share of the sound: {1 - abs((z - zc) / (z + zc)) ** 2:.4f}")                          # 0.4651

z = DelanyBazleyMiki(airflow_resistivity=18709.0).surface_impedance(frequency=1000.0, thickness=24e-3, **air)
print(f"the same foam from its flow resistivity alone: {1 - abs((z - zc) / (z + zc)) ** 2:.4f}")         # 0.4410
```

## 재료

| 재료 | 매개변수 | 쓰임 |
|---|---|---|
| `DelanyBazleyMiki` | `airflow_resistivity` σ (Pa s/m²) | 섬유 재료의 첫 추정 |
| `JohnsonChampouxAllard` | `porosity` φ, σ, `tortuosity` α∞, `viscous_characteristic_length` Λ, `thermal_characteristic_length` Λ′ (m), 그리고 기체의 `dynamic_viscosity`, `thermal_conductivity`, `specific_heat_capacity`, `ambient_temperature` | 매개변수를 측정한 폼과 섬유 |
| … `static_thermal_permeability` k₀′ (m²)를 주면 | Lafarge의 형태. 생략하면 k₀′ = φΛ′²/8 | |
| … `frame_mass_density` ρ₁ (kg/m³)을 주면 | 강성 없이 공기와 함께 움직이는 무른(limp) 골격 | 가볍고 부드러운 울과 폼 |

- `effective_fluid(*, frequency, mass_density, speed_of_sound)`는 공기의 밀도와 음속을 받아 (ρ, K)를 돌려줍니다.
- `surface_impedance(*, …, thickness)`는 강체 벽에 붙은 층의 수직 입사 임피던스 i√(ρK) cot(kd)입니다.
- `porous_regions={영역 이름: 재료}`는 재료를 메시 영역에 넣습니다. 공기의 `mass_density`와 `speed_of_sound`는 솔버의 값을 씁니다.
- 3D와 축대칭 결과의 `porous_dissipation` (W), 평면 결과의 `porous_dissipation_per_depth` (W/m)는 모든 다공성 영역에서 잃는 시간 평균 파워입니다.

## 식

시간 의존은 exp(−iωt)입니다. ρ와 K는 재료의 전체 면적과 부피에 대한 값이므로, 표면에서 p와 법선 속도가 φ를 곱하지 않고도 연속입니다.

- Miki 1990, x = f/σ: Z = ρ₀c₀[1 + (0.070 + 0.107i) x^−0.632], k = (ω/c₀)[1 + (0.109 + 0.160i) x^−0.618], ρ = Zk/ω, K = Zω/k.
- Johnson 1987: ρ = (ρ₀α∞/φ)[1 + iσφ/(ωρ₀α∞) · √(1 − 4iα∞²ηρ₀ω/(σΛφ)²)].
- Champoux와 Allard 1991, Lafarge 1997: K = (ρ₀c₀²/φ)/[γ − (γ − 1)/α′], α′ = 1 + iφη/(ωPrρ₀k₀′) · √(1 − 4ik₀′²Prρ₀ω/(ηφ²Λ′²)), γ = 1 + c₀²/(c_p T₀).
- 무른 골격: ρ_limp = (ρ_t ρ − ρ₀²)/(ρ_t + ρ − 2ρ₀), ρ_t = ρ₁ + φρ₀.

솔버는 요소마다 1/ρ과 1/K를 씁니다. 2D 솔버에서 다공성 영역 옆의 벽은 단순한 강체 벽입니다. 기공 벽의 손실은 재료에 들어 있고, 그 벽 자체의 경계층은 뺍니다. 잃는 파워는
½ω Im(1/K)∫|p|² − Im(1/ρ)/(2ω)∫|∇p|²입니다.

## 골격이 중요할 때

단단한 벽 위 20 mm와 50 mm 층에서 50 ~ 4000 Hz 흡음 계수의 최대 오차입니다. Biot 식으로 푼 층(닫힌 식, 1e-13 이내로 일치하는 두 형식)과 비교했습니다. 재료는 Doutres 등(2008)이 측정한 B(빽빽한 섬유 재료, 58 kg/m³, 17 kPa)와 C(단단한 폼, 46 kg/m³, 214 kPa)입니다.

| | 무른 골격 | 강체 골격 |
|---|---|---|
| B, 그대로 | 0.01, 0.03 | 0.01, 0.04 |
| **C, 그대로** | **0.32, 0.49** | 0.30, 0.30 |
| B, 표면에 붙인 0.5 kg/m² 불투과 필름 | 0.66, 0.45 | 0.66, 0.46 |
| C, 같은 필름 | 0.93, 0.88 | 0.93, 0.66 |
| 진동하는 벽 위의 B: 방사하는 소리 | 1.2, 1.2 dB | 1.3, 2.0 dB |
| 그 벽 위의 C | 10, 14 dB | 11, 18 dB |

- 두 형식은 모두 Biot 이론과 위의 기공 식에 기대며, 그런 층의 측정과는 비교하지 않았습니다. 재료: O. Doutres, N. Dauchez, J.-M. Génevaux, O. Dazel, *Acta Polytechnica* **48** (3), 2008, [arXiv:0810.3126](https://arxiv.org/abs/0810.3126), table 1.
- `outward_normal_velocity`가 다공성 영역의 면을 구동하거나, 그 위의 안쪽 임피던스가 질량이면(−Im Z가 Re Z의 10배 초과) `PorousMaterialWarning`이 나옵니다. 진동하는 벽과 붙인 필름의 경우입니다. 둘 다, 그리고 단단한 맨 폼도 평면과 둥근 메시에서는 [골격이 움직이는 흡음재](moving_frame.md)로 풉니다.
- **움직이지 않는 벽 위의 단단한 폼에는 경고가 없습니다.** 여기서는 강성을 알 수 없기 때문입니다. `frame_resonance_frequency(*, thickness, frame_mass_density, frame_youngs_modulus, poisson_ratio)`가 조심할 주파수를 알려 줍니다. 20 mm의 C는 989 Hz, B는 214 Hz이고, 전체 식으로
  풀면 진동하는 벽 위에서 1033 Hz와 222 Hz에서 울립니다. 폼의 강성과 손실은 불확실합니다. E가 20 ~ 25 % 다르면 공진에서 C의 흡음 계수가 0.06 달라지고, 5 Hz에서 잰 값은 1000 Hz의 값이 아닙니다.

## 모델이 다루지 않는 것

- **모델은 재료가 아닙니다.** Johnson–Champoux–Allard–Lafarge 형태는 느린 진동과 빠른 진동에서 정확하고 그 사이를 보간합니다. 둥근 기공 하나의 정확한 해와 비교하면 감쇠는 **11.5 %까지**
  다르고, 기공 반지름이 점성층의 6.5배일 때 가장 큽니다. 파수는 3 %, 체적 탄성률은 1.3 %, 밀도는 5 %까지 다릅니다. 이것은 모델의 오차이며 메시를 줄여도 줄지 않습니다.
- **Delany–Bazley–Miki**는 맞춤식입니다. f/σ가 0.0065 m³/kg보다 낮으면 밀도의 실수부가 음수가 되는데, 그런 재료는 없으므로 거절합니다. 0.01보다 낮거나 1보다 높으면 경고합니다.
- **골격은 울리지 않습니다.** 강체 골격은 움직이지 않고 무른 골격에는 강성이 없지만, 실제 골격은 공진할 수 있고 붙어 있는 것을 떠받칩니다([얼마나 중요한가](#골격이-중요할-때)). 평면과 둥근 메시, 사면체에서는 [`MovingFrame`](moving_frame.md)이 Biot 식으로 풉니다.
  ρ₁은 골격을 이루는 고체의 밀도가 아니라 마른 골격의 겉보기 밀도입니다.
- 등방성, 선형, 정지한 재료입니다. 타공판은 [타공판](perforated_plates.md)에 있습니다. 3D에서 `pml`, `solver="gmres"`, 그리고 `narrow_regions`에도 있는 영역은 거절합니다.

`PorousMaterialWarning`은 Λ > Λ′일 때도 나옵니다. 그런 기공 형상은 없지만 발표된 맞춤값에는 있습니다. 8ηα∞/(σφΛ²)가 0.03 ~ 30을 벗어날 때도 경고합니다. 이 값은 둥근 기공에서 1이고 확인한
발표 매개변수 25벌에서 0.05 ~ 2.8이므로, 단위를 잘못 쓰면 드러납니다. 같은 이유로 기체의 Prandtl 수가 0.1 ~ 3을, 또는 열 투과율이 점성 투과율 η/σ의 0.05 ~ 10⁴배를 벗어날 때도 경고합니다. 골격이 기체보다 가벼울 때, 2D에서 재료의 기체가 풀이의 기체와 다를 때도 경고합니다. 영역의 가장 긴 변과 **재료 안의** |k|를 곱한 값이 1(2차 요소) 또는 0.3(1차 요소)을 넘을 때도 쓸 크기와 함께
경고합니다. 재료 안의 소리는 공기에서보다 느리므로, 공기에 맞춘 메시가 재료에는 성길 수 있습니다.

## 검증

기준은 코드를 쓰기 전에 정했습니다. 비교 대상은 논문의 식을 따로 40자리로 쓴 것, 전달 행렬, Biot 식, 그리고 [열점성 솔버](thermoviscous_acoustics.md)입니다. '폼'은 예제의 재료이고, '조밀'은
φ = 0.95, σ = 10⁵, α∞ = 1.5, Λ = 40 µm, Λ′ = 80 µm입니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| P1 두 재료와 논문의 식 | 1e-12 | 충족 |
| P2 낮은 주파수와 높은 주파수의 극한 | 1e-3 | 충족 |
| P3 반지름 0.2 mm의 둥근 기공, 100 Hz ~ 10 kHz: ρ, K(모델의 오차) | 6e-2, 2e-2 | 5.0e-2, 1.2e-2 |
| P4 무른 골격의 밀도와 운동량 식; 무거운 골격과 공기에 묶인 골격 | 1e-12; 1e-3 | 충족 |
| P4 부드러운 탄성 골격의 층(Biot)이 무른 골격에 다가감: E = 100, 1, 0.01 Pa | 마지막에서 1e-3 | 4.7e-4, 4.8e-6, 4.8e-8 |
| P5 무작위 재료 1,000개에서 에너지 증가 없음 | 모두 | 모두 |
| P6 3D 표면 임피던스, 10절점 요소: 폼 24 mm 1 kHz, 조밀 30 mm 500 Hz | 1e-3 | 2.8e-6, 1.5e-5 |
| P6 4절점 요소의 차수 | ≥ 1.8 | 1.99 |
| P7 같은 층, 평면과 축대칭 | 1e-3 | 2.4e-5 |
| P8 벽에 붙은 폼·공기·조밀; 무른 폼; 800 Hz, 2D와 3D, 전달 행렬과 비교 | 1e-3 | 3.5e-6 |
| P9 덕트 모서리의 폼 덩어리, 2 kHz: 2D와 3D; 절반 크기 요소와 비교(L2) | 1e-3 | 1.5e-4; 2.7e-4 |
| P10 파워 수지; 폼에서 잃는 파워와 입사 파워의 비를 1 − \|R\|²과 비교 | 1e-10; 1e-3 | 충족; 5e-7 |
| P12 `porous_regions`가 없으면 아무것도 바뀌지 않음 | 같은 바이트 | 같음 |
| P13 거절과 경고 | 정확히 | 모두 |
| P14 전체 식으로 푼 관과 슬릿, a/δ_v = 0.3, 3, 30: K와 Z | 5e-3, 5e-2, 5e-3 | 1.1e-3, 3.0e-2, 1.4e-3 |
| P14 같은 경우의 감쇠(관; 슬릿) | 5e-3, 6e-2, 6e-2; 5e-3, 6e-2, 4e-2 | 8.2e-4, 3.3e-2, 4.6e-2; 9.0e-4, 5.3e-2, 3.2e-2 |
| P15 공기와 같은 재료: ρ, K; 풀이 | 1e-10; 1e-9 | 충족 |

코드에 넣은 오류 열 가지(켤레 시간 규약, 빠진 기공률, 뒤바뀐 길이, 가중하지 않은 강성, 무시한 골격 등)는 저마다 검사 하나 이상에서 걸립니다.

**측정과의 비교는 보고만 합니다.** `studies/porous_foam_spectra.py`는 두께 30 ~ 60 mm인 두 폼의 흡음률을 FOAM 02 자료의 임피던스관 스펙트럼과 200 ~ 1600 Hz에서 비교합니다. 차이의 rms는 0.007 ~ 0.040이고 시편 사이의
흩어짐은 0.015 ~ 0.042입니다. 모델의 매개변수는 **바로 이 스펙트럼에서** 구한 것이므로, 같은 모델을 구현했다는 뜻일 뿐 예측은 아닙니다. 자료는 이 저장소에 없으며, 스크립트는 내려받은 사본을 읽습니다.
출처: A. Caiazzo 외, *FOAM 02*, Acta Acustica 9 (50), 2025, [doi:10.1051/aacus/2025033](https://doi.org/10.1051/aacus/2025033), 자료 [Zenodo](https://zenodo.org/records/18242697)(메타데이터에는 CC BY 4.0, 본문에는 Apache License 2.0).
