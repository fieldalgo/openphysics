# 층상 흡음재와 벽: 각도, 확산 음장, 유한한 시편

[English](../../../../../packages/galerkin/layered_acoustics.md)

`galerkin.layered_acoustics`는 다공성 층, 기체 틈, 천, 판을 평평하게 겹친 것을 메시 없이 계산합니다.

- 단단한 벽 위의 흡음률과 투과 손실을 임의의 각도에서, 그리고 확산 음장에서 평균하여 구합니다.
- 크기가 유한한 시편의 흡음률을 구합니다. 가장자리 때문에 시편은 제 면적보다 많이 흡음하며, 값이 **1을 넘는 일도 흔합니다.**

흡음 처리의 두께를 정하거나, 임피던스관의 값과 잔향실의 값이 왜 다른지 볼 때 쓰십시오. 평평하지 않은 형상이나 골격이 움직이는 재료는 [음압 솔버](porous_acoustics.md)로 푸십시오.

## 예제

500 Hz에서 50 mm 폼, 그리고 섬유재를 채운 이중벽과 채우지 않은 이중벽입니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard

air = dict(mass_density=1.2043, speed_of_sound=343.2)
foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, dynamic_viscosity=1.814e-5,
                             thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
absorber = AcousticStack(layers=[AcousticLayer(thickness=0.05, material=foam)], **air)
print(f"along the normal:         {absorber.sound_absorption_coefficient(frequency=500.0, incidence_angle=0.0):.2f}")        # 0.63
print(f"diffuse, endless:         {absorber.diffuse_absorption_coefficient(frequency=500.0, incidence_angle_limit=np.pi / 2):.2f}")  # 0.69
sample = absorber.diffuse_finite_sample_absorption(frequency=500.0, width=1.0, length=1.2)
print(f"diffuse, 1.0 by 1.2 m:    {sample.sound_absorption_coefficient:.2f}")                                                # 1.65

board, wool = AcousticSheet(surface_mass_density=10.0), DelanyBazleyMiki(airflow_resistivity=10000.0)
for name, filling in (("empty", None), ("filled", wool)):
    wall = AcousticStack(layers=[board, AcousticLayer(thickness=0.1, material=filling), board], **air)
    print(f"{name}: {wall.diffuse_transmission_loss(frequency=200.0, incidence_angle_limit=np.radians(78)):.0f} dB")            # 13, 40
```

## 층 쌓기

`AcousticStack(*, layers, mass_density, speed_of_sound)`에 기체의 물성과, 소리가 오는 쪽부터 안쪽으로 층을 적습니다.

| 층 | 뜻 |
|---|---|
| `AcousticLayer(*, thickness, material=None)` | 기체, 또는 [다공성 흡음재](porous_acoustics.md)의 `DelanyBazleyMiki`나 `JohnsonChampouxAllard` |
| `AcousticSheet(*, specific_acoustic_impedance=None, surface_mass_density=None, …)` | 유동 저항(Pa s/m)으로 적는 천, 질량(kg/m²)으로 적는 막이나 휘어지지 않는 판, 또는 둘 다 있는 천 |
| … `coincidence_frequency`(Hz)와 `mechanical_loss_factor`를 함께 주면 | 굽힘이 있는 판. 질량에 1 − (f/f_c)² sin⁴θ (1 − iη)를 곱합니다 |
| [`PerforatedPlate`](perforated_plates.md) | 둥근 구멍. 다공성 층에 닿으면 `porous_contact`가 필요합니다 |

| 메서드 | 결과 |
|---|---|
| `surface_impedance(*, frequency, incidence_angle)` | 단단한 벽 위에서 앞면의 p/v_n(Pa s/m) |
| `sound_absorption_coefficient(*, frequency, incidence_angle)` | 평면파가 흡수되는 몫 |
| `diffuse_absorption_coefficient(*, frequency, incidence_angle_limit)` | 확산 음장에서의 같은 값 |
| `transmission_loss(*, frequency, incidence_angle)`, `diffuse_transmission_loss(*, frequency, incidence_angle_limit)` | 끝없이 넓은 벽을 지나 같은 기체로 나갈 때(dB) |
| `finite_sample_absorption(*, frequency, width, length=None, incidence_angle, azimuth_angle=None)` | 시편, `length`가 없으면 긴 띠 |
| `diffuse_finite_sample_absorption(*, frequency, width, length)` | 확산 음장 안의 시편 |

각도는 법선에서 잰 라디안입니다. `incidence_angle_limit`에는 기본값이 없습니다. π/2는 모든 방향입니다. 표는 78°까지만 평균하는 일이 많은데, 빈 이중벽에서는 그것만으로 수 dB에서 수십 dB가 달라집니다. 흡음률을 구할 때 마지막 층은 `AcousticLayer`이고, 그 뒤가 단단한 벽입니다.

## 유한한 시편

시편은 단단한 벽에 면을 맞추어 묻혀 있고 테두리는 강체입니다. 확산 음장에서 50 mm 폼의 값입니다.

| 시편 | f (Hz) | 끝없는 층 | 모드 값 | Thomasson의 추정값 |
|---|---|---|---|---|
| 0.6 × 0.6 m | 250 | 0.39 | 1.03 | 1.02 |
| | 500 | 0.69 | 2.08 | 1.88 |
| | 1000 | 0.88 | 1.68 | 1.51 |
| 1.0 × 1.2 m | 250 | 0.39 | 0.98 | 0.94 |
| | 500 | 0.69 | 1.65 | 1.45 |
| | 1000 | 0.88 | 1.34 | 1.22 |
| 3.0 × 3.6 m | 250 | 0.39 | 0.83 | 0.75 |
| | 500 | 0.69 | 1.08 | 0.95 |

- `sound_absorption_coefficient`는 **모드 값**입니다. 시편 안의 음장은 옆면이 강체인 덕트의 모드를 더한 것이고, 열린 면의 방사가 모드를 서로 잇습니다. 정할 것은 모드의 수뿐입니다. `relative_error_estimate`는 모드와 각도를 반만큼 늘렸을 때 값이 움직인 정도이며, 3·10⁻³을 넘으면 `SampleResolutionWarning`이 나옵니다.
- `thomasson_sound_absorption_coefficient`는 Thomasson의 이름으로 부르는 **알려진 추정값** 8 ∫ Re z / |z + z_r|² sin θ dθ입니다. 뒤의 논문들이 인용한 꼴이며, 1980년과 1982년의 원 논문은 읽지 못했습니다. 시편 위의 속도를 입사파의 자취로 놓습니다. 여기서는 최대 12 % 낮습니다.
- 둘 다 흡수한 파워를, 입사파가 시편 면적에 가져오는 파워로 나눈 값입니다.
- **잔향실 측정값을 예측하는 것이 아닙니다.** 이상적인 확산 음장과 면을 맞춘 시편의 값입니다. 실제 잔향실은 이상적으로 확산되지 않고 시험소마다 값이 다르며, 시편은 대개 바닥에 놓습니다. 바닥에 놓인 시편은 [3D 메시](acoustic_sample3d.md)로 풀 수 있습니다.
- 3.0 × 3.6 m 시편은 500 Hz에서 약 7초, 1000 Hz에서 약 1분 걸립니다. 모드가 6,400개를 넘으면 거부합니다.

## 같은 벽을 메시로

[음압 솔버](thermoviscous_acoustics.md)는 지금 기능만으로 비스듬한 파를 풉니다. H만큼 떨어진 단단한 옆벽 사이에서 cos(πy/H)는 모든 층에서 sin θ = π/(kH)인 평면파 한 쌍이고, 임피던스가 ρc/cos θ인 끝은 이 파를 그대로 내보냅니다.
`examples/galerkin/double_wall_sound.py`는 이런 덕트의 끝을 반으로 나누어 +1과 −1로 구동하며, 결과는 닫힌 식과 일치합니다. 10 kg/m² 판 두 장이 100 mm 떨어져 있고 45°일 때의 값입니다.

| | 100 Hz | 200 Hz | 500 Hz |
|---|---|---|---|
| 빈 틈 | 10.5 dB | 31.7 dB | 58.4 dB |
| 10 kPa s/m² 섬유재 | 19.8 dB | 42.3 dB | 65.3 dB |

평평한 층에서만 성립합니다. 벽 안에 고르지 않은 것이 있으면 모드가 서로 이어지고, 이 끝은 다른 모드를 되돌려 보냅니다.

## 식

시간 의존은 exp(−iωt)입니다. 각 층에서 법선 방향 파수는 q = √(ω²ρ/K − k² sin²θ)이고, p와 v_n은 cos qd, −i(ωρ/q) sin qd, −i(q/ωρ) sin qd로 층을 지납니다. 얇은 층에서는 p가 Z v_n만큼 떨어집니다.
시편 위의 코사인 모드를 φ_m, 그 노름을 N_m, 모드 m의 파수에서 층의 임피던스를 z_m, G = e^{ikR}/(2πR)(띠에서는 (i/2)H₀⁽¹⁾(kR))라 하면

(z_m N_m δ_mn − iωρ₀ ∬ φ_m G φ_n) v_n = 2 ∫ φ_m p_in.

손실이 없는 빈 틈은 아주 좁은 각도에서만 소리를 통과시킵니다. 평균은 이 봉우리를 먼저 찾고, 오차가 10⁻⁶보다 크게 남으면 거부합니다.

## 모델이 다루지 않는 것

- **투과 손실은 끝없이 넓은 이상적인 벽의 값입니다.** 실제 이중벽은 샛기둥, 가장자리, 틈새, 우회 경로 때문에 중·고주파에서 이보다 훨씬 낮습니다.
- 판은 굽힘이 없거나 위의 식 하나로만 휩니다. 고정된 가장자리가 없고, 투과에는 유한한 크기의 계산이 없습니다.
- 층은 등방성이고 평평하며, 다공성 재료의 골격은 강체이거나 유연합니다. [움직이는 골격](moving_frame.md)은 거부합니다. 가까운 음원과 유동은 없습니다.

## 검증

기준은 코드를 쓰기 전에 정했습니다. 비교한 값은 따로 작성한 전달 행렬, 모드 코드, 적분방정식에서 얻었습니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| A1 이중벽과 폼, 0에서 89°, 100–2000 Hz | 1e-10 | 충족 |
| A1 흡음과 투과의 평균 | 1e-3 | 충족 |
| A1 폭 0.3 m인 띠, 위의 직사각형, Thomasson의 추정값 | 1e-3 | 2e-04 |
| A2 수직 입사를 재료와 판 자체의 임피던스와 비교 | 1e-12 | 충족 |
| A3 폭이 파장의 40배인 시편, 0.05배인 시편과 정적 방사 임피던스 | 1e-2 | 충족 |
| A4 손실 없는 층의 파워, 질량 법칙, 질량–공기–질량 공진 | 1e-12; 1e-12; 1e-2 | 충족 |
| A5 안쪽으로도 소리가 퍼지는 폭 1 m 띠를 **모드 없이** 푼 두 번째 방법 | 1e-3 | 7e-5 |
| C1 평면 솔버로 푼 이중벽, 공기와 섬유재, 0·45·60·78°, 100·200·500 Hz | 0.05 dB | 0.004 dB |
| C2 3D로 푼 한 경우, C4 틈이 있고 섬유재에 타공판을 붙인 벽 | 0.1 dB; 0.05 dB | 6e-4 dB; 5e-4 dB |
| C3 평면 풀이의 차수, C5 파워 | ≥ 3; 1e-10 | 3.96; 8e-14 |
| A6 모드와 각도를 반만큼 늘림 | 3e-3 | 1e-3 |
| A7 코드보다 먼저 정하고 기준값은 코드 뒤에 계산한 시편(천, 섬유재, 틈) | 1e-3 | 1.2e-4 |
| A8 직사각형 일곱 개를 두 번째 방법으로 계산. 24 × 24칸 가운데 점의 음압을 쓰며 모드의 방사 적분이 없음 | 2e-3 | 9.5e-4 |
| 기체 틈 위에서 반파장이 변에 꼭 맞을 때를 바로 옆 주파수와 비교 | 1e-5 | 충족 |

- A8은 이 모듈을 검토한 독립 검토자가 위의 식만 보고 작성했습니다. 모드 코드처럼 층을 코사인 변환으로 적용하지만, 방사와 칸 나누기, 층 계산은 따로입니다. 기준을 정할 때 여섯 경우의 결과는 알려져 있었습니다. 일곱째인 800 Hz의 0.45 × 0.35 m는 아무도 계산하기 전에 정했으며 7.6e-4입니다.
- 검토에서 기체 틈 위의 시편에 반파장이 꼭 맞으면 값이 나오지 않는 결함이 드러났습니다. 고쳤고, 마지막 행이 이를 검사합니다.
- 직사각형을 확인하는 또 다른 방법은 [3D 메시 풀이](acoustic_sample3d.md)입니다. 0.6 m 정사각형은 각도별로 3.4·10⁻³, 확산 음장에서 1.5·10⁻³ 안에서, 미리 정해 둔 시편은 2.0·10⁻³ 안에서 일치합니다.
- 코드에 넣은 오류 열아홉 가지는 저마다 어느 검사에선가 걸립니다. 그중 뾰족한 봉우리를 찾는 부분은 검사를 더한 뒤에야 걸렸습니다. 2000 Hz에서 50 kg/m² 판 사이의 값은 57 dB인데, 단순한 적응 구적은 92 dB를 냅니다.
- 측정값과 비교하지 않았습니다.
