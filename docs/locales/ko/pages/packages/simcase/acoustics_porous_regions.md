# 음향 문서의 다공성 흡음재 (`porous_regions`, `absorption`)

[English](../../../../../packages/simcase/acoustics_porous_regions.md) | **한국어**

[문서 홈](../../index.md)

[`acoustics.pressure3d`](acoustics3d.md)(3D)와 [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md)(평면·축대칭, `"wall_model": "boundary_layer"`일 때)의 물리 항목에 쓰는 두 키입니다.

- `porous_regions`는 영역을 폼이나 섬유 재료로 채웁니다.
- `absorption`은 구동 경계에서 흡음 계수를 구합니다.

모델과 식, 모델이 다루지 않는 것은 [엔진 문서](../galerkin/porous_acoustics.md)에 있습니다.

## 예제

| 파일 | 내용 |
|---|---|
| [`porous_lined_duct.json`](../../../../../../examples/simcase/porous_lined_duct.json) | 소음기: 높이 40 mm 덕트의 양쪽에 200 mm 길이로 폼 25 mm를 붙인 것의 절반 모델, 250 ~ 2000 Hz의 투과 손실 |
| [`porous_impedance_tube.json`](../../../../../../examples/simcase/porous_impedance_tube.json) | 3D 관의 강체 끝에 붙인 폼 24 mm, 500 ~ 2000 Hz의 흡음 계수 |

핵심 부분은 이렇습니다.

```json
{
  "materials": {
    "foam": {"porosity": 0.9996, "airflow_resistivity": "18709 Pa s/m^2", "tortuosity": 1.001,
             "viscous_characteristic_length": "70.93 um", "thermal_characteristic_length": "159.07 um"}},
  "physics": {"sound": {
    "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air"}}}}
}
```

`python -m simcase run examples/simcase/porous_lined_duct.json`을 실행하면 투과 손실 2.15, 4.37, 10.40, 18.90 dB가 나옵니다. 관은 소리의 0.207, 0.464, 0.797을 흡수합니다. 절반 모델에는 중심면에 대칭인 소리만 있으며, 평면파가 일으키는 소리가
바로 그것입니다. 양쪽에 흡음재를 붙인 전체 덕트의 손실도 같습니다.

## 키

| `porous_regions.<영역>`의 키 | 뜻 |
|---|---|
| `model` | 필수: `delany_bazley_miki` 또는 `johnson_champoux_allard` |
| `gas` | 필수: 기공 속 재료. 밀도와 음속을 주고, 둘째 모델에는 `dynamic_viscosity`, `thermal_conductivity`, `specific_heat_capacity`도 줍니다 |
| `ambient_temperature` | `acoustics.pressure3d`에서 `johnson_champoux_allard`를 쓸 때 필수. `acoustics.thermoviscous2d`는 물리 항목의 값을 씁니다 |

| 영역 재료의 물성 | `delany_bazley_miki` | `johnson_champoux_allard` |
|---|---|---|
| `airflow_resistivity` (Pa s/m², kPa s/m²) | 필수 | 필수 |
| `porosity`, `tortuosity`, `viscous_characteristic_length`, `thermal_characteristic_length` | 읽지 않음 | 필수 |
| `static_thermal_permeability` (m²) | 읽지 않음 | 선택(Lafarge) |
| `frame_mass_density`, 마른 골격의 겉보기 밀도 | 읽지 않음 | 선택: 무른 골격 |

- 모델이 읽지 않는 물성은 `I-UNUSED-PROPERTY`로 알립니다. 그래서 한 재료를 두 모델에 쓸 수 있습니다.
- 다공성 재료의 `mass_density`와 `speed_of_sound`는 거절합니다. `frame_mass_density`와 `gas`를 쓰세요.
- `acoustics.thermoviscous2d`에서는 배경이 기체이고, 다공성 영역 옆의 벽은 단순한 강체 벽입니다.

## 결과

- 주파수마다 모든 다공성 영역에서 잃는 파워 `porous_dissipation`(W), 2D에서는 `porous_dissipation_per_depth`. 2D 파워 수지에 들어갑니다.
- 요약의 `porous_regions`: 영역마다 모델과 기체, 그리고 주파수마다 복소 유효 밀도와 체적 탄성률.
- `"absorption": {"at": <경계>}`를 주면 `sound_absorption_coefficient` = 1 − |R|², R = (z − ρc)/(z + ρc). z는 평균 압력을 기체로 들어가는 평균 속도로 나눈 값입니다. 경계에는 `outward_normal_velocity`가 있어야 하고, 2D에서는
  `prescribed_acoustic_pressure`도 됩니다. 기체에 접한 곧거나 평평한 면 하나여야 하며, 축대칭 문서에서는 축에 수직이어야 합니다.

**이 계수는 흡음재만이 아니라 경계 너머의 모든 손실을 셉니다.** 1 − |R|²는 돌아오지 않는 소리의 몫입니다. 미끄럼 없는 벽의
경계층 손실과 열린 끝이나 임피던스 끝으로 나가는 소리도 함께 셉니다. 빈 6 mm 채널 300 mm는 500 Hz에서 미끄럼 없는 벽으로
0.131을 흡수하고(미끄럼 벽이면 0), ρc 끝은 모두 흡수합니다(1). 흡음재 자신의 몫만 보려면 경계와 흡음재 사이의 벽을 미끄럼 벽으로,
흡음재 뒤를 강체로 두십시오.

**이 계수는 그 경계에서 평면파를 가정합니다.** `W-ABSORPTION-PLANE-WAVE`가 이를 살핍니다.

- 경계의 압력이 입사파 진폭 |p + ρc v| / 2(v는 기체로 들어가는 쪽)의 1 % 넘게 평균과 다르면 값을 주지 않습니다(null).
  평균에 견주지 않는 것은 평면 정재파의 마디에서 평균이 0에 가깝기 때문입니다. `prescribed_acoustic_pressure`로 구동한 경계는 정의상 압력이
  고르므로, 거기서는 기체로 들어가는 **법선 속도**(P2 압력의 grad p / (iωρ), 경계를 따라 놓은 점들에서)를 대신 보며, 그 퍼짐에 ρc를 곱해 같은 진폭에 견줍니다.
  이 속도는 압력보다 덜 정확하므로 **거친 메시**에서는 평면파도 이 검사에 걸릴 수 있습니다. 메시를 줄이거나 `outward_normal_velocity`로 구동하십시오.
  `"wall_model": "resolved"`에서는 그 속도가 벽의 미끄럼 없는 분포를 가지므로 압력 구동 경계를 검사하지 않습니다. 값과 함께 그렇다고
  경고합니다(검사하려면 `outward_normal_velocity`로 구동하십시오).
- 단면의 첫 차단 주파수(요약의 `absorption.cut_on_frequency`)보다 높으면 값과 함께 경고합니다. 이것은 **모델에 있는** 단면의 차단 주파수입니다. 절반 모델에는 전체 덕트의 반대칭 파동이 없으며, 그 파동은 이 주파수의 절반부터 진행합니다.

## 움직이는 골격

기본으로 흡음재의 골격은 멈춰 있고, 재료에 `frame_mass_density`가 있으면 공기와 함께 떠다닙니다. 평면과 축대칭 [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) 문서와 [3D](#3d에서-움직이는-골격)에서는 골격에 강성도 줄 수 있습니다. 그러면 골격이 공진하고, 진동하는 벽을 따라가고, 필름을 떠받칩니다
([언제 중요한가](../galerkin/porous_acoustics.md#골격이-중요할-때), [모델](../galerkin/moving_frame.md)). [`bonded_film_absorber.json`](../../../../../../examples/simcase/bonded_film_absorber.json)은 표면에 필름을 붙인 단단한 폼 50 mm입니다.

```json
{
  "materials": {
    "foam": {"porosity": 0.97, "airflow_resistivity": "57000 Pa s/m^2", "tortuosity": 1.54,
             "viscous_characteristic_length": "24.6 um", "thermal_characteristic_length": "73.8 um",
             "frame_mass_density": "46 kg/m^3", "poisson_ratio": 0.3, "mechanical_loss_factor": 0.115,
             "frame_youngs_modulus": "214 kPa"}},
  "physics": {"sound": {
    "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air", "frame": "moving"}},
    "frame_mounting": {"right": "bonded", "bottom": "sliding", "top": "sliding"},
    "bonded_sheets": {"face": {"surface_mass_density": "0.5 kg/m^2"}}}}
}
```

200, 367, 1000 Hz에서 소리의 0.042, 0.962, 0.235를 흡수하고, 필름이 없으면 0.264, 0.285, 0.752입니다.

| 키 | 뜻 |
|---|---|
| `porous_regions.<영역>.frame` | `rigid`, `limp`, `moving`. 없으면 `frame_mass_density`가 있을 때 무른 골격, 아니면 강체입니다. **`moving`은 재료만 보고 정하지 않습니다.** `frame_youngs_modulus`만 적으면 아무것도 바뀌지 않고 그 사실을 알립니다(`I-UNUSED-PROPERTY`). 그래서 한 재료를 세 경우에 모두 쓸 수 있습니다 |
| `frame_mounting` {경계: `bonded` 또는 `sliding`} | 움직이는 골격이 닿는 **모든** 벽에 어떻게 놓이는지 적습니다. 빠진 벽은 이름을 들어 거부합니다. `bonded`는 접착되어 벽의 `outward_normal_velocity`를 따라가고, `sliding`은 대칭선에서처럼 법선 방향으로만 따라갑니다. 벽 자체의 조건과 따로 적습니다 |
| `bonded_sheets.<선택>.surface_mass_density` | 골격의 기체 쪽 면에 접착된, 공기가 통하지 않는 늘어진 시트. 움직이는 골격 위에 그냥 얹혀 있는 필름은 다루지 않습니다. 작은 틈을 그리고 기체 안의 [`acoustic_screens`](acoustic_screens.md) 항목으로 놓으십시오 |

- `moving`에는 `frame_mass_density`, `frame_youngs_modulus`, `poisson_ratio`(0–0.45), `mechanical_loss_factor`(0–1)가 필요합니다. 폼을 이루는 고체가 아니라 **마른 폼 전체**의 값입니다. `frame_youngs_modulus`가 1 kPa–10 MPa를 벗어나면 `W-MAGNITUDE`가 나옵니다. 다공성 재료의 `youngs_modulus`는 거절합니다.
- 결과에 `porous_dissipation_per_depth`의 일부인 `frame_dissipation_per_depth`와, 저장 필드의 `frame_displacement`(움직이는 골격이 없는 곳은 nan)가 더해집니다.
- 축대칭 문서에서 축은 `frame_mounting`에 적지 않습니다.
- **움직이는 골격 위의 판이나 천**에는 2D와 3D 모두 그 항목에 `frame_contact`가 필요합니다. 결과가 크게 달라지므로 기본값은 없습니다.

| 항목 | `frame_contact` | 뜻 |
|---|---|---|
| [`perforated_plates.<이름>`](acoustics_perforated_plates.md) | `bonded` | 판이 골격을 붙듦. 판은 멈춰 있고 골격의 면이 판에 접착됨. 구멍은 기공에서 끝남 |
| | `gap` | 판은 멈춰 있고, 그리지 않은 좁은 틈 뒤에서 골격이 자유로움 |
| [`acoustic_screens.<이름>`](acoustic_screens.md) | `bonded`(엔진에서는 `"carried"`) | 골격이 천을 떠받침. 천은 골격에 접착되어 함께 움직임. 공기는 골격에 대해 상대적으로 천을 지남 |

  판을 붙였을 때와 틈을 두었을 때의 결과는 크게 다릅니다. 두께 50 mm인 단단한 폼에서 367 Hz의 흡음률은 0.66과 0.48이었습니다. 어떻게 설치되는지 모르면 둘 다 푸십시오. 그 차이가 불확실성입니다.
  `porous_contact`는 `frame_contact`에서 정해지므로 함께 적으면 거부합니다. 떨어져 있는 천은 틈까지 그리십시오. 공기가 통하지 않는 시트는 `bonded_sheets`에 적습니다. 진동하는 판, 폼에 기대기만 하는 판, 얹혀만 있는 천은 다루지 않습니다.

### 3D에서 움직이는 골격

`acoustics.pressure3d`도 같은 키를 받습니다. 시트는 3D의 [타공판](acoustics_perforated_plates.md)처럼 두 영역의 이름을 적습니다.

```json
"frame_mounting": {"z1": "bonded", "left": "sliding", "right": "sliding", "bottom": "sliding", "top": "sliding"},
"bonded_sheets": {"film": {"between": ["gas", "foam"], "surface_mass_density": "0.5 kg/m^2"}}
```

- 관의 옆면처럼 경계가 골격 밖까지 이어져도 됩니다. 골격 옆 부분만 붙듭니다. `sliding` 경계는 방향이 자유롭고 평평한 부분으로 이루어져야 하며, 굽은 경계는 거부합니다.
- **이때 문서는 10절점 사면체로 풀지만 꼭짓점의 값을 저장합니다.** 파일의 `acoustic_pressure`와 `frame_displacement`는 꼭짓점 사이에서 선형이라 해보다 거칩니다. 요약에도 그렇게 적습니다(`saved_fields`). 흡음 계수와 파워는 해 자체에서 구합니다.
- `porous_dissipation`의 일부인 `frame_dissipation`(W)이 그 옆에 나옵니다.
- 한도: 미지수 100,000개. 코어 하나로 **주파수마다** 약 7.5 GB와 4분입니다([크기](../galerkin/moving_frame.md#3차원)). 넘으면 `mesh.element_size`에서 그 수와 메모리, 시간을 알리고 거부합니다.

## 경고와 거절

- `W-POROUS-RANGE`: `delany_bazley_miki`의 frequency / airflow_resistivity가 0.01 m³/kg보다 낮거나 1보다 높음, 점성 길이가 열 길이보다 김, 또는 단위가 잘못된 듯한 매개변수([기준](../galerkin/porous_acoustics.md#모델이-다루지-않는-것)). 0.0065 m³/kg보다 낮으면 모델의 밀도가 물리적이지 않으므로 거절합니다(`E-DOMAIN`). 메시를 만들기 전에 문서의
  모든 주파수를 검사합니다.
- `W-POROUS-MESH`: 가장 높은 주파수에서 다공성 영역의 가장 긴 변이 **재료 안의** 파동에 비해 너무 김. 메시지가 쓸 크기를 알려 줍니다.
- `W-POROUS-FRAME`: 0이 아닌 `outward_normal_velocity`가 다공성 영역의 면을 구동함. 진동하는 벽이라면 골격이 함께 움직이고 울릴 수 있는데, 강체 골격도 무른 골격도 그러지 못합니다
  ([얼마나 중요한가](../galerkin/porous_acoustics.md#골격이-중요할-때)). 움직이지 않는 벽 위의 단단한 폼도 최대 0.5 틀릴 수 있지만 문서에 강성이 없어 **경고가 나오지 않습니다**.
  그 영역에 놓은 [`acoustic_screens`](acoustic_screens.md)의 필름도 이 경고를 냅니다.
- 확인하기: 다공성 영역은 제 `W-POROUS-RANGE`, `W-POROUS-MESH`, `W-POROUS-FRAME`에 대해 `"accept": {코드: 까닭}`을 받고, `absorption`은
  `W-ABSORPTION-PLANE-WAVE`에 대해 받습니다. 양의 `accept`와 같은 뜻입니다. 확인한 경고는 까닭과 함께 나열되고 `--strict`를 통과합니다.
- 메시를 만들기 전에 거절: 없는 영역, `narrow_ducts`에도 있는 영역, 항목 없이 다공성 재료를 둔 영역, 빠졌거나 있을 수 없는 매개변수, 기체가 아닌 `gas`, `"wall_model": "resolved"`, `acoustics.modes3d`, 구동이 없는 흡음 경계, 유일한 음원이 아닌 흡음 경계(다른 경계에 0이 아닌
  `outward_normal_velocity`나 `prescribed_acoustic_pressure`가 있음: 되돌아오는 파동에 그 소리도 섞여 값이 말없이 틀립니다). 다른 곳의 0 Pa
  `prescribed_acoustic_pressure`는 음원이 아니라 경계입니다.

## 검증

기준은 코드를 쓰기 전에 정했습니다. 모드 정합은 덕트의 파동 18개와 흡음재 구간의 파동 36개로 덕트를 풀며, 6e-4 dB까지 수렴했습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| Q1 두 예제의 `run`과 엔진 직접 호출 | 같은 바이트 | 같음 |
| Q2 흡음 덕트의 투과 손실과 모드 정합, 250 ~ 2000 Hz | 0.1 dB | 0.002 dB |
| Q3 400 mm 흡음 구간의 파수, 1000·2000 Hz: K, Im K | 5e-3, 1e-2 | 8.0e-5, 1.6e-4 |
| Q4 3D 관의 흡음 계수: 두 모델과 무른 골격 | 1e-2 | 2.2e-3 |
| Q5 공기 뒤의 층, 평면과 축대칭 | 1e-3 | 2.4e-8 |
| Q6 2D 파워 수지; 3D에서 잃은 파워와 도달한 파워의 비를 계수와 비교 | 1e-10; 1e-2 | 충족 |
| Q7 mm와 m; Pa s/m²와 kPa s/m²; 두 배의 구동 | 1e-10; 1e-12; 1e-12 | 충족 |
| Q8 모든 거절과 경고, 한계 바로 안과 바로 밖 | 정확히 | 모두 |
| Q9 저장한 파일; 이전 음향 예제 | 정확히; 같은 바이트 | 모두 |
| Q10 전체 덕트와 절반 | 1e-9 | 2.4e-13 |

- 흡음 덕트에 흔히 쓰는 단일 모드 전달 행렬은 여기서 2.23, 4.55, 10.60, 17.84 dB를 줍니다. 250 Hz에서 0.1 dB, 2000 Hz에서 1.1 dB 다릅니다.
- 코드에 넣은 오류 열 가지는 저마다 검사 하나 이상에서 걸립니다.

움직이는 골격의 기준도 코드를 쓰기 전에 정했습니다. 비교 대상은 두 변위로 따로 쓴 Biot 식이며, 측정과는 비교하지 않았습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| D1, D13 `run`과 엔진 직접 호출: 필름, 접착된 모서리와 미끄러지는 모서리 | 바이트 일치 | 일치 |
| D5, D7 맨 폼과 필름을 붙인 폼의 흡음 계수 | 1e-3 | 5.5e-7 |
| D5 폼 아래에서 진동하는 벽의 소리 | 0.02 dB | 5.3e-6 dB |
| D6 `rigid`와 `limp`를 적은 문서와 `frame`이 없는 문서 | 바이트 일치 | 일치 |
| D8 파워 수지 | 1e-10 | 충족 |
| D9 kPa, g/cm³, g/m²와 Pa, kg/m³, kg/m² | 1e-10 | 충족 |
| D10 모든 거부와 경고; 크기 제한은 변위까지 셈 | 정확히 일치 | 모두 |

코드에 일부러 넣은 오류 열세 개가 모두 검사에 걸립니다.

움직이는 골격 위의 천과 판도 코드를 쓰기 전에 기준을 정했습니다. 200, 367, 1000 Hz의 흡음률을 닫힌 해와 견주어 평면과 둥근 문서에서 문턱 1e-3에 측정 1.2e-4, 3D에서 문턱 5e-3에 측정 5.7e-7이고, 문서와 엔진 호출은 바이트까지 같으며, 거부는 모두 확인했습니다.

3D에서는 367 Hz의 단단한 폼 50 mm를 5 mm 요소로 풉니다. 문서와 그 메시 위의 엔진은 1e-12 안에서 같습니다. 맨 층과 필름의 흡음률은 문턱 5e-3에 측정 4.3e-7, 폼 아래에서 진동하는 벽의 소리는 문턱 1e-2에 측정 6.6e-7입니다.

## 한계

타공판은 [따로](acoustics_perforated_plates.md) 놓습니다. 3D의 Studio 화면(2D 경계층 화면에서는 골격이 움직이는 것까지 흡음재를 더하고 고칩니다, [작업 공간](workspace.md#2d-화면의-경계층-손실-음향)) 및 다른 형식으로 내보내기는 없습니다. macOS와 Windows에서는 확인하지 않았습니다.
