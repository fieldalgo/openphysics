# 음향 문서의 타공판(`perforated_plates`)

[English](../../../../../packages/simcase/acoustics_perforated_plates.md) | **한국어**

[문서 홈](../../index.md)

[`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md)(평면과 축대칭, `"wall_model": "boundary_layer"`)의 `perforated_plates`는 둥근 구멍이 뚫린 강체 판을 기체 안이나 [다공성 흡음재](acoustics_porous_regions.md) 위에 놓습니다. [`acoustics.pressure3d`](acoustics3d.md)도 [받습니다](#3차원).
구멍은 메시에 그리지 않습니다. 판을 지날 때 압력이 임피던스와 속도의 곱만큼 달라집니다. 임피던스의 식과 출처, 다루지 않는 것은 [엔진 문서](../galerkin/perforated_plates.md)에 있습니다.

## 예제

| 파일 | 내용 |
|---|---|
| [`perforated_absorber.json`](../../../../../../examples/simcase/perforated_absorber.json) | 강체 벽 50 mm 앞에 놓은 0.3 mm 구멍의 판; 250 ~ 1500 Hz 흡음 계수 |
| [`perforated_lined_duct.json`](../../../../../../examples/simcase/perforated_lined_duct.json) | `porous_lined_duct.json`의 소음기에 폼과 맞닿은 타공판을 덧댄 것; 250 ~ 2000 Hz 투과 손실 |

| [`perforated_tube_3d.json`](../../../../../../examples/simcase/perforated_tube_3d.json) | 첫 예제의 판을 정사각 단면의 3D 관에 놓은 것 |

첫 예제에서 중요한 부분입니다.

```json
{
  "geometry": {"components": {"tube": {
    "features": [{"name": "cavity", "type": "rect", "x": 50, "y": 0, "w": 50, "h": 20, "material": "air"}],
    "selections": {"plate": {"boundary": {"between": ["cavity", "background"]}}}}}},
  "physics": {"sound": {
    "perforated_plates": {"plate": {"hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.01,
                                    "hole_ends": "computed_sharp_edges"}}}}
}
```

판 뒤의 기체를 따로 그려야 두 영역 사이의 경계 선택으로 판을 부를 수 있습니다. `python -m simcase run examples/simcase/perforated_absorber.json`을 실행하면 흡음 계수 0.225, 0.775, 0.993, 0.822, 0.467이 나옵니다. 소음기의 투과 손실은
2.32, 4.98, 12.21, 26.01 dB이고, 타공판이 없으면 2.15, 4.37, 10.40, 18.90 dB입니다.

## 키

| `perforated_plates.<선택>`의 키 | 뜻 |
|---|---|
| `hole_diameter`, `plate_thickness` | 필수: 구멍 지름과 판 두께 |
| `open_area_ratio` 또는 `hole_spacing`과 `hole_pattern` | 둘 중 하나. 간격 b는 구멍 중심 사이의 거리입니다. 개구율은 `square`에서 πd²/(4b²), `triangular`에서 πd²/(2√3 b²)로 15 % 더 큽니다. 배열에는 기본값이 없습니다 |
| `hole_ends` | 필수: `computed_sharp_edges`, 또는 `given_factors`와 `end_resistance_factor`, 알면 `end_mass_factor`. 구멍 끝의 마찰과 질량입니다([설명](../galerkin/perforated_plates.md#구멍-끝의-마찰)) |
| `porous_contact` | `true` 또는 `false`. `porous_regions`의 영역에 놓은 판에는 필수이고, 다른 곳에서는 거부합니다 |
| `frame_contact` | `bonded` 또는 `gap`. 그 영역의 [골격이 움직이면](acoustics_porous_regions.md#움직이는-골격) 대신 필요합니다 |

- `computed_sharp_edges`는 깨끗하고 날카로운 모서리용이며 측정과 비교하지 않았습니다. 둥글거나 거스러미가 있거나 칠한 모서리에는 그런 판에서 잰 값을 주십시오.
- **`porous_contact`**의 영향은 큽니다. 맞닿은 흡음재는 판의 저항을 몇 배로 만들 수 있습니다([크기](../galerkin/perforated_plates.md#판-옆의-흡음재)). `false`는 그림에 없는, 구멍 지름쯤 또는 그보다 넓은 틈이 있다는 뜻입니다.
- 구멍에는 문서의 기체가 있습니다. 판의 수에는 제한이 없고, 판은 기체 안에서 끝나거나 서로 만나거나 기울어져도 됩니다.

## 3차원

[`acoustics.pressure3d`](acoustics3d.md)의 항목은 같은 키에 필수 키가 하나 더 있습니다.

```json
"perforated_plates": {"plate": {"between": ["air", "air_behind"], "hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm",
                                "open_area_ratio": 0.01, "hole_ends": "computed_sharp_edges"}}
```

- **`between`은 두 영역의 이름**이고, 두 영역이 맞닿은 면 전체가 판입니다. 항목의 이름은 자유롭습니다. 일부에만 판을 놓으려면 그 부분을 따로 영역으로 나누십시오.
- `layers`로 쌓은 층에서는 **재료**가 곧 영역입니다. 양쪽이 같은 기체이면 같은 값을 두 이름(`air`, `air_behind`)으로 적고 한 층에 둘째 이름을 주십시오.
- 구멍에는 판 옆의 기체가 있고, 흡음재 옆이면 그 기공의 기체입니다. 양쪽이 같아야 하며 `dynamic_viscosity`가 필요합니다.
- **판이 벽까지 닿게 하십시오.** 이 문서는 선형 요소로 풀고, 선형 요소는 판이 기체 안에서 끝나는 곳에서 부정확합니다. 그럴 때 `W-PERFORATED-PLATE-RIM`이 나옵니다. `layers`로 쌓은 층에서는 판이 항상 벽까지 닿습니다.
- `narrow_ducts`의 영역과 `acoustics.modes3d`는 판을 받지 않습니다.

`python -m simcase run examples/simcase/perforated_tube_3d.json`을 실행하면 평면 예제와 같은 흡음 계수 0.225, 0.774, 0.993, 0.822, 0.467이 나옵니다.

## 큰 소리

이 모델은 선형입니다. 구멍 안의 속도가 어느 값을 넘으면 제트가 생기고 저항이 소리 크기에 따라 늘어납니다. 늘어나는 저항이 **선형 저항의 10 %**를 넘는다고 추정되면 `W-PERFORATED-PLATE-LEVEL`이 나옵니다. **10 %는 이 패키지가 정한 값**이며 표준값이 아닙니다.
추정에는 Temiz 등(2016)이 폭 0.3 ~ 1.6 mm의 날카로운 구멍에서 잰 118개 점에 맞춘 식을 씁니다.

구멍의 추가 저항 = ρu/(2C²)/(1 + 2 Sr [1 + 0.06 e^(3.74/x)]), Sr = ωd/u, x = d√(ωρ/4η), C = 0.7

u는 구멍 단면에서 평균한 속도의 첨두값입니다. 한계는 판과 주파수에 따라 다르며, 흔한 판에서 250 ~ 2000 Hz일 때 0.65 ~ 3.5 m/s입니다.

- 요약은 경고가 없어도 **항상** 판과 주파수마다 구멍 안의 최대 속도와 한계(`hole_particle_velocity`, `hole_particle_velocity_limit`)를 줍니다. 둘 다 첨두값입니다.
- **풀이는 구동에 비례합니다.** 1 Pa로 구동한 결과는 더 큰 소리에 대해 아무것도 말하지 않습니다. 속도에 실제 압력과 1 Pa의 비를 곱해 한계와 비교하십시오.
- 결과를 소리 크기에 맞춰 고치지는 않습니다. 측정은 x = 8까지이고, 판이 그 밖이면 경고문이 알립니다. 둥근 모서리는 제트가 약하므로 경고가 일찍 나옵니다.

## 결과

- 주파수와 판마다 풀이에 쓴 복소 임피던스 `interior_transfer_impedance`(흡음재의 몫 포함), 판에서 잃는 파워 `interior_impedance_dissipation_per_depth`(W/m) 또는 `interior_impedance_dissipation`(W, 축대칭과 3D), 두 속도가 나옵니다. 출력하는 파워 수지에도 판의 몫이 있습니다.
- 요약의 `perforated_plates`는 판마다 입력과 개구율, 간격을 적습니다. 배열을 주지 않았으면 정사각 배열의 간격입니다.
- 저장한 메시는 판을 따라 갈라져 있습니다. 판 위의 절점은 면마다 하나씩 두 번 있고 각자의 압력을 가집니다. Studio의 3D 화면은 이런 문서를 계산하지만 판을 고치는 칸은 없습니다. 점 값과 단면은 그 자리의 면을 읽고, 겉면 그림은 판과 그 옆 삼각형 하나 폭에서 한쪽 면의 압력만 보입니다.

## 경고와 거부

- `W-PERFORATED-PLATE-RANGE`: `computed_sharp_edges`에서 x가 0.3 ~ 30 밖, 개구율이 0.01 ~ 0.04 밖, 판이 구멍 지름의 절반보다 얇을 때; `end_mass_factor` 없이 구멍이 좁거나(x < 10) 개구율이 0.08보다 클 때;
  구멍이 0.7 µm보다 좁을 때; 가장 높은 주파수에서 판이 구멍 속 파장의 10분의 1보다 두껍거나 구멍 간격이 파장의 10분의 1보다 넓을 때; 구멍이 맞닿은 흡음재의 점성 특성 길이의 네 배보다 좁을 때; 판의 폭이 구멍 간격의 세 배보다 좁을 때.
- `W-PERFORATED-PLATE-LEVEL`: 위를 보십시오.
- `W-PERFORATED-PLATE-RIM`(3D): 판의 가장자리 일부가 기체 안에서 끝납니다. 그 자리에서 다른 판과 만나면 세지 않습니다.
- 판에 `"accept": {코드: 이유}`를 주면 이 경고들을 확인한 것으로 표시하며, `--strict`도 통과합니다.
- 메시를 만들기 전에 거부: **`computed_sharp_edges`에서 0.08을 넘는 개구율**(확인한 최댓값이며, 더 크면 `given_factors`를 쓰십시오); 서로 닿는 구멍; 개구율을 두 방법으로 주거나 주지 않은 경우; `computed_sharp_edges`와 함께 준 계수; 바깥 경계의 이름(`specific_acoustic_impedance`를
  쓰십시오); 벽이나 빈 곳에 걸친 선택; 한 자리에 놓은 두 판; 빠진 `porous_contact`, 흡음재가 판을 따라 달라지는데 `true`인 경우; `"wall_model": "resolved"`; 3D에서는 빠진 `between`, 같은 영역을 두 번 적은 것, 양쪽의 다른 기체, 같은 두 영역 사이의 두 판, 그리고 메시를 만든 뒤
  맞닿은 면이 없는 두 영역.

## 검증

기준은 코드를 쓰기 전에 정했습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| T1 `run`과 엔진 직접 호출, 두 예제 | 바이트 일치 | 일치 |
| T2 공동 앞에 놓은 판의 흡음 계수와 구멍 안 속도, 닫힌 식과 비교 | 1e-3 | 2.1e-6 |
| T3 타공판을 덧댄 덕트의 투과 손실, 모드 정합과 비교; 맞닿은 경우와 틈이 있는 경우 | 0.1 dB | 0.0015 dB |
| T4 간격과 개구율, 두 배열; m와 mm | 1e-12; 1e-10 | 충족 |
| T5 한계를 따로 쓴 식에 넣으면 10 % | 1e-10 | 충족 |
| T6 한계 바로 아래와 위의 경고; 속도가 구동에 비례 | 정확히 일치; 1e-12 | 충족 |
| T7 두 예제의 파워 수지 | 1e-10 | 충족 |
| T8 둥근 관을 막은 판, 닫힌 식과 비교 | 1e-3 | 충족 |
| T9 모든 거부와 경고, 한계 바로 안과 밖 | 정확히 일치 | 모두 |
| T10 저장 파일과 판의 양면; 이전 음향 예제 | 정확히 일치; 바이트 일치 | 모두 |

코드에 일부러 넣은 오류 열 개가 모두 검사에 걸립니다.

3D 기준도 코드를 쓰기 전에 정했습니다.

| 검사 | 기준 | 측정값 |
|---|---|---|
| D1 `run`과 엔진 직접 호출, 기체 안과 폼 위: 압력, 임피던스, 손실 | 바이트 일치 | 일치 |
| D2 예제의 흡음 계수와 닫힌 식, 3 mm 요소; 6 mm 오차와 3 mm 오차의 비 | 1e-2; 3 이상 | 2.5e-4; 3.5 |
| D3 평면 문서에 놓은 같은 판의 임피던스, 폼이 어느 쪽에 있든, `porous_contact` 참과 거짓 | 1e-12 | 충족 |
| D9 다른 단위, 개구율 대신 간격 | 1e-10 | 충족 |
| D10 모든 거부와 경고, 한계 바로 안과 밖; 크기 제한은 두 번 있는 절점까지 셈 | 정확히 일치 | 모두 |
| D11 저장 파일과 판의 양면; 이전 3D 음향 예제 | 정확히 일치; 바이트 일치 | 모두 |
| D12 기체 안에서 끝나는 판은 경고, 벽까지 닿거나 다른 판과 만나면 경고 없음 | 정확히 일치 | 예 |

3D 코드에 일부러 넣은 오류 열두 개가 모두 검사에 걸립니다. meshloom 경로에서는 판을 풀어 보지 않았습니다.

## 한계

둥근 구멍, 강체 판, 정지한 기체만 다루며 판을 따라 흐르는 유동과 소리 크기에 따른 저항은 없습니다. Studio에서는 2D 경계층 화면에서 판을 더하고 고칩니다([작업 공간](workspace.md#2d-화면의-경계층-손실-음향)). 3D의 판을 위한 화면은 없습니다. 천이나 필름은 [스크린](acoustic_screens.md)으로 놓습니다. 측정과 비교하지 않았습니다. macOS와 Windows에서는 확인하지 않았습니다.

## 출처

M. A. Temiz, J. Tournadre, I. Lopez Arteaga, A. Hirschberg, *J. Sound Vib.* **366**, 418 (2016), 식 2, 12, 13, 15a. 저자 판(KU Leuven 저장소)을 읽었습니다.
