# 벽의 점성·열 손실이 있는 소리(`acoustics.thermoviscous2d`)

[English](../../../../../packages/simcase/acoustics_thermoviscous2d.md) | **한국어**

[문서 홈](../../index.md)

`acoustics.thermoviscous2d`는 `2d`나 `axisymmetric` 구성 요소를 채운 한 가지 기체에서, 벽의 마찰과 열전도가 중요한 시간 조화 소리를
계산합니다. 슬릿, 통기구, 마이크, 타공판이 그 예입니다. 주파수마다
[`galerkin.thermoviscous_acoustics`](../galerkin/thermoviscous_acoustics.md)를 한 번 실행하며, Python이나 명령줄에서 씁니다. 손실 없는 3D 소리는
[`acoustics.pressure3d`](acoustics3d.md)를 보십시오.

## 예제

| 파일 | 내용 |
|---|---|
| [`thermoviscous_slit.json`](../../../../../../examples/simcase/thermoviscous_slit.json) | 폭 0.2 mm, 길이 5 mm인 슬릿의 절반. 1 Pa로 구동하고 ρc로 닫음. 1, 3, 10 kHz의 투과 손실 |
| [`thermoviscous_resonator.json`](../../../../../../examples/simcase/thermoviscous_resonator.json) | 평면 Helmholtz 공명기의 절반, `"wall_model": "boundary_layer"`, 1–2 kHz |
| [`thermoviscous_microphone_gap.json`](../../../../../../examples/simcase/thermoviscous_microphone_gap.json) | 높이 2 µm, 반지름 100 µm인 축대칭 공기 틈. 바닥이 1 mm/s로 움직이고 가장자리는 열려 있음 |

슬릿의 물리와 메시입니다.

```json
{
  "physics": {"sound": {
    "type": "acoustics.thermoviscous2d", "ambient_temperature": "293.15 K",
    "prescribed_acoustic_pressure": {"left": "1 Pa"},
    "specific_acoustic_impedance": {"right": "413.32 Pa s/m"},
    "slip_walls": ["bottom"],
    "frequency": {"unit": "kHz", "values": [1, 3, 10]},
    "transmission": {"from": "left", "to": "right"}}},
  "mesh": {"element_size": "25 um", "controls": [
    {"select": "top", "near": "10 um", "far": "25 um", "refinement_distance": "60 um"}]}
}
```

`python -m simcase run examples/simcase/thermoviscous_slit.json`을 실행하면 투과 손실 0.363, 0.471, 0.746 dB가 나옵니다.

> **마이크 틈은 이 모델에 너무 얇습니다.** 2 µm에서는 공기의 평균 자유 행로(0.067 µm)를 무시할 수 없고 기체가 벽을 따라 미끄러집니다. 1차
> 미끄럼은 높이 h인 슬릿의 점성 유동을 1 + 6·0.067 µm/h배로 늘립니다. h = 8 µm에서 1.05배, 2 µm에서 1.2배입니다. 모델에는 미끄럼이 없으므로
> **2 µm에서 실제 감쇠는 계산값보다 약 17 % 작고**, 약 8 µm보다 얇으면 5 % 넘게 작습니다.

## 소음기: 둥근 관은 축대칭으로 그리십시오

[`thermoviscous_muffler.json`](../../../../../../examples/simcase/thermoviscous_muffler.json)은 지름 40 mm의 둥근 관이 지름 120 mm, 길이 240 mm의 방으로 열리는
소음기입니다. **구성 요소가 `axisymmetric`입니다.** x는 축에서 0인 반지름, y는 관을 따르는 방향이며, 축의 한쪽만 그립니다. 같은 윤곽을 `2d`로
그리면 넓은 판 둘 사이의 납작한 상자가 됩니다. 넓이의 비가 9가 아니라 3이어서 소리를 훨씬 덜 막습니다.

| 주파수 | `axisymmetric` | 식, m = 9 | `2d`로 그림 | 식, m = 3 |
|---:|---:|---:|---:|---:|
| 200 Hz | 11.1 dB | 11.0 dB | 3.1 dB | 3.1 dB |
| 357 Hz | 13.3 dB | 13.2 dB | 4.5 dB | 4.4 dB |
| 500 Hz | 11.7 dB | 11.5 dB | 3.7 dB | 3.4 dB |
| 714 Hz | 0.3 dB | 0.0 dB | 0.1 dB | 0.0 dB |
| 1000 Hz | 13.0 dB | 12.8 dB | 4.2 dB | 4.2 dB |

식은 넓이의 비 m에 대해 TL = 10 log₁₀(1 + ((m − 1/m)/2)² sin²(2π f L/c))입니다. 납작한 소음기도 실제로 있으므로 경고는 나지 않습니다.
`transmission`에는 `from`의 구동과 `to`의 임피던스 ρc가 필요합니다.

## 키

| `physics.<name>`의 키 | 뜻 |
|---|---|
| `frequency` | 필수. 주파수 하나 또는 1–100개의 태그 배열. 모두 0 Hz보다 크고 한 번씩만. 또는 [1/3 옥타브 대역](acoustic_bands.md) |
| `ambient_temperature` | 필수 |
| `prescribed_acoustic_pressure` | `{경계: 압력}` |
| `outward_normal_velocity` | `{경계: v_n}`, 양수는 기체에서 나가는 방향. 기체 쪽으로 움직이는 벽은 음수. 곧은 경계만. 한 이름의 평행한 면들은 각자의 법선을 따라 움직임 |
| `specific_acoustic_impedance` | `{경계: Z > 0}`. ρc는 법선 방향으로 나가는 평면파를 흡수 |
| `slip_walls` | 마찰과 열유속이 없는 경계(대칭면), 좌표축에 평행 |
| `adiabatic_walls` | 열유속이 없는 점착 벽 |
| `wall_model` | `"resolved"`(기본) 또는 `"boundary_layer"`, 아래 참조 |
| `transmission` | `{"from": 구동 경계, "to": 임피던스 경계}` |
| `porous_regions`, `absorption` | 영역에 넣는 폼이나 섬유 재료(`boundary_layer`에서만)와 경계의 흡음 계수: [다공성 흡음재](acoustics_porous_regions.md) |
| `perforated_plates` | 두 영역 사이에 놓는, 둥근 구멍이 뚫린 판(`boundary_layer`에서만): [타공판](acoustics_perforated_plates.md) |
| `acoustic_screens` | 두 영역 사이에 놓는 천, 철망, 필름(`boundary_layer`에서만): [얇은 스크린](acoustic_screens.md) |
| `frame_mounting`, `bonded_sheets` | 골격이 움직이는 흡음재의 벽과 거기 접착된 필름: [움직이는 골격](acoustics_porous_regions.md#움직이는-골격) |

- 그 밖의 바깥 경계는 모두 주변 온도의 강체 점착 벽입니다(`I-DEFAULT-BOUNDARY`).
- 기체의 재료는 `mass_density`, `speed_of_sound`, `dynamic_viscosity`, `thermal_conductivity`, `specific_heat_capacity`를 줍니다.
  `bulk_viscosity`는 선택이며 기본은 0입니다. `isobaric_expansion_coefficient`는 기체에서는 선택(1/T0), 액체에서는 필수입니다.
- 구동과 임피던스는 실수이고 위상이 같습니다. 구동은 실효값이 아니라 **최댓값**(진폭)이고(1 Pa는 최댓값 1 Pa, 음압 레벨 91 dB) 장도 그렇습니다. 파워는 시간 평균입니다. 한 경계는 조건 하나만 받으며, 두 이름이 경계의 같은 부분을 가질 수 없습니다.

## 어떤 벽 모델을 쓸까

| | `resolved` | `boundary_layer` |
|---|---|---|
| 푸는 것 | 선형화한 전체 식 | 압력, 경계층은 벽 조건 |
| 메시 | 모든 벽에서 경계층 절반 높이의 요소 | 파장과 형상이 정함 |
| 맞는 곳 | 폭에 상관없음 | 넓고 완만하게 굽은 관 |

1 kHz 공기의 경계층은 69 µm(점성)와 82 µm(열)이고 1/√f로 얇아집니다.

- **`resolved`**: `mesh.controls`(`near`, `far`, `refinement_distance`)로 벽을 세분하십시오. 메셔는 고른 모양의 삼각형을 만들므로 긴 벽에는 요소가 많이 듭니다. 메시를 만든
  뒤 풀기 전에, 벽 요소가 경계층 하나보다 높거나 벽이 구동 끝·열린 끝과 만나는 곳에서 그보다 길면 **가장 높은 주파수**를 기준으로
  `W-BOUNDARY-LAYER-MESH`를 내고 쓸 크기를 알려 줍니다. 푼 뒤에는 평균 속도나 끝 임피던스가 입력과 1 % 넘게 다른 경계도 같은 코드로 알립니다.
- **`boundary_layer`**: 가장 낮은 주파수에서 두 벽 사이나 벽의 곡률 반지름이 경계층 3개보다 작으면 거절하고, 10개보다 작으면
  `W-BOUNDARY-LAYER-RANGE`로 경고합니다. 관에서 이 조건의 감쇠 오차는 반지름이 점성층 10개일 때 5.6 %, 열층 3개일 때 약 15 %입니다
  ([범위](../galerkin/thermoviscous_acoustics.md#벽-조건의-범위)).

## 결과

`fields.npz`에는 메시, `edges`, `frequency` (F,), 복소 `acoustic_pressure`가 있습니다. `resolved`에서는 절점 값 (F, N)이고, 절점과 변 중점의
`particle_velocity` (F, N + E, 2)와 `temperature_change` (F, N + E)가 함께 있습니다. `boundary_layer`에서는 (F, N + E)입니다.
`summary.json`은 주파수마다 다음을 줍니다.

- `acoustic_input_power`, `viscous_dissipation`, `thermal_dissipation`, `impedance_absorbed_power`. 시간 평균이며 2D에서는 `_per_depth`이고, 구성 요소에
  깊이가 있으면 W 값도 줍니다. 첫 값은 어떤 메시에서도 나머지의 합과 같으므로 정확도를 확인해 주지는 않습니다.
- 구동·임피던스 경계마다 `mean_acoustic_pressure`, `mean_outward_normal_velocity`, 그리고 둘의 비인 `specific_acoustic_impedance`. 속도는 입력 키와
  같이 기체 바깥을 향합니다. 그 음수인 `specific_acoustic_impedance_into_gas`는 구동 쪽에서 기체를 들여다본 임피던스이며, 구동이 파워를 넣는 곳에서 실수부가 양수입니다.
- `transmission`이 있으면 `pressure_transfer_ratio` = p(to)/p(from), `power_transmission_coefficient`, dB 단위의 `transmission_loss`. 계수는 `to`에서 흡수한 파워를
  `from`에 도착한 평면파의 파워로 나눈 값이고, 그 평면파는 `from` 평균값의 (p − ρc v_n)/2입니다. `from`과 `to`에서 평면파를 가정합니다. **어느 끝에서든 이 가정이 깨지면
  `W-TRANSMISSION-END`로 알립니다.** 첫 차단 주파수(2D에서는 c/2를 폭으로 나눈 값)보다 높을 때, 그리고 그 바로 아래에서 다른 모양의 소리가 끝에 닿아 고르지 않은 몫이 도착한 파의 5 %를
  넘을 때입니다. 100 mm에서 50 mm로 좁아지는 덕트는 1800 Hz에서 길이와 구동에 따라 21.6, 2.4, 1.3 dB를 냈지만 모드 정합의 값은 5.9 dB입니다. 차단 주파수는 1716 Hz입니다. 값과 대역 평균은
  그대로 줍니다. 끝 가까이에 있는 장애물도 주파수와 무관하게 같은 식으로 알립니다. 10 mm 뒤에 있는 벽은 최대 1.7 dB를 줄였습니다. 음압을 정한 끝은 그곳의 속도로 판단하며, 모서리에서 마찰층 열 개만큼은
  뺍니다. 굽은 끝이나, 좁은 틈처럼 그 층 안에 놓인 끝은 판단하지 않습니다. 이 투과 손실은
  `to`가 Z = ρc일 때만 보통의 투과 손실입니다. 그렇지 않으면 그 끝이 반사하므로 `W-TRANSMISSION-END`로 알립니다.
  계수가 1보다 클 때도 같은 코드로 알립니다. 다른 구동이 `to`에 파워를 넣거나 `from`에 평면파가 들어오지 않는다는 뜻입니다.
- 경계층 두께, 그리고 `resolved`에서는 벽마다 두 가지 해상도 비.

`engine_warnings`에는 엔진의 모든 경고가 주파수와 함께 있습니다. 형식은 `acoustics.thermoviscous2d-result-v1`이고 레이아웃은
`acoustics-thermoviscous2d-p2p2p1-v1`과 `acoustics-boundary-layer2d-p2-v1`입니다. 세 꼭짓점이 모두 점착 또는 구동 변에 있는 삼각형은 먼저 무게중심에서
나눕니다(`split_corner_triangles`). 저장한 메시는 나눈 뒤의 메시입니다.

## 거절

메시 전: 구동이 없음, 두 키에 있는 경계나 모르는 경계나 축, 양수가 아니거나 되풀이되거나 100개를 넘는 주파수, Z ≤ 0, 없거나 양수가 아닌 기체 물성, 두 가지 기체,
구동이나 임피던스가 없는 `transmission` 끝, `pml`, `mode_count`, `narrow_ducts`, `element_order`, `prescribed_velocity`, 그림, `single`이 아닌 study. 메시 후: 기울어진
미끄럼 벽, 굽은 속도 경계, 한 변을 함께 가진 두 이름(둘 다 밝힘), `boundary_layer`에 너무 좁은 관, 300,000개를 넘는 복소 미지수.

## 검증

기준은 이 유형을 쓰기 전에 정했습니다. 비교 대상은 슬릿의 정확한 모드, 전송선, 닫힌 꼴의 해이며 모두 풀이기와 별도입니다.

| 확인 | 문턱값 | 측정값 |
|---|---|---|
| D1 모든 예제에서 `run`과 직접 부른 엔진 | 바이트 일치 | 일치 |
| D2 전송선과 비교한 슬릿 입력 임피던스 | 2e-2 | 1.3e-3 |
| D2b 두 길이에서 얻은 슬릿 파수, 1, 3, 10 kHz: K, Im K | 5e-3, 1e-2 | 1.5e-4, 4.5e-4 |
| D3 슬릿의 점성 손실과 열 손실 각각 | 3e-2 | 1.8e-2 |
| D4 눌린 틈의 평균 압력, 1, 10, 100 kHz | 1e-2 | 2.2e-3 |
| D5 공명기, `resolved`와 비교한 `boundary_layer`: 공명, Q | 1 %, 10 % | 0.09 %, 1.5 % |
| D7 파워 등식 | 1e-10 | 8.6e-12 |
| D8 무손실 관의 투과: 계수 − 1 | 1e-3 | 1.6e-5 |
| D8 같은 관에서 Z = 2ρc: 계수와 8/9의 차이 | 1e-3 | 1.2e-5 |
| D9 같은 슬릿을 µm로, 구동을 두 배로 | 1e-10; 1e-12 | 0; 0 |
| D10–D12 경고, 거절, 저장 파일 | 정확히 | 모두 |

- D2와 D3에는 전송선에 없는 슬릿 끝의 영향이 남아 있습니다. 임피던스 끝의 고른 속도가 점성 손실을 더합니다. D2b는 두 길이를 끝 임피던스 두 가지씩으로 풀어 비교하므로 끝의 영향이 지워집니다.
- 등록한 오류 여덟 가지를 코드에 넣으면 저마다 확인 하나 이상에서 걸립니다. 속도의 부호를 뒤집은 오류는 D4에서 걸리고 D2에서는 걸리지 않습니다. D2의 예제에는 속도 구동이 없기
  때문입니다.
- `tests/simcase/test_acoustics_thermoviscous2d.py`는 D2b를 두 주파수에서, D5를 더 성긴 벽 메시로 세 주파수에서 실행합니다. 등록한 그대로의 실행은
  `studies/thermoviscous_acoustics_judgement.py`의 `document_slit`과 `document_resonator`입니다.

## 한계

정지한 기체 한 가지, 선형 소리, 미끄럼 없는 강체 벽만 다룹니다. 3D, 경계층을 풀어 내는 모델의 Studio(Studio의 2D 화면은 경계층 모델을 실행합니다, [작업 공간](workspace.md#2d-화면의-경계층-손실-음향)), 복소 구동, 완전 정합층, 다른 형식으로 내보내기는 없습니다. macOS와 Windows에서는 확인하지
않았습니다.
