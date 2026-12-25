# 무한 유체 속에서 진동하는 고체와 그 소리(`mechanics.vibroacoustic_exterior3d`)

[English](../../../../../packages/simcase/mechanics_vibroacoustic_exterior3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.vibroacoustic_exterior3d`는 공기나 물속에 있는 고체 `3d` 부품 하나의 조화 진동과 방사음을 양방향으로 연성해
구합니다. **고체만** 그리고 메시로 나누며, 유체는 재료 이름으로 적습니다. 풀이와 방법은
[`galerkin.vibroacoustics3d_exterior`](../galerkin/vibroacoustics3d_exterior.md)에 있습니다. 닫힌 영역 안의 유체에는
[`mechanics.vibroacoustic3d`](mechanics_vibroacoustic3d.md)를 쓰십시오. Studio는 이 형식을 열지 않습니다.

예제 [`examples/simcase/vibrating_block_in_water.json`](../../../../../../examples/simcase/vibrating_block_in_water.json)은 물속에
떠 있는 1 × 0.8 × 0.3 m 고분자 블록의 아랫면을 50 Hz와 100 Hz에서 100 Pa로 미는 문제입니다:

```json
{
  "openphysics": "0.3",
  "name": "Polymer block driven in water, vibration and radiated sound",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 800, "zmin": 0, "zmax": 300},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "block", "thickness": 300, "material": "polymer"}]}]}}},
  "materials": {"polymer": {"youngs_modulus": "3 GPa", "poisson_ratio": 0.35, "mass_density": "1200 kg/m^3"},
                "water": {"speed_of_sound": "1500 m/s", "mass_density": "1000 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.vibroacoustic_exterior3d",
                           "surrounding_material": "water",
                           "gauge_pressure": {"z0": "100 Pa"},
                           "frequency": {"unit": "Hz", "values": [50, 100]},
                           "observation_points": {"above": ["0.5 m", "0.4 m", "3 m"]}}},
  "mesh": {"element_size": "250 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/vibrating_block_in_water.json"))
result.radiated_power               # (2,) W: 2.14e-6, 8.55e-6
result.sound_power_level            # (2,) dB, 1 pW 기준: 63.3, 69.3
result.displacement                 # (2, N, 3) 복소수, m, exp(-i omega t)
result.acoustic_pressure            # (2, 젖은 절점) 복소수, Pa, 표면
result.observation_point_pressure   # (2, 1) 복소수, Pa, 블록 위 3 m
```

## 키

지지, 하중, 주파수, 감쇠는 [`mechanics.harmonic3d`](mechanics_harmonic3d.md#키)와 같습니다. 다만 주파수는 0 Hz보다 커야 하고, 지지는
없어도 됩니다. 떠 있는 물체는 관성이 붙듭니다.

| 키 | 뜻 |
|---|---|
| `physics.<name>.surrounding_material` | 필수: 고체를 둘러싼 유체의 재료. `speed_of_sound`와 `mass_density`를 주고, 어느 영역에도 쓰지 않습니다 |
| `physics.<name>.element_order` | 2(기본: 10절점 사면체) 또는 1. 고체가 굽는 곳에서 1차 사면체는 지나치게 뻣뻣합니다 |
| `physics.<name>.fluid_loading` | `true`(기본) 또는 `false`: 방사한 소리가 고체를 되밀지 않습니다. 공기 속의 무거운 고체에는 알맞고 물속에서는 틀립니다 |
| `physics.<name>.incident_plane_wave` | `{"direction": [x, y, z], "acoustic_pressure": "1 Pa"}`: `direction`으로 나아가며 들어오는 음파. 좌표 원점에서 위상이 0입니다 |
| `physics.<name>.observation_points` | `{이름: [x, y, z]}`, 유체 안의 점 1,000개까지 |
| `physics.<name>.response_points` | `{이름: [x, y, z]}`, 움직임을 읽을 고체의 절점. 규칙과 `response_points.csv`는 [`mechanics.harmonic3d`](mechanics_harmonic3d.md#응답-점)의 것과 같습니다 |
| `physics.<name>.accept` | `{"<W-코드>": "<까닭>"}`으로 아래 표의 경고를 확인합니다 |

하중이나 입사파가 있어야 합니다. 모든 영역은 고체이고, 닫힌 공동의 벽은 진공에 닿습니다. 고체 안, 표면, 공동 안의 점은 풀이 전에
거부합니다. 변위 미지수가 100,000개(2차는 76,000개)를 넘는 메시와 4 GiB를 넘는 유체 행렬(젖은 절점 약 9,000개)도 거부합니다.

## 경고

풀이기의 경고는 모두 그 문장 그대로 실행의 진단이 되어 `summary.json`과 명령줄에 나옵니다. 명령줄의 `--strict`는 3으로 끝납니다.

| 코드 | 위치 | 언제 |
|---|---|---|
| `W-SOLID-WAVELENGTH-MESH` | `mesh.element_size` | 요소가 고체 전단 파장의 6분의 1(1차) 또는 3분의 1(2차)보다 깁니다 |
| `W-FLUID-WAVELENGTH-MESH` | `mesh.element_size` | 표면 요소가 소리 파장의 6분의 1보다 깁니다 |
| `W-NARROW-GAP-MESH` | `mesh.element_size` | 그곳 요소에 비해 부분이 얇거나 두 물체가 가깝습니다 |
| `W-WET-SURFACE-MESH` | `mesh.element_size` | 표면이 유체의 힘을 구하기에 너무 거칠거나, 표면의 대부분이 요소가 한 줄뿐인 면입니다 |
| `W-RESPONSE-MESH` | `mesh.element_size` | [같은 메시에서 한 어림](../galerkin/vibroacoustics3d_exterior.md#응답을-옮기는-메시)으로, 더 고운 메시가 최대 변위나 방사 파워를 3 % 넘게 바꿉니다. 두 값과 가까운 공진은 메시지에 있습니다 |
| `W-SLOW-COUPLING` | `physics.<name>.frequency` | 반복이 100회를 넘었습니다. 까닭과 할 일은 메시지에 있습니다 |
| `W-POINT-NEAR-SURFACE` | `physics.<name>.observation_points` | 점이 그곳 요소의 길이보다 표면에 더 가깝습니다 |
| `W-EXTERIOR-ACOUSTICS` | `physics.<name>` | 풀이기의 그 밖의 경고 |

**경고가 없다고 메시가 충분한 것은 아닙니다.** `W-RESPONSE-MESH`는 무작위 문서의 틀린 답 64건 중 3건을 놓쳤고, 그중 둘은 제 오차를
숨기는 `element_order` 1입니다. 값을 쓰기 전에 `element_size`를 반으로 줄여 견주십시오.

## 결과

결과 형식은 `mechanics.vibroacoustic_exterior3d-result-v1`입니다. `fields.npz`에는 메시 절점(2차는 변의 절점 포함), `displacement`,
`wet_node_ids`, `wet_triangles`, 젖은 절점의 전체 음압 `acoustic_pressure`, 파워, 관측점의 음압이 있습니다. `summary.json`에는
주파수마다 다음이 있습니다:

| 키 | 뜻 |
|---|---|
| `maximum_displacement_amplitude`, `maximum_surface_pressure_amplitude` | 절점에서 가장 큰 값 |
| `input_power`, `dissipated_power`, `radiated_power` | 하중이 넣은 것, 감쇠로 잃은 것, 유체에 준 것(입사파가 고체를 움직이면 음수) |
| `sound_power_level` | 1 pW 기준 dB. 방사 파워가 양수가 아니면 null |
| `power_balance` | (넣은 것 − 잃은 것 − 방사한 것)을 각 크기의 합으로 나눈 값 |
| `dissipation_correction`, `iteration_count`, `relative_residual` | [풀이기](../galerkin/vibroacoustics3d_exterior.md#계약)와 같음 |
| `observation_points` | 점마다의 복소 음압 |

`simcase.solve_vibroacoustic_exterior3d(doc, mesh)`는 있는 메시나 되읽은 메시에서 풀고,
`simcase.check_vibroacoustic_exterior3d`는 유체의 메모리를 빼고 `run`이 풀이 전에 거부하는 것을 거부합니다.

## 검증

`tests/simcase/test_vibroacoustic_exterior3d.py`에 코드보다 먼저 정한 검사가 있습니다. 문서에서 풀이기까지의 길을 보는 검사이고, 물리는
[따로](../galerkin/vibroacoustics3d_exterior.md#검증) 검증합니다.

| 검사 | 문턱 | 측정 |
|---|---|---|
| 시험에 적은 인수로 부른 풀이기와 실행의 비교, 1차와 2차, 모든 키; 되읽은 메시에서도 | 같은 배열 | 같음 |
| 하중 2배; 물체를 m과 mm로 | 1e-10; 1e-9 | 0; 0 |
| 1e-9 kg/m³인 유체, `mechanics.harmonic3d`와 비교 | 1e-6 | 5.4e-11 |
| 예제의 파워 균형 | 1e-8 | 2.3e-12 |
| 풀이기의 모든 경고가, 모르는 경고도, 진단이 됨 | 모두 | 모두; 가까운 두 물체와 모르는 경고는 대역이 냄 |
| 고무 블록(1e7 Pa, 300 Hz)이 전단 파장을 말함 | 경고함 | 경고함: 0.185 m |
| 예제: 경고 없음; 요소 크기를 반으로 | 변위 ≤ 5 %, 파워 ≤ 2 % | 1.3 %, 0.2 % |
| 풀이 전에 그 키에서 거부 | 모두 | 16개 모두; 유체의 메모리는 풀이를 시작할 때 |
| 점의 음압; 저장한 파일을 되읽음 | 같음 | 같음 |

## 한계

- 하중은 모두 같은 위상이고, 감쇠는 물체 전체에 α 하나와 β 하나입니다. 공동 안의 유체, 연성 고유 모드, 지향성은 없습니다.
- 고체 없이 표면 속도만 주는 문서는 없습니다. [`galerkin.acoustics3d_boundary`](../galerkin/acoustics3d_boundary.md)를 부르십시오.
- 화면 없이만 돌고, 다른 형식으로 내보내지 않습니다.
