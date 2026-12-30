# 3D 유체의 음압과 음향 모드(`acoustics.pressure3d`, `acoustics.modes3d`)

[English](../../../../../packages/simcase/acoustics3d.md) | **한국어**

[문서 홈](../../index.md)

종류 `acoustics3d`는 영역이 모두 유체인, 버전 1 형상 블록의 `3d` 구성 요소 하나에서 선형 음향을 풉니다. 형식은
둘입니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

- `acoustics.pressure3d`: 하나 이상의 주파수에서 구동한 정상 복소 음압 진폭(시간 의존 exp(−iωt)).
  [`galerkin.acoustics3d.solve_acoustic_pressure_3d`](../galerkin/acoustics3d.md)를 주파수마다 한 번 부릅니다.
- `acoustics.modes3d`: 공동의 가장 낮은 고유 주파수와 그 압력 모드. `galerkin.acoustics3d.solve_acoustic_modes_3d`를
  부릅니다.

둘 다 선형(P1) 사면체에서 풀고([움직이는 골격](acoustics_porous_regions.md#3d에서-움직이는-골격)이 있는 문서만 10절점 사면체), 다른 3D 형식과 형상·메시 경로·경계 이름을 함께 씁니다. 유체 옆에서 진동하는 고체는
[`mechanics.vibroacoustic3d`](mechanics_vibroacoustic3d.md)입니다. Studio의
[3D 모델](studio_3d.md#전자기와-음향-종류)은 둘 다 만들어 실행합니다.

예제 [`examples/simcase/acoustic_duct.json`](../../../../../../examples/simcase/acoustic_duct.json)은
200 × 150 × 1000 mm 공기 관입니다. z0 끝이 1 mm/s로 진동하고, z1 끝은 평면파를 흡수하는 임피던스 ρc =
411.6 Pa s/m로 닫혀 있으며, 옆벽은 강체입니다.

```json
{
  "openphysics": "0.3",
  "name": "Air duct with a vibrating end and an anechoic end, acoustic pressure",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 150, "zmin": 0, "zmax": 1000},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "air", "thickness": 1000, "material": "air"}]}]}}},
  "materials": {"air": {"speed_of_sound": "343 m/s", "mass_density": "1.2 kg/m^3"}},
  "physics": {"response": {"type": "acoustics.pressure3d",
                           "outward_normal_velocity": {"z0": "1 mm/s"},
                           "specific_acoustic_impedance": {"z1": "411.6 Pa s/m"},
                           "frequency": {"unit": "Hz", "values": [200, 343]}}},
  "mesh": {"element_size": "50 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

[`examples/simcase/acoustic_box_modes.json`](../../../../../../examples/simcase/acoustic_box_modes.json)은
벽이 모두 강체인 500 × 400 × 300 mm 공기 상자의 가장 낮은 모드 일곱 개를 묻습니다(`"type": "acoustics.modes3d"`,
`"mode_count": 7`).

```python
from simcase import Document, run
duct = run(Document.load("examples/simcase/acoustic_duct.json"))
duct.acoustic_pressure            # (2, N) 복소, Pa
duct.maximum_pressure_amplitude   # (2,) Pa, 진행파이므로 약 rho c v = 0.41 Pa
box = run(Document.load("examples/simcase/acoustic_box_modes.json"))
box.frequency                     # (7,) Hz: 50 mm 요소에서 약 0, 343, 429, 549, 572, 667, 686
box.acoustic_pressure             # (7, N) 실수 모드, 각각 가장 큰 |p|가 1 Pa이 되게 비례 조정
```

## 예제: 스피커 상자

- **닫힌 상자.** `acoustic_box_modes.json`의 `domain`과 층의 `thickness`에 상자 안쪽 치수를 넣습니다. 0 Hz에 가까운 첫 모드는
  닫힌 공기라면 늘 있는 균일한 압력입니다. 그다음은 f = (c/2) √((l/a)² + (m/b)² + (n/d)²)을 따릅니다. 300 × 200 × 400 mm
  상자는 25 mm 요소에서 429.4와 572.5 Hz이고, 식은 428.8과 571.7 Hz입니다.
- **포트가 있는 상자(베이스 리플렉스).** 빈 배경 위에 상자와 포트를 공기 `box` 피처 둘로 쓰고, 포트의 바깥 끝을
  `"prescribed_acoustic_pressure": {"z1": "0 Pa"}`로 압력 0에 둡니다. 이 형상에는 `pip install "openphysics[cad]"`로 설치하는 3D 메셔 `meshloom`이
  필요합니다. 같은 상자에 50 × 50 × 100 mm 포트를 달면 20 mm 요소에서 51.0 Hz입니다. 포트 길이에 안쪽 끝 보정으로 등가 반지름의
  0.85배를 더한 길이를 L'로 두면 헬름홀츠 식 f = (c/2π) √(A / (V L'))은 50.0 Hz입니다. 압력 0 조건에는 포트 밖에서 함께 움직이는
  공기가 빠져 있어 실제 상자는 더 낮게 울립니다. 그 몫으로 포트를 등가 반지름의 약 0.6–0.85배 더 길게 하세요.

벽은 단단하고 구동부와 감쇠가 없습니다. 여기서 나오는 것은 주파수이지 소리 크기가 아닙니다.

## 재료와 키

메시된 모든 영역의 재료는 `mass_density`와 `speed_of_sound`를 줍니다(하나가 없으면 `E-PROPERTY-MISSING`).
`youngs_modulus`나 `poisson_ratio`를 주는 재료는 고체이므로 `materials.<m>`에서 거부합니다.

| 키 | 형식 | 뜻 |
|---|---|---|
| `physics.<name>.prescribed_acoustic_pressure` | 둘 다 | `{경계: 압력}`; 모드 형식은 0 Pa만 받음(압력 해제 면) |
| `physics.<name>.outward_normal_velocity` | 압력 | `{경계: v_n}`, 유체를 떠나는 쪽이 양수 |
| `physics.<name>.specific_acoustic_impedance` | 압력 | `{경계: Z > 0}`, Z = p / v_n; Z = ρc는 법선을 따라 나가는 파를 흡수 |
| `physics.<name>.frequency` | 압력 | 필수: 주파수 하나 또는 1–100개의 태그 배열, 각각 0 Hz 초과이고 한 번씩; 또는 [1/3 옥타브 대역](acoustic_bands.md) |
| `physics.<name>.mode_count` | 모드 | 필수: 1–100, 자유 절점 수보다 적게 |
| `physics.<name>.accept` | 둘 다 | `{"W-WAVELENGTH-MESH": "이유"}`: [파동에 비해 큰 셀](../galerkin/wave_cells.md)의 경고를 인정함. `W-ABSORBING-GUIDE`는 [파를 돌려보내는 임피던스 ρc의 끝](../galerkin/wave_cells.md#덕트-끝의-임피던스-ρc)의 경고 |
| `mesh.element_size` | 둘 다 | 필수 |

조건이 없는 바깥 면은 모두 강체(v_n = 0)입니다. 값은 실수이고 경계 이름마다 상수입니다. 경계 하나에는 조건
하나이고, 메시 면을 함께 갖는 두 이름이 둘 다 조건을 가지면 거부합니다. 압력 문서에는 구동이 있어야 합니다: 0이
아닌 속도나 지정 압력(없으면 `physics.<name>`에서 `E-KEY-MISSING`). 모드 형식은 `frequency`,
`outward_normal_velocity`, `specific_acoustic_impedance`를, 압력 형식은 `mode_count`를 이름으로 거부합니다. 둘 다
고체 키(`supports`, `traction`, `gauge_pressure`, `body_force_density`, `prescribed_displacement`, `force`,
`gravitational_acceleration`), 항목에 적은 재료 키, `plane`, `pml`, `element_order`를 거부합니다.

## 다공성 흡음재

`physics.<name>.porous_regions`는 영역을 폼이나 섬유 재료로 채우고, `physics.<name>.absorption`은 구동 경계의 흡음 계수를 구합니다(압력 유형에서만). [다공성 흡음재](acoustics_porous_regions.md)를 보십시오.

## 타공판과 스크린

`physics.<name>.perforated_plates`는 두 영역 사이의 기체 안이나 흡음재 위에 타공판 또는 미세 타공판을 놓습니다(pressure 유형만): [타공판](acoustics_perforated_plates.md#3차원). `physics.<name>.acoustic_screens`는 천, 철망, 필름을 같은 방법으로 놓습니다: [얇은 스크린](acoustic_screens.md).

## 좁은 관과 틈

`physics.<name>.narrow_ducts`(압력 형식만)는 엔진의
[좁은 관과 틈의 유체](../galerkin/acoustics3d.md#좁은-관과-틈-점성열-손실)를 이름 붙은 영역에 둡니다. 점성·열
경계층과 비슷한 폭의 통기구나 틈에서는 벽이 소리의 에너지를 빼앗습니다. 항목은 `{영역: {...}}`입니다:

| 키 | 뜻 |
|---|---|
| `cross_section` | 필수: `circle`이나 `slit` |
| `radius` | 원의 반지름(길이 > 0); 슬릿은 거부 |
| `gap` | 슬릿의 전체 폭(길이 > 0); 원은 거부 |
| `ambient_temperature` | 필수: T0 > 0 |

영역의 재료는 `mass_density`, `speed_of_sound` 말고도 기체의 `dynamic_viscosity`, `thermal_conductivity`,
`specific_heat_capacity`를 줍니다(하나가 없으면 `materials.<m>.<key>`에서 `E-PROPERTY-MISSING`). 모르는 영역은
`E-SELECTION-UNKNOWN`, 다른 단면의 크기 키는 `E-CONTRACT`, 빠진 크기는 `E-KEY-MISSING`, 양수가 아닌 크기나 온도는
`E-DOMAIN`입니다. 모드 형식은 이 키를 이름으로 거부하고, `specific_heat_capacity`는 이 형식만 읽습니다. 좁은
영역에서 엔진은 ρ와 ρc² 대신 ρ_eff와 K_eff를 씁니다. 요약에는 `narrow_ducts`가 더해집니다: 영역마다 단면, 그 크기,
T0, 주파수마다 ρ_eff와 K_eff(re, im). 이 키가 없는 문서는 이전처럼 엔진을 부르고 같은 파일을 저장합니다.

구현 전에 등록한 검사(2026-12-21)는 `tests/simcase/test_acoustics3d_narrow_ducts.py`에 있습니다.
(n1)은 `examples/simcase/acoustic_narrow_slit_duct.json`(10 mm 관, 0.4 × 0.4 mm: 20 µm 슬릿의 공기 5 mm, 그다음
보통 공기 5 mm, z0에서 1 mm/s, 2 kHz)이고, (n2)는 관 전체가 좁은 것(0.2 mm 원)으로 1 kHz와 10 kHz입니다.
Linux에서 2026-12-21에 측정:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| N1 | `simcase.run`, 실행의 메시에서 `solve_acoustics3d`, 시험이 만든 `narrow_regions`로 부른 엔진 | SHA-256 같음 | 같음 (n1, n2) |
| N2 | (n1)을 두 구간 정확해와, (n2)를 한 구간 정확해와, 모든 절점 | 0.1 mm에서 rel ≤ 5e-3; 0.2 mm 오차 ≥ 1.5 × 0.1 mm 오차 | (n1) 8.86e-5(0.2 mm에서 2.90e-4); (n2) 1.01e-6과 4.61e-5(3.52e-6, 1.53e-4) |
| N3 | 키가 없을 때 | `narrow_regions` 인자 없음, 요약 키 없음, 기존 시험과 고정물 그대로 | 성립 |
| N4 | 거부: 영역, 크기 키, 빠진 크기, 크기 ≤ 0, 단면, 기체 물성, 모드 형식 | 풀이 전에 코드와 경로 | 일곱 모두 |
| N5 | 요약의 ρ_eff와 K_eff를 `NarrowDuct.effective_fluid`와 | 비트까지 같음 | 같음 |

## 실행

풀이 전에 압력 미지수(절점당 하나)를 100,000개로(`mesh.element_size`에서 `E-MESH-COUNT`), 압력 배열을 F × N ≤
40,000,000개 복소 값으로, 모드 수를 자유 절점 수 아래로(`physics.<name>.mode_count`에서 `E-DOMAIN`) 제한합니다.
조건이 있는 경계 이름은 엔진의 면 태그 `acoustic:<name>`이 되고, ρ와 c는 영역별로 줍니다. 압력 실행과 같은
메시에서 엔진을 직접 부른 결과는 바이트까지 같습니다. 손실 없는 공동의 고유 주파수에서는 계가 특이해지고, 엔진이
이를 거부하며 `run`은 엔진의 문장과 함께 `physics.<name>.frequency`(`E-DOMAIN`)에서 알립니다.

엔진은 각 모드를 단위 모드 질량 ∫ p² / (ρc²) dV = 1로, 고유값 풀이기가 우연히 낸 부호로 돌려줍니다(풀이기가 임의
벡터에서 시작). 모드 형식은 각 모드를 절점 |p|의 최댓값이 1 Pa이 되게 비례 조정하고, |p| ≥ 0.1 Pa인 첫(가장 작은
번호) 절점이 양수가 되게 부호를 정해 저장하므로, 두 번 실행해도 같은 모드를 저장합니다.
`simcase.solve_acoustics3d(doc, mesh)`는 기존 메시나 그 `mesh3d_from_arrays` 되읽기에서 풀고,
`simcase.check_acoustics3d(doc, mesh)`는 `run`처럼 풀이 전에 거부합니다.

## 결과

| 형식 | 결과 형식 | 배치 | `fields.npz` |
|---|---|---|---|
| `acoustics.pressure3d` | `acoustics.pressure3d-result-v1` | `acoustics-pressure3d-p1-node-tet-regions-v1` | 메시, `frequency` (F,), 복소 `acoustic_pressure` (F, N) |
| `acoustics.modes3d` | `acoustics.modes3d-result-v1` | `acoustics-modes3d-p1-node-tet-regions-v1` | 메시, `frequency` (M,), 실수 `acoustic_pressure` (M, N) |

`summary.json`에는 봉투, 필드 표, 경로, 영역, 재료, 메시, 되돌려 적은 조건(SI)이 있습니다. 압력 형식은 시간 규약과
주파수마다 `maximum_acoustic_pressure_amplitude`, `maximum_acoustic_pressure_node`,
`maximum_acoustic_pressure_position`을, 모드 형식은 `mode_count`, `mode_shape_scaling`, 모드마다 `frequency`를
더합니다. 다른 형식으로 내보내기는 두 배치를 지원하지 않는 배치로 거부합니다. `fields.npz`를 읽으십시오.

## 검증

`tests/simcase/test_acoustics3d_documents.py`와 A7의
[`test_crosscheck_skfem_acoustics3d_documents.py`](../../reference-comparisons.md#3d-유체의-음압과-음향-모드)에 구현 전에 등록한 검사가 있습니다(2026-12-16; 측정 전 덧붙임 하나로 엔진의
단위 모드 질량 모드를 위의 비례 조정 모드로 바꿈, 단위는 Pa). 공기 c = 343 m/s, ρ = 1.2 kg/m³. Linux에서
2026-12-16에 측정:

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| A1 | 관 예제를 `simcase.run`으로 푼 것과 시험이 만든 인자로 엔진을 직접 부른 것; `mesh3d_from_arrays` 되읽기에서도 | SHA-256 같음 | 같음 |
| A2 | 상자 모드 예제와 엔진 직접 호출 | λ = (2πf)²가 최대 λ의 1e-10 안; 질량 가중 코사인 ≥ 1 − 1e-10; max \|p\| = 1과 부호 규칙 | 1.6e-15; 1 − 2.3e-15; 성립 |
| A3 | 343 Hz 관의 평면파와 `refsol.acoustics.tube` | 25 mm에서 최대 오차 / (ρcv) ≤ 3e-2; 50 → 25 mm 차수 ≥ 1.6 | 6.70e-3; 1.98 |
| A4 | z0에 1 Pa, z1 강체, 300 Hz 관과 p₀ cos k(L − z) / cos kL | 25 mm에서 ≤ 3e-2; 차수 ≥ 1.6 | 5.59e-3; 1.95 |
| A5 | 강체 0.5 × 0.4 × 0.3 m 상자, 모드 일곱, `refsol.acoustics.rigid_box_modes` | f₀ ≤ 1e-4 f₁; 나머지 여섯은 25 mm에서 2e-2 안, 위에서 접근; 최대 오차 차수 ≥ 1.6 | f₀ = 0; 최대 5.1e-3(667 Hz), 모두 위; 1.98 |
| A6 | z1 압력 해제 상자, 모드 다섯, 1/4 파장 식 | 25 mm에서 2e-2 안, 위에서 접근 | 최대 4.1e-3, 모두 위 |
| A7 | scikit-fem이 우리 50 mm 메시에서 P1 강성·질량·임피던스·하중을 조립 | 관 압력 1e-9 안; 상자: 주파수 여섯 1e-9 안, 코사인 ≥ 1 − 1e-8 | 1.0e-14; 7.7e-15, 1 − 3.1e-15 |
| A8 | m와 mm; 속도 × 2 | 1e-10; 1e-12 | 압력 0(비트 같음), λ 2.6e-15; 0 |
| A9 | 거부: 재료, 주파수, 모드 수, 임피던스, 두 조건, 모르는 경계, 구동 없음, 0 아닌 모드 압력, 이름으로 거부하는 키, study, plots, 차원, 크기 제한 | 풀이 전, 코드와 경로, 경로 한 번 | 모두 |
| A10 | 엔진의 특이 계 거부(대역 엔진) | 엔진 문장과 함께 `physics.<name>.frequency`에서 `E-DOMAIN` | 통과 |
| A11 | 저장 파일; 되읽기에서 `check_acoustics3d`; 도우미가 다른 형식을 거부 | 정확 | 모두 |
| A12 | 모드 예제 두 번 실행 | 저장 모드 1e-8 안 | 9.9e-14 |

기록만(판정 아님): 12.5 mm에서 A3, A4, A5 최대 오차는 1.73e-3, 1.43e-3, 1.3e-3(25 → 12.5 mm 차수 1.96, 1.97,
1.98). 예제 메시에서 엔진을 열 번 부르니 0이 아닌 λ의 상대 퍼짐은 5.4e-15이고, 모드 70개 중 28개의 부호가 바뀌었습니다.
열 번 실행한 저장 모드의 차는 최대 9.9e-14였습니다.

## 한계

- P1만: A3에서 파장당 요소 20개는 한 파장 진행 뒤 ρcv의 2.6 %, 40개는 0.67 %를 남겼습니다. 엔진의 10절점
  사면체는 움직이는 골격이 있을 때만 씁니다.
- 실수 값만: 비음향 임피던스는 양의 실수이고 구동은 모두 같은 위상입니다.
- 완전 정합층 없음(`pml` 거부). 열린 영역은 `specific_acoustic_impedance`로 닫으며, 이것은 법선을 따라 들어오는 파만
  흡수합니다.
- 모드는 손실 없는 공동(강체 또는 압력 해제 면)의 것입니다. 강체 공동은 0 Hz 상수 모드가 먼저 나옵니다. 축퇴
  모드(같은 주파수)는 그 공간의 어떤 기저로 나옵니다.
- 다른 형식으로 내보내기는 `run` 결과의 두 배치를 거부합니다.
