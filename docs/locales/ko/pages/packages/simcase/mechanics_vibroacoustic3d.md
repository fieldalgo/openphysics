# 3D 구성 요소의 음향–구조 연성 응답(`mechanics.vibroacoustic3d`)

[English](../../../../../packages/simcase/mechanics_vibroacoustic3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.vibroacoustic3d`는 영역이 탄성 고체와 음향 유체로 이루어지고 둘이 만나는 곳에서 결합된, 버전 1 형상 블록의
`3d` 구성 요소 하나가 하나 이상의 주파수에서 exp(−iωt)로 변하는 구동에 내는 정상 조화 응답을 구합니다. 종류
`mechanics3d`의 형식이며 [`mechanics.harmonic3d`](mechanics_harmonic3d.md)와 형상, 메시 경로, 경계 이름, 지지, 고체
하중, 주파수, 감쇠를 함께 씁니다. 풀이는 선형 사면체(변위와 압력 모두 P1), `element_order: 2`에서는 10절점 사면체(둘 다 P2) 위의
[`galerkin.vibroacoustics3d.solve_vibroacoustic_3d`](../galerkin/vibroacoustics3d.md)입니다. Studio는 이 형식을 열지
않습니다.

예제 [`examples/simcase/vibroacoustic_plate_cavity.json`](../../../../../../examples/simcase/vibroacoustic_plate_cavity.json)은
50 mm 물층 위의 100 × 100 × 2 mm 알루미늄 판입니다. 판의 네 모서리를 고정하고 윗면에 1 kPa 압력 진폭을 주며, 공동의
나머지 벽은 강벽이고, 200 Hz와 800 Hz에서 풉니다.

```json
{
  "openphysics": "0.3",
  "name": "Aluminium plate on a water layer, vibro-acoustic response",
  "geometry": {"version": 1, "components": {"cavity": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 52},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "water", "thickness": 50, "material": "water"},
                             {"name": "plate", "thickness": 2, "material": "aluminium"}]}]}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"},
                "water": {"speed_of_sound": "1500 m/s", "mass_density": "1000 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.vibroacoustic3d",
                           "supports": {"left": "fixed", "right": "fixed", "bottom": "fixed", "top": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"},
                           "frequency": {"unit": "Hz", "values": [200, 800]},
                           "stiffness_proportional_damping_coefficient": "1e-5 s",
                           "element_order": 2}},
  "mesh": {"element_size": "10 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/vibroacoustic_plate_cavity.json"))
result.displacement                      # (2, N, 3) 복소, m, 물에만 속한 절점은 0
result.acoustic_pressure                 # (2, N) 복소, Pa, 판에만 속한 절점은 0
result.maximum_pressure_amplitude        # (2,) Pa, 절점에 대한 최대 |p|
```

## 매질과 키

재료는 주는 물성으로 고체나 유체가 됩니다. 고체는 `youngs_modulus`, `poisson_ratio`, `mass_density`를, 유체는
`speed_of_sound`와 `mass_density`를 주고 탄성 물성은 주지 않습니다. 두 종류를 모두 주거나 아무것도 주지 않는 재료는
`materials.<m>`에서 거부하고, 자기 매질의 물성이 빠지면 `E-PROPERTY-MISSING`입니다. 구성 요소에는 고체 영역과 유체 영역이
모두 있어야 합니다.

| 키 | 뜻 |
|---|---|
| `physics.<name>.supports` | 필수: `{경계: "fixed" \| "roller"}`, 경계의 고체 면에 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | `mechanics.harmonic3d`와 같은 고체 하중, 모두 같은 위상; 체적력은 고체 사면체에 작용 |
| `physics.<name>.prescribed_acoustic_pressure` | `{경계: 압력}`, 경계의 유체 면에 |
| `physics.<name>.outward_normal_velocity` | `{경계: v_n}`, 유체를 떠나는 쪽이 양수, 유체 면에 |
| `physics.<name>.specific_acoustic_impedance` | `{경계: Z > 0}`(Z = ρc는 법선 방향으로 떠나는 파를 흡수), 유체 면에 |
| `physics.<name>.frequency` | 필수: 주파수 하나 또는 1–100개의 태그 배열, 각각 0 Hz 초과, 한 번씩 |
| `physics.<name>.mass_proportional_damping_coefficient`, `.stiffness_proportional_damping_coefficient` | 고체의 Rayleigh α ≥ 0(1/s), β ≥ 0(s); 없으면 0 |
| `physics.<name>.element_order` | 1(선형 사면체, 기본) 또는 2(변위와 압력 모두 10절점 사면체, [요소 차수](#요소-차수)) |
| `mesh.element_size` | 필수 |

경계 이름은 `layers` 더미의 옆면처럼 두 매질에 걸칠 수 있습니다. 고체 키는 그 경계의 고체 사면체 면을, 유체 키는 유체
사면체 면을 씁니다. 키의 매질에 면이 없는 이름은 그 키의 경로에서 거부합니다("has no face on a fluid region"). 경계 하나에는
음향 조건 하나만 줍니다. 같은 메시 면에 하중이나 조건이 둘이면 거부하고, 지지가 잡은 면의 그 성분 하중도 거부합니다. 태그 없는 고체 면은 견인력이 없고 태그 없는 유체
면은 강벽입니다. 문서에는 구동이 있어야 합니다: 고체 하중, 법선 속도, 0이 아닌 지정 압력 중 하나(`physics.<name>`에서
`E-KEY-MISSING`). 0 Hz는 거부합니다(유체에는 정적 응답이 없음). `prescribed_displacement`, `gravitational_acceleration`,
`force`, `absolute_pressure`, `mode_count`, `plane`, 항목 위의 재료 키, 모든 열 키는 이름으로 거부합니다.

## 요소 차수

`element_order: 2`는 변위와 압력을 galerkin 10절점 `QuadraticMesh3D`의 모든 절점에 둡니다. 젖은 면의 연성은 그대로 하중과 그
전치이며 6절점 면에서 정확히 적분합니다. `tetrahedra`는 (T, 10), 배치는 `vibroacoustic3d-p2-node-tet-regions-v1`이고, 요약에
`element_order`와 `mesh.quadratic_nodes`가 더해집니다. 없거나 `1`이면 문서는 전과 비트까지 같게 돕니다.

차수 1에서는 고체의 선형 사면체가 지나치게 뻣뻣하면 `W-P1-LOCKING`이 납니다([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)). 유체의 메시는 판단하지 않습니다.

이때 연성 미지수의 상한은 76,000입니다. 최대 메모리 4 GiB와 인수분해 1,800초 안에 든 가장 큰 측정값을 내림한 것입니다
(알루미늄 아래 물이 있는 100 mm 정육면체, 주파수 둘, 점마다 새 프로세스, BLAS 스레드 하나, VmHWM, 4코어 15 GiB Linux
컨테이너, 2026-12-23):

| 연성 미지수 | 두께 가운데 고체의 몫 | 최대 메모리 | 인수분해 한 번 |
|---|---|---|---|
| 65,340 | 50 % | 2,470 MiB | 51초 |
| 67,518 | 65 % | 2,730 MiB | 60초 |
| 69,696 | 80 % | 3,052 MiB | 81초 |
| 74,052 | 90 % | 3,252 MiB | 95초 |
| 76,230 | 83 % | 3,811 MiB | 132초 |

더 큰 수는 측정하지 않았습니다. 주파수마다 인수분해하므로 상한 가까이에서 100개를 훑으면 몇 시간이 걸립니다.

## 실행

풀기 전에 실행기는 연성 미지수(고체 절점마다 3, 유체 절점마다 1)를 100,000, `element_order: 2`에서는 76,000으로 제한하고(`mesh.element_size`에서
`E-MESH-COUNT`), 돌려줄 배열을 F × 4N 복소값 ≤ 40,000,000으로 제한합니다. 그다음 고체 영역, 영역별 ρ, 고체 영역별 E와
ν, 유체 영역별 c, 지지의 고체 면에 `prescribed_displacement = {(절점, 성분): 0.0}`, 면 견인력(계기 압력 p는 −p n),
체적력, 경계 유체 면의 음향 조건, 주파수, α와 β로 엔진을 부릅니다. 실행과 이 직접 호출은 바이트까지 같은 배열을 줍니다.
`simcase.solve_vibroacoustic3d(doc, mesh)`는 있는 메시나 그 읽어 들인 사본에서 풀고,
`simcase.check_vibroacoustic3d(doc, mesh)`는 풀기 전에 `run`과 같이 거부합니다.

정적 형식의 강체 운동 검사는 하지 않습니다. 0보다 큰 주파수에서는 관성과 유체가 고체를 붙잡습니다. 감쇠 없는 연성 공진은
특이하며, 엔진이 거부하면 `run`이 엔진의 문장과 함께 `physics.<name>.frequency`(`E-DOMAIN`)에서 알립니다.

## 결과

결과 형식은 `mechanics.vibroacoustic3d-result-v1`, 배치 `vibroacoustic3d-p1-node-tet-regions-v1`, 시간 규약 exp(−iωt)입니다.
`fields.npz`에는 메시, `frequency`(F,), 복소 `displacement`(F, N, 3)와 `acoustic_pressure`(F, N), `relative_residual`(F,),
붙잡힌 성분이 있습니다. `summary.json`에는 봉투, 필드 지도, 경로, 영역(`medium` 포함), 재료, 메시, 주어진 그대로(SI)의 지지·
하중·음향 조건, 두 감쇠 계수, 그리고 주파수마다 다음이 있습니다.

| 요약 키 | 뜻 |
|---|---|
| `frequencies[j].maximum_displacement_amplitude`, `.maximum_displacement_node` | 절점에 대한 최대 \|u\|와 그 절점 |
| `frequencies[j].maximum_acoustic_pressure_amplitude`, `.maximum_acoustic_pressure_node` | 절점에 대한 최대 \|p\|와 그 절점 |
| `frequencies[j].relative_residual`, `maximum_relative_residual` | 엔진의 연성 잔차 |

다른 형식으로 내보내기는 이 배치를 지원하지 않는다며 거부합니다. `fields.npz`를 읽으십시오.

## 검증

`tests/simcase/test_mechanics_vibroacoustic3d.py`에 구현 전에 등록한 검사(2026-12-15)가 있습니다. 이 형식은 물리를 더하지
않으며 엔진의 물리는 엔진 시험이 검사합니다([3D 음향–구조 연성](../galerkin/vibroacoustics3d.md)). 2026-12-15 Linux 측정:

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| A1 | `simcase.run`의 예제를, 시험이 메시에서 만든 인수로 직접 부른 엔진과 비교; `mesh3d_from_arrays` 사본 위의 `solve_vibroacoustic3d`도 | 주파수·변위·압력·잔차의 SHA-256 동일 | 동일 |
| A2 | 하중 × 2; m와 mm로 쓴 같은 물체 | 1e-12 이내; 1e-10 이내 | 0과 0(이 메시에서 비트 동일) |
| A3 | 감쇠 키 생략 대 0으로 줌 | 비트 동일 | 동일 |
| A4 | 이름으로 거부하는 키, 두 매질이거나 아무 매질도 아닌 재료, 빠진 물성, 유체 영역 없음, 매질 면이 없는 경계의 조건, 주파수(0, 중복, 101개), 구동 없음, 임피던스 0, 한 경계의 음향 조건 둘, 크기 상한 | 풀기 전, 코드와 경로, 경로는 한 번만 | 모두 |
| A5 | 엔진의 특이 계 거부(`mechanics.harmonic3d`의 H5처럼 대역 엔진) | 엔진 문장과 함께 `physics.<name>.frequency`에서 `E-DOMAIN` | 통과 |
| A6 | 저장 파일; 사본 위의 `check_vibroacoustic3d`; 다른 형식을 거부하는 각 도우미 | 정확 | 모두 |

실행 전에 쓴 A4 기대값 하나는 속도와 임피던스를 함께 받은 경계에서 속도 키를 경로로 적었습니다. 검사는 지정 압력, 속도,
임피던스 순서에서 뒤의 키(`specific_acoustic_impedance`)를 알리며, 시험은 그 경로를 단언합니다(등록은 코드와 경로로
거부한다는 것만 정했습니다).

`element_order: 2`에서(2026-12-23에 코드보다 먼저 등록; `tests/simcase/test_element_order_2_dynamics3d.py`):

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| O1, O2 | [`mechanics.harmonic3d`](mechanics_harmonic3d.md#검증)와 같음 | SHA-256 동일 | 동일 |
| V1 | 1e-6 kg/m³ 유체에서 판의 최대 \|u\|를 `mechanics.harmonic3d`와 비교 | 1e-4 | 3.2e-8 |
| V2, E1 | 예제를 요소 크기 절반(미지수 126,750개, 상한 밖에서 한 번 실행, 10.2 GiB)과 비교: 200, 800 Hz의 최대 \|u\|와 최대 \|p\|; 물 없는 판의 첫 진동수 | 5 % | +0.8, +0.5 %와 −0.1, −0.1 %; 3.0 % 뻣뻣함 |

## 한계

- **선형 사면체는 굽힘에 뻣뻣하므로** `element_order: 1`에서는 얇은 판이 훨씬 너무 뻣뻣합니다. 예제의 10 mm 메시에서 물이 없는
  판의 첫 진동수는 선형 사면체에서 6,375 Hz(12배 너무 뻣뻣함), 10절점 사면체에서 1,820 Hz, 5 mm에서 1,793 Hz(얇은 판 이론
  1,784 Hz)이고, 200 Hz의 최대 변위는 선형에서 5.09e-8 m, 10절점에서 7.14e-8 m입니다.
- 같은 위상 구동만: 각 값은 실수 진폭이고 비음향 임피던스는 양의 실수입니다.
- 연성 모드, 완전 정합층, 응력 출력은 없습니다(엔진의 변위와 압력만). 지지는 성분을 0으로 붙잡습니다.
- 헤드리스: Studio는 이 형식을 열지 않고, 다른 형식으로 내보내기는 이 배치를 거부합니다(`SUPPORTED_LAYOUTS`에 없음).
  `fields.npz`를 읽으십시오.
