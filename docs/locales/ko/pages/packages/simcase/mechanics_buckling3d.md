# 지지된 3D 구성 요소의 선형 좌굴(`mechanics.buckling3d`)

[English](../../../../../packages/simcase/mechanics_buckling3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.buckling3d`는 버전 1 형상 블록의 지지된 `3d` 구성 요소 하나에서 가장 낮은 양의 선형 좌굴 하중 배수와 그
모드 형상을 구합니다. 예응력 σ₀는 주어진 하중의 정적 해이고, 하중 배수 λ는 선형 사면체 위에서
(K + λ K_σ(σ₀)) φ = 0을 풉니다. 하중 배수는 주어진 모든 하중에 곱해집니다: λ = 4는 문서의 하중의 네 배에서 좌굴한다는
뜻입니다. 종류 `mechanics3d`의 세 번째 형식이며 [`mechanics.elasticity3d`](mechanics_elasticity3d.md),
[`mechanics.modes3d`](mechanics_modes3d.md)와 나란히 있습니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
`mechanics.elasticity3d`와 같습니다. 예응력은 열에서 올 수도 있습니다: 같은 메시에서 먼저 푼
[`mechanics.thermoelastic3d`의 정상 열](#열-예응력)입니다. 기본은 선형 사면체이고, `element_order: 2`는 굽힘에서 잠기지
않는 10절점 사면체에서 풉니다([요소 차수](#요소-차수)). 풀이는 [`galerkin.buckling3d.solve_linear_buckling_3d`](../galerkin/buckling3d.md)입니다.
Studio는 이 형식을 열지 않습니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

예제 [`examples/simcase/buckling_column.json`](../../../../../../examples/simcase/buckling_column.json)은 바닥을 고정하고
윗면에 100 MPa 압력을 준 20 × 20 × 200 mm 강철 기둥이며 10절점 사면체에서 풉니다. 첫 하중 배수는 4.1079이고, 전단 보정
기둥은 4.0866입니다(BT5):

```json
{
  "openphysics": "0.3",
  "name": "Steel column, linear buckling",
  "geometry": {"version": 1, "components": {"column": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "column", "type": "layers", "z0": 0,
                  "layers": [{"name": "column", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
  "physics": {"buckling": {"type": "mechanics.buckling3d", "supports": {"z0": "fixed"},
                           "gauge_pressure": {"z1": "100 MPa"}, "mode_count": 2, "element_order": 2}},
  "mesh": {"element_size": "10 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/buckling_column.json"))
result.load_factor                 # (2,), 오름차순, 양수
result.buckling_displacement       # (2, N, 3), 모드마다 max |u| = 1로 맞춤
result.summary()["modes"]          # [{"index": 1, "load_factor": {"value": ..., "unit": "1"}, ...}, ...]
```

**예제의 메시가 거칠어 실행이 경고합니다**([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)). `simcase run --strict`는 3으로 끝납니다. 기둥 두께에 요소가 4개이고 하중 배수가 19 % 높습니다([한계](#한계)). 3.3 mm로 줄이면 약 8초에 4.505로 9.6 % 높고 경고가 없으며, `element_order: 2`가 더 낫습니다.

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.supports` | 필수: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)(`W-P1-LOCKING`과 `W-P2-THIN-PLATE`)를 인정함 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | 하중, `mechanics.elasticity3d`와 같음; 적어도 하나 필요 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 양의 하중 배수 몇 개, 1부터 100까지의 정수 |
| `physics.<name>.stress_free_temperature`와 열 키 `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | [열 예응력](#열-예응력), `mechanics.thermoelastic3d`와 같음; 함께 줍니다 |
| `materials.<m>.thermal_conductivity`, `.linear_expansion_coefficient` | 열 예응력을 주면 모든 영역에 필수 |
| `physics.<name>.element_order` | `1`(없을 때 기본) 또는 `2`: [요소 차수](#요소-차수) |
| `mesh.element_size` | 필수 |

하중이 없는 문서는 풀이 전에 거부됩니다: "physics.buckling: a buckling study needs a load: give a traction, a
gauge_pressure, a body_force_density or a thermal prestress (stress_free_temperature with prescribed_temperature,
inward_heat_flux, convection or heat_source_density); each load factor multiplies them all"(`physics.<name>`의 `E-KEY-MISSING`).
`mode_count`가 1보다 작거나 100보다 크면 그 경로의 `E-DOMAIN`이고, 메시의 자유 변위 성분보다 많아도 풀이 전에
`E-DOMAIN`입니다. `prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure`, `plane`은
`mechanics.elasticity3d`처럼 이름으로 거부합니다. 물리 항목에 둔 E·ν·ρ는 거부하고("takes it from materials.<m>"),
재료의 `mass_density`는 읽지 않습니다. 물리 항목에 둔 `linear_expansion_coefficient`는 거부합니다("takes
linear_expansion_coefficient from materials.<m> (a thermal prestress reads it there)").

## 열 예응력

`stress_free_temperature`와 열 키 하나 이상이 열 예응력을 줍니다. 실행은 정상 열을
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#키)와 똑같이 풀고(같은 키, 이름, 검사, 거부; 모든 영역이
`thermal_conductivity`와 `linear_expansion_coefficient`를 줌), 절점 온도를 엔진에 넘깁니다. 엔진의 예응력은 기계
하중과 열 변형률 α (T − T₀)를 함께 둔 정적 해입니다. **하중 배수 λ는 모든 기계 하중과 온도 상승 T − T₀에 함께
곱해집니다**: 1 K 상승에서 λ = 170이면 170 K 상승에서 좌굴한다는 뜻입니다. 요약의 `load_factor_scope`가 이것을
밝힙니다. 열 예응력만 있으면 배수는 준 상승 단위당 임계 온도 상승이고, 기계 하중도 있으면 둘이 함께 커집니다.

두 반쪽은 함께 옵니다. 슬롯을 읽기 전에: 열 키 없는 `stress_free_temperature`는 그 경로에서 거부하고("… a thermal
prestress needs a temperature field besides stress_free_temperature …", `E-CONTRACT`), `stress_free_temperature`
없는 열 키는 그 열 키에서 거부합니다("… needs stress_free_temperature …", `E-KEY-MISSING`). 어디서나 응력 없는
온도와 같은 온도에 기계 하중도 없으면 엔진이 0 예응력으로 거부하고(`physics.<name>`의 `E-DOMAIN`), 구속된 몸체를
식히면 인장이 되어 양의 배수가 없습니다(`mode_count`의 `E-DOMAIN`). 예응력은 좌굴 지지로 풉니다. 결과는
`fields.npz`에 `temperature`(K, 절점별)를, 요약에 `stress_free_temperature`, 열 입력, `minimum_temperature`,
`maximum_temperature`, `load_factor_scope`를 더합니다.

## 요소 차수

`element_order: 2`는 열(주어지면)과 좌굴을 메시의 galerkin 10절점 `QuadraticMesh3D`에서 풀고,
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#요소-차수)처럼 지지 면의 모든 꼭짓점·모서리 절점을 잡습니다.
기하 강성은 2차 예응력에 대해 정확히 적분합니다. 모드는 10절점 자유도를 모두 담고(배치
`buckling3d-p2-node-regions-v1`, `tetrahedra` (T, 10)), 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다.
고유 풀이가 인수분해하므로 크기 상한은 10절점 인수분해 상한인 미지수 76,000개입니다. 없거나 `1`이면 문서는 전과
비트까지 같게 돕니다.

차수 1에서는 모드의 선형 사면체가 지나치게 뻣뻣하면 `W-P1-LOCKING`이 납니다. 이때 실제 좌굴은 계산한 하중보다 낮은 하중에서 일어나며, 두께에 요소가
하나인 기둥에서는 최대 3.9배 낮았습니다([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)).

## 지지와 실행

지지, 그 거부, 강체 운동 규칙, 하중 검사(지지가 잡은 성분에 준 하중, 한 면에 두 하중, 한 평면이 아닌 면의 압력)는
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#지지)와 같습니다. 풀이 전에 러너는 인수분해하는 3D 역학 형식의 크기
상한(변위 미지수 100,000개, `E-MESH-COUNT`), 지지, 강체 운동 규칙, 하중, 모드 수를 확인합니다. 그다음 영역별 E·ν,
`prescribed_displacement = {(node, component): 0.0}`, 면 견인(게이지 압력 p는 그 평면 면의 견인 −p n), 체적력으로
엔진을 부릅니다. 실행과 이 직접 호출은 바이트까지 같은 배열을 줍니다. `simcase.solve_buckling3d(doc, mesh)`는 기존
메시나 그 읽어 들인 메시에서 풀고, `simcase.buckling3d_supports`와 `simcase.check_buckling3d`는 모드 도우미와 같은
꼴입니다.

엔진의 거부는 경로와 함께 `run`에 닿습니다: 양의 하중 배수가 `mode_count`보다 적으면(예를 들어 하나도 없는 인장
기둥) 엔진 문장과 함께 `physics.<name>.mode_count`의 `E-DOMAIN`("… no positive load factor up to s,
the load at which the prestress reaches Young's modulus: …", [거부](../galerkin/buckling3d.md#거부) 참고), 0이거나 유한하지 않은 예응력은 `physics.<name>`의 `E-DOMAIN`, 그 밖의 엔진 거부는
`physics.<name>`의 `E-CONTRACT`("… the buckling solve failed: …")입니다.

## 결과

결과 형식은 `mechanics.buckling3d-result-v1`, 배치는 `buckling3d-p1-node-regions-v1`(`element_order: 2`에서는
`buckling3d-p2-node-regions-v1`)입니다. `fields.npz`에는 메시,
`load_factor`(modes,), `buckling_displacement`(modes, nodes, 3), `relative_residual`(modes,), 잡힌 성분이 있습니다.
모드마다 max |u| = 1로 맞추고 크기가 가장 큰 성분을 양수로 둡니다. 크기에는 뜻이 없습니다. `summary.json`에는 3D
역학 종류의 봉투, 필드 지도, 경로, 영역, 재료, 메시, 되풀이한 지지, 준 그대로의 하중(SI)과 다음이 있습니다:

| 요약 키 | 뜻 |
|---|---|
| `mode_count` | 요청한 수 |
| `modes` | `[{"index": 1, "load_factor": {"value": …, "unit": "1"}, "relative_residual": …}, …]`, 오름차순 |
| `maximum_relative_residual` | 가장 큰 고유 잔차 |

다른 형식으로 내보내기는 이 배치를 지원하지 않는다고 거부합니다. `fields.npz`를 읽으십시오.

## 검증

이 검사에서 "예제"는 등록할 때의 선형 5 mm 메시입니다.

`tests/simcase/test_mechanics_buckling3d.py`에 구현 전에 정한 검사(2026-12-15)가 있습니다. 이 형식은 자기 물리를
더하지 않으므로 검사는 문서에서 엔진까지의 연결을 봅니다. 엔진의 물리는 엔진 시험이 확인합니다
([좌굴](../galerkin/buckling3d.md)). Linux에서 2026-12-15에 측정:

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| B1 | 예제를 `simcase.run`으로, 시험이 메시에서 만든 인자(z0 고정, z1에 견인 [0, 0, −p])로 직접 부른 `solve_linear_buckling_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서 `solve_buckling3d`도 | 하중 배수·모드·잔차 SHA-256 같음 | 같음 |
| B2 | 압력 × 2; 같은 몸체를 m와 mm로 | 모든 배수 ÷ 2가 1e-12 안; 1e-10 안에서 같음 | 통과 |
| B3 | z1에 견인 [0, 0, −p]와 게이지 압력 p | 비트 같음 | 같음 |
| B4 | 거부 키, 하중 없음, 지지 없음, 강체 운동, `mode_count` 0·101·자유 성분 초과, 잡힌 성분의 하중 | 코드와 경로, 풀이 전, 경로 한 번 | 모두 |
| B5 | 인장 기둥 | `mode_count`의 `E-DOMAIN` | 통과 |
| B6, B7 | 읽어 들인 메시에서 도우미, 다른 형식 거부; 저장 파일 | 정확 | 모두 |

열 예응력과 `element_order`는 구현 전(2026-12-15)에 `tests/simcase/test_mechanics_buckling3d_thermal.py`,
`tests/simcase/test_mechanics_buckling3d_p2_column.py`, `tests/simcase/test_crosscheck_skfem_buckling3d_thermal.py`와
연구 [`studies/buckling3d_thermal.py`](../../../../../../studies/buckling3d_thermal.py)에 정했습니다. 열 기둥은 한 변
10 mm 정사각 강철 막대(α 12 ppm/K)로, 300 K에서 응력이 없고 두 끝이 301 K, 나머지 면은 단열(T = 301 K 정확),
z0 고정·z1 롤러라서 고정-안내 기둥으로 좌굴합니다: ΔT_cr = π²b²/(12αL²)에 Engesser 전단 보정(Cowper κ = 0.84967)을
하면 λ_ref = 170.276(L/b = 20), 42.7695(L/b = 40)입니다. Linux에서 2026-12-15에 측정:

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| BT0 | 바뀌기 전과 후의 예제와 기존 시험; `element_order` 없음과 `1` | 하중 배수·모드·잔차 SHA-256 같음 | 같음 |
| BT1 | 열 기둥(L/b 20, 5 mm)을 `simcase.run`으로, 직접 부른 `solve_steady_heat_3d`와 `solve_linear_buckling_3d(temperature=…)`, 읽어 들인 메시와 비교, 차수 1과 2 | 바이트 같음 | 같음 |
| BT2 | 열 기둥, extrude 경로, `element_order: 2`: L/b 40을 5 mm(시험), L/b 20을 2.5 mm(연구, 미지수 70,035개, 90 s) | \|λ₁/λ_ref − 1\| ≤ 1.0 % | −0.254 %; −0.612 % |
| BT3 | 상승 2 K; 301/300 K와 351/350 K, 차수 1과 2 | λ 절반이 1e-12 안; 1e-9 안에서 같음 | 통과 |
| BT4 | 같은 533절점 메시의 불균일 온도(열원 1e7 W/m³, 끝 300 K, 응력 없는 온도 290 K)를 scikit-fem 12.0.2 자신의 열, 예응력, K_σ, 고유 풀이와 비교(기준값은 변경 전에 저장) | 가장 낮은 λ 세 개가 상대 1e-8 안 | P1 ≤ 1.4e-10; P2 ≤ 7.0e-11 |
| BT5 | 예제 기둥을 `element_order: 2`, 5 mm로, Engesser 고정-자유 기둥과 비교 | \|λ₁/λ_E − 1\| ≤ 1.0 % | +0.323 %(4.09982 대 4.08662) |
| BT6 | 두 반쪽 각각만; `thermal_conductivity`나 `linear_expansion_coefficient` 없는 영역; `element_order` 3; 상한 넘는 P2 메시; 하중 전혀 없음; 상승 없음; 냉각 | 코드와 경로, 풀이 전 | 모두 |

기록, 판정 아님(L/b 20의 BT2 사다리): `element_order: 2`에서 둘째 배수(다른 가로 방향)는 첫째와 1.4e-5 안입니다. 선형
사면체는 잠겨 5, 3.33, 2.5 mm에서 λ_ref보다 +69.8 %, +37.2 %, +18.4 % 높고, 10절점 사면체는 −0.595 %, −0.627 %,
−0.612 %입니다. 10절점 값이 기준보다 낮은 정도는 모형에 없는 고정 바닥의 가로 Poisson 팽창 구속과 비슷한 크기입니다.

주입한 결함마다 이 판정에 대어 보았습니다: 엔진 앞에서 상승 두 배(BT2와 BT4가 잡음), 10절점 좌굴에 꼭짓점 온도만
줌(BT4), 10절점 지지를 꼭짓점에만(BT1, BT2, BT4, BT5). **열 예응력을 주면 기계 하중을 버리는 결함은 어느 판정도
잡지 못했습니다**(등록, 미달: 둘을 함께 쓰는 등록 판정이 없음). 그 결과 뒤에 더한 검사(사후)는 BT4 기둥에 1 K 상승과
z 방향 체적력 −1e7 N/m³를 함께 주어 scikit-fem과 비교합니다: P1 1.5e-10, P2 8.0e-11 안이며 그 결함을 잡습니다.

## 한계

- **선형 사면체는 굽힘에서 잠기므로 가는 부재의 하중 배수가 크게 나옵니다.** `element_order: 1`로 푼 예제 기둥(고정-자유 기둥의
  세장비 약 69)을 Euler 하중 π²EI/(4L²)(100 MPa에서 λ = 4.1123)와 비교한 extrude 경로의 첫 하중 배수(기록, 판정 아님):

  | `element_size` | 절점 | 사면체 | 첫 하중 배수 | Euler 대비 |
  |---|---|---|---|---|
  | 10 mm | 273 | 960 | 7.1041 | +72.8 % |
  | 5 mm | 1,681 | 7,680 | 4.9101 | +19.4 % |
  | 2.5 mm | 11,745 | 61,440 | 4.3117 | +4.85 % |

  첫 배수가 더 줄지 않을 때까지 두께 방향으로 메시를 줄인 뒤 믿거나 예제처럼 `element_order: 2`를 쓰십시오: 같은
  기둥이 전단 보정 기둥보다 5 mm에서 0.32 %(BT5), 예제의 10 mm에서 0.52 % 높습니다.
- 열 예응력은 한 방향이고 정상입니다: 온도에 무관한 상수 재료, 과도 상태의 열 좌굴 없음([`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md)는
  응력 이력을 주지 그 좌굴을 주지 않음).
- 지지는 그 성분을 0으로 잡고, 예응력도 같은 지지로 풉니다. 가장 낮은 양의 하중 배수만 냅니다. 음의 배수는 하중을
  뒤집은 양의 배수이며 목록에 넣지 않습니다. 소변형률, 상수 등방 재료, 모든 계면 접합. 초기 결함이나 좌굴 후 경로는
  없습니다.
- 크기 상한은 `mechanics.modes3d`처럼 변위 미지수 100,000개입니다: 풀이가 강성을 인수분해합니다(`element_order: 2`에서는
  76,000개).
- 헤드리스 전용: Studio의 validate는 답하고 Studio의 mesh·run은 `mechanics.modes3d`처럼 거부하며, 결과를 다른 형식으로
  내보내지 않습니다.
