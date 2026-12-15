# 지지된 3D 구성 요소의 선형 좌굴(`mechanics.buckling3d`)

[English](../../../../../packages/simcase/mechanics_buckling3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.buckling3d`는 버전 1 형상 블록의 지지된 `3d` 구성 요소 하나에서 가장 낮은 양의 선형 좌굴 하중 배수와 그
모드 형상을 구합니다. 예응력 σ₀는 주어진 하중의 정적 해이고, 하중 배수 λ는 선형 사면체 위에서
(K + λ K_σ(σ₀)) φ = 0을 풉니다. 하중 배수는 주어진 모든 하중에 곱해집니다: λ = 4는 문서의 하중의 네 배에서 좌굴한다는
뜻입니다. 종류 `mechanics3d`의 세 번째 형식이며 [`mechanics.elasticity3d`](mechanics_elasticity3d.md),
[`mechanics.modes3d`](mechanics_modes3d.md)와 나란히 있습니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
`mechanics.elasticity3d`와 같습니다. 풀이는 [`galerkin.buckling3d.solve_linear_buckling_3d`](../galerkin/buckling3d.md)입니다.
Studio는 이 형식을 열지 않습니다.

예제 [`examples/simcase/buckling_column.json`](../../../../../../examples/simcase/buckling_column.json)은 바닥을 고정하고
윗면에 100 MPa 압력을 준 20 × 20 × 200 mm 강철 기둥입니다:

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
                           "gauge_pressure": {"z1": "100 MPa"}, "mode_count": 2}},
  "mesh": {"element_size": "5 mm"},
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

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.supports` | 필수: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | 하중, `mechanics.elasticity3d`와 같음; 적어도 하나 필요 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 양의 하중 배수 몇 개, 1부터 100까지의 정수 |
| `mesh.element_size` | 필수 |

하중이 없는 문서는 풀이 전에 거부됩니다: "physics.buckling: a buckling study needs a load: give a traction, a
gauge_pressure or a body_force_density (each load factor multiplies them all)"(`physics.<name>`의 `E-KEY-MISSING`).
`mode_count`가 1보다 작거나 100보다 크면 그 경로의 `E-DOMAIN`이고, 메시의 자유 변위 성분보다 많아도 풀이 전에
`E-DOMAIN`입니다. `prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure`, `plane`은
`mechanics.elasticity3d`처럼 이름으로 거부합니다. 물리 항목에 둔 E·ν·ρ는 거부하고("takes it from materials.<m>"),
재료의 `mass_density`는 읽지 않습니다. 열 키(`stress_free_temperature`, `linear_expansion_coefficient`,
`prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`)는 거부합니다: "mechanics.buckling3d
takes no thermal prestress yet (a temperature field needs a coupled heat solve); give mechanical loads".

## 지지와 실행

지지, 그 거부, 강체 운동 규칙, 하중 검사(지지가 잡은 성분에 준 하중, 한 면에 두 하중, 한 평면이 아닌 면의 압력)는
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#지지)와 같습니다. 풀이 전에 러너는 인수분해하는 3D 역학 형식의 크기
상한(변위 미지수 100,000개, `E-MESH-COUNT`), 지지, 강체 운동 규칙, 하중, 모드 수를 확인합니다. 그다음 영역별 E·ν,
`prescribed_displacement = {(node, component): 0.0}`, 면 견인(게이지 압력 p는 그 평면 면의 견인 −p n), 체적력으로
엔진을 부릅니다. 실행과 이 직접 호출은 바이트까지 같은 배열을 줍니다. `simcase.solve_buckling3d(doc, mesh)`는 기존
메시나 그 읽어 들인 메시에서 풀고, `simcase.buckling3d_supports`와 `simcase.check_buckling3d`는 모드 도우미와 같은
꼴입니다.

엔진의 거부는 경로와 함께 `run`에 닿습니다: 양의 하중 배수가 `mode_count`보다 적으면(예를 들어 하나도 없는 인장
기둥) 엔진 문장과 함께 `physics.<name>.mode_count`의 `E-DOMAIN`("… no positive load factor: the prestress does not
compress any mode"), 0이거나 유한하지 않은 예응력은 `physics.<name>`의 `E-DOMAIN`, 그 밖의 엔진 거부는
`physics.<name>`의 `E-CONTRACT`("… the buckling solve failed: …")입니다.

## 결과

결과 형식은 `mechanics.buckling3d-result-v1`, 배치는 `buckling3d-p1-node-regions-v1`입니다. `fields.npz`에는 메시,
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

## 한계

- **선형 사면체는 굽힘에서 잠기므로 가는 부재의 하중 배수가 크게 나옵니다.** 예제 기둥(고정-자유 기둥의 세장비 약
  69)을 Euler 하중 π²EI/(4L²)(100 MPa에서 λ = 4.1123)와 비교한 extrude 경로의 첫 하중 배수(기록, 판정 아님):

  | `element_size` | 절점 | 사면체 | 첫 하중 배수 | Euler 대비 |
  |---|---|---|---|---|
  | 10 mm | 273 | 960 | 7.1041 | +72.8 % |
  | 5 mm | 1,681 | 7,680 | 4.9101 | +19.4 % |
  | 2.5 mm | 11,745 | 61,440 | 4.3117 | +4.85 % |

  첫 배수가 더 줄지 않을 때까지 두께 방향으로 메시를 줄인 뒤 믿으십시오. 엔진은 잠기지 않는 10절점 사면체를 받지만
  simcase의 3D 역학 메시는 선형뿐입니다.
- **열 예응력 없음.** 엔진은 온도장을 받지만, 문서가 그 온도장을 같은 메시의 열 풀이에서 얻어야 하고(연성 다중물리
  문서) 이 형식은 아직 그것을 꾸리지 않습니다. 기계 하중만 받습니다.
- 지지는 그 성분을 0으로 잡고, 예응력도 같은 지지로 풉니다. 가장 낮은 양의 하중 배수만 냅니다. 음의 배수는 하중을
  뒤집은 양의 배수이며 목록에 넣지 않습니다. 소변형률, 상수 등방 재료, 모든 계면 접합. 초기 결함이나 좌굴 후 경로는
  없습니다.
- 크기 상한은 `mechanics.modes3d`처럼 변위 미지수 100,000개입니다: 풀이가 강성을 인수분해합니다.
- 헤드리스 전용: Studio의 validate는 답하고 Studio의 mesh·run은 `mechanics.modes3d`처럼 거부하며, 결과를 다른 형식으로
  내보내지 않습니다.
