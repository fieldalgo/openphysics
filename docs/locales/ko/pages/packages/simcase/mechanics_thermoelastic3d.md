# 3D 구성 요소의 정상 열 후 열응력(`mechanics.thermoelastic3d`)

[English](../../../../../packages/simcase/mechanics_thermoelastic3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](mechanics_thermoelastic3d_tutorial.md)부터 보세요.

`mechanics.thermoelastic3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나에서 정상 열전도를 풀고, 풀이한 절점 온도로
같은 메시에서 소변형률 열탄성을 풉니다. 재료는 등방이거나 [직교이방성](#직교이방성-재료)입니다. [`thermal.steady3d`](thermal_steady3d.md)처럼 얇은 종류입니다.
형상, 메시 경로, 열 키는 같습니다. 여기에 바깥 면의 대류와 열유속,
[2D 영역 열탄성](mechanics2d.md#재료-영역과-이름-있는-경계)의 재료 상수, 두 가지 지지가 더해집니다.
풀이는 `galerkin.solve_steady_heat_3d`와
[`galerkin.solve_thermoelasticity_3d`](../galerkin/thermoelasticity3d.md)입니다. 결합은 단방향이라 역학이 열로
되먹임되지 않습니다. Studio의
[3D 모델](studio_3d.md#고체-역학열응력)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, thermal stress",
  "geometry": {"version": 1, "components": {"stack3d": {
    "dimension": "3d", "length_unit": "um",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "substrate", "thickness": 2, "material": "silicon"},
        {"name": "oxide", "thickness": 1, "material": "silicon_dioxide"},
        {"name": "top", "thickness": 1, "material": "silicon"}]},
      {"name": "via", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 2, "zmax": 3,
       "material": "copper"}]}}},
  "materials": {
    "silicon": {"thermal_conductivity": "150 W/(m K)", "youngs_modulus": "170 GPa", "poisson_ratio": 0.28,
                "linear_expansion_coefficient": "2.6 ppm/K"},
    "silicon_dioxide": {"thermal_conductivity": "1.4 W/(m K)", "youngs_modulus": "70 GPa", "poisson_ratio": 0.17,
                        "linear_expansion_coefficient": "0.5 ppm/K"},
    "copper": {"thermal_conductivity": "400 W/(m K)", "youngs_modulus": "120 GPa", "poisson_ratio": 0.34,
               "linear_expansion_coefficient": "17 ppm/K"}},
  "physics": {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
    "prescribed_temperature": {"z0": "300 K"},
    "convection": {"z1": {"heat_transfer_coefficient": "1000 W/(m^2 K)", "ambient_temperature": "300 K"}},
    "heat_source_density": {"via": "1e15 W/m^3"},
    "supports": {"z0": "fixed", "x0": "roller", "y0": "roller"}}},
  "mesh": {"element_size": "40 um"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_stress.json"))
result.displacement, result.stress, result.von_mises_stress   # (N, 3) m, (T, 3, 3) Pa, (T,) Pa
result.summary()["reaction_force_by_support"]                 # {"z0": {"unit": "N", "values": [...]}, ...}
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

## 형상과 메시

형상, [메시 경로](thermal_steady3d.md#메시-경로)(`meshine.extrude`, meshloom, builder), 경계 이름은
`thermal.steady3d`와 같습니다. 이름은 같은 [선택자 규칙](geometry_document.md#선택자-규칙동결)으로 풉니다.
- meshloom 경로: 태그, 이름 있는 경계 선택, 출처 이름, 형상 요소 id
- extrude 경로: `z0`, `z1`, `left`, `right`, `bottom`, `top` 가운데 하나
- builder 경로: 태그, 바깥 부분, 형상 요소 id

이 종류의 경계 키는 모두 바깥 면만 가리킵니다. 안쪽 이름은 말로 거절합니다. 예: "A support needs an outer face;
via.z0 is inside".

`simcase.build_thermal3d_mesh(document)`는 이 종류가 푸는 메시를 만듭니다. `simcase.solve_thermoelastic3d(doc, mesh)`는
그 메시나 그 메시의 [`mesh3d_from_arrays`](thermal_steady3d.md#이미-있는-메시에서) 읽기 결과에서 풀고, `simcase.run`과
비트까지 같은 결과를 메시 시간 없이 돌려줍니다. 다른 경로의 메시는 이름을 들어 거절하고,
구성 요소와 다른 물체의 메시도 거절합니다([견주는 것](thermal_steady3d.md#문서와-견주는-것)).

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.thermal_conductivity` | 재료 `m`인 모든 영역의 k > 0: 값 하나 또는 [재료 축을 따른 값 셋](thermal_steady3d.md#재료-축을-따른-열전도율) |
| `materials.<m>.youngs_modulus` | E > 0, 예: `"170 GPa"` |
| `materials.<m>.poisson_ratio` | 단위 없는 숫자, −1 < ν < 0.5(양끝 제외; 벗어나면 `E-DOMAIN`) |
| `materials.<m>.linear_expansion_coefficient` | 유한하고 부호 있음, 예: `"17 ppm/K"` |
| `materials.<m>.orthotropic` | 위의 마지막 세 상수 대신: [직교이방성 재료](#직교이방성-재료) |
| `physics.<name>.material_axes` | 직교이방성 영역과 열전도율이 값 셋인 영역의 `{region: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}`. 없으면 전체 좌표축 |
| `physics.<name>.stress_free_temperature` | 필수, 0 K보다 높은 절대 온도: 물체에 열변형률이 없는 온도 |
| `physics.<name>.prescribed_temperature` | `{경계: 온도}`; 양의 대류 계수가 온도를 고정하면 없어도 됨 |
| `physics.<name>.inward_heat_flux` | `{경계: W/m^2}`, **물체 안쪽이 양수** |
| `physics.<name>.convection` | `{경계: {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}` |
| `physics.<name>.heat_source_density` | 값 하나, 또는 메시한 영역에 대한 `{영역: 값}`; 없으면 열원 없음 |
| `physics.<name>.supports` | 필수: `{경계: "fixed" \| "roller"}` |
| `physics.<name>.element_order` | `1`(선형 사면체, 없을 때의 기본) 또는 `2`(10절점 사면체): [요소 차수](#요소-차수) |
| `physics.<name>.preconditioner` | `"diagonal"`(없으면 이 값) 또는 `"amg"`. 두 큰 풀이의 반복에 쓰입니다: [큰 모델](mechanics_elasticity3d.md#큰-모델과-amg-전처리) |
| `physics.<name>.check_resolution` | `true`(기본) 또는 `false`: [온도 검사](#온도-검사)를 할지; `false`는 `I-HEAT-RESOLUTION-SKIPPED` 한 줄을 남깁니다 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [지나치게 뻣뻣한 1차 요소](../galerkin/stress_recovery.md#문서에서)의 경고를 인정함. [작은 변형률 이론](mechanics_elasticity3d.md#작은-변형률-이론)의 `W-SMALL-STRAIN`도 같음. [얇은 판에 너무 긴 10절점 사면체](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)의 `W-P2-THIN-PLATE`도 같음. [좌굴하는 얇은 부품](#얇은-부품의-좌굴)의 `W-THERMAL-BUCKLING`도 같음 |
| `mesh.element_size` | 필수, `thermal.steady3d`와 같음 |
| `mesh.element_type` | `"hexahedron"`: 두 단계를 [육면체](mechanics_elasticity3d.md#육면체) 격자에서 풉니다. `element_order` 1이나 2(8절점이나 27절점)가 이때는 필수입니다 |

사용한 재료는 모두 네 상수, 또는 열전도율과 `orthotropic` 기록을 줍니다. 빠지면 `E-PROPERTY-MISSING`입니다. 예: "copper gives no thermal expansion
coefficient". 라이브러리 재료(`physmat:...`)는 이름을 들어 거절합니다. [수치를 옮기십시오](../../modeling/materials.md#라이브러리-재료를-문서에-넣기).

다음은 이름을 들어 거절합니다.
- physics 항목의 재료 상수
- `prescribed_displacement`, `traction`, `gauge_pressure`, `body_force_density`, `gravitational_acceleration`,
  `force`, `plane`: 이 종류는 아직 하중을 받지 않고, 열변형률만이 응력의 원천입니다.
- `outward_heat_flux`: 안쪽 규칙으로 거절합니다.
- 평균 팽창 계수와 체적 팽창 계수

열유속이나 대류의 이름이 메시의 면 태그이면 그 태그로 galerkin에 넘깁니다. 다른 이름(예: `domain.z1`)은 그
삼각형을 메시의 얕은 복사본에 내부 태그로 붙여 넘깁니다. 요약의 `boundary_tags`에는 메시 자신의 태그만 있습니다.
한 이름이 `inward_heat_flux`와 `convection`에 모두 있으면 그 면에 두 번 작용하고 둘이 더해집니다. 어느 풀이보다
먼저, `thermal.transient3d`의 규칙과 문구로 거절합니다.
- 고정 온도와 같은 이름: "…: z0 has a fixed temperature; a heat flux cannot act on a fully prescribed-temperature
  face"
- 다른 이름으로 고정 온도가 잡은 면: "…: z1 names faces that domain.z1 holds at a fixed temperature; a heat flux
  cannot act on a fully prescribed-temperature face"
- 한 면에 열유속이나 대류 이름 둘: "z1 and domain.z1 share faces; give each outer face one heat flux or convection
  key."

각각 그 이름의 경로에서 `E-CONTRACT`입니다.
고정 온도가 가진 면의 거부는 그 면 하나를 가진 고정 온도 이름 가운데 문서 순서로 첫 번째를 댑니다.
면 공유 거부는 그보다 먼저 읽힌 이름 가운데 첫 번째를 댑니다. 열유속 이름을 문서 순서로 읽은 다음 대류 이름을 읽으므로, 대류를 먼저 적은 문서도 열유속 이름을 받습니다.
메시 면을 하나도 고르지 않는 이름은 그 경로에서
`E-SELECTION-UNKNOWN`으로 거절하며, 경로는 한 번만 출력됩니다: "physics.s.convection.z0: selects no mesh face
(E-SELECTION-UNKNOWN)". 이 검사들은 `thermal.transient3d`와 `joule.steady3d`가 쓰는 `simcase.thermal3d_natural`의
것입니다.

열 조건이 없는 바깥 면은 단열이며
`physics.<name>.inward_heat_flux.<tag>`에 `I-DEFAULT-BOUNDARY`로 한 번 알립니다.

## 직교이방성 재료

이 종류와 [`mechanics.elasticity3d`](mechanics_elasticity3d.md), [`mechanics.hygrothermal3d`](moisture3d.md)는 서로 수직인 세 축 1, 2, 3을 따라 강성과 팽창이 다른
재료(예: 탄소섬유 층)를 받습니다. 한 재료로 만든 [0/90] 적층의 예입니다.

```json
{
  "openphysics": "0.3",
  "name": "Cross-ply laminate, cooled by 100 K",
  "geometry": {"version": 1, "components": {"laminate": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2},
    "background": {"material": null},
    "features": [{"name": "plies", "type": "layers", "z0": 0, "layers": [
      {"name": "lower", "thickness": 1, "material": "cfrp", "region": "ply_0"},
      {"name": "upper", "thickness": 1, "material": "cfrp", "region": "ply_90"}]}]}}},
  "materials": {"cfrp": {"thermal_conductivity": "1 W/(m K)", "orthotropic": {
    "youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"],
    "poisson_ratio": [0.3, 0.3, 0.45],
    "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"],
    "linear_expansion_coefficient": ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"]}}},
  "physics": {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "393 K",
    "prescribed_temperature": {"z0": "293 K"},
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "material_axes": {"ply_90": {"axis_1": [0, 1, 0], "axis_2": [-1, 0, 0]}}}},
  "mesh": {"element_size": "1 mm"}
}
```

- **기록**은 E₁, E₂, E₃, ν₁₂, ν₁₃, ν₂₃, G₁₂, G₁₃, G₂₃, α₁, α₂, α₃을 줍니다. ν₁₂는 축 1로 당길 때 축 2의 수축이므로
  ν₁₂/E₁ = ν₂₁/E₂입니다. 자료표의 ν₂₁은 ν₁₂가 아닙니다. 푸아송 비는 0.5를 넘을 수 있지만 |ν_ij| < √(E_i/E_j)이고 변형
  에너지가 양이어야 하며, 아니면 `E-DOMAIN`입니다. 팽창은 이 종류에 필수이고 `mechanics.elasticity3d`는 쓰지
  않습니다(`I-UNUSED-PROPERTY`). `thermal_conductivity`는 기록 밖에 두며, 값 하나 또는
  같은 축을 따른 값 셋입니다.
- **축**은 영역마다 줍니다. `axis_1`과 `axis_2`는 전체 좌표의 방향이고 길이는 상관없으며, 축 3은 둘의 외적입니다. 둘은
  수직이어야 합니다(코사인 1e-9 이하). 비스듬한 쌍은 고치지 않고 거부합니다. 축을 주지 않은 영역은 전체 좌표 x, y, z를
  쓰고 `I-DEFAULT-AXES`로 한 번 알립니다.
- **영역.** 같은 재료의 층들은 재료 이름을 가진 한 영역입니다. 따로 돌리려면 위 예처럼 층마다 `region`을 줍니다.
- **단위 셀에서.** `simcase material`은 [3D 균질화 문서](homogenization.md#결과를-재료로-쓰기)의 결과에서 미세구조의 기록을 만들어 줍니다. 셀의 재료가 열팽창과 열전도도를 주었으면 그것도 들어 있습니다.
- **섞어 쓰기.** 등방 재료와 직교이방성 재료를 함께 쓸 수 있습니다. 한 재료는 등방 상수와 기록 가운데 하나만 줍니다.
- **풀이 전에 이름을 들어 거부**하는 것: 물성마다 세 값이 아닌 기록(두 값 기록은 [판과 쉘](mechanics_shell.md)의 층),
  없는 영역이나 등방 영역(열전도율도 값 하나)의 축, 다른 3D 종류(고유진동수, 초기 응력이 있는 진동(`prestressed_modes3d`), 회전체
  진동(`rotating_modes3d`), 조화, 과도, 좌굴, 접촉, 소성, 초탄성, 위상 최적화, 과도 열응력)의 `orthotropic` 기록.
- **von Mises 응력**은 등방 재료의 척도이며 직교이방성 재료의 파손을 판단하지 못합니다. 이런 영역이 있는 실행의 요약은
  이를 알리고(`von_mises_note`) 사용한 축을 적습니다(`material_axes`). `stress`는 전체 좌표 성분이며, 이 배포판은 재료
  축 성분을 보고하지 않습니다.
- 일반 이방성 강성((6, 6) 행렬)은 [Python](../galerkin/anisotropic_elasticity3d.md)에서만 쓸 수 있습니다.
  [Studio](studio_3d.md#수분-팽윤-직교이방성-재료)에서 직교이방성 재료와 축을 만들고, 고치고, 풉니다.

## 지지

- `"fixed"`는 경계 모든 절점의 변위 세 성분을 0으로 잡습니다.
- `"roller"`는 법선 성분을 0으로 잡습니다. x, y, z 가운데 하나에 수직인 평면 한 장에서만 받으며, 메시에서
  판단합니다. 그 밖에는 말로 거절합니다. 예: "a roller needs one plane face normal to x, y or z; ball.surface is
  not one".
- 메시 면을 하나도 고르지 않는 지지는 그 경로에서 `E-SELECTION-UNKNOWN`으로 거절하며, 경로는 한 번만
  출력됩니다: "physics.stress.supports.x0: selects no mesh face (E-SELECTION-UNKNOWN)".
- 지지가 없는 바깥 면은 traction이 없으며 `physics.<name>.supports.<tag>`에 `I-DEFAULT-BOUNDARY`로 한 번
  알립니다. 태그의 면이 지지(열이면 열 조건)가 고른 면 안에 들면, 어느 이름으로 골랐든 그 태그는 지지된 것(열이면
  조건이 있는 것)으로 셉니다. `domain.z0`은 `z0`을 덮습니다. 면의 일부만 골린 태그는
  "boundary 'z0' is partly supported: 1 of 2 faces have no support; they are traction free"를 받습니다(열이면
  "… is partly insulated: n of m faces have no thermal condition"). TS5에서 `patch.z0`이 `z0`에 주는 것이
  이것입니다. 면은 `simcase.thermal3d.default_boundaries`가 세며, 지금은 이 종류만 이 함수를 부릅니다. 3D 열
  종류들은 아직 태그를 이름으로 비교합니다. `domain.z0`이라 부른 같은 면을 `thermal.steady3d`는 단열이라고 알리고
  이 종류는 알리지 않습니다.
- 두 지지가 잡는 절점은 잡힌 성분마다 한 번씩만 잡힙니다. 그 반력은 두 지지에 나눕니다:
  [지지별 반력](#지지별-반력).

**강체 운동 규칙.** 메시를 만든 뒤 어느 풀이보다 먼저, 지지가 메시의 모든 자유 운동을 막아야 하며 이를
정확히 셉니다. 사면체 면을 공유해 이어진 부분은 하중이 없으면 강체로만 움직입니다. 이동 셋과 회전 셋입니다.
부분이 하나면, 잡힌 (절점, 성분) 쌍에서 그 여섯 운동의 계수가 6일 때 잡힙니다. 모서리나 한 점에서만 만나는
부분들은 그 절점의 변위를 함께 쓰지만 그 모서리나 점을 축으로 돌 수 있으므로, 운동을 함께 셉니다. 부분마다
여섯, 공유 절점마다 묶고, 계수가 부분 수의 여섯 배일 때 잡힙니다. 운동을 하나라도 풀어 두는 지지는
`physics.<name>.supports`에서 `E-CONTRACT`로 거절합니다.
- "Supports leave stack3d free to move or turn in 3 independent ways (translation along x and y; rotation
  about z); fix one face, or add rollers on three faces, normal to x, y and z."
- 이동만 풀렸을 때: "Supports leave stack3d free to move or turn in 1 independent way (translation along y); hold one
  face along y, with a roller on a face normal to it."
- 부분들이 모서리나 한 점에서만 만날 때: "Supports leave c free to move or turn in 1 independent way (rotation about
  z): parts of it meet only along an edge or at a point; join them by a face, or support each part."

수는 풀린 독립 운동의 개수입니다. 면으로 이어진 부분마다 여섯에서 규칙이 계산한 계수를 뺀 값입니다(z0의 roller
하나는 3, z0와 x0의 roller는 1, 모서리에서 만나는 두 정육면체는 1, 모서리와 한 점에서 만나는 셋은 4).
괄호 안은 그 운동의 이름입니다. 회전은 축의 방향으로 부르며, 축이 지나는 위치는 말하지 않습니다. 한 몸체의 부분들은 목록
하나를 함께 쓰므로 이름이 수보다 적을 수 있습니다. 좌표축을 벗어난 방향은 "rotation about (0.707, 0.707, 0)"처럼 단위
벡터로 적습니다.

이름은 구성 요소의 이름입니다. 메시에 따로 떨어진 몸체가 여럿이면(공유 절점이 잇지 않으면), 풀린 몸체를 그
영역 이름으로, extrude 경로에서는 층 이름으로 부릅니다: "Supports leave membrane, a separate body of c, free to
move or turn in 6 independent ways (translation along x, y and z; rotation about x, y and z); fix one of its faces, or add rollers on three of its faces, normal to x, y
and z." 고정면 하나,
또는 x, y, z에 수직인 세 면의 roller가 상자를 잡습니다. 검사는 10 µm의 Studio 카드 1, 사면체 129,462개에서
0.19초 걸렸습니다(AVX-512 Xeon, Python 3.12, BLAS 스레드 하나, 2026-12-01).

**몸체마다의 온도.** 강체 운동 규칙 뒤, 어느 풀이보다 먼저, 따로 떨어진 몸체마다 온도가 정해져야 합니다.
`prescribed_temperature`의 절점이나, 계수가 양수인 `convection`의 면이 있어야 합니다. 둘 다 없는 몸체는 위와
같이 이름을 붙여 `physics.<name>.prescribed_temperature`에서 `E-CONTRACT`로 거절합니다:
"physics.s.prescribed_temperature: membrane is a separate body with no fixed temperature and no convection, so
its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by a face
to a body that has one." 그런 몸체가 여럿이면 한 메시지에 함께 부릅니다. 검사는
`simcase.thermal3d.check_anchors`(몸체는 `simcase.thermal3d.unanchored_bodies`가 찾음)이며, `thermal.steady3d`와
`joule.steady3d`도 같은 검사를 같은 문구로 부릅니다.

**풀이 뒤에는** 자유 성분에 남은 가장 큰 불균형 힘이 열하중의 절점 힘 크기(사면체들 가운데 가장 큰
3Kα|T − T₀|V^(2/3))의 1e-8 이하여야 합니다. 자유 운동을 거절하는 것은 풀이 전의 정확한 강체 운동 규칙이며, 이
안전장치는 수치적으로 실패한 풀이를 잡습니다. 모든 BLAS 코어에서 특이한 계를 알아내지는 못합니다. 계수 규칙을 끄면
모서리로 닿은 문서의 특이한 강성은 OpenBLAS의 기본(SkylakeX) 코어에서 자유 잔차가 하중의 0.47로 거절되고,
Haswell과 Zen 코어에서는 3.5e-14까지 풀려 결과가 돌아옵니다(AVX-512 Xeon, 2026-12-01). 잔차가 더 크면
`physics.<name>`에서 `E-CONTRACT`로 거절합니다: "physics.s: the elastic system is too
ill-conditioned to solve accurately (free residual 3.98e-07 of the load); the supports hold the body. A part
much longer than it is thick, or very thin layers, cause this: make the part shorter or thicker, or its layers
thicker." 열하중이 없으면(어디서나 T = T₀, 또는 모든 영역에서 α = 0) 크기는 0이고 u = 0을 돌려주며, 자유 잔차는
정확히 0이어야 합니다. 분모는 검증 문서들의 비를 본 뒤에 정했습니다. 그 문서들에서는 최대 3.8e-12입니다. 가는
부품은 이 선에 훨씬 가까이 갑니다(한계).

**풀지 않고 지지 확인하기.** 두 함수는 `solve_thermoelastic3d`처럼 문서와 메시를 받습니다. 메시는
`build_thermal3d_mesh`의 결과나 그것을 `mesh3d_from_arrays`로 다시 읽은 것입니다. 어느 함수도 아무것도 풀지
않습니다.

- `simcase.thermoelastic3d_supports(document, mesh)`는 지지마다 잡는 성분을 문서 순서의 지지 키로 돌려줍니다.
  고정 지지는 `("x", "y", "z")`를, roller는 그 면의 법선(예: `("x",)`)을 잡습니다. 면을 하나도 고르지 않는
  지지와, x, y, z 가운데 하나에 수직인 평면 한 장이 아닌 roller는 `run`과 같은 코드, 경로, 문구로 거절합니다.
- `simcase.check_thermoelastic3d_supports(document, mesh)`는 크기 경계를 넘는 메시(제한 사항 참고), 첫 함수가
  거절하는 것, 위의 강체 운동 규칙을 `run`과 같은 코드, 경로, 문구로 거절합니다. 모두 통과하면 `None`을
  돌려줍니다. `run`은 이 검사가 하지 않는 것을 하나 더 풀이 전에 거절합니다. 온도를 정하는 것이 없는
  몸체입니다(위).

```python
built = simcase.build_thermal3d_mesh(doc)
simcase.thermoelastic3d_supports(doc, built)       # {'z0': ('x', 'y', 'z'), 'x0': ('x',), 'y0': ('y',)}
simcase.check_thermoelastic3d_supports(doc, built) # None, 또는 run과 같은 DocumentError
```

### 지지별 반력

`reaction_force_by_support`(그리고 `result.reaction_force_by_support()`)는 지지마다 힘 벡터 하나를 문서의 키
순서로 줍니다. 두 지지의 면이 만나고 둘 다 그 성분을 잡으면 두 지지가 같은 (절점, 성분)을 잡습니다. 공유
모서리의 두 고정 지지, roller 법선 성분에서 고정 지지와 roller, 한 평면 위의 두 roller(형상 요소로 나뉜 면)가
그렇습니다. 값은 키 순서에 달리지 않습니다.

- **성분마다 따로** 그 성분을 잡는 지지들에서 읽습니다.
- **다른 지지와 잡힌 쌍을 공유하지 않는 지지**는 자기 절점의 반력 합을 받습니다. 이산 해가 자기 면으로 나르는
  힘이며, 응력이 균일하면 정확합니다(아래 C1, C3).
- **쌍을 공유하는 지지들**은 일관 경계 traction으로 읽습니다. [고정 온도 이름별 열률](thermal_steady3d.md#고정-온도-이름별-열률)과
  같은 규칙입니다. 성분마다, 그 지지들의 경계 삼각형마다 선형인 traction 장 t가 경계 질량 행렬을 곱하면 절점
  반력이 되게 하고(M t = r), 각 지지는 자기 면에서 적분한 t를 받습니다. 절점 반력만으로는 공유 절점의 힘이 두 면에
  어떻게 나뉘는지 알 수 없고, t는 힘이 면의 어디에 걸리는지에 따라 나눕니다.
- **합은 정확합니다.** 모든 지지의 합은 전체 반력이며 하중과 균형을 이룹니다(열변형률만이면 0). 두 지지가 함께
  고르는 면은 각 지지에 셉니다.

**결과 형식 v3 이전.** v3 이전 결과(`mechanics.thermoelastic3d-result-v2`, `-v1`)는 공유 쌍을 `supports`에서
앞선 지지에 한 번만 셌고, 다른 지지는 하나도 받지 않았습니다. 키를 바꾸면 정확히 공유 쌍의 반력만큼 옮겨
갔습니다. 볼록 모서리의 열률과 달리 공유 모서리에서 traction이 0으로 가지 않으므로, 그 반력은 h에 대략
비례해서만 줄었습니다. v2 요약은 그 값을 그대로 담으니 현재 값은 문서를 다시 실행해 얻습니다. `reaction_sign`
문구가 규칙을 적습니다.

### 얼마나 큰가

`studies/thermoelastic3d_shared_node_support_reactions.py`가 모든 사례를 다시 실행합니다(Linux, 코어 하나,
2026-12-04, 약 30초). 각 사례는 한 재료(E = 100 GPa, ν = 0.3, α = 10 ppm/K)의 단위 정육면체를 meshloom
경로로 풀고, 무응력 온도보다 100 K 높으며 다른 하중은 없습니다. 힘은 F0 = E α ΔT × 1 m² = 1e8 N 단위입니다.
"현재"는 실행이 보고하는 값으로, 모든 사례에서 두 키 순서의 값이 마지막 비트까지 같습니다. "v3 이전"은 그 지지의
키가 앞설 때와 뒤설 때의 이전 규칙 값입니다.

| 사례 | h (m), 사면체 | 지지, 성분 | 참조 | 현재 | v3 이전: 키 먼저 | 키 나중 |
|---|---|---|---|---|---|---|
| P: 두 상자 형상 요소로 `z0`을 `pad.z0`(x < 0.5)와 `rest.z0`으로 나누고 둘 다 roller, `z1`·`x0`·`y0`에도 roller. σzz = −E α ΔT 정확 | 0.25, 588 | `pad.z0`, z | 0.5 | 0.5(오차 2e-16) | 0.6074 | 0.3934 |
| | 0.125, 3,624 | | | 0.5(2e-15) | 0.5485 | 0.4517 |
| | 0.0625, 25,040 | | | 0.5(0) | 0.5242 | 0.4765 |
| S: `x0`와 `z0` 고정. 닫힌 해 없음(대칭으로 x0의 Fx = z0의 Fz) | 0.25, 506 | `x0`, x | — | 0.7305 | 0.7986 | 0.5920 |
| | 0.125, 3,349 | | | 0.7054 | 0.7410 | 0.6334 |
| | 0.0625, 22,642 | | | 0.6984 | 0.7180 | 0.6592 |
| D: `z0` 고정, `x0`·`y0` roller(위 예제의 꼴). 닫힌 해 없음 | 0.25, 506 | `x0`, x | — | 0.4249 | 0.4697 | 0.3441 |
| | 0.125, 3,349 | | | 0.4282 | 0.4501 | 0.3842 |
| | 0.0625, 22,642 | | | 0.4303 | 0.4406 | 0.4081 |
| C1: `x0`·`x1`(x), `y0`, `z0`에 roller. 공유 쌍 없음, σxx = −E α ΔT | 0.25, 두 순서 | `x0`, x | 1 | 1(오차 8e-16) | 같음 | 같음 |
| C2: 온도 상승 없음 | 0.25 | 모든 지지 | 0 | 0 | 0 | 0 |
| C3: P에서 `z0`을 roller 하나로 | 0.25 | `z0`, z | 1 | 1(오차 2e-16) | 같음 | — |

- 모든 사례에서 지지들의 합은 0에서 5e-15 F0 안이었습니다.
- 응력이 균일한 P에서 현재 값은 모든 크기에서 정확합니다. v3 이전 규칙은 각 반쪽을 21 %, 9.7 %, 4.8 % 어긋나게
  읽었고, 공유 반력의 관측 차수는 1.14, 1.02였습니다.
- S와 D에서 현재 값은 모든 크기에서 이전 두 값 사이에 있었습니다. 이전 두 값은 h = 0.0625 m에서도 S 0.059,
  D 0.033 F0 벌어져 있었습니다.
- 연구는 공유 반력을 반씩 나눈 값도 보고합니다(순서와 무관한 비교용). P에서 반쪽마다 최대 4e-4 F0 어긋나고,
  S에서 0.6953, 0.6872, 0.6886입니다. 실행이 보고하는 값은 아닙니다.

이것들은 잰 사례이며, 다른 형상과 메시에서의 오차는 이로부터 알 수 없습니다.

**S와 D의 수렴.** `--convergence`는 S와 D를 0.25에서 0.035 m까지 열한 크기(최대 23,383 절점)로 풀고, 0.0625 m
까지는 같은 사면체 위의 독립 scikit-fem P2 해(galerkin의 `crosscheck` extra)도 풉니다. x0 Fx / F0:

| h (m) | 0.25 | 0.125 | 0.0625 | 0.05 | 0.04 | 0.035 |
|---|---|---|---|---|---|---|
| D, 현재 값 | 0.4249 | 0.4282 | 0.4303 | 0.4312 | 0.4316 | 0.4315 |
| D, P2 x0 위 −∫σxx dA | 0.4436 | 0.4366 | 0.4348 | — | — | — |
| D, P2 반력, 공유 x 자유도를 z0에 / x0에 | 0.3997 / 0.4401 | 0.4154 / 0.4359 | 0.4241 / 0.4346 | — | — | — |
| S, 현재 값 | 0.7305 | 0.7054 | 0.6984 | 0.6984 | 0.6973 | 0.6966 |
| S, P2 반력, 공유 x 자유도를 z0에 / x0에 | 0.6459 / 0.7204 | 0.6669 / 0.7048 | 0.6801 / 0.6999 | — | — | — |

- D: 0.2에서 0.0625 m까지 값은 경향 없이 0.4282와 0.4306 사이를 오갔습니다. 이 쪽 앞부분에서 세 크기로 얻었던
  관측 차수 0.65는 이 흩어짐을 나타낸 것이지 수렴 속도가 아니었습니다. 0.05 m부터는 0.4314에서 2e-4 F0 안에
  머물렀습니다. 분할 규칙을 쓰지 않는 P2 응력 적분은 위에서 다가와 0.0625 m에서 0.4348이었고 아직 줄고
  있었습니다. 가장 고운 현재 값은 그보다 0.8 %, 0.0625 m의 값은 1.0 % 낮습니다.
- 공유 모서리는 D의 어려운 곳이 아닙니다. x0과 y0의 roller는 거울면이라, 거울상으로 D는 바닥이 고정된
  2 × 2 × 1 상자이고, z0과 x0이 만나는 모서리는 그 평평한 고정 면 안에 있어 traction이 매끄럽고 z0의 x
  traction은 x = 0에서 0입니다. 띠 x ∈ [0, 0.125]에서 z0의 x 힘은 0.047에서 0.0011 F0로 대략 h²처럼
  줄었습니다. z0의 x traction은 고정된 바닥이 자유 면과 만나 응력이 특이한 x1 근처에서 가장 큽니다. 마지막
  8분의 1, x ∈ [0.875, 1]이 0.035 m에서 힘의 39 %를 날랐습니다. 거기서는 크기마다 힘이 띠 사이를 최대
  0.1 F0 옮겨 다녔지만 x0의 합은 0.007 F0만 움직였습니다.
- S: 값은 크기에 걸쳐 0.034 F0, 0.0625에서 0.035 m까지 0.0018 F0 줄었고, 0.0625 m에서 P2 구간 안에 있었습니다.
  S의 두 지지는 모두 자유 면과 만나는 고정 면입니다. 거기서 고정 면 위 응력 적분은 쓸모 있게 수렴하지
  않았으므로(P2 0.882에서 0.743, P1 1.26에서 0.86), 여기서 S에는 분할 없는 참조가 없고 x0 Fx는 몇 % 안에서만
  알려져 있습니다.

**한 지지의 힘 읽기.** 지지들의 합은 정확합니다. 한 지지의 힘은 이산 해가 그 면으로 나르는 힘이며 그 해의 오차를
지닙니다. 그 오차는 고정 면이 자유 면과 만나는 곳에서 가장 크니, 거기 메시를 세분해 확인하십시오. 키 순서는 상관없습니다. v2나 v1 요약의 값은 공유 모서리의 힘을
한 지지에 담고 있을 수 있으니 현재 실행과 비교하십시오.

`tests/simcase/test_thermoelastic3d_shared_node_support_reactions.py`가 규칙을 지킵니다.
- 합과, 두 순서의 값이 마지막 비트까지 같음
- 공유 쌍 없는 지지는 절점 합과 같음
- P는 두 크기에서 정확함
- S와 D는 이전 두 값 사이에 있고, 세 크기 사이 변화가 줄어듦
- C1–C3

`tests/simcase/test_mechanics_thermoelastic3d.py`(TS1)는 이 분할을 독립적인 밀집 계산과 대조합니다.

## 요소 차수

`element_order: 2`는 두 단계를 모두 10절점 사면체로 풉니다. 같은 메시를 galerkin의 곧은 변 `QuadraticMesh3D`(메시
절점 뒤에 변마다 절점 하나)로 한 번 올립니다. 열 단계는 `galerkin.solve_steady_heat_3d(..., element_order=2)`이고,
고체는 모든 10절점 자유도의 온도를 받아 `QuadraticMesh3D`에서 `galerkin.solve_thermoelasticity_3d`로 풉니다. 그래서
열변형률이 사면체 안에서 2차로 변합니다. 없거나 `1`이면 선형 실행이고, 비트 단위로 바뀌지 않습니다.

- **면의 자유도를 모두 잡습니다.** 고정 온도는 그 면들의 꼭짓점과 변 절점을 모두 잡고, 지지도 그 면들의 꼭짓점과 변
  절점을 자기가 잡는 성분에서 모두 잡습니다. 선형 실행처럼 꼭짓점만 잡으면 그 사이 변 절점이 풀립니다.
- 강체 운동 규칙, 물체마다 온도가 정해지는지, 그 밖의 풀이 전 검사는 같은 면에서 선형 실행과 같습니다.
- **지지별 반력과 이름별 열률**은 10절점 반력에 [선형 규칙](#지지별-반력)을 그대로 씁니다. 다른 지지(이름)와 잡은
  자유도를 나누지 않는 지지는 그 면들의 자유도에 걸친 반력 합을 받습니다. 자유도를 나누는 지지들은 일관 경계
  견인력으로 읽는데, 이제 그것은 경계 질량 행렬이 반력을 주는 그 면들 위의 6절점 장입니다. 지지들의 합은 전체이고,
  키 순서는 비트 하나도 바꾸지 않습니다.
- **결과**: layout `thermoelastic3d-p2-node-tet-regions-v1`. `fields.npz`의 절점 배열(`node_coordinates`,
  `temperature`, 열률, `displacement`, 힘, `thermal_prescribed_node_ids`)은 모든 10절점 자유도를 담습니다.
  `tetrahedra`는 (T, 10)이고 꼭짓점 뒤에 변 (v0 v1), (v1 v2), (v2 v0), (v0 v3), (v1 v3), (v2 v3) 순입니다.
  `strain`과 `stress`는 galerkin의 사면체별 부피 평균이고, `heat_flux`는 각 중심의 −k grad T입니다. 요약에는
  `element_order`(문서가 주면 `1`도 되돌려 적음)와 `mesh.quadratic_nodes`가 더해지고, `minimum_temperature`와
  `maximum_temperature`는 모든 자유도에 대한 값입니다.
- **크기**: 10절점 미지수(모든 자유도 × 3)로 셉니다. 상한은 [선형 상한의 규칙](#한계)을 10절점 사면체로 푼 조밀한
  정육면체에 적용해 정했습니다(한계). 10절점 메시는 꼭짓점의 일곱에서 여덟 배쯤 자유도를 가지므로 `1`에서 도는 메시가
  `2`에서 거부될 수 있습니다: "mesh.element_size: 362,595 ten-node dofs × 3 = 1,087,785 displacement unknowns at element_order 2; the limit
  is 820,000. Use a larger mesh.element_size or element_order 1; …" (0.27 mm의 10 mm 정육면체).

## 실행

실행기는 메시를 한 번 만듭니다. 지지를 풀고 강체 운동 규칙을 확인한 뒤 `galerkin.solve_steady_heat_3d`를 풉니다.
전도율은 영역별로, 처방 절점은 절점 순서로, 열유속과 대류는 면 태그로 넘깁니다. 이어서 절점 온도를
`galerkin.solve_thermoelasticity_3d`에 넘깁니다. 이때 영역별 E, ν, α, 응력 없는 온도, 정렬한
`prescribed_displacement = {(node, component): 0.0}`를 함께 넘깁니다. 문서 실행과 이 직접 호출은 바이트까지 같은
배열을 줍니다.

정상 온도가 0 K 아래로 내려가면(예: 강한 바깥 방향 열유속) 열 풀이 뒤, 탄성 풀이 전에 `physics.<name>`에서
`E-DOMAIN`으로 멈춥니다: "physics.<name>: the steady temperature falls to … K, below 0 K; check the heat flux,
sources and convection".

부동소수점 범위를 벗어난 값은 돌려주지 않습니다. 유한하지 않은 정상 온도는 열 풀이 뒤에 거절합니다
("physics.<name>: the steady temperature is not finite; check the heat flux, sources and convection"). 유한하지
않은 열 변형률, 변위, 변형률, 응력, von Mises 응력, 반력은 탄성 풀이 전이나 뒤에 거절합니다("physics.<name>:
the thermal strain or the elastic solve is not finite; check linear_expansion_coefficient, youngs_modulus and the
temperatures"). 모두 `physics.<name>`에서 `E-DOMAIN`입니다. 열 풀이나 탄성 풀이의 다른 거절은 모두
`physics.<name>`에서 `E-CONTRACT`와 풀이기 자신의 문장으로 `run`에 닿습니다: "physics.stress: the steady heat
solve failed: heat solve failed the normalized heat balance tolerance"(카드에서 열전도율 1e300 W/(m K)), 또는
"… the elastic solve failed: …".

## 온도 검사

`element_order` 1에서 정상 열 풀이는 [`thermal.steady3d`](thermal_steady3d.md#메시-검사)의 검사를 같은 한계와 문장으로 받습니다.
열원이 요소 하나 안에서 온도를 휘게 하는 곳의 `W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER`, 그리고 같은 메시에서 2차 요소로 열을
다시 풀어 부품 전체와 영역마다 가장 높고 낮은 온도를 견주는 `W-HEAT-RESOLUTION`입니다. 실행의 변위와 응력은 이 온도에서 나옵니다.
경고가 나면 변위와 응력도 틀리며, 얼마나 틀리는지는 경고가 말하지 않습니다. 경고가 말한 곳을 세분해 다시 실행하십시오.
검사는 결과 배열을 비트까지 하나도 바꾸지 않고, 풀이 시간에 들지 않습니다.

- **모서리나 꼭짓점으로만 닿은 물체**가 넘기는 열은 메시에 따라 다르며, `W-CONTACT-WITHOUT-AREA`가 [알립니다](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체).
- `check_resolution: false`는 `W-HEAT-RESOLUTION`을 끄고 `I-HEAT-RESOLUTION-SKIPPED` 한 줄을 남깁니다. 사면체가 90,000개를 넘으면
  `W-CHECK-FAILED`를 남기고, 재료 축을 따른 전도도는 견주지 않습니다. `thermal.steady3d`와 같습니다.
- `element_order: 2`(열 풀이가 이미 2차), 육면체, 결합이 온도를 주는 경우(그 온도를 푼 항목에 검사가 있음)에는 하지 않습니다.
- 무작위 문서 200건(핀 달린 판, 판 위 칩, 층 쌓기; 시드 130, 2027-01-02)을 두 번과 네 번 세분한 메시의 같은 문서에 견주어
  판정했습니다. 온도가 5 % 넘게 틀린 73건 중 72건이 이제 경고합니다(`W-HEAT-RESOLUTION` 41건, `W-SOURCE-RESOLUTION` 31건).
  놓친 1건은 가장 낮은 온도가 상승의 8.3 % 낮은 칩입니다. 2 % 안으로 판정된 45건 중 `W-HEAT-RESOLUTION`을 받은 것은 없고,
  기준이 없던 `W-SOURCE-RESOLUTION`은 그 45건 중 2건에서 났고, 그중 1건은 층 안의 온도가 폭의 25 % 낮았습니다([한계](#한계)). 200건 모두 결과 배열의 비트가 같았습니다.
- 고체 경고 없이 변위나 응력이 5 % 넘게 틀린 69건 중 15건은 온도가 틀렸고 이제 경고합니다. 35건은 온도가 맞다고 판정되었고 여전히 경고를 받지 않습니다([한계](#한계)).
- 검사는 실행의 중앙값 13 %, 메모리는 많아야 120 MB였습니다.
- 실행의 1.5배라는 시간 한계는 등록했으나 미충족입니다. 부하 아래 잰 200건 중 1건이 2.2배였습니다.
- 그 실행을 뒤에 따로 재면 0.22–0.39배였습니다.

## 결과

결과 형식은 `mechanics.thermoelastic3d-result-v3`(공유 지지 쌍을 나누기 전은 v2: [지지별 반력](#지지별-반력), 공유 열 모서리를 나누기 전은 v1: [3D 정상 열](thermal_steady3d.md#고정-온도-이름별-열률)), layout은 `thermoelastic3d-p1-node-tet-regions-v1`입니다.
`summary.json`에는 다음이 들어 있습니다.
- `thermal.steady3d`의 공통 머리, 필드 지도, 경로, 영역, 재료, 메시
- 되돌려 적은 입력: `stress_free_temperature`, `prescribed_temperature`, `inward_heat_flux`, `convection`,
  `heat_source_density`, `supports`
- 다음 값

| 요약 키 | 뜻 |
|---|---|
| `minimum_temperature`, `maximum_temperature`, `minimum_thermal_conductivity`, `maximum_thermal_conductivity`, `generated_heat_rate`, `outward_reaction_heat_rate`, `reaction_heat_rate_by_boundary` | `thermal.steady3d`와 같음([다른 이름과 모서리를 공유하는 이름](thermal_steady3d.md#고정-온도-이름별-열률)) |
| `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | 열유속 면과 대류 면으로 물체 밖으로 나가는 W |
| `heat_rate_imbalance`, `relative_conservation_residual` | 열유속과 대류를 넣은 열 수지(잔차는 큰 메시에서 1e-10을 넘을 수 있음: [반올림 바닥](../galerkin/thermal3d.md)) |
| `thermal_prescribed_nodes`, `prescribed_dofs` | 고정 온도로 잡은 절점 수(`thermal_prescribed_node_ids`), 고체에 잡은 (절점, 성분) 쌍의 수(`prescribed_node_ids`, `prescribed_components`) |
| `maximum_displacement`, `maximum_displacement_node`, `maximum_displacement_position` | 가장 큰 절점 \|u\|(m), 그 절점(같으면 첫 번째), 그 위치(m) |
| `maximum_von_mises_stress_by_region` | 영역마다 사면체별 von Mises 응력의 최댓값(Pa) |
| `reaction_force_by_support` | `{지지: {"unit": "N", "values": [Fx, Fy, Fz]}}`, 지지가 물체에 가하는 힘; 지지들의 합이 `reaction_force` |
| `reaction_moment_by_support` | `{지지: {"moment": {"unit": "N m", …}, "about": {"unit": "m", …}}}`: 지지 면의 도심 `about`에 대한 지지 견인력의 모멘트. 힘과 함께 어느 점에 대해서도 하중과 평형을 이룸 |
| `reaction_sign` | 부호 규약을 글로 적은 것: "reaction_force: force the support exerts on the body, positive along each axis; a prescribed (node, component) that two supports hold is split between them by the consistent boundary traction" |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | 전체 반력, 가한 힘과 반력의 합, 자유 성분의 최대 잔차(N) |
| `rounding` | `checked`와, 반올림이 변위와 변형률을 아직 얼마나 움직였을 수 있는지의 상대값([가늘고 긴 물체의 반올림](../galerkin/elasticity3d.md#가늘고-긴-물체의-반올림)). `checked`가 false이면 숫자는 null이고 인쇄되는 보고에도 적습니다 |

`fields.npz`에 들어 있는 배열:
- 메시: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`
- 열 단계: `temperature`, `heat_flux`, 열률 `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`,
  `outward_prescribed_heat_rate`, `outward_convective_heat_rate`, 그리고 `thermal_prescribed_node_ids`와
  `prescribed_temperature`
- 고체: `displacement`(N, 3), galerkin이 돌려주는 대로의 전체 `strain`과 `stress`(T, 3, 3; 텐서 전단, 인장
  양수), `von_mises_stress`(T,), 힘 `applied_force`, `reaction_force`, `residual_force`(N, 3)
- 잡힌 성분: `prescribed_node_ids`, `prescribed_components`

다른 형식으로 내보내기는 이 layout을 지원하지 않는다며 거절합니다. `fields.npz`를 읽습니다.

## 검증

`tests/simcase/test_mechanics_thermoelastic3d.py`에는 구현 전에 정한 확인이 있습니다.

| 확인 | 경우 | 기준 | 측정 |
|---|---|---|---|
| TS1 | 위 문서(3D 보기 카드 `model3d-via-stack.json` "Via in a layer stack, version 1 geometry"에 고체 역학을 더함, meshloom 경로 사면체 1132개)를 `simcase.run`으로 풀어, 열 풀이와 `solve_thermoelasticity_3d`를 직접 부른 결과와 비교. `mesh3d_from_arrays` 읽기 결과에서 `solve_thermoelastic3d`로도 비교 | u, σ, 반력의 SHA-256이 같음 | 같음 |
| TS2 | 재료 하나, 균일 350 K, 300 K에서 응력 없음, x0·y0·z0의 roller(3-2-1). extrude, meshloom, builder 경로에서 u = αΔT(x − x₀)와 비교 | \|u − u_ref\| ≤ 1e-10 상대, \|σ\| ≤ 1e-6·EαΔT | 약 2e-15와 7e-15 |
| TS3 | 열원 Q = 1000 W/m³를 직접 준 [전원 막대](../galerkin/electrothermomechanical_3d.md)(z 방향 막대, k = 2 W/(m K), z0 300 K, z1 h = 20 W/(m² K) 대류), ν = 0, 두 끝과 네 옆면의 roller. 50, 25, 12.5 mm에서 σ = E(ε − αθ I)(ε_zz = α(θ − θ 평균))와 끝 힘 ±Eα·θ 평균·A = ±7 kN에 비교 | 가장 고운 크기에서 σ ≤ 15 %, u ≤ 5 %, 끝 힘 ≤ 3 %, 감소 | σ 22.3, 12.0, 6.2 %; u 3.2, 0.88, 0.18 %; 힘 3.1, 0.77, 0.19 % |
| TS4 | 이동이나 회전을 풀어 두는 지지 네 가지: z0의 roller; z0과 x0의 roller; 네 옆면의 roller; 두 끝의 roller. 그리고 `linear_expansion_coefficient` 없는 재료와 ν ∈ {0.5, −1, 0.7, −1.5} | 어느 풀이보다 먼저 말로 거절 | 4/4, 두 거절 모두 |
| TS6 | 10 mm 강철 정육면체(E 200 GPa, ν 0.3, α 12 ppm/K), 균일 350 K, 300 K에서 응력 없음, x0, x1, y0, y1, z0에 roller, extrude와 meshloom 경로, σ_xx = σ_yy = −EαΔT/(1 − ν), σ_zz = 0, ε_zz = αΔT(1 + ν)/(1 − ν), von Mises EαΔT/(1 − ν), 반력 ±\|σ_xx\|A에 비교 | 각각 ≤ 1e-9 상대 | ≤ 9.5e-15 |

오차는 galerkin 전원 막대 시험처럼 정규화합니다. 응력은 \|σ_zz\| = 2.8 MPa로, 변위는 최대 축 변위로, 힘은 끝
힘으로 나눕니다.

### 10절점 사면체(element_order 2)

구현 전에 등록했습니다(2026-12-15). `tests/simcase/test_mechanics_thermoelastic3d_p2.py`와
`tests/simcase/test_crosscheck_skfem_thermoelastic3d_p2.py`가 이를 담고, 시험 파일에 넣기에 큰 셋은
`studies/thermoelastic3d_p2.py`가 담습니다. 충족하지 못한 등록 기준은 시험이 값을 출력만 하고 단언하지 않으며, 아래에
숫자와 함께 적었습니다.

**사례 L**(닫힌 해). z 방향으로 층을 쌓은 폭 2 mm의 상자입니다. L1은 높이 4 mm의 강철 한 층(k 50 W/(m K), E 200 GPa,
ν 0.3, α 12 ppm/K)에 균일 열원 2e8 W/m³, L3은 1 mm 층 셋(E 170, 5, 120 GPa, ν 0.28, 0.35, 0.34, α 2.6, 50, 17 ppm/K,
k 150, 0.3, 400 W/(m K))에 가운데 층만 5e7 W/m³입니다. z0에서 T = 300 K, z1에서 300 K로 2000 W/(m² K) 대류, 응력 없는
온도 300 K, x0, x1, y0, y1, z0에 roller. 그러면 θ = T − 300 K는 z에 대해 조각별 2차이고, u_x = u_y = 0,
σ_xx = σ_yy = −Eαθ/(1 − ν), σ_zz = 0, u_z = ∫ αθ(1 + ν)/(1 − ν) dz이며, x0이 F = −∫σ_xx dA를 받습니다. 두 경로,
element_size 1, 0.7, 0.5, 0.35, 0.25 mm. e_T와 e_u는 모든 자유도의 가장 큰 절점 오차(가장 큰 상승분과 |u_z|에 대한
비)이고, e_σ는 사면체마다의 응력을 정확한 부피 평균과 비교한 부피 가중 L2 오차, 기울기는 다섯 크기에 대한 최소제곱입니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| TQ0: element_order 없음 또는 `1`을 선택 도입 전 main과 비교(TS1, XS4, 두 경로의 TS6, 0.5 mm의 L1) | 모든 `fields.npz` 배열과 `summary.json` 동일(시간과 되돌려 적은 키 제외) | 동일 |
| TQ1: `2`에서 TS2(세 경로)와 TS6(두 경로) | TS2, TS6의 기준 | 충족 |
| TQ2(L1), TQ3(L3), P2 | 모든 크기에서 e_T ≤ 1e-9, 중심 열유속 1e-8 이내 | ≤ 1.7e-12, ≤ 5.4e-12 |
| | e_σ(0.25 mm) ≤ 1e-2(L3 2e-2) | L1 1.1e-4, 9.3e-5; L3 1.5e-3, 1.5e-3 |
| | e_σ 기울기 ≥ 1.7 | L1 2.08(extrude), **1.54(meshloom, 미충족)**; L3 2.08, 2.35 |
| | e_u(0.25 mm) ≤ 1e-3 | L1 1.4e-5, 2.2e-5; **L3 1.49e-3, 2.05e-3(미충족)** |
| | e_u 기울기 ≥ 2.5 | L1 2.91, **2.26(meshloom, 미충족)**; L3 2.94, 2.76 |
| | e_F(0.25 mm) ≤ 1e-2 | ≤ 3.6e-12 |
| TQ2, TQ3, P1 | e_σ 기울기 ≥ 0.8 | L1 0.97, **0.72(meshloom, 미충족)**; L3 **0.75(extrude, 미충족)**, 0.98 |
| | e_u 기울기 ≥ 1.7 | L1 2.02, **1.62(meshloom, 미충족)**; L3 1.78, 1.84 |
| TQ2, TQ3 | 0.25 mm에서 e_σ P2 ≤ e_σ P1 / 5 | 충족: L1 1.1e-4 대 2.9e-2, 9.3e-5 대 2.0e-2; L3 1.5e-3 대 5.0e-2, 4.3e-2 |
| TQ4: 같은 메시에서 scikit-fem `ElementTetP2` 열과 `ElementVector(ElementTetP2)` 고체(40 µm의 card 1, 25 mm의 발열 막대, 0.5 mm의 L3; 0.1 m의 card 2는 연구 스크립트) | 모든 자유도의 T와 u, 부피 평균 응력, 지지별 반력, 이름별 열률, 대류·유속 열률 ≤ 1e-9 | ≤ 2.3e-11(card 2 ≤ 1.3e-11) |
| TQ5: `2`에서 사례 P, h 0.25, 0.125 m | pad.z0 F0/2가 1e-12 F0 이내, 합 0, 키 순서가 비트를 바꾸지 않음 | 충족 |
| TQ6: 실행 대 galerkin 직접 호출, 그리고 메시와 그 읽어 들인 메시 | 같은 바이트 | 동일 |
| TQ7: element_order 0, 3, 1.5, "2", true; 10절점 상한을 넘는 메시 | 메시 전에 경로에서 거부; 풀이 전에 `E-MESH-COUNT` | 충족 |
| TQ8(연구): TS5의 띠 | 0.4 mm에서 P2 곡률 오차 ≤ 10.05 %(P1의 절반) | 1.23 %(P1 20.07 %); 0.2 mm에서 1.07 % |
| TQ9, 실행 전 2026-12-23에 등록: L1 meshloom, 0.85, 0.6, 0.42, 0.3, 0.21 mm, 평균 사면체 크기(평균 부피의 세제곱근)에 대한 기울기 | P1 e_σ ≥ 0.8, e_u ≥ 1.7; P2 e_σ ≥ 1.7, e_u ≥ 2.5 | P1 0.95, **1.65(e_u, 미충족)**; P2 1.82, 2.56 |
| TQ10, TQ9와 함께 등록: L3 extrude P1, 1 mm 층을 나누어떨어지게 하는 크기(0.5, 0.25, 0.125 mm) | e_σ 기울기 ≥ 0.8 | 0.83 |
| TQ11, TQ9와 함께 등록: L3 P2, 0.18 mm | e_u ≤ 1e-3 | 4.1e-4(extrude), 8.3e-4(meshloom) |

- meshloom 경로는 크기 사이에서 사면체를 반으로 나누지 않습니다(L1 P2에서 다섯 크기에 걸쳐 자유도 1,646개에서
  10,872개). 그래서 그 기울기는 고르지 않은 사다리에 기댑니다. L1에서 가장 고운 크기의 오차는 기준을 충족합니다.
- 위에 굵게 적은 기울기는 오차를 `element_size`와 견주는데, 메시가 그 크기를 그대로 따르지 않습니다(2026-12-23 측정). meshloom의 L1에서는 `element_size`가
  4배 줄 때 평균 사면체 크기는 3.4배 줄어듭니다. L3 extrude에서는 1 mm 층의 요소가 0.7 mm와 0.5 mm에서 모두 두 개라 두 단계 사이에서 e_σ가
  커집니다. TQ9–TQ11은 이 어긋남 없이 다시 확인한 것이며 위의 행을 대신하지 않습니다. TQ9의 P1 e_u는 여전히 문턱보다 작습니다. 불규칙한 메시의
  최대 절점 오차이며, 모자라는 까닭은 가려내지 못했습니다. TQ9–TQ11은 시험이 아니라 따로 돌린 측정입니다.
- L3에서는 단단한 구리와 규소가 무른 가운데 층 위에 있습니다. 0.25 mm의 변위 오차는 가장 큰 |u_z|의 1.5e-3과 2.0e-3으로
  등록한 1e-3보다 크지만, 등록한 속도로 줄어듭니다(기울기 2.94, 2.76).
- TQ5의 첫 실행에서 지지별 분할이 키 순서에 따라 마지막 비트에서 달랐습니다(지지가 나열한 순서로 면을 조립했기
  때문). 이제 정해진 순서로 조립하고, TQ5를 충족했습니다.
- 판별력은 결함 주입으로 등록했고, 판정 때 한 번 돌렸으며 커밋하지 않았습니다. 임시 결함 넷이 모두 등록 기준에서
  실패했습니다. 지지가 면의 꼭짓점만 잡으면 TQ1(TS6), TQ2, TQ3, TQ4, TQ5, TQ6이 실패했고, 고정 온도가 꼭짓점만 잡으면
  모든 실행이 galerkin 진입에서 거부되었습니다. 고체가 꼭짓점 온도만 받으면(사면체마다 선형인 열변형률) TQ2, TQ3, TQ4가
  실패했고, 지지별 힘을 꼭짓점에 몰아 준 반력과 선형 경계 질량으로 읽으면 지지들이 자유도를 나누는 card 1의 TQ4가
  실패했습니다.

**TS5(연구, 기록만, 기준 없음).** `tests/simcase/test_mechanics_thermoelastic3d_study.py`는 ν = 0, ΔT = 50 K인
세 층 띠의 4분의 1을 모형화합니다.
- 층: 두께 0.3, 0.4, 0.3 mm; E = 200, 70, 120 GPa; α = 12, 23, 17 ppm/K
- 크기 10 × 1 mm. x0과 y0은 대칭 roller이고, 바닥의 0.5 × 0.5 mm 조각에 roller가 있습니다.

윗면에서 맞춘 곡률을 `refsol.bimetal.curvature`(0.3910 1/m)와 비교합니다.

| 요소 크기 | 사면체 | 곡률 오차 |
|---|---|---|
| 0.4 mm | 2346 | 20.1 % |
| 0.2 mm | 10805 | 9.1 % |
| 0.1 mm | 67475 | 3.1 % |

관측한 기울기는 1.34입니다. 통과를 주장하지 않습니다.

### 직교이방성 재료의 검증

`tests/simcase/test_anisotropic3d_documents.py`와 `test_crosscheck_skfem_anisotropic3d_documents.py`입니다. 기준과 메시는
구현 전에 정했습니다(2026-12-23). 물성은 위 예의 탄소섬유이고 오차의 분모는 기준값의 최대 크기입니다.

| 경우 | 기준 | 측정 |
|---|---|---|
| 기록에 등방 상수를 넣은 문서와 등방 문서, 두 종류, 메시 경로 셋 | ≤ 1e-11 | 5.3e-15 |
| 문서와 같은 메시에서 직접 부른 galerkin: 등방 층과 30° 돌린 층, 두 종류, `element_order` 2 포함 | 비트 동일 | 동일 |
| 여섯 면을 고정하고 100 K 가열한 상자, 축을 [1, 2, 3] 둘레로 0.7 rad 회전, −C α ΔT와 비교 | ≤ 1e-9 | 1.1e-15 |
| 섬유 방향과 직각 방향 인장: E₁, E₂와 푸아송 비 | ≤ 1e-9 | 4e-15 |
| [0/90] 적층(1 mm 두 층, 변 40 mm)을 100 K 식힌 곡률 ±1.2576 1/m, `element_order` 2 | ≤ 1 % | 0.18 % |
| 같은 메시의 scikit-fem 약형식, 1차와 10절점(수렴의 근거는 아님) | ≤ 1e-9 | 1.3e-14 |
| 축 뒤바꿈, 회전 무시 | 가열 상자가 검출 | 23 %, 12 % 차이 |
| 전단 계수의 순서 뒤집기 | 아래 참조 | 9.3 % 차이 |

지지는 면 전체를 잡으므로 적층은 가운데 아래에 무른 받침을 둔 1/4 판으로 풀었고, 받침의 영향은 오차에 들어 있습니다.
전단 순서의 결함은 가열 상자나 적층이 잡는 것으로 등록했지만 그럴 수 없습니다. 직교이방성 재료의 C α에는 전단 계수가
없고, 적층의 곡률도 첫 차수에서는 전단 계수와 무관합니다. 비스듬한 견인력을 받는 층을 기준 강성과 비교하면 잡히며, 이
검사는 측정한 뒤에 더했습니다. 직교이방성 재료가 없는 문서의 결과는 전과 비트까지 같습니다(문서 42개).

### 독립 참조: 같은 메시 위 scikit-fem

`tests/simcase/test_crosscheck_skfem_thermoelastic3d.py`는 `simcase.run`으로 실행한 이 종류를 같은
메시 위 scikit-fem과 비교합니다. 검사는 측정 전에 정했습니다. scikit-fem이 열 단계(`ElementTetP1`)와
고체(`ElementVector(ElementTetP1)`, 사면체별 λ와 μ, 사면체 평균 열변형률 하중)를 조립하고 둘 다
풉니다. 고체는 scikit-fem 자체 온도를 씁니다. 계수는 문서에서 가져오고, 지지와 면은 좌표로
찾습니다. 고정 면은 세 성분을, roller는 법선 성분을 잡습니다. 반력은 잡힌 성분에서 K u − f이며,
엔진과 같은 부호를 씁니다. 두 지지가 같은 성분을 잡으면 참조 도구가 경계 질량 행렬에서 P1
표면력을 독립적으로 구해 각 면에서 적분합니다. 두 도구는 같은 이산화를 사용합니다.

| 경우 | 지지 | 판정(따로 적지 않으면 1e-9) | 결과 |
|---|---|---|---|
| XS1, 40 µm 카드 1 | z0 고정, x0과 y0 roller | u, 사면체별 응력, 지지별 반력, T, z0 열전달률, 대류 열전달률 | 통과(1.6e-13 이하) |
| XS2, 25 mm 가열 막대 | 여섯 면 모두 roller | 같은 양 | 통과(8.6e-13 이하) |
| XS3, 40 µm 카드 1 | x0, y0, z0 roller(3-2-1) | u, 응력, T, 열전달률 | 통과(1.6e-13 이하) |
| XS3, 검사 (c) | | 지지별 반력, 가장 큰 지지 반력에 대한 비 | 등록한 대로 **실패**(0.32에서 1.2). 이제 보고만 |
| XS3-n | | 잡힌 모든 성분의 노드 반력, 각 도구에서 지지별 합을 그 도구의 가장 큰 노드 반력과 비교(1e-12) | 통과(1.53e-13, 2.33e-14 이하) |
| XS4, 0.1 m 카드 2 형상(builder 경로), z1으로 100 W/m², 열원 없음 | z0 고정, z1 roller | u, 응력, 지지별 반력, T, z0 열전달률, q A에 대한 열유속 열전달률 | 통과(3.2e-13 이하) |
| XS5, 모서리 또는 한 점에서 만나는 1 mm 강철 정육면체 두 개 | 첫 정육면체의 x0 고정 | x0 제거 후 scikit-fem 강성 행렬의 영모드 개수와 실행 거부에 표시된 자유 운동 개수의 정확한 일치 | 모서리 1개, 점 3개 |

2026-12-04에 기존 XS1(c) 참조는 공유 구속 성분을 첫 지지에 귀속해 결과 형식 v3와 비교했을 때
최대 상대 차이 1.693e-2로 실패했습니다. 같은 정규화와 기준 1e-9로 v3 검사를 재측정 전에
등록했습니다. 표면력을 독립적으로 적분한 뒤 상대 차이는 z0에서 9.60e-14, x0에서 9.33e-14,
y0에서 4.31e-14였습니다.

XS3에서는 축마다 roller 하나가 잡고 열 하중이 스스로 평형이므로, 지지마다 순반력은 정역학상
0입니다. 두 도구 모두 노드 반력 1.7e-6 N에 대해 약 1e-20 N을 줍니다. 검사 (c)는 이 반올림 오차로
나누었으므로 통과할 수 없었습니다. XS3-n은 그 결과 뒤, 측정 전에 등록했습니다. 노드 반력 비교는
XS1(9.1e-14)과 XS2(8.2e-13)에서도 보고합니다.
XS4의 첫 실행 전에 열전달률 기준의 정규화 값을 바로잡았습니다. 원래는 발생 열이었는데, 열원이 없는
경우에는 0이므로 이제 발생 열 + |q A|입니다. XS1–XS3에는 열유속이 없어 값이 바뀌지 않았습니다.

## 얇은 부품의 좌굴

양 끝이 벌어질 수 없는 얇은 부품은 충분히 더워지면 좌굴합니다. 곧, 옆으로 휘어 나옵니다. 이 종류의 선형 풀이는 이를 모릅니다.
두 벽 사이의 40 × 8 × 0.5 mm 구리 띠는 약 30 K 더워지면 좌굴하고, 60 K에서는 약 0.6 mm 튀어나오는데 실행이 내는 값은
0.006 mm입니다. 양 끝이 고정된 띠에서는

ΔT = (π²/3) (t/L)² / α, t는 두께, L은 잡히지 않은 길이, α는 열팽창 계수입니다.

이것이 실행의 온도보다 낮은 곳에서 일어나면 실행은 `physics.<이름>`에서 `W-THERMAL-BUCKLING`을 냅니다. 메시지는 부품이 휘어 나오기
시작하는 온도 변화, 가장 많이 휘는 곳, 할 일을 적습니다. 한 끝을 미끄러지게 하거나, 부품을 두껍게 또는 짧게 하거나, 온도 변화를
줄이십시오. 경고가 있든 없든 결과는 선형 풀이 그대로입니다.

- **찾는 방법.** 실행은 바깥 면마다 그 아래 고체의 두께를 재고 그곳의 압축을 봅니다. 열 배 넘게 무른 재료 옆의 층은 따로 세므로,
  실리콘 속이나 패드 위의 얇은 구리도 찾습니다. 두 막대 사이의 목은 경첩처럼 굽으므로, 단이 져 이어진 얇은 부품들은 하나로도
  셉니다. 얇은 부품이 충분히 눌릴 때만 다시 풉니다. 실행의
  `element_order`와 `mesh.element_type`이 무엇이든 같은 메시의 10절점 사면체로 첫 좌굴 계수를 구합니다. 4절점 사면체는 여기에 쓸 수
  없습니다. 위의 띠를 4–0.5 mm 요소에서 827–120 K에 좌굴시키며, 10절점은 31.6–30.7 K입니다. 부품이 좌굴하는 모양에 비해 요소가 너무
  길면 요소를 둘로 나누어 계수를 다시 구합니다.
- **납작한 요소.** 얇은 판의 요소가 두께보다 훨씬 길면 10절점 요소도 너무 뻣뻣합니다. 네 변을 잡은, 폭이 두께의 1,000배인 판에서 한 변에
  요소가 20개면 계수가 1.9배, 8개면 30배 크게 나옵니다. 검사는 이 한계를 알고 있어 «많아야 약»("at most about")이라고 적거나, 좌굴을
  확인하지 못했다고 알립니다.
- **계수가 곱하는 것.** 온도 변화 T − `stress_free_temperature`뿐이며, 물체의 모든 곳에 똑같이 곱합니다.
  [유체의 힘](multiphysics_document.md#유체가-부품을-미는-힘)은 그대로 둡니다. 그 힘만으로 부품이 좌굴하면 메시지가 그렇게 적습니다.
  [`mechanics.buckling3d`](mechanics_buckling3d.md#열-예응력)는 모든 하중에 함께 곱합니다.
- **드는 시간.** 얇지 않거나 눌리지 않는 부품은 다시 풀지 않습니다. 얇은 부품의 검사는 10절점 미지수 20,000개에서 약 1 s, 90,000개에서
  7 s, 한계인 250,000개에서 20 s쯤입니다.
- **알 수 없을 때.** 그 한계를 넘거나, 나눈 요소의 미지수가 60,000개를 넘거나, 풀이가 실패해도 실행은 그대로 끝납니다. 부품의 두께, 길이,
  압축을 가진 양 끝 고정 띠가 온도 변화의 두 배 아래에서 좌굴한다면 `W-CHECK-FAILED`가 좌굴을 확인하지 못했다고 알리고 그 어림값을
  적습니다. 어림값은 납작한 띠의 것이며, 관, 상자, ㄷ자, ㄱ자처럼 처음부터 끝까지 단면이 같은 부품은 그 단면의 것입니다. 틀이나 창이 난
  관 같은 다른 모양은 벽을 띠로 봅니다. 그런 모양은 훨씬 더 견딜 수 있어, 안전한 부품에도 이 말이 나올 수
  있습니다. 이 검사에는 요소가 부품 길이의 20분의 1과 두께의 20배보다 작으면 됩니다. 좌굴에서 더 멀면 아무
  말도 하지 않습니다.
- **시간에 따라.** [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md)와 다중물리 문서의 과도 연구는 부품이 좌굴하는
  시각을 적습니다. 모든 시각을 검사하지는 않습니다. 어떤 시각의 응력이 이미 검사한 시각의 c배에 나머지를 더한 것이면, 그 둘이 함께 좌굴시킬 수
  있을 때만 부품이 좌굴하며, 나머지는 그 압축만으로 판단합니다. 이 한계로 보아 좌굴에 가장 가까운 시각을 먼저 검사하면 대개 나머지가 모두
  정해집니다. 응력은 온도에 선형이므로, 구조를 풀지 않은 연구 시각의 응력은 푼 시각들의 합으로 구합니다. 푼 시각들의 온도를 더해도 그 시각의
  온도가 되지 않으면, 남은 차이가 문제가 될 수 없을 때까지 몇 시각에서 구조를 더 풉니다. 긴 막대 둘 사이의 짧은 목에는 막대가 늘어난 만큼이 모두
  몰리기 때문입니다. 여러 시각에 좌굴하면 그 가운데 가장 위험한 시각을 약 5 % 안에서 골라 적습니다. 많아야 6개 시각을 검사하고 50개를 더 풉니다. 그것으로 모자라면
  `W-CHECK-FAILED`가 남은 시각 가운데 가장 위험한 것을 적습니다.
- **놓칠 수 있는 것.** 굵은 막대 사이에 얇은 목이 셋 이상 이어진 것입니다. 막대는 목을 경첩 삼아 단단한 링크처럼 도는데, 검사는 목만 하나씩
  봅니다. 2 × 1 × 0.3 mm 목 셋과 20 × 5 × 5 mm 막대 둘은 4.9 K에서 좌굴하지만, 20 K에서도 아무 말이 없었고 40 K에서 경고했습니다. 다른 세
  사슬에서는 한계의 1.5–6배에서 처음 알렸습니다. [`mechanics.buckling3d`](mechanics_buckling3d.md#열-예응력)가 이를 구합니다.
- **말하지 않는 것.** 계수는 완전한 부품의 값입니다. 실제 부품은 조금 휘어 있어 그 전에 휘기 시작하므로, 경고가 없어도 여유를 두십시오.
  좌굴 뒤의 휜 모양과 응력은 풀지 않습니다. 셸로 만든 얇은 판은
  [`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md)가 따라갑니다.

닫힌 해와 무작위 물체로 판정했습니다
([`tests/simcase/test_thermal_buckling_warning.py`](../../../../../../tests/simcase/test_thermal_buckling_warning.py),
[`tests/galerkin/test_thermal_buckling3d.py`](../../../../../../tests/galerkin/test_thermal_buckling3d.py). 기준은 코드 전에 정했습니다):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| TW1 닫힌 해 | 두께 0.25–1 mm인 구리 띠 넷, 2 mm 요소; 네 변을 잡은 정사각 판 둘, 한 변에 요소 10개 | 5 % | 2.2 %; 3.0 % |
| TW2 무작위 물체 | 무작위 물체 280개, 기준은 더 고운 메시 | 온도 변화의 0.9배 아래에서 좌굴하는데 말이 없는 것 없음; 1.1배 위인데 좌굴한다고 한 것 없음; 1 아래인데 풀지 않은 것 없음 | 0; 0; 0. 성긴 메시 44개에서는 검사가 알 수 없었음 |
| TW3 얇은 곳이 없을 때의 비용 | 블록과 3 mm 두께의 띠 | 다시 풀지 않음; 실행의 2 % | 다시 풀지 않음; `element_order` 2에서 0.2–0.4 %, **선형 사면체에서 2.0–7.3 %(4–200 ms): 등록했으나 미충족** |
| TW4 얇은 부품의 비용 | 판, 스레드 하나 | 미지수 50,000개까지 5 s; 한계에서 30 s | 38,025개에서 2.4 s; 233,289개에서 19 s |

띠는 40 × 8 × 0.5, 60 × 10 × 0.3, 40 × 8 × 1, 100 × 10 × 0.25 mm(30.2, 4.84, 121, 1.21 K)이고, 판은 100 × 1과 50 × 0.4 mm이며 기준은
한 변 b의 5.33 π² (t/b)² / (12 (1 + ν) α)입니다(19.2, 12.3 K). 요소를 줄이면 값이 줄고, 마지막에는 많아야 0.7 %입니다. 4 mm 요소에서는
둘째로 얇은 띠가 7.8 % 큽니다. 무작위 물체는 띠, 판, 계단 막대, 블록 사이의 판, ㄱ자, 두 층, 방향이 있는 재료, 무른 피복과 패드, 폭이 두께의 1,500배까지인 판이며, 미끄러지는 끝과
자유로운 끝, 고르지 않은 온도가 들어 있습니다. 그 밖에 확인한 것: 두 차수의 사면체와 육면체에서 같은 경고, 이 종류의 배포 예제
열둘에서 경고 없음, 양 끝을 함께 누른 띠, 문서 13개에서 전과 같은 결과 파일.

**TW3가 문턱을 넘은 까닭:** 얇은 곳을 찾을 때 바깥 면마다 안으로 광선을 따라가는 데 몇 밀리초가 걸리는데, 작은 선형 실행은 그보다 얼마
길지 않습니다.

## 다중물리 문서에서

[3D 성분의 같은 사슬](multiphysics_document.md#3d-성분의-같은-사슬)에서 이 항목은 입력 포트 `temperature`(K,
`thermal.steady3d`에서)로 노드 온도를 받고 열을 풀지 않습니다. 탄성 풀이와 그 검사·알림은 단독 문서의 것과
같습니다. 결합이 있으면:

- `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`는 거부합니다(`E-CONTRACT`,
  `give heat inputs on the coupled thermal.steady3d entry`, 또는 `thermal.conjugate3d`).
- `mesh.element_type` `"hexahedron"`은 거부합니다. 온도는 4절점 사면체에서 넘깁니다. `element_order` 2는 구조를 같은 메시에서
  [사면체마다 열 절점으로](multiphysics_document.md#10절점-사면체로-푸는-구조) 풀며, 배치는
  `thermoelastic3d-coupled-p2-node-tet-regions-v1`입니다. `W-P1-LOCKING`은 더 작은 요소만 말합니다. 단독 문서에는 `element_order` 2를
  먼저 권합니다.
- 재료의 `orthotropic` 기록은 이 항목만 읽습니다. 사슬의 전기·열 항목에는 보이지 않습니다.
- 결과는 `mechanics.thermoelastic3d-coupled-result-v1`, 배치는 `thermoelastic3d-coupled-p1-node-tet-regions-v1`
  입니다: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`, `temperature`(받은 값), `displacement`,
  `strain`, `stress`, `von_mises_stress`, `applied_force`, `reaction_force`, `residual_force`,
  `prescribed_node_ids`, `prescribed_components`, 그리고 탄성 풀이의 요약 키와 온도의 극값. 열 풀이의 배열과
  키는 없습니다.

온도는 흐름으로 부품을 식히는 `thermal.conjugate3d` 항목에서 올 수도 있습니다
([유체가 식히는 부품](multiphysics_document.md#유체가-식히는-부품)). 그때 이 항목은 고체 영역만 풀고, 지지는 고체의 바깥 면을
잡으며, 둘째 결합이 [유체의 힘](multiphysics_document.md#유체가-부품을-미는-힘)을 가져오지 않으면 유체에 닿은 면에는 힘이
없습니다. 그 결합이 있을 때만 이 항목은 실제 계통의 압력이 주위보다 얼마나 높은지인 `system_gauge_pressure`를 받습니다.

다중물리 문서의 항목이라도 들어오는 결합이 없으면 자기 열을 풀고 이 쪽의 결과를 냅니다. 이 종류의 `temperature`
포트는 이 입력입니다. 이 종류의 모든 문서는 여전히 `temperature`를 저장합니다.

## 한계

- **판정은 영역마다 가장 높고 낮은 온도만 봅니다.** 가장 높고 낮은 온도가 층의 면에 놓이면 층 안의 오차를 보지 못하므로, 맞다고
  센 실행도 그 안에서 틀릴 수 있습니다. 아래를 잡고 잘 안 통하는 두꺼운 층을 데우며 그 두께에 요소가 하나인 층 쌓기 하나
  (2027-01-02)에서 가장 높고 낮은 온도는 층의 면에 놓여 0.17 % 안이었지만, 층 안의 온도는 폭의 25 % 낮았고 그에 따라 변위는 23 %,
  그 층의 von Mises 응력은 42 % 낮았습니다. `W-SOURCE-RESOLUTION`이 이를 말했습니다. 그 문장은 폭의 20.1 % 휨을 말했습니다.
- **경고 없는 판 위 칩 셋은 판 안에서 폭의 12–23 % 틀렸습니다**(2027-01-02, 판정 뒤). 영역마다 가장 높고 낮은 온도로는 맞다고
  판정된 그 온도들이 요소 안에서만 틀렸습니다.
- **고체 경고 없이 변위나 응력이 5 % 넘게 틀린 실행 중 온도가 맞다고 판정된 35건은 여전히 경고를 받지 않습니다.** 영역의 가장
  높은 von Mises 응력이 많게는 71 % 틀렸고, 다섯 건은 60–65 %였습니다. 온도 검사는 이들을 맡지 않습니다. 이 종류의 한계입니다.
- P1(선형) 사면체는 굽힘에 뻣뻣하고 얇은 층에서 잠깁니다. 실행은 [응력에서 이를 알아보면](../galerkin/stress_recovery.md#문서에서)
  `W-P1-LOCKING`을 냅니다. TS5에서는 층마다 요소가 서너 개 있어도 띠 곡률이
  3 % 어긋납니다. 굽힘이 지배하는 결과는 메시를 세분하거나 `element_order: 2`로 확인하십시오. `2`는 가장 성긴 메시에서 곡률을 1.23 %
  어긋납니다(TQ8). 메시보다 얇은 층은 `thermal.steady3d`처럼 모든 경로에서 `I-THIN-LAYER`로 알립니다.
- **큰 균일 팽창 옆의 작은 굽힘은 경고 없이 틀릴 수 있습니다.** 메시가 두께 방향으로 대칭이 아니어서 지지에 잡힌 팽창이 부품을
  조금 휘게 하고, 에너지를 보는 검사는 이를 알아보지 못합니다. 한 끝을 붙잡고 두께 방향으로 0.25 K를 준 20 × 6 × 1 mm 알루미늄 판은
  1.22 µm 휩니다. 40 K를 더 데워도 이 값은 그대로여야 하는데, 선형 사면체는 1과 0.5 mm 요소에서 10.9와 4.87 µm를 경고와 함께,
  0.25 mm에서 1.94 µm를 경고 없이 냅니다(추정 비 0.928). `element_order: 2`는 1 mm에서 1.61, 0.5 mm에서 1.38 µm를 냅니다. 문제가
  선형이므로 `stress_free_temperature`를 평균 온도로 두고 한 번 더 실행하십시오. 그러면 기울기만의 휨이 나옵니다
  (`element_order: 2`에서 1.23과 1.22 µm).
- **좌굴하는 부품의 처짐은 풀지 않습니다.** 얇은 부품이 좌굴할 만큼 온도가 변하면 선형 처짐은 훨씬 작게 나오며,
  `W-THERMAL-BUCKLING`이 이를 알립니다([얇은 부품의 좌굴](#얇은-부품의-좌굴)).
- 10절점 사면체는 곧은 변입니다. 곡면은 어느 차수에서든 메시의 다각형 면입니다.
- **곡면 닫힌 해 검사가 없습니다.** 반경 방향 온도를 받는 두꺼운 원통이나 구는 면내 강체 운동을 잡는 지지가 필요합니다.
  이 종류는 `3d` 성분 하나만 받고, meshloom 원통은 온전한 원이어야 하며, roller는 x, y, z에 수직인 평면에만 있습니다.
  그래서 속 빈 원통은 병진 둘과 회전 하나가 풀려 강체 운동 규칙에 거부됩니다. 닫힌 해는 층 상자이고, 곡면 형상은 같은
  메시의 scikit-fem과만 비교합니다(card 1의 비아와 card 2의 원통).
- **element_order 2의 크기**: 상한은 같은 조밀한 정육면체를 element_order 2로 풀어 선형 상한의 규칙으로 정했습니다
  (`studies/thermoelastic3d_p2.py cube`, 점마다 새 프로세스, VmHWM, BLAS 스레드 하나, 이 4코어 15 GiB Linux 컨테이너,
  2026-12-15; 사다리 일부 동안 다른 시험 프로세스가 기계를 함께 써서 시간은 늘었을 수 있으나 메모리는 아닙니다). 탄성
  계를 모두 분해하면 10절점 미지수 76,386개(사면체 16,307개, 2,953 MiB, 탄성 풀이 151초)까지 통과했고 96,066개는
  4,222 MiB를 썼습니다. 그래서 **분해 상한은 76,000**입니다(내림). 반복만으로 풀 때의 크기 상한은 같은 정육면체에 같은
  규칙을 적용해 정했습니다(`cube SIZE iterated`, 2026-12-18, 선형 상한의 P1 청크 조립 뒤): 0.4 mm의 미지수 362,949개
  1,498 MiB·407초, 0.35 mm의 515,775개 2,037 MiB·688초, 0.3 mm의 821,868개 3,194 MiB·1,346초, 0.27 mm의 1,087,785개는
  두 선을 모두 넘었습니다(4,235 MiB, 탄성 풀이 2,017초). 그래서 **크기 상한은 820,000**으로 선형 종류의 1,500,000보다
  아래이고, 규칙은 선형 값을 넘지 않습니다. (전에는 마지막으로 돌린 362,949개에서 1,477 MiB, 359초였고 상한은 선형 종류와
  같은 340,000이었습니다.)
  76,000개까지는 element_order 1처럼 풀고(들어가는 곳에서는 반복, 아니면 분해), 그 위는 반복만 쓰며, 반복이 풀지 못하면
  선형 종류의 문장에 "ten-node dofs"와 "element_order 2"를 넣어 거부합니다.
- 아직 하중이 없습니다. traction, 압력, 체적력, 0이 아닌 처방 변위가 없습니다. 열변형률만이 물체에 하중을 주고,
  지지는 0 변위만 잡습니다.
- roller는 x, y, z에 수직인 평면에서만 받습니다. 기운 roller, 곡면 roller, 스프링, 접촉은 없습니다.
- 한 지지의 힘은 해의 이산화 오차를 지닙니다. 정확한 것은 지지들의 합뿐입니다. 고정 면이 자유 면과 만나는 곳에서는
  응력이 특이하고 한 지지의 힘이 느리게 수렴합니다. h = 0.0625 m에서 D의 값은 독립 P2 추정보다 1 % 낮았고, S의
  값은 3 % 구간 안에 있었습니다([얼마나 큰가](#얼마나-큰가)).
- 단방향 결합이며 재료는 일정하고 선형이며 등방 또는 직교이방성입니다. 온도에 따라 바뀌는 상수도, 역학에서 열로의 되먹임도
  없고, 소변형률만 다룹니다.
- 모든 경계면이 붙어 있습니다. 정합 메시가 영역 사이 절점을 공유하므로 미끄러짐이나 떨어짐이 없습니다.
- **가는 부품.** 자유 잔차는 부품이 가늘수록 커지며, 길고 얇은 부품은 지지가 잡고 있어도 조건이 나쁘다고 거절될 수
  있습니다. 폭 0.2 mm의 두 층 외팔보 띠를 0.2 mm(층마다 요소 하나)로 나누고 한 끝을 잡아 응력 없는 온도보다
  1 K 높였을 때, 비는 길이/두께 200에서 2.2e-11, 400에서 1.2e-10, 2,400에서 1.03e-08, 36,000에서 4.0e-07입니다
  (선은 1e-8). 선 가까이에서는 한 문제를 단위만 바꿔 쓴 것끼리, 또 CPU끼리 결과가 다를 수 있습니다.
  240 × 0.2 × 0.1 mm 띠는 1.03e-08로 거절되고, 같은 띠를 2400 × 2 × 1 µm로 쓰면 7.09e-09로 풀리며, OpenBLAS의
  Haswell이나 Zen 커널에서는 mm로 쓴 것도 7.22e-09로 풀립니다(numpy 2.5.4, scipy의 SuperLU, AVX-512 Xeon,
  2026-11-29). 이렇게 가는 부품은 더 짧거나 두껍게, 또는 판으로 모델링하는 편이 낫습니다.
- 3D 열 종류들과 함께 갖는 열의 한계: 모서리를 공유하는 면에 서로 다른 고정 온도를 주면 공유 절점이 한 온도만
  가지므로 거절합니다("physics.<name>.prescribed_temperature: conflicting temperatures at node 46 (…)"). 틈을
  건너는 열이 없으므로 따로 떨어진 몸체마다 고정 온도나 대류가 있어야 합니다(위).
- `run`의 결과는 다른 형식으로
  내보내지 않습니다.
- **크기.** 자유 미지수가 10,000개를 넘으면 탄성 연립방정식을 먼저 전처리 켤레기울기법으로 풀고 보정 검사로
  받아들입니다. 직접 희소 분해는 그것이 받아들여지지 않거나 반복에 들어가지 않을 때만 만들며, 그 크기 아래에서는
  늘 씁니다(조건은 galerkin의 [선형 풀이](../galerkin/elasticity3d.md#선형-풀이)). 분해는 메시가 커지면 메모리와
  시간이 빠르게 늘고, 거부된 반복이 분해로 돌아가므로 분해가 분해해도 되는 크기의 경계를 정합니다:
  **변위 미지수 100,000개**(3 × 절점). 그 개수까지는 방금 말한 대로 풉니다. 그 위에서는 반복으로 풀고 분해하지
  않으며(첫 표 뒤의 문단), 크기 경계인 **변위 미지수 1,500,000개**까지 받습니다. 메시를 만든 뒤 어느 풀이보다 먼저,
  모든 경로에서 그보다 큰 메시는 `mesh.element_size`에서 `E-MESH-COUNT`로 거절합니다: "mesh.element_size: 500,001
  nodes × 3 = 1,500,003 displacement unknowns; the limit is 1,500,000. Use a larger mesh.element_size; …". 이 문단의
  나머지와 첫 표는 분해 경계에 관한 것입니다. 이 경계는 미지수를 세며 가장 비싼 모양인 꽉 찬 정육면체로 정합니다.
  미지수가 같은 얇은 부품은 훨씬 덜 듭니다(TS5의 사면체 67,475개 띠, 미지수 44,490개는 같은 기계에서 탄성 분해 풀이 4.6초, 실행 전체 17.7초,
  2026-12-01). 그래서 분해
  경계는 들어갈 메시도 일부 분해하지 못하게 합니다. 분해가 대체 경로인 동안 이 경계는 그대로입니다. 반복은 실행이 보통 드는 비용을
  줄일 뿐, 들 수 있는 비용을 줄이지 않습니다. 이 경계는 아래 기계에서
  분해로 잰 꽉 찬 정육면체가 4 GiB를 넘은 곳을 말합니다(통과한 가장 큰 점이
  3,939 MiB로 선의 96 %). 경계 아래의 모든 모델이 4 GiB 안에 든다는 약속이 아니며(미지수당 채움이 더 큰 다른 모양이나
  메시는 더 쓸 수 있음), 경계를 넘는 모델이 안 든다는 뜻도 아닙니다. 점과 점 사이는 재지 않았습니다. extrude
  경로에서는 미지수 94,743개(3,878 MiB)와 190,170개 사이를 재지 않았으므로, 그 경로에서 미지수가 100,000개 가까운
  문서는 4,096 MiB를 조금 넘을 수 있습니다. 고체 역학을 더한 Studio의 카드 1(`model3d-layer-stack-3d.json`)은
  10 µm에서 사면체 129,462개, 미지수 78,516개로 받아들입니다. 같은 방법(새 프로세스 하나, BLAS 스레드 하나)으로
  반복이 들어오기 전인 2026-12-01에 재면 분해한 탄성 풀이가 47.74초, 최대 메모리가 1,932.8 MiB였습니다. 경계 바로
  아래 실행이 Studio에서 반복을 켜고 끄고 각각 얼마나 드는지는 Studio의
  [절대 상한](studio_3d.md#고체-역학열응력)에서 잽니다.

  경계는 두 꽉 찬 정육면체 단계를 합쳐 미지수 순으로 놓았을 때, 그 점과 더 작은 모든 점이 최대 메모리 4,096 MiB와 탄성
  풀이 1,800초 안에 드는 가장 큰 점의 3N이며, 유효숫자 두 자리로 내림합니다: 102,531 → 100,000. 처음 실패한 점은
  111,960(meshloom, 5,753 MiB)과 190,170(extrude, 11,334 MiB)이며, 시간은 어디서도 묶지 않습니다. 정육면체: 10 mm,
  강철 하나(200 GPa, 0.3, 12 ppm/K), z0에서 350 K로 고정, 300 K에서 응력 없음, extrude 경로(layers)와 meshloom
  경로(box), 점마다 새 프로세스이며 각 점이 가져온 파일과 meshloom 커널의 sha256을 찍습니다. 경로마다 4 GiB를 처음 넘는
  점에서 멈춥니다. 최대 메모리는 프로세스의 VmHWM이고, 분해의 크기는 L이나 U를 만들지 않고 읽은 `SuperLU.nnz`입니다.
  크기 경계 자체는 미지수 67,000개(당시의 경계)를 넘는 점에서 재는 프로세스 안에서만 풀었고, 그 아래에서는 걸려 있었으나
  닿지 않았습니다. 기계: 코어 4개, 15 GB, Python 3.12, BLAS 스레드 하나, 다른 작업 없음(2026-11-29, 15:34–16:36
  UTC). 같은 23개 점은 이 페이지가 설명하는 트리에서도 미지수가 같습니다. 이전 표는 측정 도구가 만든 L과 U의 사본까지
  쟀으므로 이 표로 바꿨습니다.

| 경로 | 크기 | 사면체 | 절점 | 미지수 3N | 열 s | 탄성 s | 분해 s | SuperLU nnz | 최대 MiB | |
|---|---|---|---|---|---|---|---|---|---|---|
| extrude | 1 mm | 15,360 | 3,179 | 9,537 | 0.13 | 0.64 | 0.47 | 6,308,322 | 218 | ✓ |
| extrude | 0.85 mm | 18,432 | 3,757 | 11,271 | 0.17 | 0.94 | 0.74 | 8,617,830 | 254 | ✓ |
| extrude | 0.7 mm | 46,080 | 8,720 | 26,160 | 0.83 | 8.63 | 8.07 | 40,020,714 | 610 | ✓ |
| extrude | 0.6 mm | 52,224 | 9,810 | 29,430 | 0.87 | 12.58 | 11.96 | 49,614,972 | 716 | ✓ |
| extrude | 0.55 mm | 58,368 | 10,900 | 32,700 | 1.41 | 14.79 | 14.05 | 59,456,430 | 754 | ✓ |
| meshloom | 0.45 mm | 58,682 | 12,305 | 36,915 | 1.03 | 15.16 | 14.37 | 64,669,098 | 807 | ✓ |
| meshloom | 0.42 mm | 71,263 | 14,773 | 44,319 | 1.84 | 25.91 | 24.85 | 89,017,380 | 1,056 | ✓ |
| meshloom | 0.39 mm | 87,123 | 17,779 | 53,337 | 2.64 | 39.30 | 38.09 | 119,045,052 | 1,763 | ✓ |
| meshloom | 0.375 mm | 97,499 | 19,729 | 59,187 | 3.50 | 57.45 | 55.94 | 143,797,878 | 2,122 | ✓ |
| meshloom | 0.365 mm | 104,937 | 21,089 | 63,267 | 4.27 | 54.93 | 53.29 | 153,499,272 | 2,260 | ✓ |
| meshloom | 0.355 mm | 113,124 | 22,589 | 67,767 | 4.33 | 69.65 | 67.88 | 179,220,726 | 2,474 | ✓ |
| extrude | 0.5 mm | 122,880 | 22,869 | 68,607 | 5.30 | 90.41 | 88.75 | 189,493,848 | 2,604 | ✓ |
| extrude | 0.48 mm | 129,024 | 23,958 | 71,874 | 6.53 | 114.47 | 112.92 | 215,171,760 | 2,788 | ✓ |
| meshloom | 0.34 mm | 127,968 | 25,346 | 76,038 | 6.46 | 117.52 | 115.53 | 237,921,678 | 2,901 | ✓ |
| extrude | 0.45 mm | 141,312 | 26,136 | 78,408 | 8.40 | 138.73 | 136.74 | 248,299,764 | 3,082 | ✓ |
| extrude | 0.42 mm | 147,456 | 27,225 | 81,675 | 12.14 | 134.99 | 132.67 | 251,944,470 | 3,192 | ✓ |
| meshloom | 0.33 mm | 139,441 | 27,505 | 82,515 | 7.21 | 159.24 | 156.80 | 278,585,022 | 3,220 | ✓ |
| extrude | 0.4 mm | 153,600 | 28,314 | 84,942 | 9.46 | 160.48 | 158.42 | 266,850,438 | 3,346 | ✓ |
| meshloom | 0.32 mm | 153,006 | 30,068 | 90,204 | 8.83 | 134.36 | 132.00 | 278,542,026 | 3,424 | ✓ |
| extrude | 0.37 mm | 172,032 | 31,581 | 94,743 | 14.73 | 235.71 | 232.82 | 342,848,292 | 3,878 | ✓ |
| meshloom | 0.31 mm | 171,739 | 34,177 | 102,531 | 12.88 | 177.16 | 174.33 | 341,077,620 | 3,939 | ✓ |
| meshloom | 0.3 mm | 188,509 | 37,320 | 111,960 | 13.67 | 272.06 | 268.72 | 416,446,878 | 5,753 | 4 GiB 넘음 |
| extrude | 0.35 mm | 356,352 | 63,390 | 190,170 | 75.14 | 1229.61 | 1223.80 | 1,034,302,740 | 11,334 | 4 GiB 넘음 |

  두 경로의 미지수당 채움은 만나는 곳에서 맞습니다: 32,700과 36,915 미지수에서 1,818(extrude, 0.55 mm)과
  1,752(meshloom, 0.45 mm).

  **미지수 100,000개를 넘으면**(2026-12-08) 정적 실행은 galerkin에 `direct_fallback=False`를 넘깁니다
  ([분해 없이 풀기](../galerkin/elasticity3d.md#분해-없이-풀기-direct_fallbackfalse)). 지지에서 얼마나 멀리 뻗든
  탄성 연립방정식을 반복만으로 풀고, 아무것도 분해하지 않습니다. 반복이 풀지 못한 모델은 `mesh.element_size`에서
  `E-MESH-COUNT`로 거절합니다: "mesh.element_size: 107,537 nodes × 3 = 322,611 displacement unknowns are
  above 100,000, where the elastic system is solved by iteration alone, and the iteration did not
  solve this model. Use a larger mesh.element_size; very thin or soft layers, and parts far from
  every support, make the iteration slow." 그래서 미지수 100,000개를 넘는 실행은 보정 검사가 받아들인 해를
  돌려주거나 이 문구로 멈춥니다. 메모리는 분해가 아니라 반복이 쓰는 만큼입니다. 반복이 어떤 모델을 푸는지는 실행
  전에 알 수 없습니다. 꽉 찬 정육면체와 Studio의 카드 1은 풀리고(아래), 다이 세 장을 50 µm 접합층으로 쌓은 패키지
  모델(미지수 322,611개)은 풀리지 않으며(위 문구가 그 거절입니다), galerkin의 표에서 7:1 이상의 외팔보는 반복
  횟수 상한에 닿습니다.

  크기 경계 **미지수 1,500,000개**는 같은 정육면체를 같은 규칙으로, 미지수 100,000개를 넘는 실행이 푸는 방식대로
  풀어 정했습니다. P1 탄성 강성과 메시의 면 계산을 청크로 하기 때문입니다([조립 메모리](../galerkin/elasticity3d.md#조립-메모리)):
  1,597,632 → 1,500,000. 처음 실패한 점은 1,697,484(extrude, 4,350 MiB)와 1,912,869(meshloom, 4,782 MiB)이며, 시간은
  어디서도 묶지 않습니다(탄성 풀이 최대 889초). meshloom의 0.2 mm 이하 점은 `mesh.element_count_limit` 기본값인 사면체
  600,000개를 넘어 그 한도를 올려 쟀으므로, 그 경로에서 문서가 경계에 닿으려면 그 한도를 올려야 합니다. 기계: 10절점
  사다리와 같은 4코어 15 GiB Linux 컨테이너, BLAS 스레드 하나, 점마다 새 프로세스, VmHWM, 2026-12-18. 그 변경 전에는
  같은 사다리가 이 기계에서 343,332개(meshloom, 3,934 MiB)를 통과하고 394,242개(meshloom, 4,504 MiB)와 519,675개
  (extrude, 6,184 MiB)에서 실패했습니다. 그때 규칙은 아래 arm64 노트북 사다리가 정한 340,000과 같은 값을 주었고,
  343,332개는 이제 993 MiB입니다.

| 경로 | 크기 | 사면체 | 미지수 3N | 탄성 s | 실행 s | 최대 MiB | |
|---|---|---|---|---|---|---|---|
| extrude | 0.25 mm | 983,040 | 519,675 | 178.9 | 187.9 | 1,409 | ✓ |
| extrude | 0.22 mm | 1,130,496 | 595,725 | 213.9 | 223.7 | 1,578 | ✓ |
| extrude | 0.2 mm | 1,228,800 | 646,425 | 234.5 | 247.5 | 1,702 | ✓ |
| meshloom | 0.15 mm | 1,425,439 | 784,545 | 330.8 | 563.3 | 2,028 | ✓ |
| meshloom | 0.14 mm | 1,744,354 | 952,887 | 478.1 | 760.9 | 2,426 | ✓ |
| meshloom | 0.13 mm | 2,159,840 | 1,169,397 | 639.2 | 1,056.0 | 2,951 | ✓ |
| extrude | 0.18 mm | 2,752,512 | 1,422,891 | 691.3 | 718.3 | 3,640 | ✓ |
| meshloom | 0.12 mm | 2,733,495 | 1,468,809 | 889.2 | 1,385.3 | 3,689 | ✓ |
| extrude | 0.16 mm | 3,096,576 | 1,597,632 | 803.0 | 832.8 | 4,063 | ✓ |
| extrude | 0.15 mm | 3,293,184 | 1,697,484 | 862.0 | 894.4 | 4,350 | 4 GiB 넘음 |
| meshloom | 0.11 mm | 3,559,396 | 1,912,869 | 1,277.8 | 1,914.3 | 4,782 | 4 GiB 넘음 |

  전의 경계 340,000(2026-12-08)은 같은 규칙으로 arm64 노트북에서 정했습니다: 343,332 → 340,000. 그때 처음 실패한 점은 423,771(meshloom, 4,439 MiB)과 545,025(extrude, 4,595 MiB)이며,
  시간은 어디서도 묶지 않습니다(최대 79초). extrude의 미지수 507,000개 점은 통과하지만(3,508 MiB) 합친 단계의 첫
  실패 점보다 위에 있어 경계를 정하지 않습니다. 그 단계는 첫 표와 다른 기계에서 쟀습니다: arm64 노트북, 16 GiB,
  macOS, Python 3.12, BLAS 스레드 하나, 점마다 새 프로세스, 최대 메모리는 `ru_maxrss`(macOS에는 VmHWM이 없음),
  2026-12-08. 모든 점이 반복으로 풀렸고 분해한 점은 없습니다. 고체 역학을 더한 Studio의 카드 1을 그 노트북에서 `simcase.run`으로
  풀면: 8 µm(미지수 144,828개) 24.7초, 1,972 MiB; 7 µm(207,948개) 37.7초, 2,523 MiB; 6 µm는 메시 전에 사면체 한도가
  거절합니다.

| 경로 | 크기 | 사면체 | 미지수 3N | 반복 / 상한 | 분해 | 실행 s | 최대 MiB | |
|---|---|---|---|---|---|---|---|---|
| meshloom | 0.45 mm | 58,682 | 36,915 | 1,222 / 3,252 | 0 | 5.4 | 650 | ✓ |
| meshloom | 0.4 mm | 81,625 | 50,250 | 1,338 / 3,613 | 0 | 7.6 | 873 | ✓ |
| meshloom | 0.36 mm | 109,365 | 65,667 | 1,470 / 3,959 | 0 | 9.7 | 1,128 | ✓ |
| extrude | 0.45 mm | 141,312 | 78,408 | 1,711 / 4,220 | 0 | 3.8 | 1,067 | ✓ |
| meshloom | 0.33 mm | 139,441 | 82,515 | 1,599 / 4,280 | 0 | 12.5 | 1,143 | ✓ |
| extrude | 0.4 mm | 153,600 | 84,942 | 1,761 / 4,339 | 0 | 4.2 | 1,192 | ✓ |
| meshloom | 0.3 mm | 188,509 | 111,960 | 1,741 / 4,736 | 0 | 17.6 | 1,509 | ✓ |
| meshloom | 0.28 mm | 228,656 | 133,800 | 1,855 / 5,033 | 0 | 21.7 | 1,781 | ✓ |
| meshloom | 0.26 mm | 281,386 | 162,516 | 1,963 / 5,378 | 0 | 25.2 | 2,202 | ✓ |
| extrude | 0.36 mm | 344,064 | 183,831 | 2,362 / 5,620 | 0 | 11.8 | 1,989 | ✓ |
| extrude | 0.33 mm | 380,928 | 202,848 | 2,418 / 5,814 | 0 | 13.4 | 2,311 | ✓ |
| meshloom | 0.24 mm | 355,353 | 202,890 | 2,126 / 5,798 | 0 | 32.1 | 2,557 | ✓ |
| extrude | 0.3 mm | 417,792 | 221,865 | 2,476 / 5,996 | 0 | 15.8 | 2,274 | ✓ |
| extrude | 0.28 mm | 442,368 | 234,543 | 2,515 / 6,111 | 0 | 16.5 | 2,566 | ✓ |
| meshloom | 0.22 mm | 463,298 | 263,865 | 2,298 / 6,331 | 0 | 43.5 | 2,674 | ✓ |
| meshloom | 0.2 mm | 610,707 | 343,332 | 2,530 / 6,921 | 0 | 60.0 | 3,259 | ✓ |
| meshloom | 0.185 mm | 762,496 | 423,771 | 2,712 / 7,433 | 0 | 78.6 | 4,439 | 4 GiB 넘음 |
| extrude | 0.26 mm | 958,464 | 507,000 | 3,330 / 7,907 | 0 | 46.5 | 3,508 | ✓ (첫 실패 점보다 위) |
| extrude | 0.24 mm | 1,032,192 | 545,025 | 3,362 / 8,105 | 0 | 49.4 | 4,595 | 4 GiB 넘음 |
