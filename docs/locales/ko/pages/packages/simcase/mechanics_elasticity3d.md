# 3D 구성 요소의 하중 아래 정적 응력(`mechanics.elasticity3d`)

[English](../../../../../packages/simcase/mechanics_elasticity3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](mechanics_elasticity3d_tutorial.md)부터 보세요.

`mechanics.elasticity3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나에서 표면 견인력, 게이지 압력, 균일한 체적력을
받는 소변형률 선형 탄성을 풉니다. 재료는 등방이거나 [직교이방성](mechanics_thermoelastic3d.md#직교이방성-재료)입니다. 열은 없습니다. 종류 이름은 `mechanics3d`입니다. 형상, 메시 경로, 경계 이름,
지지는 같은 모듈에 있는 [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)와 같습니다. 풀이는 선형
사면체 위의 [`galerkin.solve_elasticity_3d`](../galerkin/elasticity3d.md)입니다. 2D 짝은
[`mechanics.elasticity2d`](mechanics2d.md)입니다. Studio의
[3D 모델](studio_3d.md#구조와-고유진동수)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, loaded",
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
    "silicon": {"youngs_modulus": "170 GPa", "poisson_ratio": 0.28},
    "silicon_dioxide": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.17},
    "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34}},
  "physics": {"load": {"type": "mechanics.elasticity3d",
    "supports": {"z0": "fixed"},
    "traction": {"x1": ["1 MPa", "0 MPa", "0 MPa"]},
    "body_force_density": ["0 N/m^3", "0 N/m^3", "-1e9 N/m^3"],
    "element_order": 2}},
  "mesh": {"element_size": "1 um", "element_type": "hexahedron"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_load.json"))
result.displacement, result.stress, result.von_mises_stress   # (N, 3) m, (셀, 3, 3) Pa, (셀,) Pa
result.summary()["reaction_force_by_support"]                 # {"z0": {"unit": "N", "values": [...]}}
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

[육면체](#육면체)에서 2초쯤 걸리고, 셀을 절반으로 줄인 답과 견주어 어느 절점도 가장 큰 변위의 1.1 %를 넘게 틀리지 않습니다.
1차 사면체는 굽힘에서 지나치게 뻣뻣합니다. 오차가 4 % 안팎을 넘으면 실행이 `W-P1-LOCKING`으로 알립니다
([무엇을 보고 무엇을 놓치는지](../galerkin/stress_recovery.md#문서에서)). 끝에 전단을 받는 100 × 10 × 10 mm 외팔보의
끝 처짐은 높이에 요소 4개면 보 이론보다 17.3 %, 8개면 5.2 %, 10개면 3.5 % 작습니다. 결과가 더 바뀌지 않을 때까지 메시를
세분하세요. 모든 면이 x, y, z에 수직이면
[육면체](#육면체)를 쓰십시오. 이 종류에는 2차 사면체가 없습니다. [`mechanics.plasticity3d`](mechanics_plasticity3d.md)에 `element_order` 2와
도달하지 않을 항복 응력을 주면 선형 해가 나오고, 높이에 요소 2개로도 보 이론과 0.2 % 안에서 맞습니다.

## 형상과 메시

[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#형상과-메시)와 같습니다: 형상, 세 메시 경로
(`meshine.extrude`, meshloom, builder), 선택자 규칙, 바깥 면 규칙. 안쪽 이름은 문장으로 거부합니다. 예를 들어
"A load needs an outer face; via.z0 is inside" 또는 "Pressure needs an outer face; …"입니다.

`simcase.build_thermal3d_mesh(document)`가 메시를 만듭니다. `simcase.solve_elasticity3d(doc, mesh)`는 그
메시나 그 메시의 [`mesh3d_from_arrays`](thermal_steady3d.md#이미-있는-메시에서) 재읽기에서 풀고,
`simcase.run`이 돌려주는 결과를 메시 시간 없이 비트 단위로 같게 돌려줍니다.

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus` | E > 0, 예: `"170 GPa"` |
| `materials.<m>.poisson_ratio` | 맨 숫자, −1 < ν < 0.5(양쪽 모두 제외, 밖이면 `E-DOMAIN`) |
| `materials.<m>.orthotropic`, `physics.<name>.material_axes` | E와 ν 대신: [직교이방성 재료](mechanics_thermoelastic3d.md#직교이방성-재료)와 영역별 재료 축 |
| `physics.<name>.supports` | 필수: `{boundary: "fixed" \| "roller"}`. `"fixed"`로 잡은 볼트 구멍은 볼트의 힘을 주지 않음: [강체 링크](mechanics_connections3d.md#받침을-잡는-볼트의-힘)를 쓸 것 |
| `physics.<name>.traction` | `{boundary: [x, y, z]}` Pa: 전체 견인력 σ·n, 전역 직교 좌표 벡터 |
| `physics.<name>.gauge_pressure` | `{boundary: p}` Pa, **물체 안쪽이 양**: 견인력 = −p n, n은 바깥 법선 |
| `physics.<name>.body_force_density` | 모든 영역에 걸친 `[x, y, z]` N/m³, 없으면 체적력 없음 |
| `physics.<name>.preconditioner` | `"diagonal"`(없으면 이 값) 또는 `"amg"`. 큰 풀이의 반복에 쓰입니다: [큰 모델](#큰-모델과-amg-전처리) |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [지나치게 뻣뻣한 1차 요소](../galerkin/stress_recovery.md#문서에서)의 경고를 인정함. [작은 변형률 이론](#작은-변형률-이론)의 `W-SMALL-STRAIN`도 같음. [볼트 이음](mechanics_connections3d.md)의 `W-JOINT-OPENS`, `W-JOINT-SLIPS`, `W-BOLT-PUSHES`도 같음 |
| `physics.<name>.bolts`, `.joints`, `.connections` | [볼트 예하중, 이음의 상태, 링크와 스프링](mechanics_connections3d.md) |
| `mesh.element_size` | 필수, `thermal.steady3d`와 같음 |
| `mesh.element_type`, `physics.<name>.element_order` | `"hexahedron"`과 1 또는 2: [육면체](#육면체) 격자. 사면체는 차수 1만 |

쓰이는 재료마다 E와 ν, 또는 `orthotropic` 기록을 줍니다. 빠지면 `E-PROPERTY-MISSING`입니다. 예: "copper gives no Young's modulus;
mechanics.elasticity3d needs youngs_modulus for every material". 열전도율 같은 다른 재료 상수는 무시합니다.
이름으로 거부하는 키: physics 항목의 E와 ν("… takes it from materials.<m>"), `prescribed_displacement`,
`gravitational_acceleration`(무게는 `["0 N/m^3", "0 N/m^3", "-77000 N/m^3"]`처럼 `body_force_density`로 줍니다),
`force`(점 하중 없음. [링크](mechanics_connections3d.md)에는 줄 수 있음), `plane`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`), 그리고 모든 열 키
`stress_free_temperature`, `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`,
`linear_expansion_coefficient`("… has no heat; use mechanics.thermoelastic3d").

견인력은 항목 세 개입니다. 두 개는 `E-VALUE-FORM`으로 거부합니다: "traction is a global [x, y, z] vector of
three entries; for a normal load on a plane face use gauge_pressure". 한 경계에 견인력과 게이지 압력이 함께
있으면 거부합니다: "'x1' also has a traction; give that boundary one entry".

## 지지

`"fixed"`와 `"roller"`이며, 규칙, 문장, 강체 운동 검사는
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#지지)와 같습니다. 지지나 하중이 이름으로 부르지 않는
바깥 면은 견인력이 없고, `physics.<name>.supports.<tag>`에 `I-DEFAULT-BOUNDARY`로 한 번 알립니다:
"boundary 'z1' has no support: it is traction free". `simcase.elasticity3d_supports(doc, mesh)`는 지지마다
붙잡는 성분을 주고, `simcase.check_elasticity3d(doc, mesh)`는 풀지 않고 `run`이 풀이 전에 하는 대로 거부합니다.

## 하중

- **견인력**은 이름이 고른 삼각형에 주어진 그대로 작용합니다.
- **게이지 압력**은 메시에서 판단해 x, y, z 중 하나에 수직인 평면 하나에서만 받습니다. 상수 견인력 −p s e_a가
  되며, e_a는 그 축, s는 그 축을 따른 바깥 법선의 부호입니다. 부호는 감김 방향이 아니라 각 삼각형을 가진
  사면체에서 읽습니다. 다른 면은 거부합니다: "a pressure needs one plane face normal to x, y or z; rod.side is
  not one (give a traction)".
- **체적력**은 메시 전체에 상수 벡터 하나입니다.

메시의 면 태그인 하중 이름은 그 태그로 galerkin에 넘깁니다. `domain.x1` 같은 다른 이름은 메시의 얕은 복사본에
내부 태그를 붙인 삼각형으로 넘깁니다. galerkin은 바깥 면마다 태그를 하나만 받으므로, 그 삼각형은 겹치는
태그에서 뺍니다. 요약의 `boundary_tags`는 메시 자신의 태그만 적습니다.

풀이 전에 메시에서 거부하며, 모두 `E-CONTRACT`입니다:
- 메시 삼각형을 함께 쓰는 하중 이름 두 개: "'x1' and 'domain.x1' share mesh faces and both carry a traction or
  gauge pressure; give that face one entry";
- 그 성분을 붙잡는 지지의 면에 그 성분이 0이 아닌 하중: "…: loads the z component of a face whose
  z displacement support 'z1' holds". 붙잡힌 두 옆면 사이의 모서리 삼각형은 지지의 면이 아니므로, 사방을 고정한
  판은 성긴 메시에서도 압력을 받습니다.

## 실행

실행기는 메시를 한 번 만듭니다. 풀이 전에 다음을 차례로 적용합니다:

1. 크기 한도(`E-MESH-COUNT`);
2. 지지;
3. 강체 운동 규칙;
4. 하중 규칙.

그다음 영역별 E와 ν, 정렬한 `prescribed_displacement = {(node, component): 0.0}`, 태그별 견인력, 체적력으로
`galerkin.solve_elasticity_3d`를 부릅니다. 문서 실행과 이 직접 호출은 바이트 단위로 같은 배열을 냅니다. 풀이기의
다른 거부는 `physics.<name>`의 `E-CONTRACT`로 풀이기 자신의 문장과 함께 `run`에 닿습니다("physics.load: the
elastic solve failed: …"). 유한하지 않은 결과는 `E-DOMAIN`으로 거부합니다.

풀이 뒤에는 `mechanics.thermoelastic3d`처럼 백스톱이 하중 척도의 1e-8을 넘는 자유 잔차를 거부합니다("the
elastic system is too ill-conditioned to solve accurately …"). 여기서 척도는 사면체에 걸친 max |σ_ij| ·
V^(2/3)의 최댓값, 즉 응력 × 요소 면적입니다. 하중이 없으면 척도는 0이고 정확히 0인 잔차만 받으므로, 하중 없는
문서는 0을 답합니다.

`"results": {"mesh_check": true}`는 모든 사면체를 여덟으로 나누어 문서를 다시 풀고, 변위가 얼마나 달라졌는지와 메시를 더 곱게 하면 최대
응력이 자리 잡을지 알려 줍니다([3D 문서](mesh_check.md#3d-문서)).

## 굽힘에 요소가 모자랄 때의 경고

1차 사면체로 푼 정적 문서(`elasticity3d`, `thermoelastic3d`)와 `modes3d`는 풀이 뒤에
[제 응력으로](../galerkin/stress_recovery.md#문서에서) 판단하고, [볼트나 링크](mechanics_connections3d.md#볼트-이음은-얼마나-정확한가)가 있으면
조임과 하중을 따로 봅니다. 이 절은 다른 3D 구조 종류와, `connections`가 있는 진동수의 이야기입니다.

거기서 `W-P1-LOCKING`(경고, `mesh.element_size`)은 메시와 지지만 보고, x, y, z 가운데 한 축에서 물체가 다음 둘을 모두 만족하면 납니다.

- 받침에서 두께의 2배 이상 뻗어 있습니다. 그 축에 수직인 평면에서, 가장 먼 절점부터 그 축 변위가 묶인 가장 가까운 절점까지의
  거리입니다. 밑면 전체를 고정한 물체에서는 0입니다.
- 그 두께에 걸친 요소가 6개보다 적습니다. 그 축 방향 폭을 요소 크기로 나눈 값입니다. 요소 크기는 물체
  부피의 절반이 그 크기 이상인 사면체에 들어 있는 값이고, 사면체의 크기는 x, y, z 방향 폭 중 가장 큰 것입니다.

| 두께에 걸친 요소 | 끝 처짐, 길이가 두께의 2–5배인 외팔보 | 첫 진동수, 폭 = 두께 | 첫 진동수, 폭 = 길이 |
|---|---|---|---|
| 1 | −65 … −76 % | +28 … +50 % | +61 … +93 % |
| 2 | −42 … −45 % | +10 … +13 % | +29 … +34 % |
| 4 | −18 … −19 % | +3 … +4 % | +10 … +11 % |
| 6 | −8 … −10 % | +2 … +3 % | +5 % |
| 8 | −5 … −6 % | +1 % | +3 % |

기준은 27절점 육면체 메시입니다. 문턱은 이 표를 보고 정했습니다. 표에 쓰지 않은 세 경우(양끝을 고정한 보, 옆면을 고정한 판,
열 층을 쌓은 띠)에서 처짐은 요소 4개일 때 7–17 % 작고 경고가 났으며, 7개일 때 4–7 % 작고 경고가 없었습니다.

선형 사면체에서 이 경고를 내는 종류는 `transient_thermoelastic3d`, `buckling3d`, `harmonic3d`,
`transient3d`, `response_spectrum3d`, `random_vibration3d`, `hygrothermal3d`, `prestressed_modes3d`, `prestressed_harmonic3d`, `rotating_modes3d`입니다. `element_order: 2`인 `thermoelastic3d`, `buckling3d`, `hygrothermal3d`,
`prestressed_modes3d`, `prestressed_harmonic3d`, `rotating_modes3d`는
대신 `W-P2-THIN-PLATE`를 냅니다. 얇은 판에 긴 10절점 사면체를 쓴 경우로, 요소 크기의 제곱이 두께와 뻗은 거리의 곱보다 클 때입니다. 두 규칙은
[`galerkin.slender_solid3d.slender_solids`](../galerkin/slender_solid3d.md)에 있고, 길이가 두께의 1000배일 때까지 잰 값도 거기에 있습니다.

1차 사면체에서 `buckling3d`, `harmonic3d`, `transient3d`, `response_spectrum3d`, `random_vibration3d`는
[풀이의 응력](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)으로도 판단합니다. 둘 다 메시가 거칠다고 보면
경고는 `mesh.element_size`에 하나만 나고, 쓸 크기와 풀이에서 드러난 오차를 함께 적습니다.

이 검사는 하중을 보지 않습니다. 그래서 당김이나 압축만 받는 막대에도 경고하며, 그때는 `accept`로 인정합니다. 인정하지 않으면
`simcase run --strict`는 3으로 끝납니다. 떨어진 물체마다 외곽 상자만 읽으므로 두꺼운 물체의 얇은 부분, 관, 껍데기, L자, 다른
방향으로 얇은 물체는 놓칩니다. 두께의 2배보다 짧은 물체도 알리지 않지만, 거친 메시에서는 역시 부정확합니다. 옆으로 민
정육면체는 요소 2개에서 33 % 덜 움직입니다. 경고는 결과를 바꾸지 않습니다.

### 큰 모델과 AMG 전처리

자유 미지수가 10,000개를 넘으면 탄성 문제는 대부분 반복으로 풀고, 100,000개를 넘으면 반복으로만 풉니다. `"preconditioner": "amg"`는 그 반복을
galerkin의 [대수 다중격자](../galerkin/elasticity3d.md#선택-amg-전처리)로 전처리합니다. 고체의 강체 운동 여섯 개를 아는 다중격자입니다.
선택 설치인 PyAMG가 필요하고(`galerkin[amg]`), 없으면 메시를 만들기 전에 거부합니다. `mechanics.thermoelastic3d`에서는 열 풀이도 이것을
쓰며, `element_order` 1과 2 모두에 쓰입니다. 무엇을 반복으로 푸는지, 무엇을 받아들이는지, 크기 한도는 그대로이고, 이 키가 없는 문서의 답은
비트까지 같습니다.

`mechanics.thermoelastic3d`의 가열한 10 mm 정육면체를 파일 저장까지 돌린 값입니다. 4코어 Linux x86-64 기계의 스레드 하나입니다.

| 미지수 | 반복 수, `"diagonal"` / `"amg"` | 시간 | 최대 메모리 |
|---|---|---|---|
| 221,865 | 2,481 / 91 | 43-54초 / 35-39초(세 번씩) | 0.86 / 1.11 GiB |
| 1,497,780 | 4,730 / 120 | 616, 686초 / 297, 326초 | 3.7 / 6.9 GiB |

미지수 약 200,000개부터 이득이고, 메모리를 더 씁니다. 크기 한도에서 최대 메모리가 기본값의 두 배쯤입니다. 미지수 70,000개쯤의 정육면체는
이 키로 오히려 더 걸립니다.

기본값이 거부하는 모델도 풉니다. 미지수 299,538개인 20 × 20 × 1 mm 외팔 판과 262,701개인 40 × 4 × 4 mm 막대입니다. 거부하는 문장이 이 키를
알려 줍니다.

이 키를 준 문서의 요약은 탄성 풀이가 한 일을 `solver`에 적습니다. `requested`, 반복이 쓴 `preconditioner`(반복 없이 분해했으면 null),
`iterations`, `factorized`입니다. 한 줄로 출력도 합니다. 미지수 100,000개까지는 지지에서 멀리 뻗은 물체를 전처럼 분해하며, 그때 이 키는
아무것도 바꾸지 않습니다.

하나도 풀기 전에 정한 문서 22개로 판정했습니다(2026-12-23). µm, mm, m의 정육면체, 롤러 지지, 푸아송비 0.49와 0.499, 1e3-1e6배 무른 층, 얇은
접착층, 판, 막대, 가열한 적층, 10절점 사면체입니다. 작은 문서의 기준 해는 long double로 보정한 분해입니다.

| 검사 | 결과 |
|---|---|
| 작은 문서와 10절점 문서 17개에서 받아들인 답: 기준 해와 변위 1e-9, 응력 1e-8 이내 | 충족: 3e-11과 1e-10. 기본값은 2e-9 이내이며, 1e5배 무른 층을 분해한 경우입니다 |
| 기본값이 푸는 큰 문서(미지수 215,475-299,538개): 같은 답 | 충족: 2e-14와 5e-14, 문서 3개 |
| 기본값이 거부하는 큰 문서 | 둘 다 풂. 보정을 1000배 엄하게 해도 2e-11만 움직임 |
| 반복에 넣은 결함 넷: 틀린 답을 받아들이지 않음 | 충족: 최대 1e-11. 둘은 분해로 끝남 |

1e6배 무른 층은 어느 전처리로도 너무 나쁜 조건이라며 거부합니다.
육면체 문서와, 볼트나 연결이 있는 문서는 이 키를 받지 않습니다.

## 결과

결과 형식은 `mechanics.elasticity3d-result-v1`, 배치는 `elasticity3d-p1-node-tet-regions-v1`입니다.
`summary.json`에는 `mechanics.thermoelastic3d`의 봉투, 필드 맵, 경로, 영역, 재료, 메시, 되돌려 적은 `supports`,
`traction`, `gauge_pressure`, `body_force_density`(없으면 null), 그리고 다음 값이 있습니다:

| 요약 키 | 뜻 |
|---|---|
| `maximum_displacement`, `maximum_displacement_node`, `maximum_displacement_position` | 가장 큰 절점 \|u\|(m), 그 절점과 위치 |
| `maximum_von_mises_stress_by_region` | 영역마다 사면체별 von Mises 응력의 최댓값(Pa) |
| `reaction_force_by_support` | `{support: {"unit": "N", "values": [Fx, Fy, Fz]}}`, [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#지지별-반력)처럼 나눔 |
| `reaction_moment_by_support` | `{지지: {"moment": {"unit": "N m", …}, "about": {"unit": "m", …}}}`: 지지 면의 도심 `about`에 대한 지지 견인력의 모멘트. 힘과 함께 어느 점에 대해서도 하중과 평형을 이룸. 볼트의 힘은 [받침을 잡는 볼트](mechanics_connections3d.md#받침을-잡는-볼트의-힘)를 볼 것 |
| `reaction_sign` | 부호 규약을 문장으로, `mechanics.thermoelastic3d`와 같음 |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | 전체 반력, 가한 힘과 반력의 합, 가장 큰 자유 잔차(N) |
| `rounding` | `checked`와, 반올림이 변위와 변형률을 아직 얼마나 움직였을 수 있는지의 상대값([가늘고 긴 물체의 반올림](../galerkin/elasticity3d.md#가늘고-긴-물체의-반올림)). `checked`가 false이면 숫자는 null이고 인쇄되는 보고에도 적습니다 |
| `applied_force` | 절점 체적력과 견인력의 합(N) |
| `strain_energy` | ½ Σ V σ:ε(J), 고정 변위가 0이면 ½ u · f와 같음 |

`fields.npz`에는 메시(`node_coordinates`, `tetrahedra`, `tetrahedron_regions`), 고체(`displacement`, `strain`,
`stress`, `von_mises_stress`, `applied_force`, `reaction_force`, `residual_force`), 붙잡힌 성분
(`prescribed_node_ids`, `prescribed_components`)이 `mechanics.thermoelastic3d`의 이름대로, 열 배열 없이
있습니다. 다른 형식으로 내보내기는 이 배치를 지원하지 않는다고 거부하므로 `fields.npz`를 읽습니다.

## 작은 변형률 이론

`W-SMALL-STRAIN`(경고, `physics.<name>`)은 해 자체가, 그 해를 구한 이론에 비해 너무 크게 돌거나 변형되면 풀이 뒤에 납니다.
결과는 바뀌지 않습니다.

| 형식 | 알리는 때 |
|---|---|
| `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.transient3d`(처짐이 가장 클 때) | 부피의 1 %가 0.3 rad보다 크게 돌거나 5 %보다 크게 변형됨 |
| `mechanics.plate2d`, `mechanics.shell3d` | 회전이 0.3 rad보다 큼 |
| `mechanics.frame3d` | 변형된 골조의 평형을 풀면 변위, 한 부재의 처짐, 지지를 움직이는 힘이 몇 % 넘게 달라지거나 하중이 좌굴 하중을 넘음([자기 검사](frame3d.md#실행이-자기-답에-대해-알리는-것)) |
| 온도가 있는 `mechanics.plate2d` | 처짐이 두께의 절반보다 클 때도 |
| `mechanics.elasticity2d`(지지가 0), `mechanics.elasticity3d`, 온도가 없는 `mechanics.shell3d`와 `mechanics.plate2d` | 큰 변형 이론이 처짐을 10 %쯤보다 크게 바꿀 때도. 직교이방성 재료가 있으면 보지 않음 |

끝에 하중을 받는 외팔보의 처짐은 끝 회전 0.3 rad에서 약 4 %, 0.5 rad에서 10 % 틀립니다. 전에는 처짐이 길이의 95 %에 이른 문서도
말없이 풀렸습니다. `"accept": {"W-SMALL-STRAIN": "이유"}`가 이를 인정합니다.
[`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md)는 큰 변형을 따라가고,
[`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md)는 판과 쉘의 큰 처짐을 따라갑니다.

**경고가 없다고 좌굴하지 않는다는 뜻은 아닙니다.** 좌굴 하중을 넘은 기둥은 옆 하중이 충분히 굽힐 때만
알립니다. 이를 검사하는 `mechanics.frame3d`만 다릅니다. [`mechanics.buckling3d`](mechanics_buckling3d.md)나
[`mechanics.frame_buckling3d`](frame3d.md)를 쓰십시오.

**끝이 안으로 움직일 수 없는 얇은 물체**는 회전이 기준보다 훨씬 작을 때도 굽으면서 늘어납니다. 길이가 두께의 20배이고 양 끝을 고정한
띠는 선형 처짐이 두께의 0.93배일 때 선형 이론이 처짐을 32 % 크게 줍니다. 탄성 형식 둘은 이것도 판단하며, 가는 물체의 처짐이
영향을 줄 만큼 크면 선형 풀이를 한 번 더 합니다. 메시지에 비율이 있습니다: [무엇이고 무엇을 놓치는지](../galerkin/large_deflection.md).
**가열한 쉘과 열탄성 형식은 판단하지 않습니다.** 쉘은 풀이 시간의 1~2 %로 판단합니다. 볼트, 링크, 스프링이 있는 문서는 그것까지 넣어 판단합니다.

판 문서에는 가장자리가 안으로 움직일 수 있는지를 적을 수 없습니다. 추정은 지지한 가장자리가 움직일 수 없다고 봅니다(적층판의
`membrane_supports`는 그대로 씁니다). 그래서 안으로 미끄러지는 두 맞은편 지지 사이의 판은 선형 이론이 맞는데도 알립니다. 지지가 가장자리를
안으로 움직이게 두면 이 경고를 인정하십시오. 모드, 좌굴,
접촉, 소성 문서는 판단하지 않습니다.

## 육면체

`"mesh": {"element_size": "0.5 mm", "element_type": "hexahedron"}`에 `element_order` 1(셀마다 8절점)이나 2(27절점)를 주면 같은 문서를
상자 모양 셀의 격자 위에서 [`galerkin.hexahedra`](../galerkin/hexahedra.md)로 풉니다. 이 키는 `mechanics.elasticity3d`,
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)(열과 고체를 한 메시에서), [`mechanics.modes3d`](mechanics_modes3d.md)가
받고, 다른 종류는 모두 이름을 대며 거부합니다. 없거나 `"tetrahedron"`이면 아무것도 바뀌지 않습니다. 육면체에는 `element_order`가 필수입니다.
메셔가 필요 없어 meshloom 없이도 상자를 풉니다.

**언제 쓰나.** 이 종류의 사면체는 굽힘에서 너무 뻣뻣합니다. 같은 문서를 고운 27절점 메시와 비교한 오차입니다(그 메시는 외팔보에서 보 이론과
0.09 % 다릅니다).

| 모델, `element_size` | 사면체 | 육면체, 차수 1 | 육면체, 차수 2 |
|---|---|---|---|
| 외팔보 10 × 1 × 1 mm, 끝 전단, 끝 처짐, 1 mm | −66 %, 미지수 204 | −0.54 %, 132 | −0.18 %, 567 |
| 같은 것, 0.25 mm | −17 %, 5,460 | −0.27 %, 3,075 | −0.03 %, 19,683 |
| 한 변을 고정한 판 20 × 10 × 0.5 mm, 첫 진동수, 1 mm | +118 %, 3,366 | +0.04 %, 1,386 | +0.07 %, 7,749 |

| 모델 | 쓸 것 |
|---|---|
| 판, 띠, 외팔보, 층 구조: 휘는 것, 셀이 층 두께보다 넓은 것 | 육면체, `element_order` 2. 두께에 필요한 셀은 변위, 진동수, `corner_stress`에는 1개, 셀 평균인 `stress`와 `von_mises_stress`에는 6개 |
| 같은 모델에서 미지수를 아껴야 할 때 | 육면체, 1. 이 격자의 셀은 늘 직육면체라 8절점이 잠기지 않습니다 |
| 뭉툭한 블록 | 육면체 2. 열응력은 10절점 사면체도 비슷합니다 |
| 넓은 물체에 흩어진 작은 상자가 많을 때 | 셀 수부터 봅니다(아래) |
| 둥글거나 기운 면 | 사면체 |

**형상.** 상자, 전면 층, 사각 단면 extrude, 배경, 빈 곳입니다. 모든 면이 x, y, z에 수직이어야 합니다. 원기둥, 구, 원·사다리꼴·다각형 단면의
extrude, footprint 층은 메시를 만들기 전에 그 피처에서 `E-3D-COMBINATION`으로 거부합니다. 사면체로 몰래 바꾸지 않습니다.

**격자.** 격자선은 모든 면을 지나 물체 전체를 가로지르고, 구간마다 `mesh.element_size` 이하가 되는 가장 적은 수로 똑같이 나눕니다. 얇은 층은 셀 하나가
됩니다. 경계 이름, 선택, 경계 태그, 영역 이름은 같은 문서의 사면체 메시와 같습니다. `simcase.build_hexahedra3d(document)`는 풀지 않고 격자만
주고, `simcase.quadratic_hexahedra3d`는 그 격자의 27절점 메시를 줍니다. `simcase.estimate_hexahedra3d(document)`는 격자를 만들지 않고 셀과 절점의
정확한 수를 답하며, 한도를 넘는 크기는 거부합니다. 작은 상자의 격자선도 물체를 가로지르므로 상자가 많으면 셀이 불어납니다. 100 × 100 × 4 µm 층에 2 µm 비아, 크기 5 µm:

| 비아 | 1 | 4 | 16 | 64 |
|---|---|---|---|---|
| 셀 | 1,452 | 1,872 | 5,040 | 42,822 |

`I-MESH-ESTIMATE`가 정확한 셀 수와 셀의 가장 긴 변과 짧은 변의 비를 알려 줍니다. `mesh.element_count_limit`을 넘으면 셀을 만들기 전에
거부합니다(`E-MESH-ESTIMATE`). 두께의 10,000배보다 긴 셀이 있으면 `W-MESH-ASPECT`가 거의 겹친 두 면을 적습니다.

**결과.** `fields.npz`에는 사면체 대신 `hexahedra` (H, 8 또는 27)와 `hexahedron_regions`가 있고, 절점 순서는
[`galerkin.hexahedra`](../galerkin/hexahedra.md#메시-형식)와 같습니다. 배치 이름은 `elasticity3d-hex8-node-cell-regions-v1`, `-hex27-`과
열·모드의 대응 이름입니다. `stress`, `strain`, `von_mises_stress`는 셀 평균이라 셀 안의 굽힘이 빠집니다. `corner_stress` (H, 8, 3, 3)는 셀마다 꼭짓점
`hexahedra[:, :8]`의 응력이고, `maximum_corner_von_mises_stress_by_region`은 그 von Mises 응력의 최댓값입니다. 끝에 1 MPa 전단을 준 10 × 1 × 1 mm
외팔보에서 가장 큰 굽힘 응력은 보 이론으로 고정단에서 60 MPa, 가운데에서 30 MPa입니다(여기서 푸아송비는 0.3).

| 두께의 셀 수, `element_order` | 셀 평균 von Mises 최댓값 | 고정단 꼭짓점 σ_xx | 가운데 꼭짓점 σ_xx |
|---|---|---|---|
| 1, 1 | 1.7 MPa | 54.4 MPa | 32.8 MPa |
| 1, 2 | 1.7 MPa | 59.7 MPa | 30.3 MPa |
| 2, 1 | 28.7 MPa | 57.4 MPa | 31.4 MPa |
| 2, 2 | 27.6 MPa | 62.9 MPa | 30.1 MPa |
| 4, 2 | 42.8 MPa | 71.5 MPa | 30.0 MPa |

고정단 값이 메시를 줄일수록 커지는 것은 고정한 모서리에서 정확한 3D 응력이 무한대이기 때문입니다. 받침에서 두께의 2배 이상 뻗은 물체의 두께에 셀이
6개보다 적으면 `W-CELL-MEAN-STRESS`(경고, `mesh.element_size`)가 납니다. 셀이 n개면 평균에서 가장 큰 굽힘 응력의 약 n분의 1이 빠집니다. `accept`로
인정하며, 인정하지 않으면 `simcase run --strict`는 3으로 끝납니다. 그보다 짧은 물체는 알리지 않습니다. 두께를 물체 전체로 재므로 두꺼운 물체의 얇은 부분도
알리지 않습니다. 4 mm 블록에 붙은 0.5 mm 핀에서 보 이론은 120 MPa인데 셀 평균의 최댓값은 17.5 MPa, 꼭짓점은 135 MPa였고 경고가 없었습니다. 하중은 보지 않아,
한쪽 끝을 고정하고 당기기만 하는 막대도 알립니다.
`strain_energy`는 절점 힘이 한 일의 절반입니다.

**한계.**

- 격자 전체에 `mesh.element_size` 하나만 씁니다. `mesh.controls`와 피처의 `element_size`는 거부합니다(`layers` 하나뿐일 때 그 크기는 받습니다).
  `results.derived`, `results.mesh_check`와 온도에 따른 열전도도 표, `orthotropic` 재료도 거부합니다.
- Studio는 육면체의 `mechanics.elasticity3d`와 `mechanics.modes3d`를 받고([방법](studio_3d.md#육면체에서)) `mechanics.thermoelastic3d`는
  받지 않습니다. `simcase.export`는 이 배치를 변환하지 않습니다. 둘 다 이유를 적습니다.
- `solve_elasticity3d`와 같은 함수들은 사면체 메시만 받습니다.
- [대류가 고정 온도와 만나는 곳의 거친 요소](thermal_regions2d.md#고정-온도-옆의-대류)를 알리는 `W-CONVECTION-CORNER`도 사면체처럼 납니다. 계수는
  삼각형과 사면체에 맞춘 것입니다. 육면체의 90°, 180°, 270° 모서리에서 말한 몫은 참값의 0.46–1.9배였고, 5 %를 넘는데 놓친 것은 없었습니다.
- [작은 변형률 이론](#작은-변형률-이론)은 이 요소의 변형률로 사면체와 똑같이 판단합니다. 양끝을 고정하고 300 bar로 누른 60 × 10 × 1 mm 띠판은
  2026-12-24까지 처짐이 59.5 mm인데도 말이 없었습니다.
- 크기, 변위 미지수(3 × 절점)로: 정적 풀이는 차수 1에서 520,000, 차수 2에서 310,000까지입니다. 65,000과 73,000을 넘으면 반복법으로만 풀며(차수 2의 얇거나 가는 격자는 직접 풀 수도 있음, 다음 항목), 이 둘이 `mechanics.modes3d`의 한도입니다(`E-MESH-COUNT`). 강철 정육면체를 새 프로세스, 한 스레드로 풀어 최대 메모리가 4,096 MiB 안에 든 가장 큰 점입니다: 정적 526,848(2,751 MiB, 157초)과 311,469(3,772 MiB, 156초), 모드 65,856(4,077 MiB, 229초)과 73,167(3,449 MiB, 200초). 그다음 점인 862,488, 397,953, 73,167, 89,373은 넘었습니다
- 미지수 73,000을 넘는 차수 2의 정적 풀이도, 어림한 메모리가 3 GiB 이하이면 직접 풀 수 있습니다. 어림은 격자의 가장 작은 단면을
  셉니다. 그래서 41 × 31 × 3칸의 기판(미지수 80,463개)은 모두 14초에 풀립니다(한도에 가까운 다른 모양은 17–116초). 반복법만으로는 납작한 칸 때문에 80초 뒤에 포기했습니다.
  처음의 한도 4 GiB는 등록, 미충족입니다. 22 × 22 × 9칸의 격자가 4.54 GiB를 써서 지켜야 할 4,096 MiB를 넘었습니다. 3 GiB에서는 새 모양
  여섯이 많아야 3.38 GiB를 썼습니다.
- 푸아송비 0.5 근처와 아주 납작한 셀은 [요소의 한계](../galerkin/hexahedra.md#한계)를 보십시오.

**검증.** 구현 전에 등록했습니다. `tests/simcase/test_mechanics_hexahedra3d.py`.

| 점검 | 등록 | 측정 |
|---|---|---|
| D0 키가 없는 문서 일곱, 전과 후 | 배열이 모두 같음 | 같음 |
| D1 실행과 `galerkin.hexahedra`를 직접 부른 결과, 세 종류, 두 차수 | 같음 | 같음 |
| D2, D3 영역 부피, 경계 이름과 선택의 넓이를 형상의 정확한 정수와 비교 | 1e-12 | 충족 |
| D4 겹친 상자에서 균일 당김과 자유 팽창 | 1e-10 | 충족 |
| D5 길이가 두께의 10배인 외팔보, 두께에 셀 2개, Timoshenko와 비교 | 2 % | −1.3 %(차수 1), −0.8 %(2) |
| D6 길이가 두께의 40배인 띠의 첫 진동수, 두께에 셀 2개, Euler–Bernoulli와 비교 | 1 % | −0.03 %, −0.04 % |
| D7 3층 띠(0.5, 0.02, 0.3 mm)의 곡률, 1 mm | 0.5 % | −0.002 %, 0.000 % |
| D8 자중을 받는 기둥: 변위의 차수, 차수 2에서는 정확 | 1.8; 1e-10 | 2.00; 충족 |
| D8 기둥의 축 방향 모드: 차수 | 1.8, 3.5 | 2.00, 3.93 |
| D9 고정 온도나 열유속과 대류를 받는 층 벽: 온도와 열 | 1e-10 | 충족 |
| D10 반력과 하중·모멘트, µm와 m의 같은 모델 | 1e-9 | 충족 |
| D11–D13 거부: 형상, 차수, 다른 종류, 강체 운동 | 코드와 경로. 강체 운동은 사면체 실행과 같은 문장 | 충족 |
| D14 미리 센 셀 수와 만든 셀 수 | 같음 | 같음 |
| D15, D16 Studio는 이름을 대며 거부, meshloom 불필요 | 적은 대로 | 충족 |

상자 속 상자에는 D4 말고 정확해가 없습니다. 비아가 든 층 구조는 점점 고운 메시의 10절점 사면체와만 비교했습니다(최대 변위가 차수 2, 0.5 µm에서
9.07e-11 m, 사면체 0.6 µm에서 9.02e-11 m이고 둘 다 아직 커지는 중입니다).

## 검증

`tests/simcase/test_mechanics_elasticity3d.py`에 구현 전에 정한 검사가 있습니다(2026-12-04). Linux에서
2026-12-04에 측정했습니다:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| ME1 | 위 문서를 사면체로 바꾼 것(`model3d-via-stack.json`, z0 고정, x1에 견인력, meshloom 경로)를 `simcase.run`으로 실행해 직접 호출한 `solve_elasticity_3d`와 비교. `mesh3d_from_arrays` 재읽기에서 `solve_elasticity3d`로도 비교 | u, σ, 반력의 SHA-256 동일 | 동일 |
| ME2 | 재료 하나(E 200 GPa, ν 0.3), x0·y0·z0 롤러, x1에 10 MPa 견인력, extrude·meshloom·builder 경로, σ = t eₓeₓ, u = (t x/E, −ν t y/E, −ν t z/E)와 비교 | u ≤ 상대 1e-10, σ ≤ 1e-9 t | u ≤ 2.3e-15, σ ≤ 8.6e-15 |
| ME3 | ME2에서 x1에 10 MPa 게이지 압력, 그리고 롤러를 x1로 옮기고 x0에 압력 | ME2와 같음, 하중 면이 물체 안쪽으로 이동 | ME2와 같음 |
| 정육면체 | x0·y0·z0 롤러, x1·y1·z1에 같은 압력(extrude, meshloom), σ = −p I, ε = −p(1 − 2ν)/E I와 비교 | u ≤ 1e-10, σ ≤ 1e-9 p, ε ≤ 1e-10 | ≤ 2.2e-15, ≤ 3.9e-15, ≤ 7.6e-15 |
| ME4 | z 방향 기둥 0.1 × 0.1 × 0.4 m(E 200 GPa, ν 0이라 3D 해가 1D 해와 같음), z0 고정, 네 옆면 롤러, −z 방향 자중 b = 7850 × 9.81 N/m³, 50, 25, 12.5 mm(extrude 경로), u_z = −(b/E)(L z − z²/2), σ_zz = −b(L − z)와 비교 | 반감마다 중심 변위 RMS 차수 ≥ 1.8, 중심 응력 RMS 비 ≤ 0.75(또는 오차 ≤ 1e-10 bL), 사면체 ≥ 4배와 z 수준 ≥ 2배, 반력 = 무게(1e-10 이내) | 차수 1.98, 1.99, 비 0.508, 0.504, 사면체 384, 3072, 24576과 수준 9, 17, 33, 통과 |
| ME5 | 운동을 풀어 주는 지지(네 묶음), 곡면의 압력, 붙잡힌 성분의 하중, 한 면의 하중 두 개, 물체 안쪽 하중, E 누락, ν ∈ {0.5, −1, 0.7, −1.5} | 풀이 전에 문장으로 거부 | 모두 |
| ME6 | 위 문서에 견인력 (1, 0.3, −0.2) MPa와 체적력 (1e9, 0, −2e9) N/m³: \|Σ(가한 힘 + 반력)\| / \|Σ 가한 힘\| | ≤ 1e-8 | 6.5e-16 |

가장 고운 기둥은 자유 미지수가 12,768개라 galerkin이 반복법으로 풉니다. 크기마다 백스톱 비를 이산화 오차와
견주어 그 1e-3 이하인지 확인합니다(측정 3.9e-14, 1.0e-13, 5.8e-13).

**독립 참조.** 같은 메시에서 scikit-fem이 견인력, 압력, 체적력에 대해 이 종류와 7.1e-15 안으로 일치합니다
(기준 1e-9): [하중이 있는 3D 고체역학](../../reference-comparisons.md#하중이-있는-3d-고체역학). 엔진 자체의
scikit-fem 검사는 `tests/galerkin/test_crosscheck_skfem_elasticity3d.py`입니다.

**ME7과 ME8(스터디, 기록만 하고 판정 없음).** `tests/simcase/test_mechanics_elasticity3d_study.py`:

- ME7, 10 × 1 × 1 mm 외팔보(E 200 GPa, ν 0.3), 왼쪽 끝 고정, 오른쪽 끝에 −z 방향 1 MPa 전단, Euler–Bernoulli 끝
  처짐 P L³/(3 E I) = 2.0e-5 m와 비교(이 L/h에서 전단 변형이 약 1 %를 더하며 아래 오차에 들어 있음):

  | 요소 크기 | 사면체 | 끝 처짐 | 오차 |
  |---|---|---|---|
  | 0.5 mm | 984 | 1.097e-5 m | 45.1 % |
  | 0.25 mm | 7032 | 1.654e-5 m | 17.3 % |
  | 0.125 mm | 56208 | 1.895e-5 m | 5.2 % |

  반감마다 기울기 1.38, 1.73. 통과를 주장하지 않습니다.
- ME8, `mechanics.thermoelastic3d`의 1e-8 선을 정한 두 띠에 열 대신 끝 전단 1 kPa를 준 백스톱 비
  ([한계의 표](#한계)).

## 한계

- **선형 사면체는 굽힘에 뻣뻣합니다.** ME7의 외팔보는 0.5, 0.25, 0.125 mm에서 Euler–Bernoulli 끝 처짐과
  45 %, 17 %, 5.2 % 차이가 납니다. 실행이 `W-P1-LOCKING`으로 알리지만
  [놓칠 때도 있으므로](../galerkin/stress_recovery.md#한계) 굽힘이 주된 결과는 메시를 세분해 확인합니다.
- **가는 외팔보에 견인력을 주면 백스톱의 여유가 약 6배로, `mechanics.thermoelastic3d`의 약 100배보다 작습니다.**
  척도는 가장 큰 가한 절점력으로 등록했습니다. 그러면 지지된 띠의 자유 잔차가 1e-8 선보다 79–200배 위였습니다
  (ME8의 중단 조건). 굽힘에서는 내부 힘이 가한 절점력보다 약 길이 / 두께배 크기 때문입니다. 측정 뒤 척도를
  가장 큰 응력 × 요소 면적으로 바꿨습니다. 끝 전단 1 kPa에서 척도별 자유 잔차:

  | 척도 | 40 × 0.2 × 0.1 mm, 0.2, 0.1, 0.05 mm | 360 × 0.2 × 0.01 mm, 0.2 mm |
  |---|---|---|
  | 가장 큰 가한 절점력(등록) | 7.9e-7, 1.4e-6, 2.0e-6 | 0.22 |
  | 가장 큰 반력 | 6.7e-10, 1.4e-9, 1.6e-9 | 7.8e-7 |
  | 가장 큰 max \|σ_ij\| · V^(2/3)(사용) | 1.25e-9, 1.42e-9, 1.68e-9 | 9.6e-6 |

  360 mm 띠는 0.1, 0.05 mm에서 크기 한도를 넘습니다. 열 종류는 40 mm 띠에서 7.6e-11–1.2e-10을 측정했습니다. 이보다
  가는 부품은 지지가 붙잡아도 거부될 수 있습니다. 더 짧거나 두껍게, 또는 판으로 모델링합니다.
- **기둥 끝 변위는 판정하지 않고 기록합니다.** 반감마다 차수 1.8 이상으로 줄거나, 1D 선형 요소처럼 절점에서
  정확하다고 등록했습니다. 측정 차수는 1.70, 1.84였습니다. 층으로 나눈 사면체 메시는 절점에서 정확하지 않습니다.
  절점 최대 오차는 끝 값의 5.1e-3, 1.6e-3, 4.4e-4입니다. 이 숫자를 본 뒤 판정을 엄격한 감소만으로 바꿨습니다.
  판정되는 수렴 근거는 ME4의 변위 RMS 차수와 응력 비입니다.
- 게이지 압력은 x, y, z 중 하나에 수직인 평면에서만 받습니다. 곡면이나 기울어진 면은 견인력으로 줍니다. 이름마다
  상수 견인력 벡터 하나, 메시 전체에 체적력 하나입니다. 영역별 체적력, 밀도에서 오는 중력, 점 하중, 0이 아닌
  고정 변위는 없습니다.
- 롤러는 `mechanics.thermoelastic3d`처럼 x, y, z 중 하나에 수직인 평면에서만 받습니다. 모든 경계면은 붙어 있고,
  소변형률이며, 재료는 상수이고 등방 또는 직교이방성입니다.
- 변위 미지수 1,500,000개의 크기 한도(`E-MESH-COUNT`)는 `mechanics.thermoelastic3d`와 같고, 미지수 100,000개를 넘을
  때의 규칙도 같습니다: 탄성 연립방정식을 반복만으로 풀며, 반복이 풀지 못한 모델은 거절합니다
  ([한계](mechanics_thermoelastic3d.md#한계)).
- `run`의 결과는 다른 형식으로
  내보내지 않습니다.
