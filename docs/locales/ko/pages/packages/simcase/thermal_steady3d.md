# 3D 구성 요소의 정상 열(`thermal.steady3d`)

[English](../../../../../packages/simcase/thermal_steady3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](thermal_steady3d_tutorial.md)부터 보세요.

`thermal.steady3d`는 형식 0.3 문서에서 버전 1 형상 블록([형상 문서](geometry_document.md))의 `3d` 구성 요소
하나에 대해 정상 열전도 −∇·(k∇T) = Q를 풉니다. 얇은 종류입니다. [영역의 `thermal.steady2d`](thermal_regions2d.md)
키 가운데 3D에 맞는 것을 받고, 구성 요소를 5단계 경로 가운데 하나로 메시한 뒤 `galerkin.solve_steady_heat_3d`로
풉니다. Studio의 [3D 보기](studio_3d.md#실행)가 이 종류를 실행합니다.

```json
{
  "openphysics": "0.3",
  "name": "three-layer slab",
  "geometry": {"version": 1, "components": {"pkg": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "a", "thickness": 1, "material": "lower"},
      {"name": "b", "thickness": 0.5, "material": "core"},
      {"name": "c", "thickness": 1, "material": "upper"}]}]}}},
  "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                "core": {"thermal_conductivity": "0.01 W/(m K)"},
                "upper": {"thermal_conductivity": "1 W/(m K)"}},
  "physics": {"heat": {"type": "thermal.steady3d",
                       "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
  "mesh": {"element_size": "0.4 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("slab3d.json"))
result.temperature, result.reaction_heat_rate     # 노드마다, K와 W
result.save("out/")                               # summary.json, fields.npz, model.json, log.txt
```

## 메시 경로

경로는 계약의 [메시 생성기 경로](geometry_document.md#5단계-컴파일-조건2026-11-27-보완)를 따릅니다.

| 구성 요소 | 경로 | 외부 태그 |
|---|---|---|
| 판 층으로 된 `layers` 피처 하나 | `meshine.extrude`: 도메인 사각형을 요소 크기로 meshine이 메시하고, 그 두께 이하의 하위 층으로 층 높이를 따라 압출 | `z0`, `z1`, 발자국 옆면 `left`, `right`, `bottom`, `top` |
| meshloom 경로가 받는 [상자, 판 층, 압출](geometry_engine3d.md)의 그 밖의 조합 | meshloom을 거치는 `simcase.build_mesh3d`(**실험 단계**) | 도메인 면에 `x0`–`z1`, 그 밖에 `void`, 또는 `boundary_tags` |
| [meshloom builder 모양](geometry_engine3d.md#builder-모양의-원통과-구슬라이스-3) 하나의 원통이나 구 | "builder": builder를 거치는 `simcase.build_mesh3d`(**실험 단계**) | 도메인 면에 `x0`–`z1`, 그 밖에 `void`; 부분 `<id>.side`, `<id>.bottom`, `<id>.top`, `<id>.surface` |

층은 도메인의 `zmin`과 `zmax`로 자릅니다. 도메인이 층보다 높거나 낮은 곳까지 뻗으면, 재료가 있는 배경은 나머지를 영역
`background`로 채우고 빈 배경은 비워 둡니다. 비워 둔 때의 `z0`과 `z1`은 층의 가장 낮은 면과 가장 높은 면입니다. 메시의
크기는 하나이며, 층의 크기와 (배경을 메시할 때) 배경의 크기 가운데 작은 쪽입니다. 피처 id에 준 `heat_source_density`는
그 층에만 들어갑니다. 그래서 배경을 메시할 때는 층의 이름을 `background`로 할 수 없습니다. 도메인이 자르거나 뺀 층은
알립니다(`I-LAYER-CLIPPED`, 정보).

층은 z로 쌓이므로 `top`과 `bottom`은 도메인의 `ymax`와 `ymin`에 있는 옆면입니다. 쌓은 층의 윗면과 아랫면은 `z1`과
`z0`입니다. 윗면이나 아랫면을 뜻했을 수 있는 자리에 옆면을 쓴 문서에는 `W-TOP-IS-A-SIDE`가 나옵니다. 모두 찾지는
못합니다. `bottom`에 지지를 주고 `z1`에 하중을 준 문서는 옆면에서 잡은 외팔보일 수도 있기 때문입니다. 옳은 문서에
경고할 때도 있습니다. `z1`을 데우고 `z0`, `right`, `top`을 식히는 4분의 1 모형은 `top`을 옆면이라는 뜻으로 옳게 씁니다. 그때는 구성
요소에 `"accept": {"W-TOP-IS-A-SIDE": "4분의 1 모형: top은 식히는 바깥 옆면"}`처럼 까닭을 적습니다.

결과의 `route`(요약의 `mesh_route`)가 어느 경로였는지 알려 줍니다. 발자국 층이 있는 단독 `layers` 피처는 거부합니다. 이 경로는 도메인의 사각형 전체를 압출하기 때문입니다. 발자국의 영역마다 `extrude` 피처로 적으십시오. 압출 경로의 면은 태그만 가지므로 그 경로에서는 `selections`와 `boundary_tags`를 거부합니다.
그래서 상자를 `layers` 피처 하나로 바꿔 쓰면 옆면 이름도 `x0`, `x1`, `y0`, `y1`에서 `left`, `right`, `bottom`,
`top`으로 바뀝니다.

## 이미 있는 메시에서

메시와 풀이를 따로 돌릴 수 있습니다. 예를 들어 메시를 다른 프로세스에서 만듭니다(Studio의
[3D 열 실행](studio_3d.md#실행)이 이렇게 합니다).

- `simcase.build_thermal3d_mesh(document, component=None)`는 이 종류가 풀 메시를 위 경로 표대로 만듭니다.
  판 `layers` 하나만 가진 구성 요소는 `meshine.extrude`의 `galerkin.Mesh3D`, 그 밖에는 `build_mesh3d`의
  `Mesh3DResult`입니다. 문서에 physics 블록이 없어도 됩니다. 압출 경로의 크기는 문서 읽기가 바꾸는 대로
  바꾼 `mesh.element_size`입니다.
- `simcase.thermal3d_mesh_route(document, component=None)`는 메시하지 않고 `build_thermal3d_mesh`가 그 구성 요소에
  쓰는 경로를 답합니다: `"extrude"`, `"builder"`(builder 모양의 원기둥이나 구)나 `"meshloom"`(일반 원기둥과 구도). `simcase.estimate_mesh3d`와 실행도 같은 경로를 답합니다.
- `simcase.thermal3d_takes_selections(document, component=None)`는 실행이 그 구성 요소에서 이름 있는 선택과 경계 태그를 받는지
  답합니다: 원기둥이나 구가 있으면(builder 모양이든 아니든) 실행이 그것들을 거부하므로 `False`입니다. `3d`가 아닌 구성 요소는 거부합니다(`GeometryError`).
- `simcase.heat_rates_by_name(points, faces_by_key, nodes_by_key, reaction)`는 절점 반작용 열유량에서 고정 온도 이름마다의
  열전달률(W)을 줍니다. 실행 요약과 같은 규칙입니다(절점을 공유하는 이름은 일관 경계 열속으로 나눔).
- `simcase.mesh3d_from_mesher(arrays)`는 메셔 배열(`nodes`(미터), `tetrahedra`, `regions`, `region_names`, `boundary_faces`,
  `meshloom.generate3d`가 주는 형태)의 galerkin 3D 메시입니다.
- `simcase.solve_fixed_temperature_heat3d(mesh, fixed, conductivity, heat_source_density=0.0)`는 그 메시에서 열전도율 하나(W/(m·K)),
  균일한 체적 발열률(W/m³), `fixed`의 경계 이름마다 고정 온도(K)로 정상 열전도를 풀고 `(solution, rates, solver_version)`을
  돌려줍니다: galerkin의 해, 이름별로 바디에 들어가는 열전달률(`heat_rates_by_name`), galerkin 버전. 절점을 공유하는 두 이름은
  그 절점에 같은 온도를 줘야 합니다(`ValueError`).
- `simcase.solve_steady_heat3d(mesh, prescribed_temperature, thermal_conductivity, heat_source_density=None,
  inward_heat_flux=None, convection=None)`는 그 메시에서 영역별 열전도율(W/(m·K)), 선택적인 영역별 체적 발열률(W/m³),
  절점별 고정 온도(K), 경계 이름별 선택적인 유입 열유속(W/m²)과 대류(h는 W/(m²·K), 주위 온도는 K)로 정상 열전도를
  풀고(자료가 없는 면은 단열) `(solution, solver_version)`을 돌려줍니다. Studio의 CAD 열해석 경로는 `mesh3d_from_mesher`로
  메시를 읽고 모델의 모든 바디를 이 함수로 풉니다(CAD 문서 버전 6). 열수지에서 거부된 풀이는 실패한 정규화 열수지를
  `balance_error` 속성으로 가진 `ValueError`를 던집니다([galerkin의 규칙](../galerkin/thermal3d.md)).
- `simcase.solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature, thermal_conductivity,
  volumetric_heat_capacity, heat_source_density=None, inward_heat_flux=None, convection=None,
  interval_iteration=None)`는 그 메시에서
  시각 `time`(s)에 대해 후진 오일러로 과도 열전도를 풉니다. 초기 온도는 절점별(K)이고, 고정 절점은 고정 값에서
  시작하므로 나머지와 다른 온도의 고정 면은 첫 시각의 계단이 됩니다. 영역별 열전도율(W/(m·K))과 체적 열용량
  (J/(m³·K)), 그리고 `solve_steady_heat3d`의 발열·열유속·대류를 받습니다(발열은 사면체별 값도 됩니다). 이력은
  `thermal.transient3d`처럼 검사합니다. 모든 온도가 유한하고 0 K보다 높아야 하고, 각 구간의 에너지 불균형을 모든 자유
  절점을 1 K 올리는 열유량으로 나눈 값(구간의 수준 오차, K)이 가장 큰 절대 온도의 1e-6 이하여야 합니다.
  `(solution, solver_version, level_error)`, 곧 galerkin의 과도 해, 그 버전, 구간별 수준 오차를 돌려줍니다. 열수지에
  실패하면 `balance_error`(가장 큰 수준 오차를 가장 큰 온도로 나눈 값)와 `interval`(한도를 넘은 첫 구간)을 가진
  `ValueError`를 던집니다. Studio의 CAD 과도 열·줄 발열 경로가 이 함수로 풉니다(CAD 문서 버전 10).
  `interval_iteration`(galerkin의 콜백, `heat_source_density` 없이)을 주면 구간마다 콜백이 풀이 자신의 분해(걸음
  크기마다 하나)로 시도해 원천을 고르며, 결합 반복이 이렇게 씁니다. 검사는 받아들인 구간에 대해 한 번
  합니다.
- `simcase.element_values(mesh, by_region, temperature)`는 `{영역 이름: 수, None 또는 TemperatureTable}`에서
  사면체마다 물성값을 줍니다. 표는 각 사면체의 절점 평균 온도에서 계산하고, 수는 그대로, None은 NaN입니다.
  표 범위를 벗어난 사면체는 영역 이름과 함께 `TableRangeError`를 냅니다. Studio의 결합 CAD 실행이 온도 표를
  이것으로 계산합니다.
- `simcase.record_factorizations(on_factor=None)`는 안에서 실행한 풀이가 만드는 희소 직접 분해를 모두 기록하는 문맥
  관리자입니다(galerkin의 [`factorizations.record_factorizations`](../galerkin/elasticity3d.md)). 기록 목록
  `{"rows", "nnz"}`(`nnz`는 SuperLU가 센 저장 항 수)를 내주고, 기록마다 `on_factor(rows, nnz)`를 부릅니다. 블록
  밖에서는 아무것도 기록하지 않고 풀이도 그대로입니다. Studio의 CAD 실행이 `measured.factors`를 이것으로 잽니다.
- `simcase.solve_electric3d(mesh, prescribed_electric_potential, electrical_conductivity, element_conductivity=None)`는
  그 메시에서 전기전도도
  (S/m, 영역별 상수)가 있는 영역의 정상 전기전도를 풉니다. 전도도가 없는 영역은 절연체입니다. 경계 이름별 고정 전위(V)를
  받고, 나머지 면은 전도 영역과 절연 영역 사이의 면까지 모두 절연입니다. 전도 사면체의 부분 메시에서 풀고(galerkin의
  `electric3d.solve_steady_electric_3d`, 잔차와 전력 수지를 1e-10으로 검사) `(solution, solver_version)`을 돌려주며,
  해는 메시 전체에 대한 것입니다: `electric_potential`(전도체 밖은 NaN), 사면체별 `current_density`와
  `joule_power_density`(절연체에서 0), `conducting`, 이름별 `inward_current`, `inward_electric_power`, `joule_power`.
  전도 영역이 없거나 고정 전위 면이 전도체 밖에 있으면 `ValueError`를 던집니다. Studio의 CAD 전기·줄 발열 경로가 이
  함수로 풉니다. `element_conductivity`(사면체 순서의 (T,) S/m)는 온도 표를 각 사면체 평균 온도에서 계산한 것처럼 전도
  사면체마다 전도도를 주며, 이때 `electrical_conductivity`는 어느 영역이 전도하는지만 정합니다.
- `simcase.solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
  temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)`는 그 메시에서 정적 미소 변형
  탄성을 풉니다. `(node, component)`별 지정 변위(m), 수나 영역별 값으로 주는 영률(Pa)과 푸아송 비, 경계 이름별
  표면력(Pa, 상수 또는 `field(points, normals)`)을 받습니다. 절점 온도(K)를 주면 사면체마다 열 변형률
  `α (T̄_e − T_ref) I`를 더하며, T̄_e는 네 절점 온도의 평균입니다. 풀기 전에 메시의 연결된 부분마다 지정 성분이 강체
  운동 여섯을 모두 묶는지 검사하고, 묶지 못하면 `bodies`(그 부분의 영역 이름)와 `free`(자유로 남은 운동: 병진과,
  이름 붙인 점을 지나는 축 둘레 회전)를 가진 `ValueError`를 던집니다. galerkin의 `elasticity3d.solve_elasticity_3d`나
  `thermoelasticity3d.solve_thermoelasticity_3d`로 푼 뒤 힘 평형과 일 `Σ (f_applied + f_reaction) · u =
  Σ V_e σ_e : ε_e`를 각 척도의 1e-9로 검사합니다. 척도는 반력과 하중, 그리고 두 일이며, 각각에 열 변형률이 만드는
  내력과 일을 더합니다(자유 열팽창에도 척도가 있도록). 열 변형률 없이 정확한 일이 0인 해(지지가 바디를 강체로
  옮기는 경우)는 척도가 없습니다. 보정으로 정확한 강체 운동이 되면 통과하고(아래), 보정으로도 정확해지지 않는 강체 운동은 여전히 반올림 때문에 거부됩니다. 어느 검사든 실패한 해는 galerkin의 `correction=True`로 한 번 더 풀고 같은 한도로 다시 검사하며, 모든 장을 보정한 해에서 가져옵니다. 통과한 해는 다시 풀지 않습니다. 보정한 해도 실패하면 `balance_error`를 가진 `ValueError`를 던집니다. `LinearElastic3D`도 풀이마다 같이 하며, 보정한 연산자는 그것이 필요한 첫 풀이에서 만듭니다. `(solution, solver_version)`을 돌려주며 해는 galerkin의 `Elasticity3DResult`입니다.
  Studio의 CAD 구조 경로가 이 함수로 풉니다(CAD 문서 버전 11). `preconditioner`(기본값 `"diagonal"`)는
  [galerkin의 것](../galerkin/elasticity3d.md#대각으로-수렴하지-않을-때만-amg-diagonal_then_amg)입니다.
  `simcase.one_solve_preconditioner(free)`는 Studio의 CAD 구조가 한 번만 푸는 문제에 쓰는 값을 줍니다.
  PyAMG가 있고 자유 미지수가 `AMG_FROM_FREE`(262,116개) 이상이면 `"diagonal_then_amg"`, 아니면 `"diagonal"`입니다.
- `simcase.too_stiff_bodies(mesh, stress, young, poisson, displacement, plane=None, scale=0.0)`는 선형 메시에서 이어진
  덩어리 가운데 해 자체의 응력이 요소가 너무 뻣뻣하다고 말하는 것을, 가장 뻣뻣한 것부터 galerkin의
  `LinearCellStiffness`로 줍니다. 비가 0.9보다, 푸아송 비 0.45부터는 0.95보다 작은 덩어리이며 `W-P1-LOCKING`의 한계와
  같습니다. 응력이 `scale`(Pa, 가열된 덩어리의 `E α ΔT`)의 1e-3배보다 작은 덩어리는 자유롭게 팽창하는 것이어서 뺍니다.
  Studio의 CAD 구조는 첫째를 기록합니다([`stiff_cells`](cad_document_v16.md#20-너무-뻣뻣한-1차-구조)).
- `simcase.LinearElastic3D(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None)`는 그런
  탄성 문제 하나를 여러 온도에서 풉니다. `solve(temperature, stress_free_temperature,
  linear_expansion_coefficient, thermal_strain=None)`는 같은 인수의 `solve_linear_elastic3d`와 바이트까지 같은
  결과를 같은 검사와 함께 돌려줍니다. 지지 검사와 galerkin의 `ThermoelasticOperator3D`는 첫 풀이에서 한 번
  만들고 다시 쓰므로, 풀이 사이에는 온도나 열 변형률만 바뀔 수 있습니다. `preconditioner`도 받으며, 위의 비교는 같은 값을 준 풀이와의
  비교입니다. Studio의 결합 열탄성 실행은 영률에
  표가 없을 때 이것을 씁니다.
- `simcase.factor_counts_estimate(num_nodes, tets, held_nodes)`는 4절점 또는 10절점 메시의 자유 탄성 계 인수분해를
  어림합니다(`tets`는 (T, 4) 또는 (T, 10), `held_nodes`는 세 성분이 모두 고정된 절점). 같은 무늬의 절점당 미지수 하나인
  행렬을 galerkin의 순서로 분해해 `{"entries", "multiplications", "matrix_entries"}`를 줍니다. `entries`는
  `simcase.factor_entries_estimate_p2`의 인수 항 수 어림값(미지수 하나인 인수의 9배), `multiplications`는 그 L의 열마다
  항 수를 제곱해 더한 값의 27배, `matrix_entries`는 미지수 하나인 행렬 항 수의 9배입니다. 탄성 계의 셈을 어림한 값이며
  그 자체의 셈은 아닙니다. Studio의 1차 CAD 구조는 행렬 항 하나당 곱셈 수를 한계와 비교합니다
  ([CAD 문서 버전 16 25절](cad_document_v16.md#25-반복이-멈춰-서는-1차-구조는-인수분해합니다)).
- `simcase.interpolate_nodal3d(source, values, target, *, outside_distance_limit)`,
  `simcase.project_density3d(source, density, target, *, outside_distance_limit)`,
  `simcase.plan_transfer3d(source, target, *, outside_distance_limit, moves="both")`는 같은 바디로 된 두 메시 사이에서 필드를
  옮깁니다. 이들은 galerkin의 공개 필드 전달([`galerkin.coupling.transfer3d`](../galerkin/coupling.md))을 simcase
  이름으로 부르는 것입니다. 각각 `interpolate_p1`(`Interpolated`를 돌려주며 균일한 필드는 정확히 돌려줌),
  `transfer_conservative`(`Conserved`를 돌려주며 바디마다 다시 축척함), `plan_transfer`(옮길 것의 위치를 한 번만
  찾으며(`moves`는 `"interpolate"`, `"conserve"`, `"both"`), 그 `interpolate(values)`와 `conserve(density)`는 비트까지
  같은 값을 주고, 한 종류만 옮기는 계획은 그 함수와 똑같이 거부함)입니다.
  `outside_distance_limit`은 수 하나나 바디 번호별 길이이며, 이를 넘는 점은 galerkin의 `TransferRefused`를
  일으키고 simcase는 그것을 그대로 내보냅니다. Studio의 CAD 실행은 메시 여럿에서 메시 쌍마다 계획 하나로 모든
  필드를 옮깁니다(CAD 문서 버전 15 9절).
- `simcase.carry_field3d(source, values, target, *, location, unit, name=None)`는 두 풀이가 4절점 사면체 메시
  하나에서 풀 때 한 풀이의 필드를 다음 풀이로 넘깁니다. `values`는 `source`의 노드 값(`location` `"node"`)이나
  사면체마다의 값(`"element"`)이고, `unit`은 그 필드의 SI 단위 문자열이며, `name`은 오류 메시지에서 그 값을
  부르는 이름입니다. galerkin의 같은 메시 전달
  ([`galerkin.coupling.Field`와 `transfer`](../galerkin/coupling.md))을 simcase 이름으로 부르는 것입니다. 값은
  유한하고 그 모양이어야 하며, 두 메시는 정확히 견주고(노드, 사면체, 영역, 영역 이름), 값은 바뀌지 않은 채 읽기
  전용 배열로 돌아옵니다. 사면체 메시가 아닌 메시, 유한하지 않거나 모양이 다른 값, 서로 다른 두 메시는
  `ValueError`를 일으키고, JAX와 PyTorch 값은 `TypeError`를 일으킵니다. 보간은 하지 않습니다. Studio의 CAD
  연구에서는 한 방향 실행의 잇닿은 두 풀이가 1차 요소 메시 하나를 함께 쓸 때, 줄 발열이 열 풀이로, 온도가 탄성
  풀이로 이 함수를 거쳐 넘어갑니다.
  [다중물리 문서](multiphysics_document.md#3d-성분의-같은-사슬)가 `same_mesh` 결합에서 하는 것과 같습니다.
- `simcase.solve_thermal3d(doc, mesh, verbose=True)`는 `thermal.steady3d` 문서를 그 메시에서 풀고,
  `simcase.run`이 주는 결과를 비트까지 같게(노드, 사면체, 온도, 반작용 열유량, 요약 값 전부) 메시 시간 없이
  돌려줍니다. 이제 `run` 자체가 메시 단계 다음에 이 풀이를 돌립니다. 다른 경로의 메시는 이름을 들어
  거부합니다(`E-CONTRACT`). 어느 경로에서든 구성 요소와 다른 물체의 메시도 거부합니다([문서와 견주는 것](#문서와-견주는-것)).
- `simcase.mesh3d_to_arrays(mesh, document, component=None)`와
  `simcase.mesh3d_from_arrays(arrays, document, component=None)`는 `Mesh3DResult`나 `galerkin.Mesh3D`를
  숫자·문자열 배열만 담은 평평한 `{이름: ndarray}`로 쓰고(형식은 `meta` 배열의 `openphysics-mesh3d-arrays-v1`,
  이름에는 태그가 아닌 번호만 들어갑니다) 비트까지 같게 되읽습니다. `numpy.savez`로 쓰고
  `numpy.load(..., allow_pickle=False)`로 읽을 수 있습니다. 배열에는 문서의 정규화한 `geometry`·`mesh` 블록의
  SHA-256(메시를 만드는 블록이라 physics가 바뀌어도 그대로)과 구성 요소 이름이 들어 있어,
  `mesh3d_from_arrays`는 다른 형식, 다른 형상·메시 블록, 다른 구성 요소의 배열을 거부합니다(`ValueError`).
  meshloom 경로에서는 정확한 복합체를 문서의 형상에서 다시 만들고, 넘겨주기와 meshloom 원본 출력은 남기지
  않습니다.

  **이 배열 형식은 실험 단계이며 Studio의 프로세스 사이 넘겨주기 전용입니다**(메시 자식 프로세스가 쓰고 서버가
  되읽습니다). 사용자가 저장하는 파일 형식이 아니며 어느 릴리스에서든 바뀔 수 있습니다.

`tests/simcase/test_thermal_steady3d_on_mesh.py`가 세 경로 모두에서 `simcase.run`과의 풀이 비교와 배열
왕복을 비트 단위로, 그리고 세 가지 거부를 확인합니다.

### 문서와 견주는 것

`solve_thermal3d`와, 다른 3D 종류에서 메시를 받는 함수(풀이, 검사, 지지 함수)는 풀기 전에 메시를 문서와
견줍니다. 무엇을 견주는지는 경로마다 다릅니다.

압출 경로(`layers` 하나만 가진 구성 요소)에서는 모든 영역이 `domain` 직사각형 전체에 걸친 판입니다. 여기서는
구성 요소의 층과 네 가지를 견줍니다.

- 메시 노드의 상자와 구성 요소의 상자. x와 y는 `domain` 직사각형, z는 재료가 있는 층의 높이입니다(배경이 높이를
  채우면 배경도 포함).
- 메시의 영역 이름. 모두 층이 만드는 이름이어야 하고, 층이 만드는 영역은 모두 메시에 있어야 합니다. 높이를
  채우는 배경은 `background`라는 영역이며, 옆 층과 재료가 같아도 따로 된 영역입니다.
- 영역마다의 높이. 한 영역의 사면체는 모두 층이 그 영역에 주는 판 하나 안에 있어야 합니다. 한 영역의 맞닿은
  층들은 판 하나로 보므로, 메시가 그 사이에 층 경계를 둘 필요는 없습니다.
- 영역마다의 부피. 직사각형의 넓이에 그 판들의 두께를 곱한 값입니다.

길이는 상자의 가장 긴 변의 1e-9 안이면, 부피는 제 값의 1e-9 안이면 같다고 봅니다. 견주는 길이는 문서 읽기가
1 pm 격자에 맞춰 둔 값입니다. 읽으면서 길이를 반올림한 곳(`W-PM-ROUNDING`)에서는, 적힌 숫자 그대로 만든 메시가
그 길이에서 많아야 0.5 pm 어긋납니다. 가장 긴 변이 0.5 mm쯤보다 짧으면 이 어긋남이 길이 한도를 넘고, 반올림된
두께나 변이 0.5 mm쯤보다 짧으면 구성 요소의 크기와 상관없이 부피 한도를 넘습니다. 문서 자신의 메시는 반올림만큼만
어긋납니다. 재어 본 메시 97개(2026-12-30, 높이 10 mm에 놓인 1 nm 층 포함)에서 상자는 어긋남이 없었고 부피는
많아야 5e-15였습니다. 좌표의 자릿수가 이 한도보다 적은 메시, 예를 들어 유효 숫자 여섯 자리의 텍스트로 적은
메시는 층 경계에 자릿수가 더 필요한 곳에서 거부됩니다.

맞지 않는 메시는 `geometry.components.<name>`에서 `E-CONTRACT`로 거부합니다. 상자, 영역의 높이, 영역의 부피가
맞지 않을 때는 문장에 메시의 값과 구성 요소의 값을 SI로, 그리고 둘의 차이와 한도를 적습니다. 층이 만들지 않는
영역과 메시에 없는 영역은 이름을 적습니다. 예를 들어 밀리미터 문서에 미터로 만든 메시를 주면 이렇게 나옵니다.

```text
geometry.components.c: the mesh does not fit this component: its nodes span x 0 to 10 m, y 0 to 5 m, z 0 to 20 m,
and the component's layers span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.02 m; they differ by up to 20 m, and the
limit is 2e-11 m. Solve on the mesh build_thermal3d_mesh makes for this document, or on another mesh of this box
and these regions.
```

이름 붙은 영역이 없는 메시와, 숫자가 아닌 좌표를 가진 메시도 같은 자리에서 거부합니다. 높이를 채우는 것이
없는 구성 요소(재료가 있는 층이 없고, 배경이 비었거나 채울 높이가 남지 않은 것)는 물체가 없으므로 어떤 메시를
주어도 거부합니다.

이것은 그 메시가 `build_thermal3d_mesh`가 이 문서로 만든 메시인지 확인하는 검사가 아닙니다. 견주지 않아서
잡지 못하는 것은 다음과 같습니다.

- 요소 크기와 상자 안쪽의 노드. 상자와 판이 같은 메시는 다른 `element_size`로 만들었든 손으로 만들었든
  받습니다. 그래서 한 문서를 여러 메시에서 풀 수 있습니다(수렴 확인). 판 안에서 노드를 옮긴 것은 알아채지
  못합니다.
- 겹치거나 두 번 적힌 사면체. 영역의 부피는 그 사면체들의 부피를 더한 값이라, 빈 곳을 되풀이한 사면체가
  메우면 알아채지 못합니다.
- 면 이름. 필요한 면에 이름이 없을 때 어떻게 하는지는 그 종류가 정합니다.
- 한 영역의 맞닿은 층들 가운데 한 층의 양 끝에 있어야 할 층 경계. `thermal.conjugate3d`는 한 층의 옆면을 경계로
  이름 붙일 수 있고, 그 면을 그 층의 높이로 찾습니다. 면이 그 높이를 가로지르는 메시는 거기서 거부합니다(`E-CONTRACT`).

다른 경로에서는 물체를 다음과 같이 견줍니다. 거부는 같은 자리의 `E-CONTRACT`이고, 요소 크기와 영역 안쪽의
노드는 여기서도 견주지 않습니다.

- **meshloom 경로**(일반 곡면 포함). `Mesh3DResult`는 자기를 만든 정확한 형상을 가지고 있고, 그것을 문서 구성
  요소의 정확한 형상과 견줍니다. 영역 이름, 영역마다의 부피, 영역 사이와 바깥 경계의 면이 놓인 자리, 그리고 양쪽에 다
  있는 이름(태그, 출처 이름, 선택)이 가리키는 면입니다. 허용 오차는 없습니다. 같은 물체를 다르게 적은 것은
  받습니다. 특징의 순서가 다르거나, 상자 하나를 같은 영역의 둘로 적은 경우입니다. `Mesh3DResult` 안의 메시는 그 형상의
  메시라고 봅니다. 손으로 옮긴 노드는 알아채지 못합니다.
- **builder 경로**(판을 지나는 원기둥 하나, 구 하나, 겹친 구)는 정확한 형상을 가지고 있지 않습니다. 노드의
  상자와 영역 이름을 견주고, 곡면마다 그 노드가 문서의 원기둥이나 구 위에 있어야 하며, 그 안쪽 영역은 그 안에
  있어야 합니다. 길이는 상자의 가장 긴 변(상자가 없으면 가장 큰 지름)의 1e-9 안이면 같다고 봅니다.
- **바퀴의 한 조각**(`solve_cyclic_modes3d`, `solve_cyclic_elasticity3d`). 영역 이름과 층의 높이를 견주고, 두
  절단면은 절단 평면 위에, 옆면의 노드는 발자국의 곡선 위에 있어야 합니다. 발자국의 모서리는 모두 노드여야 하고,
  층마다 영역의 넓이가 맞아야 합니다. 절단 평면 자체가 1e-6까지 어긋날 수 있어서, 길이는 바깥 반지름의 2e-6 안이면 같다고 봅니다.
- **메시 파일.** 문서는 그 파일의 메시만 받습니다.

이 경로들은 `tests/simcase/test_mesh_fits_document3d_routes.py`가 확인하고,
`tests/simcase/test_mesh_fits_document3d.py`가 이 비교를 확인합니다. 압출 경로의 모든 모양에서 문서 자신의
메시(요소 크기 둘, 그리고 배열에서 되읽은 것), 이 경로의 모든 제공 예제의 메시를 그 예제 종류의 메시 받는 공개
함수 전부에 준 것, 거부하는 메시(두 배 길이, 두 배 폭, 다른 길이 단위, 다른 층 두께, 순서가 바뀐 층, 다른 영역
이름, 이름만 맞춘 다른 물체의 상자, 상자의 일부만 채운 메시), 그리고 받는 메시입니다.

## 키

| 키 | 뜻 |
|---|---|
| `physics.<name>.prescribed_temperature` | `{경계 이름: 온도}`. meshloom 경로에서는 [선택자 규칙](geometry_document.md#선택자-규칙동결)으로 이름을 풉니다. 태그, 이름 있는 경계 선택, 출처 이름(`domain.z0`, `via.x1`, `stack.c.top`), 피처 id입니다. 압출 경로에서는 위의 태그 가운데 하나입니다. builder 경로에서는 태그, 외부 부분(`via.bottom`, `sa.surface`, `domain.z0`), 피처 id(그 부분 모두)입니다. 하나 이상 필요합니다. 다만 `heat_transfer_coefficient`가 양수인 `convection`이나 `natural_convection`, 또는 `emissivity`가 양수인 `radiation`이 있으면 없어도 됩니다. |
| `physics.<name>.convection` | `{경계 이름: {"heat_transfer_coefficient": "<W/(m² K)>", "ambient_temperature": "<K>"}}`. 이름은 `prescribed_temperature`와 같이 풉니다(`joule.steady3d`, `mechanics.thermoelastic3d`와 같은 꼴). 면적당 h (T − T∞)의 열이 나갑니다. 없으면 대류 없음 |
| `physics.<name>.radiation` | `{경계 이름: {"emissivity": <[0, 1]의 수>, "ambient_temperature": "<K>"}}`. 이름은 `convection`과 같이 풉니다. 면적당 ε σ (T⁴ − T∞⁴)의 열이 나갑니다(T∞의 넓은 주변을 마주한 회색면). 방사율은 JSON 수입니다. 없거나 `{}`이면 복사 없음 |
| `physics.<name>.natural_convection` | `{경계 이름: {"heat_transfer_coefficient": "<W/(m² K)>", "ambient_temperature": "<K>", "reference_temperature_difference": "<K>", "exponent": <[0, 1]의 수>}}`. 이름은 `convection`과 같이 풉니다. 면적당 h (T − T∞)의 열이 나가며 h = h_ref (\|T − T∞\| / ΔT_ref)^n입니다. `reference_temperature_difference`(ΔT_ref)의 기본값은 `"1 K"`, `exponent`(n)는 0.25(층류)입니다. 없거나 `{}`이면 자연대류 없음. [자세히](thermal_steady_boundary2d.md#복사와-자연대류) |
| `physics.<name>.heat_source_density` | 값 하나, 또는 `{키: 값}`. 키는 [선택자 규칙](geometry_document.md#선택자-규칙동결)의 영역 문자열입니다. 이름 붙인 영역 선택(meshloom 경로), 영역 이름, 또는 피처 id(그 피처가 가진 영역, `layers` id는 모든 층)입니다. 키는 언제나 영역 전체를 가리킵니다. 층 하나만 데우려면 그 층에 `region`을 줍니다(`{"name": "top", "material": "Si", "region": "Si_top"}`). 없으면 열원 없음 |
| `physics.<name>.enclosure_radiation` | `{경계 이름: {"emissivity": <[0, 1]의 수>, "ambient_temperature": "<K>"}}`, 이름은 `radiation`과 같음: 나열한 면이 서로, 그리고 주변과 복사를 주고받음([면 사이 복사 교환](thermal_enclosure_radiation.md)); 나열 면 3000개 이하. 없거나 `{}`: 없음 |
| `physics.<name>.accept` | `{코드: 까닭}`: 실행의 `W-SOURCE-RESOLUTION`, `W-CONDUCTIVITY-RESOLUTION`, [`W-CONTACT-WITHOUT-AREA`](#모서리나-꼭짓점으로만-닿은-물체) 경고를 확인한 것으로 보아 `run --strict`가 통과함 |
| `physics.<name>.preconditioner` | `"diagonal"`(기본) 또는 `"amg"`: 큰 모델의 반복에 쓰는 전처리. [아래](#큰-모델과-amg-전처리) |
| `physics.<name>.check_resolution` | `true`(기본) 또는 `false`: [메시 검사](#메시-검사)를 할지. `false`면 `I-HEAT-RESOLUTION-SKIPPED` 한 줄만 남습니다 |
| `materials.<m>.thermal_conductivity` | 재료가 `m`인 모든 영역의 열전도율: 값 하나, [재료 축을 따른 값 셋](#재료-축을-따른-열전도율) 또는 [온도 표](thermal_conductivity_table.md)(k(T), Newton으로 풂) |
| `physics.<name>.material_axes` | 열전도율이 값 셋인 영역의 `{region: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}`. 없으면 전체 좌표축 |
| `mesh.element_size` | 필수. `mesh.element_count_limit`은 모든 경로에서 받음(기본 사면체 600,000개; 압출 경로에서는 바닥 메시 뒤, 압출 전에 정확한 개수와 비교). meshloom 경로에서는 [build_mesh3d](geometry_engine3d.md#사용)처럼 `mesh.controls`도 받음. `layers` 피처 하나만 있는 구성 요소(압출 경로)는 `mesh.controls` 항목을 받지 않음: `estimate_mesh3d`, `build_thermal3d_mesh`, 실행이 항목마다 이름을 밝혀 거부함(`mesh.controls[i]`의 `E-CONTRACT`: "a 3d component that holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers feature's element_size, or add a feature". 거리 등급은 자체 문구에 같은 해결 방법) |

`prescribed_temperature`, `convection`, `radiation`, `natural_convection` 어느 것도 이름 짓지 않은 외부 면은 모두 단열입니다. 이름 없이 남은 기본 태그마다
`I-DEFAULT-BOUNDARY`를 한 번 알립니다. 두 이름이 고정하는 노드는 온도가 하나여야 합니다.

이름을 밝혀 거부하는 것:
- 내부 면에 거는 고정 온도(`E-CONTRACT`): `Fixed temperature needs an outer face; <name> is inside.`. galerkin은
  외부 노드만 고정합니다.
- 아무 면도 고르지 않는 이름(`E-SELECTION-UNKNOWN`)
- 알 수 없는 열원 키, 영역이면서 다른 피처의 id인 키, 영역의 일부만 고르는 키(`'<key>' selects part of region '<r>' (feature '<key>' shares it with '<other>'); a heat source key names whole regions`), 메시된 셀을 하나도 고르지 않는 키, 다른 키가 이미 고른 영역을 고르는 키(`E-SELECTION-UNKNOWN`, 그 키에서). 영역 키와 경계 키는 같은 방식으로 알립니다. 이름에 대한 엔진의 거부는 그 말을 그대로 두고 그 키에서 `E-SELECTION-UNKNOWN`으로 냅니다. meshloom 경로가 아니면 이름 붙인 선택을 키로 쓸 때 경로 이름을 밝혀 거부합니다.
- `prescribed_temperature`도, 계수가 양수인 `convection`도 없음(`physics.<n>.prescribed_temperature`에서 `E-KEY-MISSING`)
- `prescribed_temperature` 이름이기도 한 `convection` 이름(`E-CONTRACT`: `<name> has a fixed temperature; a convection cannot
  act on a fully prescribed-temperature face`), 또는 고정 이름이 붙든 면을 고르는 이름. 이것은 메시에서 확인합니다(`E-CONTRACT`:
  `<name> names faces that <fixed> holds at a fixed temperature; …`)
- `radiation`이나 `natural_convection`이 있을 때: `prescribed_temperature`도 온도를 붙드는 면 키도 없음
  (`physics.<n>.prescribed_temperature`에서 `E-KEY-MISSING`: `a steady heat document needs a prescribed temperature
  on at least one outer face, a convection or natural_convection with a positive heat_transfer_coefficient or a
  radiation with a positive emissivity; pure Neumann is unsupported`), `prescribed_temperature` 이름이기도 한
  `radiation`이나 `natural_convection` 이름(`E-CONTRACT`, 대류 문장에서 `radiation`이나 `natural convection`),
  `convection`과 같은 모르는 이름, [2D 페이지](thermal_steady_boundary2d.md#복사와-자연대류)의 값 거부, 수렴하지 않는
  Newton 풀이(`physics.<n>`에서 `E-DOMAIN`: `the thermal.steady3d solve does not converge with these values
  (<galerkin's sentence>; <k> Newton iterations); check the radiation and natural convection values and the
  temperatures.`)
- `inward_heat_flux`와 2D 종류의 그 밖의 키(`E-KEY-UNKNOWN`), 물리 항목의 `thermal_conductivity`
  (`materials`에서 받음)
- `thermal_conductivity`가 없는 재료(`E-PROPERTY-MISSING`)
- `2d`나 축대칭 구성 요소, 구성 요소 둘 이상
- `mesh.subdivision_count`, `minimum_angle`, `grading`
- `{"type": "single"}`이 아닌 스터디와 `results.plots`
- 온도가 정해지지 않은 따로 떨어진 몸체. 어느 풀이보다 먼저 메시에서 확인합니다(`physics.<n>.prescribed_temperature`에서
  `E-CONTRACT`, [열응력 종류](mechanics_thermoelastic3d.md)와 같은 문구로 몸체를 영역 이름으로 부름):
  `physics.<n>.prescribed_temperature: b is a separate body with no fixed temperature and no convection, so
  its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by a
  face to a body that has one.` 2026-12-07 전에는 풀이가 galerkin의 문장으로 거절했고, 그 문장은 몸체를 성분
  번호로 불렀습니다(`components [1] have neither`).
- 문서의 값을 쓸 수 없는 풀이, `physics.<n>`에서: galerkin의 문장이 열 수지를 맞추지 못했다고 하면
  `E-DOMAIN`(`the thermal.steady3d solve does not balance within its tolerance with these values (heat solve
  failed the normalized heat balance tolerance); check the material and boundary values for numbers far apart
  in size.`), 그 밖의 풀이 거부는 `E-CONTRACT`(`physics.<n>: the thermal.steady3d solve cannot use these
  inputs (<galerkin's sentence>).`)

`"results": {"mesh_check": true}`는 모든 사면체를 여덟으로 나누어 문서를 다시 풀고, 온도가 얼마나 달라졌는지와 메시를 더 곱게 하면 최대
열유속이 자리 잡을지 알려 줍니다([3D 문서](mesh_check.md#3d-문서)).

### 큰 모델과 AMG 전처리

자유 온도가 10,000개를 넘으면 열 문제를 반복으로 풉니다. `"preconditioner": "amg"`는 그 전처리로 galerkin의
[대수 다중격자](../galerkin/thermal3d.md#선택-amg-전처리)를 씁니다. 선택 설치인 PyAMG(`galerkin[amg]`)가 있어야 하고, 없으면 메시를
만들기 전에 거부합니다. 답을 받아들이는 기준과, 받아들이지 않은 반복 뒤의 직접 분해는 그대로입니다. 키가 없는 문서의 결과는 비트까지
같습니다.

두 온도 사이에 둔 10 mm 정육면체를 파일 저장까지 돌린 값입니다. 4코어 Linux x86-64 기계의 스레드 하나입니다.

| 절점 | 반복 수, `"diagonal"` / `"amg"` | 시간 | 최대 메모리 |
|---|---|---|---|
| 73,955 | 743 / 51 | 4.0-5.0초 / 3.8-5.7초(아홉 번씩) | 0.27 / 0.32 GiB |
| 1,297,998 | 1,985 / 79 | 178, 180초 / 두 번 모두 123초 | 2.7 / 3.3 GiB |

절점 70,000개쯤에서는 차이가 없습니다. 얇은 층이 있는 절점 565,794개의 칩 적층은 풀이가 110초에서 71초로 줄었습니다(한 번씩).

키를 준 문서의 요약은 `solver`에 풀이가 한 일을 적습니다. 고른 `requested`, 반복에 실제로 쓴 `preconditioner`(반복 없이 분해했으면
null), `iterations`, `factorized`입니다. 한 줄로도 출력합니다.

`radiation`, `natural_convection`, `enclosure_radiation`이나 열전도율 표가 있는 문서는 매 단계를 분해하는 Newton 풀이라서 이 키를 받지
않습니다. `thermal.transient3d`도 받지 않습니다. [`joule.steady3d`](joule_steady3d.md#큰-모델을-반복으로-풀기)는 전기와 열 두 풀이에 이 키를 받습니다.

### 재료 축을 따른 열전도율

적층판, 권선, 섬유 복합재는 서로 수직인 세 축 1, 2, 3을 따라 열을 다르게 전합니다. `thermal.steady3d`,
[`thermal.transient3d`](thermal_transient3d.md), [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)는 값 셋을 받습니다.

```json
"materials": {"laminate": {"thermal_conductivity": ["18 W/(m K)", "18 W/(m K)", "0.35 W/(m K)"]}},
"physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
  "material_axes": {"rib": {"axis_1": [0, 1, 0], "axis_2": [0, 0, 1]}}}}
```

- `material_axes`가 영역마다 값을 돌립니다. [직교이방성 재료의 규칙](mechanics_thermoelastic3d.md#직교이방성-재료)과 같습니다.
  서로 수직인 전체 좌표 방향 둘을 주고(길이는 상관없음) 축 3은 둘의 외적입니다. 축을 주지 않은 영역은 전체 좌표 x, y, z를 쓰고
  `I-DEFAULT-AXES`로 한 번 알립니다. `mechanics.thermoelastic3d`에서는 한 항목이 그 영역의 강성, 팽창, 열전도율을 함께 돌립니다.
- 열유속은 돌린 텐서 K로 −K ∇T이므로 일반적으로 온도 기울기와 나란하지 않습니다. 그래서 단열면은 한 축이 그 면에
  수직일 때만 대칭면입니다. 축이 기울었으면 절반이나 1/4이 아니라 전체를 모델로 만드십시오. 요약은 쓴 축을 적고(`material_axes`), 최소와
  최대 열전도율은 주값입니다.
- 값이 하나인 영역과 함께 쓸 수 있습니다. 값 셋과 함께 주면 이름을 들어 거부하는 것: 어느 영역이든 온도 표, `radiation`,
  `natural_convection`, `enclosure_radiation`. 값 둘과, 값이 하나인 영역의 축도 거부합니다. 그 밖의 물리 종류는
  `materials.<m>.thermal_conductivity`에서 `E-VALUE-FORM`으로 거부합니다.

## 결과

`summary.json`의 `result_format`은 `thermal.steady3d-result-v2`, `field_layout`은
`thermal3d-p1-node-tet-regions-v1`입니다. 형식 0.3 결과가 공유하는 봉투(진단, 기본값, 해석된 입력, 범위, 시간)와
`mesh_route`, 영역(재료, 사면체, 부피), 재료, 지정 온도, `reaction_heat_rate_by_boundary`(`prescribed_temperature`
이름마다 W, 모서리를 공유하는 이름들은 그 모서리를 나눔: [방법](#고정-온도-이름별-열률). v1은 앞 이름에 셈), `generated_heat_rate`, `outward_reaction_heat_rate`,
`heat_rate_imbalance`, `relative_conservation_residual`, 온도와 열전도율의 최솟값·최댓값, 메시 개수와 태그를
담습니다. 열률은 W 단위 합이며 깊이가 없으므로 깊이 없는 이름을 씁니다.
수용된 실행의 `relative_conservation_residual`은 큰 메시에서 1e-10을 넘을 수 있습니다. 열수지가 그 합 자체의 반올림 바닥도 허용하기 때문입니다([정상 3D 열](../galerkin/thermal3d.md)). 8000칸 3D 막대의 정확해는 7.18e-10이고 2.85e-8까지 받아들여집니다.

`fields.npz`에 담기는 것:

| 배열 | 모양 | 단위 | 위치 |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | 노드 |
| `tetrahedra` | (T, 4) | — | 사면체 연결 |
| `tetrahedron_regions` | (T,) | — | `region_names`의 번호 |
| `temperature` | (N,) | K | 노드 |
| `heat_flux` | (T, 3) | W/m² | 사면체 중심 |
| `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate` | (N,) | W | 노드 |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 지정 노드 |

`convection`이 있는 문서는 `thermal.steady3d-result-v3`를 씁니다. v2에 더해 `summary.json`에 `convection`(입력)과
`outward_convective_heat_rate`(W, 몸체 밖으로)를, `fields.npz`에 같은 이름의 (N,) 배열을 담습니다. `heat_rate_imbalance`와
`relative_conservation_residual`은 대류 열률을 셉니다. `convection`이 없는 문서는 전처럼 바이트까지 같은 v2를 씁니다.

비어 있지 않은 `radiation`이나 `natural_convection`이 있는 문서는 `thermal.steady3d-result-v4`를 씁니다. v3의 키
(`convection`이 있으면 `convection`과 `outward_convective_heat_rate`)에 더해 새 키의 입력(`radiation`,
`natural_convection`, 기본값 채움)과 `outward_radiative_heat_rate`, `outward_natural_convective_heat_rate`(W, 몸체
밖으로)를 `summary.json`에, (N,) 배열로 `fields.npz`에 담습니다. 열수지는 둘을 셉니다. 온도와 열률은 galerkin의
`solve_steady_heat_3d(radiation=..., natural_convection=...)`이며 두 항을 한 번의 Newton 풀이로 풉니다. simcase는
h0 = h_ref / ΔT_ref^n을 넘깁니다. 빈 객체는 키가 없는 것과 같습니다.

`simcase export`는 아직 이 배치를 받지 않습니다. `fields.npz`를 읽으세요.

## 고정 온도 이름별 열률

`summary.json`의 `reaction_heat_rate_by_boundary`, `result.heat_rates_by_boundary()`, Studio의
*Heat rate through* 행은 같은 숫자이며, `prescribed_temperature` 이름마다 하나씩 문서의 키 순서(쓴 그대로의
JSON 객체 순서. Studio는 고정 온도를 추가할 때 그 키를 씀)로 나옵니다. 음수는 물체를 떠나는 열입니다. 값은
그 순서에 달리지 않습니다.

- **다른 이름과 노드를 공유하지 않는 이름**은 자기가 고정하는 노드의 `reaction_heat_rate` 합을 받습니다.
  이산 해가 자기 면으로 나르는 열입니다. 온도가 선형이면 정확합니다. k A ΔT / L = 180 W인 슬래브는
  5e-16 안에서 180 W를 읽습니다(아래 C1).
- **모서리나 꼭짓점을 공유하는 이름들**(한 온도에서만 노드를 공유할 수 있음. 한 노드에 두 온도를 주면 실행이
  거부함)은 일관 경계 열속으로 읽습니다. 그 이름들의 경계 삼각형마다 선형인 장 q로, 경계 질량 행렬을 곱하면
  노드 반력이 됩니다(그 면들을 함께 놓고 M q = r). 각 이름은 자기 면에서 적분한 q를 받습니다. 노드 반력만으로는
  공유 노드의 열이 두 면에 어떻게 나뉘는지 알 수 없고, q는 열이 면의 어디로 지나는지에 따라 나눕니다.
- **합은 정확합니다.** 이름들의 합은 밖으로 나가는 열률 `outward_reaction_heat_rate`이며 반올림 안에서 열원과
  균형을 이룹니다. 두 이름이 함께 고르는 면은 각 이름에 셉니다.

### 결과 형식 v2 이전

v2 이전 결과(`thermal.steady3d-result-v1`, `joule.steady3d-result-v1`,
`mechanics.thermoelastic3d-result-v1`, 그리고 부호가 반대인 `outward_heat_rate_by_boundary`의
`thermal.transient3d-result-v1`)와 그 전에 저장된 Studio 실행은 두 이름이 고정하는 노드를 먼저 읽은
이름에 한 번만 셌습니다. 그 이름이 공유 모서리의 열을 전부 갖고 다른 이름은 하나도 갖지 않았으며, 키를 바꾸면
정확히 그만큼 옮겨 갔습니다(S는 n = 4에서 0.51042·0.48958 W). 이름들의 합은 지금과 같았습니다. v1 요약은
그 값을 그대로 담으니 현재 값은 문서를 다시 실행해 얻습니다. Studio의 실행 값은 규칙을 적고(`heat_rate_rule`:
`boundary-flux`), 그 전에 저장된 실행은 이를 갖지 않아 행 아래에 *Heat rates: saved before heat rates split
shared edges…*를 보이며, Compare는 그런 실행을 새 실행과 비교할 때 열률 행마다 알림을 붙입니다.

### 얼마나 큰가

`studies/thermal3d_shared_edge_heat_rates.py`가 모든 사례를 다시 실행합니다(Linux, 코어 하나, 2026-12-03,
약 1분). 오차는 각 이름의 참조값에 대한 상대 오차입니다. "합"은 이름들의 합을 열원(C1은 180 W)과 비교한
것입니다. "현재"는 실행이 보고하는 값으로, 두 키 순서에서 같습니다(두 순서 모두 실행, 마지막 비트까지 같음).
"앞 이름: 먼저 읽음 / 나중 읽음"은 v2 이전 규칙에서 그 이름의 키가 첫째·둘째일 때입니다.

| 사례 | 메시 | 합 | 현재 | 앞 이름: 먼저 읽음 | 나중 읽음 |
|---|---|---|---|---|---|
| S: 단위 정육면체, k = 1 W/(m K), Q = 1 W/m³, `x0`와 `z0` 300 K, 나머지 단열. 대칭으로 각 면 −0.5 W | `galerkin.box_mesh` n = 4 | 4.0e-15 | 1.2e-14 | 2.1e-2 (0.51042 W) | 2.1e-2 (0.48958 W) |
| | n = 8 | 1.2e-14 | 4.2e-15 | 5.2e-3 | 5.2e-3 |
| | n = 16 | 6.8e-14 | 5.3e-14 | 1.3e-3 | 1.3e-3 |
| A: 1 × 1 × 0.5 m 상자(z로 얇음)의 S. 대칭 아님: `x0` −0.1352077035 W, `z0` −0.3647922965 W(사인 급수, 안쪽 합은 닫힌 꼴) | n = 4 (`x0`; `z0`) | 6.7e-16 | 4.9e-4; 1.8e-4 | 7.3e-2; 3.0e-2 | 8.1e-2; 2.7e-2 |
| | n = 8 | 2.9e-15 | 8.8e-4; 3.3e-4 | 1.8e-2; 7.5e-3 | 2.0e-2; 6.8e-3 |
| | n = 16 | 2.7e-14 | 2.4e-4; 8.9e-5 | 4.6e-3; 1.9e-3 | 5.1e-3; 1.7e-3 |
| | n = 32 | 1.9e-13 | 6.1e-5; 2.3e-5 | 1.1e-3; 4.7e-4 | 1.3e-3; 4.2e-4 |
| K: `thermal.steady3d` 문서로 쓴 S(meshloom 경로. 메시는 대칭이 아님) | h = 0.25 m, 사면체 506개 (`x0`; `z0`) | 3.3e-16 | 3.2e-3; 3.2e-3 | 1.0e-2; 1.3e-2 | 1.3e-2; 1.0e-2 |
| | h = 0.125 m, 3,349 | 0 | 5.0e-4; 5.0e-4 | 4.4e-4; 5.2e-4 | 5.2e-4; 4.4e-4 |
| | h = 0.0625 m, 22,642 | 4.4e-16 | 3.0e-4; 3.0e-4 | 3.8e-4; 1.0e-4 | 1.0e-4; 3.8e-4 |
| KA: 문서로 쓴 A | h = 0.25 m, 279 (`x0`; `z0`) | 2.2e-16 | 4.6e-4; 1.7e-4 | 1.4e-2; 1.3e-2 | 3.4e-2; 5.3e-3 |
| | h = 0.125 m, 1,827 | 2.2e-16 | 2.7e-3; 1.0e-3 | 3.1e-3; 2.4e-3 | 6.3e-3; 1.1e-3 |
| | h = 0.0625 m, 12,088 | 2.2e-16 | 9.5e-4; 3.5e-4 | 1.9e-3; 2.2e-4 | 5.9e-4; 7.2e-4 |
| L: 오목 모서리(물체 쪽 각 270°). [0, 2]³ m에서 빈 상자 [1, 2] × [0, 2] × [1, 2]를 뺀 것, `cut.x0`와 `cut.z0` 300 K, Q = 1 W/m³ (6 W). 대칭으로 각 면 −3 W | h = 0.5 m, 411 | 4.4e-16 | 4.8e-4 | 4.0e-1 | 4.0e-1 |
| | h = 0.25 m, 2,710 | 5.9e-16 | 4.1e-3 | 2.3e-1 ~ 2.5e-1 | 2.3e-1 ~ 2.5e-1 |
| | h = 0.125 m, 17,974 | 1.2e-15 | 1.6e-3 | 1.5e-1 | 1.5e-1 |
| | h = 0.0625 m, 126,313 | 3.0e-16 | 9.0e-4 | 9.7e-2 ~ 9.8e-2 | 9.7e-2 ~ 9.8e-2 |
| C1: 공유 노드 없음. 두께 0.5 m, 2 m × 1.5 m 슬래브, k = 3 W/(m K), `x0` 310 K, `x1` 300 K: k A ΔT / L = 180 W | h = 0.25, 0.125 m, 두 순서 | 4.7e-16 | ≤ 4.7e-16(노드 합 그대로) | 같음 | 같음 |
| C2: 열원 없음, `x0`와 `z0` 300 K: 열 없음 | h = 0.25 m, 두 순서 | 0 W | 0 W | 0 W | 0 W |
| C3: Q = 1 W/m³, `z0`만: −1 W | h = 0.25, 0.125 m | ≤ 2.2e-16 | ≤ 2.2e-16 | 같음 | — |

- 값은 더 이상 순서에 달리지 않고, 합은 모든 사례에서 정확합니다.
- 구조 격자 `box_mesh` 사례에서 현재 값은 대칭이 정하는 곳(S)에서 정확하며, A에서는 앞 이름 오차의 약 1/20이고
  h²로 줄어듭니다(n = 8에서 32까지 관측 차수 1.88, 1.98).
- 앞 이름 오차가 약 h^0.65로만 줄어 h = 0.0625 m에서도 각 면이 9.7 % 어긋났던 L의 오목 모서리에서, 현재 값은
  잰 모든 크기에서 0.41 % 안이고 h = 0.0625 m에서 0.09 %입니다.
- K와 KA의 비구조 meshloom 메시에서 현재 오차(2e-4 ~ 3e-3)는 이산화 오차 크기이며, 모든 경우에 앞 이름 두 값
  중 나은 쪽보다 작지는 않고, 이 크기들에서 h에 단조롭지도 않습니다. 그곳에 남은 것은 후처리 순서가 아니라 해
  자체의 오차입니다.
- 규칙이 다르면 오차도 다릅니다. `tests/galerkin/test_thermal3d_p2_order.py`는 여섯 면 모두를 조화 함수장에
  노드별로 지정하고(이 종류가 적을 수 없는 장: 면의 온도가 변함) `z1`의 테두리를 포함한 *모든* 노드에서
  반력을 더합니다. n = 16에서 그 합은 P1로 13.6 %, P2로 4.65 % 어긋납니다. 이 종류의 규칙이 아닙니다.

이것들은 잰 사례이며, 다른 모서리, 재료, 메시에서의 오차는 이로부터 알 수 없습니다.

### 한 이름의 값 읽기

- 합은 정확합니다. 한 이름의 값은 이산 해가 그 면으로 나르는 열이며, 그 해의 오차를 지닙니다. 면 근처 메시를
  세밀하게 하면 줄어듭니다.
- 키 순서는 상관없습니다. 값을 확인하려면 더 촘촘한 메시로 문서를 다시 실행합니다.
- v1 요약의 값이나 위 알림이 붙은 Studio 실행의 값은 공유 모서리의 열을 한 이름에 담고 있을 수 있습니다. 다른
  순서의 v1 값이 아니라 현재 실행과 비교합니다.

`tests/simcase/test_thermal3d_shared_edge_heat_rates.py`가 규칙을 지킵니다. 합은 밖으로 나가는 열률이고, 두
순서의 값이 같고, 공유 노드가 없는 이름은 노드 합과 같으며, S는 1e-12 안, A는 n = 8, 16, 32에서 급수와 비교해
앞 이름 오차의 0.2배 이하이고 차수 1.8 이상, L은 h = 0.125 m에서 1 % 안, C1–C3, JSON에서 저장된 v2 요약과
Studio 값까지의 순서, extrude 경로, 그리고 `thermal.transient3d`(두 순서가 같고, 모든 시각의 합, 20 s에서
정상 값)입니다. `tests/simcase/studio_model3d_heat_rate_order.cjs`가 Studio의
행과 알림을 지킵니다. 연구는 공유 반력을 두 이름에 반씩 나눈 값도 보고합니다. 순서와 무관한 비교용이며 실행이
보고하는 값은 아닙니다.

## 검증

Linux(2026-11-27)에서 `tests/simcase/test_thermal_steady3d.py`로 측정했습니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| 종류를 거친 P1 | 위 문서(E1), h = 0.8, 0.4 mm, `refsol.thermal3d.layered_slab`과 비교 | 노드 최대 \|T_h − T\| ≤ 1e-10; 윗면 열률(`z1`의 반력) 상대 오차 ≤ 1e-9 | 1.4e-12와 3.4e-12; 2.5e-11과 4.8e-12(사면체 7,680개와 49,152개, T는 300 K 근처) |
| 비트 일치, 압출 경로 | E1을 `meshine.extrude` + `solve_steady_heat_3d` 직접 호출과 비교 | 노드, 사면체, 온도, 반력 열률의 SHA-256이 같음 | 같음 |
| 비트 일치, meshloom 경로 | 코어 층에 구리 상자를 넣은 E1을 `build_mesh3d` + `solve_steady_heat_3d`와 비교 | SHA-256이 같음 | 같음 |

builder 경로(5단계 슬라이스 4b, `tests/simcase/test_thermal_steady3d_builders.py`). 물리는 `build_mesh3d` +
`solve_steady_heat_3d`를 직접 불러 판정하며, 이 종류는 그 값과 같아야 합니다.

| 검사 | 사례 | 기준 | 측정(Linux, 2026-11-27) |
|---|---|---|---|
| P2(main) | E2: m 단위 C4, k = 1 W/(m K)인 판 [−1,1]² × [0,1], k = 100 W/(m K)인 r = 0.3 비아, `z0`에서 T = 300 K, `z1`에서 301 K; Q = ΔT/L (k_v πr² + k_s(A − πr²)) = 31.99 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 1e-2; 고리 현 s = 2πr/m(`I-SURFACE-SAMPLED`의 m)에 대한 기울기 ≥ 1.5 | e_Q 1.68e-2, 7.51e-3, 2.71e-3(m = 16, 24, 40); 기울기 1.99 |
| P3(main) | E3: r = 0.5 구멍, (0.5, 0.75)에서 k = 1, (0.75, 1)에서 k = 4인 C11, 안쪽 T = 301 K, 바깥 300 K; Q = 16π/3 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 5e-3; h에 대한 기울기 ≥ 1.6 | e_Q 3.25e-2, 1.05e-2, 2.07e-3; 기울기 1.99 |
| P3(a) | E3: 같은 메시에서 Q_h와 V24의 C_h = uᵀKu(Σ k_T \|∇u_T\|² V_T, u = T − 300 K) | 상대 1e-9 이하(PR은 0.2, 0.1, main은 셋 모두) | 3.8e-14, 5.0e-15 |
| 이 종류 | `thermal.steady3d`를 거친 E2, E3를 직접 경로와 비교 | Q_h와 노드 T가 상대 1e-12 안 | 같음(0) |
| 거부 | `via.side`(E2)나 `sb.surface`(E3)에 거는 고정 온도 | `Fixed temperature needs an outer face; <name> is inside.`(`E-CONTRACT`) | 그대로 |

일반 원통과 구(5단계 슬라이스 5, `tests/simcase/test_geometry_curved3d.py`)는 `simcase.geometry_curved3d`를 거쳐
meshloom 경로를 씁니다([일반 원통과 구](geometry_engine3d.md#일반-원통과-구슬라이스-5)). 결과의 `mesh_route`는
`"meshloom"`이며, builder 경로처럼 태그, 부분, 피처 id로 경계를 부릅니다.

| 검사 | 사례 | 기준 | 측정(Linux, 2026-11-29) |
|---|---|---|---|
| P6 (main) | 동축 E6: z ∈ [0, 1] m에서 원통 a = 0.5(빈 곳), b = 0.75, c = 1, (a, b)에 k = 1, (b, c)에 4, `ca.side`에 T = 301 K, `cc.side`에 300 K, 뚜껑 단열; Q = 2πLΔT / (ln(b/a)/k1 + ln(c/b)/k2) = 13.1617 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 1e-2; 안쪽 고리 현 s = 2πa/m에 대한 기울기 ≥ 1.5 | e_Q 6.55e-3, 2.80e-3, 8.12e-4(m = 16, 32, 64); 기울기 1.51 |
| 종류 | h 0.2의 E6을 `thermal.steady3d`로 풀어 직접 경로와 비교 | 같은 노드; 노드 T가 상대 1e-12 안 | 같음 |

### 독립 참조: Studio 3D 카드의 scikit-fem 비교

`tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`는 Studio 3D 열 카드 둘을 scikit-fem
12.0.2([참조 도구 비교](../../reference-comparisons.md)의 실시간 시험 전용 도구, BSD-3-Clause)와
비교합니다. 검사와 기준은 측정 전, 2026-11-29에 정했습니다.

카드 1("Via in a layer stack")은 기본 상태로 씁니다. `z0`에만 300 K, `Si (top)`에 1e12 W/m³,
나머지 면은 모두 단열입니다. 이 카드에는 해석해가 없습니다. 참조는 대칭인 4분의 1 영역을 덮는
scikit-fem 자체의 정합 텐서곱 메시 위 P2 풀이이며, 포함 관계인 두 수준(L1, L2)에서 풉니다.
비교량은 300 K 위로 오른 온도입니다.

- q1: Tmax.
- q2: 위 Si 층의 평균. 열 컴플라이언스를 열원으로 나눈 값입니다.
- q3: 비아 윗면 중심, (100, 100, 510) µm.
- q4: 산화막과 위층이 만나는 모서리, (0, 0, 510) µm.

L2에 대한 우리 풀이의 상대 차이가 e(h)입니다. 카드 2("Copper via through a slab")에는 정확해가
있고 위의 P2, W18에서 이미 판정합니다. 여기서는 X1만 거칩니다.

| 검사 | 사례 | 기준 | 측정(Linux, 2026-11-29) |
|---|---|---|---|
| X1 | 우리 메시 위 scikit-fem P1, k·Q·고정 노드는 독립 분류: 카드 1은 40 µm, 카드 2는 0.1 m | 노드 T와 고정 온도 이름마다 열전달률이 상대 1e-9 이하 | 카드 1: 1.5e-14, 0; 카드 2: 4.0e-15, 1.6e-12(`z0`), 2.4e-12(`z1`) |
| G0 | 참조 자체의 수렴: L1(P2 자유도 18,515)에서 L2(139,725)로 | q1–q4 모두 2e-3 이하 | 1.8e-3, 1.9e-3, 1.5e-3, 1.8e-3(L2: 896.68, 881.74, 651.03, 868.43 K) |
| G3 | 카드 1에서 `z0`로 나가는 열전달률과 열원 4 W, 40, 20, 10 µm | 상대 1e-9 이하 | 3.4e-14, 2.0e-14, 1.5e-13 |
| G4 | 카드 1 q2가 1D Voigt(면적 평균 산화막 k)와 Reuss(조화 평균) 한계 사이, 세 크기의 우리 풀이와 L2 | 595.92 K ≤ q2 ≤ 1117.42 K | 성립 |
| G1 | 카드 1 e(10 µm) | q1–q4 모두 1e-2 이하 | **미달**: 3.9e-2, 4.0e-2, 1.7e-2, 3.9e-2 |
| G2 | 카드 1 e(10 µm) / e(40 µm) | q1–q4 모두 0.5 이하 | **q3 미달**: 0.51, 0.50, 0.73, 0.50 |

G1과 G2는 등록한 대로 실패로 남고, 시험은 이제 이 둘을 기준 없이 보고합니다. 크기별 q1, q2,
q3, q4의 차이는 다음과 같습니다.

| h | 사면체 | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|
| 40 µm(비아 메시 제어 전의 카드 기본값) | 6,774 | 7.7e-2 | 8.0e-2 | 2.4e-2 | 7.7e-2 |
| 20 µm | 18,927 | 8.8e-2 | 9.0e-2 | 5.5e-2 | 8.7e-2 |
| 10 µm | 129,462 | 3.9e-2 | 4.0e-2 | 1.7e-2 | 3.9e-2 |

원인은 온도 상승의 약 470 K를 맡는 10 µm 산화막을 P1이 충분히 풀지 못하는 데 있습니다. 우리
메시는 40, 20, 10 µm 모두에서 산화막을 사면체 약 한 층으로 지납니다(`I-THIN-LAYER`가 세 크기 모두에서
산화막과 비아를 알립니다). X1이 풀이기 문제를
배제합니다. 메시를 줄이면 우리 Tmax 상승은 아래에서 참조값에 다가갑니다. 827, 818, 862 K이고
7 µm에서 874 K이며, 참조는 897 K입니다. scikit-fem 자체 격자 위의 P1도 879, 891 K로 같은 모습을
보입니다. 이 값들은 진단 실행이며 판정 검사가 아닙니다.

**X2′, 산화막 세분화(미달).** X2′는 그 결과 뒤, 측정 전에 등록했습니다. 영역 `SiO2`와 형상
`via`에 `mesh.controls` `element_size` h_ox를 두고 배경 40 µm인 카드를 세 크기에서 풀어
(1.25 µm는 추정 한도를 넘음) 같은 L2 참조와 비교합니다. 기준은 e(1.7 µm) ≤ 1e-2와
e(1.7 µm) ≤ 0.5 e(3.4 µm)였습니다. q1, q2, q4에서 둘 다 실패했고, q3는 둘 다 통과했습니다.
X1, G3, G4는 세 메시 모두에서 성립했습니다. 시험은 그 뒤 뺐습니다(2026-11-29).
Linux 코어 하나에서 잰 값입니다. 추정 열은 메시를 만들 때의 추정값과, 세분화한 산화막 옆의 등급 층을
세는 지금 추정기의 값(아래 3.4 µm 문서의 134,278)을 함께 적습니다.

| h_ox | 사면체(그때 추정; 지금) | 실행 | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|---|
| 3.4 µm | 142,246(67,621; 134,278) | 27초 | 1.9e-2 | 2.0e-2 | 1.3e-2 | 1.9e-2 |
| 2.4 µm | 312,493(185,797; 320,062) | 70초 | 1.4e-2 | 1.5e-2 | 8.3e-3 | 1.4e-2 |
| 1.7 µm | 734,088(516,431; 784,513, 메시 전에 거부) | 223초 | 1.2e-2 | 1.3e-2 | 6.1e-3 | 1.2e-2 |

산화막 오차는 대부분 사라졌습니다. Tmax 증가가 +4.9 K에서 +1.6 K로 줄며 887–888 K 근처에서
멈추는데, 참조보다 약 1 % 낮습니다. 나머지는 비아 옆 Si에 있습니다. 제어가 이곳을 40 µm로 두며,
열이 이곳에서 비아로 모였다가 다시 퍼집니다. 1.7 µm 메시의 사면체 수는 추정값보다도, 600,000인
`element_count_limit`보다도 많습니다. 이 메시는 한도를 추정값에만 대어 보던 때에 만들어졌고, 그때 추정값은 516,431이었습니다. 이제는
만든 메시도 확인하고(`E-MESH-COUNT`), 추정값이 세분화한 산화막 옆의 등급 층을 세므로, 기본 한도에서는
이 문서를 메시하기 전에 `E-MESH-ESTIMATE`로 거부합니다(약 784,513, [3D 상자와 판 층](geometry_engine3d.md#사용)).
메시한 뒤의 거부는 한도 138,000의 3.4 µm 문서가 보여 줍니다(`tests/simcase/test_mesh3d_count_limit.py`의
A1′: 추정 134,278, 실제 142,246).

### 영역 문자열로 쓰는 열원 키

`tests/simcase/test_thermal3d_region_keys.py`는 이 종류와 [thermal.transient3d](thermal_transient3d.md)의
`heat_source_density` 키를 검사합니다. 검사는 측정 전에 정했습니다(2026-11-29). 영역 전체를
가리키는 키는 전과 같은 `{영역: Q}` 사전으로 galerkin에 가므로, 영역 이름으로 쓴 문서는 바뀌지 않습니다.

| 검사 | 사례 | 기준 | 측정(Linux, 2026-11-29) |
|---|---|---|---|
| R1 | 위 층에 `region` `Si_top`(재료 Si)을 주고 `Si_top`으로 쓴 카드 1을 배포된 카드(재료 `Si (top)`)와 비교, 40 µm | 같은 노드, 노드 T가 상대 1e-12 안 | 성립 |
| R2 | 피처 id로 쓴 상자를 영역 이름으로 쓴 같은 상자와 비교 | 같은 T | 같음 |
| R3 | 이름 붙인 선택 `{"region": {"any": [...]}}`과 `layers` id를 그것이 덮는 영역 이름과 비교 | 같은 T | 같음 |
| R4(첫 등록) | 층의 영역에 합친 상자를 피처 id로 씀: 정확히 그 상자에만 열원 | 열원 합이 Q × V의 1e-12 안 | **실패**: 5.03e-2. 합친 영역 안의 피처에 메시가 맞지 않습니다([형상 한계](geometry_engine3d.md#한계)) |
| R4′(결과 뒤) | (1) 그 키를 정상·과도에서 풀기 전에 거부, (2) R1–R3, 카드 1의 `layers` id, 선택 `{"material": "Cu"}`의 받은 키가 메시 영역 전체만 데움 | (1) 코드, 경로, 말, (2) 집합 일치, 열원 합이 Q × 메시 부피와 Q × 정확한 부피의 1e-12 안 | (1) 그대로, (2) 성립, 최대 2.2e-16과 2.8e-15 |
| R5 | 알 수 없는 키, 모호한 키, 한 영역의 두 키, 완전히 덮인 피처, 정상·과도 | 코드, 경로, 정확한 말 | 그대로 |
| R6 | R1의 문서를 thermal.transient3d로 10 s까지 풀어 이 종류와 비교 | TH4의 최대 \|T(10 s) − T_steady\| ≤ 1e-6 K | 3.3e-12 K |

**X3, 비아에서 나오는 거리 등급(충족).** 시험에서 제어 하나를 더한 카드(배포된 카드는 바꾸지 않음),
`{"select": {"feature": "via"}, "near": n, "far": "40 um", "refinement_distance": "200 um"}`
([거리 등급](geometry_engine3d.md#거리-등급))를 같은 L2 참조와 비교합니다. 기준은 D1, e(1.5 µm) ≤ 1e-2;
D2, q1–q4 각각에서 n = 2, 1.5, 1 µm에 걸쳐 e가 엄격히 감소하고 e(1 µm) ≤ 0.6 e(2 µm); D3, 등급 메시에서
G3, G4, X1입니다. D1의 1e-2와 D2의 0.6은 같은 세 설정을 프로토타입으로 잰 **뒤에** 골랐으므로 블라인드
기준이 아니라 구현의 회귀 보호선입니다. 수렴의 증거는 D2의 엄격한 감소입니다. Linux에서 잰
값이며(2026-11-29) 검사마다 한 번 실행했습니다.

| n (near) | 사면체(추정) | 메시 + 풀이 | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|---|
| 2 µm | 34,767(33,786) | 7초 | 8.0e-3 | 8.5e-3 | 5.0e-3 | 8.2e-3 |
| 1.5 µm | 47,156(46,776) | 10초 | 6.7e-3 | 7.1e-3 | 4.7e-3 | 6.8e-3 |
| 1 µm | 86,406(83,119) | 19초 | 3.9e-3 | 4.3e-3 | 2.7e-3 | 4.1e-3 |

| 검사 | 기준 | 측정 |
|---|---|---|
| D1 | q1–q4에서 e(1.5 µm) ≤ 1e-2(보호선, 프로토타입 뒤에 고름) | 최대 7.1e-3(L3 기준 7.8e-3) |
| D2 | e가 엄격히 감소(증거); e(1 µm) / e(2 µm) ≤ 0.6(보호선, 프로토타입 뒤에 고름) | q1–q4에서 감소; 0.49, 0.50, 0.55, 0.50 |
| D3 | `z0`으로 나가는 열량이 4 W와 1e-9 이내; q2가 Voigt와 Reuss 한계 사이; 2 µm 메시에서 X1 ≤ 1e-9 | 2.4e-14, 1.5e-13, 1.3e-13; 성립; 1.4e-14(절점 T), 1.1e-14(`z0`) |
| R0(시험이 아닌 스터디) | 한 단계 더 고운 참조 L3(P2 자유도 1,085,177): (L3 − L2) / L3 ≤ 1e-3 | 6.5e-4, 6.7e-4, 5.3e-4, 6.5e-4([스터디](../../../../../../studies/thermal_steady3d_card1_reference_l3.py), 한 번 실행: 수 GiB와 수 분) |

L2는 L3보다 낮으므로, 이 쪽에서 L2에 대어 잰 모든 차이는 L3에 대어 잰 것보다 R0만큼 작습니다. 등급
메시의 X1은 풀 리퀘스트에서 실행합니다. D1과 D2는 `OPENPHYSICS_GEOMETRY3D_FULL=1`일 때만 정의되며, main push와
수동 dispatch가 X3와 함께 CI 작업 `geometry3d-full-grading`에서 실행합니다. 위의 수는 그 스위치로 로컬에서 실행한 값입니다. 이때 각 메시는 등급 없는
카드의 사면체 수의 세 배 이상이어야 하며, 등급을 떨어뜨리면 거기서 실패해야 하는 시험이 함께 있습니다.

### 대류(2026-12-07)

`tests/simcase/test_thermal3d_convection.py`. 결과 전에 등록했습니다(C4도 함께 등록했으나 미달이라 시험으로 단언하지 않습니다).
10 × 10 × 1 mm 판이고 옆면은 단열이라 답은 z의 1D입니다.
`z0`에 T0 = 300 K, `z1`에 대류 h = 5000 W/(m² K), T∞ = 350 K입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| C1 | 한 층 k = 2 W/(m K), 요소 크기 0.25 mm: T = T0 + (T∞ − T0) h z / (k + h L) | 절점 ≤ 1e-10 (T∞ − T0). 대류 열률을 h A (T_s − T∞) 및 `z0` 반력과 상대 1e-10 | 1.1e-15, 약 1e-15 |
| C2 | 0.2 mm k = 2 위에 0.8 mm k = 150, 구간별 선형. 요소 크기 0.25 mm(처음 계획은 0.1 mm, 돌려 본 뒤 바꿈(사후, post hoc): 사면체 786,432개로 600,000 한도 초과) | 절점 ≤ 1e-10 (T∞ − T0) | 통과 |
| C3 | 두 면 대류(300 K에 h = 1000, 350 K에 5000), 고정 온도 없음: 직렬 저항 | 절점 ≤ 주변 온도 차의 1e-10 | 통과 |
| C4 | C1의 면에 원천 q = 1e9 W/m³, T = T0 + a z − q z² / (2k). 1 × 1 mm 바닥에서 요소 크기 0.25, 0.125, 0.0625 mm(등록은 10 × 10 mm, 돌려 본 뒤 바꿈(사후, post hoc): 0.0625 mm에서 사면체 약 260만 개) | 균형 ≤ 1e-10. 절점 오차: 가장 고운 메시가 상승의 1e-10보다 크면 차수 ≥ 1.8, 가장 고운 오차 ≤ 상승의 1e-3 | 균형 ≤ 3.6e-15. 절점 오차/상승 2.49e-2, 7.04e-3, 1.92e-3, 차수 1.82, 1.87. **등록했으나 미달(registered, not met): 1.92e-3 > 상승의 1e-3**, 단언하지 않음([한계](#한계)) |
| C5 | meshloom 경로에서 x 방향 C1(상자 하나, `x0` 고정, `x1` 대류) | 절점 ≤ 1e-10 (T∞ − T0) | 통과 |

### 복사와 자연대류(2026-12-07)

결과 전에 등록했습니다.
`tests/simcase/test_thermal_radiation_natural_convection.py`가 이 종류와 2D 경로 셋을 함께 검사합니다. 항의 물리는
galerkin에서 검증하며, 여기의 검사는 문서 경로입니다. [2D 페이지의 표](thermal_steady_boundary2d.md#문서-경로의-검증)를
보세요.

### 재료 축을 따른 열전도율(2026-12-23)

`tests/simcase/test_anisotropic_conductivity_documents.py`와 `test_crosscheck_skfem_anisotropic3d_documents.py`입니다. 기준은 구현
전에 정했습니다. 오차는 기준 온도에서 잰 가장 큰 온도 상승에 대한 비입니다.

| 경우 | 기준 | 측정 |
|---|---|---|
| 문서와 그 메시에서 직접 부른 galerkin: 두 메시 경로의 정상과 과도, 두 요소 차수의 열응력, 축을 돌린 것과 돌리지 않은 것 | 비트 동일 | 동일 |
| k = (4, 1, 0.25) W/(m K), 1e9 W/m³, 여섯 면이 300 K인 1 mm 정육면체와 삼중 급수. 1/8 모델, 한 변 16칸, L2 | ≤ 1 % | 0.94 % |
| 같은 정육면체의 축을 90° 돌리고 값의 순서를 바꾼 것 | ≤ 1e-11 | 0 |
| k = D C, 열용량 C인 과도 열과 확산 계수 D인 수분 문서(같은 풀이기이므로 읽기만 확인) | ≤ 1e-11 | 1.5e-16 |
| 같은 메시의 scikit-fem: 축을 돌린 영역 둘, 대류가 있는 정상, 과도, 두 요소 차수의 열응력(수렴의 근거는 아님) | ≤ 1e-9 | 3.9e-14 |
| 두 층 셀의 [균질화](homogenization.md) 열전도율을 값 셋으로 적은 문서와, 층을 모두 그린 문서 및 적층판 공식. x로 쌓은 층과 z로 쌓은 층, 층을 따르는 흐름과 가로지르는 흐름 | ≤ 1e-9 | 1.8e-14 |
| 바뀐 축, 무시한 축, 열 단계가 방향을 무시한 열응력, 텐서 성분에서 읽은 최소 열전도율 | 각각 검출 | 검출 |

열 문서는 수분 문서와 달리 고정 온도에서 불연속으로 시작할 수 없습니다. 그래서 수분과의 비교에서는 문서가 만든 입력에 그
불연속만 더해 풀이기에 줍니다. 두 층 셀은 `mirrored_octant`로 풉니다. 이 메시에서 `whole`은 마주 보는 면이 맞지 않아
거부되며, 층의 비율은 같습니다. 둘 다 등록 뒤에 바꿨습니다.

## 메시 검사

**`W-HEAT-RESOLUTION`**은 [2D](thermal_regions2d.md)처럼 풀이 자체를 검사합니다. 선형 풀이 뒤에 같은 메시에서 2차(10절점) 요소로 같은 문제를 한 번
더 풀고, 그것을 더 가까운 답으로 봅니다. 두 풀이의 최고와 최저 온도로 양 끝에서 실행의 오차를 폭에 대한 비율로 어림합니다. 폭은 문서가 준 가장
낮은 온도(잡은 온도나 주변 온도) 위로 오른 것과 가장 높은 온도 아래로 내려간 것 가운데 큰 것입니다. 데워지는 물체와 식는 물체를 같게 판정합니다.
3.5 %를 넘으면 `physics.<name>`에 경고가 붙습니다. 경고는 2차 풀이가 가장 많이 움직인 곳, 그 크기, 오차, 그곳의 요소 크기를 그곳이 든 영역과 함께
줍니다. `mesh.controls`에 `{"select": "<영역>", "element_size": "<크기>"}`를 더하거나 메시 전체에 그 크기를 주세요. `layers` 피처
하나만 있는 구성 요소는 `mesh.controls` 항목을 받지 않으므로 거기서는 `mesh.element_size`와, layers 피처가 `element_size`를 두었다면
그것을 말합니다. 그 크기는 선형 요소의 오차가 크기에
비례해 준다고 보고 2.5 % 오차를 겨냥한 것입니다. 결과는 그대로 돌려줍니다.

- 문턱은 여기서 3.5 %, 2D에서 2.5 %입니다. 판 위의 칩 180건(2027-01-01)에서 수렴한 참값에서 5 % 넘게 벗어난 실행에서 2차 풀이의 어림은 실행 오차의 0.69–1.6배, 가운데값으로 0.92–0.99배였습니다.
  3.5 %에서 5 % 넘게 틀린 62건을 하나도 놓치지 않았고, 오차가 5 %와 구별되지 않는 46건 가운데 6건에서 울렸습니다(2.5 %에서는 17건).
- 기준을 먼저 등록하고 새 판 위 칩 90건과 층 판 30건(2027-01-01)에서 판정했습니다. 참값은 그 메시와 한 번 더 잘게 나눈 메시의 이차
  요소입니다. 검사하는 메시에서 5 % 넘게 틀린 45건 가운데 경고 없이 지나간 것은 없습니다. 이 경고가 울린 것은 22건(칩 20, 층 판 2)이고
  나머지 23건은 `W-SOURCE-RESOLUTION`이나 `W-CONVECTION-CORNER`가 먼저 경고했습니다. 2 % 안의 칩 21건에는 하나도 경고하지 않았는데, 그중
  12건은 다른 경고가 먼저 답했고 그곳의 검사 어림은 최대 1.5 %였습니다. 판정한 코드는 이차 풀이를 메시 꼭짓점에서만 읽었습니다. 뒤의
  검토에서 두 꼭짓점 사이의 봉우리를 못 보는 것이 드러나(층 여섯 겹이 경고 없이 43.5 % 낮음) 이제 변 가운데 절점까지 모든 절점을 읽습니다.
  그 고침으로 (판정 뒤에) 다시 세어도 위의 수는 그대로입니다. 얇은 층이 둘 이상인 새 문서 40건(돌리기 전에 등록)에서는 5 % 넘게
  틀린 21건 중 경고 없이 지나간 것이 없고(이 경고 14건, 다른 경고가 먼저 7건), 2 % 안의 11건에는 경고하지 않았습니다.
  층 판과 얇은 층의 이 두 가르기는 참값을 h와 h/2의 이차 요소에서 얻었는데, 검사는 h의 이차 요소와 견주므로 거기서는 놓침이 구조상
  나올 수 없었습니다(칩의 등급 메시 참값은 그렇지 않음). h/3의 이차 요소를 참값으로, h/2와의 차를 띠로 다시 가르면(판정 뒤, 2027-01-02)
  층 판은 5 % 넘게 틀린 3건 가운데 조용한 것이 여전히 없고(30건 중 28건을 가름, 2건은 h/3에 너무 큼), 얇은 층은 24건 가운데 1건이
  조용합니다. 그 문서의 가장 낮은 온도는 폭의 12 %(h/5에 견주면 15 %) 높은데 검사는 반대 부호로 2.4 %로 읽었습니다. 그 메시의 이차 요소도
  같은 쪽으로 틀리기 때문입니다. 헛경고는 둘 다 없습니다. 메시의 이차 요소도 함께 틀리는 곳은 이 검사가 보지 못합니다.
  권한 크기는 등록했으나
  미충족입니다. 그 크기로 다시 돌리면 경고한 칩 20건 중 14건만 5 % 안에 들었습니다(기준 90 %). 나머지 여섯 건은 5.2–9.2 % 낮게 남았는데,
  그 영역만 줄이면 오차가 크기만큼 빨리 줄지 않기 때문입니다. 그래서 권한 크기는 그 영역만 줄인 어림이며, 10건 중 3건꼴로 그 크기에서도
  5 % 넘게 남았습니다. 여섯 건 모두 다시 경고했으니 다시 돌린 뒤에도 경고가 남으면 한 번 더 줄이세요.
  권하는 자리는 이차 풀이가 가장 많이 움직인 곳이지 오차가 생기는 곳이 아닐 수 있습니다. 40 µm만 준 Studio의 비아 카드(비아 메시 제어 전)에서는 `Si (top)`을 9.6 µm로
  권했고 그러면 경고가 사라지지만(3.1 % 남음) 사면체가 32,205개였으며, 비아를 4–8 µm로 줄이면 7,669–9,816개였습니다. 경고한 층 판 두 건에서는
  권함이 `mesh.controls`를 말했는데 `layers` 피처 하나뿐인 구성 요소는 이를 거부합니다. 지금은 `mesh.element_size`를 말하며, 판정 뒤에
  다시 돌린 두 건은 0.9 %, 1.9 % 안에 들었습니다. 층 판의 비용도 등록했으나 미충족입니다. 26건 중 4건이 실행의 1.5배와 1 s를 모두 넘었고
  가장 길게 1.95 s였습니다. 층 판의 선형 실행이 몇 분의 일 초에 그치기 때문입니다. 칩에서는 충족했습니다: 가운데값 실행의 0.26배, 최대
  0.73배, 메모리는 최대 412 MB 더.
- `W-SOURCE-RESOLUTION`이나 `W-CONVECTION-CORNER`가 이미 그 문서에 경고했으면 이 검사는 더 말하지 않습니다.
- 영역마다 가장 높고 낮은 온도도 같은 이차 풀이로 견줍니다(풀이를 더하지 않음). 영역의 꼭짓점과 변 가운데 절점에서 읽고, 두 영역이
  나누는 절점은 둘 다에 세며, 그 값이 주어진 가장 낮은 온도 위로 오른 것이나 가장 높은 온도 아래로 내려간 것(적어도 폭의 10 %)에
  견줍니다. 주어진 온도가 양 끝을 정하는 곳(잡은 면과 주변 온도, 또는 잡은 면 둘)에서 중요합니다. 그곳의 양 끝은 어느 메시에서나
  맞지만 안쪽 영역은 그렇지 않습니다. 3.5 %를 넘으면 경고는 하나입니다. 모델 전체의 경고면 자기 끝 뒤에 그 영역들을 적고, 아니면
  그 영역들을 나쁜 것부터 적으며 양 끝은 3.5 % 안이라고, 권하는 자리가 경계에 있으면 거기서 만나는 영역들을 말합니다. 첫째 뒤에
  셋까지 더 적고 나머지는 수로 말합니다.
- 영역 부분은 기준을 먼저 등록하고(2027-01-02) h/3과 h/2의 이차 요소에 견주어 판정했습니다. 읽는 사람이 쓸 만한 꼴의 문서 58건(핀이
  달린 판, 칩, 층; 넷 중 하나가 주어진 온도 둘)에서 3건(5.2 %; 95 % 구간 1.1–14.4 %)이 전에는 조용한데 5 % 넘게 틀린 영역이 있었고,
  그런 영역 4개는 모두 경고를 받았습니다. 사각지대 꼴의 문서 58건(모두 주어진 온도 둘)에서는 그런 영역 30개 가운데 1개가 경고 없이
  지나갔습니다(칩의 가장 낮은 온도가 6.0 % 낮음). 어디서나 1 % 안인 문서 28건에는 경고하지 않았습니다. 양 끝이 2 % 안인데 새로
  경고하는 곳이 있습니다(자연 표본 4건 중 3건). 봉우리만 보는 사람은 `accept`로 받아들일 수 있습니다. 영역에 권한 크기로 다시 돌리면
  23건 중 18건이 5 % 안에 들고 5건은 5.0–6.2 % 남았습니다. 권한 메시가 사면체 90,000개를 넘으면(23건 중 3건) 다시 검사하지 않고
  `W-CHECK-FAILED`로 알리며, 이것은 맞다는 표시가 아닙니다.
- 영역 부분이 더하는 시간은 등록했으나 미충족입니다. 부하 아래 따로 돈 두 실행의 비교로는 검사의 가운데값 0.6 %, 3.1 %, 최대 67 %,
  91 %였습니다. 나중에 따로 재면 0.5–0.9 %입니다.
- 영역 211개(사면체 12,696개)에서 영역 부분은 검사의 0.9 s 가운데 24 ms였습니다. 메모리는 최대 0.54 MB(사면체 4,517개)이고, 검사의 한계
  90,000개에서는 약 11 MB가 될 것입니다(투영).
- 검사하지 않고 `I-HEAT-RESOLUTION-SKIPPED`가 어느 물리 때문인지 말하는 경우: 온도나 방향에 따른 전도도, 복사, 자연 대류, 복사 교환, 접촉 전도,
  운동, 한 값이 아닌 잡은 온도. 그때는 메시를 한 번 더 촘촘히 한 실행과 견주세요. `check_resolution: false`도 같은 한 줄로 검사를 끕니다.
  [다중물리 문서](#다중물리-문서에서)의 정상 열도 똑같이 검사하며, 고리에서는 한 번 검사합니다.
- 사면체가 90,000개를 넘는 메시는 검사하지 않고 `W-CHECK-FAILED`로 알리며, 결과는 그대로입니다. 2차 풀이는 사면체 1,000개당 5.2–5.6 MB를 더 써서
  90,000개에서 약 500 MB, 200,000개에서 1.1 GB가 되므로 상한이 90,000입니다. `check_resolution: false`면 그 경고 대신 `I-HEAT-RESOLUTION-SKIPPED` 한 줄이 남습니다.
- 2차 풀이가 실패하면(메모리 포함) `W-CHECK-FAILED`를 남기고 결과는 그대로입니다. 풀이 뒤에 이 검사, `W-SOURCE-RESOLUTION`,
  `W-CONVECTION-CORNER`에서 난 다른 오류도 그렇습니다(까닭을 적은 `W-CHECK-FAILED` 하나, 답은 비트까지 그대로). 이 검사를 하는
  모든 종류에서 그러하며, 거부는 여전히 거부입니다.
- `physics.<name>.accept`: `{"W-HEAT-RESOLUTION": "<까닭>"}`으로 경고를 받아들입니다.
- 검사의 비용은 같은 메시에서 2차 풀이 한 번입니다. 칩 180건에서 가운데값으로 실행 시간의 약 1/4, 최대 1.1배였습니다. 한계는 위와 같이 메모리입니다.

## 모서리나 꼭짓점으로만 닿은 물체

모서리나 꼭짓점으로만 닿은 두 물체에는 열이 지날 넓이가 없습니다. 선형 요소는 거기서 절점을 함께 쓰므로 그래도 열을 흘려 보내며, 그 양은
메시에 따라 다릅니다. 1e7 W/m³로 데운 4 × 4 × 2 mm 구리 덩어리가 제 옆면 하나의 복사로만 식고 찬 덩어리에 모서리 하나로 닿으면, 답은 1.6 K 상승이었습니다.
그 열이 없으면 671 K입니다. 이때 실행은 `physics.<name>`에서 `W-CONTACT-WITHOUT-AREA`로, 두 영역과 자리, 그리고 접촉을 끊었을 때의 온도를
알립니다. 그런 답의 온도는 쓰지 마십시오. 거기서 물체가 겹치거나 면을 나누게 그리거나, 사이에 틈을 두십시오. 답 자체는 경고가 없을 때와 같습니다.

- **무엇이 접촉인가**는 [전류에서](electric_steady3d.md#변이나-점으로만-닿은-도체)와 같이 정합니다. 절점과 모서리마다 그 둘레의 사면체가 면으로
  이어져 있어야 하고, 20배 넘게 덜 통하는 재료는 이어 주지 않습니다. 고정 온도 면에 모서리나 꼭짓점으로만 닿은 물체도 셉니다.
- **답을 바꾸는가**는 같은 메시에서 접촉을 끊고(물체마다 제 절점을 가짐) 같은 문제를 한 번 더 풀어 봅니다. 물체의 평균 온도나 가장 높거나
  낮은 온도가 온도 폭의 2 % 넘게 움직이면 경고합니다. [과도](thermal_transient3d.md) 실행에서는 모든 시각에서 봅니다.
- **달리 붙드는 것이 없는 물체.** 제 고정 온도도 대류도 복사도 없는 물체가 있으면, 접촉을 끊은 정상 문제에는 답이 없습니다. 실행이 그렇게
  말하며 경고합니다.
- **나쁜 전도체 옆**의 접촉은 끊을 수 없습니다. 거기서는 한 부분이 밖과 주고받는 열의 1 % 넘게 접촉으로 지나면 경고합니다. 5~20배 덜 통하는 것
  옆의 접촉은 알리지 않으며 틀릴 수 있습니다([전류의 표](electric_steady3d.md#변이나-점으로만-닿은-도체)).
- 그런 접촉이 있을 때만 한 번 더 풉니다. 과도 실행에서는 걸음마다 판정도 합니다. 사면체 44,132개와 199걸음에서 전체 25.7 s 가운데 18 s가 이 검사였고,
  반복에서는 걸음마다의 열(걸음 × 사면체 개수)을 그동안 들고 있습니다. 그런 접촉이 없을 때는 26 s 걸린 실행(사면체 319,881개)에서 0.15 s였고 메모리는 늘지 않았습니다. 경고가 나면 `W-HEAT-RESOLUTION`은 나오지 않습니다. 요소를 줄여도 나아지지 않기 때문입니다.
- `thermal.transient3d`, `mechanics.transient_thermoelastic3d`, 그리고 [다중물리 문서](multiphysics_document.md)의 열 항목도, 앞에 전류가 있든 반복 안이든(끝에서 한 번)
  과도 연구든 똑같이 경고합니다. `joule.steady3d`, `joule.transient3d`(전류의 접촉을 이미 알리지 않았을 때)와 사면체로 푸는 `mechanics.thermoelastic3d`의
  열도 같습니다. `element_order`가 2이면 경고에 적힌 온도는 선형 요소의 것입니다.
- **평면과 유체 안**에서는 접촉 옆을 늘 무언가가 채우므로 1 %의 몫으로 정합니다. `thermal.steady2d`, `thermal.transient2d`(모든 걸음),
  `mechanics.thermoelastic2d`, `joule.steady2d`, `joule.temperature2d`, 그리고 `thermal.conjugate3d`의 고체 사이입니다. 거기서는 유체보다 5배 넘게 통하는
  고체부터 셉니다. 1e7 W/m³로 데운 4 mm 구리 사각형이 100~1e5배 덜 통하는 재료 속에서 찬 사각형과 점으로만 닿으면, 메시에 따라 1.7~2.6 K 상승이 나왔습니다.
- **검사하지 않는 것:** 응력 문서의 육면체, 열 예응력의 열, `thermal.conjugate2d`와 그 과도, 상변화가 있는 열, 유도 가열.
- `physics.<name>.accept`: `{"W-CONTACT-WITHOUT-AREA": "<까닭>"}`으로 경고를 받아들입니다.

코드보다 먼저 정한 검사 H1~H11입니다([`tests/simcase/test_heat_contact.py`](../../../../../../tests/simcase/test_heat_contact.py); Linux x86-64,
2027-01-02에 측정). H2와 H3의 참값은 시험이 따로 만든, 접촉을 끊은 메시입니다. H5, H8, H10, H11도 충족합니다: 사슬마다 경고 하나, 모서리로 닿은 고정 면의 이름,
글과 `accept`, 일부러 넣은 손상 6개 가운데 6개를 찾음.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| H1 처음 찾은 사례 | 두 덩어리, 1, 0.5, 0.25 mm, 더운 쪽을 복사, 자연대류, 대류로 식힘; 홀로, 그리고 응력과 함께 | 매번 경고, 모서리의 자리 | 9 가운데 9, 응력과 함께도 |
| H2 무작위 상자, 정상 | 격자 위의 상자 2~4개, 무작위 열원과 식힘: 물체의 평균이 온도 폭의 5 % 넘게 틀린 것 181개; 0.5 % 안인 것 24개 | 모두 경고; 경고 없음 | 181; 0 |
| H2 접촉이 없으면 답이 없는 것 | 그 밖의 문서 37개 | 알림 | 34; 나머지 3개는 온도가 모두 같아 열이 없음 |
| H3 무작위 상자, 과도 | 같은 것, 8걸음: 어느 시각에 5 % 넘게 틀린 것 49개; 늘 0.5 % 안인 것 12개 | 모두 경고; 경고 없음 | 49; 0 |
| H4 배포 예제 | 3D 열을 이렇게 푸는 문서 7개 | 경고 없음 | 없음 |
| H6 답 | 예제 7개의 배열과 summary, 경고가 난 실행의 배열 | 비트까지 같음 | 같음 |
| H7 접촉이 없을 때의 비용 | 사면체 319,881개, 정상; 5걸음 | 시간과 메모리 5 % | 0.6 %와 0; 0.5 %와 0 |
| H9 옆의 나쁜 전도체 | 바둑판, 10배와 100배 나쁨 | 없음; 경고 | 없음; 경고 |

다른 종류는 규칙을 고르는 데 쓰지 않은 문서로 판정했습니다(2027-01-02, 시험은
[`test_contact_without_area_kinds.py`](../../../../../../tests/simcase/test_contact_without_area_kinds.py)).

| 종류 | 사례 | 측정 |
|---|---|---|
| `joule.steady3d`, `joule.transient3d`, 1차와 2차 `mechanics.thermoelastic3d`의 열 | 무작위 상자 문서 50개씩, 같은 열을 준 열 문서의 판정과 견줌 | 200개 모두 같음 |
| 2D 문서 다섯 종류, 평면과 열 문서 둘의 축대칭 | 무작위 격자 561개, 모서리마다 건너가는 몫을 온도만으로 따로 셈 | 1 % 넘는 309개는 모두 알림; 접촉이 없는 247개는 하나도 알리지 않음 |
| `thermal.steady2d`, 칸을 변으로만 잇는 유한체적 풀이와 견준 77개 더 | 접촉이 있고 온도가 폭의 5 % 넘게 틀린 38개 | 모두 알림 |
| `thermal.conjugate3d` | 관로 안 고체의 무작위 배치 66개 | 모서리나 점으로 1 % 넘게 넘기는 28개는 모두 알림; 다른 고체나 입구와 면을 나누거나 떨어진 20개와 입구 테두리에서 끝나는 18개는 하나도 알리지 않음 |

2차 요소와 `thermal.conjugate3d`의 줄은 두 번째 묶음입니다. 첫 묶음에서 2차는 2차 온도를 선형 온도와 견주어 50개 중 3개가 달랐고, 유체보다 6배 통하는 고체 한 쌍을 20배 규칙이
놓쳤으며, 배포 예제 6개에서 입구 테두리에서 끝나는 벽을 알렸습니다. 셋을 고치고 다시 판정했습니다.

## 다중물리 문서에서

[3D 성분의 같은 사슬](multiphysics_document.md#3d-성분의-같은-사슬)에서 이 항목은 입력 포트
`heat_source_density`(W/m³, `electric.steady3d`에서)로 사면체마다의 열원을 받고, 노드 `temperature`를
`mechanics.thermoelastic3d` 항목에 줍니다. 결합된 열원은 적어 준 `heat_source_density`가 가던 자리에 들어가므로
다른 키는 모두 단독 문서처럼 읽습니다. 결합과 함께 적은 `heat_source_density`는 거부합니다(`E-CONTRACT`).
`thermal_conductivity`의 온도 표도, 풀어 적었든 참조로 이름만 적었든 거부합니다.
결합된 열원에 견주어 메시가 너무 거칠면 `physics.<name>.heat_source_density`에서 `W-SOURCE-RESOLUTION`으로
알립니다. `joule.steady3d`가 자기 열에 대해 하는 검사이고, `accept`로 확인합니다. 이 검사는 대류와 열유속만
압니다. `radiation`, `natural_convection`, `enclosure_radiation`이 걸린 면의 모서리는 온도를 고정한 면의
모서리처럼 검사에서 빼고, `thermal_conductivity`가 방향마다 값을 가지면 검사하지 않습니다. 이 검사가 아무 말도
하지 않으면 [메시 검사](#메시-검사)가 결합된 열을 2차 요소로 한 번 더 풉니다(`physics.<name>`의 `W-HEAT-RESOLUTION`). 항목의 요약 줄은
`heat_source_density from a coupling`이라고 적습니다. 4절점 사면체에서만 됩니다.

## 한계

- **층 쌓기 표본은 요소 크기로 세분한 기준을 썼고**, 그러면 얇은 층에 요소가 하나만 남을 수 있습니다. 판정 뒤 일차원 해로 다시
  읽으니 앞선 표본의 일차원 쌓기 85건 중 4건이 갈래를 바꿨고, 경고 없이 틀린 실행으로 바뀐 것은 없었습니다. 과도 표본의 32건은
  틀린 10건이 모두 경고했고 맞은 20건은 경고하지 않았습니다. 옆면을 잡거나 식힌 39건은 일차원이 아니어서 다시 읽지 않았습니다.
- **판정은 영역마다 가장 높고 낮은 온도만 봅니다.** 가장 높고 낮은 온도가 층의 면에 놓이면 층 안의 오차를 보지 못하므로, 맞다고
  센 실행도 그 안에서 틀릴 수 있습니다. 아래를 잡고 잘 안 통하는 두꺼운 층을 데우며 그 두께에 요소가 하나인 층 쌓기 하나
  (`mechanics.thermoelastic3d`로, 2027-01-02)에서 가장 높고 낮은 온도는 층의 면에 놓여 0.17 % 안이었지만, 층 안의 온도는 폭의 25 % 낮았고 그에 따라 변위는 23 %,
  그 층의 von Mises 응력은 42 % 낮았습니다. `W-SOURCE-RESOLUTION`이 이를 말했습니다. 그 문장은 폭의 20.1 % 휨을 말했습니다.
- **경고 없는 판 위 칩 셋은 판 안에서 폭의 12–23 % 틀렸습니다**(`mechanics.thermoelastic3d`로, 2027-01-02, 판정 뒤). 영역마다 가장 높고 낮은 온도로는 맞다고
  판정된 그 온도들이 요소 안에서만 틀렸습니다.
- [메시 검사](#메시-검사) 전에 무작위 문서 150건(2027-01-01)에서 층 쌓기 57건 중 1건이 경고 없이 5 % 넘게 틀렸습니다(옆면을 식힌 쌓기, 8.7 %).
  판 위의 칩 89건 중 5건은 경고 없이 9–22 % 낮았습니다. 그 다섯 모두 칩이 판보다 20–4,900배 잘 통하거나 둘 사이에 나쁜 층이 있고, 판 두께에
  요소가 하나나 둘입니다. 사면체 90,000개를 넘으면 검사하지 않으니, 그때는 칩 아래 판을 잘게 나누고 두 실행을 견주세요.
- `solve_thermal3d`에 준 메시는 [문서와 견주는 것](#문서와-견주는-것)에 적힌 만큼만 문서와 견줍니다.
  물체와 그 영역, 면 이름을 견주고, 요소 크기와 영역 안쪽의 노드는 견주지 않습니다.
- Studio 3D 열 경로는 `thermal_conductivity`가 온도 표인 재료와 비어 있지 않은 `enclosure_radiation`을 이름으로
  거부합니다([k(T) 표](thermal_conductivity_table.md#studio), [면 사이 복사](thermal_enclosure_radiation.md#studio)).
- Studio 3D 열 경로(`/api/model3d/run`)는 `radiation`과 `natural_convection`을 받아 풉니다. 열수지 값은 이
  요약에서 와서 두 열률을 셉니다(세 층 카드에서 상대 잔차 4.6e-14, 4.9e-14, 2026-12-07). 값은 합계
  `outward_convective_heat_rate`, `outward_radiative_heat_rate`, `outward_natural_convective_heat_rate`(W)를
  문서에 그 키가 있을 때만 줍니다. 2D 결과와 같이 키마다 합계 하나이고, 면 이름별 열률은 없습니다.
- 한 고정 온도 이름의 열률은 해의 이산화 오차를 지닙니다. 정확한 것은 이름들의 합뿐입니다. 잰 비구조
  메시에서 다른 이름과 모서리를 공유하는 이름은 2e-4 ~ 4e-3 어긋났습니다([얼마나 큰가](#얼마나-큰가)).
- 풀이 거부는 galerkin의 문장을 galerkin이 준 그대로 인용합니다. 그 문장은 문서의 경로와 재료 대신 솔버의 인자와
  영역을 댈 수 있습니다(예: 구성 요소 배경의 재료에 대해 `electrical_conductivity['background']`).
- 자유 온도 미지수가 10,000개(Studio 카드에서 사면체 약 50,000개)를 넘으면 선형계를 보정 검사로
  받아들이는 반복법으로 풀고, 반복법이 받아들여지지 않으면 작은 모델과 같은 직접 분해로 풉니다
  ([규칙, 비용, 측정한 내용](../galerkin/thermal3d.md#선형-풀이)). 미지수 10,000개 이하의 결과는 이전
  릴리스와 비트 단위로 같고, 그 위에서는 같은 장비·라이브러리 버전·스레드 수에서만 비트가 같습니다.
  둘 중 어느 풀이로 풀었는지는 아직 결과에 적지 않습니다.
- 40 µm만 준 카드 1(비아 메시 제어 전의 기본값)은 10 µm 산화막을 사면체 한 층으로 지나며, 수렴한 scikit-fem P2 참조보다
  Tmax 상승을 약 8 % 낮게 예측합니다. 7 µm에서는 약 2.5 %입니다
  ([위 표](#독립-참조-studio-3d-카드의-scikit-fem-비교)).
  카드 1에서 1 %에 닿으려면 P1에 산화막과 비아 근처 Si를 함께 세분화한 메시가 필요합니다. 산화막과
  비아만 1.7 µm로 줄이면 1.2 %가 남습니다(위 X2′). 600,000 한도 안에서 닿는 방법은 둘입니다.
  - 비아에서 나오는 [거리 등급](geometry_engine3d.md#거리-등급). 권하는 제어입니다.
    `{"select": {"feature": "via"}, "near": "1.5 um", "far": "40 um", "refinement_distance": "200 um"}`는
    약 10초에 사면체 47,156개를 만들고 오차는 최대 0.71 %입니다(L3 기준 0.78 %). `near` 1 µm는 사면체
    86,406개에 0.43 %입니다(위 X3). 배포된 카드는 비아를 4 µm, 나머지를 40 µm로 나눕니다. 사면체
    9,816개, Tmax 1177.65 K로 수렴값 1196–1197 K보다 상승이 약 2 % 낮고 메시 검사는 경고하지 않습니다.
  - 비아 둘레의 Si를 나누는 상자 피처를 더하고 각각에 `element_size`를 주는 방법. 판정 검사가 아니라
    스터디입니다
    ([`studies/thermal_steady3d_card1_box_shells.py`](../../../../../../studies/thermal_steady3d_card1_box_shells.py)).
    5와 2 µm의 겹친 두 껍질이 약 13초에 사면체 54,485개와 0.83 %를 줍니다. 상자는 그 자체가
    영역이므로, 열원이 있는 영역에서 잘라 낸 상자마다 `heat_source_density`에 적어야 합니다. 빠뜨린
    상자에는 열원이 없고, `z0`으로 나가는 열량이 열원 합계보다 꼭 그 몫만큼 모자랍니다(40 µm × 40 µm ×
    10 µm 상자 하나에 4 W 대신 3.984 W. 스크립트의 `--forget`).
- 등급이 있으면 `I-THIN-LAYER`가 등급을 준 선택 근처만 세분된 층을 더는 알리지 않을 수 있습니다
  ([한계](geometry_engine3d.md#한계)). 비아에서 등급을 준 카드 1은 비아에서 먼 산화막이 여전히 사면체
  한 층인데도 `SiO2`를 알리지 않습니다.

- **체적 원천이 있는 대류(위 C4):** 대류 면 가까이의 P1 온도에는 1D 모형에 없는 O(h²) 오차가 있습니다. 0.25,
  0.125, 0.0625 mm에서 상승의 2.49e-2, 7.04e-3, 1.92e-3(차수 1.82, 1.87)이고, 가장 고운 메시의 등록 기준은
  1e-3이었습니다. 등록했으나 미달입니다(1.92e-3 > 상승의 1e-3). 여기 기록하고 단언하지 않습니다. 같은 메시에서 두 면을 고정하면
  1e-14까지 정확합니다. 대류 대신 정확한 열유속을 줘도, galerkin의 `box_mesh`에서도 같은 크기의 오차가 납니다.
  그래서 대류 항이 아니라 자연 조건 면 가까이에서 2차 장을 나타내는 P1 사면체의 오차입니다. 열 균형은 3.6e-15까지
  맞습니다.
- 지정 온도, 대류, 체적 열원이 있는 정상 열전도입니다. 열유속과 과도는 아직 없고, 결합은 [다중물리 문서](#다중물리-문서에서)의
  한 방향 사슬뿐입니다. Studio의 3D 보기는 이 종류를
  실행하며, `thermal.transient3d`와 `joule.steady3d`는 아직 실행하지 않습니다.
- meshloom 경로는 실험 단계이며 상자, 판 층, 사각형·사다리꼴·다각형 압출을 받습니다([3D 상자, 판 층, 압출](geometry_engine3d.md)). 압출 경로는 판 층으로 된 단독 스택을 받습니다.
  builder 경로는 meshloom builder 모양 넷을 크기 하나로 받습니다. 결과의 `mesh_route`는 `"builder"`이고, 진단에
  `I-MESH-ESTIMATE`와 표본화한 곡면마다 `I-SURFACE-SAMPLED` 하나가 담깁니다. 프리즘 사이의 일반 원통과
  구(슬라이스 5)는 피처와 배경의 크기로 meshloom 경로를 쓰며 같은 진단을 담습니다.
- meshloom과 압출 경로에서는 두께 방향 요소가 둘보다 적은 영역을 진단이 하나씩 알립니다(`I-THIN-LAYER`,
  정보, [정의와 한계](geometry_engine3d.md#한계)). 두께는 영역의 축 정렬 경계 상자의 가장 작은 폭이므로,
  일부만 얇거나 축이 아닌 방향으로 얇은 영역은 찾지 못합니다. 해상도를 보증하지 않는 보조 정보입니다.
- `simcase export`는 이 배치를 지원하지 않는 배치로 거부합니다.
