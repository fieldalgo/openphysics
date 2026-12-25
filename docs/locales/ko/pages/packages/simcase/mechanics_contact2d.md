# 평면 몸체의 접촉, 작은 미끄러짐 또는 대미끄러짐(`mechanics.contact2d`)

[English](../../../../../packages/simcase/mechanics_contact2d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.contact2d`는 `2d` 영역 구성 요소 하나에서 평면 탄성 몸체(평면 응력 또는 평면 변형률)의 미소 변형 접촉을
풉니다: 메시의 분리된 몸체 사이, 또는 몸체와 강체 직선·원기둥 사이. 면은 조금 미끄러지거나(`"small"`, 짝짓기를 한
번 함) 멀리 미끄러질 수 있고(`"large"`, 짝짓기가 현재 형상을 따름), 각각 마찰 없이 또는 Coulomb 마찰로 풉니다. 풀이는
[`galerkin.contact2d`](../galerkin/contact2d.md)입니다: 선형 삼각형, 모르타르 선분-대-선분 결합, 능동 집합. 종류 이름은
`mechanics_contact2d`이며, 형상, 경계 이름, 재료는 2D 영역 역학 문서([`mechanics.elasticity2d`](mechanics2d.md))와
같습니다. Studio의 [2D 물리 화면](workspace.md#2d-화면의-접촉)이 네 경로 모두에서 이 종류를 풉니다.

| `sliding` | 마찰 | 단계 | 풀이 함수 |
|---|---|---|---|
| `"small"`(기본) | 없음 | 하나 | `solve_frictionless_contact_2d` |
| `"small"` | `friction_coefficient` | 하중 경로 | `solve_frictional_contact_2d` |
| `"large"` | 없음 | 하중 경로 | `solve_large_sliding_contact_2d` |
| `"large"` | `friction_coefficient` | 하중 경로 | `solve_large_sliding_frictional_contact_2d` |

```json
{
  "openphysics": "0.3",
  "name": "Rigid cylinder pressed on an elastic block (Hertz line contact)",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": -8.0, "xmax": 8.0, "ymin": -4.0, "ymax": 0.0},
    "background": {"material": "block"}, "features": [], "finalize": "later_wins", "boundary_tags": []}}},
  "materials": {"block": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
  "mesh": {"element_size": "0.125 mm"},
  "physics": {"indent": {"type": "mechanics.contact2d", "plane": "strain",
    "prescribed_displacement": {"bottom": {"x": "0 mm", "y": "0 mm"}},
    "contact": {"top": {"slave": "top", "rigid_cylinder": {
      "center": ["0 mm", "50 mm"], "radius": "50 mm", "displacement": ["0 mm", "-0.02 mm"]}}}}}
}
```

`examples/simcase/contact_cylinder_on_block.json`입니다: 아래쪽을 잡고 옆면은 자유인 16 mm × 4 mm 블록에 반지름
50 mm 강체 원기둥을 0.02 mm 밀어 넣습니다(Hertz 선 접촉, 반폭 약 1 mm). 두 번째 예제
`sliding_cylinder_on_block.json`은 반지름 100 mm 원기둥을 같은 블록에 0.01 mm 누른 뒤 마찰 계수 0.3으로 2 mm
미끄러뜨립니다([미끄러짐과 마찰](#미끄러짐과-마찰)).

```python
from simcase import Document, run
result = run(Document.load("contact_cylinder_on_block.json"))
result.fields["displacement"], result.fields["contact_pressure"]   # 메시 위 (N, 2) m; 종속면 (M,) Pa
result.summary()["steps"][-1]["contact"]["top"]                    # 깊이당 힘, 폭, 최대 압력, 절점 수
result.engine                                                       # galerkin의 결과 그대로
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | `mechanics.elasticity2d`와 같음(영역별) |
| `physics.<name>.plane` | 필수: `"stress"` 또는 `"strain"` |
| `physics.<name>.prescribed_displacement.<변 또는 태그>.{x, y}` | 필수; 몸체마다 자기 것으로 잡아야 함 |
| `physics.<name>.traction.<변 또는 태그>`, `body_force_density` | `mechanics.elasticity2d`와 같음(2-벡터) |
| `physics.<name>.contact` | 필수, 쌍 1~16개 `{이름: 쌍}` |
| `contact.<pair>.slave` | 한 몸체의 외부 경계: 접촉 압력을 나르는 절점의 면 |
| `contact.<pair>.master` | 다른 몸체의 외부 경계(탄성 주면) |
| `contact.<pair>.rigid_line` | `{"point": [L, L], "normal": [n, n], "displacement"?: [L, L]}`: 법선은 강체에서 종속면 쪽을 향함(길이 1로 맞춤) |
| `contact.<pair>.rigid_cylinder` | `{"center": [L, L], "radius": L, "displacement"?: [L, L]}` |
| `physics.<name>.sliding` | `"small"`(기본) 또는 `"large"` |
| `physics.<name>.friction_coefficient`, `contact.<pair>.friction_coefficient` | 모든 쌍과 한 쌍(그것을 덮어씀)의 0 이상 맨 숫자; 어느 쪽이든 있으면 마찰 풀이 |
| `physics.<name>.multipliers` | `"standard"`(기본) 또는 `"dual"`: 엔진의 승수 공간, 마찰이 있을 때만 |
| `physics.<name>.load_path.load_factor` | 단계마다 계수 하나: 모든 견인력, 체적력, 지정 변위에 곱함 |
| `physics.<name>.load_path.translation.<pair>` | 단계마다 (x, y) 하나: 강체 면의 절대 평행 이동, 계수를 곱하지 않음 |
| `physics.<name>.load_factors` | `load_factor`만 있는 `load_path`의 줄임 |
| `geometry.components.<c>.depth` | null: 깊이 1 m당; 길이: 요약에 N 단위 합계를 더함 |
| `mesh.element_size` | 필수 |

쌍마다 `master`, `rigid_line`, `rigid_cylinder` 중 정확히 하나를 줍니다(없음: `E-KEY-MISSING`; 둘: `E-CONTRACT`).
강체 면의 `displacement`는 하중 계수를 곱하는 평행 이동입니다(없으면 제자리). 숫자가 셋보다 많은 목록, 예컨대 긴
`load_factor` 열은 태그 배열 `{"values": [...]}`로 씁니다.

이름으로 거절(따로 적지 않으면 `E-CONTRACT`): `load_steps`(`load_path`를 줌), `element_order`(선형 삼각형만),
`force`와 `force_per_depth`(점하중), `supports`(2D 문서는 `prescribed_displacement`로 잡음), 물리 항목의 E와 ν, 모든
열 키, `gravitational_acceleration`, `yield_stress`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`),
`rigid_plane`/`rigid_sphere`(3D 면; `rigid_line`/`rigid_cylinder`를 줌).

계약 규칙:

- 마찰 없는 작은 미끄러짐은 풀이 한 번이며 `load_path`나 `load_factors`를 받지 않습니다.
- `multipliers`에는 마찰 계수가 있어야 합니다.
- `load_path`와 `load_factors`를 함께 주면 거절합니다.
- `translation.<pair>`는 탄성 주면(자기 지정 변위로 움직임), `displacement`도 준 강체 면, 없는 쌍 이름
  (`E-SELECTION-UNKNOWN`)에서 거절합니다.
- `load_path`의 모든 열은 길이 K가 같고 1~200입니다(`E-DOMAIN`).
- 견인력도 받는 종속면은 거절합니다.

`simcase.solve_contact2d(document, mesh, region_materials)`는 `simcase.thermal_regions.build_region_mesh`가 돌려주는
영역 메시에서 풉니다. 필드는 `run`과 비트 단위로 같습니다.
`simcase.contact2d_mesh(document)`는 `run`이 거치는 메시 단계(영역 메시, 그 재료, 최소 삼각형 각, 메시 시간, 넘김의
알림)이고, `simcase.solve_contact2d_meshed(document, meshed)`는 그 위에서 풉니다. 필드, 진단, 요약은 시간 기록을 빼고
`run`과 같습니다. 호출하는 쪽(Studio의 2D 화면)은 둘 사이에서 메시의 한계를 봅니다.

## 몸체와 면

- **몸체.** 메시의 절점 연결 부분이 가장 작은 절점 순서로 엔진의 몸체가 됩니다. 두 몸체는 빈 영역(void) 특징으로
  떨어뜨립니다(정합 메시는 맞닿은 영역의 절점을 공유하므로 맞닿은 영역은 한 몸체). 몸체마다 자기 영역과 경계 태그를 가진
  galerkin `Mesh`가 되고, 결과는 문서 메시의 절점과 삼각형으로 되돌립니다. 몸체는 저마다 자기 지정 변위로 강체 운동이
  막혀야 합니다. 접촉으로만 잡힌 몸체는 풀이 전에 그 영역을 밝혀 거절합니다. 그런 몸체는 지정 변위(예: 윗면)로 하중을
  줍니다.
- **접촉면.** 종속면과 주면은 정확히 한 몸체의 외부 모서리를 고르고("… lies on 2 separate bodies"), 둘은 서로 다른
  몸체여야 하며("… self contact is not supported"), 접촉면은 견인력과 모서리를 나누지 않습니다. 종속면(또는
  주면)이 모서리를 나누고 상대가 같은(같은 주 몸체, 또는 둘 다 강체면) 두 쌍은 거절합니다("… give each contact
  surface once"). 둘째 쌍이 첫째 쌍의 짝짓기를 바꾸기 때문입니다. 한 면에 강체면 둘(예: 롤러 둘)을 두려면
  `geometry.boundary_tags`로 롤러마다 그 면의 이름 붙은 조각을 하나씩 만들고 쌍마다 제 조각을 주십시오. 거절 문장이 이를
  알려 줍니다. 면은
  `contact:<pair>:slave`, `contact:<pair>:master` 태그로 엔진에 갑니다.
- **강체 직선.** 종속면에 수직인 직선(종속면이 그 직선을 따라 길이가 없음)은 `E-DOMAIN`으로 거절합니다
  ("… the line is perpendicular to the slave …"). 직선을 따른 꺾은선: 종속면을 직선에 투영한 범위를 하중 경로의 평행 이동과 종속 몸체의 지정 변위만큼
  넓히고 양쪽에 요소 크기 둘을 더하며, 끝에 요소 크기 둘 길이의 짧은 선분을 둡니다.
- **강체 원기둥.** 종속면은 곧은 경계 하나여야 하고 중심은 종속면이 바라보는 쪽에 있어야 합니다. 원은 종속면 법선
  둘레 ±60°의 꺾은선이며 간격은 `element_size / 4` 이하입니다. Hertz 예제에서 절점 3,353개, 미끄러짐 예제에서
  6,704개입니다.
- **처음 관입 없음.** 메시 크기의 10⁻⁹보다 더 강체 면 뒤에 있는 종속 절점은 `E-DOMAIN`으로 거절합니다: "the rigid
  surface starts … m inside the slave; place it on or outside the slave's surface and move it by its translation".
  접촉은 틈이 있거나 맞닿은 채로 시작할 수 있습니다.
- **강체 면의 끝.** 어느 단계에서든 능동 종속 절점이 강체 직선의 꺾은선 끝을 넘어서거나, 강체 원통 호의 첫 면이나
  마지막 면과 짝지어지면
  `E-DOMAIN`으로 거절합니다: "contact.<pair>: the contact reaches the end of the rigid surface at step k (slave node
  n); …". 작은 미끄러짐은 기준 종속면을 기준 꺾은선과, 대미끄러짐은 현재 종속면을 이동한 꺾은선과 짝짓습니다. 어느
  단계에서 주면이 없는 종속 절점은 쌍과 단계마다 `unpaired_slave_nodes`로 셉니다. 그 절점에는 승수가 없습니다.

## 실행과 하중 경로

풀이 전에: 크기 한계(변위 미지수 50,000개, `E-MESH-COUNT`, 3D와 같음), 지정 변위, 강체 운동 규칙, 위의 접촉면과 강체
면. 그다음 몸체마다 `ElasticBody2D` 하나(영역별 E와 ν, 정렬한 지정 변위, 그 모서리의 견인력과 체적력, 각각 단계의
하중 계수를 곱함), 쌍마다 `ContactPair2D` 하나, 그리고 마찰 없는 작은 미끄러짐이 아니면 `load_path` 행마다
`ContactLoadStep2D` 하나. 강체 면은 그 행의 평행 이동, 또는 `displacement`에 그 행의 하중 계수를 곱한 값으로
`RigidSurface2D(polyline, prescribed_displacement)`가 됩니다. 문서 실행과, 종류가 만든 입력으로 직접 부른 결과는
바이트 단위로 같습니다.

```json
"load_path": {"load_factor": {"values": [0.25, 0.5, 1, 0.5]}}
"load_path": {"translation": {"top": [["0 mm", "-0.01 mm"], ["0.1 mm", "-0.01 mm"], ["0.2 mm", "-0.01 mm"]]}}
```

첫 경로는 세 단계로 누르고 절반까지 풉니다. 둘째 경로는 강체 면을 0.01 mm 누르고 그 깊이에서 미끄러뜨립니다. 이것은
하중 계수로 쓸 수 없습니다. 경로가 없으면 문서는 계수 1의 단계 하나입니다.

풀이의 거절은 엔진의 이유를 그대로 둡니다: galerkin의 `ContactConvergenceError`는 `physics.<name>.contact`에서
`E-DOMAIN`("the active set …", 대미끄러짐이면 "the contact geometry … does not settle at step k (…)"), `ValueError`
(예: 쌍과 그 거울 쌍, 종속면과 주면을 바꾼 것의 중복 구속)는 같은 곳에서 "the contact solve failed: <엔진의 문장>"으로 `E-CONTRACT`, 유한하지
않은 결과는 `E-DOMAIN`입니다. 쌍 하나의 거절(slave 뒤에 있는 master)은 `physics.<name>.contact.<pair>`에서 그 쌍의
이름을 밝히고, 중복 구속 거절은 문서의 쌍들을 밝힙니다. 지정 변위가 구속 방향을 막은 종속 절점은 수렴한 집합에서
활성일 때만 중복 구속 거절을 냅니다. 열린 채 끝나는 붙잡힌 절점(예: Hertz 반 모형의 y 고정 모서리)은 풉니다.

실행의 경고(`W-CONTACT-LARGE-SLIDING`, `W-CONTACT-NO-PAIRED`, `W-CONTACT-CIRCLE-SIDES`)는 문서의 진단이기도 합니다.
`openphysics run --strict`는 `physics.<name>.accept`가 그 코드를 이유와 함께 밝히지 않으면 종료 코드 3을 냅니다
(`"accept": {"W-CONTACT-NO-PAIRED": "the pair is a placeholder"}`).

대미끄러짐에 마찰이 있으면 첫 단계의 미끄럼은 기준 형상에서 잽니다(엔진의 정의): 면이 닿기 전의 접선 이동도 미끄럼으로
셉니다. 미끄러짐 예제처럼 접선 이동이 없는 첫 행(누른 다음 미끄러뜨림)을 줍니다.

## 미끄러짐과 마찰

**작은 미끄러짐**은 기준 형상에서 면을 한 번 짝짓고 법선 틈을 선형화합니다. 강체 면의 접선 평행 이동은 접촉을 옮기지
않습니다. 숫자로: 작은 미끄러짐 풀이 뒤 능동 종속 절점 j마다 t_j = |(u_j − u_m(j)) · τ_j|는 짝지은 주면 점에 대한 접선
상대 이동(강체 주면의 평행 이동은 주면의 이동으로 셈), ℓ_j는 그 주면 모서리의 길이(꺾은선 선분 또는 탄성 주면의 경계
모서리)입니다. 요약은 쌍마다 max t_j/ℓ_j를 `maximum_tangential_motion_over_master_edge`로 보고합니다. 1을 넘으면 요약에
경고 `W-CONTACT-LARGE-SLIDING`이 붙습니다: "contact.<pair>: slave node n moved tangentially by t m (more than the master
edge length ℓ m) at step k; small sliding pairs the surfaces once, in the reference configuration; use sliding:
\"large\"". Hertz 예제의 비는 0.088이고, 원기둥을 꺾은선 간격의 절반만큼 옆으로 옮기면 약 0.5로 경고가 없으며, 두
간격이면 약 2로 경고가 붙습니다.

어느 단계에서도 주면과 짝지어진 종속 절점이 없는 쌍(종속면을 마주 보지 않거나 겹치지 않는 주면)은 힘을 전하지 않습니다.
요약에 그 쌍의 경고 `W-CONTACT-NO-PAIRED`가 붙습니다: "contact.<pair>: no slave node is paired with the master at
any step, so the pair carries no force; check that the master faces the slave and overlaps it".

둥근 물체는 다각형으로 메시를 만듭니다. 원은 `mesh.element_size`에서 변의 수를 얻거나, 원에 대한 `mesh.controls` 항목의
`circle_segment_count`로 정확히 그만큼의 변을 얻습니다(`{"select": "disk", "circle_segment_count": 1024}`). 접촉압은
곧은 면을 따릅니다. 강체 직선에 0.05 mm 눌린 강철 반원판(R 4 mm)에서 최고 압력은 변 32개일 때 1024개일 때의 3.3배,
128개일 때 1.37배입니다. 마지막 단계의 접촉 구역에 굽은 종속면의 꺾인 점이 있고 그곳에서 곧게 이어진 모서리가 접촉
폭의 4분의 1보다 길면, 요약에 `W-CONTACT-CIRCLE-SIDES`가 붙습니다: "contact.<pair>: the curved slave is drawn with
straight facets up to L m long, r of the contact width w m; …; give the circle more sides (mesh.controls
circle_segment_count)". 평평한 종속면에는 경고가 없고, 탄성 주면은 검사하지 않습니다.

**접촉 영역.** 하중이 두 면을 종속 절점 사이에서 서로 눌러 넣는데 어느 단계에서도 쌍의 접촉력이 0이면 실행을 거부합니다:
`physics.<name>.contact.<pair>`에서 겹침을 적은 `E-DOMAIN`. 그 밖에 힘 없이 겹치거나 접촉을 일부만 찾거나 두 면이 마주 보지 않으면 경고 `W-CONTACT-MISSED`를, 접촉 영역에 요소가 모자라면
`W-CONTACT-COARSE`나 `W-CONTACT-PRESSURE`를 냅니다. 두 접촉 경계의 요소 크기를 함께 줄이십시오([한계](../galerkin/contact2d.md#한계)).

요약의 단계마다 있는 `elements_to_edge`는 접촉 영역의 가운데에서 가장자리까지 든 요소 수입니다. 3개보다 적으면 `W-CONTACT-COARSE`가
힘도 틀릴 수 있다고 알립니다(강체 원통으로 누를 때 1개에서 25 %, 2개에서 5 %까지). 3~6개면 `W-CONTACT-PRESSURE`가 최대 압력만 메시에
달려 있다고 알립니다(4개 아래에서 맞는 값의 1.4배까지). 최대 압력이 그 절점 둘레의 평균보다 12 % 넘게 높을 때도 이 코드를 냅니다.
이웃한 절점의 압력이 번갈아 높고 낮은 것으로, 푸아송 비가 0.5에 가까우면 잔 메시에서도 생깁니다. 표면 아래로
접촉 폭의 절반 깊이까지 요소가 2층이 안 될 때도 이 코드를, 1층이 안 되면 `W-CONTACT-COARSE`를 냅니다([자세히](mechanics_contact3d.md#접촉-영역의-요소-수)). 힘만 쓴다면 `accept`하십시오.

**접촉 뒤의 물체.** 삼각형이 선형이라, 적은 요소로 굽는 물체나 거의 비압축성인 물체는 지나치게 뻣뻣하고 접촉력이 너무 크게 나옵니다. 끝을 누른
외팔보는 두께에 요소가 하나이면 2.4배, ν가 0.5에 가까운 얇은 블록은 7배까지 나왔습니다. 이때 `mesh.element_size` 경로에서 `W-P1-LOCKING`이 나며,
응력이 가장 큰 단계에서 물체마다 자기 응력으로 판단합니다([추정과 한계](../galerkin/stress_recovery.md#문서에서)). 여기에는 2차 요소가 없으니
`element_size`를 줄여 굽는 벽에 요소를 8개 이상 두십시오. 무작위 보와 얇은 블록 139개에서 힘이 10 % 넘게 틀린 48개를 모두, 5 % 넘게 틀린
60개 가운데 57개를 알렸습니다. 2 % 안으로 맞은 60개 가운데 4개도 알렸는데, 굽힘은 10~19 % 뻣뻣했으나 원통의 가장 낮은 점이 두 절점 사이에 있어
두 오차가 상쇄된 경우였습니다.

Hertz 예제에서 대미끄러짐은 작은 미끄러짐과 변위가 4.1 × 10⁻³ 다릅니다(a/R = 0.02). 문제를 10배, 100배 줄이면
(R → R/σ, 깊이 × σ) 차이가 4.1 × 10⁻⁴, 4.1 × 10⁻⁵로 줄고 능동 집합은 같습니다.

**대미끄러짐**은 고정점 반복으로 현재 형상에서 짝짓기를 계산합니다(요약의 단계별 `geometry_iterations`,
`geometry_change`). 면이 주면 모서리보다 더 미끄러질 때 씁니다.

**마찰.** 물리 항목이나 어느 쌍에든 `friction_coefficient`가 있으면 마찰 풀이입니다. 계수가 없는 쌍은 항목의 것을,
항목에도 없으면 0을 씁니다. 행 하나가 하중 단계 하나이며, 미끄럼은 앞 단계의 수렴 상태에서 재므로 결과는 경로에
따릅니다. `multipliers: "dual"`은 엔진의 이중 승수 공간을 고릅니다.

미끄러짐 예제는 R = 100 mm 원기둥을 블록에 0.01 mm 누르고 19행에 걸쳐 2 mm(2a) 옮깁니다. 누른 뒤에는 모든 접촉
절점이 미끄러지고, 절점마다 자기 좌표계에서 |λ_T| = μλ_N(편차는 반올림 수준의 0)이며 Q/P − μ는 −5.3 × 10⁻⁴입니다.
`element_size` a/8에서 압력 중심의 축 기준 어긋남은 −0.052a~−0.055a로, 정확한 −(8/3)γa = −0.0726a보다 약 25~28 %
작습니다: a/8의 P1 삼각형은 이동을 일부만 분해하고, 현재 형상 기하의 a/R 항(약 −0.92·(a/R)·a)이 더해집니다. 한
스레드에서 약 70초 걸립니다.

## 결과

`mechanics.contact2d-result-v1`, 배치 `contact2d-p1-regions-v1`(풀이 한 번); `mechanics.contact2d-path-result-v1`, 배치
`contact2d-path-p1-regions-v1`(하중 경로, K단계).

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 경로 형식만 |
| `node_coordinates`, `triangles`, `triangle_regions` | (N, 2), (T, 3), (T,) | m | 문서 메시 |
| `displacement` | (N, 2) 또는 (K, N, 2) | m | 경로면 단계마다(시간 축 `load_factor`) |
| `strain`, `stress`, `von_mises_stress` | (T, 3), (T, 3), (T,) | 1, Pa | 삼각형마다, 마지막 단계 |
| `applied_force_per_depth` | (N, 2) | N/m | 마지막 단계 |
| `reaction_force_per_depth`, `contact_force_per_depth` | (N, 2) 또는 (K, N, 2) | N/m | 절점마다 |
| `contact_node_ids`, `contact_pair_index` | (M,) | | 모든 쌍의 모든 종속 절점, 쌍 순서대로 |
| `contact_paired` | (M,) 또는 (K, M) | | 그 단계에 주면이 있으면 1 |
| `contact_state` | (M,) 또는 (K, M) | | 0 열림, 1 능동(마찰 없음); 0 열림, 1 고착, 2 미끄럼(마찰) |
| `contact_pressure`, `gap` | (M,) 또는 (K, M) | Pa, m | 절점 승수 λ_j(압축이 양)와 가중 틈; 짝이 없으면 0 |
| `tangential_traction`, `slip_increment`, `slip` | (K, M) | Pa, m, m | 마찰만: 종속 모서리 접선 방향 λ_T, 단계의 미끄럼과 그 합 |
| `prescribed_node_ids`, `prescribed_components` | (D,) | | 잡은 자유도 |

요약에는 `bodies`(몸체별 영역), `route`, `sliding`, `balance`(깊이당 가한 힘, 반력, 힘 불균형), 최대 변위,
`complementarity_residual`, `warnings`, 그리고 쌍마다 종속면과 주면, 그 몸체, 강체 꺾은선의 절점 수, 마찰 계수,
`maximum_tangential_motion_over_master_edge`(작은 미끄러짐)가 더해집니다. `steps`에는 단계마다 하중 계수와 평행 이동,
대미끄러짐이면 `geometry_iterations`와 `geometry_change`, 쌍마다 `force_per_depth`(종속면이 받는 접촉력, N/m),
`contact_width`, `maximum_contact_pressure`, `active_nodes`, `unpaired_slave_nodes`, 마찰이면 `stick_nodes`,
`slip_nodes`가 있습니다. 형상 `depth`가 있으면 쌍별 `force`와 balance의 `applied_force`, `reaction_force`,
`force_imbalance`(N)는 깊이당 값에 깊이를 곱한 값입니다. 결과는 `summary.json`, `fields.npz`, `model.json`, `log.txt`로
저장합니다.

Hertz 예제: 절점 8,353개, 삼각형 16,384개, 능동 절점 15개, 접촉력 16,375 N/m, 한 스레드에서 약 2초.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

기준은 구현 전에 등록했습니다(2026-12-22). 테스트: `tests/simcase/test_mechanics_contact2d.py`(테스트 59개, 한
스레드에서 약 4.5분; L5는 slow 표시).

| | 확인 | 기준 | 측정 |
|---|---|---|---|
| I1 | 네 경로 각각을 종류가 만든 입력으로 엔진을 직접 부른 결과와 비교 | 모든 배열의 SHA-256이 같음 | 같음(4/4) |
| I1b | Hertz 예제와 탄성 몸체 둘을, 테스트가 형상에서 만든 엔진 호출(절점 연결 몸체, 좌표로 고른 모서리, 재료 표)과 비교 | ≤ 1e-12 | Hertz: 변위 1.4e-15, 압력 3.0e-14; 몸체 둘: 4.3e-16(비트 동일 아님: 테스트가 모서리를 스스로 정렬) |
| I2 | Hertz 예제의 mm와 m | 상대 ≤ 1e-10 | 0(같은 메시, 같은 필드) |
| L1 | 한 행 하중 경로와 경로 없음(마찰, 대미끄러짐, 대미끄러짐 마찰) | 비트 동일 | 동일 |
| L2 | `translation` = `displacement` × `load_factor`와 `displacement` | 비트 동일 | 동일 |
| L3 | `load_factors`와 `load_path.load_factor` | 비트 동일 | 동일 |
| L4 | 마찰 계수 0과 마찰 없는 경로 | ≤ 1e-10(작은), 1e-9(대) | 작은: 1.5e-15(변위), 4.8e-14(압력); 대: 1.2e-15, 3.2e-14; 같은 능동 집합 |
| L5 | σ = 1, 0.1, 0.01로 줄인 Hertz 예제에서 대미끄러짐과 작은 미끄러짐: 같은 능동 집합; 차이가 십 배마다 5배 이상 줄어듦 | 적은 대로 | 모든 크기에서 능동 절점 15개; 변위 4.1e-3, 4.1e-4, 4.1e-5(십 배마다 10.0배); 압력 1.1e-2, 1.2e-3, 1.2e-4 |
| X1 | Hertz 선 접촉: 능동 절점 범위가 2a(P)의 3h 안, a(P) = √(4RP/(πE*)); 최대 압력이 √(PE*/(πR))의 5 % 안 | 3h; 5 % | 범위 2a(P) − 1.58h; 최대 +2.2 % |
| X2 (i) | 미끄러지는 원기둥, 옮긴 모든 행: 모든 접촉 절점이 미끄러짐; 절점 좌표계에서 \|λ_T\| = μλ_N | max λ_N의 1e-9 이하 | 19/19행 모두 미끄럼; 0.0 |
| X2 (ii) | 압력 중심 어긋남이 음수이고 −(8/3)γa의 50 % 안 | [−0.109a, −0.036a] | −0.0522a … −0.0546a |
| X2 (iii) | 미끄러짐 관계 a(P) = √(4RP/(πE*(1 − 4γ²)))에서 능동 절점 범위가 2a(P)의 3h 안 | 3h | 2a(P) − 1.57h … − 2.57h |
| X2 회귀 | Q/P − μ와 −(8/3)γa를 넘는 중심 초과분(회귀 값, 이 엔진으로 측정; 고정값은 이 구현의 첫 실행에서 사후에 정함) | −5.26e-4와 0.0193a의 10 % 안 | 평균 −5.26e-4, 0.0193a |
| X3 | 탄성 몸체 둘, 마찰 0.3, 하중 계수 [0.25, 0.5, 1, 0.5], 테스트가 만든 단계로 부른 `solve_frictional_contact_2d`와 비교 | 비트 동일 | 동일 |
| C | 한계 양쪽의 경고 | 비 ≤ 1: 없음; > 1: `W-CONTACT-LARGE-SLIDING` | Hertz 그대로 0.088, 없음; 원기둥을 간격 0.5, 2만큼: 0.59 없음, 2.09 경고; 탄성 주면을 모서리 0.5, 2개만큼: 0.50 없음, 2.00 경고 |
| D | 블록 모서리 너머에 둔 원기둥으로 모서리가 호의 끝에서 h/20 앞에 닿으면 거절, 3a 앞이면 실행; 10 mm 종속면에 6 mm 탄성 주면 | 거절 / 실행; 짝 없는 수 | h/20에서 거절(`E-DOMAIN`); 3a(능동 절점 1개)와 a에서 실행; 짝 없는 종속 절점 12개, 테스트가 센 수와 같음 |

**D는 등록한 문구대로는 충족하지 못했습니다.** 등록한 시험 "접촉이 호를 벗어나도록 원기둥을 옮기면 거절"은 만들 수
없습니다. 소미끄러짐은 접선 병진을 무시하고 대미끄러짐은 호가 원기둥과 함께 움직이므로, 옮겨서는 접촉이 호의 끝에 닿지 않습니다.
또 이 깊이에서 접촉 폭은 요소 하나보다 좁아, 블록 모서리 너머에 둔 원기둥도 R·sin 60° − a에서 실행됩니다. 그래서 시험은
원기둥을 옮기지 않고 놓습니다(post hoc): 모서리가 호의 끝에서 h/20 앞에 닿으면 거절, 3a와 a에서는 실행. 거절 자체는
충족하고, 등록한 방법으로 거기에 이르는 것은 충족하지 못했습니다.

| E | 깊이 2 mm인 성긴 Hertz 블록과 깊이 없음 | 필드 비트 동일; 합계 = 깊이당 × 0.002 정확히 | 충족 |
| R | 거절하는 모든 키와 계약 규칙의 문장과 코드; 메시 수준 거절; 엔진의 `ValueError`(한 면에 쌍 둘)와 `ContactConvergenceError`가 엔진의 이유를 유지 | 적은 대로 | 충족 |
| S | 저장과 되읽기; 두 예제에서 `simcase run`, `validate`, `explain`(고정 행: 23, 44), `fix` | 비트 동일 | 충족 |

X1과 X2의 기준은 구조 메시 탐침에서 고정했습니다. 예제는 영역 메시 생성기를 쓰므로 메시가 다릅니다(절점 8,353개 대
4,257개). 측정값은 탐침의 범위 안에 있습니다.

## 한계

문서가 만나는 엔진의 한계:

| 엔진 항목([galerkin contact2d](../galerkin/contact2d.md)) | 문서가 만나는 때 | 보이는 곳 |
|---|---|---|
| 대미끄러짐: 두 면의 접선 변형률 차이까지의 견인력 오차(엔진의 두 재료 패치에서 3.1e-4) | 재료가 다른 탄성 주면과 종속면의 대미끄러짐 | 여기; 실행마다 계산하지 않음 |
| 현재 형상 기하: 힘 어긋남 약 0.175·a/R(마찰 없음); 마찰이면 Q/P − μ ≈ −0.077·a/R, 중심 초과 약 −0.92·(a/R)·a | 대미끄러짐의 곡면 접촉 | 여기와 미끄러짐 예제; 요약의 단계별 접촉력이 Q/P를 바로 줌 |
| 기울어진 접촉에서 고정 축의 힘은 서로 정확히 μ배가 아님(끌린 블록에서 2.1e-6) | 들리거나 휜 접촉 모서리의 대미끄러짐 마찰 | 여기; 요약은 비가 아니라 힘 벡터를 보고 |
| 첫 단계의 미끄럼은 기준 형상에서 잼 | 첫 행이 옮기면서 틈을 닫는 대미끄러짐 마찰 | [실행과 하중 경로](#실행과-하중-경로), 해법과 함께 |
| 미끄럼 0으로 Coulomb 경계 위에 있는 절점은 상태를 유지(TIE_TOLERANCE 1e-10) | 같은 하중에서 미끄러진 뒤 멈춤 | 여기 |
| 미소 변형률, 큰 회전 없음 | 모든 대미끄러짐 문서 | 여기; 확인 없음 |
| 대미끄러짐 압력 차수가 a/32 메시에서 멈춤 | 곡면 대미끄러짐 접촉의 아주 고운 메시 | 여기 |

- 작은 미끄러짐: 짝짓기를 한 번 하므로 접선 평행 이동은 접촉을 옮기지 않습니다. 위 경고가 이동이 주면 모서리를 넘는
  때를 알립니다.
- 자기 접촉, 축대칭, P2, 동역학, 3D(`mechanics.contact3d`)는 없습니다. 접촉으로만 잡힌 몸체는 거절합니다.
- 강체 원기둥에는 곧은 종속 경계가 필요하고, 종속면 법선 둘레 ±60°를 덮습니다. 그 너머나 강체 직선의 끝 너머의 접촉은
  거절합니다.
- Hertz의 반평면은 문서가 아닙니다(아래를 잡은 유한 블록). 2D에서 주어진 깊이의 힘은 블록에 따르므로, 확인은 측정한
  힘에 대한 힘–반폭 관계 a(P)를 씁니다.
- `element_size` a/8에서 미끄러짐 예제의 압력 중심은 정확한 −(8/3)γa보다 약 25~28 % 작습니다.
- **독립 도구의 저장 값 없음.** 이 층은 수치를 더하지 않습니다: I1이 문서 실행을 엔진에 묶고, 엔진 페이지가 자기
  확인을 적습니다.
