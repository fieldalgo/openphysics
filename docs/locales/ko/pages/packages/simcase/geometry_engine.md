# 정확 2D 형상 엔진 (2단계)

[English](../../../../../packages/simcase/geometry_engine.md) | **한국어**

[문서 홈](../../index.md)

`simcase.geometry_engine`은 [형상 문서 계약](geometry_document.md)의 2단계입니다. [1단계 리더](geometry_reader.md)가
파싱한 `2d`·`axisymmetric` 구성 요소 하나를 받아 계약의 **영역 복합체**를 만듭니다: 영역 이름·재료·소유 피처를 가진 셀,
정확한 매개변수와 출처 이름(그 곡선을 포함하는 모든 피처 부분)과 양쪽 셀을 가진 `line`·`arc`·`circle` 곡선, 그리고
해석된 선택과 경계 태그입니다. 복합체가 기술하는 모든 것에서 평면 블록 경로의 shapely 불리언을 대체하며, shapely는 이제
시험 기준으로만 남습니다.

엔진은 표준 라이브러리만 가져옵니다. 근사는 없습니다. 정의 값은 정수 pm이고, 직선끼리의 교점은 유리수, 원과의
교점은 2차 무리수 `a + b*sqrt(D)`이며, 모든 판정(곡선 위 점의 순서, 꼭짓점 둘레 곡선의 순서, 경계의 방향, 광선이
경계를 건너는지)은 정수 산술로 합니다. 그래서 문서가 어떤 단위를 선언하든 접함은 접함으로 남고, 나노미터로 쓴
구성 요소와 미터로 쓴 구성 요소가 같은 복합체를 냅니다.

## 사용

```python
from simcase.geometry_document import parse
from simcase.geometry_engine import evaluate

model = parse(document)                   # 버전 1 형상 블록을 가진 문서
rc = evaluate(model, "xs")                # 구성 요소가 하나면 이름을 생략할 수 있음

rc.region_names()                         # 살아남은 영역을 피처 순서로, 마지막에 "background"
rc.cells                                  # Cell: index, region, material, feature, loops, area (pm^2)
rc.curves                                 # Curve: kind, 꼭짓점 a·b, params, provenance, left, right, tag
rc.selections                             # 이름 -> ("region" | "boundary", 셀 또는 곡선 번호의 frozenset)
rc.area_of_region("core")                 # pm^2
rc.euler()                                # (V, E, F, C): 항상 V - E + F == 1 + C

domain, namer, materials = rc.to_domain(size)   # meshine 넘기기, size는 µm
```

`python -m simcase geometry model.json [-c component]`는 버전 1 문서의 같은 복합체(셀, 출처·태그가 붙은 곡선, 선택)를
진단용으로 출력합니다. `Document.load`의 물리 검증 없이 형상 블록만 읽으므로 빈 공간·병합·`path`·다중 구성 요소
문서도 보여 줍니다. 저장 형식이 아닙니다. 실험적 Studio [형상 실험실](geometry_lab.md)이 같은 복합체를 그리고
파라미터를 바꿀 때마다 다시 평가합니다.

- `Cell`은 면 하나입니다. 나중 피처가 조각낸 영역이나 `region`으로 여러 피처를 합친 영역은 같은 `region`을 가진
  셀 여러 개로 나옵니다. `loops`는 바깥 루프와 구멍들을 `(곡선 번호, 정방향)` 쌍의 목록으로 둡니다.
  빈 공간 셀(`material: null`)은 `void == True`입니다. `region`으로 여러 피처를 합친 셀은 `feature_indices`에 그 피처를
  모두 적고, `feature`에는 가장 앞선 것을, `mesh_size`에는 가장 작은 값을 둡니다. `{"feature": id}`는 그 피처가 조각을
  소유하는 모든 셀을 고릅니다.
- `Curve`는 지지 직선이나 원 하나의 두 꼭짓점 사이 최대 조각입니다. `arc`는 `params["center"]`를 중심으로
  꼭짓점 `a`에서 `b`로 반시계 방향으로 가고 `params["r2"]`는 반지름 제곱입니다. `circle`은 아무것도 닿지 않는
  온전한 원을 두 꼭짓점에서 나눈 것입니다. `left`·`right`는 셀 번호이고 도메인 바깥은 `None`입니다.
- `tag`는 바깥이나 빈 공간 셀에 닿은 곡선의 메시 태그입니다: 도메인 변에서는 `left`, `right`, `bottom`, `top`
  (`xmin`이 0인 축대칭 구성 요소는 `axis`), 그 밖에는 `outer`, 또는 `boundary_tags`가 먼저 맞는 항목 순으로
  준 태그입니다.
- `vertices`는 pm 단위 `simcase.geometry_engine.Q2` 수의 `(x, y)` 쌍입니다. `float()`는 double을,
  `.approx(bits)`는 `2**-bits` 안의 유리수를 줍니다.
- `area`는 정확한 현(chord) 다각형 넓이에 활꼴 넓이를 부동소수점으로 더한 값이라, 활꼴 항의 double 반올림
  수준까지 정확합니다.

### 결정하는 것

- **나중 피처가 이김.** 면의 소유자는 그 면을 포함하는 피처 가운데 가장 나중 것입니다. 무한 면에서 출발해
  변을 건너며 그 변이 경계 짓는 피처의 포함 여부를 뒤집어 구하고, 표본점은 쓰지 않습니다.
- **`later_wins`**는 같은 영역의 두 면 사이 변을 지웁니다. 다만 나중 면적 피처가 덮지 않은 `segment`가 그 위에
  있으면 남깁니다. **`imprint`**는 도메인 안의 모든 변을 남기므로, 덮인 경계가 같은 영역의 두 셀 사이 곡선으로
  살아남습니다.
- **`segment`**는 면적 없는 곡선으로, 자기를 포함하는 영역에 새겨집니다. 나중 면적 피처는 자기가 덮는 부분(양쪽을
  나중 피처가 소유하는 부분, `imprint`에서도)을 지우고, 그런 피처의 경계 위 segment는 남습니다. 영역을 가로지르는
  segment는 영역을 두 셀로 나눕니다.
- **출처**는 기하적입니다. 곡선은 자기를 포함하는 원래 곡선을 가진 모든 피처 부분과 도메인 변의 이름을 가지며,
  그 피처가 이웃 셀을 소유하는지와 무관합니다.
- **선택과 `boundary_tags`**는 계약의 [선택자 규칙](geometry_document.md#선택자-규칙동결)대로 해석합니다.
  아무것도 고르지 않는 이름 있는 선택은 `optional`이 아니면 거부합니다. 아무것도 고르지 않는
  `mesh.controls` 선택자도 마찬가지입니다(예: 부분이 `.left`, `.right`, `.bottom`, `.top`인 rect의
  `"pin.boundary"`). 영역 종류와 `em.modes2d`가 검증에서 `mesh.controls[i].select`의
  `E-SELECTION-UNKNOWN`으로 거부하며, `optional` 선택을 가리키면 통과합니다. 전에는 이런 제어를
  받아들이고 아무것도 조정하지 않았습니다(`em.modes2d`는 어느 선택자도 아닌 이름이나 경계에 준 크기를
  메싱할 때에야 경로 없이 거부했습니다).

### 거부하는 것

거부할 때는 피처 이름을 밝힙니다.

- `3d` 구성 요소. 엔진은 2D이고 3D는 5단계입니다.
- 경계가 자기와 교차하거나 닿거나, 점을 반복하거나, 한 조각을 따라 자기와 겹치는 `path`.
- `to`가 원호의 원 위에 정확히 있지 않은 `path`의 원호 세그먼트(pm 단위로 `|to - center|^2 != r^2`). 계약은
  끝점이 유도점이어도 된다고 하지만, 이 엔진은 격자점에서 시작하고 끝나는 원호만 받습니다. 그래야 모든 지지
  직선이 유리수 계수를, 모든 원이 정수 반지름 제곱을 가집니다. 두 원호 사이에 직선 세그먼트를 두거나 `to`를
  원 위에 잡으십시오.
- 넘기기에서, 셀 하나 안에 놓인 `segment` 곡선. meshine은 영역 루프만 받습니다.

## meshine 넘기기

`to_domain(size, unit_pm=10**6)`은 `meshine.Domain`을 만듭니다.

- 좌표마다 pm에서 메셔 단위(기본 µm)로 **한 번만** 반올림합니다.
- 원호는 양쪽 셀이 같은 꼭짓점을 공유하는 다각선이 됩니다. 꼭짓점 수는 온전한 원이 평면 블록 규칙
  `max(16, int(2πr / (size / 2)))`로 받을 수에 각도 비율을 곱한 것입니다. 원호에 더 작은 크기 h가 걸리면(옆 셀의
  `element_size`, 거리 등급, `mesh.grading`) 그곳의 간격은 h / 2 이하입니다. meshine은 원호의 조각을 원 위가 아니라 가운데에서
  나누므로, 처음 간격보다 곱게 한 원호는 다각형으로 남아 그 모서리에서 응력이나 열유속이 곱게 할수록 커지기 때문입니다.
  20000개가 넘게 필요한 원호는 이름을 밝혀 거부합니다.
- 온전하든 잘렸든 이 규칙의 하한인 변 16개만 가진 원은 `mesh.element_size`의 `I-CIRCLE-SIDES`로 한 번 알리고, 변이 늘기
  시작하는 크기(0.74 r)를 적습니다. 그보다 큰 `mesh.element_size`는 반으로 줄여도 원이 그대로입니다. r = 1 mm 구멍의 최대
  응력은 요소를 2 mm에서 1 mm로 줄여도 1 % 움직이지만 14 % 낮습니다. 원에서 먼 곳의 장에는 영향이 작습니다.
- `circle` 곡선은 안쪽 셀과 둘러싼 셀의 구멍이 공유하는 `meshine.Circle` 객체 하나가 되어, 그 위의 메시 노드는
  정확한 원 위로 투영됩니다. 꼭짓점 수는 현의 sagitta가 가장 가까운 다른 곡선까지의 거리보다 작도록 필요하면
  평면 블록 규칙보다 올리고(현이 원 안 피처를 가로지르면 안 됨), 20000개를 넘어야 하는 원은 이름을 밝혀 거부합니다.
- 같은 영역의 셀들은 같은 이름의 별도 루프로 더해지고, meshine이 병합하며 공유 선분을 제약으로 유지합니다
  (`imprint` 조각이 이렇게 전달됩니다).
- 빈 공간 셀은 더하지 않으므로 그 경계는 바깥 경계가 되어 `boundary_tags`가 달리 말하지 않으면 `outer` 태그를
  받습니다.
- 반올림 뒤 다각선을 검사합니다. 두 꼭짓점이 한 점으로 반올림되거나, 길이 0 조각이 생기거나, 두 조각이
  교차하면 메시하지 않고 이름을 밝혀 거부합니다.

돌려주는 namer는 경계 선분의 중점을 가장 가까운 바깥 다각선 조각의 태그에 대응시킵니다.

`meshine.generate` 뒤에는 메시 변을 곡선별로 되읽을 수 있습니다.

```python
mesh = generate(domain, namer)
rc.curve_edges(mesh)                 # {곡선 번호: 그 곡선 위 (E, 2) 노드 쌍}
rc.provenance_edges(mesh)            # {"core.top": (E, 2), "domain.left": ..., ...}
rc.selection_edges(mesh, "wall")     # 경계 선택의 변
```

변의 두 노드가 곡선 다각선의 한 조각 위(또는 원 위)에 메시 대각선의 `1e-9`(meshine의 병합 허용오차) 안으로
놓이고 그 위에서 연속이면 그 곡선의 변입니다. 복합체의 마지막 `to_domain`에서 나오지 않은 메시(넘기기 꼭짓점에
노드가 없음)는 거부합니다. 메셔에서 되읽는 것은 없으므로, meshine이 유지하되 경계면으로
보고하지 않는 `imprint` 조각의 내부 제약도 찾습니다. 이것이 계약의 `provenance_edges` 필드입니다. 버전 1 문서라면
`build_mesh`와 영역 열 메시 생성기가 돌려주는 galerkin `Mesh`에 실립니다(`mesh.provenance_edges`, 노드 쌍이라
단위와 무관). 평면 블록 문서의 메시는 `None`을 가집니다. galerkin은 아직 이 필드를 읽지 않습니다.

버전 1 형상 블록을 가진 문서는 이 경로로 메시됩니다. `Document.from_dict`가 파싱한 모델(`doc.geometry_model`,
정수 pm, 단위 없음)을 들고, 2D 영역 구성 요소라면 **블록 자체를 `doc.data`에 그대로 둡니다**. 검증기·요약·결과
파일은 접근자 `doc.domain`·`doc.background`·`doc.regions()`(선언된 영역마다 한 항목, 병합 피처는 가장 작은
`mesh_size`로 한 항목, 빈 공간은 `material` None)로 읽고, 메셔가 받는 µm 프레임은 블록을 다시 읽지 않고 모델을 옮기며,
`build_domain`은 복합체를 한 번 평가해(`doc.complex()`) 위처럼 meshine에 넘깁니다(평면 블록 경로의 sliver 규칙: 도메인 넓이의
`1e-12` 미만 조각은 빼고 `doc.notes`에 기록). 메시 한도 경로(`check_mesh_limits`, `max_input_vertices`를 준 실행)도
같은 엔진 경로로 같은 루프 꼭짓점을 셉니다. 그래서 `imprint`·`segment`·빈 공간·병합 영역·`path` 문서가 읽히고
실행됩니다. 균질 사각형 구성 요소와 상자만 있는 3D 구성 요소는 지금처럼 그 종류가 읽는 평면 블록으로 손실 없이
컴파일됩니다(`to_flat`).

러너가 이름을 밝혀 거부하는 것: 도파관 러너는 도메인 네 변의 바깥 변만 받으므로 변 이름을 바꾸는 `boundary_tags`,
빈 공간 영역, sliver 틈은 솔버 전에 거부됩니다. 영역 열은 빈 공간 피처를 구멍으로 받고(경계는 이름 없으면 단열)
`boundary_tags`·`outer`·외부 선택을 경계 데이터의 이름으로 받습니다([이름 붙은 경계](thermal_regions2d.md#이름-붙은-경계)).
셀 안에서 끝나는 `segment`는 읽을 때 거부됩니다(meshine은 영역 루프만 받음). 축대칭 구성 요소는
정상 영역 열만 받습니다([축대칭 문서](thermal_regions2d.md#축대칭-문서)); 도파관·과도 러너와 Studio는 이름 밝혀
거부합니다. 영역 열은 도메인이 잘라내거나 sliver인 피처를 거부합니다(나중 피처가 덮은
피처는 평면 블록 도형처럼 허용). 원호는 전역 mesh.size에서 나온 평면 블록 원 꼭짓점 규칙 `max(16, 2πr / (mesh.size / 2))`로
메셔에 가므로 거친 `mesh.size`는 거친 원호를 줍니다(아래 `mesh.controls` 항목이나 `mesh.grading`, 영역의 크기가 더 고운 것을 요구하지 않는 한).
평면 블록은 전처럼 shapely 경로로 메시됩니다. 루프가 shapely 경로와 다른 꼭짓점 순서로 meshine에 닿으므로,
평면 블록 문서의 버전 1 사본은 다른 세밀화 메시를 내고 결과는 계약의 내부 격자 절이 말하듯 이산화 수준에서
일치합니다(영역 열 예제: 595 대 597 노드, 최고·평균 온도가 온도 상승의 6e-4·4e-4 안; 도파관 예제: 유효 굴절률
2e-6~1.6e-4 안).

영역의 가는 조각을 메시에서 빼면 `W-PIECE-DROPPED`, 도형 하나를 통째로 빼면 `W-SHAPE-DROPPED`로 알립니다.

### `mesh.controls`

계약의 선택적 `mesh.controls` 목록은 2D 영역 구성 요소를 가진 버전 1 문서에서 읽습니다(평면 블록은 선택이 없으므로
함께 쓰면 거부). 각 항목은 `{"select": <대상>, <제어 하나>}`이며 뒤 항목이 이깁니다. 키는 [형식 0.3](document_format.md)의
키이고 길이는 물리량 문자열입니다.

- `select`는 선언된 선택 이름이거나, 영역 선택자(영역 이름, 피처 id, `{"feature": ..}`, `{"material": ..}`)이거나,
  그것도 아니면 경계 선택자(태그, `core.boundary` 같은 출처 이름, `{"of": ..}`, `{"between": ..}`)입니다. 어느 것도
  아닌 이름은 읽을 때 `mesh.controls[i].select`의 `E-SELECTION-UNKNOWN`으로 거부되고, 메시지는 문서에 쓴 그대로의
  선택자를 한 번 적습니다: `mesh.controls[i].select: select "<name>": '<name>' is not a selection, a region or a
  feature id`.
- `circle_segment_count: n`(정수, 8 이상)은 선택된 곡선이 놓인 원, 또는 선택된 셀을 둘러싸는 원마다 평면 블록
  규칙 대신 꼭짓점 수를 정합니다. 잘린 원의 원호는 `n`의 제 몫을 가집니다. `n`에서 현이 이웃 곡선을 가로지르는
  온전한 원은 여유에 필요한 수로 올리고, 러너에 준 문서의 진단에 `mesh.controls`의 `I-MESH-CONTROL-RAISED`로
  보고합니다(`build_mesh`, 영역 열·과도 영역 실행). 원호는 이것과 그 위에 걸리는 크기가 주는 간격 가운데 고운 쪽을 씁니다.
- `element_size: "h"`(양의 길이)는 선택된 셀의 메시 크기를 피처의 `element_size`보다 우선해 정합니다. 빈 영역에는
  삼각형이 없으므로 빈 영역에 준 크기나 빈 피처 자신의 `element_size`는 그 가장자리에 걸립니다. 옆에 그 크기의 영역이 있을 때처럼
  가장자리를 h / 2 이하의 간격으로 나눕니다. 메시하는 영역과 닿지 않는 빈 영역의 제어는 이름을 밝혀 거부합니다. 경계 선택의
  크기는 아직 구현되지 않아 이름 밝혀 거부되고, 계약의 `z_divisions`도 그렇습니다.
  메시하는 영역과 닿지 않는 빈 피처 자신의 `element_size`는 받지만 효과가 없고, 경고 `W-MESH-INPUT-UNUSED`를 냅니다.
- `near: "h0", far: "h1", refinement_distance: "d"`(양의 길이 셋, 함께)는 계약의 거리 등급입니다. 메시 크기는 선택
  위에서 `h0`이고 선택에서의 거리에 따라 선형으로 커져 `d`부터는 `h1`입니다. 거리는 경계 선택이면 그 곡선(폴리라인과
  참 원)까지, 영역 선택이면 그 셀까지이며 셀 안은 0입니다. 여러 등급과 `mesh.grading`은 최솟값으로 합쳐지고 meshine은
  셀의 크기와도 최솟값을 씁니다. 두 러너 모두 적용합니다(`runner.build_mesh`, 영역 열 메시 빌더, 메시 한도 경로).

`rc.to_domain(size, controls=[...])`는 같은 항목을 엔진 이름(`size`, `near`, `far`, `distance`, `circle_segments`)과
pm 길이로 받고(`Document.controls_pm()`), `rc.size_function(controls, unit_pm)`은 넘기기 뒤 메셔 단위의 등급 크기 함수(µm
프레임은 `geometry.size_function(frame)`), `rc.select(expr)`는 대상을 `("region", 셀)`이나 `("boundary", 곡선)`으로 풉니다.

실행은 문서의 µm 프레임(`views.MicrometreFrame`, 내부용)을 메시합니다. `views.region_mesh`와
`modes_document.kernel_document`가 문서의 정확한 값으로 만듭니다. 평면 도형 수는 그 pm 개수를 µm로 옮긴
`float(Fraction(k, 10**6))`이고, 요소 크기와 제어 길이는 `float(정확한 미터 값 * 10**6)`입니다. 버전 1 블록은 정확한
모델을 그대로 두고 엔진이 그것을 µm로 읽습니다(엔진은 단위와 무관해 블록을 다시 읽지 않음).
`geometry.build_domain`과 `geometry.size_function`은 프레임만 받습니다. 프레임은 그것과 함께 만드는 영역 뷰
(`thermal_regions.handoff_03`)처럼 쓰이지 않으며 `to_dict()`가 거부합니다. 결과는 원본 문서를 기록합니다.

## 설계 속도 (4단계)

`simcase.geometry_velocity`는 계약의 [4단계 보완](geometry_document.md#파라미터-스윕-미분동결)(2026-11-08)을
구현합니다. 2D·축대칭 구성 요소의 독립 길이 파라미터 p 하나에 대해 V = ∂x/∂p를 줍니다. 표준 라이브러리만
가져오고, 메시에는 NumPy를 씁니다. 다른 것은 바뀌지 않습니다. 미분을 요청하든 않든 `parse`·`evaluate`·`to_domain`
결과는 같습니다.

```python
from simcase.geometry_velocity import design_velocity, TopologyChange

dv = design_velocity(document, "w")      # 문서 dict; 구성 요소가 여럿이면 component=
dv.defining["geometry.components.xs.features[0].w"]   # Fraction(1)
dv.vertices[v]                           # (Vx, Vy), Q2로 정확
dv.curves[i]                             # CurveMotion: va, vb(양 끝); 원호·원은 vc, dr
dv.area_derivative("core")               # d(넓이)/dp, pm
dv.perimeter_derivative("core")          # 무차원
dv.complex                               # p에서의 RegionComplex, evaluate() 결과와 같음

domain, namer, _ = dv.complex.to_domain(size)
nv = dv.node_velocity(generate(domain, namer))
nv.values, nv.curve, nv.vertex           # (N, 2) 곡선 위 노드의 V; 놓인 곡선과 꼭짓점, 아니면 -1
```

**V란.** x와 p가 모두 정확한 pm 수이므로(구성 요소는 숫자를 자기 `length_unit`으로 읽고 길이 파라미터는 단위를
붙임) V는 무차원이며 단위에 따라 달라지지 않습니다. 반올림된 형상에서, 반올림하지 않은 식으로
구합니다.
- **길이 필드.** p를 이중수로 넣고 식을 한 번 더 평가합니다.
- **꼭짓점.** V는 그 점을 지나는 모든 곡선과 정의점의 정확한 일차 조건을 꼭짓점의 체에서 풉니다. 체는
  유리수이거나, 원 위라면 a + b√D입니다.
- **온전한 원의 분할점.** 반지름 방향으로 움직입니다.
- **곡선 위 점.** 직선에서는 양 끝 속도를 선형 보간한 속도로 움직입니다. 원호에서는 vc + dr·n에, 양 끝의 접선
  성분을 각도로 보간한 값을 더해 움직입니다. 법선 성분은 형상이 정하고, 접선 성분은 약속입니다.

**노드 속도.** `node_velocity(mesh)`는 곡선의 메시 변을 `provenance_edges`와 같은 방식으로 읽습니다(외부 경계,
계면, 내부 제약). 다음을 돌려줍니다.
- 곡선 위 각 노드의 V;
- 각 노드가 놓인 곡선과 꼭짓점;
- 내부 노드는 0. 내부 노드는 galerkin이 움직입니다(`galerkin.shape.extend_velocity`).

**거부.** `TopologyChange`는 `GeometryError`의 하위입니다. `features`에 관련 피처 id(도메인
변은 `domain`)를 담고, 메시지에 피처와 위치를 밝힙니다. 다음 경우에 일어납니다.
- 한 꼭짓점의 조건이 서로 어긋날 때. 예: 닿음이 벌어짐, 겹침이 시작됨, 한 점에서 만나던 세 곡선이 갈라짐;
- 조건이 한 방향만 정할 때(접선 접촉);
- p ± δ의 정확한 평가가 조합 서명에서 다를 때. δ = 2⁻²⁰ pm / 2^⌈log₂ max |V|⌉(`dv.delta_pm`)입니다.

`exact_complex(document, p, offset)`는 변화량을 반올림하지 않고 형상을 평가합니다.
offset에는 `"1 nm"`처럼 단위가 붙은 길이나 피코미터 단위의 수를 넣습니다.
float는 이진 표현의 정확한 값을 유지합니다. 불리언과 지원하지 않는 형식에는
`offset`에서 `E-VALUE-FORM`을 냅니다. 유한하지 않은 수, 수량 판독기의 수치 범위를
벗어난 Decimal, 형상 계산 중 오버플로를 일으키는 변화량에는 같은 위치에서
`E-DOMAIN`을 냅니다.

다음도 이름을 밝혀 거부합니다.
- 없는·ratio·유도 파라미터;
- `3d` 구성 요소;
- 시작·중심·끝이 움직이는 `path` 원호(고정된 원호는 받음).

**확인**(`tests/simcase/test_geometry_design_velocity.py`, 사전 등록 D1–D8, 2026-11-08):

| 검사 | 기준 | 결과 |
|---|---|---|
| 닫힌 식 | 사각형 dA/dw = h, dP/dw = 2; 원 dA/dr = 2πr, dP/dr = 2π, 1e-12 이내; 모서리 V 정확 | 통과 |
| 유도점 | 직선–직선 V 정확; 직선–원 dx/dr = ±r/√(r² − 1), 1e-12 이내 | 통과 |
| 정확 산술 유한차분 | 선형 의존은 정확; y = 8/a는 관측 차수 ≥ 1.9, 최소 스텝에서 ≤ 1e-9 | 차수 2.000; 2⁻¹⁶ µm에서 3.6e-12 |
| 반올림 문서 유한차분 | 잘린 원의 넓이, h = 1 µm부터 1 nm, 최선 1e-6 이내 | 1 nm에서 4.3e-10(0.1 nm에서 2.2e-12; 1 pm에서 반올림 바닥이 보임) |
| 위상 | 맞닿은 사각형, 도메인 변을 떠나는 모서리, 접하는 원, 모서리를 지나는 segment, 움직이는 닫힌 path 시작점: 피처를 밝혀 거부; 식으로 묶인 닿음은 거부하지 않음 | 통과 |
| 출력 무변경 | `parse`·`evaluate` 그대로; 미분 전후 복합체가 같음 | 통과 |
| 노드 속도 | 원 노드 V·n = dr/dp 1e-12 이내, 접선 0; 꼭짓점 노드 = 꼭짓점 V | 통과 |

### 문서의 형상 미분

`simcase.shape_derivative.shape_problem(document, parameter)`는 문서와 그 길이 파라미터 하나의 이름을 받아, 기울기에 필요한
것을 모두 돌려줍니다.

```python
import jax
from simcase.shape_derivative import shape_problem

jax.config.update("jax_enable_x64", True)
problem = shape_problem(document, "a")              # Document 또는 그 dict
inner = problem.mesh.boundary["inner"]              # 문서의 selection
value, slope = problem.derivative(lambda r: r.reaction_heat_rate_per_depth[inner].sum())
# slope = d value / d a, a 1 m당; PyTorch는 backend="torch"
```

도우미가 하는 일은 넷입니다.
- `run`과 같이 문서를 메시합니다. 미터 단위의 같은 galerkin 메시, 같은 순서의 같은 노드, 같은 풀이 입력입니다.
- 메시한 복합체에서 읽은 `node_velocity`로 곡선 위 노드에 설계 속도를 줍니다.
- galerkin의 조화 `extend_velocity`로 내부 노드를 움직입니다.
- `solve(t)`는 문서의 galerkin 풀이를 `motion=MeshMotion(design_velocity=W, t=t)`로 돌립니다.

`problem.design_velocity`(W), `on_curve`, `arguments`(풀이기 키워드 인수), `admissible_interval`은 공개입니다. t는 파라미터의
변화를 미터로 나타낸 값이므로, 문서가 파라미터를 어떤 단위로 쓰든 모든 미분은 파라미터 1 m당입니다. t가 `admissible_interval`
안이면 어떤 요소도 뒤집히지 않습니다. galerkin은 재메시하지 않습니다. 더 큰 스텝은 문서의 파라미터를 바꾸고 `shape_problem`을
다시 부르십시오.

다루는 범위는 버전 1 `2d` 성분의 재료 영역 위 다음 물리입니다(`problem.physics`가 종류를 밝히고, `solve(t)`는 그 풀이기의 결과를 돌려줍니다).

| 물리 | galerkin 풀이 |
|---|---|
| `thermal.steady2d` | `thermal.solve_steady_heat` |
| `thermal.transient2d` | `transient_heat.solve_transient_heat` |
| `electric.steady2d` | `electric.solve_steady_electric` |
| `mechanics.elasticity2d` | `elasticity.solve_elasticity` |
| `mechanics.thermoelastic2d` | `thermal_mechanical.solve_steady_thermoelasticity`: 움직이는 메시에서 열 단계를 다시 풀므로 온도가 형상과 함께 움직입니다 |
| `axisymmetric` 성분의 `thermal.steady2d`, `thermal.transient2d` | `run`처럼 `coordinate_system="axisymmetric"`을 준 같은 풀이기(2026-11-22). 대칭축 위 노드는 반지름 속도 0을 유지합니다. 반지름 성분을 그 노드들을 0으로 둔 채 다시 확장합니다. 축 위의 점을 축 밖으로 움직이는 설계는 거부합니다 |
| `em.modes2d`, vector formulation | runner의 vector 풀이(파장으로 나눈 메시에서 `galerkin.kernels.solve_modes`)와 그 모드 선택. `solve(t)`는 exp(−iωt) 기준의 `{"effective_index": ...}`를 돌려줍니다. 축퇴 모드의 미분은 galerkin처럼 NaN이고 `DegenerateModeWarning`이 납니다. `pml`이 있으면(2026-11-22) `run`처럼 움직인 메시의 수치로 모드를 고릅니다. 설계 속도는 층을 제자리에 둡니다. 인자가 1이 아닌 요소의 모든 노드에서 0이고, 바깥 면에서는 법선 성분이 0입니다 |

다음은 이름을 밝혀 거부합니다(`DocumentError`).
- flat 형상 블록;
- 다른 물리의 `axisymmetric` 성분;
- 다른 물리(예: Joule 가열);
- 모드에서: scalar formulation(simcase 자체 고유값 풀이기라 움직이는 메시 경로가 없음), bend(인자가 모든 노드에 달려 있음), PML 안이나 바깥 면을 가로질러 점을 움직이는 설계, sweep, 모드 추적;
- 내향 열유속·convection·traction이 있는 `mechanics.thermoelastic2d` 문서. 이 워크플로는 Dirichlet 온도, 열원, 단열, 처방 변위, 체적력만 받습니다;
- 두 역학 종류의 `gauge_pressure`. simcase는 이를 법선을 따르는 traction으로 적용하는데, motion은 일정한 traction만 받습니다;
- 설계 속도가 거부하는 파라미터(p에서의 위상 변화 포함).

검사(`tests/simcase/test_shape_problem.py`, C1–C6을 2026-11-21에 사전 등록, 같은 날 Linux, JAX 0.12.0.1, PyTorch 2.14.1에서 측정):

| 검사 | 기준 | 결과 |
|---|---|---|
| C1 환형 a < r < b, 안 반지름 | dQ/da → 2πkΔT/(a ln²(b/a)): 차수 ≥ 1.5, 가장 고운 메시 ≤ 1e-3 (JAX, PyTorch) | 0.8, 0.4, 0.2 µm에서 7.9e-3, 2.1e-3, 5.8e-4 (차수 1.9) |
| C2 두 재료 직렬 띠, 계면 위치 | Q와 dQ/dL1 1e-9 이내 (P1에서 정확) | ≤ 1.7e-14, ≤ 7.8e-14 |
| C3 `run`과 같음 | 메시·입력·일반 풀이가 비트 단위로 같음; t = 0 온도·반력 1e-12 이내 | 통과(반력 5.5e-15; 2026-11-21 전에는 2.0e-12로 실패, 아래) |
| C4 같은 메시 중앙 차분 | 1e-6 이내 | 9.7e-9 |
| C5 거부 | 위 목록대로(sweep도 사전 등록했으나 정상 열 검증이 먼저 거부) | 통과 |
| C6 `run` 불변 | 영역 열·Joule·역학·전기 시험 | 통과 |

다른 물리는 `tests/simcase/test_shape_problem_physics.py`에서 검사합니다(P1–P6을 2026-11-21에 사전 등록, 같은 날 위와 같이 측정).
x = L1(파라미터)에서 두 재료로 나뉜 2 × 1 mm 띠를 씁니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| P1 전기, 직렬 띠 | I와 dI/dL1 1e-9 이내(P1에서 정확) | ≤ 4.4e-16, ≤ 1.2e-14 |
| P2 탄성, 직렬 막대, ν = 0, 오른쪽 traction | 끝 변위와 그 L1 미분 1e-9 이내(정확) | ≤ 1.2e-15, ≤ 1.1e-15 |
| P3 열탄성, 양 끝 400 K / 300 K | 열 단계 미분이 정상 열 문제의 것과 1e-12 이내; 끝 변위 미분이 같은 메시 중앙 차분과 1e-6 이내; flux·convection·traction 거부 | 통과; 2.2e-9 |
| P4 열원이 있는 과도 열, 0–1000 s | 1000 s의 왼쪽 방출 열: 미분이 정상 문제의 것과 1e-6 이내; 같은 메시 중앙 차분과 1e-6 이내 | 2.9e-9; 7.6e-10 |
| P5 `run`과 같음 | 노드·삼각형 비트 단위로 같음; t = 0 필드 1e-12 이내 | 넷 모두 통과 |
| P6 거부 | Joule 가열과 gauge pressure를 이름을 밝혀 거부(모드는 아래 모드 검사 전까지 여기서 거부했음) | 통과 |

모드는 `tests/simcase/test_shape_problem_modes.py`에서 검사합니다(Q1–Q5를 2026-11-21에 사전 등록, 같은 날 위와 같이 측정).
1.55 µm에서 산화막 속 0.22 µm 실리콘 strip을 쓰고, 파라미터는 폭 w = 0.5 µm입니다.

| 검사 | 기준 | 결과 |
|---|---|---|
| Q1 dn_eff/dw | 같은 메시 Richardson 차분과 1e-6 이내(JAX, PyTorch) | µm당 1.58; 6.5e-11(단순 중앙 차분은 2.7e-5 차이) |
| Q2 `run`과 같음 | t = 0 n_eff 1e-12 이내 | 1.8e-15 |
| Q3 문서 단위 | µm와 nm로 쓴 strip: 메시가 비트 단위로 같고, 1 m당 미분이 1e-12 이내로 같음 | 같음 |
| Q4 거부 | scalar formulation, PML, sweep, flat 형상 | 통과 |
| Q5 다른 종류 불변 | C·P 검사 | 통과 |
| Q6(검토 뒤 추가, 사전 등록 아님) | w ± 0.01 µm에서 각각 새로 메시한 `run`: 그 차분과 미분의 차이가 0.1에서 0.05 µm로 갈 때 절반 이하가 되고 0.05 µm에서 2 % 이하 | 4.9 %, 0.65 % |

Q2는 손실 있는 코어(k = 0.01)도 돌립니다. Im n_eff > 0이고 `run`과 같으므로, 켤레가 틀리면 드러납니다. 축퇴 쌍은 galerkin의
규칙(NaN과 `DegenerateModeWarning`)이며 여기서 따로 시험하지 않습니다. 모드에서 `arguments`는 runner의 커널 입력(노드가 1e6 W로
움직이는 마이크로미터 메시, 커널 유전율, 풀이 지점)이고, 모드 선택이 수치를 읽으므로 `solve`는 `jax.jit` 아래에서 돌 수 없습니다.

P3과 P4는 계획의 해석 기준을 바꾼 것입니다. 그 기준은 P1이 재현하지 못합니다. P3에서는 x에 선형인 온도가 이차 변위를 만들고,
계면에서 α나 T′가 뛰면 열변형률이 양립하지 않습니다. P4에서는 영역 과도 문서가 내향 열유속을 받지 않고, 열원이 있는 띠는 2D
P1에서 정확하지 않습니다.

C3은 t = 0 반력을 가장 큰 값 대비 `run`의 것과 1e-12 이내로 사전 등록했습니다. 처음 측정값은 2.0e-12였습니다. galerkin의
움직이는 메시 열 풀이가 절대 온도(약 300 K, 범위 1 K)로 계산했기 때문이며, 한동안 시험은 64 ε · max |T| / 범위를 검사했습니다.
이제 galerkin이 그곳에서도 온도를 각 성분의 오프셋에 대한 값으로 다루므로([S9](../galerkin/shape_derivative.md#검증)) 5.5e-15로
맞고, 시험은 사전 등록한 1e-12를 검사합니다.

## 검증

사전 등록 검사 G2-1..G2-7(HQ 작업 기록, 2026-11-04)은 `tests/simcase/test_geometry_engine.py`에 있고 shapely가
시험 기준입니다. 2026-11-04 측정(Linux, Python 3.12, 고정 환경):

| 검사 | 기준 | 결과 |
|---|---|---|
| G2-1 shapely, 일반 위치 | 접촉·공유 꼭짓점·변 위 꼭짓점이 없는 사각형·볼록 다각형 시드 고정 2000건: 영역별 넓이 상대 1e-12, 면·구멍 수 동일 | 전부 일치. 접촉 300건은 넓이·면 수 일치, 27건은 표현만 다름(shapely는 껍질에 닿는 구멍, 엔진은 꼬집힌 루프) |
| G2-2 원·원호 | 두 원 렌즈, 사각형에 잘린 원, 동심 고리, 원호 path를 닫힌 식과 상대 1e-12 | 통과 |
| G2-3 Euler | 시험이 만드는 모든 복합체에서 V − E + F = 1 + C, 셀이 도메인을 상대 1e-12로 타일링 | 통과 |
| G2-4 불변성 | 정수 pm 평행이동, 90° 회전, 거울 반사가 셀·곡선·출처·넓이를 보존 | 통과 |
| G2-5 퇴화 입력 | 밖·안으로 접하는 원, 동심 고리, 겹치는 공선 변, 변 위 꼭짓점, 한 점을 지나는 세 곡선, nm·µm·m의 8 × 8 맞닿은 사각형 격자(64 셀, 144 곡선)를 손으로 유도한 수·넓이와 비교 | 통과 |
| G2-6 현재 문서 | 내장·예제 문서 51개 전부: 영역 이름·재료·면 수가 shapely 경로와 같고, 넓이는 원이 관여하는 곳 외에는 같음 | 통과. 원 영역은 128각형 근사만큼 다름(원 넓이의 4.0e-4, 광섬유 클래딩의 1.3e-5), shapely 경로의 넓이 0 조각 하나(`pml_leaky_slab`, `0.47 + 2.0` 모서리)는 없음 |
| G2-7 시간 | Studio 최대(도형 8 × 꼭짓점 12) 0.2 s 이내, PCB형 200 피처 10 s 이내, 순수 Python | 0.07–0.08 s, 2.2–2.3 s |

G2-7의 게이트 값은 이 측정 뒤 확정하는 제안이고, 다른 기준은 고정입니다.
