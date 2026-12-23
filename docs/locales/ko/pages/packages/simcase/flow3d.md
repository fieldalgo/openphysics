# 정상 3D 유동 문서(`flow.stokes3d`, `flow.navier_stokes3d`)

[English original](../../../../../packages/simcase/flow3d.md)

`flow.stokes3d`는 차원 `3d`인 버전 1 구성 요소 하나에서 비압축성 점성 유체의 정상 크리핑(Stokes) 유동을 풉니다.
풀이는 galerkin의 [`solve_stokes_3d`](../galerkin/stokes3d.md)이며, Taylor–Hood 사면체(2차 P2 속도, 1차 P1 압력)를
희소 LU로 풉니다. 관성이 없으므로 레이놀즈 수가 1보다 훨씬 작을 때 맞습니다. `flow.navier_stokes3d`는 관성을
더합니다(아래).

```json
{
  "openphysics": "0.3",
  "name": "Creeping flow in a square duct (3D)",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 6},
    "background": {"material": null},
    "features": [{"name": "fluid", "type": "layers", "z0": 0,
                  "layers": [{"name": "fluid", "thickness": 6, "material": "water"}]}]}}},
  "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s"}},
  "physics": {"flow": {
    "type": "flow.stokes3d",
    "prescribed_velocity": {
      "z0": ["0 m/s", "0 m/s", "1 mm/s"],
      "left": ["0 m/s", "0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s", "0 m/s"],
      "bottom": ["0 m/s", "0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s", "0 m/s"]},
    "traction": {"z1": ["0 Pa", "0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.25 mm"}
}
```

이 문서는 `examples/simcase/flow_duct_stokes3d.json`입니다.

## Navier–Stokes(`flow.navier_stokes3d`)

`flow.navier_stokes3d`는 같은 문서에 `"type": "flow.navier_stokes3d"`와 유체 재료마다 `mass_density`(kg/m³, > 0)를
받아, galerkin의 [`solve_navier_stokes_3d`](../galerkin/navier_stokes3d.md)로 관성이 있는 정상 유동을 풉니다. Stokes
유동에서 Picard 단계로 시작해 정규화 잔차 1e-10까지 Newton 단계를 밟고, 모든 선형계는 희소 LU로 풉니다. 요약에
`newton_residuals`(모든 단계)와 `iteration_count`가 더해지며, Stokes 시작값이 이미 푼 유동은 단계를 밟지 않습니다.
수렴하지 않는 반복은 물리 항목에서 `E-DOMAIN`으로 단계 수와 함께 거부합니다. 속도나 밀도를 낮추거나 점도를
높이십시오. 문서에서 낮은 레이놀즈 수의 해로 이어 풀 수는 없습니다. `examples/simcase/flow_duct_navier_stokes3d.json`은
같은 덕트(길이 8 mm)의 Re = ρUa/μ = 10 입구 유동입니다.

## 입력

- 형상: 차원 `3d`인 버전 1 구성 요소 하나를 `thermal.steady3d`의 경로로 메시합니다. 판 층만 가진 `layers` 특징
  하나는 meshine.extrude 경로(면 이름 `left`, `right`, `bottom`, `top`, `z0`, `z1`), 그 밖은 meshloom 경로입니다.
  `mesh.element_size`가 필요합니다. 유체는 메시된 모든 영역을 채웁니다.
- 재료: 메시된 영역의 재료마다 `dynamic_viscosity`(Pa s, > 0), `flow.navier_stokes3d`는 `mass_density`(kg/m³, > 0)도.
- `prescribed_velocity` `{경계: [ux, uy, uz]}`, 하나 이상. 벽은 `[0, 0, 0]` m/s입니다. 세 성분을 모두 지정합니다.
  미끄럼(자유) 성분은 문서로 받지 않습니다.
- `traction` `{경계: [tx, ty, tz]}`: 경계의 응력 σn(n은 유체 바깥쪽). 계기 압력 p의 압력 출구는 견인력 −p n으로
  풀어 씁니다.
- `body_force_density` `[fx, fy, fz]` N/m³, 상수(중력은 ρg로 풀어 씀).
- 경계 이름은 3D 역학 형식이 받는 것과 같습니다: extrude 면, 면 태그, 선택, 빌더 부품. 한 이름이
  `prescribed_velocity`와 `traction`에 함께 있거나 두 이름이 메시 면을 나누면 거부합니다.
- 어떤 이름도 덮지 않는 바깥 면은 응력 없는 면(견인력 0)이라 유체가 지나갈 수 있습니다. 그런 경계마다
  `I-DEFAULT-BOUNDARY`로 알립니다.
- 연구는 `{"type": "single"}`, `results.plots`는 false입니다.

## 공유 모서리: `prescribed_velocity`의 순서가 정함

두 `prescribed_velocity` 이름이 함께 갖는 점(입구가 벽과 만나는 모서리)은 문서에서 먼저 적힌 이름의 값을 받습니다.
galerkin은 값이 둘인 점을 거부합니다. 뒤의 이름은 그 점에서 앞 이름의 값을 돌려주는 함수로 galerkin에 넘깁니다.
요약은 이름마다 앞 이름에서 받은 점의 수를 셉니다(`corner_points_taken_from`).

**벽을 먼저 적으세요.** 입구를 먼저 적는 것은 벽이 입구의 속도와 나란하고, 입구에 요소가 너무 적어 유량 경고가 날 때만입니다. 함께
싣는 덕트는 입구를 먼저 적었지만 해가 없습니다. 벽이 흐름과 나란해 벽의 모서리가 자기 방향으로만 움직이고, 두 순서의 발달한
유동이 같습니다.

**어느 순서로 적어도 입구는 적은 유량을 흘립니다.** 벽을 먼저 적으면 입구의 모서리가 멈춰 있어, 그것만으로 1 × 1 mm 덕트가
0.5, 0.333, 0.25, 0.167 mm에서 유량의 20.8, 16.7, 10.4, 8.3 %를 잃습니다. 그래서 입구가 가진 점 모두에서 입구에 수직인 속도에
유량을 되돌리는 비율 하나를 곱합니다(위의 크기에서 1.26, 1.20, 1.12, 1.09). 장에도 그 값이 보입니다. 먼저 적은 입구와 자기
방향으로만 움직이는 경계는 전혀 바꾸지 않습니다.

요약의 `prescribed_flow`는 속도에 알짜 유량이 있는 이름마다 바깥 방향의 요청 유량(`requested`), 실제 유량(`actual`), 곱한
비율(`velocity_factor`), 바꾼 점의 수(`corrected_points`)를 적습니다. 입구가 요소 하나일 때처럼 비율이 1.5를 넘어야 하면 곱하지
않고 적은 값을 그대로 둡니다. 이때처럼 유량이 1 % 넘게 다르면 `W-PRESCRIBED-FLOW` 경고를 더합니다. 벽 근처 메시를 촘촘히
하세요. 벽이 입구의 속도와 나란하면 입구를 먼저 적어도 됩니다.

**입구를 먼저 적으면 벽으로 샐 수 있습니다.** 벽의 모서리 점이 입구와 함께 움직이기 때문입니다. 입구의 속도와 나란하지 않은
벽은 모두 유체가 지나갑니다. 0.5 mm 요소의 정사각 덕트에 (1, 0.5, 1) mm/s로 넣으면 벽마다 입구 유량의 4.2, 8.3 %가 들어오거나
나갑니다. 둥근 관도 샙니다. 메시의 벽이 평평한 조각들이고 모두 축과 나란하지는 않아서, 지름 1 mm 관의 0.5, 0.25, 0.167 mm에서
2.7, 0.65, 0.29 %입니다. 지정한 유량이 없는 이름으로 가장 큰 지정 유량의 1 %를 넘게 새면 그 이름에 `W-PRESCRIBED-FLOW`를
더합니다. 그보다 작으면 그 이름의 유량에만 나옵니다. 벽을 먼저 적으면 벽을 지나는 유체가 없습니다.

## 모서리 사면체는 나눕니다

네 꼭짓점이 모두 지정 속도를 가진 사면체에서 Taylor–Hood는 inf-sup 안정성을 잃고 galerkin이 그 사면체를 거부합니다.
지정 경계가 만나는 곳에 생깁니다. 이 종류는 풀기 전에 그런 사면체를 중심에서 넷으로 나눕니다. 면은 나뉘지 않고(메시는
들어맞는 채로) 새 절점은 내부이며 영역은 유지됩니다. 요약이 개수를 주고(`split_corner_tetrahedra`) 결과의 메시는 나눈
메시입니다. 나눔은 결정적입니다.

## 거부

- `2d`나 `axisymmetric` 구성 요소(`flow.stokes2d`, `flow.navier_stokes2d`가 받음).
- `element_order`, `solver`, `schur_complement`, `initial_velocity`: 문서는 Taylor–Hood를 Stokes 유동에서 시작해 희소
  LU로 풉니다. galerkin의 반복 풀이기는 라이브러리 옵션으로 남습니다. 역학 키 `supports`와 `gauge_pressure`도 이름으로
  거부합니다.
- galerkin의 직접 풀이 한도 300,000 미지수(P2 절점당 3, 꼭짓점당 1)를 넘는 메시: 풀기 전에 `mesh.element_size`에서
  `E-MESH-COUNT`.
- 메시 뒤 galerkin 자체의 거부(모든 면이 지정일 때 0이 아닌 순 유량)는 물리 항목에서 `E-CONTRACT`로, galerkin의
  문장으로 알립니다.

## 한 번 메시하고 그 위에서 풀기(Python)

`simcase.solve_flow3d(doc, mesh)`는 보관한 메시 위에서 풉니다: `simcase.build_thermal3d_mesh(doc)`의 결과(이 종류가 메시하는
경로) 또는 그 `mesh3d_to_arrays` 배열을 `mesh3d_from_arrays`로 다시 읽은 것. `run`처럼 경계 이름을 붙이고, 모서리 사면체를
나누고, 크기 한도를 검사하며, 결과는 `run`의 배열과 비트 단위로 같습니다(`tests/simcase/test_flow3d_exports.py`).
`simcase.check_flow3d(doc, mesh)`는 풀기 직전까지 같은 일을 하고, 풀이 메시의 `tetrahedra`(나눈 뒤),
`split_corner_tetrahedra`, `velocity_nodes`, `pressure_nodes`, `unknowns`를 돌려줍니다. 아무것도 풀지 않습니다. 다른 경로나
구성 요소의 메시는 둘 다 거부합니다.

Studio의 3D 보기는 두 종류를 이 두 함수로, 분할 뒤 사면체 10,000개까지, 풀이의 메모리와 시간 추정과 함께 실행합니다.
더 큰 문서는 여기서 Python이나 명령줄로 풉니다([Studio: 정상 유동](studio_3d.md#정상-유동스토크스와-나비에스토크스)).

## 결과

`flow.stokes3d-result-v1` 또는 `flow.navier_stokes3d-result-v1`, 필드 배치 `flow3d-taylor-hood-p2p1-v1`:
`node_coordinates` (N, 3), `tetrahedra` (M, 4), `tetrahedron_regions` (M,), `edges` (E, 2), 꼭짓점 다음 모서리
중점의 `velocity` (N + E, 3) m/s, 꼭짓점의 `pressure` (N,) Pa. 요약은 이름 붙은 경계마다 바깥 방향 체적 유량(m³/s),
점성 소산(W), 지정 속도 경계마다 벽 전단 응력 크기의 범위, 압력 범위와 그 기준(모든 면이 지정 속도면 평균 0,
아니면 견인력 경계가 정함), 모서리 개수, 요청 유량과 실제 유량(`prescribed_flow`), Navier–Stokes에서는 잔차와 단계 수를 줍니다. `save`는 `summary.json`,
`model.json`, `log.txt`, `fields.npz`를 새 디렉터리에만 씁니다.

## 검증(2026-12-16)

`tests/simcase/test_flow3d.py`, 기준은 구현 전에 등록했습니다:

- 함께 싣는 두 덕트를 `run`으로 푼 결과가 `run`이 푼 메시에서 galerkin을 직접 부른 결과와 비트 단위로 같습니다
  (SHA-256, 두 형식).
- 요소가 정확히 표현하고 대류가 사라지는 닫힌 해, 두 형식 모두: 끝 견인력이 있는 Couette 유동, 윗면이 응력 없는
  정수압 상자, 모든 면을 지정한 강체 병진. 각 척도의 1e-9 안(병진 속도는 1e-10).
- 정사각 덕트(한 변 a, 균일 입구 U, 응력 없는 출구)의 발달 유동을 급수해 Q = k a⁴ G/μ, k = 0.0351443와 비교:
  2 mm ≤ z ≤ 4 mm의 최소제곱 압력 기울기. h = 0.25 mm에서 상대 오차 1.32e-3(등록 ≤ 2e-2), 출구 유량은 입구 유량과 1e-9 안. 등록한 더 고운 단계 h = 0.125 mm(미지수 165,700개, 느린 단계)의 상대 오차는 1.03e-4입니다(등록 ≤ 1e-2이고 거친 단계보다 작을 것). 출구 유량은 1e-9 안입니다. 문서가 쓰는 희소 LU는 이 단계에서 16 GiB에 들어가지 않으므로, 시험은 이 단계만 galerkin의 `minres-amg`(상대 허용 오차 1e-10, 0.9 GiB)로 풉니다. h = 0.25 mm에서 두 풀이의 압력 기울기는 5e-12까지 같습니다.
- Re 10 Navier–Stokes 덕트를 같은 기준과 3 mm ≤ z ≤ 6 mm에서 비교. h = 0.25 mm에서 상대 오차 1.32e-3(등록 ≤ 2e-2), 비선형 4단계. 발달 구간은 대류가 없으므로 이
  검사는 발달 극한을 봅니다. 관성이 있는 입구 유동은 galerkin 직접 호출 비교로만 봅니다.
- 입구 유량(2026-12-23, 구현 전에 등록): 풀린 유량이 v A와 1e-12 안에서 같습니다. 덕트와 둥근 관, 요소 크기 셋, 두 형식,
  어느 이름을 먼저 적든 같습니다(충족). 덕트에서 두 순서의 발달 구간 기울기 차이는 h = 0.25 mm에서 1.8e-7(등록 ≤ 1e-3)이고,
  급수해보다 1.32e-3 큽니다. 뚜껑, 강체 병진, 먼저 적은 입구는 비트까지 전과 같습니다. 보정한 풀이는 시험이 따로 만든 값으로
  galerkin을 직접 부른 결과와 비트 단위로 같습니다.
- 코드와 경로로 본 거부(엔진은 부르지 않음), 저장.

## 한계

- 메시가 통로를 막거나, 가로지르는 셀이 1.5개보다 적거나, 단면의 자유 속도 절점이 4개보다 적으면 `mesh.element_size`에
  `W-CELLS-ACROSS`로 위치를 알립니다. 이 문서의 덕트는 가로지르는 셀이 하나(`element_size` 1 mm)면 압력 강하가 12.5 %, 둘이면 1.6 % 큽니다.
  `flow.transient_navier_stokes3d`와 `thermal.conjugate3d`도 알립니다. 정상 종류는 모든
  절점이 앞서 적은 경계에 속해 유체를 전혀 들이지 않는 입구도 알립니다(가로지르는 셀이 하나이고 벽을 먼저 적은 삼각 덕트).
  알림이 없다고 결과가 정확한 것은 아닙니다. [무엇을 세고 놓치는지](../galerkin/stokes3d.md#한계).
- 정상, 층류, 비압축성, 뉴턴 유체. 경계 자료와 체적력은 상수.
- 희소 LU만: 크기에 따라 메모리가 빨리 늘어납니다(h = 0.125 mm 덕트, 미지수 165,700개는 11 GiB 넘게 씀). galerkin의
  반복 풀이기는 문서로 닿지 않습니다.
- 미끄럼(자유) 속도 성분, 유출 안정화(역류가 있는 응력 없는 출구는 적힌 대로 풂), 레이놀즈 수 연속법은 없습니다.
