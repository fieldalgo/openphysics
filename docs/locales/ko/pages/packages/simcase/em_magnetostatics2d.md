# 2D 정자기 문서(`em.magnetostatics2d`)

[English original](../../../../../packages/simcase/em_magnetostatics2d.md)

`em.magnetostatics2d`는 버전 1 구성 요소 하나의 재료 영역에서, 선형 자성 매질 안에 정상 전류가 흐르는 도체들의
자기장을 풉니다. 구성 요소는 `2d`(면 밖 벡터 퍼텐셜 A_z, 깊이 1 m당, 구성 요소의 `depth`에 대한 합계 포함) 또는
`axisymmetric`((r, z)의 방위각 성분 A_phi, 회전 전체 합계)입니다. 풀이는 1차(P1) 삼각형에서 galerkin의
[`solve_magnetostatics`](../galerkin/magnetostatics.md)입니다.

```json
{
  "openphysics": "0.3",
  "name": "Go and return busbars in a flux-wall box",
  "geometry": {"version": 1, "components": {"busbars": {
    "dimension": "2d", "length_unit": "mm", "depth": "100 mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10},
    "background": {"material": "air"},
    "features": [
      {"name": "go", "type": "rect", "x": 6, "y": 4, "w": 3, "h": 2, "material": "copper"},
      {"name": "return", "type": "rect", "x": 11, "y": 4, "w": 3, "h": 2, "material": "copper"}]}}},
  "materials": {"air": {"relative_permeability": 1}, "copper": {"relative_permeability": 1}},
  "physics": {"field": {
    "type": "em.magnetostatics2d",
    "conductors": {"go": {"region": "go", "current": "100 A"},
                   "return": {"region": "return", "current": "-100 A"}},
    "prescribed_magnetic_vector_potential": {
      "left": "0 Wb/m", "right": "0 Wb/m", "bottom": "0 Wb/m", "top": "0 Wb/m"}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

이것은 `examples/simcase/em_magnetostatics_busbar_pair.json`이고,
`examples/simcase/em_magnetostatics_solenoid_axisymmetric.json`은 축대칭 구성 요소의 긴 솔레노이드 한 구간(r = 2 mm에서
2.5 mm까지의 권선 껍질에 1 A, 바깥 경계는 모두 자연 조건)입니다.

## 입력

- **형상**: 버전 1 구성 요소 하나, `2d` 또는 `axisymmetric`, 배경 재료 필수. 메시는 열 문서의 영역 메시입니다
  (`mesh.element_size`, `minimum_angle`, `controls`).
- **재료**: 로컬 레코드 또는 `"physmat:vacuum"`. 영역별 `relative_permeability`는 실수이고 0보다 커야 하며, 기본값
  1입니다. **철에 이 값을 빠뜨리면 공기로 풉니다.** `validate`와 `run`이 값을 주지 않은 재료의 이름을 알립니다. 선형·무손실 풀이이므로 복소 투자율은 거부합니다.
- **`conductors`**: `{이름: {"region": <재료 영역>, "current": <암페어>}}`. 전체 전류가 영역 단면에 고르게 흐릅니다
  (한 번 감김). 평면은 면 밖(+z), 축대칭은 방위각(+φ) 방향입니다. N번 감은 코일은 전선 전류의 N배를 줍니다(500회 1 A면 `"500 A"`). 코일 자신의
  자속 쇄교는 요약 값의 N배, 인덕턴스는 N²배입니다. 두 도체가 한 영역을 나눌 수 없습니다. 영역은
  특징 이름 또는 `background`입니다.
- **`prescribed_magnetic_vector_potential`**: `{경계: Wb/m}`. 상수 A는 자속 벽(법선 B가 0)입니다. 평면 문서는 이름이
  하나 이상 있어야 퍼텐셜이 정해집니다. 축대칭에서는 축의 A_phi = 0이 정하므로 키를 빼도 됩니다.
- 어떤 이름도 갖지 않은 경계는 **자연 조건**(접선 H가 0, 자기 벽)이며, 각각을
  `physics.<n>.prescribed_magnetic_vector_potential.<경계>`에서 `I-DEFAULT-BOUNDARY`로 알립니다.
- 축대칭 구성 요소에서 대칭축은 경계가 아니며(galerkin이 A_phi = 0으로 둠), 이름 `axis`는 거부합니다.

## 상자의 크기

상자가 너무 작아도 아무 말이 없으며, 열린 코일을 좁은 상자에 넣으면 답이 크게 틀립니다. 두 번 푸십시오. 바깥 변을 모두 `"0 Wb/m"`로 두면 자기 에너지와
인덕턴스가 너무 작고, 자연 조건으로 두면 너무 큽니다. 열린 공간의 값은 그 사이에 있습니다(선형 재료, 충분히 고운 메시. 평면 구성 요소에서는 전류의 합이 0이고 한 점의 퍼텐셜을
정해야 함). 둘이 필요한 만큼 가까워질 때까지 상자를 키우십시오. 500회, 반지름 6–12 mm, 길이 24 mm인 코일을 1 mm 요소로 풀면:

| 상자: 반지름과 높이의 절반 | 자속 벽 | 자연 조건 |
|---|---|---|
| 16 mm | 1.271 mH | 2.223 mH |
| 40 mm | 1.857 mH | 1.920 mH |
| 120 mm | 1.899 mH | 1.901 mH |

밸브의 틀처럼 철이 자속의 길을 닫으면 훨씬 작은 상자로 충분합니다.

## 포화를 넘은 철

상수 `relative_permeability`는 자속 밀도가 아무리 커도 그대로이지만 실제 철은 그렇지 않습니다. 투자율을 100 이상의 상수로 준 영역에서 부피의 1 % 이상이 2 T를 넘으면,
실행이 `materials.<m>.relative_permeability`에 **`W-SATURATION`**을 더해 그 몫, 가장 큰 자속 밀도와 그 자리, 평균을 알립니다. [`em.magnetostatics3d`](em_magnetic3d.md#b-h-곡선), [`em.transient_eddy3d`](em_transient_eddy3d.md#포화-철심), [`em.moving_conductor3d`](em_moving_conductor3d.md),
[`em.transient_eddy2d`](em_transient_eddy2d.md), [`em.eddy_current2d`](em_eddy_current2d.md), `em.eddy_current3d`, 유도 가열 두 종류, [회전기](em_rotating_machine2d.md)도
같으며, 영역마다 가장 나쁜 시각, 회전자 각도, 주파수에서 봅니다. 주파수에서는 한 주기의 가장 큰 |B|를 셉니다. 해는
바꾸지 않으며, `physics.<n>.accept`로 경고를 확인한 것으로 봅니다. 이 형식은 B-H 곡선을 받지 않으므로
`galerkin.magnetostatics.solve_magnetostatics`(`magnetic_material`)나, 코일이나 도체가 하나인 `em.magnetostatics3d`(`bh_model`)를 쓰십시오.

한계는 NBS Monograph 47(Sanford·Cooter, 1962)의 그림 21에서 왔습니다. 15.9 kA/m까지 연철, 주강, 주철은 모두 2 T에 못 미치므로 B/(μ0 H)가 그곳에서 100보다 작습니다. 철-코발트 합금만 더
높아서 4 kA/m에서 2 T에 이릅니다.

규칙은 재기 전에 등록했습니다(2026-12-24). 상수 투자율 100–10,000, 크기 10 µm–1 m인 무작위 철심과 막대 120개를 각자의 메시에서 그 그림에서 읽은 곡선으로 푼 답과 견줬습니다.
그 가운데 14개는 메셔가 거절했습니다.

| 기준 | 측정 |
|---|---|
| 경고한 문서의 95 %가 쇄교 자속이나 가장 큰 자속 밀도에서 연철과 5 % 넘게 다름 | 55개 중 55개: 충족 |
| 평균이 2.2 T를 넘는 영역은 모두 경고하고, 99 % 분위수가 1.95 T 아래인 영역은 경고하지 않음 | 40개 중 40개, 50개 중 0개: 충족 |
| 실행 시간의 1 % 이하 | 0.5 % 이하: 충족 |

- **한계: 경고가 없다고 철이 포화하지 않은 것은 아닙니다.** 쇄교 자속이 연철과 5 % 넘게 다른 69개 가운데 54개를 경고했습니다. 나머지 15개는 2 T를 넘는 철이 1 %보다 적었습니다. 많은 강재는 그보다 훨씬 아래에서 이미 포화합니다.
- **한계: 철-코발트 합금.** 그 합금의 곡선으로 풀면 경고한 55개 가운데 2개는 쇄교 자속과 가장 큰 자속 밀도가 상수의 값과 5 % 안이었습니다.

독립 검토(2026-12-24)는 가는 목과 항아리 모양을 포함한 다른 평면·축대칭 문서 155개로 쟀습니다. 경고 103개 가운데 헛경고가 1개였고, 조용한 52개 가운데 7개가 1.5 T쯤에서 꺾이는 무른 철과 5 % 넘게
달랐습니다. 3D에서는 무작위 표본을 재지 않았습니다.

정지하지 않은 종류들은 2026-12-25에 같은 한계로 더했으며, 기준을 먼저 등록했습니다.

| 기준 | 측정 |
|---|---|
| 전도가 없는 무작위 솔레노이드 밸브 40개, `em.transient_eddy2d`의 마지막 시각과 이 형식: 같은 영역과 같은 몫 | 40개 중 40개, 그 가운데 11개 경고: 충족 |
| 한 주기의 가장 큰 \|B\|를 3,600개 순간과 비교, 무작위 위상자 1,000개, 1e-5 | 3.8e-7: 충족 |
| 배포 문서 12개의 배열이 비트까지 그대로이고 경고가 없음 | 충족 |
| 푸는 시간의 1 % 이하 | 0.1–1.0 %, 다만 회전기 예제 둘은 2.3–2.6 %(2–5 ms): 미충족 |

## 부품에 걸리는 힘

문서는 힘을 내지 않습니다. 파이썬에서는 결과가 부품 둘레 공기의 맥스웰 응력으로 힘을 줍니다
([`magnetic_force`](../galerkin/magnetostatics.md#영구-자석과-자기력)). 플런저가 특징 `plunger`인 밸브라면:

```python
from simcase import Document, run

result = run(Document.load("valve.json"))
force = result.solved.magnetic_force(body="plunger", thickness=0.5e-3).force     # N, (r, z); F_z < 0이면 아래로 당김
```

- `thickness`(m)는 부품을 둘러싼 공기 껍질의 두께로, 다음 부품까지의 가장 좁은 틈 이하로 줍니다. 부품은 공기에만 닿아야 하므로 플런저에는 안내 구멍과의
  틈을 주십시오. 평면 구성 요소의 결과는 `force_per_depth`(N/m)입니다.
- 에너지로 확인하십시오. 틈을 조금 줄이고 조금 늘려 풀면, 같은 전류에서 힘은 `magnetic_energy`의 변화를 틈의 변화로 나눈 값입니다(선형 재료). 500 A, 반지름 5 mm
  플런저, 안내 틈 0.5 mm, 작동 틈 2 mm인 밸브는 0.25 mm 요소에서 껍질로 2.838 N, 에너지로 2.836 N입니다. 번짐을 뺀 자기 회로는 2.34 N입니다.
- 포화를 넘으면 둘 다 훨씬 큽니다. `W-SATURATION`을 살피십시오.

## 공유 절점: `prescribed_magnetic_vector_potential`의 순서가 정함

메시 변 전체를 공유하는 두 이름은 그 변에 같은 값을 주어야 하며, 다르면 거부합니다.
**두 이름이 함께 갖는 절점 하나는 문서에 먼저 적힌 이름의 값을 받습니다.** galerkin은 한 절점의 두 다른 값을
거부합니다. 뒤 이름은 공유 절점에서 앞 값을 돌려주는 콜백으로 넘깁니다. 요약의 `corner_nodes_taken_from`이 이름마다
셉니다.

## 문서에서 받지 않는 것

이름으로 거부(`E-CONTRACT`): `current_density`, `magnetic_material`(B–H 곡선), `permanent_magnet`,
`element_order`(P1만), `reference_magnetic_vector_potential`, `inductance_matrix`. 이것들은 `galerkin.magnetostatics`를
직접 쓰세요.

## 거부

풀기 전: `prescribed_magnetic_vector_potential` 없는 평면 문서(`E-KEY-MISSING`), 모르는 경계 이름이나 도체 영역
(`E-SELECTION-UNKNOWN`), 두 도체가 나누는 영역, 대칭축, 내부 선택, 복소(`E-VALUE-FORM`) 또는 0 이하(`E-DOMAIN`)
투자율, 로컬도 `"physmat:vacuum"`도 아닌 재료, 빈 배경, 평면 형상 블록, `{"type": "single"}` 아닌 연구,
`results.plots`. 메시 뒤: 메시 변이 없는 이름, 삼각형이 없는 도체 영역(`E-SELECTION-UNKNOWN`), 그리고 galerkin 자체
거부를 `physics.<n>`에서 그 말 그대로(`E-CONTRACT`)(예: 축에도 지정 경계에도 닿지 않는 축대칭 부분).

## 결과

`result_format` `em.magnetostatics2d-result-v1`, `field_layout` `em-magnetostatics2d-p1-v1`(평면) 또는
`em-magnetostatics-axisymmetric-p1-v1`. `fields.npz`:

| 배열 | 모양 | 단위 / 뜻 |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y) 또는 (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | 연결; 영역 번호(요약의 `region_names`) |
| `magnetic_vector_potential` | (N,) | 절점의 Wb/m: A_z 또는 A_phi |
| `magnetic_flux_density` | (M, 2) | 삼각형별 T, (x, y) 또는 (r, z) |
| `magnetic_field` | (M, 2) | 삼각형별 A/m |
| `relative_permeability` | (M,) | 삼각형별 |
| `current_density` | (M,) | 삼각형별 A/m²(J_z 또는 J_phi) |

요약은 도체별 영역과 전류, `corner_nodes_taken_from`, 가장 큰 |B|, 자기 에너지, 그리고 도체별 자속 쇄교(한 번
감김, 도체의 1 A 균일 밀도로 `int J_unit A`)와 할선 인덕턴스(자속 쇄교 / 전류, 전류 0인 도체는 뺌)를 줍니다. 평면은
`magnetic_energy_per_depth`(J/m), `flux_linkage_per_depth`(Wb/m), `secant_inductance_per_depth`(H/m)와 구성 요소
깊이에 대한 `magnetic_energy`, `flux_linkage`, `secant_inductance`, 축대칭은 회전 전체 합계입니다. Studio는 이 문서를
열지 않습니다. Studio의 [2D 자기](workspace.md#2d-자기) 페이지는 같은 코일을 `turn_count`와 함께 [`em.transient_eddy2d`](em_transient_eddy2d.md)로 풉니다. 전류를 몇 걸음에 걸쳐
올리면 되고, `electrical_conductivity`가 없으면 모든 시각이 정자기장입니다.

축대칭 구성 요소에서 `W-AXISYMMETRIC-FLUX`는 메시가 투자율이 큰 재료 옆의 자속을 나타내기에 너무 거칠다는 뜻입니다. 인덕턴스와 에너지가 대략 경고가 말하는 몫만큼
작습니다([까닭과 크기](../galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속)).

## 경고: 거친 메시

**`W-FIELD-RESOLUTION`**(`mesh.element_size`): 메시 때문에 도체의 자속 쇄교나 자기 에너지가 2 %보다 많이 틀린다고 어림될 때 나옵니다. 어느 것이 얼마나 틀리는지와 쓸 요소 크기를
적으며, 제 크기를 따로 가진 도형이 있으면 그것의 크기도 적습니다. `--strict`는 3으로 끝납니다. 판단을 마쳤으면 까닭을 적으십시오:
`"accept": {"W-FIELD-RESOLUTION": "비만 중요함"}`. 요약의 `estimated_mesh_error`(상대값)와 `estimated_mesh_error_of`에 가장 큰 어림이 있습니다.

- 어림은 [준정전](em_electroquasistatic2d.md#경고)의 것과 같습니다. 두 풀이의 오차를 곱하며, 둘째 풀이는 그 도체에만 1 A가 흐르는 것입니다. 한계가 아니라 어림입니다. 같은 종류에서
  가장 큰 값의 0.5 %보다 작은 값과 한 점의 장은 판단하지 않습니다.
- 투자율이 큰 조각의 모서리에서는 장이 특이해 자속 쇄교가 천천히 수렴합니다. 비투자율 200에서 한 코일의 쇄교가 요소 1.6 mm에서 32 %, 0.8 mm에서 24 % 틀렸습니다. 그런 곳에서는 어림이 오차의 절반에 못 미칠 수 있고, 아래에서 가장 낮은 것은 0.25배였습니다.
- 검사는 도체마다 한 번 더 풉니다.

## 검증(2026-12-16)

구현 전에 등록, `tests/simcase/test_em_magnetostatics2d.py`.

| 검사 | 결과 |
|---|---|
| M1: `run`이 넘긴 메시에서 시험 자신의 인자(자신의 모서리 콜백)로 부른 galerkin 직접 호출과 비교; A, B, H, μr, J, 자속 쇄교의 SHA-256 | 같음: 배포 문서 둘 |
| M2: P1이 정확히 갖는 닫힌 해, 각 척도의 1e-10: 평면 균일장(x에 선형인 A, B = (0, −A0/W), 에너지 B² W H / (2 μ0 μr), 깊이 합계); x 방향 투자율 두 층(H_y 연속); 공유 모서리, 두 키 순서 | 충족 |
| M3: 긴 솔레노이드(껍질 a = 2 mm < r < b = 2.5 mm, L = 10 mm, 1 A, r ≤ 4 mm, 자연 경계)와 안쪽 B_z = μ0 I / L, 닫힌 형식 자속 쇄교: h = 0.05 mm에서 둘 다 1e-3 안; 자속 쇄교 오차 차수 ≥ 1.8 | 충족: 안쪽 평균 B_z 4.7e-4, 1.5e-4, 3.5e-5; 자속 쇄교 0.2, 0.1, 0.05 mm에서 2.5e-3, 7.9e-4, 1.8e-4(마지막 쌍 차수 2.14) |
| M4: 위 거부 각각, 코드와 경로, 엔진 호출 없음 | 충족 |
| M5: `save`가 `summary.json`, `model.json`, `log.txt`, `fields.npz`를 쓰고, 같은 디렉터리에 두 번째 저장은 거부 | 충족 |

검증하지 않음: Studio, VTU 내보내기, 설치된 휠, macOS와 Windows.

메시 경고. 새 씨앗에서 재기 전에 등록했습니다(2026-12-24). `tests/simcase/test_static_mesh2d.py`. 무작위 문서 150개로 절반은 축대칭이며, 도체 둘과 비투자율 1~10,000인 조각이 있고, 요소는 가장 작은 변의
0.15~2배입니다. 참값은 요소를 1/4과 1/8로 줄인 값에서 외삽했습니다. 경고를 만들기 전에는 5 % 넘게 틀린 문서 20개 가운데 20개가 말이 없었습니다.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| 5 % 넘게 틀렸는데 알리지 않은 문서 | 5 % 이하 | 24개 중 1. 5.2 % 틀렸고 어림은 1.6 % | 충족 |
| 1 % 안에서 맞았는데 알린 문서 | 5 % 이하 | 60개 중 0 | 충족 |
| 1 % 넘게 틀린 양에서 어림이 오차의 0.5~2배 | 85 % 이상 | 211개 양 중 183(86.7 %), 가운데 값 0.93 | 충족 |
| 알려 준 요소 크기에서 5 % 안 | 95 % 이상 | 49개 중 49. 하나는 메시가 너무 촘촘해 해 보지 못함 | 충족 |
| 검사 시간 / 풀이 시간, 가운데 값 | 1 이하 | 1.30, 최대 2.26 | **등록, 미충족** |
| 배포한 문서, 배열 | 조용함, 같음 | 조용함, 비트까지 같음 | 충족 |

시간이 못 미치는 까닭은 도체마다 행렬을 새로 짜고 인수분해하기 때문입니다. 1~5 % 틀린 문서는 66개 가운데 27개에서 알렸습니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
