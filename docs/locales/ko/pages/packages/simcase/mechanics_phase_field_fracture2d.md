# 2D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture2d`)

[English](../../../../../packages/simcase/mechanics_phase_field_fracture2d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.phase_field_fracture2d`는 버전 1 형상 블록의 `2d` 구성 요소 하나에서 하중계수 경로를 따라 취성 균열을
따라갑니다. 균열 경로는 주지 않습니다. 손상장 d(0은 온전, 1은 부서짐)가 정규화된 Griffith 에너지가 정하는 곳에서
자랍니다. 풀이는 [`galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d`](../galerkin/phase_field_fracture2d.md)이며
선형 삼각형을 쓰고 깊이 1 m당 값입니다. 종류 이름은 `phase_field_fracture2d`입니다. 형상, 영역 메시 경로, 경계 이름,
변위와 견인력 규칙은 [`mechanics.elasticity2d` 영역 문서](mechanics2d.md)와 같습니다. Studio는 이 종류를 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Edge-cracked steel plate pulled until the crack runs",
  "geometry": {"version": 1, "components": {"plate": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1},
    "background": {"material": "steel"},
    "features": [{"name": "path", "type": "segment", "points": [[0, 0], [1, 0]]}]}}},
  "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3,
                          "critical_energy_release_rate": "2.7 kJ/m^2"}},
  "physics": {"crack": {"type": "mechanics.phase_field_fracture2d", "plane": "strain",
    "crack_density": "AT2", "split": "volumetric-deviatoric", "length_scale": "0.06 mm",
    "prescribed_displacement": {"bottom": {"x": "0 mm", "y": "0 mm"}, "top": {"y": "5 um"}},
    "initial_cracks": [{"from": ["0 mm", "0 mm"], "to": ["0.3 mm", "0 mm"]}],
    "load_factors": {"values": [0.4, 0.8, 1.6]}}},
  "mesh": {"element_size": "0.1 mm",
           "controls": [{"select": {"provenance": "path.line"}, "near": "0.012 mm", "far": "0.1 mm",
                         "refinement_distance": "0.3 mm"}]}
}
```

이것이 `examples/simcase/phase_field_edge_crack.json`입니다. 길이 0.3 mm의 모서리 균열이 있는 1 × 2 mm 판을 위아래로
당깁니다. y = 0을 따르는 `segment` 특징이 균열 선 위에 메시 변을 두고, 그 `mesh.controls` 거리 등급이 그곳 메시를
0.012 mm(l/5)로 세분합니다. 하중계수 0.4와 0.8에서는 균열이 멈춰 있고, 1.6에서 리가먼트를 가로질러 달리며 위쪽 반력이
347 kN/m에서 3.4 kN/m로 떨어집니다.

```python
from simcase import Document, run
result = run(Document.load("phase_field_edge_crack.json"))
result.damage, result.displacement                          # 경로 끝: (N,), (N, 2) m
result.solid.damage_history                                 # (K, N): 하중계수마다
result.reaction_by_boundary()["top"]                        # (K, 2) N/m: 반력 곡선
result.summary()["steps"]                                   # 계수마다 반복 수, 반력, 에너지
result.save("out/")                                         # summary.json, fields.npz, model.json, log.txt
```

## 키

정규화 키에는 기본값이 없습니다. 길이 척도, 균열 밀도, 분할, 인성이 답을 정하므로 문서가 밝힙니다.

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | `mechanics.elasticity2d` 영역 문서와 같음 |
| `materials.<m>.critical_energy_release_rate` | 필수, > 0: Griffith 인성 Gc(`N/m`, `kN/m` 또는 `kJ/m^2`) |
| `physics.<name>.plane` | 필수: `"strain"` 또는 `"stress"` |
| `physics.<name>.crack_density` | 필수: `"AT1"`(탄성 구간 뒤 손상) 또는 `"AT2"`(첫 하중부터 손상) |
| `physics.<name>.split` | 필수: `"none"`, `"volumetric-deviatoric"`, `"spectral"`; 뒤의 둘은 평면 변형에서만 |
| `physics.<name>.length_scale` | 필수, > 0: 정규화 길이 l, 손상 띠의 폭 |
| `physics.<name>.prescribed_displacement` | 필수: 하중계수 1에서의 `{boundary: {"x"?: L, "y"?: L}}`, `mechanics.elasticity2d` 영역 문서의 이름과 규칙; x와 y 모두 어딘가에서 묶어야 함 |
| `physics.<name>.traction` | 하중계수 1에서의 `{boundary: [tx, ty]}`, 고정된 전역 벡터 |
| `physics.<name>.load_factors` | 필수: 유한한 수 1~500개; 모든 지정 변위와 견인력에 차례로 곱함(줄어들 수 있음: 제하) |
| `physics.<name>.initial_cracks` | 곧은 선분 0~20개 `{"from": [x, y], "to": [x, y]}`(단위 붙은 길이) |
| `physics.<name>.residual_stiffness` | [0, 0.01]의 k, 없으면 1e-6: 부서진 요소가 강성의 k배를 남김 |
| `physics.<name>.damage_tolerance`, `energy_tolerance` | 엇갈림 반복의 정지 규칙, 없으면 1e-5와 1e-8(엔진의 기본인 과완화 방식) |
| `physics.<name>.staggered_iteration_limit` | 1 이상, 없으면 2000: 한 하중 단계의 반복 수 |
| `mesh.element_size`, `mesh.controls`, `mesh.minimum_angle` | 영역 경로; 균열이 달릴 수 있는 곳을 세분(경로 위 `segment` 특징과 거리 등급, 또는 자기 `element_size`를 가진 영역) |

구성 요소의 재료는 하나입니다(빈 공간 특징은 구멍). 두 번째 재료, `supports`, `gauge_pressure`, 체적력, 중력, 열 키,
물리 항목 위의 재료 상수는 이름으로 거부합니다. 빠진 선택 키는 `defaults_applied`에 나옵니다.

## 초기 균열

선분은 묶인 손상이 됩니다. 선분이 양의 길이로 지나는 삼각형을 모두 찾고 그 가장 긴 변 r(지나는 삼각형 전체의 최댓값)을
잡습니다. 선분에서 r 이내의 모든 절점에서 첫 하중계수부터 손상을 1로 묶습니다. 지나는 삼각형의 절점은 지나는 점에서 그
삼각형의 가장 긴 변 이내에 있으므로, 지나는 삼각형은 모든 절점에서 부서집니다. 띠는 선분 양쪽에 요소 하나에서 둘
폭입니다. 요약은 균열마다 `hold_radius`, `held_nodes`, `crossed_triangles`를, `fields.npz`는 `initial_damage`(묶인 절점에서 1)를
남깁니다.

선분 끝은 영역의 경계 위에 있어도 됩니다(닫힌 영역을 안으로 칩니다). `physics.<name>.initial_cracks[i]`에서 `E-DOMAIN`으로
거부합니다:
- 메시 전: 영역 상자 밖의 끝점, 길이 없는 선분;
- 메시 후 풀이 전: 메시된 물체를 벗어나는 선분(빈 공간 특징을 가로지름), 영역 경계나 물체 경계를 따라가는 선분(두 영역
  사이의 메시 변, 또는 삼각형 하나뿐인 변). 균열은 한 영역 안에 놓입니다.

묶인 띠는 초기 균열의 에너지를 Gc 곱하기 길이보다 크게 합니다. 예제에서 첫 하중계수의 띠 파괴 에너지는 1.14 J/m로
Gc a = 0.81 J/m의 1.41배입니다.

## 메시 해상도

엔진은 가장 긴 변 h_e가 l/2 이하인 삼각형에서만 손상 띠를 해상하며, 문서는 그 한계만 씁니다(다른 기준은 없음;
[상장 파괴](../galerkin/phase_field_fracture2d.md)의 띠 규칙): 균열이 시작하거나 지날 수 있는 곳에서 h_e ≤ l/2.
더 거친 메시는 코드와 경로로 다음을 냅니다.
- h_e ≤ l/2인 삼각형이 하나도 없음: 엔진의 거부, `physics.<name>.length_scale`의 `E-DOMAIN`;
- 풀기 전, 메시의 가장 긴 변이 l/2 초과: `mesh`의 `W-RESOLUTION`(비율 포함). 예상 경로를 따라서만 고운 메시도
  이 경고를 냅니다. 알림이지 거부가 아닙니다;
- 푼 뒤, 손상된 삼각형(절점에서 d ≥ 0.5)이 l/2보다 긴 하중 단계: `physics.<name>.load_factors`의 `W-RESOLUTION`
  (단계 번호는 0부터, 가장 큰 비율 포함). 균열이 너무 거친 메시로 들어갔으므로 그곳의 장은 해상되지 않았다는 뜻입니다.

함께 배포되는 예제는 l = 0.06 mm라서 균열 근처에서 h_e ≤ 0.03 mm입니다. 제어가 삼각형을 경로를 따라 0.012 mm에서
경로로부터 0.3 mm 너머 0.1 mm까지 키우며, 실행은 두 경고를 모두 냅니다.

```text
W-RESOLUTION at mesh: the longest triangle edge is 1.51 length_scale (above 0.5): ...
W-RESOLUTION at physics.crack.load_factors: load steps [2] leave damaged triangles (damage >= 0.5 at a node)
  longer than 0.5 length_scale (largest 0.533); ...
```

마지막 계수(1.6, 단계 2)에서 균열은 세분 영역 가장자리의 0.533 l 삼각형에 닿습니다. 그곳의 장을 믿으려면 두 번째
경고가 사라질 때까지 제어의 `refinement_distance`를 늘리거나 `far` 크기를 줄이세요.
`refinement_distance` 0.6 mm에서 두 번째 경고는 사라지고 첫 번째만 남습니다(한 스레드 40초).

## 실행

실행기는 한 번 메시하고, 풀이 전에:
- 삼각형 200,000개 초과 메시를 거부합니다(`mesh.element_size`에서 `E-DOMAIN`);
- 이력을 제한합니다: 하중계수 수 × (손상 N + 변위 2N + 반력 2N) × 8바이트가 400 MB 이하여야 합니다
  (`physics.<name>.load_factors`에서 `E-DOMAIN`, 크기와 함께);
- 지정 변위(절점과 성분 순으로 정렬; 두 이름이 다른 값으로 묶는 절점과 강체 운동이 자유로운 부분은 이름으로 거부)와 묶인
  손상을 만듭니다;
- 가장 긴 삼각형 변이 l/2를 넘으면 `mesh`에서 비율과 함께 `W-RESOLUTION`을 경고합니다. 균열 경로를 따라서만 고운 등급
  메시도 경고하며, 경고문이 그렇다고 말합니다.

그다음 E, ν, 평면, Gc, l, 모델과 분할, 하중계수 1에서의 변위와 견인력, 하중계수, 묶인 손상, 선택 키로
`solve_phase_field_fracture_2d`를 부릅니다. 문서 실행과 이 직접 호출은 바이트 단위로 같은 배열을 냅니다.

풀이 뒤, 손상된 삼각형(절점에서 d ≥ 0.5)을 l/2보다 길게 남기는 하중 단계는 `physics.<name>.load_factors`에서 한 번의
`W-RESOLUTION`으로 단계를 밝혀 알립니다(엔진의 `PhaseFieldResolutionWarning`).

### 두 하중계수 사이에서 달리는 균열

실행은 문서의 하중계수에서만 반력을 저장합니다. 균열은 두 하중계수 사이에서 자라고 반력의 최댓값도 그 사이에서 나오므로, 저장된 최대 반력이 참 최대보다 훨씬 작을 수 있습니다. 아래 마지막 표본에서 하중계수가 2개나 3개인 문서 22개 중 17개가 5 % 넘게 작았습니다. 저장된 값은 맞습니다.

`physics.<name>.load_factors`의 `I-CRACK-RUN`은 `--strict`가 세지 않는 정보이며, 두 하중계수, 저장된 최대 반력, 참 최대의 상한을 적습니다. 한 단계가 다음 둘을 모두 만족할 때 나옵니다.

- 그 전에 부서진 모든 곳에서 2 l보다 먼 절점이 부서지거나(d ≥ 0.9), 반력을 하중계수로 나눈 값이 30 % 이상 떨어집니다.
- 상한이 저장된 최대 반력보다 5 % 넘게 큽니다.

상한은 경로 전체에서 모든 지정 경계와 성분의 반력에 대한 것입니다. 손상은 회복되지 않으므로 반력을 하중계수로 나눈 값은 커지지 않습니다. 그래서 a와 b 사이의 반력은 a에서의 값에 b/a를 곱한 것보다 작습니다. a는 부호가 같은 마지막 하중계수입니다(균열이 닫히면 물체가 더 뻣뻣해집니다). 첫 단계처럼 그런 계수가 없으면 부서지지 않은 물체의 반력을 씁니다. 하중계수의 1/1000에서 한 번 더 풀어 얻으며, 새로 부서진 곳이 있을 때만 풉니다. 지정 변위와 함께 견인력이 작용하거나 그 풀이가 수렴하지 않으면 상한을 적지 않습니다. 예제에서는 0.8과 1.6을 댑니다. 저장된 값은 347 kN/m, 상한은 695 kN/m입니다. 최대를 찾으려면 두 계수 사이에 하중계수를 더하십시오.

기준은 돌리기 전에 등록했습니다. 하중계수가 2–20개인 무작위 판을 썼고, 참 최대는 같은 문서를 최대 32배 많은 단계로 푼 값입니다. 첫 표본(판 60개)은 2 l의 길이만 판정했습니다. 둘째(80개, 고르지 않은 계수)는 첫 표본으로 고른 30 % 떨어짐을 더했고, 셋째(80개, 일부는 부호가 바뀌는 계수)는 첫 단계와 부호를 더했습니다. 모두 합해 끝까지 가지 못한 판 14개는 뺐습니다.

| 검사 | 문턱 | 첫째 | 둘째 | 셋째, 지금의 규칙 |
|---|---|---|---|---|
| P1 참 최대가 저장된 값보다 5 % 넘게 클 때 알림 | 전부 | 20개 중 20개 | 35개 중 35개 | 43개 중 43개 |
| P2 참 최대 / 상한 | ≤ 1.01 | 42개에서 최대 0.97 | 51개 중 1개에서 8.7 | 58개에서 최대 0.99 |
| P3 잘게 나눈 단계에서 2 l을 달리는 균열이 없을 때 알림 | 없음 | 14개 중 1개 | 21개 중 3개 | 17개 중 5개: **등록, 미충족** |
| P3b 잘게 나눈 단계에서 아무것도 부서지지 않을 때 알림 | 없음 | — | — | 10개 중 0개 |
| P4 상한과 함께 알렸지만 참 최대가 저장된 값의 1 % 안 | ≤ 20 % | 42개 중 9개, 21 % | 51개 중 7개, 14 % | 58개 중 7개, 12 % |

P3은 판을 잘못 고릅니다. 셋째 표본의 다섯에서는 두 균열이 짧은 간격을 넘어 이어졌고, 참 최대가 저장된 값보다 7–67 % 컸으므로 알림이 맞습니다. 다음 행동: 그 자리에 P3b를 읽으십시오. P4는 첫 표본에서, P2는 둘째 표본에서 문턱을 넘지 못했으며, 규칙이 지금의 꼴이 되기 전이었습니다. 둘째 표본에서 깨진 상한은 뒤 단계의 것이었습니다. 균열은 첫 단계에서 이미 자랐는데 그때는 첫 단계를 보지 않았습니다. 문장은 최대가 저장된 값보다 «클 수 있다»고만 합니다. 저장된 계수를 막 지나 달린 균열은 흔적을 남기지 않기 때문입니다. 2 l보다 짧은 성장도 최대를 가릴 수 있음은 독립 검토가 찾았고(판 59개 중 2개, 16 %와 17 %), 그래서 반력의 떨어짐을 더했습니다.

**여러 변위.** 0이 아닌 지정 변위가 둘 이상이면 상한은 추정입니다. 이때 커지지 않는 것은 그 변위들이 한 일을 계수의 제곱으로 나눈 값이지 반력 하나하나가 아닙니다. 두 방향으로 당긴 판 넷에서 참 최대가, 저장된 값이 가장 큰 반력 하나의 상한보다 1.17–1.90배 컸음을 독립 검토가 찾았습니다. 그래서 이제 모든 반력의 상한을 셉니다. 넷째 표본은 위와 옆으로, 또는 두 변에서 당긴 판 40개(판정 39개)이며 돌리기 전에 등록했습니다.

| 검사 | 문턱 | 측정 |
|---|---|---|
| D1 모든 반력의 참 최대가 저장된 값보다 5 % 넘게 클 때 알림 | 전부 | 24개 중 24개 |
| D2 참 최대 / 상한 | ≤ 1.01 | 36개에서 최대 0.89 |
| D4 상한과 함께 알렸지만 참 최대가 저장된 값의 1 % 안 | ≤ 20 % | 36개 중 8개, 22 %: **등록, 미충족** |

D4에서도 문장은 최대가 더 클 수 있다고만 합니다. 다음 행동: 이름을 댄 두 계수 사이에 하중계수를 더해 다시 푸십시오.

첫 단계가 0.9보다 작은 손상만으로 물체를 무르게 한 경우(`"AT2"`)는 보지 않습니다. 검토에서 112개 중 하나가 이 까닭으로 알리지 못했고, 참 최대가 저장된 값보다 12 % 컸습니다.

풀이의 거부:
- 엔진의 거친 메시 거부(가장 긴 변이 l/2 이하인 삼각형 없음) → `physics.<name>.length_scale`에서 `E-DOMAIN`;
- 수렴하지 않는 하중 단계(엇갈림 반복 한도, 활성 집합 순환, KKT 잔차; galerkin의 `PhaseFieldConvergenceError`) →
  `physics.<name>.load_factors`에서 **`E-PATH-STOPPED`**. 메시지는 단계, 엔진의 이유, 조언을 밝힙니다. 엇갈림 반복
  한도에서는 "raise staggered_iteration_limit or lower the load step"이고, 하위 문제 안의 실패(활성 집합 순환, KKT 잔차,
  변위 Newton 한도)에서는 한도를 올려도 도움이 되지 않는다고 말하고 문서를 보내 달라고 합니다. 물체가 견인력 아래서
  분리되면(엔진의 분리 검사) 변위를 지정하라고 합니다. 수렴한 단계는 오류의 `partial` 결과로 남습니다. 실행기가 그 단계를 다시 풀고(같은
  산술이라 같은 배열), `simcase run`은 `summary.json`의 `complete: false`, `stopped: {at_load_factor, target, reason}`과 함께
  저장합니다. [대변형 소성](mechanics_finite_plasticity3d.md)과 같습니다. 첫 계수에서 멈춘 경로는 아무것도 남기지 않습니다;
- 유한하지 않은 결과 → `E-DOMAIN`; 엔진의 다른 `ValueError` → `physics.<name>`에서 `E-CONTRACT`.

## 결과

`mechanics.phase_field_fracture2d-result-v1`, 배치 `phase-field-fracture2d-p1-node-cell-regions-v1`.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `triangle_regions` | (N, 2), (T, 3), (T,) | m | 메시 |
| `load_factor` | (K,) | 1 | 수렴한 계수 |
| `displacement` | (K, N, 2) | m | 계수마다(시간 축 `load_factor`) |
| `damage` | (K, N) | 1 | 계수마다 |
| `reaction_force_per_depth` | (K, N, 2) | N/m | 계수마다, 지정 성분 밖은 0 |
| `stress` | (T, 3) | Pa | 끝에서의 xx, yy, xy: 열화 응력 g(d) σ⁺ + σ⁻ |
| `initial_damage` | (N,) | 1 | 경로가 시작하는 손상: 초기 균열이 묶는 절점에서 1, 나머지 0 |

요약은 정규화(`plane`, `crack_density`, `split`, `length_scale`, 선택 키), `initial_cracks`, `load_factors`, `complete`,
`steps`를 더합니다. `steps`는 수렴한 계수마다 그 값, 엇갈림 반복 수, 마지막 손상 변화, 최대 손상, 지정 경계마다의 반력
(`reaction_force_per_depth`; 두 이름이 묶는 (절점, 성분)은 먼저 나온 이름에 셈), 깊이당 변형 에너지, 파괴 에너지, 외부 일을
담습니다. 구성 요소에 `depth`가 있으면 깊이당 값마다 그 합계(`reaction_force`는 N, `fracture_energy`는 J, …)가 뒤따릅니다.

예제: 절점 1,569개, 삼각형 3,024개; 엇갈림 반복 4, 5, 103회; 한 스레드에서 약 12초.

## 검증

기준은 구현 전에 등록했습니다(2026-12-22). 테스트: `tests/simcase/test_mechanics_phase_field_fracture2d.py`(테스트 39개,
한 스레드에서 약 55초).

| | 확인 | 기준 | 측정 |
|---|---|---|---|
| S1 | 예제 대 테스트가 자기 인수로 부른 `solve_phase_field_fracture_2d`: 묶인 절점을 다른 방법(선분의 점 4,001개를 담는 삼각형)으로 찾고, 절점별 변위와 상수도 직접 만듦; `fields.npz`에서 다시 읽은 메시에서도 | 모든 배열의 SHA-256 같음 | 같음; 지나는 삼각형은 모든 단계에서 d = 1 |
| S2 | 같은 물체를 mm와 m로(계수 하나) | 상대 1e-10 이하(손상은 절대) | 메시와 배열 동일 |
| S3 | 엔진 G1의 균일 봉을 문서로(AT1과 AT2, 평면 응력, ν = 0, k = 0), 제하·재부하를 포함한 계수 70개: `right` 반력에서 얻은 응력 | 상대 1e-8 이하(응력 0 근처는 엔진의 바닥값) | 충족 |
| S4 | 모서리 균열 판(a = 폭의 0.3, l/a = 0.2, 예제의 등급 메시)을 한 단계에 날카로운 노치의 Griffith 변위 U_c = U √(Gc / J(U))(`galerkin.fracture.crack_tip_integrals`, 100 × 200 격자, U_c = 7.066 µm)의 0.8배와 1.3배로, 분할 `"none"`; 끝 = 묶인 띠 밖에서 d ≥ 0.9인 절점의 최대 x | 0.8배에서 전진 < 2 l, 1.3배에서 ≥ 2 l, 두 모델 | AT2와 AT1: 0.8배에서 0(그런 절점 없음), 1.3배에서 11.7 l(리가먼트 관통) |
| S5 | 거부와 경고의 코드와 경로; 등록대로 풀이 전(호출되면 실패하는 함수로 엔진을 바꿔서); l/2와 l 사이 메시의 W-RESOLUTION; 거친 메시 거부; 멈춘 경로; 스펙트럼 분할의 측면 구속 압축 물체 | 등록대로 | 충족 |
| S6 | 파일 넷, 결과 형식, 저장한 모든 필드의 단위(등록부에서); 경계별 반력의 합 = 엔진의 반력 | 정확; 반력의 1e-12 이하 | 충족 |

결함 주입(모듈에 넣었다가 되돌림): l을 구성 요소 단위로 변환 없이 읽기(테스트 13개 실패, S2·S3·S4 포함); 묶는 반지름을
반으로(2개: S1과 지나는 삼각형); 하중계수를 두 번 곱하기(5개: S1과 S3); 수렴 오류를 삼키고 마지막 단계를 저장(1개: 멈춘
경로); W-RESOLUTION 문턱을 l/2 대신 l로(1개); 분할 무시(3개: S1과 측면 구속 물체).

게이트 없이 측정: 그 메시에서 문서 균열이 보이는 인성. 끝이 처음 2 l 전진하는 한 단계 하중을 이분하면 U_c의
1.003~1.005배(AT2)와 0.970~0.972배(AT1), 인성은 1.01과 0.94 Gc(제곱)입니다. 묶인 띠는 성장 인성을 올리지 않습니다:
새 균열은 자기 띠를 만듭니다. 엔진 자체의 유효 인성과
J 적분 대비 개시 측정은 그 [검증](../galerkin/phase_field_fracture2d.md#검증)에 있습니다.

측면 구속 물체: 정확한 산술에서 ψ⁺는 0이고, 비정렬 메시는 2.6e-32의 손상을 남깁니다(테스트는 1e-20 이하를 확인; 같은
물체를 분할 `"none"`으로 풀면 모든 곳이 손상되어 1e-6 이상).

## 한계

- 엔진의 한계가 그대로 적용됩니다([상장 파괴](../galerkin/phase_field_fracture2d.md)): 준정적, 미소 변형, P1, 적응 세분
  없음, 임계 하중 근처에서 느려지는 교대 최소화.
- 균열이 달리는 하중은 Griffith의 하중이 아닙니다. 모서리 균열이 있는 판에서 10 % 낮은 데서 28 % 높은 데까지 나왔고,
  [몫은 알려져 있습니다](../galerkin/phase_field_fracture2d.md#griffith-하중과의-차이). `"AT1"`과 작은 `length_scale`이 가장 가깝습니다.
- 구성 요소당 재료 하나; 곧은 초기 균열만(굽거나 갈라진 균열 없음); 하중계수 하나에 비례하는 하중(움직이는 경계장 없음);
  이력장 비가역성 없음; 평면 응력은 분할 `"none"`만.
- 비정렬 메시에 묶은 균열 띠는 양쪽으로 요소 하나에서 둘 폭이라 초기 균열 에너지가 Gc a보다 큽니다(예제에서 1.41배).
  균열이 놓인 곳을 세분하십시오.
- `refine near initial_cracks` 메시 키는 없습니다: 예상 경로 위의 `segment` 특징과 그 거리 등급, 또는 자기
  `element_size`를 가진 영역으로 세분합니다.
- Studio에 없음.
