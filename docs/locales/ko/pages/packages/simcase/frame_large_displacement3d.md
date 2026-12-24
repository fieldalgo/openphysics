# 대변위 3D 골조(`mechanics.frame_large_displacement3d`)

[English](../../../../../packages/simcase/frame_large_displacement3d.md) | **한국어**

[문서 홈](../../index.md)

이 문서 유형은 절점 하중의 λ배를 받는 3D 골조의 정적 경로를 큰 변위와 큰 회전, 작은 변형률로 따라갑니다. Python 없이
[`galerkin.frame3d.solve_frame_3d_nonlinear`](../galerkin/frame3d.md#기하-비선형-정해석)로 풉니다. 경로는 하중 제어나
호장법으로 따라가며, 경로 위의 극한점과 분기점을 찾아 나열합니다.

| 유형 | 엔진 | 해석 |
|---|---|---|
| `mechanics.frame_large_displacement3d` | `solve_frame_3d_nonlinear` | 정적 경로 λ q, 큰 변위와 회전 |

골조는 [3D 골조](frame3d.md)(`mechanics.frame3d`)의 `geometry.frame` 블록입니다. 이름 붙은 절점·단면·부재를 같은 코드로
읽고 만들므로, 같은 블록은 글자 그대로 같은 절점과 부재가 됩니다. `simcase.run`과 명령줄이 실행하고,
Studio의 [3D 골조 화면](workspace.md#3d-골조)이 진행 상황, 상태 슬라이더, 상태마다의 안정성, 하중-변위 곡선과 함께
경로를 실행합니다.

## 하는 것과 하지 않는 것

- **하중은 방향을 유지합니다.** 절점 힘은 모두 사하중입니다: 경로 내내 전역 방향을 지키며 λ배가 됩니다.
  **종동 하중은 없습니다**(부재와 함께 도는 압력이나 힘).
- **모멘트는 평면 모델에서만 받습니다.** 절점 모멘트는 고정된 전역 축에 대한 모멘트이며, 모델이 평면일 때만 받습니다:
  모든 절점이 한 평면에 있고, 힘은 그 평면 안에, 모멘트는 평면에 수직으로, 모든 보의 방향은 평면 안이나 평면에
  수직입니다. 평면이 아닌 모델의 모멘트는 풀기 전에 엔진의 말로 거부합니다: 평면 모델의 고정축 모멘트만 지원하며,
  **반접선 모멘트는 이 판에 없습니다**.
- **재료는 선형 탄성으로 남습니다.** 응력이 얼마이든 항복은 모델링하지 않습니다. 요약은 단면점에서 가장 큰 섬유 응력을
  알립니다. 부재의 재료가 `yield_stress`를 주면, `W-YIELD-EXCEEDED`가 응력이 이를 처음 넘는 상태와, 그 상태에서 항복
  응력을 가장 많이 넘는 부재를 그 응력, 그곳에서 항복을 넘은 다른 부재와 함께 가리킵니다: 그 상태를 지난 경로는 그
  재료에서 물리적이지 않습니다(재료가 항복했을 것입니다). 보는 단면점에서 확인합니다. 축력만 받는 트러스 막대는
  |N/A|로, 단면점이 없는 단면의 보도 |N/A|로 확인하며, 이는 굽힘을 뺀 하한입니다(경고가 그렇게 말합니다).
- **이 종류에 없는 것:** **끝 해제**는 없습니다(부재의 `released`는 그 부재에서 거부). **부재 하중**(선 하중, 부재 안
  집중 하중), **스프링**, **지정 변위**, **중력**, **온도** 하중도 없습니다. 각각을 이름으로 거부하며(`E-KEY-UNKNOWN`,
  이 종류의 말로), 선형 [`mechanics.frame3d`](frame3d.md)는 모두 받습니다.
- 절점의 회전 성분 하나만 잡는 것은 거부합니다: 큰 회전에서는 어떤 회전 좌표도 구속하지 않습니다. 없음, 둘, 셋을
  잡으십시오.
- **분기점.** 경로는 분기점을 지나 주 경로에 머뭅니다: 가지 전환은 없습니다. 완전 기둥은 이 경로에서 곧게 남습니다.
  작은 옆 하중(불완전성)을 주면 좌굴한 경로가 보입니다. 요약은 분기점을 나열할 때 둘 다 말합니다. 전체 하중 아래의
  분기점(0 < λ_b < 1)은 `physics.<e>.nodal_loads`에서 `W-BIFURCATION-BELOW-LOAD`를 내고, 요약은 이를
  `bifurcation_below_full_load`로 줍니다. 이것은 `W-LOAD-ABOVE-LIMIT`가 아닙니다: 완전한 구조는 좌굴하지 않은 가지에서
  전체 하중을 견디지만, 그 가지는 λ_b 너머에서 불안정하고, 불완전성이 조금이라도 있는 구조는 λ_b 가까이에서 좌굴합니다.
  그래서 경고는 하중을 견디지 못한다고 말하지 않고 그렇게 말합니다.
- **하중 제어는 극한점을 지나지 못합니다.** 극한점을 넘는 단계는 실패하여 경로가 `E-PATH-STOPPED`로 멈추거나, 다른
  가지에 내려앉고 엔진이 이를 경고합니다(`W-PATH-JUMP`). 극한점을 지나려면 호장법을 쓰십시오.
- **호장법도 긴 단계에서는 다른 가지로 옮겨 갈 수 있습니다.** 긴 호장법 단계는 시작한 가지에서 다른 가지로 건너갈 수
  있으며, 엔진의 어떤 검사도 그러지 않았음을 증명하지 않습니다. 시험의 얕은 아치(경간 2 m, 높이 0.15 m, 현 20개)에서
  30 mm의 고정 단계는 상태 2 다음에 가지를 떠납니다: 그곳의 임계점은 위치를 정할 수 없고(`W-CRITICAL-POINT-UNPLACED`)
  경로는 λ ≥ 1에 이릅니다. 20 mm 단계의 아치는 결코 그러지 않습니다(극한점 하나, λ = 0.8931). 두 단계 크기가 맞는다고
  증명이 되지도 않습니다: 둘 다 틀린 가지에 있을 수 있습니다. 경로는 세 가지로 확인하십시오:
  - **끝 상태.** 불안정한 상태에서 끝나는 호장법 경로는 `W-PATH-END-UNSTABLE`을 내며(결과 참고), 요약의 `end_state`가
    끝이 안정한지 말합니다. 끝의 하중 계수까지 천천히 하중을 받은 구조는 불안정한 상태에 있지 않습니다. 그러나 불안정한
    끝이 맞을 수도 있고(내려가는 가지에서 멈춘 경로), 가지를 떠났다가 안정한 가지로 돌아온 경로는 이것으로 보이지
    않습니다. 자기 앞 상태로 돌아오는 경로는 `W-PATH-DOUBLED-BACK`을 냅니다(결과 참고): 기본 단계에서 시험의 아치(현
    20개, 10 kN)는 극한점을 지나 내려가다 다시 올라가고, 상태 84에서 극한점 앞의 상태들 사이로 돌아옵니다. 자기 상태로
    돌아오지 않고 다른 안정 가지로 옮겨 가는 경로는 어떤 검사에도 걸리지 않습니다.
  - **첫 극한점 아래의 하중 제어.** 첫 극한점까지 하중 제어는 하나뿐인 안정 가지를 따라갑니다. 그곳의 호장법 상태는
    그것과 맞아야 합니다.
  - **작은 `maximum`.** 작은 `maximum`(여기 아치에서는 몇 밀리미터)으로 경로를 다시 풀고 임계점과 끝 상태를
    비교하십시오.

  풀이 예: 정점에 12 kN과 그 1 %의 옆 하중을 받는 아치, `{"stop_load_factor": 1}`, `max_steps` 600. 기본 단계의
  경로는 λ = 0.7364, 0.8670, −2.1952의 극한점을 찾고, 음의 고유값이 3개인 상태에서 정점 u_y = −0.092 m로 λ = 1에서
  끝납니다: `W-PATH-END-UNSTABLE`. `maximum` 5 mm이면 0.7364와 −0.3924를 찾고, 뛰어넘은 아치의 안정한 상태에서
  u_y = −0.314 m로 λ = 1에서 끝납니다. 첫 극한점은 맞고 끝은 맞지 않으며, 경고가 어느 끝을 의심할지 말합니다.

## 문서

예제의 단면, 재료, 물리 항목입니다. `geometry.frame`에는 41개 절점(`base`, `c1` … `c19`, `knee`, `b1` … `b3`,
`load`, `b5` … `b19`, `support`, cm 단위)과 6 cm 부재 40개(`column1` … `column20`, `beam1` … `beam20`, 각각
`{"start": .., "end": .., "section": "lee", "material": "lee", "orientation": [0, 0, 1]}`)도 있습니다:

```json
{
  "sections": {
    "lee": {"shape": "general", "cross_section_area": "6 cm^2", "second_moment_of_area": ["2 cm^4", "2 cm^4"],
            "torsion_constant": "4 cm^4", "shear_correction_factor": [1, 1],
            "section_points": [["0 cm", "1 cm"], ["0 cm", "-1 cm"]]}
  },
  "materials": {"lee": {"youngs_modulus": "7.2 GPa", "poisson_ratio": 0.3}},
  "physics": {
    "frame": {
      "type": "mechanics.frame_large_displacement3d",
      "held": {"base": ["ux", "uy", "uz", "rx", "ry"], "c1": ["uz", "rx", "ry"],
               "support": ["ux", "uy", "uz", "rx", "ry"]},
      "nodal_loads": [{"node": "load", "force": ["0 kN", "-1 kN", "0 kN"]}],
      "path": {"control": "arc_length",
               "arc_length": {"initial": "7 cm", "maximum": "28 cm", "max_steps": 400,
                              "stop_displacement": {"node": "load", "component": "uy", "value": "-900 mm"}}}
    }
  }
}
```

(`held`는 절점 셋만 보였습니다. 파일은 나머지 모든 절점에서도 uz, rx, ry를 잡습니다.)

이것은 `examples/simcase/frame_lee_large_displacement.json`입니다: Lee 골조, 강절 무릎으로 이은 120 cm 기둥과 보,
기둥 밑과 보의 먼 끝은 핀, 하중은 무릎에서 24 cm. A = 6 cm², I = 2 cm⁴, J = 4 cm⁴, κ = 1, E = 720 kN/cm²(7.2 GPa로
씀: 레지스트리의 `youngs_modulus` 메뉴에 kN/cm²가 없음), ν = 0.3, 기준 하중 1 kN. 부재는 모두 6 cm, 다리마다 20개이므로
모든 절점이 문서 절점이고 면외 운동(uz, rx, ry)을 모든 절점에서 잡습니다. 경로는 하중 아래 절점이 90 cm 내려갈 때까지
호장법으로 가며, 두 극한점을 모두 지납니다. 약 3–5 s 걸립니다.

```python
from simcase import Document, run
lee = run(Document.load("frame_lee_large_displacement.json"))
lee.solved                                     # galerkin의 FrameNonlinearResult
lee.summary()["critical_points"]               # λ = 1.85466과 −0.93962의 두 극한점
lee.arrays()["displacement"]                   # (S, N, 3) m, 상태마다 한 행
```

### 물리 항목

| 키 | 뜻 |
|---|---|
| `held` | `{절점: ["clamped"] 또는 ["pinned"] 또는 성분}`, 0으로 잡음, `mechanics.frame3d`와 같음; 회전 성분 하나만은 거부 |
| `nodal_loads` | 전역 축의 `[{"node": n, "force": [..], "moment": [..]}]`, 절점마다 한 항목: 경로 λ q의 기준 하중 q. 필수, 0이 아님 |
| `path` | 필수: `{"control": "load", "load_factors": [λ₁, λ₂, ...]}` 또는 `{"control": "arc_length", "arc_length": {...}}` |
| `critical_points` | 임계점을 찾고 위치를 정함(없으면 `true`); `false`이면 요약의 `critical_point_search`와 실행의 첫 줄이 "none"이 아니라 "not searched"라고 말함 |

**하중 제어.** `load_factors`는 0보다 큰 하중 계수의 증가하는 목록이며, 10 000개까지 길이에 제한이 없고, 맨 JSON
숫자로 씁니다: `[0.25, 0.5, 0.75, 1]` 또는 `{"values": [0.25, 0.5, 0.75, 1]}`. 하중 계수는 무차원이므로 문자열
(`"0.5"`, `E-UNIT-UNKNOWN`)과 `unit`(`E-UNIT-NOT-ACCEPTED`)은 거부합니다. 각 계수는 앞서 수렴한 상태에서 Newton으로
풉니다. (이 판 전에는 맨 목록이 벡터 물리량의 짧은 벡터 형태로 값을 3개까지만 받았습니다. 그 제한은 이 종류의 칸의
결함이었으며 없어졌습니다.)

**호장법**(Crisfield의 원통형, 엔진의 스케일된 변위 노름: 병진은 그대로, 회전은 평균 부재 길이 L_c배).
`arc_length`의 키는 모두 선택입니다:

| 키 | 뜻 |
|---|---|
| `initial`, `minimum`, `maximum` | 길이: 첫 호 길이 단계와 그 한계 |
| `max_steps` | 최대 단계 수(없으면 100) |
| `desired_iterations` | 단계 크기가 Δs √(desired/iterations)를 따름(없으면 5) |
| `stop_load_factor` | 이 하중 계수를 처음 지나는 상태에서 멈춤 |
| `stop_displacement` | `{"node": n, "component": "ux" \| "uy" \| "uz", "value": 길이}`: 그 변위가 값에 처음 이르는 상태에서 멈춤 |

**호장법의 시작 값.** `initial`을 주지 않으면 엔진은 그 스케일된 노름으로 Δs₀ = 0.01 D ‖v₀‖/‖v₀‖_∞(v₀ = K₀⁻¹ q,
D는 절점을 둘러싼 상자의 대각선)에서 시작합니다: 첫 예측자가 가장 큰 스케일된 미지수를 골조 크기의 1 %만큼 움직이며,
q의 크기와 상관없습니다. `minimum`은 Δs₀/1000, `maximum`은 10 Δs₀이고, 현이 경로의 접선과 0.25 rad보다 크게 꺾이는
단계는 절반 길이로 다시 풉니다. 엔진의 첫 기본값 min(0.1 ‖K₀⁻¹ q‖, 0.05 L_c)은 **시험 계산 뒤에 고른** 것이었고(더 큰
시작 값으로 두 막대 트러스가 한 단계에 두 극한점을 건너뜀), q의 크기에 따라 커져서 바뀌었습니다. 비율 0.01, 상자 대각선,
0.25 rad도 측정 뒤에 골랐습니다(엔진 기록의 사후 결정; [엔진 쪽](../galerkin/frame3d.md) 참고). 예제는 `initial`과
`maximum`을 직접 줍니다. 멈춤 조건을 지나는 단계는 그 조건에 맞춰 줄이므로 마지막 상태가 목표 위에 있습니다.

**풀기 전에 각자의 칸에서 거부:** 선형 유형의 키(`member_loads`, `springs`, `prescribed`,
`gravitational_acceleration`, `station_count`, `mode_count`: `E-KEY-UNKNOWN`), 해제(`geometry.frame.members.<m>.released`
에서 `E-CONTRACT`), 회전 하나 잡기(`physics.<e>.held.<절점>`에서 `E-CONTRACT`), 평면이 아닌 모델의 모멘트(그 모멘트, 또는
평면을 깨는 힘이나 부재 방향에서 `E-CONTRACT`), 증가하지 않거나 0보다 크지 않은 하중 계수(`path.load_factors[k]`에서
`E-DOMAIN`), 하중 제어의 `arc_length`나 호장법의 `load_factors`(`E-CONTRACT`), 알 수 없는 호장법 키(`E-KEY-UNKNOWN`),
`initial`보다 큰 `minimum`이나 `maximum`보다 큰 `initial`(`E-DOMAIN`), 블록에 없는 멈춤 절점(`E-SELECTION-UNKNOWN`),
`held`가 잡은 성분의 멈춤 변위(0에 머묾: `path.arc_length.stop_displacement.component`에서 `E-CONTRACT`),
절점 하중 없음(`E-KEY-MISSING`), 0 하중(`E-DOMAIN`).

**경로가 시작하기 전에 엔진이 거부:** 메커니즘이거나 충분히 지지되지 않은 골조는 `solve_frame_3d`의 말과 절점으로 이름
붙인 자유 운동과 함께 거부합니다(`E-CONTRACT`; 푼 것이 없으므로 남기는 것도 없음). 경로 위 수렴 상태에서 접선이 특이해지면
경로가 멈춥니다(`E-PATH-STOPPED`, 아래).

**요소가 적은 압축 보.** 어떤 상태에서 보가 압축을 받고, 그 곧은 줄(한 직선 위에서, 두 부재만 만나는 절점으로 끝과 끝을
이은 보들)의 galerkin 요소 수가 `galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER`(4)보다 적으면
`geometry.frame.members.<m>`에서 `W-COARSE-COMPRESSED-MEMBER`를 냅니다. 4는 엔진이 좌굴·극한 하중을 1 % 안에서 얻는 데
잰 수입니다. 예제의 다리는 20개짜리 줄입니다. 한 문서에는 이 경고가 하나만 나옵니다: 요소가 적은 줄이 여럿이면 첫
줄에서 모두를 요소 수와 함께 이름 붙입니다. 곧은 현으로 그린 굽은 부재(다각형 아치)는 현마다 따로 한 줄로 세므로,
경고는 현들이 함께 그 좌굴을 풀어내는지 알 수 없습니다. 현을 4개로 나눈 것과 비교하십시오.

**크게 휘는 부재도 요소가 여럿 필요하며, 이를 알리는 경고는 없습니다.** 끝에 부재를 가로지르는 사하중을 받는 캔틸레버
엘라스티카(PL²/EI = 10, 끝이 82° 돎)에서 끝 처짐은 부재당 요소 하나로 엘라스티카보다 3.8 % 작고, 둘로 0.5 %, 넷
이상으로 0.1 % 안입니다(시험의 기둥, 2 m, 50 mm 정사각 강재, 하중 단계 20개; 엘라스티카는 Mattiasson의 늘어나지 않는
0.81061 L). 크게 도는 부재는 4개 이상으로 나누십시오. (사후 결정: 여기서 경고할지는 이를 잰 뒤에 정했으며, 경고 규칙은
재지 않았습니다.)

## 결과

결과 형식은 `mechanics.frame_large_displacement3d-result-v1`, 배치는 `frame3d-path-v1`입니다. 실행은 `summary.json`,
`fields.npz`, `model.json`, `log.txt`를 저장합니다. S는 수렴한 상태 수(첫 상태는 λ = 0의 변형 전 상태), N은 절점(문서
절점 먼저), M은 galerkin 부재, C는 임계점 수입니다.

| 배열 | 모양 | 뜻 |
|---|---|---|
| `node_coordinates`, `member_connectivity`, `member_of_element` | (N, 3), (M, 2), (M,) | `mechanics.frame3d`와 같음 |
| `load_factor` | (S,) | 각 상태의 λ |
| `displacement`, `rotation` | (S, N, 3) | m과 rad, 전역 축; 회전은 경로를 따라 이어진 회전 벡터 |
| `reaction_force`, `reaction_moment` | (S, N, 3) | 잡은 성분의 N과 N m |
| `frame_transform` | (S, M, 3, 3) | 각 부재의 공회전 축(행 x̂, ŷ, ẑ) |
| `end_force`, `end_moment` | (S, M, 2, 3) | N과 N m: 절점이 각 부재에 가하는 힘과 모멘트, 시작 다음 끝, 부재의 공회전 축(엔진의 `end_forces` (S, M, 12)를 단위 하나씩의 두 배열로) |
| `maximum_normal_stress` | (S,) | Pa: 각 상태에서 가장 큰 섬유 응력 자리의 σ(단면점이 있는 단면이 없으면 없음) |
| `critical_point_load_factor`, `critical_point_kind` | (C,) | 경로 순서: λ와 `"limit"` 또는 `"bifurcation"` |
| `critical_point_displacement` | (C, N, 3) | m, 전역 축: 각 임계점의 절점 변위, 하중 계수처럼 그 구간 안에서 보간함(엔진의 `FrameCriticalPoint.displacement`) |
| `negative_eigenvalue_count` | (S,) | 1: 각 상태에서 대칭 접선의 음의 고유값 수(엔진의 개수; 0은 안정 평형, 그보다 크면 불안정). 계산하지 않았거나(`critical_points` false) 확인할 수 없는 곳은 −1 |

**요약**에는 다음이 있습니다:
- `control`, `complete`(경로가 멈추면 `stopped`도), `state_count`, `last_load_factor`, `full_load_reached`(λ ≥ 1인
  상태가 있음);
- `maximum_displacement`, 마지막 상태에서 가장 큰 |u|와 그 절점;
- 경로 순서의 `critical_points`: `kind`, `load_factor`, `after_step`(단계가 시작한 상태), `refined`(엔진의 허용 오차까지
  위치를 정함), `bracket`(마지막 구간 두 끝의 하중 계수와, 엔진의 스케일된 변위로 잰 그 `length`, m), 그곳에서 가장 많이
  움직이는 절점의 변위;
- `critical_point_search`: `"placed"`(호장법), `"not placed under load control"`(엔진이 하중 계수마다 지표를 확인하여
  `W-CRITICAL-POINT-PASSED`를 내지만 임계점의 위치를 정하거나 나열하지 않음), `"not searched"`(`critical_points`가
  false). 첫 줄은 임계점을 보이거나, 위치를 정했는데 없을 때만 `none`을, 아니면 이 말을 씁니다;
- `end_state`: 마지막 상태가 안정한지: `stability`는 `"stable"`(대칭 접선의 음의 고유값 없음), `"unstable"`,
  `"not determined"`(개수를 계산하지 않았거나 확인할 수 없음; 안정으로 세지 않음)이며, `state`와
  `negative_eigenvalue_count`(정해지지 않으면 null)가 함께 있습니다. 첫 줄도 같은 말로 끝나고, 노트(주제 `end_stable`,
  `end_unstable`, `end_not_determined`)가 영어와 한국어로 말합니다;
- `material_model`: `"linear elastic"`;
- `largest_fibre_stress`: 모든 부재, 두 끝, 단면점, 경로 전체에서 가장 큰 |σ| = |N/A + My z/Iy − Mz y/Iz|, 그 상태·하중
  계수·부재·절점·단면점과 함께. 엔진의 끝단력에서, `mechanics.frame3d`가 가장 큰 수직 응력에 쓰는 단면점에서 계산합니다.
  부재 하중이 없으면 모멘트는 부재를 따라 선형이므로 극값은 끝에 있습니다. 단면점이 있는 단면이 없으면
  `"not available"`이고, `largest_fibre_stress_not_available`이 단면점 없는 부재를 나열합니다;
- 경로의 첫 극한점이 전체 하중 아래에 있으면 `load_above_limit`, 분기점이 그러면 `bifurcation_below_full_load`(하중
  계수와 `after_step`), 그리고 `path_jumps`(아래);
- `notes`: 탄성 재료, 전체 하중 아래의 극한점, 분기점, 건너뜀, 건너뛰었을 수 있음에 대한 영어와 한국어 문장(`en`, `ko`);
- `engine_warnings`(엔진 자신의 메시지), 마지막 상태의 `reactions`.

**전체 하중이 극한점 너머에 있을 때.** 첫 극한점의 λ < 1이면 골조는 주어진 하중을 견디지 못합니다.
`W-LOAD-ABOVE-LIMIT`를 `physics.<e>.nodal_loads`에서 냅니다("This frame does not carry the load you gave it: the path
reaches a limit point at load factor λ_c (< 1) ..."). 경로가 나중에 λ = 1로 돌아와도 경고는 남습니다. 요약은 극한점 전의
가장 큰 하중 계수와 그 상태를 말하고, 극한점 뒤에 λ = 1에 다시 이르는 상태(호장법 경로의 뛰어넘기)나 계산한 경로에서
이르지 않음을 말합니다. 하중 제어에서는 극한점의 위치를 정하지 않습니다: 극한점을 넘는 단계는 경로를 멈추거나 건너뛰며,
엔진의 건너뜀 경고(단위 하중 계수당 증분이 앞 단계의 다섯 배, 또는 할선 검사의 "the path jumped")는 하중 계수마다 `physics.<e>.path.load_factors[k]`의 `W-PATH-JUMP`가 됩니다. 할선 검사의
경고만이 확인입니다: 그때 경고와 요약의 노트(주제 `jump`)는 λ_k에서 수렴한 상태가 다른 가지에 있다고 말하고 호장법을
권합니다. 증분 비율만으로는 의심입니다. 임계점 가까이에서 빠르게 물러지는 경로도 그렇기 때문입니다: 경고와 노트(주제
`possible_jump`)는 단계가 건너뛰었을 수 있으며 할선 검사는 연속으로 보았다고 말하고, 호장법과 비교하라고 권합니다.
(오일러 하중의 기둥에 1e-3의 옆 하중을 주고 하중 계수 0.5, 0.9, 1로 풀면 0.9와 1에서 비율 경고만 나옵니다. 그 상태는
호장법의 상태와 같고, 경로에 극한점이 없습니다.)

**엔진의 경고는 모두 진단이 됩니다.** 코드와 문서 경로가 붙으며, `engine_warnings`에도 엔진의 글이 남습니다:

| 엔진 경고 | 진단 | 경로 |
|---|---|---|
| 단위 하중 계수당 증분이 뛰었음, 또는 "the path jumped"(하중 제어) | `W-PATH-JUMP`, 하중 계수마다 하나 | `physics.<e>.path.load_factors[k]` |
| 임계점 지표가 바뀜(하중 제어: 극한점이나 분기점을 지났으나 위치도 종류도 정하지 않으므로 `critical_points`에 없음) | `W-CRITICAL-POINT-PASSED` | `physics.<e>.path.load_factors[k]` |
| 임계점의 위치를 정할 수 없음(호장법: 이분법이 엔진의 허용 오차 전에 멈춤) | `W-CRITICAL-POINT-UNPLACED`, 구간과 함께; 요약의 `critical_points[k].bracket` | `physics.<e>.path` |
| 멈춤 조건 전에 `max_steps`로 경로가 끝남(호장법) | `E-PATH-STOPPED`(아래) | `physics.<e>.path.arc_length` |
| `minimum`의 호장법 단계가 가지 연속성 검사를 통과하지 못함(현의 가운데 가까이에 상태가 없음) | `W-PATH-BRANCH-UNSURE`, 단계와 그 하중 계수와 함께: 단계가 가지를 바꾸었을 수 있음 | `physics.<e>.path` |
| 호장법 상태가, 경로가 떠났던 앞 상태 가까이로 돌아옴 | `W-PATH-DOUBLED-BACK`, 두 상태와 앞 상태의 하중 계수, 거리, 그리고 반 걸음으로 다시 푼 경로가 찾은 것과 함께(아래) | `physics.<e>.path` |
| 그 밖의 글 | `W-FRAME-ENGINE`, 엔진의 글 그대로 | `physics.<e>` |

이분법이 들어가지 못하는 임계점은 단계가 다른 가지로 건너갔다는 뜻일 수 있습니다: 더 작은 `maximum`으로 경로를 다시
풀고 비교하십시오.

**불안정한 상태에서 끝나는 호장법 경로: `W-PATH-END-UNSTABLE`**, `physics.<e>.path`에서. 호장법 경로가 멈춤 조건이나
전체 하중(λ ≥ 1)에, 변형 전 상태에는 없던 대칭 접선의 음의 고유값이 있는 상태로 이르면, 경고는 "마지막 상태가
불안정함: 이 하중을 받는 실제 구조는 그 상태에 머물지 않음. 경로가 가지를 바꾸었을 수도 있음"이라고 말하고(메시지는
영어), 상태·하중 계수·개수를 덧붙입니다. 결과가 틀렸다고 말하지는 않습니다: 불안정한 끝은 맞을 수 있습니다. 예를 들어
극한점을 지나 내려가는 가지에서 멈춘 경로입니다(시험의 8현 아치를 정점 변위 −80 mm에서 멈춤). 임계점을 찾았지만 끝의
개수를 확인할 수 없으면, 경고는 대신 마지막 상태의 안정성이 정해지지 않았다고 말합니다. 이 경고는 끝 상태만 봅니다:
가지를 떠났다가 안정한 가지로 돌아오는 경로에서는 나오지 않습니다. 하중 제어에서는 내지 않습니다: 그곳에서는 임계점을
지난 상태가 `W-CRITICAL-POINT-PASSED`를 냅니다.

**자기 앞 상태로 돌아오는 호장법 경로: `W-PATH-DOUBLED-BACK`**, `physics.<e>.path`에서. 엔진은 수렴한 호장법 상태 i마다,
3 상태 이상 앞이면서 상태 i에서 0.25 ds_i 안에 있는 앞 상태 j를 찾습니다(ds_i는 i에 이른 단계의 호장). 그 사이에 경로가
j에서 5 ds_i 이상 떠났어야 합니다. 거리는 엔진의 변위와 하중 계수의 척도 노름입니다((u, λ ‖K₀⁻¹q‖) 평면, 회전에는
평균 요소 길이를 곱함). 그런 j 가운데 가장 가까운 것을 경로마다 한 번 이름 짓습니다: "state i came back within … m of
state j at load factor λ_j after leaving it …: the path may have doubled back onto a branch it already followed, or
the equilibrium path may be a closed loop; check with a smaller path.arc_length.maximum"(경로가 이미 따라간 가지로
되돌아갔거나 평형 경로가 닫힌 고리일 수 있으니 더 작은 `maximum`으로 확인하라는 뜻). 이 검사는 수렴한 상태만 읽습니다:
어떤 상태도 바꾸지 않고 아무것도 분해하지 않습니다.

- **잡는 것.** 기본 호장의 시험 아치(현 20개, 10 kN, 상태 100개)는 상태 11 다음에 극한점을 두고, λ ≈ −0.48까지
  내려간 뒤 반대 방향으로 기울며 다시 올라가, 상태 84에서 상태 10과 0.6 mm 떨어진 곳에 이르고, 그 뒤 자기의 내려가는
  가지를 되짚습니다. 상태 84에서 경고하며, 0.25 ds(여기서 9 mm) 안의 상태 가운데 가장 가까운 상태 10을 이름 짓습니다.
  `maximum` 5 mm의 경로는 돌아오지 않으며(상태 1500개) 경고하지 않습니다.
- **잡지 못하는 것.** 자기 상태로 돌아오지 않고 다른 안정 가지로 옮겨 가는 경로(`W-PATH-END-UNSTABLE`은 끝이 불안정할
  때만 그것을 잡음), 그리고 모든 앞 상태에서 0.25 ds보다 멀리 머무는 귀환. 경로의 첫 귀환만 보고합니다.
- **함께 경고하는 것.** 스스로 출발점으로 돌아오는 진짜 닫힌 평형 경로도 경고하며, 메시지가 경로가 그럴 수 있다고
  말합니다. 얕은 12부재 별 모양 돔 몇몇의 작은 단계 경로(`maximum` 5 mm와 2.5 mm, 멈춤 없음)는 상태 280~750 뒤에 첫
  상태들의 1 mm 안으로 돌아와 경고합니다. 되돌아갔다가 나중에 제 가지로 다시 들어가는 경로도, 작은 단계의 경로와 같은
  곳에서 끝나더라도 경고합니다: 개발용 아치 72개 가운데 하나(높이 0.20 m, 12 kN, 옆 1e-3, 현 12개)에서 기본 경로는
  상태 92에서 자기 상태 12의 9.5 mm 안으로(상태 98에서는 상태 32의 0.9 mm 안으로) 돌아오고, 그래도 λ = 1에서 5 mm
  경로와 같은 정점 위치로 끝납니다. 돔의 경로가 돌아오는 곳의 음의 고유값 수(3)는 돌아간 상태의 수(0)와 달라 같은
  평형 상태가 아니므로, 다시 풀지 않습니다(아래).
- **하중 제어**는 경고하지 않습니다: 하중 계수는 문서가 주는 것이고 증가해야 하므로, 하중 제어 경로는 스스로 돌아오지
  않습니다.

**되돌아감 뒤에 반 걸음으로 다시 풀기.** 검사가 걸리면 `W-PATH-DOUBLED-BACK`은 언제나 나오고, 다시 풀기는 찾은
것을 더할 뿐입니다. i의 음의 고유값 수가 j의 수와 다르면(또는 어느 하나가 정해지지 않았으면) 둘은 같은 평형 상태일 수
없으므로 다시 풀지 않습니다: 경고는 "No rerun with half the step was made: the negative-eigenvalue count at state
i (…) is not the count at state j (…)"로 끝납니다. 그렇지 않으면 엔진은 걸음을 반으로 줄여 경로를 처음부터 다시
풉니다: `initial`, `minimum`, `maximum`은 첫 풀이가 상태 i까지 쓴 호장(첫 호장, 최솟값, 돌아오기까지의 가장 큰
호장)의 절반이고, 최대 2 i 상태까지이며, 나머지 옵션은 준 그대로입니다. 먼저 한 줄을 기록하며 실행 기록에 나옵니다:
"arc-length state i came back to state j; rerunning with half the step to see whether it comes back there too".
그러면 경고는 다시 푼 경로가 찾은 것으로 끝납니다. 시험 아치에서는 "A rerun with half the step reached 168 states
without coming back (the rerun cost … factorizations and 169 states)"입니다. 다시 푼 경로도 같은 수로 상태 j의
0.25 ds_i 안으로 돌아오면 "…: the path may be a closed loop of the equilibrium path; this does not prove it"로
끝납니다.

- **경고가 남는 까닭.** 참 경로를 아는 골조에서 닫힌 고리가 확인된 적이 없습니다. 5 mm 경로가 돌아오지 않는 높이
  0.15 m, 옆 1e-3, 현 20개의 아치(11–14 kN)에서, 앞선 판은 다시 풀 걸음을 돌아온 뒤의 걸음까지 넣은 경로 전체에서
  잡았습니다. 그래서 상태 84의 같은 귀환(상태 10으로)을 600 걸음에서는 닫힌 고리, 100 걸음에서는 되돌아감이라 하고
  경고를 뺐습니다. 돌아오기까지의 걸음만 쓰면 네 하중 모두 100 걸음과 600 걸음에서 결과가 같습니다: 다시 푼 경로는
  돌아오지 않고 멈춤 조건에 이릅니다. 경고 대신 나오던 정보는 이 바뀜과 함께 거두었습니다.
- **비용.** 다시 풀기는 검사가 걸리고 수가 같을 때만 하며, 그때는 경로를 한 번 더 푸는 만큼, 또는 그 이상(반 걸음으로
  최대 2 i 상태) 들 수 있습니다. 검사가 걸린 23개 경로에서, 수를 먼저 보기 전에 잰 값으로, 첫 풀이 시간의 0.29–2.1배
  (중앙값 0.79), 분해 760–12 800번이 들었습니다. 23개 가운데 7개는 수가 달라 이제 다시 풀지 않습니다. 검사가 걸리지
  않는 경로는 더 들지 않습니다. 돌려주는 상태는 첫 풀이의 상태와 비트까지 같습니다.
- **끄기.** 문서 키로는 끌 수 없습니다. 엔진의 옵션으로 끕니다
  (`galerkin.frame3d.solve_frame_3d_nonlinear(..., confirm_returns=False)`). 그러면 `W-PATH-DOUBLED-BACK`이 반 걸음
  재계산을 하지 않았다고 말합니다.
- **한계.** 다시 푼 경로도 돌아왔다 해도 반 걸음에서 똑같이 일어나는 되돌아감일 수 있습니다: 메시지는 "닫힌 고리일 수
  있다"고 할 뿐 "닫힌 고리다"라고 하지 않습니다. 다시 푼 경로의 상태는 남기지 않습니다. 준 옵션을 반으로 줄이면 시험
  아치의 경로는 그대로이므로(첫 걸음을 어차피 줄이고 최댓값에 닿지 않음), 첫 풀이가 쓴 걸음을 반으로 줄입니다.

**경로의 자기 상태와 어긋나는 극한점: `W-LIMIT-POINT-CONTRADICTED`**, `physics.<e>.path`에서. 임계점을 찾은 호장법
경로가 끝나면, 이 종류는 저장된 상태를(풀이도 분해도 없이) 자리 잡은 극한점과 경로 순서대로 읽습니다:
- **극한점 사이.** 자리 잡은 극대와 그 옆에 자리 잡은 극소(또는 그 반대) 사이의 모든 상태는 하중 계수가 두
  극한점의 하중 계수 안에 있어야 합니다. 허용치는 1e-9 max |λ|에 두 구간의 하중 계수 폭 가운데 큰 것을 더한
  값입니다. 연달아 자리 잡은 극대 둘 사이에서는 큰 쪽 이하, 극소 둘 사이에서는 작은 쪽 이상이면 됩니다. 극대 둘
  사이에는 자리 잡았든 아니든 극소가 있으므로 그곳의 내려감은 어긋남이 아니지만, 둘보다 높은 상태는 엔진이 놓친
  셋째 극대입니다. 마지막 극한점 뒤에서 λ는 그
  쪽에 머뭅니다(극대 뒤에는 그 값 이하, 극소 뒤에는 그 값 이상). 첫 극한점 앞에서는 그것이 극대이면 그 값 이하입니다.
  극한점의 하중 계수가 그것이 놓인 두 상태의 평균 이상이면 극대입니다.
- **아무것도 없는 곳의 꺾임.** λ가 방향을 바꾸는(Δλ의 부호가 바뀌는) 상태에서, 앞 상태부터 뒤 상태까지 음의 고유값
  수와 det K의 부호가 바뀌지 않았고 그 두 걸음에 자리 잡은 극한점이 없으면, 거꾸로 돌아선 것입니다.

어느 쪽이든 경로마다 한 번, 첫 상태를 이름 지어 경고합니다. 둘 다 찾으면 둘 다 말합니다. 높이 0.2 m, 현 12개,
12 kN, 옆 1e-3의 아치를 200 걸음 안에 λ = 1에서 멈추면, 극한점은 0.97216706(상태 12 뒤)과 −0.51776057(상태 122
뒤)에 자리 잡지만, λ는 상태 61과 91에서 수와 부호가 그대로인 채 꺾입니다: "state 61 (λ -0.520998) lies below the
limit point at -0.51776057 placed after state 122; also, λ turns at state 61 (…) with no change of the critical-point
indicators …: the path reversed its direction or a limit point was missed". 검사는 저장된 상태만 읽습니다: 켜도 꺼도
모든 상태가 같습니다.
- **한계.** 엔진이 지표를 놓친 진짜 극한점(한 걸음 안에서 고유값 둘이 0을 지남)에서의 꺾임도 이 경고를 냅니다.
  메시지는 "reversed its direction or a limit point was missed"라고 말합니다. 자리 잡은 극한점이 없는 경로는 꺾임만
  검사합니다. 호장법과 임계점(`critical_points` 참)이 있어야 합니다: 하중 제어에서 λ는 문서가 줍니다. 자리 잡은
  극대와 극소 사이에서 극소와 극대가 함께 자리 잡지 않으면, 참 상태가 두 경계 밖에 있어 경고가 거짓이 됩니다. 두
  극한점 사이의 분기점이 그런 일을 만들 수 있습니다. 마지막으로 자리 잡은 극한점 뒤에서는 다른 극값이 더 없다고
  여기므로, 그곳에서 놓친 극값은 여전히 경고합니다("or a limit point was missed").
- **같은 종류의 극한점에 대한 규칙을 어디까지 시험했나.** 새 돔과 아치의 보류 기준 경로 68개에서 판정했지만, 그
  가운데 같은 종류의 극한점이 연달아 놓인 경로는 하나도 없었습니다: 그 경우를 위한 관문(극대 둘이나 극소 둘이 연달아
  놓임, 아래의 정보, 자리 잡은 극한점을 하나씩 지우는 시험)은 아무것도 판정하지 못했습니다. 이 규칙은 만든 상태와
  개발용 경로에서만 시험되었습니다: 앞선 규칙이 거짓 경고를 낸 돔 기준 경로 넷과, 아래의 정보를 내는 시험 아치들.

**자리 잡지 않은 극한점: `I-LIMIT-POINT-UNPLACED`**(정보), `physics.<e>.path`에서. 같은 종류의 극한점 둘(극대 둘,
또는 극소 둘)이 연달아 자리 잡으면 그 사이에 경로가 자리 잡지 않은 극값이 있고, 그곳에서 극한점 목록이 빠집니다.
극대 둘 사이에서 분기점을 지나는 돔의 경로가 그렇습니다. 이 종류는 그런 첫 짝을 경로마다 한 번, 그 사이의 가장
낮은(높은) 상태와 함께 이름 짓습니다. 상태 2와 8 뒤에 극대가 자리 잡은 만든 경로에서는 "between the limit points
placed after states 2 and 8 the load factor falls to 0.19 (state 5): a minimum there is not placed"라고 말합니다. 위와 같이 저장된 상태만 읽으며, 그 극값을 자리 잡게 하려면
더 작은 `path.arc_length.maximum`을 쓰라고 말합니다.

**멈춘 경로: `E-PATH-STOPPED`**, `mechanics.finite_strain_plasticity3d`와 같습니다. 엔진이 한 단계를 끝내지 못하거나,
호장법이 멈춤 조건 전에 `max_steps`를 다 쓰면, 실행은 `E-PATH-STOPPED`로
`simcase.mechanics_nonlinear3d.PathStoppedError`(`DocumentError`)를 **냅니다**:
- 하중 제어에서는 `physics.<e>.path.load_factors`, 호장법에서는 `physics.<e>.path.arc_length`에서;
- 메시지는 마지막으로 수렴한 하중 계수, 목표(다음 하중 계수, 또는 멈춤 조건 `stop_load_factor`, `stop_displacement`,
  `max_steps`), 엔진의 이유를 말합니다;
- `partial`은 수렴한 상태(적어도 변형 전 상태)의 결과입니다: 요약에 `complete: false`와 `stopped`(`at_load_factor`,
  `target`, `reason`)가 있고, 배열은 엔진 오류의 경로와 비트까지 같으며, `save()`는 모든 파일을 씁니다;
- 피클로 옮겨도 남지만 `partial`은 없어집니다. `simcase run`은 부분 결과를 쓰고 상태 2로 끝납니다.

극한점의 위치를 정하기 전에 실행이 멈추면 `E-PATH-STOPPED`만 냅니다.

**진행 상황, 그리고 호출한 쪽이 끝낸 경로.** `run(doc, on_event=callback)`은 수렴 상태마다(k = 1, 2, ...)
`{"event": "state_converged", "state": k, "load_factor": λ}`로 `callback`을 부릅니다. 있든 없든 경로는 같습니다.
콜백이 비어 있지 않은 문자열을 돌려주면 경로가 그 상태 다음에 끝납니다. 실행은 위와 같이 그 문자열을 이유로
`E-PATH-STOPPED`를 내고, 엔진의 `stop_reason`은 `"caller"`입니다. 경로의 마지막 상태에서는 반환값을 무시합니다.
[run의 진행 이벤트](overview.md#python에서-사용) 참조.

## 검증

구현 전에 등록하고 수정안 1을 더했습니다. Linux x86_64, Python 3.12.3, NumPy 2.5.4, 스레드 하나, OpenBLAS Haswell과
SkylakeX 커널; 두 커널의 판정은 같았습니다. 시험: `tests/simcase/test_mechanics_frame_large_displacement.py`와
`..._paths.py`.

| 관문 | 확인 | 기준 | 측정 | 판정 |
|---|---|---|---|---|
| L1 | 문서마다 같은 SI 입력으로 직접 부른 `solve_frame_3d_nonlinear`와 비교(예제와 3D 사례는 시험에서 입력을 만듦): 모든 배열과 임계점 | 비트까지 같음 | 같음(문서 9개) | 충족 |
| L2 | cm, kN, GPa의 Lee와 m, N, Pa 및 mm, N, MPa의 Lee | SI 입력이 비트까지 같으면 배열이 같음 | SI 입력이 비트까지 같음; 모든 배열이 같음 | 충족 |
| L3 | Lee: 두 극한점이 "limit", 엔진의 하중 계수; 위 극한점을 G12의 요소 80개 값 1.8546559와 비교 | 같음; 상대 ≤ 1e-3 | 1.85466059, −0.93962294; 2.5e-6 | 충족 |
| L4 | 극한점 너머의 전체 하중: 호장법의 두 막대 트러스와 2 kN의 Lee, 극한점을 넘는 하중 제어 | 요약의 문장; W-LOAD-ABOVE-LIMIT; 엔진이 주는 대로 W-PATH-JUMP 또는 E-PATH-STOPPED | 트러스: 극한 3.8108719e-4, 다시 이르지 않음; 2 kN Lee: 극한 0.92733, 상태 107에서 다시 λ = 1; 극한의 0.9배와 1.05배의 트러스: W-PATH-JUMP; λ = 2까지의 Lee: E-PATH-STOPPED | 충족 |
| L5 | 멈춘 경로(λ = 2까지 하중 제어의 Lee, 반복 한계를 10으로 강제) | `path.load_factors`의 E-PATH-STOPPED; 남긴 경로가 엔진 오류의 경로와 같음 | 상태 3개를 남김, 비트까지 같음 | 충족 |
| L6 | 풀기 전 거부, 코드와 경로로 | ≥ 12 | 18 | 충족 |
| L7 | 끝단력과 단면점에서 numpy로 계산한 가장 큰 섬유 응력; 정점의 0.5배와 2배 항복 응력에서 W-YIELD-EXCEEDED | 상대 1e-12; 두 경우 | 0(비트까지); 있음, 없음 | 충족 |
| L8 | 다른 골조 종류는 그대로: 그 시험과, 배포 예제 전체에 대한 단위 배치 동일성 | 같음 | 골조 시험: 커널마다 258개 통과; 단위 배치(3단계): 배포 예제 122개 중 122개 같음, 새 예제는 새것으로 보고 | 충족 |
| L9 | 추가한 기본 시험 시간 ≤ 60 s, 30 s 넘는 시험은 slow; 예제 실행 시간 | 기재대로 | 27.8 s(Haswell)와 29.6 s(SkylakeX) 추가, 가장 느린 시험 8.3 s, slow 없음; 예제 3.1–4.5 s | 충족 |
| L10 | 이 쪽과 영어 쪽이 이 종류가 하는 것과 하지 않는 것을 말함 | 둘 다 있음 | 있음 | 충족 |
| L11 | 엔진 관문의 3D 힘 사례(무작위 씨앗 방향의 보와 트러스 막대, 모멘트 없음)를 문서로 | 비트까지 같음 | 같음(상태 31개) | 충족 |
| L12 | `mechanics.frame3d`로 가는 다리: 전단 유연 보(Φ ≥ 2.5)와 트러스 막대 하나, 첫 임계 하중의 1e-4 | 상대 ≤ 1e-3(절점에 대한 최대 노름) | 7.0e-5 | 충족 |
| L13 | 첫 분기점을 지나는 호장법의 완전 기둥; 축 하중의 1e-3 옆 하중을 준 같은 기둥 | 분기점으로 나열; 두 문장(EN, KO); 옆 변위가 임계 하중을 지나며 커짐 | λ = 67.4502의 분기점; 완전 경로의 옆 변위 0; 옆 하중을 주면 단계마다 커지며 λ_cr을 지난 첫 상태에서 0.277 m | 충족 |

**사후 결정, L12.** 다리 골조는 경로에 극한점이 없으므로(호장법 시험 계산이 극한점 없이 λ = 5e5에 이름), 첫 임계 하중을
같은 골조의 `mechanics.frame_buckling3d` 첫 하중 계수 1.4364e5로 잡았습니다. 이 해석은 그 시험 계산 뒤, L12를 재기 전에
골랐으며 기준은 바꾸지 않았습니다.

**엔진의 경로 제어.** L4, L5, L13은 엔진의 경로 제어(건너뜀 경고, `stop_reason`, 호장법 단계)에 기댑니다. 위의 수치는
하중 제어 단계를 검사하고, `stop_reason`을 주며, 하중 크기와 무관한 호장법 기본값과 꺾임 한계를 쓰는 엔진의 것입니다.
