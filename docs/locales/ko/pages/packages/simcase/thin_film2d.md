# 얇은 막 문서(`flow.thin_film2d`)

[English](../../../../../packages/simcase/thin_film2d.md) | **한국어**

[문서 홈](../../index.md) · [simcase 개요](overview.md) · [문서 형식 0.3](document_format.md)

폭에 비해 매우 얇은 막을 Reynolds 방정식으로 풉니다. [`galerkin.thin_film`](../galerkin/thin_film.md)을 통해 공동이 있는 기름 막, 미끄럼이 있는 정상 기체 막, 진동하는 판 아래에서 눌리는
기체를 다룹니다. 힘은 전체 값(N)입니다.

```python
from simcase import Document, run, examples

r = run(Document.from_dict(examples.EXAMPLES["thin_film_journal_bearing"]))
r.bearing()                 # load, attitude angle, torque, Sommerfeld number, in SI
r.summary()["film_friction_force"]
```

제공 예제: [`thin_film_journal_bearing.json`](../../../../../../examples/simcase/thin_film_journal_bearing.json),
[`thin_film_thrust_pad.json`](../../../../../../examples/simcase/thin_film_thrust_pad.json),
[`thin_film_squeezed_plate.json`](../../../../../../examples/simcase/thin_film_squeezed_plate.json).

## 형상, 메시, 재료

버전 1 블록에 `2d` 구성 요소 하나를 씁니다. 위에서 본 막이거나 둘레를 따라 편 베어링 면이며, `mesh.element_size`로 메시를 만듭니다. `"depth": null`로 쓰십시오. 막의 두께는 간격이기
때문입니다. 배경에는 재료가 필요합니다. 빈(void) 형상은 구멍이고 그 테두리는 경계 `outer`입니다. 모든 재료는 상수 `dynamic_viscosity` 하나를 줍니다. `mass_density`는 모든 영역에 같은 값으로 주거나 아예 주지
않으며, 관성과 난류 검사에만 쓰입니다.

## 물리 키

| 키 | 막 | 뜻 |
|---|---|---|
| `film` | 모두 | `"liquid"`, `"gas"`, `"squeeze"`; 필수 |
| `gap` | 모두 | 아래 기록 가운데 하나; 필수 |
| `prescribed_pressure` | liquid, gas | `{경계: 압력}`, 하나 이상; 기체는 절대 압력 |
| `wall_velocity` | liquid, gas | `{"lower": [x, y], "upper": [x, y]}`; 빠진 벽은 정지. 간격은 공간에 고정됩니다 |
| `cavitation` | liquid | `"mass-conserving"`(기본값), `"reynolds"`, `"none"` |
| `cavitation_pressure` | liquid | `"none"`이 아니면 필수. `prescribed_pressure`와 같은 기준 |
| `prescribed_film_fraction` | liquid | `{경계: 0–1}`, 벽이 끌고 들어오는 기름이 찬 정도; `"mass-conserving"`에서만 쓰며, 압력이 `cavitation_pressure`보다 높은 경계에서는 1만 됩니다 |
| `absolute_pressure` | gas, squeeze | 주위 압력; 필수 |
| `slip_model` | gas, squeeze | `"none"`(기본값), `"first-order"`, `"veijola"` |
| `mean_free_path`, `accommodation_coefficient` | gas, squeeze | 미끄럼 모델과 함께; 둘째는 `"first-order"`에서만 |
| `displacement`, `frequency` | squeeze | 간격 전체가 변하는 진폭과 그 진동수; 필수 |
| `vented_boundaries` | squeeze | 주위 압력에 열린 경계의 목록; 필수 |

다른 막의 키는 무시하지 않고 거부합니다. 압력이 없는 경계는 막혀 있습니다(`I-DEFAULT-BOUNDARY`). 같은 메시 변을 지닌 두 경계 이름은 거부합니다.

| `gap.type` | 다른 키 | 간격 |
|---|---|---|
| `"uniform"` | `gap` | 어디서나 같음 |
| `"per_region"` | `gap_per_region: {영역: 간격}` | 재료 영역마다 하나: 계단 베어링 |
| `"linear"` | `gap`, `gradient: [gx, gy]` | 도메인 왼쪽 아래 모서리에서 `gap`, x 1 m당 gx, y 1 m당 gy를 더함 |
| `"journal"` | `radius`, `radial_clearance`, `eccentricity_ratio`, `smallest_gap_at` | `C (1 - e cos((x - x0)/R))` |

## 저널 베어링

**x의 방향.** x는 편 둘레, y는 축 방향입니다. 두 벽의 x 속도 합이 양수이면 막은 x가 커지는 쪽으로, 음수이면 작아지는 쪽으로 움직이며 둘 다 받습니다. `smallest_gap_at`은 축이 가장 가까워지는 x입니다.

**자세각**은 축에 걸린 하중에서 가장 좁은 간격까지이며 운동 방향이 양수입니다. 보통 베어링에서는 축이 어느 쪽으로 돌든 0과 90° 사이입니다. 하중은 막이 베어링을 미는 힘입니다. `load_along_line_of_centres`는 가장 좁은
간격 쪽, `load_across_line_of_centres`는 x가 커지는 쪽입니다.

**Sommerfeld 수**는 `S = mu N D L/W (R/C)^2`, 곧 압력 `P = W/(L D)`로 쓰면 `(mu N/P)(R/C)^2`입니다. N의 단위는 **초당 회전수**이며, x 속도의 합을 2πR로 나눈 값입니다. 한쪽 벽이 정지해 있으면 축의 회전수입니다.
D는 2R, L은 구성 요소의 y 길이, W는 그 하중입니다. 길이 중앙을 막은 반쪽 베어링도 같은 S를 줍니다. 영역마다 점성이 다르면 `null`입니다. 중심이 맞은 축처럼 하중이 반올림 수준에서 0이면 하중을 0으로 주고, 자세각과 Sommerfeld 수는 `null`입니다.

**온둘레 베어링에는 홈 선이 필요합니다.** 직사각형의 양 끝이 홈의 압력을 받습니다. 홈 없이 360°를 잇는 막은 문서로 쓸 수 없고, 엔진이 `periodic_tags`로 풉니다. 2πR보다 긴 구성 요소는 거부합니다. 1 % 미만으로 짧으면
의도하지 않았을 좁은 홈이 남으므로 경고합니다.

베어링에는 강성과 감쇠를 주지 않습니다.

## 눌리는 기체: 열린 변에서 세분

압력은 두께 `sqrt(p_a h^2 Q/(12 mu omega))`인 가장자리 층에서 주위 압력으로 떨어집니다. 이는 판 폭을 압착수의 제곱근으로 나눈 값입니다. 압착수가 1000 부근이고 판을 같은 셀 64개로 나누면 엔진의 감쇠가
**1–2 % 낮습니다**([엔진의 기준 G11](../galerkin/thin_film.md#검증)). 열린 경계의 메시 변이 이 층의 0.3배보다 길면 경고합니다. 그곳만 세분하려면 안쪽을 별도 형상으로 두고 남은 테두리에 더 작은 크기를 주십시오.

```json
"features": [{"name": "core", "type": "rect", "x": 0.06, "y": 0.06, "w": 0.88, "h": 0.88, "material": "air"}],
"mesh": {"element_size": "0.03 mm", "controls": [{"select": "background", "element_size": "0.004 mm"}]}
```

## 결과

`flow.thin_film2d-result-v1`, 배치 `thin-film2d-p1-v1`. `fields.npz`에는 메시, `pressure`(압착막에서는 복소수, `exp(-i omega t)`), 액체이면 `film_fraction`과 `cavitated`가 있습니다. 요약은 힘, 원점에 대한 모멘트,
두 벽의 마찰력, 경계별 유량, 액체 수지, 압력 범위, 끊어진 넓이의 비율을 줍니다. 저널에는 `bearing` 블록, 압착막에는 강성과 감쇠가 더해집니다. `validity`에는 엔진 경고의 근거가 되는 수가, `film_warnings`에는 실행의 모든 경고가 `{"code", "message"}`로 있습니다. 코드는 한계를 넘은 `validity`의 수, `lowest_pressure`, `edge_layer`, `nearly_closed` 가운데 하나입니다.

**액체막의 힘은 입력한 압력 기준의 0에서 셉니다.** 모멘트, 베어링의 하중, Sommerfeld 수도 같습니다. 게이지 압력으로 쓰면 축이나 패드가 받는 값입니다. 절대 압력으로 쓰면 막 넓이에 걸린 대기압이 더해집니다. 함께 제공하는
스러스트 패드는 게이지로 2161 N, 절대 압력으로 2415 N입니다. 한 바퀴를 다 덮는 베어링의 하중은 변하지 않지만, 일부만 덮는 베어링의 하중은 변합니다. 하중을 구할 때는 게이지 압력을 쓰십시오. 기체 막의 힘은 `absolute_pressure`에서 셉니다.

압력이 다른 두 경계가 만나는 모서리는 먼저 쓴 경계의 압력을 받습니다.

`"reynolds"`에서는 수지가 닫히지 않습니다. 이 조건이 끊어진 구역에서 액체를 만들기 때문입니다. `"veijola"`에는 마찰력이 없습니다.

## 비용

`thin_film2d.estimate(doc)`는 예상 절점 수(요소 크기 제곱당 약 2.1개)와 풀이 시간을 주며, 실행할 때 둘 다 출력합니다. 한계가 아니라 참고값입니다. 시간 식은 한 기계의 스레드 하나에서 절점 300–17,000개 메시로 맞췄습니다.
절점 16,000개에서 기름 막은 1.3초, 압착막은 0.4초 걸렸습니다.

## 검증

기준 T1–T13은 2026-12-23에 코드보다 먼저 등록했습니다. 시험: `tests/simcase/test_thin_film2d.py`.

| Id | 사례 | 기준 | 측정값 |
|---|---|---|---|
| T1 | 세 막, 공동·미끄럼 모델, 간격 기록에 걸친 문서 11개와 엔진 직접 호출 | 비트까지 같음 | 충족 |
| T2 | Lund·Thomsen의 홈 두 개 베어링, L/D = 1, 편심비 0.650, 문서 두 개 | S 3 %와 반올림, 방향 1°, 측면 유량 3 % | 0.32 %, 0.01°, 1.6 % |
| T3 | 정사각형 판, 압착수 10, Blech 급수 | 0.5 % | 0.12 % |
| T4 | 같은 막을 다른 단위로 | 1e-12 | 충족 |
| T5 | 경로를 밝힌 거부 53가지 | 문서만으로 정해지면 메시 전에 | 충족 |
| T6, T7 | 결과에 담긴 엔진 경고; 따로 계산한 저널의 수 | 1e-12 | 충족 |
| T8 | 세 예제: 수지와 저장한 필드 | 1e-10; 같음 | 충족 |
| T9 | 예제의 예상 절점 수; 시간은 보고만 | 30 % | 충족 |
| T11 | 압착수 1000: 폭의 1/64에서 경고, 테두리 1/256에서 경고 없음 | 그때 0.5 % | 충족 |
| T12 | 정확한 경계가 있는 기본 공동 모델: 긴 저널의 파단과 재형성 | 하중 1.2 × 요소 크기, 경계 2요소, 유량 0.5 % | 0.001 × 요소 크기, 0.22요소, 6e-6 |
| T13 | 두 운동 방향 | 1 % | 충족 |

**실행 뒤에 정했고 등록하지 않은 것:** 예상값의 요소 크기 제곱당 절점 2.1개는 예제의 크기를 포함한 메시 15개로 맞춘 값이므로 T9는 독립된 검사가 아닙니다. T11의 세분한 테두리는 시험 시간을 줄이려고 폭의 0.15에서
0.06으로 좁혔고, 둘 다 기준을 충족합니다. 가장자리 층 경고의 미끄럼 계수는 simcase 안에 썼습니다. simcase는 galerkin의 비공개 이름을 가져올 수 없기 때문이며, 시험이 엔진의 값과 같은지 확인합니다. `pressure`와
`cavitation_pressure`는 kPa, MPa, bar, psi도 받습니다.

T1은 문서가 오차를 더하지 않는다는 것만 보입니다. 물리의 근거는 [엔진 자체의 기준](../galerkin/thin_film.md#검증)입니다.

## 한계

- 정상 막과, 평행하게 움직이는 강체 판의 작은 조화 운동만 풉니다. 시간에 따른 막, 움직이는 간격 모양, 이은 변, 기울임 운동은 Python API에 있습니다.
- 흐름을 따라 요소 하나 안에서 간격이 13 % 넘게 바뀌면 경고합니다(`gap_change_per_element`). 힘과 유량이 5 % 넘게 틀릴 수 있기 때문입니다. 열린 변에서 다음 열린 변까지 요소가 12개쯤보다 적어도 그만큼 틀릴 수 있으나
  경고는 없습니다([엔진의 한계](../galerkin/thin_film.md#한계)).
- 구성 요소 하나, 상수 물성, 열 없음. 화면 없이(Python과 명령줄) 실행하며 Studio는 실행하지 않습니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
