# 층류 유동 속 과도 공액 열전달(`thermal.transient_conjugate2d`)

[English](../../../../../packages/simcase/transient_conjugate_heat.md) | **한국어**

[문서 홈](../../index.md)

`thermal.transient_conjugate2d`는 고체와 유체를 지나는 열을 시간에 따라 풉니다. 문서는
[`thermal.conjugate2d`](conjugate_heat.md)의 문서에 과도 study를 더한 것입니다. `flow` 블록은 정상 종류와 똑같이
유체 영역에서 한 번, 정상으로 풉니다. 그 속도가 유체 속으로 열을 나르고, 모든 영역은 열을 전도하고 저장합니다.
열 해석은 모든 영역을 담은 한 메시에서 study 시각마다
[`galerkin.transient_conjugate_heat`](../galerkin/transient_conjugate_heat.md)로 합니다.

한계는 엔진과 정상 종류의 한계입니다. 물성은 일정하고, 층류는 시간에 따라 바뀌지 않으며, 부력은 없고, 경계 자료는
시간에 따라 일정하며, 평면 2D입니다. 그보다 많은 것을 요구하는 문서는 이름을 대며 거부합니다.

예제 [`examples/simcase/transient_conjugate_channel.json`](../../../../../../examples/simcase/transient_conjugate_channel.json):
두께 1 mm 알루미늄 벽 둘 사이에 높이 2 mm 물이 흐르고, 길이는 20 mm입니다. 310 K 물이 왼쪽에서 5 mm/s로 들어오고,
아래 벽으로 2e4 W/m²가 들어오며, 모든 것이 310 K에서 시작합니다. 출력은 0, 5, 20, 60 s이고, 0.25 mm 요소, P2로 약
16 s 걸립니다.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/transient_conjugate_channel.json"))
s = result.summary()
s["temperature_by_region"][-1]["lower"]["maximum"]    # 마지막 study 시각, {"value": ..., "unit": "K"}
s["energy"]["intervals_per_depth"]                    # 구간마다 저장되고 들어오고 실려 나간 열
```

## 키

[`thermal.conjugate2d`의 키](conjugate_heat.md#키)와 같고, 다음이 다릅니다.

| 키 | 뜻 |
| --- | --- |
| `study` | `{"type": "transient", "time": [...]}`: 출력 시각. 둘 이상이고 증가해야 합니다. `{"type": "single"}`은 거부합니다(그것은 `thermal.conjugate2d`입니다). |
| `initial_temperature` | 필수. 온도 하나, `thermal.transient2d`의 affine 객체(`type`, `reference_temperature`, `temperature_gradient`), 또는 영역마다 온도 하나(여러 영역이 공유하는 절점은 그 값들의 평균). |
| `time_stepping` | `"adaptive"`(기본값: 모든 study 시각에 닿는 오차 제어 TR-BDF2 단계, 각 단계는 출력 구간의 1/8 이하) 또는 `"fixed"`(study 구간마다 TR-BDF2 한 단계). |
| `relative_tolerance`, `temperature_tolerance` | 적응 단계의 엔진 오차 허용치. 없으면 엔진 기본값. |
| `materials.<m>.volumetric_heat_capacity` | 고체를 포함한 모든 재료에 필수. 여기서는 모든 영역이 열을 저장합니다. |

경계 자료는 각각 값 하나이고 시간에 따라 일정합니다. 시간 표는 거부합니다. 다음도 이름을 대며 거부합니다. 결과로 준
유동(`transient_flow`, `flow_result`), `breakpoint_times`와 `time_step_limit`(단계는 엔진이 정함), `restart`, 그리고
정상 종류가 거부하는 것(복사, 자연 대류, 부력, 난류).

문서의 키 순서는 아무것도 정하지 않습니다. 두 속도 이름이 공유하는 점은 정지한 이름(벽)을 먼저, 그다음 나머지를
받으며, 각 무리 안에서는 이름 순서입니다. 열 관련 맵도 이름 순서로 읽습니다. 정상 종류는 적힌 순서를 따릅니다(그
페이지에 적혀 있습니다).

## 결과

`run`은 `TransientConjugateRunResult`를 돌려줍니다. `flow`는 유체 부분 메시의 정상 유동 결과이고, `heat`는 엔진의
`TransientConjugateHeatResult`입니다. 요약에는 정상 종류의 유동 값 외에 다음이 있습니다.

- `study`: 시각, 단계 방식, 받아들인·버린·탐침이 자른 단계 수.
- `temperature_by_region`: study 시각마다 하나씩, 영역별 최솟값, 최댓값, 넓이 가중 평균.
- `energy`: 실행 전체 합계(저장된 열, 생성된 열, 지정 온도가 넣은 열, 열유속·대류·유동으로 나간 열), 그 닫힘, 그리고
  출력 구간마다 같은 합계.
- `temperature_excursion`과 `maximum_cell_peclet_number`.

`fields.npz`에는 모든 study 시각의 온도(`time`, 모양 (시각, 자유도)의 `temperature`), 유동의 속도와 압력, 셀 페클레
수가 들어 있습니다.

## 경고

정상 종류의 `W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-BACKFLOW-TEMPERATURE`, `W-PRESCRIBED-FLOW`는
거기와 같이 적용됩니다. 엔진의 경고는 `physics.<name>`에 자기 코드로 붙습니다. `W-HEAT-CAPACITY-RANGE`(1e2~1e7
J/(m³ K) 밖의 체적 열용량), `W-TEMPERATURE-EXCURSION`(출력 시각의 온도가 자료가 허용하는 범위를 벗어남, 진동일
가능성이 큼), `W-LOAD-RESOLUTION`, `W-ADVECTED-REGIONS`입니다. 문서의 하중은 시간에 따라 일정하고 유동은 고체에서
0이므로, 뒤의 둘은 엔진을 직접 부를 때에만 나옵니다. `run --strict`는 이들 각각에서 실패하고,
`physics.<name>.accept`가 각각을 인정합니다.

## 검증

종류를 쓰기 전(2026-12-24)에 등록했고, 각 테스트는 그 코드 전에는 실패했습니다.

| 기준 | 관문 | 측정 |
| --- | --- | --- |
| K1 실행은 엔진 호출과 같다: K1 채널, P1과 P2, 모든 출력 시각의 온도를 테스트에서 적은 인자로 부른 `solve_transient_conjugate_heat`와 비교 | 비트 단위 | 비트 단위 |
| K2 긴 실행(t_end = 20 L²/α_min, L = 2 mm, 물)이 같은 문서의 `thermal.conjugate2d`에 닿는다, P2 | 최대 \|ΔT\| ≤ 정상 상승의 1e-3 | 11.0 K의 4.0e-11 |
| K3 유동 키가 이름 붙이지 않은 유체 경계는 벽이다 | 그 위 \|u\| ≤ 1e-12 max \|u\|; 입구 = 출구(1e-9); `I-DEFAULT-BOUNDARY` | 충족 |
| K4 입구와 벽 둘의 모든 순서, 열 맵의 두 순서 | 입구 유량 = 요구 유량(1e-9); 온도 비트 단위 | 충족. 정상 종류의 적힌 순서로는 온도가 최대 2e-5 K 다름 |
| K5 엔진 경고마다 코드가 있고 `accept`가 인정한다 | 가능한 곳은 코드마다 문서 하나 | `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION`은 문서로, 나머지 둘은 표 항목으로 |
| K6 실행 합계가 닫히고 구간별 합과 같다 | 닫힘 ≤ 가장 큰 합계의 1e-9 | 4.7e-11(테스트의 0.5 mm 메시) |
| K7 거부할 키, 정상 study, 빠진 초기 온도나 열용량 | 이름을 대며 거부 | 충족 |

확인하지 않은 것: 엔진 페이지에 있는 것 이상의 메시 수렴, 시간에 따라 바뀌는 하중(문서는 상수만 담음), 유동과 함께
움직이는 고체, 이 문서를 열지 않는 Studio.
