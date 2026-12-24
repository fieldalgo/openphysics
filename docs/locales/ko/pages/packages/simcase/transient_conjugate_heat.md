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

문서의 키 순서는 아무것도 정하지 않습니다. 두 속도 이름이 공유하는 점은 정상 종류처럼 더 작은 속도를 가지므로 벽의 점은 멈춰 있고, 벽 옆의
입구는 유동 종류의 중점 보정으로 요구한 유량을 지킵니다(모서리의 변이 법선 방향으로 속도의 5/4를 나름). 0이 아닌
서로 다른 속도의 두 입구가 한 점에서 만나면 둘을 모두 이름 대며 거부하고, 값이 다른 두 지정 온도도 그렇습니다. 피하는
길은 이름 하나, 같은 값, 또는 한쪽이 다른 쪽과 만나기 한 셀 전에 끝나게 하는 것입니다. 열 관련 맵은 이름 순서로
읽습니다.

유체 영역은 있어야 하고 고체는 없어도 됩니다. 첫 study 시각의 지정 온도와 다른 초기 온도도 받습니다. 지정 값이
처음부터 적용되고 자유 절점은 초기장을 지키며, 첫 단계들이 실행에서 가장 큰 오차를 지므로
`physics.<name>.initial_temperature`의 `I-INITIAL-JUMP`가 가장 큰 차이를 알려 줍니다.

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
거기와 같이 적용됩니다.

유체에만 이름 붙인 입구는 정상 종류처럼 고체 위의 점을 자유롭게 둡니다. 거기 온도를 붙잡으면 선 하나를 통해 고체의
열을 빼내기 때문입니다. 2026-12-24 전에는 여기서 그렇게 했고, 정상 종류 페이지의 평판(20 mm/s로 흐르는 물 2 mm 아래
구리 1 mm, 아래에서 2e4 W/m²)이 0.5 mm 메시에서 14.9 K 대신 2.8 K 올랐습니다. 정상 종류의 `W-INLET-TEMPERATURE`와
`W-INLET-CONDUCTION`은 첫 시각 뒤의 모든 출력 시각에서, 그 시각의 온도와 거기서 끝나는 단계의 반력으로, 실행 전체의
척도 하나에 대어 판정합니다. 척도는 단계들의 열원, 저장, 엔탈피 유출과 출력 시각의 경계 이름별 벽 열 가운데 가장 큰
값입니다. 메시지는 비율이 가장 큰 시각을 적습니다. 차가운 물에 뜨거운 물을 들이는 시작은 첫 단계들에서 입구로 열을
전도하지만, 실행의 척도에 대면 한계보다 작습니다(테스트의 채널에서 0.05 s에 0.4 %). 엔진의 경고는 `physics.<name>`에 자기 코드로 붙습니다. `W-HEAT-CAPACITY-RANGE`(1e2~1e7
J/(m³ K) 밖의 체적 열용량), `W-TEMPERATURE-EXCURSION`(출력 시각의 온도가 자료가 허용하는 범위를 벗어남, 진동일
가능성이 큼), `W-LOAD-RESOLUTION`, `W-ADVECTED-REGIONS`입니다. 문서의 하중은 시간에 따라 일정하고 유동은 고체에서
0이므로, 뒤의 둘은 엔진을 직접 부를 때에만 나옵니다. 어느 표에도 없는 종류의 경고는 그 이름과 함께 `W-ENGINE`으로
옵니다. `run --strict`는 이들 각각에서 실패하고,
`physics.<name>.accept`가 각각을 인정합니다.

## 검증

종류를 쓰기 전(2026-12-24)에 등록했고, 각 테스트는 그 코드 전에는 실패했습니다. K1~K7은 그 글로 판정했습니다.
검토 뒤의 보정 1이 K1b, K9, K2의 허용치, K4의 거부, K5의 `W-ENGINE` 경우, K6의 가장 큰 합계를 더했고, K1~K7을
실행한 뒤, 그 자신의 경우를 실행하기 전에 등록했습니다.

| 기준 | 관문 | 측정 |
| --- | --- | --- |
| K1 실행은 엔진 호출과 같다: K1 채널, P1과 P2, 모든 출력 시각의 온도를 테스트에서 적은 인자로 부른 `solve_transient_conjugate_heat`와 비교 | 비트 단위 | 비트 단위 |
| K1b mm, °C, 분, W/cm³로 쓴 문서, 견인력으로 흐르는 유동을 테스트에서 SI 숫자를 손으로 적어 부른 엔진(유동도 테스트가 풂)과 비교 | 비트 단위; 평균 속도 1 mm/s 초과 | 비트 단위 |
| K2 긴 실행(t_end = 20 L²/α_min = 557.3 s, L = 2 mm 물 틈, α_min은 물의 값)이 같은 문서의 `thermal.conjugate2d`에 닿는다, P2, 상대 허용치 1e-4와 1e-6 | 최대 \|ΔT\| ≤ 정상 상승의 1e-3 | 11.0 K의 4.10e-11과 4.02e-11 |
| K3 유동 키가 이름 붙이지 않은 유체 경계는 벽이다 | 그 위 \|u\| ≤ 1e-12 max \|u\|; 입구 = 출구(1e-9); `I-DEFAULT-BOUNDARY` | 충족 |
| K4 입구와 벽 둘의 모든 순서, 열 맵의 두 순서 | 입구 유량 = 요구 유량(1e-9, 중점 보정 포함); 온도 비트 단위 | 충족. 정상 종류의 적힌 순서로는 온도가 최대 2e-5 K 다름 |
| K4 속도가 다른 두 입구, 값이 다른 두 온도가 한 점에서 만남 | 어느 키 순서에서도 둘을 이름 대며 거부 | 충족 |
| K5 엔진 경고마다 코드가 있고 `accept`가 인정한다 | 가능한 곳은 코드마다 문서 하나 | `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION`은 문서로, 나머지 둘은 표 항목으로 |
| K6 실행 합계가 닫히고 구간별 합과 같다 | 닫힘 ≤ 가장 큰 합계의 1e-9 | 4.7e-11(테스트의 0.5 mm 메시); K2 실행에서 2.2e5 J/m의 5.7e-11(저장된 열 651 J/m) |
| K7 거부할 키, 정상 study, 빠진 초기 온도나 열용량(재료 이름) | 이름을 대며 거부 | 충족 |
| TC1 정상 종류 입구 테스트의 평판, 0.5 mm, P2, 마지막 단계의 저장이 실행의 가장 큰 열률의 1e-6 이하가 될 때까지(검토 뒤 보정과 함께 등록) | 가장 큰 상승 = `thermal.conjugate2d`의 값(그 1e-3); 엔진이 정상 종류의 붙잡는 온도를 씀; 고체 위 입구 점이 200 W/m의 1 % 미만을 가져감 | 둘 다 14.880934 K(3.6e-11); 자유도마다 같음; 0 W/m; 고치기 전 2.80 K |
| TC1 정상 종류의 입구 문서(`left` 붙잡음, 평판 둘, U자 굽이, 0.125 mm에서 2 mm/s), 정상 상태까지 | 같은 경로에 같은 `W-INLET-*`, `W-BACKFLOW-TEMPERATURE` 코드 | 충족; 2 mm/s 입구는 두 종류 모두 척도의 0.1003을 전도 |
| TC1 뜨거운 시작: 300 K 블록 채널에 320 K 물, 블록 가열 유무, 출력 0.05~30 s | `W-INLET-*` 없음 | 충족; 가장 큰 비율 1.5e3 W/m의 0.0037(0.05 s) |
| K9 정지한 물 20 × 2 mm, 바닥을 300 K에서 320 K로 올림, 단열 평판의 급수해와 비교, P2, 0.25 mm | 2, 5, 10 s에 모든 절점에서 계단의 1e-2 이하; 어느 절점도 300 K보다 그만큼 넘게 낮지 않음 | 1.3e-4, 1.0e-4, 2.1e-5; 최솟값 300.0 K |

상대 닫힘은 실행 합계 가운데 가장 큰 값으로 나눕니다. 모든 합계가 반올림 수준이면(주고받는 것이 없으면) 반올림을
반올림과 비교하는 것이므로, 그때는 절대값 `balance_closure_per_depth`를 읽으십시오.

확인하지 않은 것: 엔진 페이지에 있는 것 이상의 메시 수렴, 시간에 따라 바뀌는 하중(문서는 상수만 담음), 유동과 함께
움직이는 고체, 이 문서를 열지 않는 Studio.
