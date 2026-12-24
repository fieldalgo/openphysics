# 2D 문서의 시간에 따른 자연 대류(`thermal.transient_buoyant2d`)

[English](../../../../../packages/simcase/transient_buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`thermal.transient_buoyant2d`는 층류 자연 대류의 시작과 시간 이력을 풉니다. 재료 영역의 유체가 자기 부력(Boussinesq)으로
움직이고 고체 영역은 전도하며, 유동과 온도를 걸음마다 함께 풉니다. 문서는 정상 상태 종류
[`thermal.buoyant2d`](buoyant_flow.md)의 문서에 과도 해석 study와 초기 온도를 더한 것이고, 엔진은
[`galerkin.transient_buoyant_flow`](../galerkin/transient_buoyant_flow.md)입니다: 유체 영역의 Taylor–Hood P2/P1 유동,
모든 영역의 P2 온도, 기본값 SUPG, 첫 걸음은 후진 Euler와 그 뒤 BDF2, 균일한 걸음, 정지 상태에서 시작.

한계는 엔진의 것이며 [한계](#한계)에 있습니다: 균일한 걸음, 초기 속도는 정지 상태뿐, 열유속·대류·속도·견인력·체적력은
시간에 일정. 그 이상을 요구하는 문서는 이름을 들어 거부합니다.

예제 둘:

- [`examples/simcase/transient_buoyant_cavity.json`](../../../../../../examples/simcase/transient_buoyant_cavity.json):
  20 mm 정사각 공기 공동, 왼쪽 벽 298.15 K, 오른쪽 벽 288.15 K, 293.15 K의 정지 상태에서 시작. 2.5 mm 요소에서 0.1 s
  걸음 30번으로 순환이 시작될 때까지 풀고, 0, 1.5, 3 s의 장(field)을 저장하며 측정점 둘(`hot_side` (2, 10) mm,
  `centre` (10, 10) mm)을 걸음마다 기록합니다. 3 s에 뜨거운 벽으로 0.542464 W/m가 들어오고 가장 큰 속력은 0.01869 m/s
  입니다. 약 6 s.
- [`examples/simcase/transient_buoyant_glazing_warmup.json`](../../../../../../examples/simcase/transient_buoyant_glazing_warmup.json):
  정상 상태 종류의 이중 유리(20 mm 공기층 둘과 4 mm 용융 실리카 유리판, 높이 100 mm), 283.15 K로 균일. 안쪽 면을
  study 시각마다 값 하나인 표로 20 s 동안 293.15 K까지 올리고(1.25 s 걸음 16번), 바깥 면은 283.15 K에 두며, 0, 5,
  10, 20 s의 장을 저장합니다. 유리판은 열을 저장하므로(physmat의 용융 실리카 밀도와 비열, 1.70 MJ/(m³ K)) 20 s에도
  283.15 K에서 0.11 K 안에 있고 바깥 면으로는 0.0012 W/m가 나갑니다. 20 s에 안쪽 면으로 2.85092 W/m가 들어오고 가장 큰
  속력은 0.05691 m/s입니다. 약 8 s.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/transient_buoyant_cavity.json"))
result.output_times                       # [0, 1.5, 3] s
result.field("velocity")                  # (3, n_f + e_f, 2) m/s, 그 시각들에서
s = result.summary()
s["series"]["inward_heat_rate_per_depth"]["left"]   # 걸음마다, W/m
s["series"]["probes"]["centre"]["temperature"]      # 시각마다, K
s["last_instant"]["maximum_speed"]                  # {"value": 0.01869, "unit": "m/s"}
```

## 키

형상, 재료, 정상 상태 종류의 `physics.<n>` 키는 [`thermal.buoyant2d`](buoyant_flow.md#키)와 같고, 그 거부와 검토 규칙도
같습니다(유동 조건이 없는 유체 경계, 같은 변의 두 이름, `dynamic_viscosity` 없는 기체, 닫힌 유체로의 순 유량, 온도가 다른
이웃 벽, Nusselt 배치). 바뀐 것:

| 키 | 뜻 |
|---|---|
| `type` | `thermal.transient_buoyant2d` |
| `initial_temperature` | 필수, 기본값 없음. 온도 하나(`"293.15 K"`); [`thermal.transient2d`](thermal_transient2d.md)의 affine 객체(`{"type": "affine", "reference_temperature": ..., "temperature_gradient": {"unit": "K/m", "values": [gx, gy]}}`, 구성 요소의 왼쪽 아래 모서리에서); 또는 `{영역: K}`, 메시의 영역마다 값 하나로 모든 영역을 주며 여러 영역이 공유하는 절점은 그 값들의 평균. 속도는 정지 상태에서 시작 |
| `prescribed_temperature.<tag>` | 정상 상태 종류와 같거나, study 시각마다 값 하나인 태그 배열 `{"unit": "K", "values": [...]}`로 시각 사이에서는 시간에 선형. 첫 값은 그 경계의 초기 온도와 상대 1e-12까지 같아야 함(자유도 하나의 두 온도에 대한 엔진의 규칙); 상수는 초기 온도와 달라도 됨(시작에서의 계단) |
| `inward_heat_flux`, `convection` | 정상 상태 종류와 같지만 지정 온도나 양의 대류 기준이 필요 없습니다: 모든 변이 열유속이거나 단열인 영역도 시간 속에서는 잘 정의되며, 그 수준은 초기 온도와 저장된 열이 정합니다(벽으로 데우는 밀폐 상자: 넣은 열이 저장된 열과 8 × 8, 12걸음에서 5.6e-5까지 같음). 정상 상태 종류는 계속 거부합니다 |
| `heat_source_density` | 정상 상태 종류와 같거나, study 시각마다 값 하나인 W/m³ 태그 배열로 시각 사이에서는 시간에 선형 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: 시각 둘 이상, 엄격히 증가하며 엔진의 규칙으로 균일한 간격(걸음이 상대 1e-12까지 같거나 시각의 반올림 안: 4 eps max\|t\|와 걸음의 1e-9) |
| `results.output_times` | 선택, 시각의 태그 배열이며 저마다 study 시각(걸음의 1e-9까지); 다른 시각은 가장 가까운 study 시각을 알리며 거부. 기본값: 처음과 마지막. 장은 이 시각에서만 저장 |
| `results.probes` | 선택, 형상의 길이 단위로 `{이름: [x, y]}`: 걸음마다 속도, 온도, 압력. 메시 밖의 점은 거부 |
| `results.save_fields` | 모든 종류와 같음 |
| `quasi_static_solids` | 선택, 열을 저장하지 않는(열용량 0, 전도만) 고체 재료의 목록. 유체, 어느 영역도 쓰지 않는 재료, 자기 열용량을 주는 로컬 재료는 그 항목에서 거부(`E-CONTRACT`, `E-SELECTION-UNKNOWN`) |

고체는 열을 저장합니다. 고체의 재료는 `volumetric_heat_capacity`를 주거나 `specific_heat_capacity`와 그 `mass_density`를
줍니다(ρc = ρ c_p, 정상 상태 종류의 유체와 같은 규칙; 어느 쪽이든 physmat 온도 표를 가리킬 수 있고 `reference_temperature`
에서 계산). 라이브러리 재료(`"physmat:fused_silica"`)는 밀도와 비열을 physmat에서 가져옵니다. 이것이 없는 고체는 이름을
들어 거부합니다: `materials.<m>.volumetric_heat_capacity`에서 `E-PROPERTY-MISSING`(비열만 주면
`materials.<m>.mass_density`에서); 두 형태를 함께 주면 `E-CONTRACT`. 열용량이 0인 것은 `quasi_static_solids`가 그 고체를
알릴 때뿐입니다. 정상 상태 종류는 고체의 열용량을 읽지 않습니다.

이름으로 거부(`E-CONTRACT`): `load_step_count`와 `iteration_limit`(정상 상태 종류의 연속법; 메시지가 `study.time`을
알림), `initial_velocity`(초기 속도는 정지 상태뿐), `restart`와 `initial`(앞선 실행에서 다시 시작하지 않음),
`density_model`(비 Boussinesq), `turbulence`, `radiation`, `enclosure_radiation`, `natural_convection`, `element_order`,
`flow.model`; 시간마다 준 `inward_heat_flux`, `convection` 값, `flow.prescribed_velocity`, `flow.traction`,
`flow.body_force_density`(엔진은 이들을 일정하게 받음); `type`과 `time` 말고 `study`의 다른 키(적응형이나 불균일 걸음
없음). 불균일한 시각은 엔진의 한계를 알리며 `study.time`에서 거부합니다. 길이가 `study.time`과 다른 표는 그 경로에서
`E-VALUE-FORM`, 메시의 영역이 아닌 `initial_temperature`의 영역은 그 경로에서 `E-SELECTION-UNKNOWN`, 빠진 영역은
`E-KEY-MISSING`입니다.

## 풀이

실행은 출력 시각(과 마지막 시각)에서 끝나는 조각으로 나누어 풀며, 각 조각은 앞 조각의 마지막 두 수준에서 BDF2를 이어
갑니다(엔진의 `initial=`, 끊지 않은 실행과 비트 단위로 같음: 확인 U2). 메모리에는 두 수준, 저장한 시각, 계열이 남습니다.

풀기 전에 추정치를 알립니다(`study.time`에서 `I-RUN-ESTIMATE`): 미지수 N(속도, 압력, 온도), 걸음 수, 걸음마다 경과
시간 2.2 s × (N / 29,475)^1.5, 최대 메모리 0.56 GB × (N / 29,475)^1.25에 저장 시각마다 8 바이트 × 4 N을 더한 값. 이
모형은 엔진의 단일 스레드 측정에서 왔습니다: 미지수 29,475, 52,603, 118,827개에서 BDF2 걸음마다 2.2, 5.0, 17.6 s와
0.56, 1.1, 3.2 GB(등급 메시와 균일 8:1 메시, 걸음마다 Newton 풀이 둘). 24 h나 8 GB를 넘는다고 추정한 실행은 아무것도
풀기 전에 거부하고(`E-RUN-ESTIMATE`) 메시지가 두 추정치와 한계를 알립니다: 그런 study는 엔진 위의 스크립트로 씁니다.
작은 문서에서는 준비가 대부분이라 추정이 낮습니다(공동 예제: 추정 0.98 s, 측정 약 6 s); 걸음 50번의 32 × 32 공동에서는
약 3배 낮았습니다(U11 참고).

수렴하지 않는 걸음은 `study.time`에서 `E-STEP-STOPPED`이며 그 걸음, 시각, 엔진의 이유를 알립니다. 그 전에 도달한 시각과
마지막으로 수렴한 걸음까지의 계열은 오류와 함께 남고(`error.partial`), 그 요약에는 `"complete": false`와
`stopped_at_step`(걸음, 시각, 이유)이 있으며, `simcase run`이 이를 저장하고 2로 끝납니다. 마지막으로 계산한 수준에서
지정 온도가 없는 유체 경계로 유체가 들어오면(`W-BACKFLOW-TEMPERATURE`의 규칙) 메시지가 그 경계를 가능성 높은 원인으로
알리고 그곳의 `prescribed_temperature`나 흐름 반전을 권하며, 그렇지 않으면 더 작은 걸음을 권합니다. 셋째 걸음까지의 실패는 처음 몇 걸음에
걸쳐 지정 온도를 서서히 올리거나(유리창 데우기 예제처럼) 더 짧은 걸음을 쓰라는 권고도 받습니다: 유리판을 처음부터
293.15 K로 둔 유리창 데우기는 40 s 걸음이면 1번째 걸음에서 멈추고 3 s 걸음이면 풀립니다.

## 열린 경계와 기준 온도

정상 상태 종류의 규칙이 시간 속에서도 성립하며, 실행이 같은 방법으로 확인합니다
([열린 경계](buoyant_flow.md#열린-경계와-기준-온도)): 견인력은 바깥 유체가 `reference_temperature`에 있다고 말하므로, 열린
변이 g 방향 높이에 걸치고 유체가 다른 온도로 들어오면 바깥 유체의 정수압 차이가 빠집니다. 열린 채널에서
`reference_temperature`는 들어오는 유체의 온도이고, 물성은 막 온도에서의 숫자입니다(physmat 표는
`reference_temperature`에서 읽음). `W-OPEN-REFERENCE`는 첫 시각 뒤의 모든 출력 시각에서 정상 상태 종류의 규칙으로
판정합니다(실행은 정지 상태에서 시작). 메시지는 그 시각들을 알리고 마지막 시각의 수와 고침을 줍니다. 정상 상태 쪽의 수직
채널을 293.15 K 정지 상태에서 2.5 mm, 0.25 s 걸음 4번으로 풀면: T_ref 303.15 K에서 0.5 s와 1 s에 경고하고, 권한 고침
어느 쪽이든 T_ref 293.15 K의 유량을 상대 1e-10까지 돌려줍니다. 시간에 따라 온도가 바뀌며 들어오는 공기에는 기준 온도 하나가
없으며, 권고는 마지막 시각의 것입니다. 열림이 `reference_temperature`와 다른 온도를 말하는 곳에서 멈춘 걸음은 그것을 먼저
알립니다(`physics.<n>.reference_temperature`의 `E-STEP-STOPPED`).

## 진단과 오류

| 코드 | 언제 | 경로 |
|---|---|---|
| `I-RUN-ESTIMATE` | 언제나, 풀기 전: 미지수, 걸음 수, 추정 경과 시간과 최대 메모리 | `study.time` |
| `E-RUN-ESTIMATE` | 추정이 경과 시간 24 h나 메모리 8 GB를 넘음; 아무것도 풀지 않음 | `study.time` |
| `W-NON-BOUSSINESQ` | 엔진의 `non-Boussinesq` 경고: 유체에서 beta · max\|T − T_ref\|가 0.1을 넘음, 가장 큰 걸음에서 | `physics.<n>.reference_temperature` |
| `W-TURBULENCE-LIKELY` | 엔진의 `turbulence likely` 경고: Rayleigh 추정이 1e8을 넘음 | `physics.<n>.gravitational_acceleration` |
| `W-ROUNDING-RESOLUTION` | 엔진의 `rounding limits the resolution` 경고 | `physics.<n>.prescribed_temperature` |
| `W-INPUT-JUMP` | 엔진의 `time-dependent inputs jump` 경고: 시간에 불연속인 입력이 그 뒤로 BDF2를 1차로 만듦(표는 시각 사이에서 선형이라 꺾임은 있어도 뜀은 없음) | `physics.<n>.prescribed_temperature`(열원만 표이면 `heat_source_density`) |
| `W-HEAT-DEFECT` | 엔진의 `heat balance` 경고: 어떤 걸음에서 경계를 지나 저장된 열이 가장 큰 열 항의 1e-3보다 많이 어긋남(발산 열 결손 −∫ρc T div u와 Newton 잔차) | `study.time` |
| `W-NEWTON-RESIDUAL` | 엔진의 `Newton's residual` 경고: 자유 온도 행이 가장 큰 열 항의 1e-3보다 많이 남김 | `study.time` |
| `W-BUOYANT-ENGINE` | 첫 단어에 해당하는 코드가 없는 엔진의 그 밖의 경고; 내용은 메시지에 있고 실행은 성공함 | `physics.<n>` |
| `W-PRESCRIBED-FLOW` | 첫 시각 뒤의 마지막 출력 시각에서, 입구를 지나는 풀린 유량이 `prescribed_velocity`의 유량과 1 % 넘게 다름: 벽이나 고체 옆 입구의 요소가 너무 적기 때문([정상 종류와 같음](buoyant_flow.md#진단과-오류)) | `physics.<n>.flow.prescribed_velocity.<이름>` |
| `W-BACKFLOW-TEMPERATURE` | 지정 온도가 없는 경계로 유체가 들어옴(정상 상태 종류처럼 유동 조건을 준 이름으로 판정), 출력 시각마다 판정(메시지가 그 시각들을 알림) | `physics.<n>.flow` |
| `W-INLET-TEMPERATURE`, `W-INLET-CONDUCTION` | [`thermal.buoyant2d`](buoyant_flow.md)와 같으며 마지막 출력 시각에 판정 | `physics.<n>.prescribed_temperature.<이름>` |
| `W-OPEN-REFERENCE` | 유체 부분의 열린 경계가 g 방향 높이에 걸치고 유체가 `reference_temperature`와 다른 온도로 들어옴, 출력 시각마다 판정(메시지가 그 시각들을 알림; [열린 경계](#열린-경계와-기준-온도)) | `physics.<n>.reference_temperature` |
| `I-LIBRARY-TEMPERATURE` | 정상 상태 종류와 같음(라이브러리 고체의 밀도와 비열에도) | `materials.<m>` |
| `I-UNUSED-PROPERTY` | 고체의 재료가 열용량을 가져오지 않는 키를 줌(`volumetric_heat_capacity` 옆의 `mass_density`, 또는 `quasi_static_solids`에 있는 고체의 `mass_density`) | `materials.<m>` |
| `E-PROPERTY-MISSING` | 고체가 열용량을 주지 않고 `quasi_static_solids`에도 없음 | `materials.<m>.volumetric_heat_capacity`(또는 `.mass_density`) |
| `E-STEP-STOPPED` | 걸음이 수렴하지 않음; 그 전의 시각은 미완료로 표시해 남김 | `study.time` |

조각마다 엔진을 한 번 부릅니다. 한 조각에서 나온 경고는 엔진의 글 그대로이며 걸음 번호는 실행의 처음부터 셉니다. 여러
조각에서 나온 경고(걸음 참조를 빼면 같은 글, 다른 수치는 따지지 않음)는 그 코드와 경로의 경고 하나입니다: 그것을 낸 마지막
조각의 글에서 걸음 참조를 뺀 것에, 그것을 낸 조각들의 걸음을 `(in time steps 1–3 and 7–12)`처럼 붙이고, 조각 사이에서
수치가 다르면 누구의 수치인지(`; the figures are those of time steps 7–12`)도 붙입니다.

## 결과

출력 시각의 장(`fields.npz`, `output_times`와 함께): 메시의 P2 자유도(절점, 그다음 `edges`의 중점)에서 `temperature`
(F, N + E) K, 유동 부분 메시의 P2 자유도에서 `velocity` (F, n_f + e_f, 2) m/s, 그 절점에서 `pressure` (F, n_f) Pa
(닫힌 부분마다 평균 0; 압력 없이 시작하는 첫 시각에서는 NaN), `flow_node_part`, 그리고 정상 상태 종류의 메시 배열.

요약에 있는 것:

- 걸음마다의 `series`: `time`, `stored_heat_per_depth`, `kinetic_energy_per_depth`(값 S+1개), 지정 온도 태그마다
  `inward_heat_rate_per_depth`(엔진의 반력, 질량 항 포함), `inward_flux_heat_rate_per_depth`,
  `inward_convective_heat_rate_per_depth`, `generated_heat_rate_per_depth`, `heat_storage_rate_per_depth`,
  `prescribed_heat_rate_per_depth`, `advective_heat_rate_per_depth`, `residual_heat_rate_per_depth`,
  `outward_enthalpy_flow_per_depth`, `relative_energy_balance`, `relative_heat_defect`, `newton_solves`(값 S개,
  저마다 그 걸음이 닿는 시각에서), 그리고 `probes`(속도와 온도는 시각마다, 압력은 걸음마다);
- `last_instant`: 마지막 저장 시각에서 정상 상태 종류의 요약: 시각, `maximum_speed`, `temperature_by_region`,
  `inward_heat_rate_per_depth`, 배치 규칙을 따르는 `nusselt_number_by_part`와 `nusselt_number_note`(실행이 정상
  상태가 아닌 동안에는 뜨거운 벽이 받는 열과 차가운 벽이 내놓는 열이 달라 이 수는 빠짐),
  `outward_enthalpy_flow_per_depth`, `volumetric_flow_rate_per_depth`, 첫 시각 뒤에는 `prescribed_flow`(입구마다 유량의 `requested`와
  `actual`), 그리고
  `open_boundary_reference`(그 시각의 `W-OPEN-REFERENCE` 수, 정상 상태 종류와 같음);
- 유체 영역마다 걸음 중 가장 큰 `rayleigh_number`; `fluid_parts`, `material_values`, `pressure_note`;
- `time_step`, `step_count`, `steps_computed`, `saved_times`, `largest_relative_heat_defect`(값, 걸음, 시각),
  `run_estimate`, `complete`, 부분 결과에는 `stopped_at_step`;
- `warnings`.

## 검증

`tests/simcase/test_transient_buoyant_flow_documents.py`에 확인이 있으며 기준은 코드보다 먼저 정했습니다(2026-12-23,
같은 날 보정 하나). Linux 단일 스레드에서 2026-12-23에 측정했습니다. 따로 말하지 않으면 사례는 5 mm 요소의 예제 공동,
0.1 s 걸음 12번, 0, 0.6, 1.2 s의 장입니다.

| 확인 | 사례 | 기준 | 측정 |
|---|---|---|---|
| U1 | 실행 결과를 실행의 메시 위에서 `solve_transient_buoyant_flow`를 한 번 직접 부른 결과와 비교, 입력은 테스트가 직접 준비(T_ref에서의 physmat, 상수인 벽), `field_interval=1` | 모든 출력 시각과 모든 계열, 측정점에서 비트 단위 | 같음 |
| U2 | 다섯째 시각마다 출력(조각 넷)과 마지막에만 출력(조각 하나) | 공통 시각과 모든 계열에서 비트 단위 | 같음 |
| U3 | SI 문서(Ra 8.39e3, Pr 0.710)와 1/L로 줄인 메시 위 엔진의 무차원 공동, t* = t alpha / L² | u, p, T가 범위의 1e-9 이하 | u 2.0e-14, p 1.2e-13, T 5.7e-14 |
| U4 | 정지 상태에서 시작한 예제 공동, 10 s 걸음 120번, 같은 메시의 `thermal.buoyant2d`와 비교(느린 테스트) | 마지막 걸음의 변화가 범위의 1e-9 이하; u, p, T가 범위의 1e-8 이하; 열 유량 상대 1e-8 이하 | 변화 u 4.6e-16, p 6.3e-16, T 5.7e-15; u 9.1e-12, p 1.1e-11, T 1.6e-12; 열 유량 2.8e-12 |
| U5 | physmat 표 | `reference_temperature`에서 상대 1e-15까지 | 요구대로 |
| U6 | 거부 17개: 범위 밖의 키, 불균일한 시각, study 시각이 아닌 출력 시각, 길이가 틀린 표, 초기 온도와 다른 표의 첫 값, `load_step_count`와 `iteration_limit`, 메시에 없는 영역 | 저마다 그 경로에서 그 코드 | 요구대로 |
| U7 | 엔진의 접두어 여섯과 지어낸 것 하나를 엔진 결과에 더함; 세 조각(걸음 1–3, 4–6, 7–12) 가운데 첫째와 마지막에 열 수지 경고를, 처음 둘에 수치가 다른 Newton 경고를 더함 | 저마다 그 경로에서 그 코드; 지어낸 것은 `W-BUOYANT-ENGINE`, 실행은 성공; 저마다 경고 하나로 "time steps 1–3 and 7–12"와 "time steps 1–6"(수치는 4–6의 것)을 알림 | 요구대로 |
| U8 | 왼쪽 벽을 표로 293.15 K에서 298.15 K까지 올림, 같은 구간 선형 콜백의 직접 호출과 비교 | 비트 단위 | 같음 |
| U9 | 실행 동안의 저장 열 변화 3/2 H_S − 1/2 H_{S−1} − 1/2 H_1 − 1/2 H_0(후진 Euler 다음 BDF2)를 저장한 계열에서 읽은 순 열 유량의 합에 dt를 곱한 것과 비교 | 가장 큰 항의 1e-10 | 0.676 J/m의 4.6e-13(실행 동안 벽마다 지난 열; 사후 결정: 첫 판은 순 지정 열 유량만 썼는데, 중심 대칭인 이 공동에서는 그것이 반올림 크기임) |
| U10 | 10 K 수준의 공동(벽 15 K와 5 K, 상수 공기 물성)과 300 K 올린 같은 문서 | u와 T − 300 K가 범위의 1e-12 이하, `W-ROUNDING-RESOLUTION` 없음 | u 9.1e-15, T 3.2e-14; 경고 없음 |
| U11 | 추정: 24 h를 넘는 문서(0.25 mm에서 걸음 3000번)와 8 GB를 넘는 문서(저장 시각 1500개)는 풀기 전에 거부; 걸음 50번의 32 × 32 공동에서 추정과 측정 시간(느린 테스트) | 엔진을 부르기 전에 거부; 3배 이내 | 요구대로 거부; 등록했으나 미충족: 추정 96.8 s에 측정 305 s와 295 s(비 3.15와 3.05), 세 번째 실행에서 242 s(2.50); 여기에 기록하고 단언하지 않음(느린 테스트는 추정의 형태를 단언하고 측정 시간을 기록) |
| U12 | t = 0.8 s에서 실패하게 만든 걸음을 0.7 s에서 멈춘 같은 실행과 비교; 그리고 `simcase run`으로 | 그 전 시각이 비트 단위, `"complete": false`, 0이 아닌 종료 | 0, 0.3, 0.6 s와 모든 계열에서 같음; 종료 2 |
| U13 | 고체의 열 저장: 직렬인 고체 판 둘(저마다 8 mm: k 1과 0.25 W/(m K), ρc는 준 값 2e6 J/(m³ K)와 1000 kg/m³ × 500 J/(kg K))과 정지한 4 mm 액체층(중력이 x 방향으로 차가운 쪽을 향해 안정; \|u\| 약 1e-11 m/s), 20 × 2 mm, x = 0 면을 300 K에서 310 K로 계단, x = 20 mm는 300 K 유지; 경계면마다 절점이 있고 시간에 정확히 적분한(고유 벡터) 1D 유한 체적과 비교, mm당 셀 40개와 80개에서 Richardson 외삽(20개와 40개에서의 값과 경계면 1.7e-9 K 차이). a-b 경계면 온도와 저장 열 변화, 5 s와 10 s | 1 mm, 0.25 s 걸음 40번: 경계면 2e-3 K 안, 저장 열 상대 4e-4 안(사후 결정: 측정 오차, 곧 BDF2의 오차의 약 2.5배); 차수: 걸음 1, 0.5, 0.25 s에서 1.8 이상; 메시 2, 1, 0.5 mm(차이로, 느린 테스트)에서 2.5 이상 | 경계면 8.0e-4와 3.0e-4 K, 저장 열 1.6e-4와 4.1e-5; 시간 차수: 저장 열 2.01, 1.89(5 s)와 1.94, 1.90(10 s), 경계면 2.31, 2.04(10 s), 등록했으나 미충족: 5 s의 경계면, 1.69와 1.74; 메시 차수 4.16, 4.06(경계면)과 4.70, 4.10(저장 열) |
| 열린 경계 | `tests/simcase/test_buoyant_open_reference.py`: 위의 수직 열린 채널; 정상 상태 쪽의 60 × 10 mm 수평 채널, 0.1 s 걸음 2번 | T_ref와 다르게 유체가 들어오는 곳에서 경고; 권한 고침 어느 쪽이든 T_ref = T_in의 유량을 상대 1e-10까지 돌려줌; T_ref = T_in이면 조용함 | 요구대로(Linux 단일 스레드, 2026-12-24) |

고장 주입, 저마다 자기 확인으로:

| 주입 | 확인 | 측정 |
|---|---|---|
| 시간을 ms로 읽음 | U3 | u 0.50 |
| °C로 쓴 초기 온도를 K로 읽음 | U3; U10 | U3: T 27; U10은 보지 못함(등록했으나 미충족): 두 문서가 똑같이 273.15 K 움직임, 9.3e-16과 1.7e-15 |
| 출력 시각이 한 수준 어긋남 | U1 | 0 s와 0.6 s의 장이 다름 |
| 표를 선형 대신 계단으로 유지 | U8 | 0.6 s의 장이 다름 |
| 조각을 후진 Euler로 다시 시작 | U2 | T 5.9e-2 K |
| beta를 ppm/K로 읽음 | U3 | p 0.65 |
| 경고 코드 맞바꿈 | U7 | 잡힘 |
| 고체의 열용량을 0으로 둠(U13 이전의 종류) | U13 | 경계면 8.07 K와 7.93 K 어긋남, 저장 열 상대 0.97과 0.95 |
| mm로 쓴 측정점을 m로 읽음 | U1 | 점이 공동 밖으로 나가 실행이 거부됨(`E-SELECTION-UNKNOWN`) |

참고:

- 이 문서의 기본 테스트는 단일 스레드로 약 21 s 걸립니다(테스트 46개, 저마다 3.5 s 아래); U4(12–14 s),
  U13의 메시 차수(11 s), U11의 공동(240–300 s), 두 예제(4.9 s와 9.4 s, 저마다 10 s 아래)는 느린 테스트에 있습니다.
  리뷰(2026-12-23) 뒤: galerkin 문서의 기본 테스트와 함께 이 조각이 여기서 97 s 걸려 약 45 s의 예산을 넘었으므로 U2의
  주입(1.5 s), U8의 표(1.7 s), U10의 주입(1.8 s), 풀기 전 U11의 두 거부(1.9 s와 1.6 s), U12(1.5 s), U13의 dt 차수(2.4 s)도
  느린 테스트에 있습니다(측정 뒤에 정한 배치).
  예제의 10 s 한도는 벽시계 시간이 아니라 BLAS와 OpenMP 스레드를 하나로 둔 자식 프로세스의 CPU 시간으로 잽니다.
  등록 뒤에 바꾼 것으로, 부하가 걸린 기계에서 유리창 예열의 벽시계 시간이 약 11 s까지 늘었기 때문입니다(한가할 때
  8.0–9.3 s). 한가한 기계에서는 둘이 같습니다(4.9 s와 9.4 s 모두).
- U13의 5 s 시간 차수는 경계면 온도에서 충족하지 못합니다(1.69와 1.74): 면을 계단으로 바꾼 뒤 걸음 5번에서 20번까지는
  오차가 아직 차수에 자리 잡지 않았습니다; 10 s에서는 자리 잡았고(2.31과 2.04), 저장 열은 두 시각에서 충족합니다.
- U11의 배율은 충족하지 못합니다: 32 × 32 공동은 걸음마다 약 6 s로 모형의 1.9 s의 세 배였습니다. 모형은 걸음마다 Newton
  풀이 둘로 측정했습니다. 배율은 이 문서와 미충족 기준의 등록부에 기록하고 단언하지 않습니다: 그 공동의 느린 테스트는
  추정의 형태(위의 모형, 풀기 전에 알림)와 측정 시간이 결과와 그 요약에 기록되는 것을 단언합니다. 이 기록으로 모형을 바꾸지
  않습니다.

## 한계

- 시간에 일정: 들어오는 열유속, 대류, 속도, 견인력, 체적력; 표를 따를 수 있는 것은 지정 온도와 열원뿐.
- 열린 경계에서 기준 온도는 들어오는 유체의 온도입니다. 그러면 physmat 표는 막 온도가 아닌 그곳에서 읽습니다.
- 정지 상태에서 시작한 따뜻한 채널은 일찍 멈출 수 있고, 그것도 맞는 기준 온도에서 멈춥니다. 정상 상태 쪽의 수직 열린
  채널을 293.15 K 정지 상태에서 2.5 mm, `reference_temperature` 293.15 K(들어오는 공기의 온도)로 풀면: 0.5 s 걸음도
  0.25 s 걸음도 t = 1.5 s에서 멈추고(`E-STEP-STOPPED`, Newton이 수렴하지 않음), 같은 채널을 303.15 K로 하면 두 걸음 모두
  2 s까지 풀립니다. 0.25 s 걸음 4번으로 1 s까지는 풀립니다. 멈추기 전에 닿은 출력은 남습니다.
- 균일한 걸음, 적응형 없음; 초기 속도는 정지 상태뿐; 저장한 실행에서 다시 시작하지 않음.
- 엔진의 한계: 층류, 기준 온도에서 물성이 일정한 Boussinesq, 평면 2D, 깊이 1 m당([2D 과도 부력 유동](../galerkin/transient_buoyant_flow.md) 참고).
- 실행 추정은 한 기계에서 잰 엔진의 모형이며, 작은 문서에서는 낮습니다(준비가 대부분).
- 화면 없음: Python과 CLI만.
