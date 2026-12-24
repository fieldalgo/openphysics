# 지지된 3D 구성 요소의 과도 응답(`mechanics.transient3d`)

[English](../../../../../packages/simcase/mechanics_transient3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.transient3d`는 버전 1 형상 블록의 지지된 `3d` 구성 요소 하나의 운동을 정지 상태에서 시작해 첫 연구 시각부터
작용하는 하중 아래에서 시간 적분합니다: 선형 또는 10절점 사면체 위에서 선택적 Rayleigh 감쇠 C = αM + βK와 함께
M a + C v + K u = f. 종류 `mechanics3d`의 다섯 번째 형식이며 [`mechanics.elasticity3d`](mechanics_elasticity3d.md),
[`mechanics.modes3d`](mechanics_modes3d.md), [`mechanics.buckling3d`](mechanics_buckling3d.md),
[`mechanics.harmonic3d`](mechanics_harmonic3d.md)와 나란히 있습니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
`mechanics.elasticity3d`와 같고, 재료는 `mechanics.modes3d`와 같습니다. 풀이는
[`galerkin.structural_transient3d.solve_structural_transient_3d`](../galerkin/structural_transient3d.md)입니다. Studio는 이
형식을 열지 않습니다.

**시간 적분.** 엔진은 평균 가속도 Newmark 방법(γ = 1/2, β = 1/4, 사다리꼴 규칙)을 쓰며, 연산자 M + hC + h²K
(h = Δt/2)로 중점 속도를 풉니다. 무조건 안정이고 수치 감쇠를 더하지 않으며, 주기를 늘립니다(ωΔt가 작을수록 덜).
감쇠가 없으면 이산 에너지를 보존합니다: 운동 에너지와 변형 에너지의 합이 외부 일과 같고, 엔진은 외부 일을 간격마다
끝점 하중의 평균과 중점 속도로 쌓습니다. 연구 시각은 간격이 고르지 않아도 되며, 간격이 고르면 한 번 인수분해합니다.

예제 [`examples/simcase/transient_plate.json`](../../../../../../examples/simcase/transient_plate.json)은 조화 예제의 판(100 × 20 ×
5 mm 알루미늄, 한 끝 고정)의 윗면에 t = 0에 갑자기 1 kPa 압력을 주고 감쇠 없이 45 µs 간격 81개 시각(0–3.6 ms, 첫 모드로
1.5 주기, 주기당 약 53 단계)에서 10절점 사면체로 풉니다:

```json
{
  "physics": {"response": {"type": "mechanics.transient3d", "supports": {"left": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"}, "element_order": 2}},
  "study": {"type": "transient", "time": {"unit": "us", "values": [0, 45, 90]}}
}
```

(형상, 재료, 메시는 [조화 예제](mechanics_harmonic3d.md)와 같습니다. 여기에는 시각 셋만 보였고 파일에는 0부터 3600 µs까지
81개가 모두 있습니다.)

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/transient_plate.json"))
result.time                             # (81,) s
result.displacement                     # (81, N, 3) m; velocity, acceleration, applied_force, reaction_force도
result.maximum_displacement_magnitude   # (81,) m, 시각마다 절점 가운데 가장 큰 |u|
result.external_work                    # (81,) J; kinetic_energy, strain_energy, dissipated_energy도
```

예제는 10절점 사면체(`element_order: 2`)에서 풉니다. 이 키를 빼면 선형 요소가 굽힘에 지나치게 뻣뻣하고, 실행이 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)).

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | `mechanics.modes3d`와 같음 |
| `physics.<name>.supports` | 필수: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.accept` | `{"W-SMALL-STRAIN": "이유"}`: [작은 변형률 이론](mechanics_elasticity3d.md#작은-변형률-이론)의 경고를 인정함. [시간 단계가 모자랄 때](#한계)의 `W-FEW-TIME-STEPS`와, 반올림이 속도나 변형률 속도를 아직 1e-6보다 많이 움직였을 수 있다는 `W-ROUNDING-UNCERTAIN`도 같음 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)(`W-P1-LOCKING`)를 인정함 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | 하중, `mechanics.elasticity3d`와 같고 첫 연구 시각부터 일정(계단 하중); 적어도 하나 필요 |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s); 없으면 0 |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s); 없으면 0 |
| `study` | 필수: `{"type": "transient", "time": {"unit": …, "values": [...]}}`, 엄격히 증가하는 시각 2–2001개 |
| `physics.<name>.response_points` | 선택: `{name: [x, y, z]}`, 응답을 읽을 점; [응답 점](#응답-점) |
| `physics.<name>.element_order` | 1(선형 사면체, 기본) 또는 2(굽힘에서 잠기지 않는 10절점 사면체, [요소 차수](#요소-차수)) |
| `mesh.element_size` | 필수 |

하중이 없는 문서는 풀이 전에 거부됩니다(`physics.<name>`의 `E-KEY-MISSING`: "a transient response needs a load: …
(each acts from the first study time on, a step load)"). transient가 아닌 연구는 `study.type`에서, 시각이 둘보다 적으면
`study.time`에서, 앞보다 크지 않은 시각은 그 항목(`study.time.values[i]`)에서, 2001개 초과는 `study.time`의
`E-DOMAIN`으로 거부합니다. 음의 감쇠 계수는 그 키의 `E-DOMAIN`이고, 밀도 없는 재료는 `mechanics.modes3d`처럼
거부합니다. `initial_displacement`, `initial_velocity`는 이름으로 거부하고(운동은 정지에서 시작), `prescribed_displacement`,
`gravitational_acceleration`, `force`, `absolute_pressure`, `mode_count`, `frequency`, `plane`, 물리 항목에 둔 재료 키,
모든 열 키도 그렇습니다.

**시각 고르기.** 시간 간격이 첫 주기를 풀 수 있어야 합니다. 주기당 40 단계면 주기가 0.2 % 길어집니다. 주기를 모르면 같은 물체의
첫 진동수를 [`mechanics.modes3d`](mechanics_modes3d.md)의 `element_order: 2`로 찾으십시오.

## 요소 차수

`element_order: 2`는 메시의 galerkin 10절점 `QuadraticMesh3D`에서 풉니다. 이때 지지는 그 면의 모든 꼭짓점과 모서리 절점을
잡습니다. 절점 배열은 모든 10절점 자유도에 있고, `tetrahedra`는 (T, 10), 응력은 사면체마다의 부피 평균, 배치는
`transient3d-p2-node-tet-regions-v1`이며, 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다. 없거나 `1`이면
문서는 전과 비트까지 같게 돕니다.

차수 1에서는 변형 에너지가 가장 큰 저장 시각에 선형 사면체가 지나치게 뻣뻣하면 `W-P1-LOCKING`이 납니다([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)).

크기 상한은 변위 미지수 76,000개입니다. 75,141개의 꽉 찬 정육면체가 2,974 MiB로 상한을 정하는 4 GiB 선 아래입니다(BLAS
스레드 하나, 4코어 15 GiB Linux 컨테이너, 2026-12-24). 두께에 비해 요소가 얼마나 넓어도 되는지는
[조화 응답 문서](mechanics_harmonic3d.md#요소-차수)에 있습니다.

## 지지와 실행

지지, 그 거부, 강체 운동 규칙, 하중 검사는 [`mechanics.elasticity3d`](mechanics_elasticity3d.md#지지)와 같습니다. 풀이 전에
러너는 인수분해하는 3D 역학 형식의 크기 상한(변위 미지수 100,000개, `element_order: 2`에서 76,000개, `E-MESH-COUNT`)과 돌려줄 배열의 상한을 확인합니다:
값 S × (15N + 9T)개(S 연구 시각, N 절점, T 사면체)가 50,000,000개(약 400 MB) 이하. 넘으면 `study.time`에서 그 수와
함께 거부합니다. 그다음 영역별 E·ν·ρ, `prescribed_displacement = {(node, component): 0.0}`, 면 견인(게이지 압력 p는
−p n), 체적력, 초 단위 연구 시각, α·β로 엔진을 부르고 모든 시각을 남깁니다. 실행과 이 직접 호출은 바이트까지 같은
배열을 줍니다. `simcase.solve_transient3d(doc, mesh)`는 기존 메시나 그 읽어 들인 메시에서 풀고,
`simcase.transient3d_supports`와 `simcase.check_transient3d`는 다른 도우미와 같은 꼴입니다. 부동소수 범위를 넘는 값에
대한 엔진 거부는 엔진 문장과 함께 `physics.<name>`의 `E-DOMAIN`, 그 밖은 그곳의 `E-CONTRACT`입니다.

## 결과

결과 형식은 `mechanics.transient3d-result-v1`, 배치는 `transient3d-p1-node-tet-regions-v1`입니다. `fields.npz`에는
메시, `time`(S,), `displacement`·`velocity`·`acceleration`·`applied_force`·`reaction_force`(S, N, 3),
`stress`(S, T, 9), `kinetic_energy`·`strain_energy`·`dissipated_energy`·`external_work`(S,), 잡힌 성분이 있습니다.
`summary.json`에는 3D 역학 종류의 봉투, 필드 지도, 경로, 영역, 재료, 메시, 되풀이한 지지, 준 그대로의 하중(SI), 두
감쇠 계수, `time_integration`, 그리고 시각마다 `maximum_displacement_magnitude`와 `maximum_displacement_node`,
`reaction_force_by_support`(지지마다 (S, 3) N), 네 에너지가 있습니다. 엔진이 가늘고 긴 물체의 경로를
[보정](../galerkin/structural_transient3d.md#가늘고-긴-물체)하면 `rounding_correction`에 한 걸음이 속도와 변형률 속도에 남겼을 수 있는
상대값을 적습니다. 다른 형식으로 내보내기는 이 배치를 지원하지
않는다고 거부합니다. `fields.npz`를 읽으십시오. 고정한 볼트 구멍의 반력은 볼트의 힘이 아닙니다. [받침을 잡는 볼트의 힘](mechanics_connections3d.md#받침을-잡는-볼트의-힘)을 보십시오.

### 응답 점

`"response_points": {"tip": ["100 mm", "0 mm", "0 mm"]}`은 이름 붙인 절점의 운동을 저장하며, 규칙은
[`mechanics.harmonic3d`](mechanics_harmonic3d.md#응답-점)와 같습니다. `summary.json`은 점마다 절점, 그 위치, 요청한 점과의 거리,
가장 큰 \|u\|와 그 시각을 줍니다. `response_points.csv`는 점과 연구 시각마다 한 줄로 변위(m), 속도(m/s), 가속도(m/s²)의 성분을
담습니다.

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

날카로운 오목 모서리의 응력은 메시를 나눌 때마다 커집니다.
[벽 두께 하나만큼 떨어진 곳에서 읽거나](mechanics_harmonic3d.md#모서리의-응력) 필릿을 모델에 넣으십시오.

## 검증

`tests/simcase/test_mechanics_transient3d.py`에 구현 전에 정한 검사(2026-12-15)가 있습니다. 이 형식은 자기 물리를
더하지 않으므로 검사는 문서에서 엔진까지의 연결을 봅니다. 엔진의 물리는 엔진 시험이 확인합니다
([과도 응답](../galerkin/structural_transient3d.md)). Linux에서 2026-12-15에 측정:

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| T1 | 예제를 `simcase.run`으로, 시험이 메시에서 만든 인자로 직접 부른 엔진과 비교; `mesh3d_from_arrays` 읽어 들인 메시에서 `solve_transient3d`도 | 시각·변위·속도·가속도·응력·반력·에너지 SHA-256 같음 | 같음 |
| T2 | 하중 × 2; 몸체를 m와 mm로; 시각을 ms와 µs로 | 1e-12 안에서 ×2; 1e-10 안에서 같음; 1e-12 안에서 같음 | 통과 |
| T3 | 감쇠 키를 뺀 것과 0을 준 것 | 비트 같음 | 같음 |
| T4 | 거부 키, transient가 아닌 연구, 시각 하나, 되풀이·감소 시각, 2002개, 하중 없음, 밀도 없음, 음의 감쇠, 배열 상한, 강체 운동, 잡힌 성분의 하중 | 코드와 경로, 풀이 전, 경로 한 번 | 모두 |
| T5 | 엔진의 부동소수 범위 거부 | 엔진 문장과 함께 `physics.<name>`의 `E-DOMAIN` | 통과 |
| T6, T7 | 읽어 들인 메시에서 도우미, 다른 형식 거부; 저장 파일 | 정확 | 모두 |

**T5는 대역을 씁니다.** 시험은 엔진을 그 부동소수 범위 문장을 내는 대역으로 바꿉니다. 실제로 넘치는 입력은 단언하지
않습니다.

**기록만(판정 아님).** 예제에서, 실행 전에 정한 것:

| 양 | 기대(실행 전에 적음) | 측정 |
|---|---|---|
| 실행 전체의 가장 큰 \|u\|를 정적 가장 큰 \|u\|(같은 메시·하중의 `mechanics.elasticity3d`)로 나눈 값 | 갑자기 준 하중이면 약 2, 모드가 여럿이고 주기당 40 단계면 1.9–2.05 | 2.0241, t = 0.9 ms(첫 주기 1.79 ms의 절반) |
| 감쇠 없을 때 시간 전체의 max \|K + U − W\| / max W | 반올림 수준, 약 1e-12 이하 | 2.24e-11 — 실행 전에 적은 기대보다 큼; 기록, 판정 아님 |

에너지 균형은 가장 큰 일의 2.2e-11까지 맞고, 실행 전에 적은 1e-12까지는 맞지 않습니다. 확인하지 않은 가능한 원인: 에너지를
80 단계에 걸쳐 쌓고 비교가 W 크기의 수를 빼므로 W의 반올림이 더해집니다. 엔진 자신의 에너지 검사는 엔진 시험에 있습니다.

`element_order: 2`에서(2026-12-23에 코드보다 먼저 등록; `tests/galerkin/test_structural_time_and_base_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| O1, O2 | [`mechanics.harmonic3d`](mechanics_harmonic3d.md#검증)와 같음 | SHA-256 같음 | 같음 |
| T1 | 감쇠 없는 계단 하중, 240 단계: 운동 에너지와 변형 에너지의 합을 외부 일과 비교 | 1e-10 | 5.7e-11 |
| T2 | 주기당 40 단계의 첫 주기를 첫 10절점 모드와 비교, 규칙이 늘린 몫을 ω = (2/Δt) tan(ω_d Δt/2)로 되돌린 뒤 | 1 % | 0.013 % |
| T3 | 감쇠로 가라앉은 운동을 10절점 정적 해와 비교(변위, 응력, 반력), 고정과 롤러 지지 | 1e-6 | 1.1e-9 |
| E1 | 예제를 요소 크기 절반과 비교: 시간 전체의 가장 큰 \|u\|; 첫 진동수 | 5 % | −0.7 %; 0.7 % 뻣뻣함 |

첫 실행은 T1에서 1.9e-10으로 문턱을 넘었습니다. 단계마다의 반올림이 쌓였기 때문입니다. 그래서 차수 2에서는 단계마다
잔차로 한 번 바로잡으며, 이제 오차가 단계 수에 따라 커지지 않습니다.

응답 점(`tests/simcase/test_response_points3d.py`)은 [`mechanics.harmonic3d`](mechanics_harmonic3d.md#검증)처럼 검사합니다.
계단으로 당긴 막대의 끝은 파가 돌아올 때까지 p c t/E로 움직입니다. 그 직전의 연구 시각에서 CSV는 0.25 µs 간격으로 0.65 %
벗어나고(등록 기준 1 %), 파면을 더 뭉개는 0.5 µs 간격으로는 1.09 % 벗어납니다.

## 한계

- **선형 사면체는 굽힘에서 뻣뻣합니다**(`mechanics.modes3d`와 같음): `element_order: 1`에서는 가는 부재의 주기가 짧게
  나옵니다. 2.5 mm 선형 사면체에서 예제의 첫 주기는 1.79 ms, 가장 큰 변위는 18.8 µm이고, 같은 크기의 10절점 사면체에서는
  2.41 ms와 34.0 µm입니다. 굽는 부품에는 `element_order: 2`를 쓰십시오. 실행이 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)).
- 계단 하중만: 모든 하중이 첫 연구 시각부터 일정합니다. 시간에 따라 변하는 하중(엔진은 받음)은 아직 받지 않습니다.
- 저장한 이력의 [피로 수명](fatigue_life.md)은 요청하면 구합니다(`results.fatigue`).
- 운동은 정지에서 시작합니다. 주어진 처음 변위나 속도는 아직 받지 않습니다.
- Rayleigh 감쇠만. 지지는 그 성분을 0으로 잡습니다. 소변형률, 상수 등방 재료, 모든 계면 접합.
- 모든 연구 시각을 위의 배열 상한 안에서 남깁니다. 보고 싶은 주기를 풀 수 있게 시각을 고르십시오(ωΔt가 작지 않으면
  주기가 늘어납니다). 운동의 한 주기에 단계가 10개보다 적거나, 늘어난 주기의 밀림이 쌓여 이력이 가장
  큰 변위의 20 %보다 많이 어긋나면 실행이 `study.time`에 `W-FEW-TIME-STEPS`를 내고 쓸 시간 단계를 알립니다:
  [판단 방법과 놓치는 것](../galerkin/structural_transient3d.md#시간-단계가-모자랄-때).
- 가장 큰 지지 반력은 경고 없이 10 % 넘게 틀릴 수 있습니다. 변위보다 빠른 모드가 정하기 때문입니다. 중요하면 시간 단계를 한 번 반으로 줄여
  견주십시오.
- 헤드리스 전용: Studio의 validate는 답하고 Studio의 mesh·run은 거부하며, 결과를 다른 형식으로
  내보내지 않습니다.
