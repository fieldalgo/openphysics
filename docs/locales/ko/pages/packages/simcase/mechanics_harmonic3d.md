# 지지된 3D 구성 요소의 조화 응답(`mechanics.harmonic3d`)

[English](../../../../../packages/simcase/mechanics_harmonic3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.harmonic3d`는 버전 1 형상 블록의 지지된 `3d` 구성 요소 하나가 하나 이상의 주파수에서 exp(−iωt)로 변하는
하중에 내는 정상 조화 응답을 구합니다: 선형 또는 10절점 사면체 위에서 선택적 Rayleigh 감쇠와 함께
[K − ω²M − iω(αM + βK)] u = f. 종류 `mechanics3d`의 네 번째 형식이며
[`mechanics.elasticity3d`](mechanics_elasticity3d.md), [`mechanics.modes3d`](mechanics_modes3d.md),
[`mechanics.buckling3d`](mechanics_buckling3d.md)와 나란히 있습니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
`mechanics.elasticity3d`와 같고, 재료는 `mechanics.modes3d`와 같습니다. 풀이는
[`galerkin.structural_harmonic3d.solve_structural_harmonic_3d`](../galerkin/structural_harmonic3d.md)입니다. Studio는 이 형식을
열지 않습니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

예제 [`examples/simcase/harmonic_plate.json`](../../../../../../examples/simcase/harmonic_plate.json)은 한 끝을 고정하고 윗면에
1 kPa 압력 진폭을 준 100 × 20 × 5 mm 알루미늄 판이며 100, 500, 1000 Hz에서 풉니다(첫 고유진동수는
417 Hz). 10절점 사면체를 씁니다:

```json
{
  "openphysics": "0.3",
  "name": "Aluminium cantilever plate, harmonic response",
  "geometry": {"version": 1, "components": {"plate": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 5},
    "background": {"material": null},
    "features": [{"name": "plate", "type": "layers", "z0": 0,
                  "layers": [{"name": "plate", "thickness": 5, "material": "aluminium"}]}]}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.harmonic3d", "supports": {"left": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"},
                           "frequency": {"unit": "Hz", "values": [100, 500, 1000]},
                           "stiffness_proportional_damping_coefficient": "1e-5 s",
                           "element_order": 2}},
  "mesh": {"element_size": "5 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/harmonic_plate.json"))
result.frequency                         # (3,) Hz, 준 그대로
result.displacement                      # (3, N, 3) 복소, m, exp(-i omega t)
result.maximum_displacement_amplitude    # (3,) m, 절점 가운데 가장 큰 |u|
result.summary()["frequencies"][1]       # {"index": 2, "frequency": ..., "reaction_force_by_support": ...}
```

예제는 10절점 사면체(`element_order: 2`)에서 풉니다. 이 키를 빼면 선형 요소가 굽힘에 지나치게 뻣뻣하고, 실행이 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)).

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | `mechanics.modes3d`와 같음 |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`. 이 키나 `prescribed_displacement` 가운데 하나는 필수 |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: [성분별로](mechanics_modes3d.md#성분별로-붙잡기) 0에 붙잡음 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)(`W-P1-LOCKING`)를 인정함 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | 하중 진폭, `mechanics.elasticity3d`와 같고 모두 같은 위상; 적어도 하나 필요 |
| `physics.<name>.frequency` | 필수: 주파수 하나 또는 1–100개의 태그 배열, 각각 0 Hz 이상이고 한 번씩 |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s); 없으면 0 |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s); 없으면 0 |
| `physics.<name>.response_points` | 선택: `{name: [x, y, z]}`, 응답을 읽을 점; [응답 점](#응답-점) |
| `physics.<name>.element_order` | 1(선형 사면체, 기본) 또는 2(굽힘에서 잠기지 않는 10절점 사면체, [요소 차수](#요소-차수)) |
| `physics.<name>.accept` | `{"W-RESONANCE-SKIPPED": "이유"}`: [건너뛴 공진](#공진-찾기)의 경고를 인정함. `{"W-ROUNDING-UNCERTAIN": "이유"}`는 [공진 옆의 반올림](#지지와-실행) 경고 |
| `mesh.element_size` | 필수 |

하중이 없는 문서는 풀이 전에 거부됩니다: "a harmonic response needs a load: give a traction, a gauge_pressure or a
body_force_density (each is the amplitude of an in-phase load)"(`physics.<name>`의 `E-KEY-MISSING`). 음의 주파수는 양의
정의역이 그 항목에서 거부합니다(예: `physics.<name>.frequency.values[1]`의 `E-DOMAIN`). 되풀이된 값이나 100개 초과는
`physics.<name>.frequency`의 `E-DOMAIN`이고, 음의 감쇠 계수도 그 키에서 `E-DOMAIN`입니다. 밀도 없는 재료는
`mechanics.modes3d`처럼 거부합니다. `gravitational_acceleration`(정적 하중), `force`,
`absolute_pressure`, `mode_count`(`mechanics.modes3d`의 키), `plane`, 물리 항목에 둔 재료 키, 모든 열 키는 이름으로
거부합니다.

상자가 아닌 형상의 경계에는 피처 이름이 붙습니다: 다각형을 밀어낸 피처 `L`에서 변 `foot` 위의 면은 `L.foot`입니다
([경계의 이름](geometry_document.md)).

## 공진 찾기

**봉우리를 건너뛴 훑기는 그렇다고 알립니다.** 주파수가 3개 이상이면 실행이 가장 낮은 모드 20개 가운데 주파수 사이에 있는 가장 센 공진을 찾아
그곳의 응답을 풉니다. 가장 큰 \|u\|가 적힌 모든 값보다 10 % 넘게 크면 그 공진과 진폭, 봉우리를 보여 줄 간격을 알립니다. 5개부터는 훑기로 보아
경고 `W-RESONANCE-SKIPPED`, 고른 3–4개이면 안내 `I-RESONANCE-SKIPPED`이고 둘 다 `physics.<name>.frequency`에 납니다. 이 문서의 예제에는
안내가 붙습니다. 100 Hz와 500 Hz 사이의 417 Hz에서 판은 0.645 mm 움직이고, 적힌 가장 큰 진폭의 17배입니다. 결과는 바뀌지 않습니다. 찾는 데
주파수 두 개쯤, 선형 사면체의 작은 메시에서는 일곱 개까지의 시간이 들므로(`timing.wall_time.resonance_check`) 2개일 때는 찾지 않고 로그에 그렇게 적습니다. 판정한 방법:
[주파수 사이의 공진](../galerkin/structural_harmonic3d.md#주파수-사이의-공진).

[`mechanics.modes3d`](mechanics_modes3d.md)가 고유진동수를 줍니다. 굽는 부품에는 거기서도 `element_order: 2`를 쓰십시오.
감쇠 없이 진동수를 훑어도 공진을 찾습니다. 공진에서 응답의 변위 성분은 무한대를 지나며 부호가 바뀌므로, 그 역수가 0을 지납니다.

단면 6 × 25 mm, 길이 100 mm, 높이 80 mm의 강철 L자 브래킷을 발에서 고정하고 끝에 15 N을 주어 이렇게 구하니, 6 mm 요소에서
217 Hz, 4 mm 요소에서 216.6 Hz였습니다. 중심선을 따라 놓은 보 두 개의 틀을 정적 모양으로 어림하면 223 Hz입니다. 0 Hz로 구한
정적 처짐은 0.173 mm이고 틀은 0.178 mm입니다. 같은 하중을 `mechanics.transient3d`에서 계단으로 주면 반 주기 뒤에 정적 값의
1.97배까지 갑니다. 2 mm 선형 사면체는 241 Hz와 0.140 mm를 냈습니다.

## 요소 차수

`element_order: 2`는 메시의 galerkin 10절점 `QuadraticMesh3D`에서 풉니다. 이때 지지는 그 면의 모든 꼭짓점과 모서리 절점을
잡습니다. 변위와 반력은 모든 10절점 자유도에 있고, `tetrahedra`는 (T, 10), 응력은 사면체마다의 부피 평균, 배치는
`harmonic3d-p2-node-tet-regions-v1`이며, 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다. 없거나 `1`이면 문서는
전과 비트까지 같게 돕니다.

차수 1에서는 굽힘에서든 파장당 요소가 모자라서든 선형 사면체가 지나치게 뻣뻣하면 `W-P1-LOCKING`이 납니다([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)).

크기 상한은 차수 2에서 인수분해하는 다른 형식처럼 변위 미지수 76,000개입니다. 이 형식으로 꽉 찬 정육면체에서 측정했습니다
(주파수 하나, 점마다 새 프로세스, BLAS 스레드 하나, VmHWM, 4코어 15 GiB Linux 컨테이너, 2026-12-23): 자유 미지수 66,528개
3,168 MiB와 인수분해 87초, 72,864개(모두 75,141개) 3,833 MiB와 141초, 79,200개 4,352 MiB로 상한을 정하는 4 GiB 선을 넘습니다.

**비용.** 같은 메시에서 미지수는 약 6배, 실행 시간은 2–12배, 메모리는 막 시작한 프로세스의 98 MiB를 뺀 몫이 4–9배입니다.
같은 오차라면 훨씬 쌉니다(BLAS 스레드 하나, 실행마다 새 프로세스, 2026-12-24; 오차는 2.5 mm와 14 mm 10절점 사면체 기준):

| 실행 | 미지수 | 시간 | 최대 메모리 | 오차 |
|---|---|---|---|---|
| `harmonic_plate`, 2.5 mm, 차수 1 | 5,949 | 0.6초 | 161 MiB | 100 Hz의 최대 \|u\| −46 % |
| 같은 메시, 차수 2 | 37,365 | 7.1초 | 666 MiB | 기준 |
| 1.25 mm, 차수 1 | 38,835 | 11.3초 | 737 MiB | −19 % |
| 10 mm, 차수 2 | 1,863 | 0.1초 | 125 MiB | −1.7 % |
| `response_spectrum_cantilever`, 25 mm, 차수 1 | 3,102 | 0.8초 | 131 MiB | 34 % 너무 뻣뻣함 |
| 같은 메시, 차수 2 | 17,958 | 1.7초 | 239 MiB | 0.1 % |
| 7.3 mm, 차수 1 | 52,050 | 20.8초 | 687 MiB | 4.8 % |
| 100 mm, 차수 2 | 891 | 0.1초 | 116 MiB | 1.6 % |

차수 2도 판 두께보다 많이 넓지 않은 요소가 필요합니다. 네 변을 고정한 100 × 100 × 2 mm 판은 20 mm 요소 한 층에서 첫
진동수가 9 % 높고 10 mm 요소에서 1.6 % 높습니다(푸아송비 0.33). 푸아송비가 0.5에 가까우면 더 나쁩니다: 한 변을 고정한
100 × 100 × 2 mm 판은 푸아송비 0.45, 12.5 mm 요소에서 절반 크기의 진동수보다 5.7 % 높습니다. `mesh.element_size`를 한 번
반으로 줄여 비교하십시오.

## 지지와 실행

지지, 그 거부, 강체 운동 규칙, 하중 검사는 [`mechanics.elasticity3d`](mechanics_elasticity3d.md#지지)와 같습니다. 풀이
전에 러너는 인수분해하는 3D 역학 형식의 크기 상한(변위 미지수 100,000개, `E-MESH-COUNT`)과 돌려줄 배열의 상한을
확인합니다: 복소 값 F × (3N + 9T)개(F 주파수, N 절점, T 사면체)가 40,000,000개(약 640 MB) 이하. 넘으면
`physics.<name>.frequency`에서 그 수와 함께 거부합니다. 그다음 영역별 E·ν·ρ, `prescribed_displacement = {(node,
component): 0.0}`, 면 견인(게이지 압력 p는 −p n), 체적력, 주파수, α·β로 엔진을 부릅니다. 실행과 이 직접 호출은
바이트까지 같은 배열을 줍니다. `simcase.solve_harmonic3d(doc, mesh)`는 기존 메시나 그 읽어 들인 메시에서 풀고,
`simcase.harmonic3d_supports`와 `simcase.check_harmonic3d`는 다른 도우미와 같은 꼴입니다.

감쇠 없이 고유진동수에서는 계가 특이합니다. 엔진은 특이하거나 수치적으로 특이한 분해를 거부하고, `run`은 엔진 문장과
"a natural frequency without damping; move the frequency or give damping"를 붙여 `physics.<name>.frequency`
(`E-DOMAIN`)에서 알립니다. 감쇠가 작고 고유진동수에 가까우면 응답이 크지만 유한합니다. 이때 엔진은 공진을 옮기는
반올림을 [보정합니다](../galerkin/structural_harmonic3d.md#공진-옆). 반올림이 결과를 아직 1e-6보다 많이 움직였을 수 있으면 `W-ROUNDING-UNCERTAIN`으로 경고하고(`--strict`는 거부,
`physics.<name>.accept`로 인정), 변위의 1e-4를 넘으면 `physics.<name>.frequency`에서 거부합니다. 주파수를 옮기거나 감쇠를 주십시오.
그런 주파수 옆의 공진을 건너뛰었으면 같은 경고가 함께 말합니다.

## 결과

결과 형식은 `mechanics.harmonic3d-result-v1`, 배치는 `harmonic3d-p1-node-tet-regions-v1`, 시간 관례는 exp(−iωt)입니다.
`fields.npz`에는 메시, `frequency`(F,)와 복소 `displacement`(F, N, 3), `stress`(F, T, 9; xx, xy, xz, yx, …, zz),
`reaction_force`(F, N, 3, 지지가 가하는 힘, 관성·감쇠 포함), `relative_residual`(F,), 잡힌 성분이 있습니다.
`summary.json`에는 3D 역학 종류의 봉투, 필드 지도, 경로, 영역, 재료, 메시, 되풀이한 지지, 준 그대로의 하중(SI), 두 감쇠
계수와 주파수마다 다음이 있습니다:

| 요약 키 | 뜻 |
|---|---|
| `frequencies[j].frequency` | Hz |
| `frequencies[j].modal_damping_ratio` | 감쇠가 있으면: α/(2ω) + βω/2, 두 계수가 이 주파수의 공진에 주는 감쇠비. α가 0보다 크면 0 Hz에는 없음 |
| `frequencies[j].maximum_displacement_amplitude`, `.maximum_displacement_node` | 절점 가운데 가장 큰 \|u\| = √(Σ\|uᵢ\|²)와 그 절점 |
| `frequencies[j].reaction_force_by_support` | `supports`, `prescribed_displacement` 순서. 두 지지가 공유하는 모서리의 같은 성분을 함께 잡으면 먼저 적은 쪽이 그 반력을 모두 가지며, 지지를 모두 더하면 전체 반력입니다. 지지마다 `{"unit": "N", "re": [x, y, z], "im": [x, y, z], "time_convention": …}` |
| `frequencies[j].relative_residual` | 엔진의 자유 방정식 잔차 |
| `maximum_relative_residual` | 그 가운데 가장 큰 값 |
| `rounding_correction` | 엔진이 가늘고 긴 물체나 [공진 옆](../galerkin/structural_harmonic3d.md#공진-옆)의 주파수를 [보정](../galerkin/structural_harmonic3d.md#가늘고-긴-물체)했을 때만 있음. 주파수마다 null이거나, 반올림이 변위와 변형률을 아직 얼마나 움직였을 수 있는지의 상대값 |

고정한 볼트 구멍의 반력은 볼트의 힘이 아닙니다. [받침을 잡는 볼트의 힘](mechanics_connections3d.md#받침을-잡는-볼트의-힘)을 보십시오.

다른 형식으로 내보내기는 이 배치를 지원하지 않는다고 거부합니다. `fields.npz`를 읽으십시오.

### 응답 점

```json
"response_points": {"tip": ["100 mm", "0 mm", "0 mm"]}
```

은 판의 자유 끝 모서리에서 응답을 저장합니다. 점은 [`mechanics.random_vibration3d`](mechanics_random_vibration3d.md)에서처럼
메시의 절점이어야 하고, 형상의 모든 꼭짓점은 절점입니다. 다른 자리는 풀기 전에 가장 가까운 절점의 위치와 함께 거부합니다.
`summary.json`은 점마다 절점, 그 위치, 요청한 점과의 거리(반올림뿐), 진동수마다 변위를 복소수와 진폭으로 줍니다.
`response_points.csv`는 점과 진동수마다 한 줄로 각 성분의 진폭(m)과 위상(도)을 담으며, `"save_fields": false`일 때도 씁니다.
시간 약속이 exp(−iωt)이므로 양의 위상은 하중보다 늦습니다.
`displacement_amplitude_m`은 성분 진폭 제곱합의 제곱근 √(Σ|u_i|²)입니다. 성분의 위상이 다르면 한 주기 동안의 가장 큰
|u(t)|보다 큽니다. 검토의 840 Hz 막대에서 6.22e-6 m에 대해 7.02e-6 m로 13 % 컸으며, 안전한 쪽입니다.

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

면 안의 점은 형상이 거기에 꼭짓점을 두기 전에는 절점이 아닙니다. 가장 가까운 절점은 메시 크기마다 달라지므로 거부도
매번 다른 절점을 알려 줍니다. 그 점을 형상의 꼭짓점으로 만드십시오. 예를 들어 면 위에서 층 경계와 feature 경계가 만나는
곳에 두면, 형상의 모든 꼭짓점은 절점입니다.

### 모서리의 응력

날카로운 오목 모서리의 응력은 메시를 나눌 때마다 커지므로 그 최댓값에는 뜻이 없습니다. 위 브래킷에 15 N을 정적으로 주면 요소의
가장 큰 von Mises 응력은 6, 4, 3 mm 요소에서 7.6, 8.6, 10.5 MPa입니다. 대신 모서리에서 벽 두께 하나만큼 떨어진 곳의 응력을 두께
방향 직선으로 읽으십시오. 거기서 표면의 굽힘 응력은 8.79, 8.81, 8.83 MPa이고 보 이론은 8.80 MPa입니다. 모서리 자체의 응력이
필요하면 필릿을 모델에 넣으십시오.

## 검증

`tests/simcase/test_mechanics_harmonic3d.py`에 구현 전에 정한 검사(2026-12-15)가 있습니다. 이 형식은 자기 물리를
더하지 않으므로 검사는 문서에서 엔진까지의 연결을 봅니다. 엔진의 물리는 엔진 시험이 확인합니다
([조화 응답](../galerkin/structural_harmonic3d.md)). Linux에서 2026-12-15에 측정:

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| H1 | 예제를 `simcase.run`으로, 시험이 메시에서 만든 인자로 직접 부른 엔진과 비교; `mesh3d_from_arrays` 읽어 들인 메시에서 `solve_harmonic3d`도 | 주파수·변위·응력·반력·잔차 SHA-256 같음 | 같음 |
| H2 | 감쇠 없는 0 Hz를 같은 메시·하중의 `mechanics.elasticity3d`와 비교 | 최대 차 ≤ 최대 \|u\|의 1e-6; 허수부 정확히 0 | 7.8e-11; 0 |
| H2 | 감쇠 키를 뺀 것과 0을 준 것 | 비트 같음 | 같음 |
| H3 | 하중 × 2; 같은 몸체를 m와 mm로 | 1e-12 안에서 ×2; 1e-10 안에서 같음 | 통과 |
| H4 | 거부 키, 주파수(음수·되풀이·101개), 주파수 없음, 하중 없음, 밀도 없음, 음의 감쇠, 배열 상한, 강체 운동, 잡힌 성분의 하중 | 코드와 경로, 풀이 전, 경로 한 번 | 모두 |
| H5 | 엔진의 특이 계 거부 | 엔진 문장과 함께 `physics.<name>.frequency`의 `E-DOMAIN` | 통과 |
| H6, H7 | 읽어 들인 메시에서 도우미, 다른 형식 거부; 저장 파일 | 정확 | 모두 |

**H2가 비트 일치가 아니라 1e-6인 이유.** 감쇠 없는 0 Hz의 조화 계는 정적 강성 계와 같지만, `mechanics.elasticity3d`는
그것을 반복법으로 풀 수 있고 이 형식은 인수분해합니다. 두 답은 반복 풀이의 허용 오차까지만 같고 비트까지 같지는
않습니다. 최대 변위의 1e-6은 실행 전에 정했고, 예제에서 7.8e-11이었습니다.

**H5는 대역을 씁니다.** 시험은 엔진을 그 특이 계 문장을 내는 대역으로 바꿉니다. `mechanics.modes3d`가 계산한 실제
고유진동수가 분해를 수치적으로 특이하게 만든다는 보장은 없으므로(메시와 반올림에 달림) 실제 공진은 단언하지 않습니다.

**기록만(판정 아님).** 예제 판의 감쇠(β = 1e-5 s)로 같은 메시의 `mechanics.modes3d` 첫 고유진동수(559.116 Hz)의 0.98–1.02배
에서 주파수 81개를 풀면 가장 큰 변위 진폭(0.27 mm)이 558.836 Hz, 한 간격(0.28 Hz) 아래(상대 5.0e-4)에 옵니다. 감쇠가
작은 봉우리는 비감쇠 진동수보다 조금 아래에 있습니다.

`element_order: 2`에서(2026-12-23에 코드보다 먼저 등록; `tests/galerkin/test_structural_harmonic3d_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| O1 | 차수 1과 키를 뺀 것; 예제를 이전 판과 비교 | SHA-256 같음 | 같음 |
| O2 | 실행을 직접 부른 엔진, 읽어 들인 메시의 `solve_harmonic3d`와 비교 | SHA-256 같음 | 같음 |
| O3 | 감쇠 없는 0 Hz를 10절점 정적 풀이와 비교, 고정과 롤러 지지 | 1e-9 | 1.3e-10 |
| O4 | 응답에서 읽은 비감쇠 공진을 첫 10절점 모드와 비교: 예제의 판; 한 변을 고정한 요소 한 층 두께의 정사각 판 | 0.5 % | 2e-10; 3e-9 |
| O5 | 옆이 막힌 막대의 정상 P파, 정확한 3D 해(공간에 따라 변하는 체적력이 필요한 제조 해 대신): L2 차수 | ≥ 2.7 | 2.93 |
| O6 | 감쇠를 작은 메시의 모든 모드 중첩과 비교 | 1e-8 | 2.6e-10 |
| E1 | 예제를 요소 크기 절반과 비교: 첫 진동수; 100, 500, 1000 Hz의 최대 \|u\| | 5 % | 0.7 % 뻣뻣함; −0.7, +1.5, +0.1 % |

응답 점(코드 전에 2026-12-24 등록; `tests/simcase/test_response_points3d.py`):

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| P1 | 점이 있는 문서와 없는 같은 문서의 필드; 점이 없는 문서와 이전 버전 | SHA-256 동일 | 동일 |
| P2 | 두 요소 차수에서, 다시 읽은 요약과 CSV 대 저장한 필드의 그 절점 값 | 같음 | 같음 |
| P3 | 요소 모서리의 가운데: 차수 2에서는 절점, 차수 1에서는 풀기 전에 거부 | 받음; `E-DOMAIN` | 통과 |
| P4 | α 감쇠로 축을 따라 당긴 막대의 끝, 3과 9 kHz, 정확한 해 대비 진폭; 위상 | 1e-4; 0.01° | 5.4e-8; 1.0e-7° |

## 한계

- **물체에 정적 응력이 없습니다.** 예하중이 걸리면 공진이 옮겨 갑니다. 그때는
  [`mechanics.prestressed_harmonic3d`](mechanics_prestressed_harmonic3d.md)를 쓰십시오.
- **선형 사면체는 굽힘에서 뻣뻣합니다**(`mechanics.modes3d`와 같음): `element_order: 1`에서는 가는 부재의 공진이 높게 나옵니다. 선형 사면체에서 예제의 첫
  고유진동수는 2.5 mm에서 559 Hz(45 % 너무 뻣뻣함), 1.25 mm에서 458.6 Hz, 1 mm에서
  445 Hz(약 1분)이고, 2.5 mm 10절점 사면체에서는 415.7 Hz입니다. 굽는 부품에는 `element_order: 2`를 쓰십시오. 실행이 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)).
- 같은 위상의 하중만: 하중마다 실수 진폭입니다. 자기 위상을 가진 하중은 아직 받지 않습니다.
- Rayleigh 감쇠만(몸체 전체에 α 하나, β 하나). 재료별·모드별 감쇠는 없습니다.
계수를 맞춘 두 주파수에서 벗어나면 감쇠비가 달라져 봉우리가
  몇 배 낮게 나올 수 있습니다([얼마나](../galerkin/structural_harmonic3d.md#맞춘-두-주파수에서-벗어난-레일리-감쇠)). 요약의 `modal_damping_ratio`를 보십시오.
- 지지는 그 성분을 0으로 잡습니다. 소변형률, 상수 등방 재료, 모든 계면 접합.
- 크기 상한은 변위 미지수 100,000개(주파수마다 한 번 인수분해)이고, 돌려줄 배열도 위처럼 제한합니다.
- 헤드리스 전용: Studio의 validate는 답하고 Studio의 mesh·run은 거부하며, 결과를 다른 형식으로
  내보내지 않습니다.
