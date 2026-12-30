# 문서의 응력 이력에서 구하는 피로 수명 (`results.fatigue`)

[English](../../../../../packages/simcase/fatigue_life.md) | **한국어**

[문서 홈](../../index.md)

`results.fatigue`는 방금 계산한 응력 이력을 부품이 몇 번 견디는지 묻습니다. 물리 유형이 아니라 후처리입니다. 연구
시각마다 응력을 저장하는 3D 유형 둘이 이 요청을 받습니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

- [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md): 켜졌다 꺼지는 발열 같은 열 사이클
- [`mechanics.transient3d`](mechanics_transient3d.md): 계단 하중 뒤의 진동

사면체마다 응력 텐서를 시각별 부호 있는 수 하나로 바꿉니다. rainflow 계수가 그 수열을 사이클로 나누고, Miner 규칙이
재료의 Basquin 곡선으로 손상을 더합니다. 함수는
[`galerkin.fatigue.equivalent_stress`와 `basquin_damage`](../galerkin/fatigue.md)이고 방법은 그 쪽에 있습니다.

```json
{
  "openphysics": "0.3",
  "name": "Bar between rigid walls, one power cycle",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": "copper"}}}},
  "materials": {"copper": {
    "thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.4e6 J/(m^3 K)",
    "youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "linear_expansion_coefficient": "17e-6 1/K",
    "fatigue_strength_coefficient": "500 MPa", "fatigue_strength_exponent": -0.12}},
  "physics": {"cycle": {
    "type": "mechanics.transient_thermoelastic3d",
    "initial_temperature": "300 K", "stress_free_temperature": "300 K",
    "heat_source_density": "2e7 W/m^3", "heat_source_window": ["0 s", "10 s"],
    "convection": {"z1": {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "300 K"}},
    "supports": {"x0": "roller", "x1": "roller", "y0": "roller", "z0": "roller"}}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [
    0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 9.5,
    10, 10.5, 11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5, 15, 15.5, 16, 16.5, 17, 17.5, 18, 18.5, 19, 19.5,
    20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39,
    40, 42.5, 45, 47.5, 50, 52.5, 55, 57.5, 60, 62.5, 65, 67.5, 70, 72.5, 75, 77.5, 80, 82.5, 85, 87.5,
    90]}},
  "results": {"fatigue": {
    "periodic": true, "equivalent_stress_measure": "signed_von_mises", "mean_stress_correction": "none"}},
  "mesh": {"element_size": "5 mm"}
}
```

위의 상자는 `pip install "openphysics[cad]"`로 설치하는 3D 메시 생성기 `meshloom`이 필요합니다. 단순한 상자는 [`layers` 피처
하나](../../capabilities.md#meshloom이-필요한-3d-형상)로 적으면 없어도 됩니다(그때 `x0`, `x1`, `y0`의 이름은 `left`, `right`, `bottom`입니다).

```sh
python -m simcase example fatigue_power_cycle -o cycle.json
python -m simcase run cycle.json
```

실행은 `fatigue: largest Miner sum 4.24171e-09 per period, 2.35754e+08 repeats to failure, tetrahedron 206`으로
끝납니다. 피로 상수는 설명용입니다. physmat에는 피로 자료가 없으니 재료와 그 상태에 맞는 출처의 값을 쓰십시오.

## 키

| 키 | 뜻 |
|---|---|
| `results.fatigue.periodic` | 필수: 연구가 되풀이되는 이력의 한 주기면 `true`, 한 번뿐이면 `false` |
| `results.fatigue.equivalent_stress_measure` | 필수: `"signed_von_mises"`(대각합의 부호를 붙인 von Mises 응력) 또는 `"maximum_principal"` |
| `results.fatigue.mean_stress_correction` | 필수: `"none"`, `"goodman"`, `"gerber"`, `"swt"`(Smith–Watson–Topper) |
| `materials.<m>.fatigue_strength_coefficient` | S_a = σ_f′ (2 N_f)^b의 σ_f′ > 0, 예: `"900 MPa"`. 메시의 모든 재료에 필요 |
| `materials.<m>.fatigue_strength_exponent` | b < 0, 단위 없는 수 |
| `materials.<m>.ultimate_tensile_strength` | S_u > 0: `"goodman"`과 `"gerber"`에 필요하고 나머지 둘에서는 거부 |

영역마다 자기 재료의 곡선을 씁니다. 세 선택은 저마다 수명을 크게 바꾸므로 기본값이 없습니다. 키는 풀기 전에
검사합니다. 빠진 상수는 그 재료에서 `E-PROPERTY-MISSING`이고, 요청 없이 준 피로 상수와 응력 이력을 저장하지 않는 유형의
`results.fatigue`도 거부합니다. Coffin–Manson 상수 `fatigue_ductility_*`는 소성 변형률 이력이 필요하므로 이름을 들어
거부합니다. 응력 값(사면체 수 × 연구 시각 수)은 20,000,000개까지 셉니다.

## 결과

`fields.npz`의 끝에 배열 둘이 더해집니다. `miner_sum` (T,)은 이력을 한 번 지날 때의 손상이고, `repeats_to_failure`
(T,)는 그 역수이며 손상이 없는 곳에서는 무한대입니다. 결과 형식과 배치는 바뀌지 않고, `results.fatigue`가 없는 문서는
전과 똑같이 저장합니다.

`summary.json`에는 `fatigue`가 더해집니다. 선택한 값, `maximum_miner_sum`과 `minimum_repeats_to_failure` 및 그 사면체·
영역·중심, 영역별 같은 두 값(`by_region`), 가장 나쁜 사면체의 사이클입니다. 사이클은 전체 수 `counted_cycles`와, 손상이 큰
순서로 20개까지의 `largest_cycles`로 적고, 저마다 응력 범위, 평균 응력, 횟수(1 또는 0.5), 손상, 양 끝의 연구 시각이
있습니다.

Goodman이나 Gerber에서 평균 응력이 S_u에 이른 사이클의 손상은 무한대입니다. 피로가 아니라 정적 파괴입니다. 합이
표현할 수 있는 가장 큰 수를 넘어도 보정과 상관없이 무한대이며, 응력이 S-N 곡선을 크게 벗어났다는 뜻입니다. 실행은
끝까지 가고 `W-FATIGUE-UNBOUNDED`로 까닭과 함께 경고하며, 그런 사면체의 수와 유한한 값 가운데 최댓값을 적습니다. 배열에는
무한대가 그대로 있고 요약에는 `null`로 적습니다. `--strict`에서는 종료 코드가 3입니다.

**등가 응력이 놓치는 범위.** `maximum_principal`은 압축을 0으로 봅니다. 그래서 인장과 압축을 오가는 응력은 범위가
절반으로 세어집니다. `signed_von_mises`는 전단의 두 방향을 모두 양수로 봅니다. 조임 압력처럼
흔들리는 응력의 옆 방향에 멈춰 있는 응력도 두 값 모두에서 범위의 일부를 가립니다. 실행은 응력이 가장 크게 바뀌는
방향을 따라 같은 이력을 한 번 더 셉니다([`galerkin.fatigue.reference_stress`](../galerkin/fatigue.md#등가-응력)). 그 손상이 5 % 넘게 높은 응력의 손상과
같으면 `W-FATIGUE-SIGN`으로 경고하고 두 합을 적습니다. 배열과 요약은 요청한 등가 응력 그대로입니다. 여는 응력만 뜻한
경우처럼 알고 쓰는 것이면 `physics.<name>.accept`에 `{"W-FATIGUE-SIGN": "이유"}`로 인정합니다. 이 검사 전에는 벽 사이에서
±81.6 MPa를 오가는 막대의 수명이 아무 말 없이 323배로 나왔습니다(2026-12-24).

## 연구 시각 사이가 멀 때

수명은 응력의 높은 거듭제곱입니다. 그래서 온도에는 충분해 보이는 연구 시각도 수명을 몇 배나 틀리게 할 수 있습니다. 두 오차가
겹칩니다. 온도가 뒤처지고(후진 오일러), 응력의 봉우리가 두 연구 시각 사이에 있을 수 있습니다. 한 면이 식는 막대의 무작위 문서
219개에서 수명이 최대 23배 길게 나왔는데 아무 말도 없었습니다.

그래서 `results.fatigue`가 있는 `mechanics.transient_thermoelastic3d` 실행은 연구 시각을 더 촘촘히 했을 때의 가장 짧은 수명을
어림합니다. 자기 수명이 1.17배 넘게 틀리면 `results.fatigue`에 `W-TIME-STEP`으로 경고합니다.

```text
W-TIME-STEP at results.fatigue: the shortest life, 5.85e+07 repeats, is about 2.9 times too long because the study times
  are far apart: solves with every step cut into 4 and more put it near 2e+07 repeats. Cut every step of study.time into 16
```

- 실행은 모든 간격을 4등분해 열을 다시 풀고, 그것을 반으로 나눠 한 번 더 풉니다. 갑자기 바뀐 뒤(시작, 열원의 켜짐과 꺼짐)의 간격은
  첫 4분의 1을 간격의 1/64까지 더 나눕니다. 응력은 손상을 주는 주기의 양 끝 시각에서만 풀며, 보통 8–20번입니다. 두 수명으로
  외삽합니다. 저장되는 결과는 바뀌지 않습니다.
- **어림은 경고가 권하는 실행을 대신하지 않습니다.** 연구 시각이 200개 넘게 필요하면 먼저 나눌 간격을 경고가 적습니다. 느린 곳은
  조금만 나누십시오.
- 연구 시각을 그대로 두려면 물리 항목에서 코드를 받아들입니다: `"accept": {"W-TIME-STEP": "<까닭>"}`. 같은 문서의 온도에 대한 `W-TIME-STEP`도
  함께 받아들여집니다. `simcase run --strict`는 받아들이지 않은 경고가 있으면 멈춥니다.
- 시간이 더 듭니다. 간격이 4배와 8배인 열 풀이 두 번과 응력 풀이가 더해져, 실행이 1.8–3배, 작은 메시에서는 최대
  4.7배 걸렸습니다.
- `"signed_von_mises"`는 응력의 대각합이 부호를 바꾸는 곳에서 뜁니다. 그런 곳에서는 수명 자체가 시각을 어디에 두느냐에 따라 달라집니다.

## 검증

`tests/simcase/test_fatigue_life.py`에 구현 전에 정한 검사가 있습니다(2026-12-23). Linux, Python 3.12, OpenBLAS 스레드
하나, Haswell과 SkylakeX 커널에서 쟀고 판정은 같습니다. 모두 충족합니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| B1–B3 | 두 유형, 두 척도, 주기 여부. 저장된 응력에 엔진 함수 둘을 직접 부른 값과 비교. 있는 메시, 되읽은 메시, 저장본도 | 같음 | 같음 |
| B4 | `results.fatigue`가 없는 두 유형의 배열, 이름, 순서, 요약 | 같음 | 같음. 이 변경 전의 `main`과 비교해도 같음 |
| F1 | 대류를 뺀 봉: σ_xx = −E α (T − T₀)뿐이므로 한 주기의 D = 1/N_f, 한 번이면 그 절반 | 모든 사면체에서 1e-9 | 1.4e-13 |
| F2 | F1을 Basquin 상수만 다른 두 재료로 | 1e-9 | 1.6e-13 |
| F3 | F1을 인장으로, 네 가지 보정을 보정된 진폭의 닫힌 식과 비교 | 1e-9 | 1.4e-13 |
| F4 | 계단 하중 뒤의 진동(사면체마다 16–68 사이클)을 시험에 쓴 다른 rainflow 정의와 비교 | 1e-12 | 2.4e-15 |
| U1 | 예제를 m, Pa, GPa, ms로 | 1e-9 | 같음 |

**연구 시각의 경고**(2026-12-24). 기준을 먼저 등록하고, 규칙을 고를 때 쓰지 않은 무작위 문서 380개로 판정했습니다. 고르게 데워지는
막대 260개는 닫힌 해와, 온도가 고르지 않은 몸 120개(비오 수 0.05–5, 데우는 면, 온도가 고정된 벽, 한쪽이나 양쪽 끝을 잡음)는 모든
간격을 8등분과 16등분한 같은 문서의 외삽값과 견주었습니다. 평균 응력 보정 넷 모두, 1/b는 −6.7부터 −20입니다. «틀림»은 1.25배
넘게, «맞음»은 1.1배 안입니다.

| 기준 | 측정 |
|---|---|
| 틀린 수명을 경고 없이 지나치지 않음 | **등록, 미충족**: 224개 가운데 1개를 놓침, 1.254배 |
| 맞는 수명에 경고 5 % 이하 | 107개 가운데 2개 |
| 적어 준 수명이 90 %에서 2배 안 | 250개 가운데 241개 |
| 적어 준 간격으로 수명이 1.25배 안 | **등록, 미충족**: 186개 가운데 184개, 나머지 둘은 1.48배와 1.65배. 경고 250개 가운데 64개는 연구 시각이 200개를 넘음 |
| 더해진 시간이 실행의 탄성 풀이 시간 이하 | **등록, 미충족**: 연구 시각 36개, 사면체 18,432개에서 0.9배, 7–11개에서 1.7–2.2배, 작은 메시에서 약 6배 |
| 냉각이 없으면 경고 없음 | 막대 60개에서 0개 |
| 배열과 요약이 그대로 | 문서 20개에서 비트까지 같음 |

독립 검토는 다른 문서 244개(재료 다섯의 층, 복사, 고정 온도)에서 1.25배 넘게 틀린 수명 152개를 찾았습니다. 경고가 없던 것은 하나이며 수명이 1e48회입니다.
1.1배 안인 37개에는 경고가 없었습니다. 적어 준 간격으로도 76개 가운데 3개가 1.25배 넘게 틀렸고(1.26, 1.60, 3.8배), 모두 1회 아래이거나 1e30회 위입니다.

일부러 넣은 잘못 일곱 가지가 저마다 시험을 실패시킵니다. 첫 시각을 뺌, `periodic`을 뒤집음, 모든 영역에 한 재료의 상수를
씀, 보정이나 척도를 무시함, 사면체를 섞음, 요청이 없는데도 계산함입니다.

**시각과 메시에 따른 예제의 수명**(기록이며 합격 기준이 아님): 가장 나쁜 사면체의 파괴까지 반복 수입니다.

| 연구 시각 | 5 mm | 2.5 mm |
|---|---|---|
| 12개, 2026-12-24까지의 예제 | 3.04e8 | 3.00e8 |
| 예제의 81개 | 2.36e8 | 2.33e8 |
| 간격을 반으로, 161개 | 2.26e8 | 2.23e8 |

예제의 간격을 반으로 줄이면 응력 범위는 0.5 %, 수명은 4 % 바뀝니다. 수명이 응력의 1/b = −8.3제곱에 비례하기 때문입니다.
12개로 풀면 가장 뜨거울 때 1.6 K 낮고 수명이 35 % 길게 나옵니다. 그렇게 풀면 `W-TIME-STEP`으로 경고합니다([긴 단계](thermal_transient2d.md#긴-단계의-시간-오차)).
경고가 없다고 수명이 맞는 것은 아닙니다. 쓰기 전에 이렇게 확인하십시오.

## 한계

- **저장된 연구 시각만 세고**, 온도도 연구 시각에서 다음 연구 시각으로 한 걸음에 풉니다. `mechanics.transient_thermoelastic3d`에서는
  실행이 [그것이 수명을 얼마나 바꾸는지 어림해](#연구-시각-사이가-멀-때) 경고합니다. `mechanics.transient3d`에는 경고가 없습니다.
  열원이 꺼지는 순간처럼 봉우리가 예상되는 때에 연구 시각을 두십시오.
- **선형 사면체의 응력은 요소마다 하나입니다.** 노치나 모서리의 봉우리를 낮게 보므로 그곳의 수명이 실제보다 훨씬 길게
  나올 수 있습니다. 노치를 잘게 나누어 견주십시오. 노치(Neuber) 보정은 없습니다.
- **부호 있는 von Mises 응력은 텐서 전체를 수 하나로 줄인 것입니다.** 대각합의 부호가 바뀌는 곳에서 부호가 튀어 없는 범위를
  만들거나 있는 범위를 가릴 수 있고, 성분들이 서로 어긋나게 변하는 비비례 하중에는 맞지 않습니다. 임계면 기준은 없습니다.
- 응력–수명만 다룹니다. 내구 한도, 표면·크기·신뢰도 계수, 소성 변형률–수명은 없습니다.
- 한 주기를 있는 그대로 되풀이합니다. 처음 온도로 돌아오지 않는 열 사이클은 처음으로 뛰어 돌아가는 것도 사이클에 듭니다.
- 정적 하중에 하중 이력을 따로 주는 방법과, [랜덤 진동](mechanics_random_vibration3d.md)의 밀도에서 구하는 수명은 없습니다.
- 엔진 자체의 [한계와 검증](../galerkin/fatigue.md)이 그대로 적용됩니다.
- Studio에서는 쓸 수 없습니다. Linux에서 검증했습니다.
