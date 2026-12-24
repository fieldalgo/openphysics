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

위의 상자는 소스에서 빌드하는 3D 메시 생성기 `meshloom`이 필요합니다. 단순한 상자는 [`layers` 피처
하나](../../capabilities.md#meshloom이-필요한-3d-형상)로 적으면 없어도 됩니다(그때 `x0`, `x1`, `y0`의 이름은 `left`, `right`, `bottom`입니다).

```sh
python -m simcase example fatigue_power_cycle > cycle.json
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

- **저장된 연구 시각만 셉니다.** 두 시각 사이의 봉우리는 보이지 않고, 수명이 너무 길게 나옵니다. 열원이 꺼지는 순간처럼
  봉우리가 예상되는 때에 연구 시각을 두십시오.
- **시간 간격 때문에 식는 몸의 수명이 너무 길게 나옵니다.** 온도를 연구 시각에서 다음 연구 시각으로 한 걸음에 풉니다(후진
  오일러). 그래서 점점 느려지는 온도 상승을 낮게 보고, 수명은 응력의 높은 거듭제곱이라 크게 달라집니다. 이를 알리는 경고는
  없습니다. 두 벽 사이에 막히고 한 면이 식는 막대의 닫힌 해와 견주면(무작위 문서 219개, 1/b는 −6.7부터 −20, 열원이 꺼지는
  순간은 늘 연구 시각) 최대 응력은 1–21 % 낮고 **수명은 1.07–23배 길었습니다**. 간격이 열 시상수의 0.05배보다 작으면 최대
  1.4배, 0.1배보다 작으면 1.8배, 0.5배보다 작으면 5.7배입니다. 냉각이 없으면 정확했습니다. 간격을 모두 반으로 줄여 수명이
  더 바뀌지 않을 때까지 견주십시오.
- **선형 사면체의 응력은 요소마다 하나입니다.** 노치나 모서리의 봉우리를 낮게 보므로 그곳의 수명이 실제보다 훨씬 길게
  나올 수 있습니다. 노치를 잘게 나누어 견주십시오. 노치(Neuber) 보정은 없습니다.
- **부호 있는 von Mises 응력은 텐서 전체를 수 하나로 줄인 것입니다.** 대각합의 부호가 바뀌는 곳에서 부호가 튀어 없는 범위를
  만들거나 있는 범위를 가릴 수 있고, 성분들이 서로 어긋나게 변하는 비비례 하중에는 맞지 않습니다. 임계면 기준은 없습니다.
- 응력–수명만 다룹니다. 내구 한도, 표면·크기·신뢰도 계수, 소성 변형률–수명은 없습니다.
- 한 주기를 있는 그대로 되풀이합니다. 처음 온도로 돌아오지 않는 열 사이클은 처음으로 뛰어 돌아가는 것도 사이클에 듭니다.
- 정적 하중에 하중 이력을 따로 주는 방법과, [랜덤 진동](mechanics_random_vibration3d.md)의 밀도에서 구하는 수명은 없습니다.
- 엔진 자체의 [한계와 검증](../galerkin/fatigue.md)이 그대로 적용됩니다.
- Studio에서는 쓸 수 없습니다. Linux에서 검증했습니다.
