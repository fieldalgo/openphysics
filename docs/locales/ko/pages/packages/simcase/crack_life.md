# 상자 안 균열의 피로 수명 (`results.crack_growth`)

[English](../../../../../packages/simcase/crack_life.md) | **한국어**

[문서 홈](../../index.md)

`results.crack_growth`는 [`mechanics.crack3d`](mechanics_crack3d.md) 문서의 균열이 정한 길이까지 자라는 데 하중 이력이 몇 번 되풀이되는지 구합니다. 실행은 여러 균열 길이에서 상자의 메시를 다시 만들어 풀고, 길이마다 앞면을 따른 K_I의 평균을 얻은 뒤, 그 표에 Paris 법칙을 적분합니다([`galerkin.crack_growth_life`](../galerkin/crack_growth.md)).

```json
{
  "openphysics": "0.3",
  "name": "Edge crack in a strip, fatigue life",
  "geometry": {"version": 1, "components": {"strip": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2, "zmin": -40, "zmax": 40},
    "background": {"material": "steel"}}}},
  "materials": {"steel": {
    "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
    "reference_growth_rate": "1e-8 m", "reference_stress_intensity_range": "10 MPa m^(1/2)", "paris_exponent": 3,
    "fracture_toughness": "60 MPa m^(1/2)"}},
  "physics": {"crack": {
    "type": "mechanics.crack3d",
    "crack": {"shape": "through", "normal": "z", "mouth_face": "x0", "mouth_position": ["0 mm", "0 mm", "0 mm"],
              "length": "4 mm"},
    "supports": {"y0": "roller", "y1": "roller"},
    "traction": {"z0": ["0 MPa", "0 MPa", "-100 MPa"], "z1": ["0 MPa", "0 MPa", "100 MPa"]}}},
  "mesh": {"element_size": "0.4 mm"},
  "results": {"crack_growth": {"final_crack_length": "10 mm", "load_factor": [0, 1], "periodic": true}}
}
```

위의 띠는 폭 20 mm, 평면 변형률이고, 4 mm 가장자리 균열이 0–100 MPa를 받습니다. 스레드 하나로 약 25초 걸리고 다음과 같이 끝납니다.

```text
crack growth: 46583.7 repeats of the history to the final length
  with the largest K_I on the front instead of the mean: 45948.1 repeats of the history to the final length
  assumed: the crack across the whole width keeps a straight front; K_I along the front differs by 1.4 % at most (refused above 5 %)
  without every other crack length the life changes by 2.1 %
```

진전 상수는 보기일 뿐입니다. physmat에는 균열 진전 자료가 없으므로 재료와 환경에 맞는 출처에서 가져오십시오.

## 받는 균열과 가정

두 가지 균열은 앞면의 모양이 그대로인 동안 길이 하나로 나타냅니다. 표면 균열은 길이가 둘 필요하므로 [따로 다룹니다](#표면-균열).

| 균열 | 길이 | 가정 |
|---|---|---|
| `"through"`, 폭 전체 | `length` | 앞면이 곧게 남음 |
| `semi_axes`가 같고 상자 안에 묻힌 `"elliptical"`(대칭면으로 절반이나 1/4도 가능) | 반지름 | 원이 원으로 남음 |

**이 두 균열의 가정은 길이마다 검사합니다.** 앞면을 따른 K_I의 차이가 평균의 5 %를 넘거나(m = 3이면 진전 속도로 약 15 %), 균열을 제 평면에서 벗어나게 하는 K_II나 K_III가 5 %를 넘으면 실행을 멈춥니다. 가장 큰 차이는 늘 로그와 요약에 적습니다. K가 없는 끝(자유 표면, 하중을 받는 면)과 그 옆 꼭짓점은 평균과 검사에서 뺍니다.

**상자 안에 묻힌 타원은 거부합니다.** 자라면서 모양이 바뀌기 때문입니다. `results.crack_growth` 없이 돌리면 그런 앞면의 K는 지금도 나옵니다. 고른 크기마다 돌리십시오.

## 키

| 키 | 뜻 |
|---|---|
| `results.crack_growth.final_crack_length` | 필수: 다다를 길이, 반지름 또는 깊이. 문서의 균열보다 커야 함 |
| `results.crack_growth.surface_growth_ratio` | 표면 균열에서 필수, 나머지에서는 거부: β, [아래](#표면-균열) 참고 |
| `results.crack_growth.crack_length_count` | 푸는 길이의 수, 3–50, 고른 비로 나눔(기본 6) |
| `results.crack_growth.load_factor` | 필수: 문서 하중의 배수로 순서대로 적은 이력. 예: `[0, 1]`. 셋을 넘으면 `{"values": [0, 1, 0.5, 1]}` |
| `results.crack_growth.periodic` | 필수: 이력이 되풀이되면 `true`, 한 번이면 `false` |
| `materials.<m>.reference_growth_rate`, `reference_stress_intensity_range`, `paris_exponent` | da/dN = v (ΔK/ΔK_ref)^m의 v(한 사이클), ΔK_ref, m |
| `materials.<m>.threshold_stress_intensity_range` | 선택: 이 값 이하의 사이클은 균열을 키우지 않음 |
| `materials.<m>.fracture_toughness` | 선택: 가장 큰 K가 이 값에 이르면 진전이 끝남 |
| `materials.<m>.walker_exponent` | 선택: (0, 1]의 γ, 하중비의 영향 |

**단위.** K는 `N/m^(3/2)`, `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)`, `ksi in^(1/2)`로 씁니다. 공개된 계수 C는 그 단위로 ΔK_ref = 1일 때의 v로 적습니다. 사이클당 인치와 ksi·√in에 대한 C = 2e-10이면 `"1 ksi in^(1/2)"`에서 `"2e-10 in"`입니다. `ksi√in`이나 `sqrt(in)` 같은 다른 꼴은 맞는 꼴을 알려 주며 거부합니다.

**다른 단위로 적은 값.** K와 재료 상수가 너무 동떨어졌거나 한 주기에 균열이 길이의 10분의 1 넘게 자라면, 실행이 `W-CRACK-GROWTH-SCALE`로 한 번 경고하고 그 값들을 댑니다. 수명은 바꾸지 않습니다. 값이 맞다면 물리 항목의 `accept`에 까닭을 적으십시오(`"accept": {"W-CRACK-GROWTH-SCALE": "문턱에 가까운 세라믹"}`). 그러면 `run --strict`도 받아들입니다. 경계값과 놓치는 실수는 [균열 진전](../galerkin/crack_growth.md#값이-다른-단위로-보일-때)에 있습니다.

**0보다 작은 하중.** 음의 하중 계수는 균열을 닫으므로 사이클에서 하중이 0보다 큰 부분만 셉니다. [−1, 1]의 수명은 [0, 1]과 같습니다. 문서의 하중 자체는 균열을 열어야 합니다. K_I ≤ 0이 나오면 실행을 멈추고, 하중의 방향을 바꾸고 부호는 이력에 주라고 알립니다.

**메시.** `mesh.element_size`는 문서의 균열 길이에서의 크기입니다. 더 긴 길이에서는 균열 길이와 앞면에서 가장 가까운 옆면까지의 거리 가운데 작은 쪽과의 비를 지킵니다. 모든 메시를 첫 풀이 전에 만들므로, 상자나 크기 한도가 받지 못하는 끝 길이는 바로 거부합니다. 관이 균열을 따라가므로 `integration_annulus_radii`는 여기서 거부합니다.

## 표면 균열

표면 균열은 깊이 a와, 표면을 따라 잰 길이의 절반 c가 서로 다른 속도로 자랍니다. 방법은 Newman과 Raju의 것입니다[1, 2]. 균열은 반타원으로 남고, 가장 깊은 점 A와 앞면이 표면과 만나는 점 B에서 Paris 법칙이 따로 성립합니다.

    da/dN = v (ΔK_A / ΔK_ref)^m,     dc/dN = v (β ΔK_B / ΔK_ref)^m

`final_crack_length`는 다다를 깊이이고 두께의 0.8까지입니다. c는 결과입니다. 모양은 dc/da = (β K_B / K_A)^m에만 달려 있고 v나 하중의 크기에는 좌우되지 않습니다.

**`surface_growth_ratio`가 β이고, 꼭 적어야 합니다.** 균열은 표면에서 K만으로 계산한 것보다 느리게 자랍니다. Newman과 Raju는 R ≤ 0이면 β = 0.9, R ≥ 0이면 0.9 + 0.2 R² − 0.1 R⁴을 씁니다[2]. R은 가장 작은 하중과 가장 큰 하중의 비입니다. 알루미늄 합금의 시험에 맞춘 수라서 모든 재료에 맞는 기본값은 없습니다. 1이면 보정하지 않습니다. 요약에는 1일 때의 수명도 있습니다.

**K_B는 외삽한 값입니다.** 자유 표면에서는 K의 값이 없습니다. 실행은 표면의 꼭짓점과 바로 옆 꼭짓점을 빼고, 나머지의 K_I을 (r² cos²φ + sin²φ)^(1/4), r = a/c로 나눈 뒤(φ는 매개변수 각, 표면에서 0) sin φ의 2차식을 맞춰 φ = 0에서 읽습니다. 이 꼴은 Newman–Raju 식의 꼴입니다. 그러므로 그 식과 맞는다는 것은 K가 식의 꼴과 크기를 따른다는 뜻일 뿐, 표면 K의 독립 증거가 아닙니다. 또 이 값은 꼭짓점 하나에 많이 기댑니다. 쓰는 꼭짓점 가운데 표면에 가장 가까운 곳의 K_I이 1 % 바뀌면 K_B는 h = a/10에서 약 3.4 %, a/14에서 1.8 % 바뀌고, m = 3이면 그곳의 진전 속도는 10 %와 5 % 바뀝니다. 로그와 요약은 그 실행에서의 이 값과, K_B를 5 % 낮추고 높인 수명을 함께 냅니다. 바꾼 K_B는 진전과 인성 판정 양쪽에 씁니다. 온 균열의 K_B는 두 끝의 평균입니다. 균열이 폭의 가운데에서 벗어났을 때처럼 두 끝이 5 %보다 많이 다르면 거부하고, 그보다 작으면 차이를 알립니다.

**경로를 구하는 방법.** 깊이 하나에서 다음 깊이까지 두 번 풉니다(Heun 방법). 폭보다 깊은 균열(a/c가 1보다 큼)은 처음에 깊이보다 표면을 따라 몇 배나 빨리 자랍니다. 그런 곳에서는 걸음을 줄여 c가 한 번에 약 e^0.5 = 1.65배까지만 바뀌게 하고, `crack_length_count`보다 많은 깊이를 풉니다. 처음 깊이는 c의 3배까지 받고 그보다 깊으면 거부합니다. 처음, 가운데, 마지막 깊이에서 c만 5 % 키운 풀이 셋을 더해 K가 c에 따라 어떻게 바뀌는지 잽니다. 이 K로 경로와 수명을 작은 걸음으로 다시 적분하며, 풀이는 늘지 않습니다. 기본인 깊이 6개면 첫 풀이 말고 13번을 풀므로 실행은 분 단위입니다. 스레드 하나, h = a/10에서 약 15분입니다. 깊고 좁은 균열은 두 배쯤까지 더 풉니다. 푼 깊이를 하나 걸러 뺐을 때(짝수 번째든 홀수 번째든) 수명이나 c가 1 %보다 많이 바뀌거나 수명이 끝나는 모양이 달라지면 `W-CRACK-LENGTHS`로 경고합니다. 그러면 `crack_length_count`를 늘리십시오.

표면 균열에서 받지 않는 것: `threshold_stress_intensity_range`(표면에서만 멈추고 깊이로는 자랄 수 있어 모양이 하중에 좌우됨), `walker_exponent`(β에 이미 하중비가 들어 있음), 사이클의 하중비가 서로 다른 이력. 인성은 K_A와 K_B 가운데 큰 쪽이 이르는 곳에서 진전을 끝내고, `ends_at`이 어느 점인지 말합니다. 균열이 표면을 따라 상자의 옆면에 닿으면 실행을 멈추고 그 깊이를 알립니다.

`fields.npz`에는 푼 깊이에서의 `table_crack_length`(a), `table_surface_half_length`(c), `table_deepest_`·`table_surface_opening_stress_intensity_factor`와, 경로를 따른 `life_crack_length`, `life_surface_half_length`, `life_load_repeats`가 더해집니다.

[1] J. C. Newman, Jr., I. S. Raju, *Analyses of Surface Cracks in Finite Plates Under Tension or Bending Loads*, NASA TP-1578 (1979), 부록 A. [NTRS 19800005257](https://ntrs.nasa.gov/citations/19800005257)
[2] J. C. Newman, Jr., I. S. Raju, *Prediction of Fatigue Crack-Growth Patterns and Lives in Three-Dimensional Cracked Bodies*, NASA TM-85787 (1984), 식 (3), (4), (7). [NTRS 19840014911](https://ntrs.nasa.gov/citations/19840014911)
[3] J. C. Newman, Jr., I. S. Raju, *Stress-Intensity Factor Equations for Cracks in Three-Dimensional Finite Bodies*, NASA TM-83200 (1981), 식 (2), (11), (13), (22)–(25). 검증에만 씁니다.

## 결과

요약의 `status`가 진전이 어떻게 끝났는지 말합니다.

| `status` | `repeats_to_end` |
|---|---|
| `final_length` | 끝 길이까지 이력이 되풀이된 수 |
| `fracture` | 가장 큰 K가 인성에 이르는 길이까지의 수 |
| `arrested` | 없음(`null`): `final_crack_length`에서 모든 사이클이 문턱 이하 |

`summary.json`의 `crack_growth`에는 이 값들, **앞면에서 가장 큰 K_I로 구한** 같은 수명, 가정, 앞면을 따른 가장 큰 차이, 표, `relative_change_without_every_other_length`가 있습니다. 마지막 값은 푼 길이를 하나 걸러 뺐을 때 수명이 바뀌는 정도입니다. 짝수 번째를 뺄 때와 홀수 번째를 뺄 때 가운데 큰 값입니다. 그때 수명이 끝나는 모양이 달라지면(이를테면 마지막 길이 대신 파괴) null입니다. 이 경우와 5 %를 넘을 때 실행이 `W-CRACK-LENGTHS`로 경고합니다. 표면 균열은 1 %입니다. 모양도 같은 몇 번의 풀이에서 구하고, 기본인 깊이 6개로 그만큼 맞기 때문입니다. 그러면 `crack_length_count`를 늘리십시오. 수를 그대로 두려면 물리 항목의 `accept`에 까닭을 적습니다. 메시에 대해서는 아무것도 말하지 않으므로, 메시는 `element_size`를 반으로 줄여 확인합니다.

`fields.npz`에는 `table_crack_length`, `table_mean_opening_stress_intensity_factor`, `table_largest_opening_stress_intensity_factor`, `life_crack_length`, `life_load_repeats`(되풀이 수에 따른 길이의 곡선)가 더해집니다. 나머지는 모두 문서의 균열 길이에서 구한 값이고 바뀌지 않습니다. Python에서는 `result.growth.life.crack_length_after(load_repeats=n)`이 n번 뒤의 길이를 줍니다.

## 검증

2026-12-23에 구현하기 전에 등록했습니다. 시험은 `tests/simcase/test_crack_life.py`, ν = 0.3, m = 3, Linux, Python 3.12입니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| L1 | 표와 길이마다 따로 돌린 문서, 수명과 시험이 직접 부른 `crack_growth_life` | 같음 | 같음 |
| L2 | 원형 균열, 반 폭 10의 상자에서 반지름 1에서 2, 길이 넷, h = a/5, 닫힌 식 | 6.1 % | −0.79 % |
| L3 | 폭 전체 균열, a/b 0.3–0.6, 길이 여섯, h = a/20, Tada 식의 적분 | 4.6 % | +1.56 % |
| L4 | L3을 길이 열하나로: 수명의 변화와 여섯일 때의 추정 | 추정 이하 | 0.63 %, 추정 2.2 % |
| L5 | 끝 길이, 파괴, 멈춤 | 맞고 엔진과 같음 | 충족 |
| L6 | 코드와 경로를 갖춘 거부, 상자를 벗어나는 길이는 첫 풀이 전에 | 모두 | 모두 |
| L7 | 길이 1e-9–1e3 m, MPa·√m, N/mm^1.5, psi·√in, ksi·√in로 쓴 상수 | 1e-9 | 충족 |
| L8 | [−1, 1]·[−3, 1]과 [0, 1], 균열을 닫는 하중 | 같음, 거부 | 충족 |

**길이가 너무 적은데 경고 없이 지나가는 일**(사후 확인, 2026-12-24, 메시가 아니라 닫힌 식의 K 사용). 독립 검토가 K(a)의 모양 넷에서 길이 수마다 수명 250개씩을 보았습니다. 짝수 번째와 홀수 번째를 각각 빼 보면, 길이가 6, 8, 10개일 때 2 % 넘게 틀린 수명은 하나도 그냥 지나가지 않았고, 4개일 때는 1,000개 가운데 7개가 지나갔습니다. 전처럼 한쪽만 빼 보면 6개에서 최대 27 %의 오차가 지나갔습니다.
표면 균열은 Newman과 Raju의 K로 깊이 4–8개인 무작위 모양 240개가 모두 1 % 안이었습니다. 깊이가 4개인 60개 가운데 8개에는 그래도 경고합니다.

**요소 크기의 규칙은 첫 실행 뒤에 고쳤습니다.** 등록한 규칙은 크기를 균열 길이에만 비례해 키웠습니다. 거친 띠(h = a/5)로 처음 돌리니 K의 오차가 a/b = 0.3에서 −2.5 %, 0.6에서 −7.5 %였습니다. 남은 폭은 줄어드는데 요소는 커졌기 때문입니다. 위의 규칙은 L3를 판정하기 전에 적어 두었습니다. 수명은 조금만 바뀝니다. h = a/5에서 9.7 %가 9.4 %로, a/10에서 4.3 %가 4.1 %로, a/20에서 1.62 %가 1.56 %로 됩니다. 수명의 대부분을 균열이 짧을 때 쓰기 때문입니다(독립 검토에서 잰 값).

**정확도는 메시가 정합니다.** K의 오차 x %는 수명에서 약 3x %가 됩니다. L3의 띠에서 수명은 h = a/5에서 9.4 %, a/10에서 4.1 %, a/20에서 1.6 % 길게 나옵니다.

일부러 넣은 다음 결함은 각각 시험 하나 이상을 실패시킵니다. 마지막 길이를 빠뜨림, K에 하중 계수를 두 번 곱함, 평균 대신 가장 큰 K를 씀, 표를 뒤집음, 앞면이나 다른 모드의 검사를 뺌, 닫힌 균열이나 표면 균열을 받음, 자유 표면 옆 꼭짓점을 남김, 요소 크기가 균열을 따라가지 않음, 메시를 필요할 때 만듦, `periodic`을 뒤집음.

### 표면 균열의 검증

2026-12-23에 구현하기 전에 등록했습니다. 시험은 `tests/simcase/test_surface_crack_life.py`, ν = 0.3, m = 3, β = 0.9입니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| S1 | K_B가 Newman–Raju 식의 꼴과 크기를 따르는가. a/c, a/t = 1, 0.2; 0.6, 0.4; 0.4, 0.6; h = a/10 | 5 % | +0.57, −2.08, −2.61 % |
| S2 | 같은 값을 h = a/14와 a/10에서 | 2 % | 0.72, 0.51, 0.65 % |
| S3 | 경로만, 식의 K를 넣고 a/t 0.2에서 0.8까지, a/c = 1과 0.4에서 시작, `solve_ivp`와 비교, 기본 깊이 6개 | c 0.5 %, 수명 1 % | 0.01 %, 0.04 % |
| S3 | 같음, 등록한 대로 Heun 방법만 | 같음 | **등록, 미충족**: c 1.0과 2.3 %, 수명 0.85와 2.0 % |
| S4 | 실행과 식의 경로, 처음에 a/c = 0.6, a/t 0.2에서 0.6까지, h = a/10 | c 5 %, 수명 16 % | +1.52 %, +1.58 % |
| S5 | 두껍고 넓은 판의 작은 반원, a/t 0.1에서 0.2까지 | a/c 0.95–1.05 | 0.996–1.000 |
| S6 | 표와 따로 돌린 문서 | 같음 | 같음 |
| S7 | 구간을 두 배로(깊이 3개와 5개), 3개일 때의 추정과 비교 | 추정 이하 | 수명 0.07 %, 추정 0.62 %; c 0.003 %, 추정 0.012 % |
| S8 | 거부, 1e-9–1e3 m의 경로 | 모두, 1e-9 | 충족 |
| S9 | 폭 전체 균열과 원형 균열이 전과 같음 | 같음 | 같음 |
| S10 | 식의 K를 넣고, K_B를 5 % 낮추고 높인 수명과 β = 1의 수명을 직접 적분과 비교 | 변화의 10 % | 4.0 % |
| S11 | 경로만, 처음 a/c = 1.7, 2.2, 2.8, m = 3, 3.5, 4, a/t 0.15와 0.3에서 0.8까지, β = 0.9와 1 | S3와 같음 | c 0.03 %, 수명 0.13 % |
| S12 | 표면이 인성에 먼저 닿을 때의 S10, a/c = 0.8, 1, 1.5 | 변화의 10 % | 4.0 % |
| S13 | 두 끝이 5 %보다 많이 다른 온 균열 | 거부 | 0.02와 3.8 %는 받고 알림, 7.3 %는 거부 |
| S14 | 실행과 식의 경로, 처음 a/c = 2.5, a/t 0.25에서 0.7까지, m = 4, h = c/9 | c 5 %, 수명 22 % | c +3.2 %, 수명 −0.7 % |

**등록한 뒤 고친 규칙이 둘 있습니다.** K_B의 처음 규칙(π/8까지 φ의 2차식)은 K를 하나도 구하기 전에 버렸습니다. 그 안에 꼭짓점이 너무 적고, 식 자체의 값도 최대 13 % 틀리기 때문입니다. 푼 K로 경로를 다시 적분하는 것은 Heun 방법만으로 S3의 문턱을 넘은 뒤, S4를 돌리기 전에 더했습니다.

**S11–S14는 독립 검토 뒤에 더했고**, 문턱은 고친 코드를 재기 전에 정했습니다. 그전에는 a/c = 2.5, m = 4인 균열의 수명을 최대 136 % 길게 냈고, K_B의 폭에는 바뀐 K_B가 다른 깊이에서 인성에 닿는다는 점이 빠져 있었습니다. K로 쓴 [3]의 식은 a/c 2까지의 것이므로, 그 위에서 S11은 적분만 확인합니다.

**K_B가 가장 약한 곳은 S4에서 보입니다.** 마지막 깊이 a/t = 0.6에서 식보다 4.3 % 큽니다. 그 앞의 다섯 깊이에서는 1.7 % 안입니다.

일부러 넣은 다음 결함은 각각 시험 하나 이상을 실패시킵니다. β를 빠뜨리거나 거듭제곱 밖에 둠, K_A와 K_B를 바꿈, c나 a/c를 고정함, 표면 바로 옆 꼭짓점을 씀, 하중비가 다른 이력이나 두께의 0.8을 넘는 깊이를 받음, K의 c 의존을 뺌, 폭의 크기가 틀리거나 인성이 빠짐, 표면의 인성을 무시함, 긴 걸음을 줄이지 않음, 온 균열의 한쪽 끝만 씀, 섞인 모드를 받아들임, 추정이 늘 0임.

## 한계

- **옆면이 자유로운 얇은 판에서는 2D 식보다 수명이 짧게 나옵니다.** 한 검토에서 15 % 짧았습니다. 두께 가운데의 K가 2D 식의 K보다 크기 때문입니다. Paris 상수는 대개 시편의 2D 식으로 구한 K로 재므로, 이 차이의 일부는 이미 상수에 들어 있습니다.
- 상자 안에서 평면을 지키고 모양도 지키는(곧은 앞면, 원, 반타원) 평면 균열 하나만 다룹니다. 표면 균열이 두께의 0.8을 지난 뒤의 진전은 없습니다. 등방 선형 탄성 재료 하나만 다룹니다.
- 과부하 지연, 짧은 균열, 환경의 영향이 없고, 하중 0에서 자르는 것 말고는 균열 닫힘이 없습니다.
- 독립 코드나 실험과 비교하지 않았습니다. Studio에는 없습니다. macOS와 Windows에서 돌리지 않았습니다.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_crack_life.py     # about 25 seconds
python -m pytest -q -s -m slow tests/simcase/test_crack_life.py        # about 4 minutes
python -m pytest -q -m "not slow" tests/simcase/test_surface_crack_life.py     # about 25 seconds
python -m pytest -q -s -m slow tests/simcase/test_surface_crack_life.py        # about an hour
```
