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

길이 하나로 균열을 나타낼 수 있는 것은 앞면의 모양이 그대로일 때뿐입니다. 두 가지를 받습니다.

| 균열 | 길이 | 가정 |
|---|---|---|
| `"through"`, 폭 전체 | `length` | 앞면이 곧게 남음 |
| `semi_axes`가 같고 상자 안에 묻힌 `"elliptical"`(대칭면으로 절반이나 1/4도 가능) | 반지름 | 원이 원으로 남음 |

**가정은 길이마다 검사합니다.** 앞면을 따른 K_I의 차이가 평균의 5 %를 넘거나(m = 3이면 진전 속도로 약 15 %), 균열을 제 평면에서 벗어나게 하는 K_II나 K_III가 5 %를 넘으면 실행을 멈춥니다. 가장 큰 차이는 늘 로그와 요약에 적습니다. K가 없는 끝(자유 표면, 하중을 받는 면)과 그 옆 꼭짓점은 평균과 검사에서 뺍니다.

**표면 균열과 타원은 거부합니다.** 깊이 방향과 표면 방향으로 다른 속도로 자라므로 길이가 둘 필요합니다. `results.crack_growth` 없이 돌리면 그런 앞면의 K는 지금도 나옵니다. 고른 크기마다 돌리십시오.

## 키

| 키 | 뜻 |
|---|---|
| `results.crack_growth.final_crack_length` | 필수: 다다를 길이나 반지름. 문서의 균열보다 커야 함 |
| `results.crack_growth.crack_length_count` | 푸는 길이의 수, 3–50, 고른 비로 나눔(기본 6) |
| `results.crack_growth.load_factor` | 필수: 문서 하중의 배수로 순서대로 적은 이력. 예: `[0, 1]` |
| `results.crack_growth.periodic` | 필수: 이력이 되풀이되면 `true`, 한 번이면 `false` |
| `materials.<m>.reference_growth_rate`, `reference_stress_intensity_range`, `paris_exponent` | da/dN = v (ΔK/ΔK_ref)^m의 v(한 사이클), ΔK_ref, m |
| `materials.<m>.threshold_stress_intensity_range` | 선택: 이 값 이하의 사이클은 균열을 키우지 않음 |
| `materials.<m>.fracture_toughness` | 선택: 가장 큰 K가 이 값에 이르면 진전이 끝남 |
| `materials.<m>.walker_exponent` | 선택: (0, 1]의 γ, 하중비의 영향 |

**단위.** K는 `N/m^(3/2)`, `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)`, `ksi in^(1/2)`로 씁니다. 공개된 계수 C는 그 단위로 ΔK_ref = 1일 때의 v로 적습니다. 사이클당 인치와 ksi·√in에 대한 C = 2e-10이면 `"1 ksi in^(1/2)"`에서 `"2e-10 in"`입니다. `ksi√in`이나 `sqrt(in)` 같은 다른 꼴은 맞는 꼴을 알려 주며 거부합니다.

**0보다 작은 하중.** 음의 하중 계수는 균열을 닫으므로 사이클에서 하중이 0보다 큰 부분만 셉니다. [−1, 1]의 수명은 [0, 1]과 같습니다. 문서의 하중 자체는 균열을 열어야 합니다. K_I ≤ 0이 나오면 실행을 멈추고, 하중의 방향을 바꾸고 부호는 이력에 주라고 알립니다.

**메시.** `mesh.element_size`는 문서의 균열 길이에서의 크기입니다. 더 긴 길이에서는 균열 길이와 앞면에서 가장 가까운 옆면까지의 거리 가운데 작은 쪽과의 비를 지킵니다. 모든 메시를 첫 풀이 전에 만들므로, 상자나 크기 한도가 받지 못하는 끝 길이는 바로 거부합니다. 관이 균열을 따라가므로 `integration_annulus_radii`는 여기서 거부합니다.

## 결과

요약의 `status`가 진전이 어떻게 끝났는지 말합니다.

| `status` | `repeats_to_end` |
|---|---|
| `final_length` | 끝 길이까지 이력이 되풀이된 수 |
| `fracture` | 가장 큰 K가 인성에 이르는 길이까지의 수 |
| `arrested` | 없음(`null`): `final_crack_length`에서 모든 사이클이 문턱 이하 |

`summary.json`의 `crack_growth`에는 이 값들, **앞면에서 가장 큰 K_I로 구한** 같은 수명, 가정, 앞면을 따른 가장 큰 차이, 표, `relative_change_without_every_other_length`가 있습니다. 마지막 값은 푼 길이를 하나 걸러 뺐을 때 수명이 바뀌는 정도입니다. 너무 크면 `crack_length_count`를 늘리십시오. 메시에 대해서는 아무것도 말하지 않으므로, 메시는 `element_size`를 반으로 줄여 확인합니다.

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

**요소 크기의 규칙은 첫 실행 뒤에 고쳤습니다.** 등록한 규칙은 크기를 균열 길이에만 비례해 키웠습니다. 거친 띠(h = a/5)로 처음 돌리니 K의 오차가 a/b = 0.3에서 −2.5 %, 0.6에서 −7.5 %였습니다. 남은 폭은 줄어드는데 요소는 커졌기 때문입니다. 위의 규칙은 L3를 판정하기 전에 적어 두었습니다.

**정확도는 메시가 정합니다.** K의 오차 x %는 수명에서 약 3x %가 됩니다. L3의 띠에서 수명은 h = a/5에서 9.4 %, a/10에서 4.1 %, a/20에서 1.6 % 길게 나옵니다.

일부러 넣은 다음 결함은 각각 시험 하나 이상을 실패시킵니다. 마지막 길이를 빠뜨림, K에 하중 계수를 두 번 곱함, 평균 대신 가장 큰 K를 씀, 표를 뒤집음, 앞면이나 다른 모드의 검사를 뺌, 닫힌 균열이나 표면 균열을 받음, 자유 표면 옆 꼭짓점을 남김, 요소 크기가 균열을 따라가지 않음, 메시를 필요할 때 만듦, `periodic`을 뒤집음.

## 한계

- 평면과 모양을 지키는 평면 균열 하나, 상자, 등방 선형 탄성 재료 하나만 다룹니다.
- 과부하 지연, 짧은 균열, 환경의 영향이 없고, 하중 0에서 자르는 것 말고는 균열 닫힘이 없습니다.
- 독립 코드나 실험과 비교하지 않았습니다. Studio에는 없습니다. macOS와 Windows에서 돌리지 않았습니다.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_crack_life.py     # about 35 seconds
python -m pytest -q -s -m slow tests/simcase/test_crack_life.py        # about 4 minutes
```
