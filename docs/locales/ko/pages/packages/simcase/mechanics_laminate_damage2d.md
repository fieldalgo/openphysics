# 실험 단계: 부서질 때까지 당긴 적층판 (`mechanics.laminate_damage2d`)

[English](../../../../../packages/simcase/mechanics_laminate_damage2d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.laminate_damage2d`는 평평한 적층판의 한 변을 움직여 면내에서 당기거나 밀거나 전단합니다. 윤곽은 자유롭고 구멍이 있어도 됩니다.
결과로 최대 힘, 첫 손상, 그 뒤의 경로를 얻습니다. 계산은 [`galerkin.laminate_crack_band`](../galerkin/laminate_crack_band.md)가 하며, 균열이
주어진 파괴 에너지를 쓰도록 층이 서서히 무릅니다.

> **실험 단계입니다. 최대 힘으로 설계 허용값을 정하지 마십시오.** [90/0/±45]3s IM7/8552 시편의 시험과 비교하면 톱니 10개를 쓴 엔진은 2 mm 구멍에서 5~10 %, 6 mm
> 구멍에서 16~29 %, 10 mm 구멍에서 27~28 % 높았습니다. **톱니를 늘리면 더 커집니다. 2 mm 구멍에서 80개면 18 %, 끝내 약 20 %입니다.** 다른 적층의 시험과는 비교하지 않았습니다. 손상이 있는 결과는 언제나 힘 옆에 이 기록을
> 적습니다.

```json
{
  "openphysics": "0.3",
  "name": "Half of a cross-ply coupon with a hole, cooled and pulled: the first 60 steps",
  "geometry": {"version": 1, "components": {"coupon": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": 0, "xmax": 6, "ymin": -6, "ymax": 6},
    "background": {"material": "laminate"},
    "features": [{"name": "hole", "type": "circle", "cx": 0, "cy": 0, "r": 1, "material": null}]}}},
  "materials": {
    "carbon": {
      "orthotropic": {"youngs_modulus": ["171.42 GPa", "9.08 GPa"], "poisson_ratio": 0.32,
                      "shear_modulus": ["5.29 GPa", "5.29 GPa", "3 GPa"],
                      "linear_expansion_coefficient": ["-5.5 ppm/K", "25.8 ppm/K"]},
      "strength": {"longitudinal_tensile_strength": "2326.2 MPa", "longitudinal_compressive_strength": "1200.1 MPa",
                   "transverse_tensile_strength": "62.3 MPa", "transverse_compressive_strength": "199.8 MPa",
                   "in_plane_shear_strength": "92.3 MPa"},
      "fracture_energy": {"fiber_tension_fracture_energy": "81.5 kJ/m^2",
                          "fiber_compression_fracture_energy": "106.3 kJ/m^2",
                          "matrix_tension_fracture_energy": "277.4 N/m",
                          "matrix_compression_fracture_energy": "1309.2 N/m", "shear_fracture_energy": "787.9 N/m"},
      "source": "IM7/8552, NASA 20070035071; the matrix compression energy is an assumption"},
    "laminate": {"laminate": {"symmetry": "symmetric", "plies": [
      {"material": "carbon", "thickness": "0.131 mm", "rotation": "0 deg"},
      {"material": "carbon", "thickness": "0.131 mm", "rotation": "90 deg"}]}}},
  "physics": {"pull": {"type": "mechanics.laminate_damage2d", "material_axis": [0, 1],
    "failure": {"criterion": "hashin_rotem"}, "tooth_count": 10, "step_limit": 60,
    "symmetry": ["left"], "held": {"bottom": ["x", "y"]},
    "prescribed_displacement": {"top": ["0 mm", "0.01 mm"]}, "temperature_change": "-155 K"}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/laminate_damage_open_hole.json`이며, 빨리 끝나도록 60단계에서 멈춥니다. `step_limit`을 빼고 `"load_factor_window": 0.02`를 주면
3분 안에 최대 힘까지 갑니다. 다른 예제 `laminate_damage_strip.json`은 작은 띠를 3초에 가릅니다. OpenPhysics는 강도와 파괴 에너지를 제공하지
않으므로 쓰는 재료의 값을 주십시오.

```python
from simcase import Document, run
r = run(Document.load("laminate_damage_open_hole.json"))
r.force, r.grip_displacement          # N과 m, 단계마다 한 값
r.summary()["first_damage"]           # 힘, 위치, 층, 모드, 닿은 물림
r.solved                              # galerkin의 CrackBandFailure
```

## 키

| 키 | 뜻 |
|---|---|
| `geometry...background.material` | `materials`에 있는 [적층](mechanics_laminate.md#키)의 이름. 구멍은 material이 `null`인 피처이고, 두께는 층이 정하므로 `depth`는 `null` |
| `materials.<m>.fracture_energy` | 층 재료의 파괴 에너지 다섯. 모두 필요 |
| `material_axis` | `[x, y]`: 섬유각 0의 방향 |
| `failure.criterion` | `"hashin_rotem"` 또는 `"maximum_stress"`. 다른 기준에는 응력 하나가 이끄는 모드가 없음 |
| `tooth_count` | 필수, 10 이상이며 최대 힘을 구하려면 28 이상: 층이 몇 단계로 무르는지. 더 적으면 [힘이 너무 낮게 나옴](#톱니). 개수만큼 시간이 늘어나므로 기본값은 두지 않음 |
| `prescribed_displacement` | `{side: [x, y]}`: 움직이는 **한** 변과 하중 배수 1에서의 변위 |
| `held` | `{side: ["x"], ["y"] 또는 ["x", "y"]}`: 움직이지 않는 변 |
| `symmetry` | x나 y와 나란하고 부품이 대칭인 변 |
| `temperature_change` | 균일하며, 변이 움직이는 동안 고정. 경화 뒤 식었으면 음수. 이때 층 재료마다 `linear_expansion_coefficient`가 있어야 함 |
| `oversized_facets` | `"refuse"`(기본값) 또는 `"lower_strength"`: [크기 한계](#요소-크기)를 넘는 삼각형의 강도를 낮춤 |
| `load_factor_window`, `end_load_ratio`, `step_limit` | [엔진](../galerkin/laminate_crack_band.md#결과-읽기)과 같음. 기본값 0, 0.5, 10,000 |

**x와 y를 모두 고정하거나 움직인 변은 물림입니다.** 부품이 좁아지지 못하므로 첫 손상이 물림의 모서리에서 날 수 있습니다. 그런 경우
`first_damage.at_grip`에 나옵니다.

**힘**은 움직이는 변의 변위 방향 성분입니다. 고정한 온도가 만드는 힘이 들어 있으며, 그 힘만은 `force_of_the_temperature`에 따로 있습니다.
`symmetry`를 쓰면 모델에 있는 부분의 힘입니다.

굽힘은 막습니다. 그러면 재료와 각도가 같은 층은 변형률도 같으므로 하나로 풉니다. 요약에는 적은 대로의 층과 푼 층이 모두 있습니다.

풀기 전에 코드와 경로로 거절하는 것: 가운데에 대해 대칭이 아니어서 휘는 적층, −45° 없이 +45° 층만 있는 것처럼 스스로의 거울상이 아닌 적층에
준 `symmetry`, 둘 이상의 움직이는 변, 움직이는 변에 맞서 잡아 주는 변이 없는 부품,
움직이는 변에 닿아 있으면서 그 방향을 고정한 변, 빠진 강도나 에너지, 둘째 재료 영역, 견인력·압력·점 하중.

## 요소 크기

삼각형에 저장된 에너지가 균열이 소산할 수 있는 양보다 많으면 안 됩니다
([이유](../galerkin/laminate_crack_band.md#삼각형은-얼마나-작아야-하나)). 메시를 만든 뒤 더 큰 삼각형이 있으면 문서를 거절합니다. 메시지에는 가장 나쁜
삼각형과 그 층, 모드, 그리고 **모든 곳에 맞는 가장 큰 `mesh.element_size`**가 나옵니다. 실제로 메시를 만들어 확인한 크기이므로 문서에 그대로 넣으면
됩니다.

먼 곳의 삼각형만 크다면, 부서질 곳을 `mesh.controls`로 촘촘히 하고 `"oversized_facets"`에 `"lower_strength"`를 주십시오. 그러면 큰 삼각형에서는
손상이 너무 일찍 시작됩니다.

## 결과

`fields.npz`에는 단계마다 하중 배수, 움직이는 변의 `displacement`와 `force`, 외부 일, 변형·소산·방출 에너지가 있고, 삼각형과 푼 층마다 끝에서의
`fiber_damage`와 `matrix_damage`(0~1), 그리고 손상 사건의 목록(단계, 삼각형, 층, 모드 번호)이 있습니다. 요약에는 첫 손상, `largest_force`, 경로가 끝난
까닭, `parallel_cracks`, `size_ratio`가 있습니다. 힘이 최대값을 지나기 전에 경로가 끝났으면 이름이 `largest_force_so_far`입니다.

| 코드 | 언제 |
|---|---|
| `W-LAMINATE-DAMAGE-EXPERIMENTAL` | 손상이 있는 모든 실행: 시험과 비교한 기록 |
| `W-ULTIMATE-LOAD-MESH` | 손상이 있는 모든 실행: 더 작은 요소와 두 배의 톱니로 다시 확인 |
| `W-CRACK-MESH-LINES` | 층이 섬유를 따라 갈라짐. 메시가 섬유 방향을 따르지 않아 전단 균열이 에너지를 너무 많이 쓸 수 있음 |
| `W-CRACKS-SIDE-BY-SIDE` | 어느 층에서 나란한 균열이 1.5개를 넘음: 그 개수와 그 층이 소산 에너지에서 차지하는 비율. [뜻](#균열-하나보다-넓은-손상) |
| `W-STRENGTH-LOWERED` | `lower_strength`가 강도를 바꿈: 삼각형의 비율과 가장 낮은 강도 |
| `W-ULTIMATE-NOT-REACHED` | 최대 힘을 지나기 전에 경로가 끝남, 그 까닭 |
| `W-TOOTH-COUNT` | 톱니가 28개보다 적음: 시편의 최대 힘이 얼마나 낮게 나왔는지 |
| `W-WINDOW-ENERGY` | 구간이 0보다 큼: `dissipated_energy`에 많은 균열이 들어갈 수 있음 |
| `I-FIRST-DAMAGE-AT-HOLE` | 첫 손상이 구멍 가장자리에서 나며 그곳의 삼각형에 따라 달라짐: 메시 선의 길이, 원이면 반지름에 대한 비 |
| `W-LAMINATE-ENGINE` | 엔진의 모든 경고, 엔진의 말 그대로 |

`simcase run --strict`는 이 경고마다 종료 코드 3으로 멈추며, 결과는 저장됩니다. 받아들이려면 물리 항목에 코드와 까닭을 적으십시오:
`"accept": {"W-CRACK-MESH-LINES": "섬유 각도가 하나이고 그 방향으로 선을 그음"}`.

### 균열 하나보다 넓은 손상

요약의 `parallel_cracks`는 푼 층마다, 서로 맞닿은 손상 삼각형에서 균열 몇 개가 나란한지를 셉니다. 잃은 톱니가 뜻하는 균열 길이를, 손상 구역을
균열 방향으로 잰 길이로 나눈 값입니다. 삼각형 한 줄을 지나는 균열 하나면 1이고, 막 시작된 손상이면 1보다 작습니다.

섬유를 따라 미끄러지는 갈라짐은 곧은 선입니다. 섬유를 따르지 않는 메시에서는 삼각형 줄이 지그재그이고, 그 줄을 따라 미끄러지려면 섬유가 늘어나야
합니다. 기지가 갈라져도 섬유는 물러지지 않으므로 하중이 옆줄로 넘어가 그 줄도 갈라집니다. 줄마다 파괴 에너지를 온전히 쓰므로 **시편이 너무 오래
버티고 힘이 너무 높게 나올 수 있습니다**. 강도 차이를 키워도, 요소를 줄여도 나아지지 않았습니다.

얼마나 중요한지는 시편에 따라 다릅니다. 6 mm 구멍에서 강도가 높게 나오는 [주된 원인은 아닙니다](../galerkin/laminate_crack_band.md#구멍-뚫린-시편-시험과-비교).
±45° 층에서 이 현상을 줄여도 시편은 약해지지 않았습니다.

부서지기 전의 90° 층처럼 실제로 균열이 촘촘할 수도 있습니다. 이 값으로는 둘을 구별할 수 없습니다.

**적층의 섬유 각도가 하나면 섬유를 따라 선을 그으십시오.** 메시에 섬유 방향을 주는 키는 없지만, 메시 선은 기하의 `segment`를 모두 따라갑니다.
한쪽 변에서 다른 쪽 변까지 나란한 선분을 `mesh.element_size`보다 촘촘하게 그으십시오. 간격이 0.8배면 선 사이에 다른 절점이 없었고, 같으면
있었습니다. 섬유가 x 방향이고 `element_size`가 0.5 mm이면 다음과 같습니다.

```json
"features": [
  {"name": "fibre1", "type": "segment", "points": [[0, 0.4], [12, 0.4]]},
  {"name": "fibre2", "type": "segment", "points": [[0, 0.8], [12, 0.8]]}
]
```

이렇게 반대쪽 변까지 이어 갑니다. 0.5 mm 요소에서 얻은 값입니다(사후).

| 한 층짜리 띠 | 선 없음 | 0.4 mm 간격의 선 |
|---|---|---|
| 섬유 방향 순수 전단, 약한 줄: D를 G와 곧은 균열 넓이의 곱으로 나눈 값 | 11.8~12.0 | **1.000**(0.5 mm 간격이면 1.95) |
| 섬유와 30°로 당김: 나란한 균열 수, 강도 | 0.98, 83.0 MPa | 0.96, 83.5 MPa |
| 섬유와 15°로 당김: 나란한 균열 수, 강도 | 2.9, 316 MPa | **2.9**, 293 MPa |

- 한 방향 띠를 위한 방법이며, 전단과 15°, 30°, 90° 인장에서 써 보았습니다. 보장은 아닙니다. 15°에서는 손상이 여전히 균열 하나보다
  넓었습니다. 실행한 뒤 `parallel_cracks`를 확인하십시오.
- 직교 적층이나 [0/±45/90]처럼 섬유 각도가 여럿인 적층에는 쓸 수 없습니다. 메시 하나는 그 가운데 하나만 따를 수 있습니다.

## 검증

기준은 첫 실행 전에 등록했습니다. "registered, not met"은 측정해 적었으나 시험으로 강제하지 않는 기준입니다. 시험은
`tests/simcase/test_mechanics_laminate_damage2d.py`입니다.

| | 확인 | 기준 | 측정 |
|---|---|---|---|
| D1 | 두 예제를 시험 안에 직접 쓴 엔진 호출과 비교 | 비트까지 같음 | 같음 |
| D2 | 엔진이 알려 주는 크기 한계와 엔진이 거절하기 시작하는 크기 | 양쪽 1e-11 | 충족 |
| D3 | 균일하게 늘인 판의 힘, ν₁₂ = 0인 [0]과 [30/−30]s, 냉각 있음과 없음, Σ t Q̄ (ε − α ΔT)와 비교 | 1e-9 | 충족 |
| D4 | m와 Pa로 쓴 띠와 mm, MPa, kJ/m²로 쓴 띠 | 1e-9, 같은 사건 | 충족 |
| D5 | 하나로 푼 층과 따로 푼 층 | 1e-9, 같은 사건 | 충족 |
| D6 | 거절 | 32가지, 코드와 경로 | 충족 |
| D7 | 거절이 알려 준 `element_size`를 문서에 넣음 | 윤곽 셋에서 받아들임 | 충족 |
| D8 | 모든 경고와 문서가 모르는 종류의 경고 하나가 요약, 기록, 출력에 있음 | 있음 | 충족 |
| D9 | `symmetry`를 쓴 절반과 전체 시편: 첫 손상 때의 힘, 메시 다섯 | 2 % | **registered, not met: −7~+6 %** |
| D9 | `symmetry`를 쓴 절반과 전체 시편: 최대 힘 | 5 % | **registered, not met: 8.7 %**(2 × 2346 N과 5100 N) |
| D10 | 저장, 반복, 새 프로세스에서 반복 | 시간 말고는 같음 | 같음 |
| D11 | 약한 줄이 있는 띠, D를 G와 곧은 균열 넓이의 곱으로 나눈 값, 0.5와 0.25 mm: 기지 인장 | 보고만 함 | 1.100, 1.061 |
| D11 | 같은 띠, 섬유 인장 | 보고만 함 | 1.010, 1.006 |
| D11 | 같은 띠, 섬유 방향 순수 전단 | 보고만 함 | **11.8, 11.8** |
| D12 | 2 mm 구멍 시편을 문서로 계산, 구멍에서 0.4 mm, 시험 555.7 MPa와 비교 | 15 % | 등록한 톱니 10개로는 충족: 592.4 MPa, +6.6 %. **수렴한 값으로는 미충족(사후): 톱니 40개에서 645 MPa, +16.0 %, 80개에서 656 MPa, +18.1 %** |
| D12 | 같은 계산, 6 mm 구멍, 438.7 MPa | 15 % | **registered, not met: 510.1 MPa, +16.3 %**, 예측한 대로, 톱니 10개. 20개에서는 525.3 MPa, +19.7 %(사후) |
| D12 | 같은 계산, 10 mm 구멍, 373.7 MPa | 15 % | **registered, not met: 475.5 MPa, +27.2 %**, 예측한 대로, 톱니 10개 |
| W4 | 두 시편의 `parallel_cracks`: ±45° 층, 90° 층, 0° 층의 섬유 균열 | 보고만 함 | 2 mm: 8, 44, 2.2, 6 mm: 17, 73, 1.7 |
| W1 | D11의 띠 여섯에서 `parallel_cracks`와, D를 G와 곧은 균열 넓이의 곱으로 나눈 값 | 20 % | 충족: 기지 인장 −8 %와 −5 %, 섬유 인장 +1 %, 전단 −16 %와 −18 % |
| W2 | 띠 여섯에서 하중을 받는 쪽의 `W-CRACKS-SIDE-BY-SIDE` | 전단에서만 나옴 | 충족 |
| W3 | 만들어 넣은 줄의 `parallel_cracks`: 하나, 떨어진 둘, 맞닿은 둘, 반만 깨진 하나 | 1, 1, 2, 0.5와 1e-12 이내 | 충족 |

### 톱니

D12의 2 mm 시편을 톱니를 늘려 다시 계산한 최대 힘입니다(사후, `load_factor_window` 0.02).

| 톱니 | 2 | 3 | 4 | 5 | 7 | 10 | 14 | 20 | 28 | 40 | 80 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 80개와 비교 | −42 % | −37 % | −21 % | −15 % | −8.3 % | −9.7 % | −8.6 % | −5.5 % | −4.0 % | −1.8 % | 0 |
| 강도, MPa(시험 555.7) | 380 | 413 | 517 | 558 | 602 | 592 | 600 | 620 | 630 | 645 | 656 |

- 규칙은 계산 전에 정했습니다. 그보다 큰 개수가 모두 가장 큰 개수의 결과와 5 % 안에 드는 가장 작은 개수가 한계이며, **28개**가 나옵니다.
  10개보다 적으면 거절하고, 28개보다 적으면 `W-TOOTH-COUNT`로 경고합니다.
- 80개도 끝이 아닙니다. 20개부터는 오차가 대략 개수에 반비례해 줄어듭니다(80개의 값을 0.1 % 안에서 미리 맞혔습니다). 끝은 약 668 MPa,
  **시험보다 +20 %**입니다. 20개 이상에서 n개와 2n개로 계산하면 F(2n) + (F(2n) − F(n))이 추정값입니다.
- **여기서는 톱니가 적으면 힘이 낮게 나와 시험에 가까워 보입니다. 오차 하나가 다른 오차를 가린 것일 뿐 더 나은 결과가 아닙니다.**
- 6 mm 시편은 톱니 20개에서 10개일 때보다 3.0 % 더 견딥니다(2 mm는 4.7 %). 20개에서 6 mm의 강도는 2 mm의 0.85배로, 시험의 0.79배보다
  높습니다. 10 mm 시편의 20개 계산은 아직 진행 중입니다.
- 시편에 따라 다릅니다. 구멍 있는 직교 적층 예제는 하중이 떨어질 때까지 계산하면 톱니 10, 20, 40개에서 2346, 2281, 2240 N으로 경향이 없고,
  10개가 오히려 4.7 % 높습니다.
- 구간은 원인이 아닙니다. 0.02 대신 0.005를 쓰면 톱니 10, 20, 40개에서 힘이 +0.1, +0.8, −0.7 % 달라지고, 0.001이면 10개에서 +1.3 %
  달라집니다.

W1~W3은 D11을 안 뒤, `parallel_cracks`를 처음 계산하기 전에 등록했습니다. 전단에서 줄을 20 %와 50 % 약하게 해도 12.0과 9.7이었고, E₂의
19배인 E₁을 E₂와 같게 하면 7.0이었습니다. 섬유의 강성이 원인의 큰 부분입니다. 0.25 mm의 전단 띠는 약한 줄이 아니라 물림 옆에서
부서졌으며, 그 까닭은 [한계](#한계)에 있습니다.

D12가 어긋난 것은 엔진에서 오며, [그 원인은 밝히지 못했습니다](../galerkin/laminate_crack_band.md#구멍-뚫린-시편-시험과-비교).

D9가 어긋난 까닭은 대칭이 아니라 메시입니다. 같은 메시에서 강성과 온도의 힘은 2e-4 이내로 맞습니다. 첫 손상은 구멍 가장자리에 놓인 삼각형이
정합니다.

## 한계

- **큰 구멍에서는 최대 힘이 너무 높고, 메시를 바꾸면 몇 %씩 달라집니다**(D9). 메시를 둘 이상 써 보십시오.
- 굽힘과 층간 분리는 없고 작은 변위만 다룹니다. 닫힌 균열은 강성을 되찾지 않습니다.
- 메시는 섬유를 따르지 않으며, 따르게 하는 키도 없습니다. [섬유를 따라 갈라지는 균열이 에너지를 열두 배쯤 쓸 수 있습니다](#균열-하나보다-넓은-손상).
- **옆으로 움직이는 물림은 바로 옆 삼각형의 손상을 약 8 % 일찍 시작시킵니다.** 시험한 모든 크기(0.5, 0.25, 0.125 mm)에서 그렇습니다. 물림이
  요소의 면내 회전까지 잡기 때문이며, 원래는 잡지 말아야 합니다. 손상 전의 힘은 1.4 %, 0.7 %, 0.3 % 높았습니다. 그곳에서 시작했으면 첫 손상의
  `at_grip`에 나옵니다.
- 적층 하나와 움직이는 변 하나만 씁니다. 변에 견인력을 줄 수 없고 물림으로만 하중을 줍니다.
- 삼각형은 60,000개까지입니다. 손상 하나가 한 단계여서 삼각형 1,000개인 시편은 3분, 2,100개인 시편은 6분 걸렸습니다.
  11,600개인 10 mm 시편은 다른 계산과 함께 돌려 4시간 걸렸습니다.
- Studio 화면과 그림은 없습니다. 엔진의 [한계](../galerkin/laminate_crack_band.md#한계)도 그대로 적용됩니다.
