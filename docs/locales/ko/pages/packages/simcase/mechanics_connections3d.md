# 3D 구성 요소의 볼트, 이음, 링크, 스프링

[English](../../../../../packages/simcase/mechanics_connections3d.md) | **한국어**

[문서 홈](../../index.md)

물리 항목의 세 키로 부품을 잡아 두는 방식을 모델링합니다.

- **`bolts`**는 볼트를 정한 힘으로 조이고 잠근 뒤, 하중을 받을 때 볼트 힘이 얼마나 바뀌는지 알려 줍니다.
- **`joints`**는 맞닿은 두 부품 사이의 힘을 알려 주고, 벌어질 곳이 있으면 경고합니다.
- **`connections`**는 강체 또는 분배 **링크**로 한 점을 면에 잇고, 그 점에 힘, **스프링**, **점 질량**을 둡니다. 모터, 고무 받침,
  밧줄이 그런 예입니다.

| | `bolts`, `joints` | `connections` |
|---|---|---|
| [`mechanics.elasticity3d`](mechanics_elasticity3d.md) | 받음 | 힘과 모멘트가 있는 링크, 스프링 |
| [`mechanics.modes3d`](mechanics_modes3d.md) | 거부: 예하중이 이 진동수를 바꾸지 않음 | 링크, 스프링, 점 질량 |

볼트와 연결은 [`galerkin.structural_connections3d`](../galerkin/structural_connections3d.md)로 풉니다.

> **접촉이 없습니다.** 맞닿은 영역은 붙어 있고, 실제 부품이 벌어질 곳에서도 붙은 채로 있습니다. 볼트가 조이는 면마다
> `joints` 항목을 두세요. 그러면 그 면의 어느 한 점이라도 인장이 될 때 경고(`W-JOINT-OPENS`)가 납니다. 경고가 난 결과의
> 볼트 힘은 쓸 수 없습니다.

## 볼트 이음

[`bolted_plates.json`](../../../../../../examples/simcase/bolted_plates.json)은 12 mm 강판 두 장을 볼트 하나로 25 kN에 조이고,
돌출부에 건 밧줄을 500 N으로 당깁니다. 물리 항목은 이렇습니다.

```json
"load": {
  "type": "mechanics.elasticity3d",
  "supports": {"nut.bottom": "fixed"},
  "bolts": {"m10": {"between": ["shank_low", "shank_high"], "axial_force": "25 kN"}},
  "joints": {"flange": {"between": ["lower", "upper"]}},
  "connections": {"links": {"rope": {
    "type": "distributing", "boundaries": ["lug.x1"], "position": ["30 mm", "0 mm", "20 mm"],
    "force": ["0 N", "0 N", "500 N"]}}}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/bolted_plates.json"))
summary = result.summary()
summary["bolts"]["m10"]["axial_force"]        # {"value": 25044.26..., "unit": "N"}
summary["joints"]["flange"]["opens"]          # False
```

같은 문서에서 밧줄의 힘만 바꾼 결과입니다.

| 밧줄 | 볼트 힘 | 두 판 사이의 힘 | 그 면의 최대 법선 응력 | 경고 |
|---:|---:|---:|---:|---|
| 0 N | 25,000 N | −25,000 N | −12.2 MPa | 없음 |
| 500 N | 25,044 N | −24,544 N | −7.5 MPa | 없음 |
| 2,000 N | 25,177 N | −23,177 N | **+62.0 MPa** | `W-JOINT-OPENS`, 면적의 10 % |

2,000 N에서 두 판은 모두 합쳐 23 kN으로 눌려 있지만 한쪽 가장자리는 들립니다. 합력만 보면 알 수 없습니다.

### 볼트 그리기

- **몸통을 두 영역으로 나눕니다.** 두 영역은 한 평면에서 만나야 합니다. 여기서는 `shank_low`와 `shank_high`입니다. 볼트는 그
  평면에서 조입니다. 굵기가 고른 몸통이면 평면의 높이는 상관없습니다.
- **몸통 둘레에 틈을 둡니다.** 볼트보다 조금 넓은 구멍을 `"material": null`인 요소로 몸통보다 먼저 그립니다. 그 평면에서 두
  쪽에 모두 붙은 영역이 있으면 두 쪽을 묶어 버리므로 거부합니다.
- 머리, 너트, 와셔는 판에 닿아 있고 판에 붙은 것으로 풉니다.
- 부품마다 영역을 따로 둡니다. 상자나 원기둥 요소를 쓰거나 재료 이름을 둘로 나누세요. 같은 재료의 층은 한 영역이 됩니다.

## 키

### `bolts`

| 키 | 뜻 |
|---|---|
| `bolts.<b>.between` | 몸통의 두 영역. 둘이 맞닿은 면 전체가 예하중 단면 |
| `bolts.<b>.axial_force` | 볼트를 조이는 인장력, 음수 불가(N) |
| `bolts.<b>.adjustment` | `axial_force` 대신: 앞선 실행에서 얻은, 볼트를 짧게 한 길이(m) |

`axial_force`가 있으면 두 번 풉니다. **먼저** 하중 없이 그런 볼트를 모두 함께 조입니다. **그다음** 그때 든 조임량으로 볼트를
잠그고 하중을 줍니다. 장과 요약은 둘째 풀이의 것이고, 첫째는 `result.tightened`입니다. 하중이 없으면 한 번만 풉니다.
`adjustment`로 준 볼트는 두 풀이에서 모두 잠겨 있습니다.

선형 문제라서 볼트를 조이는 순서는 답을 바꾸지 않습니다. 순서를 적는 키(`order`, `tightening_sequence`)는 이 이유를 말하며
거부합니다.

### `joints`

`joints.<j>.between`은 평면에서 맞닿은 두 영역입니다. 이음은 해를 한 비트도 바꾸지 않습니다. 볼트가 없어도 쓸 수 있고, 볼트와
연결이 모두 없는 문서에서는 직교이방성 재료에도 쓸 수 있습니다. 볼트가 있고 이음이 없는 문서에는 `I-JOINT-UNCHECKED` 알림이 붙습니다.

### `connections`

| 키 | 뜻 |
|---|---|
| `links.<l>.type` | `"rigid"`: 면이 점과 함께 강체로 움직임. `"distributing"`: 면은 자유롭게 변형하고 점이 면의 평균 운동을 따름 |
| `links.<l>.boundaries` | 바깥 면들. 지지에 쓰는 이름과 같음 |
| `links.<l>.position` | 점 `[x, y, z]`. 부품 밖에 있어도 됨 |
| `links.<l>.force`, `.moment` | 점에 주는 `[x, y, z]`, N과 N m(`mechanics.elasticity3d`) |
| `links.<l>.held` | 강체 링크에서 0으로 붙드는 점의 성분: `ux`, `uy`, `uz`, `rx`, `ry`, `rz` 가운데 |
| `springs.<s>.between` | 링크 둘, 또는 링크와 `"ground"` |
| `springs.<s>.translational_spring_stiffness`, `.rotational_spring_stiffness` | `[x, y, z]`, N/m와 1 rad당 N m. 0이면 그 방향은 자유 |
| `springs.<s>.position` | 스프링이 있는 곳. 기본값은 두 점의 가운데, `ground`에 이은 스프링이면 링크의 점 |
| `point_masses.<l>.mass`, `.rotational_inertia` | 링크 `<l>`의 점에 둔 강체(`mechanics.modes3d`): kg, 그리고 점에 대한 관성 텐서 `{"unit": "kg m^2", "values": [[…], […], […]]}`. 점은 질량 중심에 둠 |

붙든 점과 `ground`에 이은 스프링은 지지로 칩니다. 이런 것이 있는 문서는 `supports`를 비워 두어도 되고(`{}`),
`mechanics.modes3d`에서는 없어도 됩니다.

**어느 링크를 쓸까요?** 강체 링크는 붙인 곳을 단단하게 만들고 분배 링크는 그러지 않습니다. 튼튼한 플랜지에는 강체 링크를,
무르거나 모르는 부품이 넘겨주는 하중에는 분배 링크를 쓰세요. 정의는 [galerkin 문서](../galerkin/structural_connections3d.md#모델)에 있습니다.

## 받침 위의 모터

[`motor_bracket_modes.json`](../../../../../../examples/simcase/motor_bracket_modes.json)은 0.8 kg 모터를 단 받침의 진동수를 모터의
메시 없이 구합니다.

```json
"vibration": {
  "type": "mechanics.modes3d", "supports": {"foot.z0": "fixed"}, "mode_count": 4,
  "connections": {
    "links": {"motor": {"type": "rigid", "boundaries": ["pad.x1"], "position": ["30 mm", "20 mm", "30 mm"]}},
    "springs": {"stay": {"between": ["motor", "ground"], "position": ["60 mm", "20 mm", "30 mm"],
                         "translational_spring_stiffness": ["0 N/mm", "200 N/mm", "0 N/mm"]}},
    "point_masses": {"motor": {"mass": "0.8 kg", "rotational_inertia": {"unit": "kg m^2",
                               "values": [[0.0002, 0, 0], [0, 0.0003, 0], [0, 0, 0.0003]]}}}}
}
```

5 mm 요소에서 593.8, 1097, 3173, 3989 Hz가 나옵니다.

## 결과

`fields.npz`에 배열 `bond_force`가 하나 더 들어갑니다. 링크와 볼트 단면이 절점마다 주는 힘입니다. 볼트가 있으면 단면의 절점이
양쪽에 하나씩 두 번 저장되고, 가르지 않은 메시는 `result.bonded_mesh`입니다. `mechanics.elasticity3d`의 요약에는 다음이 더해집니다.

| 요약 키 | 뜻 |
|---|---|
| `bolts.<b>.tightened_axial_force` | 하중을 주기 전의 볼트 힘. 문서가 `adjustment`를 주면 null |
| `bolts.<b>.adjustment` | 볼트를 짧게 한 길이(양수) |
| `bolts.<b>.axial_force`, `.axial_force_change` | 하중을 받을 때의 볼트 힘(인장이 양수)과 그 변화 |
| `joints.<j>.normal_force` | 두 영역 사이의 법선 방향 힘. 서로 누르면 음수 |
| `joints.<j>.maximum_normal_stress` | 양쪽 사면체의 법선 응력 가운데 최댓값 |
| `joints.<j>.tensile_area_fraction`, `.opens` | 어느 한쪽이라도 인장인 면적의 비율. 조금이라도 있으면 `opens`가 참 |
| `connections.links.<l>` | `displacement`, `rotation`, 링크가 면에 전하는 `force`와 `moment`, 붙든 성분의 `reaction_force`와 `reaction_moment`. 모멘트는 점에 대한 값 |
| `connections.springs.<s>` | `between`의 첫 점에 작용하는 `force`와 `moment`. 모멘트는 스프링의 위치에 대한 값 |

`joints.<j>.normal_force`는 이음 가장자리의 절점에 법선 방향 지지, 링크, 셋째 영역이 작용하면 null입니다. 그 힘을 양쪽에 나누는
규칙이 없기 때문입니다. 이때도 응력과 경고는 나옵니다. `force_imbalance`는 링크의 힘과 `ground`에 이은 스프링의 힘도 셉니다.

`mechanics.modes3d`의 요약에는 링크, 스프링, 질량이 적힙니다. `mass_total`은 메시만의 질량입니다.

## 거부

아래는 모두 풀이 전에 키의 경로와 함께 거부합니다.

| 거부하는 것 | 코드 |
|---|---|
| 모르는 영역, 면, 링크 | `E-SELECTION-UNKNOWN` |
| 같은 영역 둘, 맞닿지 않거나 한 평면에서 만나지 않는 영역, 같은 두 영역 사이의 볼트나 이음 둘 | `E-CONTRACT` |
| 단면에서 볼트의 두 쪽에 모두 붙은 셋째 영역 | `E-CONTRACT` |
| `axial_force`와 `adjustment`를 둘 다 주거나 둘 다 안 줌 | `E-CONTRACT` |
| 음수 `axial_force`나 강성, 강체가 가질 수 없는 관성 | `E-DOMAIN` |
| 단면의 양쪽을 볼트 방향으로 붙드는 지지 | `E-CONTRACT` |
| 지지, 다른 강체 링크, 볼트 단면과 절점을 나누는 강체 링크 | `E-CONTRACT` |
| 분배 링크의 `held`, 붙든 성분에 준 하중 | `E-CONTRACT` |
| 자유롭게 움직이는 것(자유로운 운동의 수를 알림). 볼트를 조이는 동안에는 볼트만 붙들고 있는 부품이 볼트를 따라 미끄러질 수 있음 | `supports`에서 `E-CONTRACT` |
| 볼트나 연결이 있는 문서의 직교이방성 재료 | `E-CONTRACT` |
| 세 키 가운데 하나라도 있는 문서의 육면체 요소(`mesh.element_type`) | `E-CONTRACT` |
| 변위 미지수 100,000개 초과, 면 절점이 1,000개를 넘는 분배 링크의 스프링 | `E-MESH-COUNT` |

`simcase.check_elasticity3d`와 `check_modes3d`도 같은 것을 살핍니다. 다만 연결이 있을 때와 조이는 동안의 자유로운 운동은 실행할
때만 셉니다.

## 볼트 이음은 얼마나 정확한가

**메시.** 선형 사면체는 굽힘에서 너무 단단합니다. 그래서 판이 너무 단단하게 나오고 볼트가 하중을 너무 적게 나눕니다. 아래의 공개된
이음에서 같은 메시의 10절점 사면체와 견준 값입니다.

| 요소 크기 | 사면체 | 조인 부품의 강성, 선형 | 10절점 | 선형이 더 단단한 정도 | 조임량이 작은 정도 |
|---:|---:|---:|---:|---:|---:|
| 8 mm | 5,071 | 3.00e7 | 1.93e7 | +55 % | −8.7 % |
| 6 mm | 7,268 | 2.82e7 | 1.90e7 | +48 % | −8.1 % |
| 5 mm | 9,787 | 2.50e7 | 1.84e7 | +35 % | −6.9 % |
| 4 mm | 16,440 | 2.35e7 | 1.83e7 | +28 % | −5.9 % |
| 3 mm | 35,067 | 2.19e7 | 재지 않음 | | |
| 2.5 mm | 57,007 | 2.08e7 | 재지 않음 | | |

강성의 단위는 lbf/in이고, 메시에 그려진 몸통이 늘어난 만큼을 뺐습니다. 10절점 값은 공개된 1.829e7에 다가갑니다. 볼트 힘은
`axial_force`로 정하므로 메시의 영향을 받지 않습니다. 조임량과, 하중 가운데 볼트로 가는 몫은 영향을 받습니다. 4 mm에서 그 몫
k_b/(k_b + k_m)은 0.27이 아니라 0.22로 나옵니다. 더 바뀌지 않을 때까지 메시를 세분하거나, 10절점 사면체로
`galerkin.structural_connections3d`를 쓰세요.

**모델.** 메시보다 볼트의 나사 쪽 끝을 어떻게 그리는지가 더 중요합니다. 너트나 맞물린 나사를 그리지 않고 몸통 끝을
구멍 바닥에 붙이면 공개된 이음의 강성이 절반이 되었습니다(아래 V1). 하중이 몸통만 한 작은 원판을 거쳐 주철로 들어가기 때문입니다.

## 검증

기준은 코드보다 먼저 등록했습니다. 시험은 `tests/simcase/test_mechanics_connections3d.py`와
`tests/simcase/test_mechanics_connections3d_published.py`에 있습니다.

| | 확인 | 문턱 | 결과 |
|---|---|---|---|
| C1 | 볼트 문서를 `simcase.run`, 명령줄, `solve_elasticity3d`로, 모든 연결이 있는 문서를 `mechanics.modes3d`로 풀어 엔진 직접 호출과 비교 | 모든 배열이 비트까지 같음 | 충족 |
| C2 | 이 키가 없는 문서 7개의 모든 배열, 바꾸기 전과 뒤 | 비트까지 같음 | 충족 |
| C3 | 조인 힘, 하중 없이 잠근 상태 | 1e-9 | 충족 |
| C4 | 견인력, 체적력, 링크 둘, 스프링 둘이 있을 때의 힘과 모멘트 평형 | 1e-8 | 충족 |
| C5 | 나란한 스프링으로 본 볼트와 부재, ν = 0: 조임량, 하중을 받을 때의 볼트 힘과 이음의 힘 | 1e-9 | 충족 |
| C6 | 끝 질량과 `ground` 스프링이 있는 봉의 축방향 진동수, 메시 셋, 닫힌 식 | 차수 1.8 이상, 마지막 오차 2e-3 이하 | 차수 2.22와 1.95, 마지막 1.2e-5 |
| C7 | 위의 모든 거부 | 코드와 경로 | 충족 |
| C8 | 이음의 힘을 부품의 평형과, 또 galerkin의 접합 쌍과 비교. 인장이 있을 때와 없을 때의 경고 | 1e-8, 정확히 | 충족 |
| C9 | 밀리미터와 미터로 쓴 같은 문서 | 1e-9 | 충족 |

**V1, 공개된 이음.** [샌디아 보고서 SAND2008-0371](https://www.osti.gov/servlets/purl/929124) 부록 C(Shigley 교재 예제 8-5): 5/8 in-11
볼트가 1/16 in 와셔와 5/8 in 강철 덮개를 주철에 14,400 lbf로 조입니다. 보고서의 손계산은 볼트 강성 6.78e6 lbf/in, 조인 부품의
강성 1.741e7(압력 원뿔) 또는 1.829e7 lbf/in(유한요소에 맞춘 값)입니다. 여기서 나오는 조임량은 2.951e-3 in입니다.

- **등록, 미충족.** 몸통 끝을 주철에 낸 깊이 5/16 in 구멍의 바닥에 붙이고 6, 4, 3 mm에서 쟀습니다. 조임량이 23.1, 23.5, 26.4 % 크고(문턱
  10 %), 메시마다 변화가 커지며(줄어야 함), 조인 부품은 가까운 공개 값보다 45, 46, 49 % 무릅니다(문턱 25 %).
- **원인.** 붙인 끝은 몸통만 한 원판을 당기는데, 원뿔 식은 하중이 볼트 지름의 1.5배 넓이로 들어간다고 봅니다.
- **그 결과 뒤에** 잰 것으로 등록하지 않은 배치: 두께 5/16 in 바닥 아래에 지름 1.5배의 단단한 너트를 둔 관통 볼트로, 식이 말하는 배치입니다.
  6, 4, 3, 2.5 mm에서 조임량이 4.9, 5.8, 4.4, 3.9 % 작고, 조인 부품은 가까운 공개 값보다 15, 20, 13, 11 % 단단합니다. 둘 다 같은
  문턱 안이며, 시험은 이 배치에서 이 문턱을 봅니다.

C6은 메시가 정확히 반으로 나뉘는 돌출 경로를 씁니다. meshloom의 불규칙한 메시에서는 요소 크기를 반으로 줄여도 사면체가 8배가 아니라
약 6배가 되며, 같은 문제의 차수는 1.42와 1.60, 마지막 오차는 4.5e-6입니다.

## 한계

- 접촉, 벌어짐, 마찰, 나사산이 없습니다. 응력 강화가 없어서 예하중은 강성도 진동수도 바꾸지 않습니다.
- 볼트의 조임량은 그대로입니다. 풀림, 크리프, 열로 바뀌는 예하중은 다루지 않습니다.
- 선형 사면체만 씁니다.
- 스프링은 x, y, z 방향으로만 작용합니다. 링크의 점을 정한 만큼 움직일 수는 없습니다.
- Studio의 3D 모델은 `bolts`나 `connections`가 있는 문서를 실행하지 않습니다.
