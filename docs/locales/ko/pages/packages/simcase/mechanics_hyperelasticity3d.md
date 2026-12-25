# 초탄성 3D 구성 요소의 대변형(`mechanics.hyperelasticity3d`)

[English](../../../../../packages/simcase/mechanics_hyperelasticity3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.hyperelasticity3d`는 선형 탄성으로는 다룰 수 없을 만큼 크게 변형하는 `3d` 구성 요소 하나의 정적 평형을
풉니다: 고무, 실리콘 포팅, 개스킷, 유연 기판. 재료는
[`galerkin.hyperelasticity3d.solve_neo_hookean_3d`](../galerkin/hyperelasticity3d.md)의 압축성 Neo-Hookean 법칙이며,
μ와 λ는 선형 탄성처럼 E와 ν에서 나옵니다. 선형 또는 10절점 사면체를 씁니다. `model` 키로 압축성 Mooney–Rivlin
또는 Ogden 법칙을 대신 고를 수 있습니다([모형](#모형)). 하중은 기준 형상의 사하중이고 하중
걸음으로 가합니다. 종류 이름은 `mechanics_nonlinear3d`이며 [`mechanics.plasticity3d`](mechanics_plasticity3d.md)와
형상, 지지, `prescribed_displacement`를 함께 씁니다. Studio의
[3D 모델](studio_3d.md#접촉-소성-대변형)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Rubber block stretched to 1.5 times its length",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "rubber", "thickness": 10, "material": "rubber"}]}]}}},
  "materials": {"rubber": {"youngs_modulus": "3 MPa", "poisson_ratio": 0.45}},
  "physics": {"stretch": {"type": "mechanics.hyperelasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "10 mm"}},
    "load_steps": 10, "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

`examples/simcase/hyperelastic_block_stretch.json`입니다.

```python
from simcase import Document, run
result = run(Document.load("hyperelastic_block_stretch.json"))
result.displacement, result.stress, result.volume_ratio      # 하중계수 1: m, Pa(Cauchy), 1
result.solid.first_piola_kirchhoff_stress                    # (T, 3, 3) Pa
result.strain_energy                                         # J
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | E > 0, −1 < ν < 0.5: μ = E/(2(1 + ν)), λ = Eν/((1 + ν)(1 − 2ν)) |
| `physics.<name>.supports`, `prescribed_displacement` | [`mechanics.plasticity3d`](mechanics_plasticity3d.md#지정-변위)와 같음; 변위는 하중계수 1일 때 값 |
| `physics.<name>.traction` | `{boundary: [x, y, z]}`: **공칭** 견인력, 기준 면적당 Pa, 몸체와 함께 돌지 않음 |
| `physics.<name>.body_force_density` | `[x, y, z]`, 기준 부피 m³당 N |
| `physics.<name>.load_steps` | 하중계수 1까지 같은 걸음 1–200개; (`load_factors`도 없이) 없으면 엔진 기본값 10 |
| `physics.<name>.load_factors` | `load_steps` 대신: 0보다 크게 시작해 늘어나며 1에서 끝나는 하중계수 1–200개 |
| `physics.<name>.element_order` | `1`(기본) 또는 `2` |
| `physics.<name>.model` | 없으면 Neo-Hookean 법칙; 있으면 `{"type": "neo_hookean" \| "mooney_rivlin" \| "ogden", ...}`([모형](#모형)) |
| `mesh.element_size` | 필수 |

이름으로 거부: `gauge_pressure`("a pressure follows the deforming face, which mechanics.hyperelasticity3d does not
model; give a nominal traction (Pa of reference area)"), `yield_stress`("… is elastic; plasticity is
mechanics.plasticity3d"), 물리 항목에 둔 E·ν, `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`
(`E-ABSOLUTE-AS-LOAD`), 모든 열 키. `load_steps`와 `load_factors`를 함께 주면 거부합니다(`load_factors`에서
`E-CONTRACT`). 0보다 크게 시작해 1까지 늘지 않는 하중계수는 `E-DOMAIN`입니다.

`simcase.hyperelasticity3d_supports`, `simcase.check_hyperelasticity3d`, `simcase.solve_hyperelasticity3d`는
`mechanics.plasticity3d`의 도우미와 같게 동작합니다.

## 모형

`model`은 구성 요소 전체에 법칙 하나를 고릅니다. 모든 법칙은 F = I에서 응력이 없고 재료의 E와 ν로 선형화되므로
E와 ν는 그대로 재료 키입니다. 모형의 수는 무차원이며 맨 숫자로 씁니다.

```json
"model": {"type": "mooney_rivlin", "c01_fraction": 0.3}
"model": {"type": "ogden", "terms": [{"weight": 1.0, "exponent": 1.3},
                                     {"weight": 0.0019, "exponent": 5.0},
                                     {"weight": -0.0159, "exponent": -2.0}]}
```

| `type` | 키 | 법칙([galerkin](../galerkin/hyperelasticity3d.md#mooneyrivlin과-ogden-모델)) |
|---|---|---|
| `neo_hookean` | 없음 | 기본 법칙; `model`을 주지 않은 것과 같음 |
| `mooney_rivlin` | `c01_fraction` r ∈ [0, 1], 필수 | `MooneyRivlin(c01_fraction=r)`: C10 = (1 − r) μ/2, C01 = r μ/2, λ' = λ − 4 C01; 모든 재료가 ν ≥ r/(1 + 2r)이어야 함 |
| `ogden` | `terms`: 객체 `{"weight": m_p, "exponent": a_p}` 1–6개, a_p ≠ 0, m_p a_p > 0 | 문서 순서대로 `Ogden(((m_p, a_p), ...))`: μ_p = 2 m_p μ / Σ m_q a_q |

`model`이 없으면 키가 생기기 전과 똑같이 `solve_neo_hookean_3d`를 부릅니다. `model`이 있으면(`neo_hookean` 포함
어떤 종류든) `model=None`, `MooneyRivlin`, `Ogden`으로 `solve_hyperelastic_3d`를 부릅니다. `neo_hookean`의 배열은 키가
없는 문서와 비트까지 같습니다. 요약은 문서가 `model`을 줄 때만 `model`을 적습니다.

메시 전에 거부: 모르는 `type`(`model.type`에서 `E-VALUE-FORM`); `c01_fraction` 없는 `mooney_rivlin`, `terms` 없는
`ogden`(`E-KEY-MISSING`); [0, 1] 밖의 `c01_fraction`(`E-DOMAIN`); ν가 r/(1 + 2r)보다 작은 재료(`model.c01_fraction`에서
`E-DOMAIN`, 재료 이름을 적음); 항 0개 또는 7개 이상(`model.terms`에서 `E-DOMAIN`); 지수가 0이거나 m_p a_p ≤ 0인
항(`model.terms[k]`에서 `E-DOMAIN`); 다른 종류의 키(`ogden`의 `c01_fraction`, `mooney_rivlin`의 `terms`,
`neo_hookean`의 둘 다: 그 키에서 `E-CONTRACT`). 풀이 중 `MooneyRivlin`을 적은 galerkin의 `ValueError`는
`model.c01_fraction`에서 `E-DOMAIN`입니다.

## 실행

풀이 전 검사는 `mechanics.plasticity3d`와 같습니다: 인수분해 크기 상한(1차 100,000·2차 76,000 변위 미지수), 지지와
지정 변위, 강체 운동 규칙, 하중 규칙, 이력 상한(하중계수 수 × (3 × 절점 + 1) ≤ 5 × 10⁷ 값). 그 뒤 영역별 E·ν,
정렬한 하중계수 1의 지정 변위, 태그별 견인력, 체적력, `load_steps`(개수 또는 하중계수)로 `solve_neo_hookean_3d`를
부릅니다. 문서 실행과 이 직접 호출은 바이트까지 같은 배열을 냅니다.

풀이의 거부: galerkin의 `HyperelasticConvergenceError` → `physics.<name>.load_steps`(문서가 `load_factors`를 주면
`.load_factors`)에서 `E-DOMAIN`, 마지막으로 수렴한 하중계수를 적음; `mechanics.plasticity3d`의 경로 안전장치(힘의
10⁻⁶보다 큰 자유 잔차로 수렴한 걸음)도 같은 코드와 경로; 유한하지 않은 결과 → `E-DOMAIN`; 그 밖의 `ValueError` →
`physics.<name>`에서 `E-CONTRACT`. galerkin이 거부하는 문서는 찾지 못했습니다: 영률의 100배인 사하중 견인력으로 두
걸음에 압축한 블록도 부피 비 0.36으로 수렴했습니다. 그래서 사상은 엔진을 그 오류를 내는 함수로 바꿔 확인합니다.

**`W-P1-LOCKING`.** `element_order: 1`에서는 풀이 뒤에 자기 응력으로 판단해, 선형 사면체가 지나치게 뻣뻣하면 `mesh.element_size` 경로에서 경고합니다.
적은 요소로 굽거나 ν가 0.5에 가까울 때입니다([추정과 한계](../galerkin/stress_recovery.md#문서에서)). 처음 모양의 메시에서 둘째 Piola–Kirchhoff
응력을 쓰므로 큰 회전이나 고른 늘림에서는 나지 않습니다. 10 % 넘게 뻣뻣한 무작위 막대와 블록 63개 가운데 60개를
알렸습니다. 놓친 셋(12~26 % 틀림)은 문턱 바로 밖이었습니다. 2 % 안으로 맞은 29개에는 경고가 없었습니다. 센 당김에 겹친 굽힘은
놓칠 수 있습니다([까닭](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)). `element_order: 2`를 쓰십시오. 차수 2는 판단하지 않습니다. 굽는 두께에 요소가 하나이고
ν가 0.45보다 크면 14 %까지 뻣뻣했습니다.

**`W-UNSTABLE-EQUILIBRIUM`**(경고, `physics.<name>`). 하중계수 1의 모양은 균형이지만 실제 물체는 거기에 머물지 않습니다. 좌굴 하중을 넘겨
누른 기둥이 곧은 채로 나오는 경우입니다. 실제로 갖는 모양의 변위, 응력, 반력은 크게 다를 수 있습니다. 배열은 전과 같은 엔진의 값입니다. 휠
쪽으로 작은 하중을 더하거나 더 작은 하중을 푸십시오([어떻게 보고, 무엇을 보지 못하는가](../galerkin/hyperelasticity3d.md#균형이-안정한가)).
요약의 `equilibrium_stability`는 `stable`(안정), `unstable`(불안정), 또는 `not checked`(보지 않음)입니다. 마지막이면
`equilibrium_stability_unknown`과 로그가 까닭을 말합니다. 분해의 메모리나 정확도가 모자라거나, 임계 하중과 반올림만큼 가까운 때입니다.

## 결과

`mechanics.hyperelasticity3d-result-v1`, 배치 `hyperelasticity3d-p1-node-tet-regions-v1`(또는
`hyperelasticity3d-p2-node-tet-regions-v1`: 절점 배열은 10절점 자유도 전부, `tetrahedra`는 (T, 10)).

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 수렴한 모든 하중계수, 반으로 나눈 걸음 포함 |
| `displacement` | (K, N, 3) | m | 수렴한 하중계수마다(시간 축 `load_factor`); 마지막 행이 하중계수 1 |
| `strain_energy` | (K,) | J | 수렴한 하중계수마다 |
| `deformation_gradient` | (T, 3, 3) | 1 | 하중계수 1의 F |
| `volume_ratio` | (T,) | 1 | J = det F |
| `stress` | (T, 3, 3) | Pa | Cauchy 응력 σ |
| `first_piola_kirchhoff_stress`, `second_piola_kirchhoff_stress` | (T, 3, 3) | Pa | P와 S |
| `von_mises_stress` | (T,) | Pa | Cauchy 응력의 |
| `strain_energy_density` | (T,) | J/m³ | 기준 부피당 |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N | 하중계수 1 |

사면체별 값은 galerkin의 값입니다: 선형 사면체에서는 상수, 10절점 사면체에서는 네 점의 기준 부피 평균(Cauchy 응력
평균도). 요약에는 `load_steps`, `load_factors`, `strain_energy`, `minimum_volume_ratio`, `maximum_volume_ratio`,
`equilibrium_stability`, 하중계수 1의 이름별 반력, `steps`(수렴한 하중계수마다 값, Newton 갱신 수, 변형 에너지)가 더해집니다.

예제: 꼭짓점 69개, 10절점 자유도 385개, 사면체 192개, 걸음마다 Newton 갱신 3–4번, 0.7 s(스레드 하나); 모든 곳에서
J = 1.0350(균질한 늘임), `right`의 반력 107.6 N, 변형 에너지 0.5916 J.

## 검증

기준은 구현 전에 등록했습니다(2026-12-19). `model`의 기준도 같은 날 그 구현 전에 등록했습니다. 시험:
`tests/simcase/test_mechanics_hyperelasticity3d.py`(57개, 스레드 하나로 약 21 s).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제(10절점)와 P1 변형을 시험이 직접 만든 인자로 부른 `solve_neo_hookean_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 같은 몸체를 mm와 m로 | 상대 ≤ 1e-10 | 충족 |
| H-A1 | 사하중 단축 견인력 4 × 10⁵ Pa(E = 1 MPa, ν = 0.3), P1·P2: 시험에 적은 P₁₁ = t, P₂₂ = P₃₃ = 0의 스칼라 근 찾기에서 나온 늘임; 변위, F, P, S, σ, J, 에너지 | ≤ 1e-10 | 충족 |
| H-A2 | 지정 변위로 1.5까지 늘임, P1·P2: 같은 장들과 `right`의 반력을 P₁₁ A₀와 비교 | ≤ 1e-10 | 충족 |
| H-A3 | 이축 늘임 1.3 × 1.3, 정수압 압축 0.8, P1·P2 | ≤ 1e-10 | 충족 |
| L2 | 두 재료 외팔보를 하중 척도 1e-4, 1e-3, 1e-2에서 `mechanics.elasticity3d` 문서와 비교: d = ‖u − u_lin‖/‖u_lin‖ | d(1e-4) ≤ 1e-3; 이웃 비 [8, 12.5] 안 | d = 2.57e-4, 2.57e-3, 2.57e-2; 비 10.00, 10.02 |
| — | 이름·값 거부(풀이 전), 엔진 오류 사상 | 코드와 경로 | 충족 |
| H-I1 | 예제의 `mooney_rivlin`(r = 0.3)·`ogden`(위 항) 변형, P1·P2를 시험이 부른 `solve_hyperelastic_3d`와 비교; 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| H-I0 | `"model": {"type": "neo_hookean"}`과 `model` 없음 | 모든 배열 비트 동일 | 동일 |
| H-A1 | H-A1–H-A3의 균질 상태 네 개를 `mooney_rivlin` r = 0.3으로, P1·P2, 시험에 적은 주신장 법칙 P_i = 2 C10 λ_i + 2 C01 λ_i (I1 − λ_i²) − 2 (C10 + 2 C01)/λ_i + λ' ln J/λ_i와 비교; 반력도 | ≤ 1e-10 | 8.3e-14 |
| H-A2 | 같은 것을 `ogden`으로, P_i = Σ μ_p λ_i^(a_p − 1) − M/λ_i + λ ln J/λ_i와 비교 | ≤ 1e-10 | 3.4e-13 |
| H-L1 | `mooney_rivlin` r = 0, Ogden 항 하나 (1, 2)를 `model` 없음과 비교(변위) | ≤ 1e-12; ≤ 1e-9 | 0(동일); 1.7e-16 |
| — | `model` 없는 문서: 실행 26개의 모든 배열과 요약을 키 이전 코드와 비교 | SHA-256 같음 | 26/26, Haswell·SkylakeX OpenBLAS 커널에서도 |
| — | `simcase fix`가 `"c01_fraction": "0.3"`을 `0.3`으로 고침(고친 문서 실행은 비트 동일); `simcase explain`이 `c01_fraction`과 항마다 `weight`·`exponent`를 나열(`model.type`은 아님: explain은 양 입력만 나열했음; 2026-12-20부터 열거형 입력도 나열해 `model.type`도 나옴) | | 충족 |

## 한계

- 구성 요소 전체에 법칙 하나; 재료·영역별 법칙은 없습니다(엔진이 모형 하나를 받음).

- 엔진의 한계가 그대로 적용됩니다([Neo-Hookean](../galerkin/hyperelasticity3d.md#한계)): 사하중만(따라가는 압력 없음,
  그래서 `gauge_pressure` 없음), 접촉 없음, 극한점을 지나는 경로 추적 없음, ν가 0.5에 가까울 때 선형 사면체의 체적
  잠김(`element_order: 2` 권장), Newton 갱신마다 희소 LU 한 번.
- 검사는 균질 닫힌 해와 `mechanics.elasticity3d`와의 미소 변형 연결을 씁니다. 고르지 않은 장의 수렴은 엔진의
  것입니다(제조해, H2).
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다: I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(H5).
