# 하중 경로를 따른 3D 구성 요소의 J2 소성(`mechanics.plasticity3d`)

[English](../../../../../packages/simcase/mechanics_plasticity3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.plasticity3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나를 하중계수 경로를 따라 풉니다. 항복을 넘는 부하,
제하, 반대 방향 부하를 거쳐 끝에서의 영구 변형, 잔류 응력, 소성 변형률을 냅니다. 재료는 미소 변형 등방 탄성에
von Mises(J2) 항복 함수와 선형 등방·이동 경화를 더한 것입니다. `model`로 [Chaboche나 Drucker–Prager 소성](#다른-재료-모형-model)을 고르고,
`load_cases`로 [하중마다 다른 경로](#하중마다-다른-경로-load_cases)를 줄 수 있습니다. 풀이는
[`galerkin.plasticity3d.solve_j2_plasticity_3d`](../galerkin/plasticity3d.md)이며 선형 또는 10절점 사면체를 씁니다.
종류 이름은 `mechanics_nonlinear3d`입니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
[`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 같습니다. Studio의
[3D 모델](studio_3d.md#접촉-소성-대변형)은 이 종류의 J2 모델을 하중 경로 하나로 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Steel bar pulled past yield, unloaded and reversed",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "steel", "thickness": 10, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                          "isotropic_hardening_modulus": "10 GPa", "kinematic_hardening_modulus": "5 GPa"}},
  "physics": {"cycle": {"type": "mechanics.plasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "0.2 mm"}},
    "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.5, 0, -0.5, -1, 0]}}},
  "mesh": {"element_size": "5 mm"}
}
```

`examples/simcase/plasticity_bar_cycle.json`입니다. 봉 끝을 항복 변형률의 네 배까지 당겼다가 놓고, 음의 네 배까지
민 뒤 다시 놓습니다.

```python
from simcase import Document, run
result = run(Document.load("plasticity_bar_cycle.json"))
result.displacement, result.stress, result.plastic_strain    # 경로 끝: m, Pa, 1
result.solid.equivalent_plastic_strain_history                # (K, T): 수렴한 모든 하중계수
result.summary()["steps"]                                     # 하중계수마다 Newton 갱신 수, 이름별 반력
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `materials.<m>.yield_stress` | 필수, > 0: 초기 단축 항복 응력 σ_y |
| `materials.<m>.isotropic_hardening_modulus` | ≥ 0, 없으면 0: 등가 소성 변형률에 대한 항복 응력의 기울기 |
| `materials.<m>.kinematic_hardening_modulus` | ≥ 0, 없으면 0: 배응력의 Prager 계수 |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`, `mechanics.elasticity3d`의 규칙 |
| `physics.<name>.prescribed_displacement` | `{boundary: {"x"?: L, "y"?: L, "z"?: L}}`: 경계 면의 모든 절점(`element_order` 2이면 10절점 자유도 모두)에서 적은 성분의 하중계수 1일 때 변위 |
| `physics.<name>.traction`, `gauge_pressure`, `body_force_density` | `mechanics.elasticity3d`와 같음(게이지 압력은 x, y, z에 수직인 평면 면에서만) |
| `physics.<name>.model` | 없으면 J2. [다른 재료 모형](#다른-재료-모형-model) |
| `physics.<name>.load_cases` | [하중마다 다른 경로](#하중마다-다른-경로-load_cases) |
| `physics.<name>.load_factors` | `load_cases`가 없으면 필수: 응력 없는 상태 뒤의 경로, 유한한 수 1–200개(다른 `model`은 2000개까지); 줄거나 부호가 바뀔 수 있음. 짧은 목록(`[0.5, 1]`) 또는 꼬리표 배열(`{"values": [...]}`) |
| `physics.<name>.element_order` | `1`(기본) 또는 `2`(같은 메시의 10절점 사면체). [`mechanics.finite_strain_plasticity3d`](mechanics_finite_plasticity3d.md)는 대신 2가 기본입니다: 큰 변형에서 선형 사면체는 체적 보존 소성 흐름에서 잠깁니다(그 엔진은 두꺼운 구에서 압력 오차 20 %~232 %를 측정). 이 형식은 추가될 때부터의 기본값 1을 유지합니다 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: `element_order` 1에서 [잠기는 선형 사면체](../galerkin/plastic_locking.md#문서에서)의 경고를 인정함. `"W-LOAD-STEPS"`는 [너무 적은 하중 계수](../galerkin/plastic_steps.md#문서에서)의 경고를 인정함 |
| `mesh.element_size` | 필수 |

모든 하중과 지정 변위에 하중계수를 곱합니다. 지지는 0으로 남습니다. `supports`와 `prescribed_displacement` 중
하나는 있어야 합니다(`physics.<name>.supports`에서 `E-KEY-MISSING`). 경화 계수가 없는 재료는 0을 쓰고, 요약의
`hardening_taken_as_zero`에 적습니다. 둘 다 0이면 완전 소성입니다.

이름으로 거부: 물리 항목에 둔 E, ν, 항복 응력, 경화 계수("… takes it from materials.<m>"), `curved_faces`(직선 변
메시에서 풂), `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`), 모든 열 키
("… has no heat; it is isothermal"). `yield_stress`, `isotropic_hardening_modulus`, `kinematic_hardening_modulus`는
이 형식과 `mechanics.finite_strain_plasticity3d`만 읽습니다.

## 다른 재료 모형 (`model`)

`model`은 몸체 전체에 하나입니다. `youngs_modulus`와 `poisson_ratio` 말고 어떤 재료 키를 읽을지를 정합니다.

| `model.type` | 필수 | 없으면 0 | galerkin의 풀이 |
|---|---|---|---|
| `j2`(기본) | `yield_stress` | `isotropic_hardening_modulus`, `kinematic_hardening_modulus` | [`solve_j2_plasticity_3d`](../galerkin/plasticity3d.md) |
| `chaboche`: 반복 하중을 받는 금속 | `yield_stress`, `back_stresses` | `isotropic_saturation_stress`, `isotropic_saturation_rate` | [`solve_chaboche_plasticity_3d`](../galerkin/chaboche_plasticity3d.md) |
| `drucker_prager`: 흙, 암석, 콘크리트 | `friction_angle`, `dilation_angle`, `cohesion` | `cohesion_hardening_modulus` | [`solve_drucker_prager_3d`](../galerkin/drucker_prager3d.md) |

```json
"materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
  "back_stresses": [{"modulus": "60 GPa", "recovery": 400}, {"modulus": "20 GPa", "recovery": 60}],
  "isotropic_saturation_stress": "-40 MPa", "isotropic_saturation_rate": 20}},
"physics": {"cycle": {"type": "mechanics.plasticity3d", "model": {"type": "chaboche"}, "...": "..."}}
```

- **Chaboche.** `back_stresses`에 Armstrong–Frederick 배응력을 8개까지 적습니다. `modulus` C와 `recovery` γ는 0 이상이고, γ = 0이면
  선형 경화입니다. 빈 목록은 이동 경화가 없는 재료입니다. 몸체의 모든 재료가 같은 개수를 주어야 합니다. 계수가 0인 배응력은 효과 없이 개수만 맞춥니다.
  `isotropic_saturation_stress` Q(음수이면 반복 연화)와 `isotropic_saturation_rate` b는 함께 주거나 둘 다 뺍니다. σ_y + Q > 0과
  |Q| b < 3G가 필요합니다.
- **Drucker–Prager.** 각도는 `deg`나 `rad`로 적습니다. 0 < `friction_angle` < 90°, 0 ≤ `dilation_angle` ≤ `friction_angle`입니다.
  `model.cone`은 원뿔이 맞추는 Mohr–Coulomb 상태로 `compression`(기본, 삼축 압축), `tension`(삼축 인장), `plane_strain` 가운데
  하나입니다. 점착력이 경화하려면 팽창각이 0보다 커야 합니다. 응력은 인장이 양이므로 구속 `gauge_pressure`는 음의 응력을 냅니다.

다른 모형의 키는 메시를 만들기 전에 어느 모형의 키인지 적어 거부합니다: "materials.steel.yield_stress: yield_stress belongs to the
j2 and chaboche models of mechanics.plasticity3d; the drucker_prager model does not read it". `{"type": "j2"}`의 결과는 `model`이 없을
때와 바이트까지 같습니다.

## 하중마다 다른 경로 (`load_cases`)

`load_factors`로는 모든 하중이 함께 커지고 줄어듭니다. `load_cases`는 하중이나 하중 묶음마다 제 계수를 줍니다. 예를 들어 압력은 그대로
두고 변위만 되풀이할 수 있습니다.

```json
"physics": {"triaxial": {"type": "mechanics.plasticity3d", "model": {"type": "drucker_prager"},
  "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
  "load_cases": {
    "confinement": {"gauge_pressure": {"right": "100 kPa", "top": "100 kPa"}, "load_factors": {"values": [1, 1, 1, 1]}},
    "compression": {"prescribed_displacement": {"z1": {"z": "-1.5 mm"}}, "load_factors": {"values": [0, 0.3, 0.6, 1]}}}}}
```

- 묶음은 `prescribed_displacement`, `traction`, `gauge_pressure`, `body_force_density` 가운데 하나 이상과 `load_factors`(필수)를 가집니다.
  계수의 개수(1–2000)는 모든 묶음에서 같고, 묶음은 16개까지입니다.
- k번째 걸음에는 묶음마다 k번째 계수 × 하중을 더해 겁니다. 첫 걸음은 하중 없는 상태에서 곧게 갑니다.
- 묶음 밖에는 `supports`만 둡니다. 어느 묶음이든 지정한 변위 성분은 모든 걸음에서 잡히고, 값은 묶음의 합입니다.
- 두 묶음이 같은 경계에 건 하중은 더합니다. 이름이 다른 두 경계가 같은 면에 하중을 걸거나, 만나는 절점의 같은 변위 성분을 지정하면
  묶음이 달라도 거부합니다.
- 묶음이 하나이면 같은 하중을 `load_factors`로 준 것과 비트까지 같습니다.

`load_cases`는 모든 모형에서 됩니다. 거부에는 묶음 이름이 들어갑니다: `physics.<name>.load_cases.<case>.<key>…`.

## 지정 변위

`prescribed_displacement`는 3D 문서에 처음 생긴 키입니다. 이름마다 적은 성분을 주어진 값 × 하중계수로 잡습니다. 두
이름이 잡는 (절점, 성분)은 값이 같으면 한 번만 씁니다. 예를 들어 서로 다른 성분을 잡는 roller 면과 지정 변위 면이
모서리에서 만나는 경우입니다. 값이 다르면 뒤 이름을 `E-CONTRACT`로 거부합니다: "physics.cycle.prescribed_displacement.top:
sets the x displacement of a node that 'right' holds at 0.0002 m to 0.0001 m; the two names must agree where they
meet". 한 경계를 `supports`와 `prescribed_displacement`에 함께 적으면 거부합니다("give that boundary one entry").
`mechanics.elasticity3d`의 강체 운동 규칙은 두 키가 잡는 성분을 모두 세고, 이름이 잡은 성분에 하중이 걸리면 거기처럼
거부합니다.

`simcase.plasticity3d_supports(doc, mesh)`는 이름마다 잡는 성분을(지지 먼저) 주고,
`simcase.check_plasticity3d(doc, mesh)`는 풀지 않고 `run`이 풀이 전에 거부하는 대로 거부합니다.
`simcase.solve_plasticity3d(doc, mesh)`는 `build_thermal3d_mesh`의 메시나 그 `mesh3d_from_arrays` 읽어 들인 메시에서
풀어, 메시 시간 없이 `run`의 결과를 비트 그대로 돌려줍니다.

## 실행

실행기는 메시를 한 번 만들고, 풀이 전에 크기 상한(`E-MESH-COUNT`; Newton 갱신마다 접선 행렬을 인수분해하므로
`mechanics3d`의 인수분해 상한, 1차 100,000·2차 76,000 변위 미지수), 지지와 지정 변위, 강체 운동 규칙, 하중 규칙,
이력 상한(하중계수 수 × (6 × 절점 + 사면체) ≤ 5 × 10⁷ 값; 반으로 나눈 증분은 행을 더함)을 적용합니다. 그 뒤
영역별 E, ν, σ_y, 두 경화 계수(없으면 0), 정렬한 하중계수 1의 지정 변위, 태그별 견인력, 체적력, 하중계수로
`solve_j2_plasticity_3d`를 부릅니다. 문서 실행과 이 직접 호출은 바이트까지 같은 배열을 냅니다.

풀이의 거부:
- galerkin의 `PlasticityConvergenceError` → `physics.<name>.load_factors`에서 `E-DOMAIN`, 마지막으로 수렴한
  하중계수를 적음;
- **경로 안전장치.** galerkin은 자기 규칙으로 걸음을 받아들입니다. 완전 소성체의 한계 하중을 넘으면 반복값이 한없이
  커지면서도 그 규칙을 통과할 수 있습니다. 한계 하중의 1.2배를 받은 봉이 자유 잔차 2.1 × 10³ N, 변위 6 × 10⁸ m로
  돌아왔습니다. 그래서 실행은 수렴한 걸음마다 마지막 자유 잔차가 그때까지의 힘 척도(가장 큰 가한 하중과 반력)의
  10⁻⁶ 이하인지 봅니다. 그 경우는 `physics.<name>.load_factors`에서 `E-DOMAIN`으로 거부합니다: "the plastic solve does
  not converge past load factor 0.5 (at load factor 1 the free residual is 2.14e+03 N, 0.186 of the forces); …"
  (OpenBLAS SkylakeX 커널; Haswell 커널에서는 galerkin이 한 번 더 반으로 나눈 뒤라 0.75, 2.04e+03 N, 0.178).
  시험에서 받아들인 실행은 많아야 1.5 × 10⁻¹²입니다(이 검사는 엔진의 답을 본 뒤, 등록 뒤에 더했습니다);
- 유한하지 않은 결과 → `E-DOMAIN`; 그 밖의 `ValueError` → `physics.<name>`에서 `E-CONTRACT`.

## 결과

`mechanics.plasticity3d-result-v1`, 배치 `plasticity3d-p1-node-tet-regions-v1`(2차이면
`plasticity3d-p2-node-tet-regions-v1`, 절점 배열은 10절점 자유도 전부, `tetrahedra`는 (T, 10)).

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 수렴한 모든 하중계수, 반으로 나눈 증분 포함 |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | 수렴한 하중계수마다(시간 축 `load_factor`); 마지막 행이 끝 |
| `equivalent_plastic_strain` | (K, T) | 1 | 누적값, 수렴한 하중계수마다 |
| `strain`, `stress`, `plastic_strain`, `back_stress` | (T, 3, 3) | 1, Pa, 1, Pa | 경로 끝 |
| `von_mises_stress` | (T,) | Pa | 끝 |
| `residual_force` | (N, 3) | N | 끝 |
| `applied_force` | (N, 3) | N | 하중계수 1일 때 하중 |
| `prescribed_node_ids`, `prescribed_components` | | | 잡힌 (절점, 성분) 쌍 |

다른 모형이나 `load_cases`를 쓴 문서의 형식은 `mechanics.plasticity3d-models-result-v1`이고, 배치 이름에 둘을 적습니다(예:
`plasticity3d-drucker-prager-load-cases-p1-node-tet-regions-v1`). 위의 배열은 이렇게 바뀝니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `back_stress`(`chaboche`) | (T, M, 3, 3) | Pa | 배응력 하나하나; 합이 항복면의 중심 |
| `cohesion`, `apex_points`(`drucker_prager`, `back_stress` 대신) | (T,) | Pa, | 끝의 점착력과, 마지막 반환이 꼭짓점으로 간 적분점 수 |
| `load_step`(`load_cases`) | (K,) | | 1–K, `load_factor` 대신 이력의 시간 축 |
| `load_factor`(`load_cases`) | (K, C) | 1 | 수렴한 걸음마다 묶음별 계수 |
| `applied_force`(`load_cases`) | (C, N, 3) | N | 계수 1일 때 묶음별 하중 |

요약에는 `model`이, 묶음이 있으면 `load_case_names`와 `load_cases`가 더해집니다. 이때 `load_factors`와 걸음마다의 `load_factor`는
묶음별입니다.

사면체별 값은 galerkin의 값입니다: 선형 사면체에서는 상수, 10절점 사면체에서는 네 점의 평균. 요약에는
`load_factors`, `maximum_equivalent_plastic_strain`, `yielded_tetrahedra`, 끝의 `reaction_force_by_support`(지지와
지정 변위 이름; 이름이 절점을 나누면 `mechanics.thermoelastic3d`처럼 일관 경계 견인력으로 나눔), `steps`(수렴한
하중계수마다 값, Newton 갱신 수, 가장 큰 등가 소성 변형률, 이름별 반력)가 더해집니다. 고정한 볼트 구멍의 반력은 볼트의 힘이 아닙니다. [받침을 잡는 볼트의 힘](mechanics_connections3d.md#받침을-잡는-볼트의-힘)을 보십시오.

예제: 절점 129개, 사면체 384개, 하중계수마다 Newton 갱신 한두 번, 0.15 s(스레드 하나). `right`의 반력은 첫
하중계수에서 25.0 kN(정확히 σ_y A)이고 모든 사면체가 항복하며, 끝의 등가 소성 변형률은 0.01152입니다.

## 검증

기준은 구현 전에 등록했습니다(2026-12-19). 시험: `tests/simcase/test_mechanics_plasticity3d.py`(41개, 스레드 하나로
약 7 s).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제(P1, 10절점)를 시험이 직접 만든 인자로 부른 `solve_j2_plasticity_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 같은 몸체를 mm와 m로 | 상대 ≤ 1e-10 | 충족 |
| P-A1 | 단축 순환 0 → 4 ε_y → 0 → −4 ε_y → 0(16단계), 복합 경화, P1·P2, 시험에 적은 스칼라 이중선형 반환 사상과 비교(모든 하중계수의 응력, 소성 변형률, 배응력, 등가 소성 변형률, `right`의 반력) | ≤ 1e-10 | 충족 |
| P-A2 | 이축 변형률 경로(x : y = 1 : −0.5)로 3 ε_y까지 갔다가 복귀, 완전 소성, 시험에 적은 3D 반경 반환(σ_zz = 0을 근 찾기로)과 비교 | ≤ 1e-10 | 충족 |
| P-A3 | 정수압 변형률 4 ε_y | 소성 변형률 ≤ 변형률의 1e-14, 응력 3Kε가 1e-10 안 | 충족 |
| P-A4 | 1.5 σ_y까지 힘 제어 후 0으로, 등방 경화: 끝 변위와 영구 변형 | ≤ 1e-10 | 충족 |
| L1 | 항복 아래에서 두 재료 외팔보를 `mechanics.elasticity3d` 문서(P1)와 선형 10절점 풀이(P2)와 비교 | ≤ 1e-8 | 충족 |
| — | 이름·값 거부, 풀이 전(엔진을 불리면 실패하는 함수로 바꿈) | 코드와 경로 | 충족 |

균질 상태는 어느 메시에서나 정확하므로 이 검사에는 세분화 연구가 필요 없습니다. 고르지 않은 장은 엔진 자신의
수렴 연구(Hill 두꺼운 구, 곡면 10절점 면)가 기준입니다.

### 재료 모형과 하중 묶음

기준은 구현 전에 등록했습니다(2026-12-23). 시험: `tests/simcase/test_mechanics_plastic_models.py`(60개, 스레드 하나로 약 30 s).
OpenBLAS의 SkylakeX, Haswell, Prescott 커널에서 돌렸습니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| D1, D10 | 세 모형, P1과 10절점, `load_factors`와 `load_cases`를 시험이 직접 만든 인자로 부른 엔진과 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열이 비트까지 같음 | 같음 |
| D2 | `model` 없는 J2 문서를 이 키가 생기기 전 코드와(문서 일곱, 거부 여섯), `{"type": "j2"}`를 `model` 없는 문서와 비교 | 배열, 요약, 보고가 바이트까지 같음 | 같음. `load_factors`가 없는 문서는 같은 오류로 거부하되, 빈 경계의 알림 둘이 앞에 붙음 |
| D3 | 묶음 하나를 같은 하중의 `load_factors`와 비교 | 모든 배열이 비트까지 같음 | 같음 |
| D4, D11 | 거부 25가지(다른 모형의 키 포함) | 메시 전에 코드와 경로 | 충족 |
| D5 | 다른 단위: 미터, Pa, 라디안 | 상대 ≤ 1e-12 | 충족 |
| D6 | 변형률을 되풀이한 Chaboche의 안정 진폭을 σ_y + Σ C/γ tanh(γ Δε_p/2)와 비교 | ≤ 1e-2, 증분을 줄이면 감소 | 사분 주기에 계수 20개로 4.5e-3이며 여기서 판정. 5개의 2.1e-2와 10개의 1.04e-2는 기준을 넘음 |
| D6 | 흙의 단축 압축을 2 c cos φ/(1 − sin φ)와 비교 | ≤ 1e-6 | 충족 |
| D8 | 저장한 파일. `simcase run`이 저장한 것도 포함 | 배열과 모양이 같음 | 충족 |
| D9 | `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases` | 각각 60 s 미만 | 1.2, 0.1, 2.7 s(스레드 하나) |

`plasticity_load_cases`의 최대 등가 소성 변형률은 붙잡은 면의 모서리에 있어 메시에 따라 커집니다. 5, 4, 3.3 mm 요소에서 0.0039, 0.0045, 0.0050입니다.
변위는 달라지지 않습니다.

삼축 예제는 구속 압력에 맞는 Mohr–Coulomb 강도에 1e-6 안에서 이릅니다(시험함).

## 한계

- Studio에는 `model`과 `load_cases`의 입력 칸이 없습니다. 둘 중 하나가 든 문서는 트리에 보이기는 하지만 거기서 실행할 때 이름으로 거부합니다. `simcase.run`이나
  `simcase run`을 쓰십시오.
- **래칫에는 하중 계수가 많이 필요합니다.** Chaboche 모형의 후방 Euler 갱신은 증분에 1차 오차가 있고, 이 오차가 주기마다 쌓입니다.
  `plasticity_chaboche_cycle`의 강철을 340과 −220 MPa 사이에서 네 주기 되풀이했을 때의 소성 변형률:

  | 반주기의 계수 | 경로 | 소성 변형률 | 512개와의 차이 | 시간, 절점 28개 |
  |---|---|---|---|---|
  | 1 | 8 | 2.060e-3 | +22 % | 0.2 s |
  | 16 | 128 | 1.814e-3 | +7 % | 0.7 s |
  | 64 | 512 | 1.720e-3 | +1.6 % | 2.2 s |
  | 256 | 2048 | 1.696e-3 | +0.2 % | 9 s |
  | 512 | 4096 | 1.692e-3 | | 18 s |

  마지막 둘은 문서 하나의 한도인 2000개를 넘으므로 한도를 풀고 쟀습니다. 반주기에 64개이면 15주기가 들어갑니다. 시간은 계수의 개수에 비례하고(절점 745개, 계수
  512개에 59 s), 저장하는 이력도 함께 늘며 이력에는 따로 [한도](#실행)가 있습니다.

- **하중 계수의 개수가 답을 바꿉니다.** 소성 흐름의 방향이 한결같지 않을 때 그렇습니다. 롤러 위에 놓은 Chaboche 모형의 강철 막대를 380 MPa까지
  당기면, 계수를 16배로 늘린 풀이와 비교해 변위가 계수 1개에서 27 %, 5개에서 19 %, 10개에서 11 %, 20개에서 6 % 틀립니다. 한 면을 고정한 10 mm 정육면체(3 × 3 × 3칸)의
  맞은편 면을 `load_cases`로 바깥으로 0.05 mm, 이어서 옆으로 0.1 mm 옮겼을 때, 계수를 16배로 늘린 풀이와 반력의 차이:

  | 계수 | J2 | Chaboche | Drucker–Prager |
  |---|---|---|---|
  | 2 | 16 % | 10 % | 15 % |
  | 4 | 9 % | 6 % | 8 % |
  | 10 | 4 % | 3 % | 4 % |

  모두 E = 200 GPa, ν = 0.3입니다. J2와 Chaboche는 250 MPa에서 항복하고, J2의 경화는 2 GPa, Chaboche는 C = 60과 5 GPa, γ = 400과 50입니다. Drucker–Prager는 점착력
  100 MPa, 마찰각 30°, 팽창각 10°입니다. 지지가 다르면 오차도 다릅니다.

  그래서 하중 방향이 바뀌는 하중 묶음에서는 세 모형 모두 단계를 잘게 나누어야 합니다. 실행이 끝에서의 오차를
  추정해 5 %를 넘으면 [`W-LOAD-STEPS`](../galerkin/plastic_steps.md)를 냅니다.
- **바로 앞과 같은 하중 계수는 결과에서 빠집니다.** `load_cases`에서는 모든 묶음의 계수가 앞과 같을 때입니다. 그 단계에서는 달라지는 것이 없기
  때문입니다. 그래서 배열의 행이 문서의 계수보다 적을 수 있습니다(`plasticity_load_cases`: 계수 7개, 6행). 행의 계수는 문서가 아니라 결과의
  `load_factor`에서 읽으십시오.
- 엔진의 한계가 그대로 적용됩니다([J2 소성](../galerkin/plasticity3d.md#한계)): 미소 변형, 선형 경화, 속도·온도
  의존 없음. 선형 사면체는 체적 보존 소성 흐름에서 잠기므로 `element_order: 2`를 권합니다. 실행이 이를 알아보면
  `W-P1-LOCKING`을 내지만 [수치는 너무 약할 때가 많습니다](../galerkin/plastic_locking.md#한계). Chaboche와 Drucker–Prager 소성, `load_cases`에서는
  [가릴 수 없을 때](../galerkin/plastic_locking.md#문서에서)도 경고합니다.
- **문서로는 두꺼운 원통·구 사례가 없습니다.** 압축성 von Mises 재료의 가압 두꺼운 원통(평면 변형)은 닫힌 해가 없고,
  닫힌 해가 있는 두꺼운 구는 문서로 쓸 수 없습니다. simcase 형상은 도메인에 닿는 구·원통을 거부하므로("a sphere lies
  strictly inside one region", 측정) 대칭면이 있는 팔분 구·사분 원통이 없고, 속이 빈 몸체 전체에는 강체 운동을 잡을
  평면 면이 없습니다. 그래서 위 검사는 균질 닫힌 해와 선형 종류와의 연결을 쓰고, Hill 두꺼운 구에 대한 엔진의 검증
  ([J2 소성](../galerkin/plasticity3d.md#검증), Q2와 C1–C2)에 기댑니다.
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다. I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(Q5, C4).
- 엔진의 `curved_faces`는 열지 않습니다. 게이지 압력은 x, y, z에 수직인 평면 면에만 걸립니다.
