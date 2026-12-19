# Neo-Hookean 3D 구성 요소의 대변형(`mechanics.hyperelasticity3d`)

[English](../../../../../packages/simcase/mechanics_hyperelasticity3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.hyperelasticity3d`는 선형 탄성으로는 다룰 수 없을 만큼 크게 변형하는 `3d` 구성 요소 하나의 정적 평형을
풉니다: 고무, 실리콘 포팅, 개스킷, 유연 기판. 재료는
[`galerkin.hyperelasticity3d.solve_neo_hookean_3d`](../galerkin/hyperelasticity3d.md)의 압축성 Neo-Hookean 법칙이며,
μ와 λ는 선형 탄성처럼 E와 ν에서 나옵니다. 선형 또는 10절점 사면체를 씁니다. 하중은 기준 형상의 사하중이고 하중
걸음으로 가합니다. 종류 이름은 `mechanics_nonlinear3d`이며 [`mechanics.plasticity3d`](mechanics_plasticity3d.md)와
형상, 지지, `prescribed_displacement`를 함께 씁니다. Studio는 이 종류를 열지 않습니다.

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
| `mesh.element_size` | 필수 |

이름으로 거부: `gauge_pressure`("a pressure follows the deforming face, which mechanics.hyperelasticity3d does not
model; give a nominal traction (Pa of reference area)"), `yield_stress`("… is elastic; plasticity is
mechanics.plasticity3d"), 물리 항목에 둔 E·ν, `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`
(`E-ABSOLUTE-AS-LOAD`), 모든 열 키. `load_steps`와 `load_factors`를 함께 주면 거부합니다(`load_factors`에서
`E-CONTRACT`). 0보다 크게 시작해 1까지 늘지 않는 하중계수는 `E-DOMAIN`입니다.

`simcase.hyperelasticity3d_supports`, `simcase.check_hyperelasticity3d`, `simcase.solve_hyperelasticity3d`는
`mechanics.plasticity3d`의 도우미와 같게 동작합니다.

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
하중계수 1의 이름별 반력, `steps`(수렴한 하중계수마다 값, Newton 갱신 수, 변형 에너지)가 더해집니다.

예제: 꼭짓점 69개, 10절점 자유도 385개, 사면체 192개, 걸음마다 Newton 갱신 3–4번, 0.7 s(스레드 하나); 모든 곳에서
J = 1.0350(균질한 늘임), `right`의 반력 107.6 N, 변형 에너지 0.5916 J.

## 검증

기준은 구현 전에 등록했습니다(2026-12-19). 시험: `tests/simcase/test_mechanics_hyperelasticity3d.py`(33개, 스레드
하나로 약 8 s).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제(10절점)와 P1 변형을 시험이 직접 만든 인자로 부른 `solve_neo_hookean_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 같은 몸체를 mm와 m로 | 상대 ≤ 1e-10 | 충족 |
| H-A1 | 사하중 단축 견인력 4 × 10⁵ Pa(E = 1 MPa, ν = 0.3), P1·P2: 시험에 적은 P₁₁ = t, P₂₂ = P₃₃ = 0의 스칼라 근 찾기에서 나온 늘임; 변위, F, P, S, σ, J, 에너지 | ≤ 1e-10 | 충족 |
| H-A2 | 지정 변위로 1.5까지 늘임, P1·P2: 같은 장들과 `right`의 반력을 P₁₁ A₀와 비교 | ≤ 1e-10 | 충족 |
| H-A3 | 이축 늘임 1.3 × 1.3, 정수압 압축 0.8, P1·P2 | ≤ 1e-10 | 충족 |
| L2 | 두 재료 외팔보를 하중 척도 1e-4, 1e-3, 1e-2에서 `mechanics.elasticity3d` 문서와 비교: d = ‖u − u_lin‖/‖u_lin‖ | d(1e-4) ≤ 1e-3; 이웃 비 [8, 12.5] 안 | d = 2.57e-4, 2.57e-3, 2.57e-2; 비 10.00, 10.02 |
| — | 이름·값 거부(풀이 전), 엔진 오류 사상 | 코드와 경로 | 충족 |

## 한계

- 엔진의 한계가 그대로 적용됩니다([Neo-Hookean](../galerkin/hyperelasticity3d.md#한계)): 사하중만(따라가는 압력 없음,
  그래서 `gauge_pressure` 없음), 접촉 없음, 극한점을 지나는 경로 추적 없음, ν가 0.5에 가까울 때 선형 사면체의 체적
  잠김(`element_order: 2` 권장), Newton 갱신마다 희소 LU 한 번.
- 검사는 균질 닫힌 해와 `mechanics.elasticity3d`와의 미소 변형 연결을 씁니다. 고르지 않은 장의 수렴은 엔진의
  것입니다(제조해, H2).
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다: I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(H5).
