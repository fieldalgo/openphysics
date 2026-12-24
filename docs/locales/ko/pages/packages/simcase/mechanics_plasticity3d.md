# 하중 경로를 따른 3D 구성 요소의 J2 소성(`mechanics.plasticity3d`)

[English](../../../../../packages/simcase/mechanics_plasticity3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.plasticity3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나를 하중계수 경로를 따라 풉니다. 항복을 넘는 부하,
제하, 반대 방향 부하를 거쳐 끝에서의 영구 변형, 잔류 응력, 소성 변형률을 냅니다. 재료는 미소 변형 등방 탄성에
von Mises(J2) 항복 함수와 선형 등방·이동 경화를 더한 것입니다. 풀이는
[`galerkin.plasticity3d.solve_j2_plasticity_3d`](../galerkin/plasticity3d.md)이며 선형 또는 10절점 사면체를 씁니다.
종류 이름은 `mechanics_nonlinear3d`입니다. 형상, 메시 경로, 경계 이름, 지지, 하중은
[`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 같습니다. Studio의
[3D 모델](studio_3d.md#접촉-소성-대변형)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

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
| `physics.<name>.load_factors` | 필수: 응력 없는 상태 뒤의 경로, 유한한 수 1–200개; 줄거나 부호가 바뀔 수 있음. 짧은 목록(`[0.5, 1]`) 또는 꼬리표 배열(`{"values": [...]}`) |
| `physics.<name>.element_order` | `1`(기본) 또는 `2`(같은 메시의 10절점 사면체). [`mechanics.finite_strain_plasticity3d`](mechanics_finite_plasticity3d.md)는 대신 2가 기본입니다: 큰 변형에서 선형 사면체는 체적 보존 소성 흐름에서 잠깁니다(그 엔진은 두꺼운 구에서 압력 오차 20 %~232 %를 측정). 이 형식은 추가될 때부터의 기본값 1을 유지합니다 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: `element_order` 1에서 [잠기는 선형 사면체](../galerkin/plastic_locking.md#문서에서)의 경고를 인정함 |
| `mesh.element_size` | 필수 |

모든 하중과 지정 변위에 하중계수를 곱합니다. 지지는 0으로 남습니다. `supports`와 `prescribed_displacement` 중
하나는 있어야 합니다(`physics.<name>.supports`에서 `E-KEY-MISSING`). 경화 계수가 없는 재료는 0을 쓰고, 요약의
`hardening_taken_as_zero`에 적습니다. 둘 다 0이면 완전 소성입니다.

이름으로 거부: 물리 항목에 둔 E, ν, 항복 응력, 경화 계수("… takes it from materials.<m>"), `curved_faces`(직선 변
메시에서 풂), `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`), 모든 열 키
("… has no heat; it is isothermal"). `yield_stress`, `isotropic_hardening_modulus`, `kinematic_hardening_modulus`는
이 형식만 읽습니다.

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

사면체별 값은 galerkin의 값입니다: 선형 사면체에서는 상수, 10절점 사면체에서는 네 점의 평균. 요약에는
`load_factors`, `maximum_equivalent_plastic_strain`, `yielded_tetrahedra`, 끝의 `reaction_force_by_support`(지지와
지정 변위 이름; 이름이 절점을 나누면 `mechanics.thermoelastic3d`처럼 일관 경계 견인력으로 나눔), `steps`(수렴한
하중계수마다 값, Newton 갱신 수, 가장 큰 등가 소성 변형률, 이름별 반력)가 더해집니다.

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

## 한계

- 엔진의 한계가 그대로 적용됩니다([J2 소성](../galerkin/plasticity3d.md#한계)): 미소 변형, 선형 경화, 속도·온도
  의존 없음. 선형 사면체는 체적 보존 소성 흐름에서 잠기므로 `element_order: 2`를 권합니다. 실행이 이를 알아보면
  `W-P1-LOCKING`을 내지만 [수치는 너무 약할 때가 많습니다](../galerkin/plastic_locking.md#한계).
- **문서로는 두꺼운 원통·구 사례가 없습니다.** 압축성 von Mises 재료의 가압 두꺼운 원통(평면 변형)은 닫힌 해가 없고,
  닫힌 해가 있는 두꺼운 구는 문서로 쓸 수 없습니다. simcase 형상은 도메인에 닿는 구·원통을 거부하므로("a sphere lies
  strictly inside one region", 측정) 대칭면이 있는 팔분 구·사분 원통이 없고, 속이 빈 몸체 전체에는 강체 운동을 잡을
  평면 면이 없습니다. 그래서 위 검사는 균질 닫힌 해와 선형 종류와의 연결을 쓰고, Hill 두꺼운 구에 대한 엔진의 검증
  ([J2 소성](../galerkin/plasticity3d.md#검증), Q2와 C1–C2)에 기댑니다.
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다. I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(Q5, C4).
- 엔진의 `curved_faces`는 열지 않습니다. 게이지 압력은 x, y, z에 수직인 평면 면에만 걸립니다.
