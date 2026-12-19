# 3D 몸체의 마찰 없는 접촉(`mechanics.contact3d`)

[English](../../../../../packages/simcase/mechanics_contact3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.contact3d`는 `3d` 구성 요소 하나의 분리된 몸체 사이, 또는 몸체와 강체 평면·구 사이의 마찰 없는 미소 변형
접촉을 풉니다. 풀이는 [`galerkin.contact3d.solve_frictionless_contact_3d`](../galerkin/contact3d.md)입니다: 선형
사면체, 모르타르 면-대-면 결합, 능동 집합. 종류 이름은 `mechanics_nonlinear3d`이며
[`mechanics.plasticity3d`](mechanics_plasticity3d.md)와 형상, 지지, `prescribed_displacement`를 함께 씁니다. Studio는
이 종류를 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Rigid sphere pressed into a quarter block",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "body", "thickness": 4, "material": "polymer"}]}]}}},
  "materials": {"polymer": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
  "physics": {"indent": {"type": "mechanics.contact3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "contact": {"ball": {"slave": "z1", "rigid_sphere": {
      "center": ["0 mm", "0 mm", "54 mm"], "radius": "50 mm", "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/contact_sphere_on_block.json`입니다: 블록의 4분의 1(`left`, `bottom`에 대칭 roller)을 반지름 50 mm
강체 구로 0.02 mm 누르는 a = 1 mm의 Hertz 사례.

```python
from simcase import Document, run
result = run(Document.load("contact_sphere_on_block.json"))
result.displacement, result.stress                    # 문서 메시에서: (N, 3) m, (T, 3, 3) Pa
result.contact[0].contact_force, result.contact[0].contact_area   # galerkin의 짝별 결과: N, m^2
result.summary()["contact"]["ball"]                   # 힘, 면적, 가장 큰 압력, 능동 절점
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.supports`, `prescribed_displacement` | [`mechanics.plasticity3d`](mechanics_plasticity3d.md#지정-변위)와 같음(하중계수 없음: 한 번 풂) |
| `physics.<name>.traction`, `gauge_pressure`, `body_force_density` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.contact` | 필수, 짝 1–16개 `{name: pair}` |
| `contact.<pair>.slave` | 한 몸체의 경계: 그 절점이 접촉 압력을 가지는 면 |
| `contact.<pair>.master` | 다른 몸체의 경계(탄성–탄성) |
| `contact.<pair>.rigid_plane` | `{"point": [L, L, L], "normal": [n, n, n], "displacement"?: [L, L, L]}`: 법선은 강체 밖, 종속 면 쪽을 향함(길이 1로 맞춤) |
| `contact.<pair>.rigid_sphere` | `{"center": [L, L, L], "radius": L, "displacement"?: [L, L, L]}` |
| `mesh.element_size` | 필수 |

짝마다 `master`, `rigid_plane`, `rigid_sphere` 중 정확히 하나를 줍니다(없으면 `E-KEY-MISSING`, 둘이면
`E-CONTRACT`). 강체 면의 `displacement`는 평행 이동입니다(없으면 그대로). 이름으로 거부: `element_order`(선형
사면체만), `load_factors`·`load_steps`(한 번 풂), `friction_coefficient`(마찰 없음), `yield_stress`, 물리 항목에 둔
E·ν, `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`), 모든 열 키.

`simcase.contact3d_supports`, `simcase.check_contact3d`, `simcase.solve_contact3d`는 `mechanics.plasticity3d`의
도우미와 같게 동작합니다.

## 몸체와 면

- **몸체.** 메시의 절점으로 이어진 부분이 가장 작은 절점 순서대로 엔진의 몸체입니다(떨어진 상자 둘인 구성 요소는
  둘). 각 몸체는 자기 영역과 면을 가진 `Mesh3D`가 되고, 결과는 문서 메시의 절점과 사면체로 되돌립니다. 몸체마다 자기
  지지와 지정 변위로 강체 운동 여섯을 잡아야 합니다. 접촉으로만 잡힌 몸체는 `mechanics.elasticity3d`의 강체 운동 규칙이
  (그 몸체 이름으로) 거부합니다. 그런 몸체는 지정 변위로 미세요.
- **접촉 면.** 종속 면이나 주 면은 정확히 한 몸체의 면을 골라야 하고("… lies on 2 separate bodies"), 둘은 다른 몸체에
  있어야 하며("… self contact is not supported"), 접촉 면에는 견인력·게이지 압력이 없어야 합니다. 면은 엔진에 넘기기
  전에 사면체 바깥쪽으로 감깁니다.
- **강체 평면.** 삼각형 둘: 종속 절점 무게중심을 평면에 내린 점을 중심으로, 그 무게중심에서 가장 먼 종속 절점까지
  거리의 두 배를 반변으로 하는 정사각형이라 종속 면을 덮습니다.
- **강체 구.** 종속 면은 x, y, z에 수직인 평면 면 하나여야 하고(roller처럼 메시에서 판단), 중심은 그 면이 바라보는
  쪽에 있어야 합니다. 종속 면을 향한 덮개는 종속 면의 외접 직사각형을 `element_size` 하나만큼 넓힌 영역에서 간격
  `element_size / 4` 이하의 정사각 격자로 나눕니다: 네 모서리가 중심 축에서 R sin 60° 안에 있는 칸만, 칸마다 삼각형
  둘, 구 위로 들어 올림. 덮개 밖의 종속 절점에는 승수가 없습니다. 예제의 덮개는 삼각형 3,362개입니다.
- **처음 관입 없음.** 종속 절점이 강체 면 뒤로 구성 요소 크기의 10⁻⁹보다 깊이 들어가 있으면 `E-DOMAIN`으로 거부합니다:
  "the rigid surface starts … m inside the slave; place it on or outside the slave's surface and move it by its
  displacement". 접촉은 틈이 있거나 맞닿은 채로 시작할 수 있습니다.

## 실행

풀이 전에: 크기 상한(변위 미지수 50,000, `E-MESH-COUNT`: 엔진은 몸체마다 자유 강성을 인수분해하고 능동 승수마다
조밀 열을 가집니다; 엔진 문서는 자유 미지수 45,000에서 1.8 GB를 쟀습니다), 지지와 지정 변위, 강체 운동 규칙, 하중
규칙, 위의 접촉 면 규칙. 그 뒤 몸체마다 `ElasticBody3D`(영역별 E·ν, 정렬한 지정 변위, 그 면의 견인력, 체적력)와
짝마다 `ContactPair3D`로 `solve_frictionless_contact_3d`를 부릅니다. 문서 실행과 직접 호출은 바이트까지 같은 결과를
냅니다.

풀이의 거부: galerkin의 `ContactConvergenceError`(능동 집합이 50번 안에 자리 잡지 않거나 앞 집합으로 돌아옴) →
`physics.<name>.contact`에서 `E-DOMAIN`; 그 `ValueError`(주 면 투영이 종속 면에서 겹침 등) → 거기서 `E-CONTRACT`;
유한하지 않은 결과 → `E-DOMAIN`.

## 결과

`mechanics.contact3d-result-v1`, 배치 `contact3d-p1-node-tet-regions-v1`.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `displacement`, `applied_force`, `reaction_force`, `contact_force` | (N, 3) | m, N | 문서 메시의 절점 |
| `strain`, `stress` | (T, 3, 3) | 1, Pa | 사면체별 |
| `von_mises_stress` | (T,) | Pa | |
| `contact_node_ids`, `contact_pair_index`, `contact_active` | (M,) | | 짝마다 이어 붙인 종속 승수 절점: 절점, 짝(문서 순서), 마지막 능동 집합이면 1 |
| `contact_pressure` | (M,) | Pa | p_h = Σ λ_j φ_j의 절점 승수 λ_j, 압축이 양; 비능동이면 정확히 0 |
| `gap` | (M,) | m | 변형 뒤 가중 간격을 ∫ φ_j로 나눈 값 |

요약에는 `bodies`(몸체마다 영역), `force_imbalance`(가한 힘, 반력, 접촉력의 합), 짝마다 종속·주 면, 종속·주
몸체, 강체 삼각형 수, `contact_force`, `contact_area`(galerkin의 값: p_h > 0인 짝지은 면적),
`maximum_contact_pressure`, `multiplier_nodes`, `active_nodes`, 그리고 `active_set_iterations`,
`complementarity_residual`(N m)이 더해집니다.

예제: 절점 1,305개, 사면체 6,144개, 능동 집합 반복 3번 뒤 능동 절점 7개, 1.8 s(스레드 하나); 4분의 1의 접촉력
9.478 N, 몸체 평형 4 × 10⁻¹⁴ N.

## 검증

기준은 구현 전에 등록했습니다(2026-12-19). 시험: `tests/simcase/test_mechanics_contact3d.py`(34개, 스레드 하나로
약 12 s).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제를 시험이 직접 만든 몸체, 태그, 구 덮개(위 규칙을 시험에 따로 적음)로 부른 `solve_frictionless_contact_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 같은 몸체를 mm와 m로 | 상대 ≤ 1e-10 | 충족 |
| C-A1 | roller 위 4 mm 블록을 강체 평면으로 4 µm 누름: 모든 곳에서 σ_zz = −Eδ/L, 종속 절점 모두 능동, 압력 Eδ/L, 면적 L² | ≤ 1e-9 | 충족 |
| C-A2 | 0.5 mm 틈을 둔 상자 둘(200, 100 GPa), 위 상자를 0.6 mm 밂: 둘 다 σ_zz = −(d − g₀)/(H₁/E₁ + H₂/E₂), 압력과 힘 | ≤ 1e-9 | 충족 |
| C-A2b | 사후: 아래 몸체를 강철 상자 둘을 쌓아 만든 C-A2(영역 셋, 몸체 둘). 등록한 결함 주입(몸체마다 같은 번호 영역의 재료)이 몸체와 영역 순서가 같은 C-A2를 통과해서 더함 | ≤ 1e-9 | 충족; 그 결함을 잡음 |
| C-A3 | 위 상자를 0.3 mm 밂(틈이 남음): 승수 모두 0, 위 상자는 −0.3 mm 평행 이동, 아래 상자는 정지 | 정확한 0; ≤ 1e-12 | 충족 |
| L3 | C-A1을 같은 변위를 윗면에 지정한 `mechanics.plasticity3d`(σ_y 매우 큼)와 비교 | ≤ 1e-9 | 충족 |
| H1 | Hertz: 면적에서 낸 접촉 반지름 sqrt(4A/π)가 측정 힘 P에 대한 Hertz 반지름 (3PR/(4E*))^(1/3)에서 2h 안 | h = a/2(시험), a/3, a/4(연구)에서 ≤ 2h | 0.084 h, 0.048 h, 0.090 h |
| H2 | r < a인 종속 절점에서 승수와 Hertz 분포 p₀ sqrt(1 − r²/a²)의 상대 L2 차(연구) | a/2에서 a/4로 줄어듦 | 0.80, 0.60, 0.49 |
| — | 이름·값·메시 거부(풀이 전), 엔진 오류 사상 | 코드와 경로 | 충족 |

기록(기준 아님, 세 크기의 별도 연구 실행, 스레드 하나): δ = 0.02 mm에서 전체 힘은 반공간 Hertz 힘 (4/3) E* R^(1/2) δ^(3/2) =
29.30 N에 대해 h = a/2, a/3, a/4에서 37.91, 36.57, 35.91 N(1.29, 1.25, 1.23배)으로, 등록한 기대(수 %–약 15 %)보다
컸습니다. 블록 깊이가 4a이고 바닥이 잡혀 있으며, 이 크기에서 선형 사면체는 뻣뻣합니다; 비는 h와 함께 줄어듭니다.
가장 큰 승수는 측정 힘에 대한 Hertz p₀의 1.85, 1.68, 1.52배였습니다: 엔진 문서대로 최대값은 위에서 느리게
수렴합니다. 세 크기는 1.8, 4.3, 28.6 s, 많아야 780 MiB였습니다. H1은 2h가 a만큼 큰 h = a/2에서는 판별력이
작습니다.

## 한계

- 엔진의 한계가 그대로 적용됩니다([접촉](../galerkin/contact3d.md#한계)): 마찰 없음, 미소 변형·미소 미끄럼(짝은
  기준 형상에서 한 번 정함), 자기 접촉 없음, P1만, 몸체는 접촉 없이 잡혀야 함, 최대 압력은 느리게 수렴.
- 강체 구는 x, y, z에 수직인 평면 종속 면이 필요하고, 강체 평면은 종속 면 크기로 정한 유한한 정사각형입니다. 다른
  강체 모양은 없습니다.
- Hertz의 반공간은 문서로 쓸 수 없습니다(면이 잡힌 유한 블록). 위 검사는 원거리장이 거의 바꾸지 않는 측정 힘에 대한
  접촉 반지름을 비교하고 힘은 기록만 합니다. 엔진 자신의 Hertz 연구는 정확한 원거리장을 지정합니다.
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다: I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(검사 S).
