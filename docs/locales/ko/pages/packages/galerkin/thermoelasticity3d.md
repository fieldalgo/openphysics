# 지정 온도에서의 3D 열탄성

[English](../../../../../packages/galerkin/thermoelasticity3d.md) | **한국어**

`galerkin.thermoelasticity3d.solve_thermoelasticity_3d`에 미터 단위
`Mesh3D`와 같은 메시의 절점 온도를 전달합니다. 온도 배열은 메시 절점 순서의
`(N,)` 배열이며 단위는 K입니다. `stress_free_temperature`는 K 단위
스칼라입니다. 두 온도 입력은 유한한 비음수입니다.
`linear_expansion_coefficient`(1/K), `youngs_modulus`(Pa),
`poisson_ratio`는 각각 스칼라 또는 재료 영역 이름별 매핑입니다.
팽창계수는 부호를 가질 수 있습니다. 이방성 고체에는 두 탄성 상수 대신 `elasticity_tensor`를,
팽창에는 여섯 성분을 줄 수 있습니다([이방성 고체](anisotropic_elasticity3d.md)).

사면체의 P1 평균 온도는 네 절점 온도의 산술평균입니다. 단위 텐서에
α(mean(T) − Tref)를 곱해 요소 자유팽창 변형률을 구합니다. 탄성 솔버는 전체
변형률에서 자유팽창 변형률을 빼 응력을 계산합니다.
`prescribed_displacement`는 `(절점, 성분)`을 미터 단위 값에 대응시킵니다.
`body_force_density`(N/m³)와 면 태그별 `traction`(Pa)은 탄성 솔버의
규약을 따릅니다. 표면력은 전체 물리 응력과 외향 법선의 곱입니다.

온도에 따라 달라지는 물성값은 요소별로 줄 수도 있습니다.
`youngs_modulus`(와 `poisson_ratio`)는 `mesh.tets` 순서로 사면체마다 값 하나인
`(T,)` 배열일 수 있으며, 그 값은 양의 유한값입니다. 선형 사면체에서
`thermal_strain`(`(T,)`, 무차원)은 각 사면체의 등방 자유 변형률을 직접 주고
α(mean(T) − Tref)를 대신합니다. 순간 팽창계수를 Tref부터 적분한 값이나 각
사면체 평균 온도에서 구한 탄성계수를 이렇게 넣습니다. 온도 입력은 그대로
필요하고 검사합니다. 2차 메시는 `thermal_strain`을 받지 않습니다.
`section_resultant`는 준 변형률의 응력(사면체마다 상수)을 적분합니다. 2026-12-23 전에는 그 자리에
α(T − Tref)를 써서, 둘이 다르면 값이 틀렸습니다.
galerkin과 같은 방식으로 만든 α(mean(T) − Tref)를 `thermal_strain`으로 주면
결과가 비트까지 같습니다.

한 물체를 여러 온도에서 풀려면
`galerkin.thermoelasticity3d.ThermoelasticOperator3D(mesh, youngs_modulus=..., poisson_ratio=...,
prescribed_displacement=..., ...)`를 한 번 만듭니다. 인수는 `solve_thermoelasticity_3d`에서 열 관련 인수를 뺀
것입니다. 그다음 온도장마다 `solve(temperature=..., stress_free_temperature=...,
linear_expansion_coefficient=..., thermal_strain=None)`를 부릅니다. 각 호출은 같은 인수로
`solve_thermoelasticity_3d`를 부른 결과와 비트까지 같습니다. 연산자는 한 번 조립하고 지지 조건도 한 번
검사합니다. 직접 풀이 경로(자유 미지수 10,000개 이하, 또는 지지점에서 멀리 뻗은 물체)에서는 분해도 한 번만
합니다. 그보다 크면 호출마다 새 풀이처럼 반복 풀이하고, 어느 호출에서 직접 분해가 필요해지면 그 분해를
이후 호출에 다시 씁니다. 풀이 사이에 온도나 열 변형률만 바뀔 때 쓰십시오. 탄성계수, 푸아송비, 지지 조건,
하중이 바뀌면 새 연산자가 필요합니다.

`first_pause=(iterations, decide)`는 `solve_elasticity_3d`의 질문
([3D 탄성](elasticity3d.md#정해진-반복에서-한-번-묻기-first_pause))이며, `Mesh3D`에서
`solve_thermoelasticity_3d`와 `ThermoelasticOperator3D`도 받습니다. 첫 켤레기울기 반복이 그 횟수에 이르면
`decide(norms, target)`를 한 번 묻습니다. `True`이면 AMG로 다시 풀기 전에 거기서 계를 인수분해하고, 그 밖의
답이면 묻지 않았을 때와 같은 반복 횟수와 비트로 계속합니다. 연산자는 반복 풀이하는 호출마다 묻습니다.
`True`로 답한 호출은 연산자가 간직한 인수분해(처음 그렇게 답했을 때나 처음 필요해진 호출에서 만든 것)를 쓰고,
답은 다음 호출로 넘어가지 않습니다.

`ThermoelasticOperator3D(..., reuse_factorization=True)`는 간직한 인수분해를 곧바로 씁니다. 연산자가 인수분해를
간직하면 이후 호출은 모두 먼저 반복하지 않고 그것으로 풀며, 묻지도 않습니다(`solver_path`: 전처리기 없음, 반복
0회, 인수분해). 반복이 인수분해로 넘어갔을 이후 호출은 비트를 지킵니다. 반복이 받아들여졌을 호출은 그 반복의
허용오차 안에서 `solve_thermoelasticity_3d`와 다르며, 시험 층에서는 가장 큰 변위의 5 × 10⁻¹⁴로 쟀습니다(시험은 10⁻⁸로 한정합니다). 기본값
`False`는 위와 같이 동작합니다.

결과는 미터 단위 변위 `(N, 3)`와 요소별 전체 변형률·응력 `(T, 3, 3)`을
담습니다. 두 텐서는 대칭이며 물리 전단변형률과 인장 양수의 Pa 응력을
사용합니다. 지지점 반력의 단위는 N입니다.

독립 기준 시험은 균일 자유팽창, 완전 구속된 단위 사면체의 수압 응력
−E α ΔT/(1 − 2ν), 그리고 체적과 응력 및 각 절점 형상함수 기울기의 곱으로 구한
지지점 반력을 비교합니다. 온도 변화 0과 재료 영역별 부호 있는 열팽창도 검사합니다.

4절점 사면체는 가늘거나 얇은 고체의 굽힘에서 너무 뻣뻣합니다. 두께에 걸친 요소가 6개보다 적으면 처짐은 작게, 진동수는 높게 나오며, 풀이가
이를 [경고합니다](slender_solid3d.md).

## 완전 접합

분리된 절점 번호를 쓰고 삼각형이 일치하는 두 면을
`bonded_interfaces=[("heater_z0", "substrate_z1")]`로 연결합니다. 공간상
일치하는 각 절점 쌍은 세 방향의 변위가 같습니다. 온도와 열팽창계수는
각 재료 값을 사용하므로, 기계적으로 접합된 면에 유한한 열접촉 전도도를
주면 양쪽 온도가 다를 수 있습니다.

`bond_force`는 `(N, 3)` 형태의 N 단위 배열입니다. 한 벡터는 접합이 해당
고체의 원래 절점에 가하는 힘입니다. 두 면에서는 대응 절점의 힘이 서로
상쇄됩니다. 여러 접합이 만나는 절점에서는 그 절점에 작용하는 접합력의
합을 돌려줍니다. 한 고체로 전달되는 하중을 보려면 관심 영역에 속한 그쪽
면의 힘을 방향별로 합산합니다. 외부 지지점의 반력은 `reaction_force`에서
읽습니다. 접합을 생략하면 `bond_force`는 `None`입니다.

같이 묶인 절점들에서는 변위 성분 하나를 한 절점에만 처방합니다.
이때 해당 절점이 그 성분의 외부 반력을 받습니다. 외부 표면하중은 접합에
포함되지 않은 면에 적용합니다. 이 모델은 미끄러짐과 벌어짐이 없는 영구
접합을 가정합니다. 파손을 예측하려면 별도의 계면 구성식과 강도 데이터가 필요합니다.

### 평면 접합 영역에 작용하는 힘과 모멘트

먼저 힘을 받는 쪽을 선택합니다. 아래는 길이 10 mm 히터의 아랫면에서
중간 단면과 자유단 사이에 놓인 삼각형들을 선택하는 예입니다. 중간 단면을
따라 메시 모서리가 있고, 모멘트 기준점은 변형 전 단면의 중심입니다.
좌표는 m 단위입니다.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

bottom = box_mesh(0.01, 0.008, 0.0015, 10, 8, 3)          # 맞닿은 기판과 히터. 절점은 따로 가짐
top = box_mesh(0.01, 0.008, 0.0005, 10, 8, 1)
shift = len(bottom.nodes)
mesh = Mesh3D(np.vstack([bottom.nodes, top.nodes + [0.0, 0.0, 0.0015]]), np.vstack([bottom.tets, top.tets + shift]),
              tagged_faces={**{f"substrate_{tag}": f for tag, f in bottom.tagged_faces.items()},
                            **{f"heater_{tag}": f + shift for tag, f in top.tagged_faces.items()}},
              regions=np.repeat([0, 1], [len(bottom.tets), len(top.tets)]), region_names=["substrate", "heater"])
result = solve_thermoelasticity_3d(
    mesh, temperature=np.full(mesh.num_nodes, 350.0), stress_free_temperature=300.0,
    linear_expansion_coefficient={"substrate": 2.6e-6, "heater": 14e-6},
    youngs_modulus={"substrate": 130e9, "heater": 70e9}, poisson_ratio={"substrate": 0.28, "heater": 0.33},
    prescribed_displacement={(int(n), axis): 0.0 for n in mesh.boundary["substrate_x0"] for axis in range(3)},
    bonded_interfaces=[("heater_z0", "substrate_z1")])

tag = "heater_z0"
faces = mesh.tagged_faces[tag]
rows = np.flatnonzero(mesh.nodes[faces, 0].min(axis=1) >= 0.005)
load = result.bond_resultant(tag, face_indices=rows, position=(0.005, 0.004, 0.0015))
print(load.area, load.normal_force, load.tangential_force, load.moment)
```

`face_indices`를 생략하면 해당 태그 전체를 선택합니다. 인덱스는 그 태그의
삼각형 배열에서 0부터 시작하는 행 번호이며 중복할 수 없습니다. 태그 전체가
평면이고 바깥쪽 법선 방향이 일관되어야 합니다. 여러 접합이 만나는 절점에서는
상대 고체별 힘을 분리할 수 없어 그 절점을 포함하는 삼각형을 선택할 수 없습니다.

| 필드 | 의미 | 단위 |
| --- | --- | --- |
| `area` | 선택한 삼각형들의 총면적 | m² |
| `force` | 접합 상대가 선택한 고체에 가하는 합력, 전체 좌표계 기준 | N |
| `outward_normal` | 선택한 고체에서 바깥쪽을 향하는 단위 벡터 | 1 |
| `normal_force` | 합력과 바깥쪽 법선의 내적. 양수는 인장 | N |
| `tangential_force` | 합력에서 법선 성분을 뺀 전단력 벡터, 전체 좌표계 기준 | N |
| `moment` | 전체 좌표계에서 `position`에 대해 오른손 규약으로 계산한 모멘트 | N m |

한 절점에 붙은 태그 내 삼각형들의 면적 중 선택 영역 안의 비율만큼 그 절점의
힘을 반영합니다. 힘의 작용점은 변형 전 절점 좌표입니다. 같은 기준점을 쓰면
겹치지 않는 두 부분의 힘과 모멘트를 더해 접합면 전체의 값을 복원할 수 있습니다.
기준점을 **d**만큼 옮기면 모멘트는 **−d × force**만큼 변합니다. 같은 영역의
반대쪽 고체를 선택하면 힘·법선·모멘트의 방향이 뒤집히고 법선력의 부호는 유지됩니다.

하중이 면을 따라 변하면 부분면 경계에서 절점력을 나누는 데 따른 오차가 있으므로
관심량별로 메시 수렴을 확인합니다. 선형 압력 기준 시험에서 사면체 6,144개일 때
절반 면의 법선력 오차는 0.97%, 모멘트 오차는 0.40%였습니다. 이 값은 면을 통해
전달된 하중입니다. 국부 최대 응력이나 박리 하중을 구하려면 별도 해석이 필요합니다.

법선·접선 방향으로 유한한 강성을 갖는 접합 모델은 [선형 탄성 접합면](elastic_interface3d.md)을 참고하세요.
