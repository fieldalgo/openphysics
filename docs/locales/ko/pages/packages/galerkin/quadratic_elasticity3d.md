# 3D 고체의 2차 사면체 구조요소

[English](../../../../../packages/galerkin/quadratic_elasticity3d.md) | **한국어**

휨이나 접합면의 작은 모멘트를 계산할 때 10절점 사면체를 사용할 수 있습니다. 기존 선형 메시를 `QuadraticMesh3D.from_mesh`로 변환한 뒤 정적 탄성·규정 온도 열탄성·온도 이력 해석 함수를 그대로 호출합니다.

```python
import numpy as np
from galerkin import QuadraticMesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

vertices = box_mesh(0.01, 0.008, 0.002, 4, 3, 2)
solid = QuadraticMesh3D.from_mesh(vertices)
fixed = {(int(node), axis): 0.0 for node in solid.boundary["x0"] for axis in range(3)}
temperature = 300.0 + 5.0 * vertices.nodes[:, 2] / 0.002
result = solve_thermoelasticity_3d(
    solid, youngs_modulus=70e9, poisson_ratio=0.25, prescribed_displacement=fixed,
    temperature=temperature, stress_free_temperature=300.0,
    linear_expansion_coefficient=12e-6,
)
assert result.displacement.shape == (solid.num_nodes, 3)
assert result.stress.shape == (vertices.num_tets, 3, 3)
```

### 메시와 경계조건

꼭짓점 네 개와 모서리 중점 여섯 개가 직선 모서리 사면체 하나를 구성합니다. 원래 꼭짓점 번호는 유지되며, 뒤에 추가되는 중점 번호는 끝점 쌍을 사전식으로 정렬한 `solid.edges`의 순서를 따릅니다. 경계 삼각형은 꼭짓점과 중점을 포함한 6절점이며 원래 면의 방향과 행 번호를 유지합니다. 서로 다른 재료의 면이 겹쳐도 절점 번호는 구분합니다. 면 전체를 고정할 때는 **2차 메시의 경계 절점 목록**을 사용해야 중점에도 지지 조건이 적용됩니다.

온도는 원래 꼭짓점 또는 2차 메시 전체 절점에 K 단위로 지정합니다. 꼭짓점 온도를 주면 사면체 내부에 선형으로 보간합니다. 10개 절점의 온도를 모두 주면 2차 온도 분포를 열변형 하중에 반영합니다. 변위와 절점력은 중점을 포함한 배열로, 응력·변형률 텐서는 각 요소의 체적 평균으로 반환합니다. 좌표는 m, 힘은 N, 응력은 Pa, 모멘트는 N·m입니다.

서로 맞는 면에서는 변위를 일치시키는 완전 접합이나 법선·접선 강성을 갖는 유한 접합을 선택합니다. 유한 접합은 선택한 삼각형에서 용수철 면력과 그 모멘트를 적분합니다. 완전 접합의 부분면은 평형에서 얻은 절점력에 인접 면적의 비율을 적용합니다. [접합면 사용법](elastic_interface3d.md)

### 히터 전원 차단

```sh
python examples/galerkin/elastic_interface_heater_3d.py --quadratic --refined
```

예제는 원래 메시에서 직류 전기장과 과도 온도를 계산하고 꼭짓점 온도를 구조 해석으로 전달합니다. 2 W로 1초 동안 가열한 뒤 1초 동안 냉각합니다. 가상 접착층의 두께는 25 µm, 영률은 100 MPa, 푸아송비는 0.25입니다. 모멘트는 히터 자유단 쪽 접합면 절반에서 절단면 중심 (5, 4, 1.5) mm를 기준으로 구합니다. 아래 계산의 열 시간 간격은 모두 1/64초입니다.

| 구조 요소 | 사면체 수 | 차단 순간 끝단 z 변위 (µm) | 축방향 전단력 (N) | 폭 방향 모멘트 (N·mm) |
| --- | ---: | ---: | ---: | ---: |
| 선형, 2차 예제와 같은 메시 | 4,608 | −0.29888 | −0.76250 | +0.082511 |
| 2차, 정밀 예제 | 4,608 | −0.38832 | −0.52063 | −0.029577 |
| 2차, 추가 세분화 | 11,520 | −0.38727 | −0.52102 | −0.029661 |
| 독립 2차 사면체 및 두께 방향 열해, 반폭 대칭 | 36,864 | −0.38610 | −0.52139 | −0.029738 |

독립 4차 육면체 해석값은 −0.029732 N·mm입니다. 표의 두 2차 구조 해석과의 차이는 각각 0.52%, 0.24%입니다. 앞서 138,240개 선형 사면체로 구한 모멘트는 −0.016553 N·mm였습니다. 접합면 모멘트의 양·음 기여분이 상쇄되므로 작은 순모멘트는 변위와 온도의 공간 해상도에 민감합니다. 법선력도 세분화해 확인해야 합니다. 정밀 예제는 +0.818 mN, 독립 2차 기준은 +0.898 mN입니다.

전원을 끈 뒤 1초가 더 지나면 정밀 예제의 끝단 변위는 −0.00976 µm, 전단력은 +0.00303 N, 모멘트는 +0.00319 N·mm입니다. 각 시각의 온도장에서 구한 준정적 구조 응답입니다.

단면이 전달하는 힘과 모멘트를 구하는 방법은 [3D 단면 하중 사용법](solid_section3d.md)에 있습니다.
