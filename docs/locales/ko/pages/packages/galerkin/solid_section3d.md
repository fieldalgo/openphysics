# 3D 고체 내부 단면의 힘과 모멘트

[English](../../../../../packages/galerkin/solid_section3d.md) | **한국어**

`result.section_resultant`는 변형 전 고체를 지정한 평면으로 잘라 그 단면이 전달하는 힘과 모멘트를 계산합니다. 면적(m²), 도심(m), 합력·축력·전단력(N), 전체 모멘트·굽힘모멘트·비틀림모멘트(N·m)를 반환합니다. 선형·2차 사면체의 정적 탄성 해석과 규정 온도 이력의 각 단계, 선형 과도 구조 해석에서 저장한 시각에 사용합니다.

### 절단 방향과 부호

`position`은 평면 위의 한 점(m)입니다. 0이 아닌 `outward_normal`은 내부에서 단위벡터로 정규화합니다. 평면의 **음의 반공간**을 남겨둔 고체로 삼습니다. 양의 `normal_force`는 인장입니다. `tangential_force`는 단면 안에서 작용하는 전단력 벡터입니다. 면력은 각 위치의 코시 응력 **σ**와 단면 법선 **n**에서 **σn**으로 계산합니다.

전체 모멘트는 **(x − o) × (σn)**을 면에 걸쳐 적분한 값입니다. 기본 기준점 **o**는 `position`입니다. 축 중심이나 면의 모서리를 기준으로 삼을 때는 `moment_origin`을 지정합니다. 법선 방향으로 투영한 스칼라가 `torsional_moment`, 평면 안에 남는 벡터가 `bending_moment`입니다. 도심에 대한 굽힘을 구하려면 첫 계산의 `cut.centroid`를 다음 계산의 `moment_origin`에 넣습니다.

```python
import numpy as np
from galerkin import QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d

solid = QuadraticMesh3D.from_mesh(box_mesh(.01, .002, .001, 4, 2, 2))
fixed = {(int(node), axis): 0.0 for node in solid.boundary["x0"] for axis in range(3)}
response = solve_elasticity_3d(
    solid, youngs_modulus=70e9, poisson_ratio=0.0, prescribed_displacement=fixed,
    traction={"x1": [1e5, 0., 0.]},
)
cut = response.section_resultant(
    position=[.005, .001, .0005], outward_normal=[1., 0., 0.],
    moment_origin=[.005, 0., 0.],
)
np.testing.assert_allclose(cut.force, [.2, 0., 0.], atol=1e-12)
np.testing.assert_allclose(cut.bending_moment, [0., .0001, -.0002], atol=1e-13)
```

이 10 × 2 × 1 mm 봉은 끝면 2 mm²에 균일한 100 kPa가 작용해 0.2 N을 전달합니다. 모서리를 기준으로 한 두 굽힘모멘트 성분은 +0.1, −0.2 N·mm이며 도심을 기준으로 한 전체 모멘트는 0입니다.

### 재료 영역과 시각 선택

`regions="heater"` 또는 재료 이름 목록을 주면 해당 영역만 적분합니다. 절단면이 요소 면과 정확히 일치하면 음의 쪽 요소에서 그 면을 한 번만 적분합니다. 여기서 법선을 뒤집으면 반대쪽 요소의 응력을 선택합니다. 평면이 모서리나 꼭짓점만 건드리면 단면적이 0이므로 오류를 반환합니다.

실제 교차 다각형에서 점별 응력을 적분하며 요소 안의 온도에 따른 응력 변화도 반영합니다. 요소 경계에서는 양쪽이 예측하는 응력이 조금 다를 수 있습니다. 열탄성 이력은 원하는 단계의 결과에 메서드를 호출합니다. 기계 과도 해석은 원래 시간 배열에서 저장한 인덱스를 `sample_index`에 지정합니다. 이 값은 그 시각의 탄성 응력으로 구한 단면력이며 자유물체 평형에는 관성력과 레일리 감쇠력도 기여할 수 있습니다.

### 히터 전원 차단

```sh
python examples/galerkin/elastic_interface_heater_3d.py --quadratic --refined --section
```

히터 자유단 쪽 절반은 x = 5 mm에서 시작하므로 그 절단면의 바깥 법선은 **−x**입니다. 예제는 절단면 응력에서 구한 하중과 아랫면 접합부에서 전달된 하중을 같은 기준점 (5, 4, 1.5) mm에서 비교합니다. 이 조각에 다른 기계적 외력이 없으므로 연속체 해에서는 두 하중이 평형을 이룹니다.

| 시각 | 단면력 x 성분 (N) | 접합력 x 성분 (N) | 단면 굽힘모멘트 (N·mm) | 접합 굽힘모멘트 (N·mm) |
| --- | ---: | ---: | ---: | ---: |
| 1초, 전원 차단 순간 | +0.52452 | −0.52063 | +0.030480 | −0.029577 |
| 2초, 냉각 후 | −0.003012 | +0.003027 | −0.003186 | +0.003187 |

4,608개 사면체에서 꼭짓점 온도와 2차 변위를 사용했습니다. 차단 순간 두 모멘트의 합은 +0.000903 N·mm로 접합 모멘트의 3.05%입니다. 864개 요소에서는 이 차이가 8.08%입니다. 11,520개 요소에서는 단면과 접합면 모멘트가 각각 +0.030242, −0.029661 N·mm로 차이가 1.96%까지 줄었습니다. 같은 메시에서 x 방향 힘의 합은 +0.00237 N으로 접합 전단력의 0.45%입니다. 서로 다른 두 면에서 따로 구한 하중이 얼마나 일치하는지 확인해 메시 해상도의 영향을 판단할 수 있습니다. [2차 요소 히터 수렴 결과](quadratic_elasticity3d.md)
