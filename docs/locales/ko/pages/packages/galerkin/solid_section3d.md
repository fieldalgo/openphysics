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

## 메시를 세분화하며 단면 하중 비교하기

동일한 모델을 여러 메시로 푼 뒤, 성긴 메시부터 촘촘한 메시 순서로 `check_section_mesh_convergence_3d`에 전달합니다. 형상·재료·하중·변위 차수·단면 위치·영역·시간 적분 조건을 일정하게 유지합니다. 정적 고체 해석의 변위 차수(1 또는 2)는 `result.displacement_order`에서 읽습니다. 사면체 개수가 증가해야 합니다. 관심 단면 주변이 실제로 세분화됐는지 확인합니다. 서로 다른 형상도 면적과 도심이 같을 수 있으므로 실제 단면 형상까지 비교합니다.

```python
from galerkin.section_convergence3d import check_section_mesh_convergence_3d

# 세 열탄성 이력 모두 원래 입력 시간 배열의 64번째 인덱스를 저장한 경우
report = check_section_mesh_convergence_3d(
    [coarse, medium, fine], sample_index=64,
    position=(.005, .004, .0015), outward_normal=(-1., 0., 0.), regions="heater",
    relative_tolerance=.02, force_tolerance=1e-3, moment_tolerance=1e-7,
)
bend = report.loads["bending_moment_y"]
print(report.time, report.element_counts, bend.values, bend.unit)
print(report.area_changes, report.centroid_shifts)
print(bend.absolute_changes, bend.relative_changes, bend.last_two_within_tolerance)
```

정적 해석 결과나 개별 열탄성 단계를 전달할 때는 `sample_index`를 생략합니다. 전체 이력에서는 저장한 입력 인덱스와 물리적 시각이 모두 같아야 합니다. 그 시각까지의 시간 적분 간격은 사용자가 확인합니다. 같은 시각에 서로 다른 인덱스를 쓴 경우에는 개별 정적 단계 결과가 있으면 그 결과를 전달합니다. `report.sections`에는 메시별 단면적·도심·하중이 있습니다. 하중을 해석하기 전에 `report.area_changes`(인접 단면적의 절대 차이, m²)와 `report.centroid_shifts`(도심 사이 거리, m)를 확인합니다. 곡면 경계는 세분화하면서 조금씩 달라질 수 있습니다. 예상 밖의 큰 변화는 형상·선택 영역·길이 단위가 달라졌다는 신호일 수 있습니다.

`force_x`, `tangential_force_z`, `moment_z`, `bending_moment_y`처럼 벡터의 x·y·z 성분을 고를 수 있습니다. 스칼라 축력은 `normal_force`, 비틀림모멘트는 `torsional_moment`입니다. 인접한 두 메시의 차이를 N 또는 N·m로 표시하고, 이를 더 촘촘한 메시의 하중 크기로 나눈 변화율도 제공합니다. 분모가 0이면 변화율은 `None`입니다. 각 쌍의 허용 변화량은 절대 허용오차와 ‘상대 허용오차 × 더 촘촘한 메시의 하중 크기’의 합입니다. 상대 허용오차만 주면 절대 허용분은 0입니다. 해당 성분에 허용오차를 지정했을 때만 통과 여부를 판정합니다. 마지막 두 쌍이 연속으로 통과했는지 보려면 메시가 세 개 이상 필요합니다.

**통과 표시는 계산한 메시 사이의 하중 일치 정도를 나타냅니다.** 형상 진단에는 자동 임계값이 없으므로 형상이 달라져도 하중 판정은 반환됩니다. 실제 하중에 대한 오차의 상한은 알 수 없습니다. 응력이나 변위의 오차에 대해서도 말해 주지 않습니다. 단면 하중은 평형이 정하는 경우가 많기 때문입니다. 주어진 힘으로 당긴 단 있는 막대에서 마지막 두 메시의 단면력은 6e-7만 다른데 최대 응력은 20 % 커집니다([두 메시 비교](../simcase/comparing_two_meshes.md)). 각 변화의 크기만 검사하므로 변화량이 커지거나 부호가 번갈아도 통과할 수 있습니다. 허용오차가 없거나 메시가 세 개 미만이면 `last_two_within_tolerance`는 `None`입니다. 하중이 거의 0이면 작은 분모 때문에 변화율이 매우 커지거나 무한대가 될 수 있습니다. 해당 하중 단위로 절대 허용오차를 정합니다.

선형 온도 구배가 있는 P1 열탄성 봉에서는 요소 안의 일정한 변형률과 절단 위치의 온도 때문에 절단 위치에 따라 요소 길이에 비례하는 오차가 남습니다. 여러 메시가 이 오차를 공유할 수 있습니다. 길이 100 mm인 양단 구속 봉을 73.4 mm에서 자르면 사면체 240개, 1,728개, 6,480개에서 단면력은 모두 −19.36 N입니다. 지지 반력은 −20 N입니다. 메시 간 차이는 0.1% 기준을 통과해도 반력과의 차이는 3.2%입니다. 지지 반력이나 독립적으로 계산한 자유물체의 하중 평형을 함께 확인합니다.

저장소 루트에서 히터 예제를 실행할 수 있습니다. 2차 요소 해석 세 번에 몇 분이 걸릴 수 있습니다.

```sh
python examples/galerkin/section_load_convergence_3d.py
```

| 시각 | 사면체 864 → 4,608 → 11,520개에서 단면 굽힘모멘트 (N·mm) | 인접 메시 변화율 | 가장 촘촘한 메시의 자유물체 평형 잔차 |
|---|---|---|---|
| 전원 차단, 1초 | +0.03151633 → +0.03048039 → +0.03024171 | 3.3987% → 0.7893% | 1.9583% |
| 냉각 후, 2초 | −0.00317428 → −0.00318564 → −0.00323320 | 0.3565% → 1.4711% | 0.0713% |

예제의 모멘트 기준은 상대 2%에 절대 0.0001 N·mm를 더한 값입니다. 차단 시점에는 마지막 쌍만 통과합니다. 냉각 후에는 두 번째 변화가 커져도 두 쌍 모두 통과합니다. 냉각 후 힘의 변화율은 5.5031%와 4.9737%입니다. 두 쌍 모두 1 mN의 절대 허용분을 더해야 통과합니다. 예제는 어떤 쌍에 절대 허용분이 필요했는지 출력합니다. 자유물체 평형 잔차는 같은 메시의 단면과 접합면 모멘트로 계산한 `abs(cut + joint) / abs(joint)`입니다. 두 검사를 함께 보면 메시 해상도에 따른 하중 변화와 평형을 각각 확인할 수 있습니다. [수렴 해석 가이드](../../validation/convergence.md)
