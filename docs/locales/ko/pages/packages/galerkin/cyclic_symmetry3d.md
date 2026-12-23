# 순환 대칭: 한 조각으로 푸는 바퀴

[English](../../../../../packages/galerkin/cyclic_symmetry3d.md) | **한국어**

`galerkin.cyclic_symmetry3d`는 날개 달린 원판이나 플랜지처럼 같은 조각 N개가 축을 둘러싼 물체를 한 조각의 메시로 풉니다.
`solve_cyclic_elasticity_3d`는 정적 변위와 응력을, `solve_cyclic_modes_3d`는 조화 지수별 고유진동수를,
`solve_cyclic_steady_heat_3d`는 정상 온도를 줍니다. 대칭을 쓰면서 근사하는 것은
없습니다. 결과는 조각을 N번 복사해 만든 바퀴 전체의 결과와 같습니다.

```python
import numpy as np

from galerkin.cyclic_symmetry3d import WheelLoad3D, solve_cyclic_elasticity_3d, solve_cyclic_modes_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# One twelfth of a steel ring, radii 0.1 m and 0.2 m, 20 mm thick: x of the box becomes the radius, y the angle.
box = box_mesh(0.1, np.pi / 6, 0.02, 4, 3, 1)
r, angle = 0.1 + box.nodes[:, 0], box.nodes[:, 1]
nodes = np.column_stack((r * np.cos(angle), r * np.sin(angle), box.nodes[:, 2]))
sector = QuadraticMesh3D(Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces))
bore = {(int(n), a): 0.0 for n in sector.boundary["x0"] for a in range(3)}
wheel = dict(cut_faces=("y0", "y1"), sector_count=12, rotation_axis=(0, 0, 1), position=(0, 0, 0),
             youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=bore)

spin = solve_cyclic_elasticity_3d(sector, angular_velocity=1000.0, mass_density=7850.0, **wheel)
print(spin.harmonic_index)                       # [0]: every sector carries the same
at_rest = solve_cyclic_elasticity_3d(sector, wheel_load=WheelLoad3D(body_force_density=(0, -7850 * 9.81, 0)), **wheel)
print(at_rest.harmonic_index)                    # [1]: the weight across the axis of a wheel that does not turn
print(at_rest.displacement.shape)                # (sector, node, xyz), global axes

modes = solve_cyclic_modes_3d(sector, mass_density=7850.0, mode_count=2, **wheel)
for n, copies, frequency in zip(modes.harmonic_index, modes.multiplicity, modes.frequency):
    print(n, copies, frequency)                  # Hz
whole = modes.wheel()                            # merged mesh of all sectors and its real modes
```

## 형상

- `cut_faces=(low, high)`는 두 절단면의 태그입니다. `position`(m)을 지나는 `rotation_axis` 둘레로 오른손 방향 360°/N 회전이 low 면을 high 면으로
  옮기고, 고체는 그 방향으로 두 면 사이에 있어야 합니다.
- 절점은 바퀴 지름의 1e-9 이내로 맞아야 하고 삼각형도 같아야 합니다. 맞지 않는 메시는 어긋난 거리와 함께 거부합니다. 면은 굽어도 됩니다.
- 조각이 축에 닿아도 됩니다. 그때 축 위의 모든 절점은 두 절단면에 함께 속해야 합니다.
- 메시는 `Mesh3D`나 직선 변 `QuadraticMesh3D`입니다. 선형 사면체는 굽힘에서 잠깁니다.

## 조화 지수

α = 2π/N, R을 α만큼의 회전이라 하면, 조각 j의 변위를 그 조각과 함께 돌린 축에서 쓴 값은 다음을 만족하는 성분 w_n의 합입니다.

    w_n(R x) = exp(i n α) R w_n(x)

x는 low 면, R x는 high 면에 있고 n = 0 … N/2입니다. 성분마다 따로 풉니다. 모든 조각에 똑같이 걸리는 하중은 지수 0에만 작용합니다. 지수 0과 N/2는 실수이고,
나머지 지수는 진동수가 같은 바퀴 모드 둘을 뜻합니다(`multiplicity` 2).

**지수가 언제나 절직경 수인 것은 아닙니다.** 지수 n에는 둘레를 따라 n, N − n, N + n, …번 반복하는 파가 모두 들어 있습니다. 조각이 6개면 지수 2에
4번, 8번 반복하는 파도 있습니다.

축 위에서는 지수 0이면 축 방향 변위만, 지수 1이면 가로 방향 변위만 자유롭고, 더 높은 지수에서는 모두 0입니다.

## 하중과 지지

- `traction`, `body_force_density`, `prescribed_displacement`는 [`solve_elasticity_3d`](elasticity3d.md)처럼 메시한 조각에 주며, 복사본마다 함께 돕니다.
  그래서 상수 `body_force_density`는 축을 가로지르는 중력이 **아닙니다**.
- `angular_velocity`(rad/s)와 `mass_density`를 함께 주면 변형 전 위치의 원심력을 더합니다.
- `wheel_load=WheelLoad3D(...)`는 조각마다 다른 하중을 고정된 전역 축으로 더합니다. 모든 조각에 벡터 하나(중력), 조각마다 하나씩 `(N, 3)`, 면력이면
  점과 바깥 법선의 함수도 됩니다. **`angular_velocity`와 함께 주면 이 하중은 바퀴와 함께 돕니다.** 도는 바퀴에 걸리는 중력은 공간에 고정되어 바퀴를 진동시키며, 이 정적
  해석이 다루지 않습니다.
- 한 절단면의 지지는 다른 면의 짝 절점에도 회전해서 작용합니다. 서로 어긋나는 값은 거부합니다.
- 정적 해석은 하중이 걸린 지수에서 강체 운동이 남는 지지를 거부합니다. 모드 해석은 받아들입니다. 강체 운동은 진동수가 정확히 0으로 맨 앞에 오고
  `mode_count`에 들어갑니다.

## 열전도

`solve_cyclic_steady_heat_3d`는 선형 사면체(`Mesh3D`)만 받습니다. `thermal_conductivity`, `prescribed_temperature`, `heat_source_density`,
`inward_heat_flux`, `convection`은 [`solve_steady_heat_3d`](thermal3d.md)와 같되 상수이며 조각마다 반복됩니다. `wheel_load=WheelHeatLoad3D(...)`는
조각마다 다른 열유속과 열원을 더합니다. 조각마다 값 하나를 주거나, 열유속이면 점의 함수를 줄 수 있습니다. 온도는 T_n(R x) = exp(i n α) T_n(x)를 따르고, 축 위에서는
지수 0을 빼고 모두 0입니다. 온도는 고정 온도나 양의 대류로 정해져야 합니다.

## 결과

정적 결과는 첫 축이 조각이고 전역 축을 씁니다. 절단면 절점의 힘은 바퀴 전체의 힘입니다. 모드는 메시한 조각 위의 복소 진폭이며 그 조각의 일반화 질량이
1입니다. 조각 j는 R^j Re(w exp(2πi n j/N))로 움직입니다. `wheel()`은 합친 메시, 조각 절점에서 바퀴 절점으로 가는 대응, 그 위의 값을 돌려줍니다. 이때 모드는
실수이고 바퀴 전체의 일반화 질량이 1입니다. 영역 경계면은 그 메시로 복사하지 않습니다.

## 검증

**판정 기준은 등록했지만 아직 실행하지 않았습니다.** 개발 중에 조각 4개인 고리와 원판을 1차와 2차 메시로 풀어 바퀴 전체의 해와 비교했습니다. 정적 변위는 4e-14,
1차 메시의 진동수는 2e-14, 온도는 온도 범위의 1e-14 이내로 같았습니다. 이는 기존 해석기와 일관된다는 뜻이며, 닫힌 형태의 해에 대한 정확도는 아닙니다.

## 한계

- 열전도율은 상수이며 복사, 자연 대류, 접촉 열저항은 다루지 않습니다.
- 선형 탄성, 작은 변위이며 감쇠가 없습니다. 모드는 멈춘 바퀴의 모드이며 응력 강성화, 회전 연화, 자이로 항이 없습니다. 정적
  해석에도 회전 연화가 없습니다.
- 조각 안의 접촉, 접합, 연결 요소와 육면체, 메시가 서로 다른 절단면은 다루지 않습니다.
- 모드 해석은 절점을 공유하지 않는 부품이 조각 안에 있으면 남는 강체 운동의 수를 알리며 거부합니다. 직선 위의 절점만 공유하는
  두 부품은 경첩이 되므로 역시 거부합니다.
- 아주 가는 바퀴는 반올림 오차의 제한을 받습니다. `relative_rounding_estimate`는 그 오차가 각 진동수를 바꿀 수 있는
  정도를 추정합니다([가는 물체](structural_modes3d.md#가는-물체)). 림 두께가 반지름의 1/1000쯤에서 1 %를 넘어 경고가 나오고, 10 %를 넘으면 거부합니다. 요소를 길게 해도
  나아지지 않습니다.

[구조 모드](structural_modes3d.md) · [탄성](elasticity3d.md) · [부분 구조](substructuring3d.md)
