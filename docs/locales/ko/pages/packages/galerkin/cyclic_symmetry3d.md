# 순환 대칭: 한 조각으로 푸는 바퀴

[English](../../../../../packages/galerkin/cyclic_symmetry3d.md) | **한국어**

`galerkin.cyclic_symmetry3d`는 날개 달린 원판이나 플랜지처럼 같은 조각 N개가 축을 둘러싼 물체를 한 조각의 메시로 풉니다.
`solve_cyclic_elasticity_3d`는 정적 변위와 응력을, `solve_cyclic_modes_3d`는 조화 지수별 고유진동수를,
`solve_cyclic_steady_heat_3d`는 정상 온도를 줍니다. 대칭을 쓰면서 근사하는 것은
없습니다. 결과는 조각을 N번 복사해 만든 바퀴 전체의 결과와 같습니다. 고유진동수와 정적 하중은 JSON 문서로도 풉니다: [`mechanics.cyclic_modes3d`와 `mechanics.cyclic_elasticity3d`](../simcase/mechanics_cyclic3d.md).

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
- 처음부터 그렇게 메시를 만드십시오. 이 저장소의 3D 메시 생성기 meshloom으로는 시험한 조각 6개 가운데 절단면이 맞은 것이 없었습니다. 두 절단선을 똑같이 나눈 2D 메시를
  밀어 올린 것은 절점 번호를 축에서 가까운 순서로 매겨 각기둥이 똑같이 잘리게 했을 때 무작위 조각 150개에서 모두 맞았고, 문서가 이렇게 합니다. Gmsh에서는
  [이 예](../simcase/mechanics_cyclic3d.md)처럼 `setPeriodic`을 쓰십시오.
- 각 쪽에 태그 여러 개를 튜플로 주어도 됩니다. 다른 바깥 면도 이웃 조각에 닿으면, 메시가 맞든 맞지 않든, 틈처럼 벌어진 채로 남으며, `OpenCutWarning`(문서에서는 `W-OPEN-CUT`)이 그 태그를 알립니다. 대개 절단면의 일부를
  빠뜨린 것입니다.
- 조각이 축에 닿아도 됩니다. 그때 축 위의 모든 절점은 두 절단면에 함께 속해야 합니다.
- 메시는 `Mesh3D`나 직선 변 `QuadraticMesh3D`입니다. 선형 사면체는 굽힘에서 잠깁니다. 지나치게 뻣뻣하면 모드 해석이 `LockingWarning`으로 알립니다.

## 조화 지수

α = 2π/N, R을 α만큼의 회전이라 하면, 조각 j의 변위를 그 조각과 함께 돌린 축에서 쓴 값은 다음을 만족하는 성분 w_n의 합입니다.

    w_n(R x) = exp(i n α) R w_n(x)

x는 low 면, R x는 high 면에 있고 n = 0 … N/2입니다. 성분마다 따로 풉니다. 모든 조각에 똑같이 걸리는 하중은 지수 0에만 작용합니다. 지수 0과 N/2는 실수이고,
나머지 지수는 진동수가 같은 바퀴 모드 둘을 뜻합니다(`multiplicity` 2).

**지수가 언제나 절직경 수인 것은 아닙니다.** 지수 n에는 둘레를 따라 n, N − n, N + n, …번 반복하는 파가 모두 들어 있습니다. 조각이 6개면 지수 2에
4번, 8번 반복하는 파도 있습니다. 모드의 `nodal_diameters()`는 각 형상을 지배하는 수와 그 몫을 줍니다. 날개가 저마다 움직이는 모드는 몫이 작고 하나로 정해지는 수가
없습니다.

축 위에서는 지수 0이면 축 방향 변위만, 지수 1이면 가로 방향 변위만 자유롭고, 더 높은 지수에서는 모두 0입니다.

## 하중과 지지

- `traction`, `body_force_density`, `prescribed_displacement`는 [`solve_elasticity_3d`](elasticity3d.md)처럼 메시한 조각에 주며, 복사본마다 함께 돕니다.
  그래서 상수 `body_force_density`는 축을 가로지르는 중력이 **아닙니다**.
- 하중이 하나도 없는 정적 풀이는 0을 내고 `NoLoadWarning`으로 알립니다.
- `angular_velocity`(rad/s)와 `mass_density`를 함께 주면 변형 전 위치의 원심력을 더합니다.
- `wheel_load=WheelLoad3D(...)`는 조각마다 다른 하중을 고정된 전역 축으로 더합니다. 모든 조각에 벡터 하나(중력), 조각마다 하나씩 `(N, 3)`, 면력이면
  점과 바깥 법선의 함수도 됩니다. **`angular_velocity`와 함께 주면 이 하중은 바퀴와 함께 돕니다.** 도는 바퀴에 걸리는 중력은 공간에 고정되어 바퀴를 진동시키며, 이 정적
  해석이 다루지 않습니다.
- 한 절단면의 지지는 다른 면의 짝 절점에도 회전해서 작용합니다. 서로 어긋나는 값은 거부합니다.
- 정적 해석은 하중이 걸린 지수에서 강체 운동이 남는 지지를 거부합니다. 모드 해석은 받아들입니다. 강체 운동은 진동수가 정확히 0으로 맨 앞에 오고
  `mode_count`에 들어갑니다.

## 미리 걸린 하중 아래의 진동

`solve_cyclic_modes_3d`는 `angular_velocity`, `traction`, `body_force_density`, `temperature`(절점마다 K, `stress_free_temperature`와
`linear_expansion_coefficient`와 함께)를 받습니다. 그 정적 응력이 바퀴를 뻣뻣하게도 무르게도 합니다. 강성 K, 그 응력의 행렬 K_σ, 회전 연화
K_c = Ω²(축에 수직인 질량)에 대해 모든 조화 지수에서

    (K + K_σ − K_c) w = ω² M w

```python
hot = solve_cyclic_modes_3d(sector, mass_density=7850.0, mode_count=2, angular_velocity=300.0, **wheel)
print(hot.frequency, hot.coriolis_shift, hot.relative_coriolis_size)
```

- 하중은 모든 조각에서 반복되며 조각과 함께 돌려 놓입니다. 면력은 바퀴가 진동하는 동안 방향을 유지합니다. `WheelLoad3D`는 거부합니다.
- `prestress_displacement`는 정적 상태의 다른 지지(모두 0)를 줍니다. 결과의 `displacement`는 정적 변위입니다.
- **진동수에는 코리올리 힘이 없습니다.** 코리올리 힘은 한 지수에서 회전 방향으로 도는 파동과 그 반대로 도는 파동을 가릅니다. `coriolis_shift`(Hz)가 그 1차
  변화이며, `[..., 0]`은 조각에서 조각으로 위상이 축에 대해 양의 방향으로 가는 파동, `[..., 1]`은 반대 파동의 값입니다. 진동수에 더하십시오. 첫째 파동에서 절직경 n개는
  그 방향으로 돌지만 N − n개는 반대로 돕니다. 서로 가까운 모드는 요청한 것보다 위의 모드까지 함께 다루며,
  그럴 수 없으면 nan을 주고 경고합니다. 2차 항은 K_σ와 K_c처럼 Ω²으로
  커지며, `relative_coriolis_size`는 그 규모일 뿐 값도 한계도 아닙니다. **그래서 축에 수직인 운동에서는 Ω²에 따른 변화가 이 항 없이는 부호까지 틀릴 수 있고, 평평한 원판처럼 축만
  따르는 운동에서는 맞습니다.** 원뿔이나 기울어진 날개의 모드는 대부분 두 방향으로 움직입니다. 둘 가운데 하나가 1 %를 넘으면 `CoriolisWarning`이 나옵니다. 그때는 바퀴 전체 `modes.wheel().mesh`에
  [`solve_rotating_modes_3d`](rotating_modes3d.md)를 쓰십시오.
- **거부:** 요청하지 않은 지수까지 포함해 어느 지수에서든 바퀴를 좌굴시킨 하중, 요청한 지수의 임계 속도를 넘는 속도(코리올리 항이 있어야 답이 있음, **다른 지수의 임계 속도는 확인하지 않음**), 축에
  수직으로 움직이거나 기울 수 있는 채로 도는 바퀴. 모드의 탄성 강성이 10 % 아래로 남으면 `NearBucklingWarning`이 나옵니다.
- 정적 변위는 작아야 합니다. 0.01 rad나 변형률 0.01을 넘으면 `LargeStaticDeformationWarning`이 나옵니다.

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

판정 기준은 실행 전에 정했습니다. 시험은 `tests/galerkin/test_cyclic_symmetry3d.py`와 `test_cyclic_symmetry_blade3d.py`입니다. 가장 큰 상대 오차는 다음과 같습니다.

| 경우 | 기준 | 측정값 |
|---|---|---|
| 조각 2, 3, 5, 6개인 고리와 원판의 모든 진동수, 바퀴 전체와 비교 | 1e-12 | 9.5e-15 |
| 되살린 모드를 바퀴 전체의 식에 넣은 잔차 / 정규 직교성 | 1e-12 / 1e-9 | 2.1e-15 / 2.9e-15 |
| 정적 하중, 바퀴 전체와 비교: 변위 / 응력 / 반력 | 1e-9 / 1e-8 / 1e-9 | 3.7e-14 / 3.0e-14 / 1.4e-13 |
| 비대칭 날개가 달린 조각 7개, 한 번만 실행: 지수 2의 잔차 / 날개 하나에 준 하중의 변위 | 1e-9 / 1e-9 | 3.2e-16 / 9.3e-14 |
| 평면 변형률 고리와 원판의 면내 진동수, 닫힌 형태의 해, 지수 0~3 | 1e-3, 차수 ≥ 1.7 | 2.3e-4, 차수 ≥ 2.2 |
| 회전하는 원판, 닫힌 형태의 해, 구멍이 있는 것과 없는 것, 평면 변형률과 얇은 판 | 7e-3, 차수 ≥ 1.7 | 5.6e-3, 차수 ≥ 1.8 |
| 림의 조화 열유속, 닫힌 형태의 해, 한 바퀴에 파동 1개 | 1e-2, 차수 ≥ 1.7 | 5.2e-4, 차수 1.75 |
| 같은 문제에서 파동 2개와 7개 | 1e-2, 차수 ≥ 1.7 | 충족하지 못함, 아래 참고 |

한 단계 더 고운 메시에서 회전하는 원판의 오차는 1.4e-3 이내입니다.

**등록했으나 충족하지 못함:** 림을 따라 파동이 2개와 7개인 열유속의 해는 차수 1.7로 1 % 이내까지 수렴해야 했다. 파동 2개는 차수 1.31로 0.12 %,
7개는 차수 1.23으로 2.2 %였다. 등록한 메시는 평면 안에서만 고와지고 축 방향은 두께 0.1인 한 칸 그대로여서 사면체가 갈수록 길쭉해졌다. 같은
메시로 따로 조립한 바퀴 전체의 오차도 6e-15 이내로 같으므로 순환 대칭에서 생긴 오차가 아니다. 두께도 칸과 함께 줄이면(결과를 본 뒤 고른 메시) 차수는 2.00과 1.94, 오차는 0.05 %와 0.97 %였다.
**두께 방향도 함께 세분하십시오.** 평면만 고와지고 한 층이 두꺼운 채로 남으면 차수를 거의 하나 잃습니다.

미리 걸린 하중 아래의 모드(`tests/galerkin/test_cyclic_modes_preload3d.py`, `test_cyclic_modes_preload_blade3d.py`), 가장 큰 상대 오차:

| 사례 | 기준 | 측정 |
|---|---|---|
| 2, 3, 5, 6조각의 도는 바퀴의 모든 ω²과 바퀴 전체, 가장 낮은 값이 30 % 넘게 변하는 속도에서 | 1e-10 | 1.1e-12 |
| 고르지 않은 온도와 면력 아래 가장 낮은 진동수 8개와 바퀴 전체의 `solve_prestressed_modes_3d` | 1e-8 | 2.2e-13 |
| 비대칭 날개가 있는 7조각, 돌면서 뜨거움, 한 번만 실행: 가장 낮은 14개 | 1e-9 | 3.7e-13 |
| 진동수 더하기 `coriolis_shift`와 `solve_rotating_modes_3d`: 차이의 Ω에 대한 차수 | ≥ 1.9 | 2.04 |
| 여섯 개의 돌출이 지수 0의 쌍을 0~2 % 가르는 원판: 진동수 더하기 `coriolis_shift`, 같은 비교 | 5e-4 | 6.5e-5 |
| `mode_count`가 자른 쌍: 쌍 전체로 구한 변화와 비교 | 1e-9 | 그 아래 |
| 얇은 원판의 회전, 절직경 2와 3, 절원 없음: ω²의 변화를 Lamb과 Southwell의 막 값으로 나눔 | ≥ 0.98 | 0.998 |
| 같은 것, 굽힘 진동수의 8배에서, 절원 0과 1개 | 0.05 | 0.038 |
| 둘레를 고정하고 좌굴까지 데운 원판과 14.682 D/(h R²) | 3e-2 | 1.0e-2 |

24조각 가운데 하나로는 1.8 s, 바퀴 전체로는 모드 20개에 9.8 s 걸렸습니다(절점 8,160개, 스레드 하나). 얇고 평평한 원판은 조각이 좁아야 합니다. 12조각에서는 마지막
사례의 좌굴 온도가 2.7배로 나왔고, 36조각에서는 5 %, 60조각에서는 1 % 벗어났습니다.

코드에 일부러 결함을 넣어 보았습니다. 이음매에서 뒤집은 위상, 빠진 회전, 두 번 센 절단면의 하중이나 질량, 축이나 지수 N/2의 잘못된 처리, 틀린 푸리에 계수, 세지 않은
분리된 부품은 모두 시험에 걸렸습니다. 같은 진동수의 모드를 놓쳤는지 확인하는 검사는 한 조각에 똑같은 블록 24개를 넣어도
필요한 적이 없었습니다. 그 시험은 탐색이 모드 하나를 빠뜨리게 만듭니다. 위상을 모든 곳에서 뒤집으면 지수의 이름만 바뀌므로 결함이 아닙니다.

## 한계

- 열전도율은 상수이며 복사, 자연 대류, 접촉 열저항은 다루지 않습니다.
- 선형 탄성, 작은 변위이며 감쇠가 없습니다. 모드에서 코리올리 힘은 추정만 합니다. 정적 해석에는 회전 연화가 없습니다.
- `solve_cyclic_elasticity_3d`에는 열변형이 없습니다. 모드는 미리 걸린 하중으로 온도를 받습니다.
- 조각 안의 접촉, 접합, 연결 요소와 육면체, 메시가 서로 다른 절단면은 다루지 않습니다.
- 모드 해석은 절점을 공유하지 않는 부품이 조각 안에 있으면 남는 강체 운동의 수를 알리며 거부합니다. 직선 위의 절점만 공유하는
  두 부품은 경첩이 되므로 역시 거부합니다.
- 아주 가는 바퀴는 반올림 오차의 제한을 받습니다. `relative_rounding_estimate`는 그 오차가 각 진동수를 바꿀 수 있는
  정도를 추정합니다([가는 물체](structural_modes3d.md#가는-물체)). 림 두께가 반지름의 1/1000쯤에서 1 %를 넘어 경고가 나오고, 10 %를 넘으면 거부합니다. 요소를 길게 해도
  나아지지 않습니다.

[구조 모드](structural_modes3d.md) · [탄성](elasticity3d.md) · [부분 구조](substructuring3d.md)
