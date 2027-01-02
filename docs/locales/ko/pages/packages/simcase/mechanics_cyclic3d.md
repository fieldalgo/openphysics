# 한 조각으로 푸는 바퀴 (`mechanics.cyclic_modes3d`, `mechanics.cyclic_elasticity3d`)

[English](../../../../../packages/simcase/mechanics_cyclic3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.cyclic_modes3d`는 날개 달린 원판처럼 축 둘레에 똑같은 조각 N개로 된 물체의 고유진동수를 조각 하나의 메시로 구합니다.
멈춰 있을 때와 여러 회전수에서, 모든 조각에 똑같이 걸리는 하중과 온도 상승을 넣어 풉니다. [`mechanics.cyclic_elasticity3d`](#static-loads)는 그런 물체의 정적 변위와 응력을, 조각마다 다른 하중에서도 구합니다. 대칭 때문에 잃는 정확도는 없습니다. 결과는 조각을
N번 복사해 만든 바퀴 전체의 결과와 같습니다. 방법과 한계는 [`galerkin.cyclic_symmetry3d`](../galerkin/cyclic_symmetry3d.md)에 있습니다.
Studio는 이 두 유형을 열지 않습니다.

예제 [`cyclic_fan_modes.json`](../../../../../../examples/simcase/cyclic_fan_modes.json)은 팬의 9분의 1입니다. 허브에 날개가 하나 있고,
날개는 아랫면에서 4 mm 위에서 시작합니다.

```json
{
  "openphysics": "0.3",
  "name": "Fan of nine blades from one sector, at rest and spinning",
  "geometry": {"version": 1, "components": {
    "plan": {
      "dimension": "2d", "depth": null, "length_unit": "mm",
      "domain": {"xmin": -10, "xmax": 110, "ymin": -10, "ymax": 110},
      "background": {"material": null},
      "features": [
        {"name": "hub", "type": "polygon", "material": "steel",
         "points": [[15.320889, 12.855752], [18.793852, 6.840403], [20.0, 0.0], [50.0, 0.0], [46.984631, 17.101007], [38.302222, 32.13938]],
         "edges": ["bore1", "bore2", "start", "rim1", "rim2", "end"]},
        {"name": "blade", "type": "polygon", "material": "steel",
         "points": [[43.312228, 12.571829], [94.995323, 31.382936], [92.943202, 37.021092], [41.260108, 18.209984]]}],
      "boundary_tags": [{"tag": "bore", "select": {"boundary": {"any": ["hub.bore1", "hub.bore2"]}}}]},
    "sector": {
      "dimension": "3d", "length_unit": "mm",
      "domain": {"xmin": -10, "xmax": 110, "ymin": -10, "ymax": 110, "zmin": 0, "zmax": 14},
      "background": {"material": null},
      "features": [{"name": "sector", "type": "layers", "z0": 0, "layers": [
        {"name": "foot", "thickness": 4, "footprint": "plan", "map": {"hub": "steel", "blade": null}},
        {"name": "blades", "thickness": 10, "footprint": "plan", "map": {"hub": "steel", "blade": "steel"}}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"fan": {
    "type": "mechanics.cyclic_modes3d",
    "sector_count": 9,
    "rotation_axis": [0, 0, 1],
    "position": ["0 mm", "0 mm", "0 mm"],
    "supports": {"bore": "fixed"},
    "angular_velocity": {"unit": "rpm", "values": [0, 6000, 12000]},
    "mode_shape_speed": "12000 rpm",
    "mode_count": 3,
    "element_order": 2}},
  "mesh": {"element_size": "10 mm"}
}
```

```sh
python -m simcase run examples/simcase/cyclic_fan_modes.json -o fan
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/cyclic_fan_modes.json"))
result.frequency[2, 1]        # 12000 rpm, 조화 지수 1의 Hz: 1825.0, 2538.1, 9319.2
wheel = result.wheel()        # 아홉 조각을 합친 메시와 실수 모드
```

실행하면 `W-CORIOLIS-LEFT-OUT` 경고가 나옵니다. 12000 rpm에서는 이 진동수에 들어 있지 않은 코리올리 힘이 값을 약 5 % 바꿀 수 있다는
뜻입니다([아래](#speed-and-the-coriolis-force)). 10 mm 메시는 빨리 돌도록 고른 것입니다.
[`cyclic_heated_ring_modes.json`](../../../../../../examples/simcase/cyclic_heated_ring_modes.json)은 둘레를 고정한 3 mm 두께의 고리입니다. 30 K 오르면
가장 낮은 진동수가 846 Hz에서 700 Hz로 내려가고, 80 K와 100 K 사이에서 좌굴하며, 좌굴한 경우는 거부합니다.

<a id="the-sector"></a>
## 조각

기하 블록에는 구성 요소가 둘 있습니다. 축 방향으로 본 조각의 `2d` 밑그림과, 모든 층에서 그 밑그림을 부르는 `layers` 피처 하나로 된 `3d`
구성 요소입니다. 층의 `map`은 그 높이에서 어느 영역이 어떤 재료로 차 있는지 정합니다. 그래서 두꺼운 허브, 얇은 웹, 림, 높이와 재료가 다른
날개를 만들 수 있습니다.

**절단면의 이름은 주지 않습니다.** 축에서 보아 고체가 축을 지나는 두 평면 사이의 360/`sector_count`도를 채워야 합니다. 면은 실행이 찾습니다.
`rotation_axis`의 방향으로 고체가 시작하는 쪽이 `cut_low`, 끝나는 쪽이 `cut_high`이고, 둘을 똑같이 메시로 나눕니다. 요약의 `cut`에 시작
각도, 이어지는 넓이, 그 위의 절점 수가 있습니다. 넓이가 생각한 값과 맞는지 확인하십시오. 다음은 잰 값을 알리며 거부합니다.

- 다른 각도. 맞는 좌표를 메시지에 적습니다. 각도는 0.00006도까지 맞아야 하므로 좌표를 일곱 자리 이상으로 주십시오.
- 절단 평면을 넘어가거나, 평면에 점으로만 닿는 고체.
- 윤곽이나 층이나 재료가 서로 다른 두 절단면.
- 절단면에 준 지지와 하중.

| 면 | 이름 |
|---|---|
| 맨 아래와 맨 위 | `z0`, `z1` |
| 예제의 날개 아랫면처럼 중간 높이에서 열린 면 | `void` |
| 옆면 | 밑그림의 `boundary_tags`, 없으면 `outer` |

**이렇게 만들 수 없는 것:** 굽은 절단면, 따라서 두 조각 사이의 평면 너머로 기울거나 휜 날개. 비틀리거나 두께가 변하는 날개처럼 곧게 선 층으로
되지 않은 모든 형상. CAD 파일의 조각. 둥근 옆면은 다각형이 됩니다. 밑그림의 `circle`은 메시 생성기가 나누지만, `path`의 호는 x축이나 y축을 따르지 않는
절단 평면에서 끝날 수 없으므로 보어와 림은 다각형으로 그리십시오. 그 밖의 조각은 직접 만든 메시로 푸십시오. [문서에서 파일로](mesh_file.md#바퀴의-한-조각) 읽거나 Python에서 씁니다.

### 직접 만든 메시를 Python에서

`solve_cyclic_modes_3d`는 두 절단면의 절점과 삼각형이 360/N도 돌렸을 때 똑같은 사면체 메시면 무엇이든 받습니다. 면은 굽어도 됩니다. 문서도 같은 파일을 읽습니다: [`geometry.mesh_file`](mesh_file.md#바퀴의-한-조각). 메시 생성기에
그렇게 하라고 알려야 하며, Gmsh에서는 `setPeriodic`입니다. 다음은 20도 비틀린 조각입니다.

```python
import math
import gmsh
from galerkin import read_msh
from galerkin.cyclic_symmetry3d import solve_cyclic_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

count, height, twist = 12, 0.04, math.radians(20)
angle = 2 * math.pi / count
c, s = math.cos(angle), math.sin(angle)
gmsh.initialize()
geo, mesh = gmsh.model.geo, gmsh.model.mesh
centre = geo.addPoint(0, 0, 0)
a, b, d, e = (geo.addPoint(r * math.cos(t), r * math.sin(t), 0, 0.012) for r, t in ((0.05, 0), (0.1, 0), (0.1, angle), (0.05, angle)))
loop = [geo.addLine(a, b), geo.addCircleArc(b, centre, d), geo.addLine(d, e), geo.addCircleArc(e, centre, a)]
foot = geo.addPlaneSurface([geo.addCurveLoop(loop)])
top, body, low, rim, high, bore = (tag for _dim, tag in geo.twist([(2, foot)], 0, 0, 0, 0, 0, height, 0, 0, 1, twist))
geo.synchronize()
mesh.setPeriodic(2, [high], [low], [c, -s, 0, 0, s, c, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1])    # low을 360/N 돌리면 high
for name, faces in {"low": [low], "high": [high], "bore": [bore], "rest": [foot, top, rim]}.items():
    gmsh.model.addPhysicalGroup(2, faces, name=name)                                     # 바깥 면은 모두 이름이 필요
gmsh.model.addPhysicalGroup(3, [body], name="steel")
mesh.generate(3)
mesh.setOutwardOrientation(body)
gmsh.write("sector.msh")
gmsh.finalize()

sector = QuadraticMesh3D(read_msh("sector.msh"))                                         # 미터
modes = solve_cyclic_modes_3d(
    sector, cut_faces=("low", "high"), sector_count=count, rotation_axis=(0, 0, 1), position=(0, 0, 0),
    youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0, mode_count=2,
    prescribed_displacement={(int(n), axis): 0.0 for n in sector.boundary["bore"] for axis in range(3)})
print(modes.frequency)                                                                   # Hz (조화 지수, 모드)
```

<a id="keys"></a>
## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | [`mechanics.modes3d`](mechanics_modes3d.md)와 같음. 온도 상승을 주면 `.linear_expansion_coefficient`도 필요 |
| `physics.<name>.sector_count` | 필수: 조각 수 N, 2–2000 |
| `physics.<name>.rotation_axis` | 필수: `[0, 0, 1]` 또는 `[0, 0, -1]`. 오른손 법칙에 따른 회전 방향. [메시 파일](mesh_file.md)이면 아무 방향 |
| `physics.<name>.position` | 필수: 축 위의 한 점, 단위 포함 |
| `physics.<name>.supports` | `{면: "fixed" \| "roller"}`, 모든 조각에 똑같이. 없으면 바퀴는 자유. 롤러에는 x, y, z 중 하나에 수직인 면이 필요 |
| `physics.<name>.angular_velocity` | 회전수 하나 또는 `{"unit": "rpm", "values": [...]}`로 서로 다른 1–100개, 모두 0 이상. 없으면 멈춘 상태 |
| `physics.<name>.temperature_rise` | 응력이 없는 온도보다 고르게 오른 온도(K) 하나 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md)와 같은 정적 하중. 그린 조각에 주며 **다른 조각에서는 함께 돌아갑니다**. 그래서 축에 수직인 힘 밀도는 중력이 아님 |
| `physics.<name>.prestress_supports` | 정적 상태의 다른 지지 |
| `physics.<name>.harmonic_indices` | 0부터 N/2까지의 지수 목록. 없으면 모두 |
| `physics.<name>.mode_count` | 필수: 조화 지수마다 가장 낮은 모드 수, 1–100. 강체 운동도 세며 진동수는 0 |
| `physics.<name>.mode_shape_speed` | 회전수 중 하나: 그 회전수의 형상을 저장. 회전수가 하나면 늘 저장 |
| `physics.<name>.element_order` | 필수: `1` 또는 `2`. 선형 사면체는 굽힘에서 잠기므로 날개와 원판에는 `2` |
| `mesh.element_size` | 필수. 층마다 높이 방향 셀이 적어도 하나 |

<a id="harmonic-index-and-nodal-diameters"></a>
## 조화 지수와 절직경

모드는 0부터 N/2까지의 조화 지수 n별로 나옵니다. 이웃 조각은 360·n/N도의 위상 차로 똑같이 움직입니다. 0과 N/2가 아닌 지수의 진동수는 바퀴 모드 둘을
나타냅니다(`multiplicity` 2).

**지수는 절직경 수가 아닙니다.** 지수 n에는 절직경이 n, N − n, N + n, …개인 모드가 들어 있습니다(`possible_nodal_diameters`). 조각이 3개인 원판에서는 절직경
1, 2, 4, 5개인 모드가 모두 지수 1에 있습니다. `nodal_diameters`는 축 둘레의 원에서 반지름, 원주, 축 방향 운동을 보아 형상을 지배하는 수이고,
`nodal_diameter_share`는 그 몫입니다. 몫이 0.8보다 작으면 `null`입니다. 예제의 팬처럼 날개가 저마다 움직이는 모드는 늘 그렇습니다. 모든 수가 비슷하게
들어 있기 때문입니다.

<a id="speed-and-the-coriolis-force"></a>
## 회전수와 코리올리 힘

진동수는 바퀴와 함께 도는 좌표계의 값입니다. 원심력의 응력과 회전 연화는 들어 있고 **코리올리 힘은 들어 있지 않습니다**. 그것이 얼마나 중요한지는
요약이 모드마다 알립니다.

- `coriolis_shift`: 회전수의 1차까지의 변화, 한 쌍의 두 파동에 하나씩. `with_rotation`은 절직경이 회전 방향으로 바퀴를 도는 파동입니다. 절직경 수가
  하나로 정해지지 않는 모드에는 그 대신 `phase_with_rotation`이 있습니다. 조각마다 바로 뒤 조각의 운동을 뒤따라 하는 파동입니다. 저장한 배열은 늘 이 위상 순서이며,
  이때 절직경 N − n개는 회전과 반대로 돕니다.
- `relative_coriolis_size`: 2차 항의 크기 규모. 그 값도 한계도 아닙니다.

둘 중 하나가 1 %를 넘으면 `W-CORIOLIS-LEFT-OUT`이 나옵니다. 평평한 원판처럼 축을 따라 움직이는 모드는 영향이 없고, 축에 수직으로 움직이는 모드는 영향을
받습니다. 그때는 바퀴 전체를 [`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md)로 푸십시오. 임계 회전수도 거기서 구합니다.

어느 지수에서든 바퀴를 좌굴시킨 하중에는 결과가 없고, 요청한 지수의 임계 회전수보다 빠른 회전수도 그렇습니다. 목록에 그런 회전수가 있으면 그 행은 이유와 함께
`null`이고 `W-SPEED-REFUSED`가 그것을 알리며, 다른 회전수의 결과는 그대로입니다. 결과가 있는 회전수가 하나도 없으면 실행을 거부합니다. 하중이 어떤 모드의
탄성 강성을 10 %보다 적게 남기면 `W-NEAR-BUCKLING`이 나옵니다.

<a id="results"></a>
## 결과

결과 형식은 `mechanics.cyclic_modes3d-result-v1`입니다. `summary.json`에 표 `speeds`가 있고 그 안에 `harmonic_indices`, 다시 그 안에 `modes`가 있습니다. 회전수마다
따로 정렬하므로 **두 회전수에서 같은 자리가 같은 모드라는 보장은 없습니다**. `fields.npz`에는 조각의 메시와 다음이 있습니다.

- `angular_velocity` (회전수,), `harmonic_index`와 `multiplicity` (지수,)
- `frequency`, `relative_coriolis_size`, `nodal_diameters`, `nodal_diameter_share` (회전수, 지수, 모드)와 `coriolis_shift` (…, 2). 값이 없으면 nan
- `mode_shape_speed`에서 조각의 복소 `mass_normalized_displacement` (지수, 모드, 절점, 3), `relative_residual`, 정적 `displacement` (절점, 3)

`build_cyclic_sector(document)`는 메시를 주고, `solve_cyclic_modes3d(document, mesh)`는 그 위에서 `run`과 비트까지 같은 결과를 냅니다. 다른 조각의 메시는
거부합니다([견주는 것](thermal_steady3d.md#문서와-견주는-것)).

<a id="static-loads"></a>
## 정적 하중

`mechanics.cyclic_elasticity3d`는 같은 기하와 `sector_count`, `rotation_axis`, `position`, `traction`, `gauge_pressure`, `body_force_density`,
`element_order`, `mesh`를 받습니다. `angular_velocity`는 회전수 하나이며 원심력을 더합니다. `mass_density`는 그때만 필요합니다. `supports`는 필수이고
바퀴를 축 둘레로 도는 것까지 막아야 합니다. 롤러만으로는 안 됩니다. 열변형률은 없습니다. 조각마다 다른 하중은 다음 두 키로 줍니다.

| 키 | 뜻 |
|---|---|
| `physics.<name>.wheel_traction.<면>` | `{"all": [x, y, z]}`이면 모든 조각의 그 면에 같은 벡터, `{"0": [x, y, z], "4": …}`이면 번호로 고른 조각에만. 나머지에는 하중이 없음 |
| `physics.<name>.wheel_body_force_density` | 힘 밀도도 마찬가지. 축에 수직인 무게는 강철에서 `{"all": ["0 N/m^3", "-77 kN/m^3", "0 N/m^3"]}` |

이 벡터는 문서의 고정된 축을 따르고, `traction`과 `body_force_density`는 조각에서 조각으로 돌아갑니다. 조각 0은 그린 조각이고 번호는 `rotation_axis`의 방향으로
늘어납니다. **`angular_velocity`가 있으면 이 하중은 바퀴와 함께 돕니다.** 무게처럼 공간에 고정된 힘은 도는 바퀴를 진동시키며, 이 정적 결과는 그것을 다루지 않습니다. 요약도 그렇게
알립니다.

[`cyclic_fan_blade_force.json`](../../../../../../examples/simcase/cyclic_fan_blade_force.json)은 6000 rpm으로 돌면서 날개 하나에 200 kPa의 압력을 받는 팬입니다.

```json
"physics": {"fan": {
  "type": "mechanics.cyclic_elasticity3d",
  "sector_count": 9,
  "rotation_axis": [0, 0, 1],
  "position": ["0 mm", "0 mm", "0 mm"],
  "supports": {"bore": "fixed"},
  "angular_velocity": "6000 rpm",
  "wheel_traction": {"face": {"0": ["-68 kPa", "188 kPa", "0 kPa"]}},
  "element_order": 2}}
```

가장 큰 변위 0.051 mm(2.8 mm 요소에서는 0.054 mm)와 가장 큰 폰 미제스 응력 29.9 MPa는 조각 0에 있습니다. **이 응력에는 끝이 없습니다.** 날개 뿌리의 날카로운
모서리에 있어 5, 3.5, 2.8 mm 요소에서 42, 43, 52 MPa입니다. 모서리를 둥글게 하거나 날개 중간의 응력을 읽으십시오. 열 절점 사면체의 응력은 요소 평균입니다.

결과 형식은 `mechanics.cyclic_elasticity3d-result-v1`입니다. 배열의 첫 축은 조각이고 값은 문서의 축을 따릅니다. `displacement`, `applied_force`, `reaction_force` (조각, 절점, 3),
`stress` (조각, 사면체, 3, 3), `von_mises_stress` (조각, 사면체)입니다. 절단면의 절점에서는 두 조각이 모두 바퀴 전체의 힘을 적으므로 조각끼리 더하지 마십시오. 바퀴의 합과 축에 대한
모멘트는 요약에 있습니다. 이 배열의 값이 5천만 개를 넘으면 거부합니다. `simcase.solve_cyclic_elasticity3d(document, mesh)`는 `build_cyclic_sector`의 메시에서 풉니다.

<a id="accuracy-and-cost"></a>
## 정확도와 비용

진동수는 메시를 잘게 할수록 정확한 값으로 내려갑니다. 반지름 방향의 셀이 가장 중요합니다. 반지름이 두께의 10–50배인 고정 원판을 열 절점 사면체로, 반지름
100 mm에 5–20 mm 셀로 풀었을 때 진동수는 0.2–3.5 % 높았고 좌굴 온도는 6 %까지 어긋났습니다. 반지름 방향 셀이 서너 개뿐이면 오차가 9–22 %와
18–46 %였고, **이를 알리는 경고는 없습니다**. 셀 수는 요약의 `cut.cells_along_radius`에 있습니다. `element_order: 1`에서는 그런 원판의 진동수가 2–78배 높았고 매번 `W-P1-LOCKING`이 나왔습니다.

예제 팬의 다섯 지수 모두를 한 회전수에서, 열 절점 사면체, BLAS 스레드 하나, Linux 컨테이너. 메모리는 프로세스의 최댓값입니다.

| `element_size` | 조각의 절점 수 | 시간 | 메모리 | 지수 0의 가장 낮은 진동수 |
|---|---|---|---|---|
| 10 mm | 590 | 1.1 s | 0.17 GB | 1800 Hz |
| 6 mm | 2,357 | 8.6 s | 0.42 GB | 1770 Hz |
| 4 mm | 4,579 | 43 s | 1.1 GB | 1761 Hz |
| 3 mm | 12,467 | 307 s | 4.4 GB | 1752 Hz |

하중이 없으면 가장 작은 경우가 1.1 s 대신 0.7 s 걸렸습니다. 하중이 있으면 회전수마다 바퀴의 모든 지수에서, 요청하지 않은 지수에서도 좌굴을 확인합니다. 그래서 지수 1만 풀어도
43 s 중 20 s가 걸렸고, `harmonic_indices`는 멈춘 상태에서 가장 많이 줄여 줍니다.

절점이 15,000개를 넘거나, 회전수와 지수와 절점 수로 보아 한 시간쯤 넘게 걸릴 문서는 풀기 전에 거부하며, 통과할 크기를 알려 줍니다.

<a id="validation"></a>
## 검증

기준은 코드보다 먼저 2026-12-24에 정했습니다. 시험은 `tests/simcase/test_mechanics_cyclic3d.py`와 `test_cyclic_sector.py`입니다. Linux, Python 3.12.

| 확인 | 기준 | 측정 |
|---|---|---|
| 두 예제와 문서 셋을 더해 엔진을 직접 부른 결과와 비교 | 배열이 같음 | 같음 |
| 조각 2–40개의 무작위 조각 200개, 빈 곳과 구멍, 재료 둘, 층 1–3개: 절단면이 맞는 메시 | 거부 4개 이하 | 거부 없음 |
| 그 메시의 부피와 다각형 | 1e-9 | 6.4e-11 |
| 바퀴 셋을 `solve_prestressed_modes_3d`로 통째로 풂, 상온과 가열: 가장 낮은 진동수 12개 | 1e-8 | 1.3e-14 |
| 평면 변형률 고리, 차수 0–4, 닫힌 식 | 1e-2, 메시와 함께 줄어듦 | 1.3e-4, 줄어듦 |
| 평면 변형률 고리와 얇은 판의 `nodal_diameters`, 조각 3, 5, 48개, 닫힌 식에서 그 진동수를 가진 차수와 비교 | 모든 모드, 몫 ≥ 0.95 | 모든 모드, 몫 ≥ 0.99 |
| 다른 단위, 돌리고 옮긴 조각 메시 | 1e-9 | 2.3e-12 |
| 무작위 바퀴 40개의 `W-CORIOLIS-LEFT-OUT`, 바퀴 전체의 `solve_rotating_modes_3d`와 비교: 2 % 넘게 바뀌는데 조용함 / 0.3 %도 안 바뀌는데 경고 | 0 / 2개 이하 | 0 / 1 |
| 가열한 원판 20개의 `W-NEAR-BUCKLING`, 바퀴 전체의 좌굴 풀이와 비교 | 임계 온도의 0.8 아래에서 조용, 0.95 위에서 경고 | 0.88까지 조용, 0.92부터 경고 |
| 따로 남겨 한 번만 돌림: 허브, 웹, 림, 높이가 셋인 티타늄 날개의 조각 11개, 가열: 바퀴 전체와 가장 낮은 12개 | 1e-8 | 3.1e-11 |

정적 하중(`tests/simcase/test_mechanics_cyclic_static3d.py`):

| 확인 | 기준 | 측정 |
|---|---|---|
| 예제와 문서 둘을 더해 엔진을 직접 부른 결과와 비교 | 배열이 같음 | 같음 |
| 보어를 고정한 고리가 스스로 도는 경우, 평면 변형률, 닫힌 식: 림의 변위 | 1e-2, 메시와 함께 줄어듦 | 1.3e-5, 줄어듦 |
| 축에 수직인 무게: 반력 | 무게의 1e-9 | 그 아래 |
| 날개 다섯 중 하나에 준 힘, `solve_elasticity_3d`로 바퀴를 통째로 푼 결과와 비교, 두 요소 차수 | 1e-8 | 5.3e-13 |

- 돌리거나 옮긴 문서는 메시를 새로 만들므로 메시 오차만큼, 거친 메시에서는 몇 %까지 달라집니다.
- 등록한 글에는 `rotation_axis`를 뒤집으면 `coriolis_shift`의 두 값이 자리를 바꾼다고 썼습니다. 두 값의 이름은 회전을 따르므로 그대로입니다. 시험은 이것을 1e-6까지
  확인합니다.
- 따로 남긴 바퀴의 모드는 모두 날개가 저마다 움직이는 것이어서 절직경 수가 없었고, 그 확인은 아무것도 판정하지 못했습니다. 나중에 날개를 뺀 같은 바퀴는
  림을 따라 센 부호 변화와 모드 24개에서 모두 맞았습니다.
- 확인하지 않은 것: 다른 플랫폼, 실제 바퀴의 측정값.
