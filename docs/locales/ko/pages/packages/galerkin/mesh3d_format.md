# 3D 솔버가 공유하는 사면체 메시 형식

[English](../../../../../packages/galerkin/mesh3d_format.md) | **한국어**

[galerkin 개요](overview.md)

`galerkin`의 3D 솔버(`solve_cavity`, `solve_material_cavity`,
`thermal3d.solve_steady_heat_3d`, P1·Nédélec 조립)는 한 가지 메시 타입
`galerkin.Mesh3D`만 읽습니다. 다른 곳에서 만든 메시는 `galerkin.from_mesher`를
거치며, 아래 필드를 가진 객체나 dict면 무엇이든 받습니다. `gmshio.FemMesh3D`(별도
프로세스로 실행하는 Gmsh)와 `meshine.TetMesh`(`meshine.extrude`, 순수 NumPy)가 바로
이 필드를 갖습니다. 이 문서는 그 공통 형식의 규범 설명입니다. 인덱스 배열은 0부터
시작합니다.

## 필드

| 필드 | 형상과 타입 | 의미 |
|---|---|---|
| `nodes` | `(N, 3)` float | 좌표. 단위는 호출자의 것이며 각 솔버가 자기 단위를 밝힙니다(공진기·열 솔버는 m). |
| `tetrahedra` | `(T, 4)` int | 각 사면체의 절점 id. `Mesh3D`는 `tets`로 저장하고, 음의 방향을 가진 사면체는 두 정점을 바꿔 모든 부피를 양수로 만듭니다. 메셔가 이미 양의 방향으로 넘길 수도 있습니다(meshine은 정확 산술로 검사). |
| `regions` | `(T,)` int | 각 사면체의 영역 id, `region_names`의 인덱스. |
| `region_names` | `list[str]` | 영역 id마다 하나씩, 중복 없는 이름. |
| `boundary_faces` | `{이름: (F, 3) int}` | 태그가 붙은 외부 면. `Mesh3D`는 `tagged_faces`로 저장합니다. 메서드 `Mesh3D.boundary_faces()`는 예전 의미(모든 외부 면을 정렬된 태그 없는 절점 삼중쌍으로)를 유지합니다. |
| `boundary_nodes` | `{이름: (n,) int}`, 선택 | 태그별 절점 집합. 없으면 면에서 유도하고, 있으면 `unique(boundary_faces[이름])`과 같아야 합니다. `Mesh3D`는 `boundary`로 저장하며 2D식 절점 집합 API(`solve_dirichlet`)가 이를 읽습니다. |
| `interfaces` | `{(a, b): (F, 3) int}`, 선택 | 영역 `a < b` 사이의 면, `a`에서 `b` 방향으로 감김. `Mesh3D.interfaces`에 저장하며 galerkin은 검증하지 않습니다(meshine의 `check`가 검증). `Mesh3D(..., interface_names={(a, b): name})`은 각 면 집합이 온 그룹의 이름을 줍니다. 모든 키는 `interfaces`의 키여야 합니다. |
| `interior_faces` | `{name: (F, 3) int}`, 선택 | 모든 면이 사면체 두 개 사이에 있는 gmshio 표면 그룹. `from_mesher`는 각 그룹을 `Mesh3D.interfaces[(a, b)]`로 저장합니다. `a`와 `b`는 면 양쪽 영역의 이름(정렬)이고, 면은 `a`에서 `b` 방향으로 감깁니다. 그룹 이름은 `Mesh3D.interface_names[(a, b)]`에 남습니다. 양쪽이 같은 영역인 그룹, 여러 영역 쌍에 걸친 그룹, 다른 그룹과 쌍을 함께 쓰는 그룹은 거부합니다. |

`Mesh3D`는 면 없이 절점 집합(`boundary`)만 가질 수도 있습니다. 면이 추가되기 전의
`box_mesh`가 그랬고, 표면 physical group이 없는 파일을 읽는 `galerkin.read_msh`가
그렇습니다. 태그로 벽을 고르는 모든 기능(`solve_cavity`, `solve_material_cavity`,
`galerkin.kernels.dirichlet_from_faces`)은 면이 필요합니다.

## 규칙

`Mesh3D.check()`는 모든 위반을 나열한 `MeshCheckError`를 던지고, `validate()`는 그
목록을 반환합니다. `from_mesher`는 면을 가지고 들어오는 모든 메시에 같은 검사를
실행합니다. 태그된 면이 외부 면이 아니면 그 면을 가진 `boundary_faces` 태그도 거부
메시지에 밝힙니다(정렬해서 처음 다섯 개와 나머지 개수). 규칙은 meshine `TetMesh` 계약과 같습니다([meshine 개요](../meshine/overview.md)).

1. **영역.** `regions`는 사면체마다 id 하나를 갖고 모든 id는 `[0, len(region_names))`
   안에 있습니다. 음수 id는 개수를 밝히며 거부합니다. gmshio는 어떤 physical
   volume에도 속하지 않는 사면체에 `-1`을 주므로, 기하의 모든 volume에 태그를 붙이거나
   그 사면체를 제거하세요. `Mesh3D.by_region`도 음수 id를 거부합니다(음수 인덱스는
   조용히 마지막 영역을 골랐을 것입니다).
2. **모든 외부 면은 정확히 한 번 태그됩니다.** 외부 면은 정확히 한 사면체에 속한
   면입니다. 태그 없는 외부 면, 두 이름으로 태그된 면, 외부가 아닌 태그 면을 모두
   보고합니다.
3. **바깥 방향 감김.** 태그 면 `(a, b, c)`의 `(b - a) x (c - a)`는 영역 밖을 향합니다.
   즉 양의 방향 사면체에서 `OUTWARD_FACES`로 읽은 면의 짝 순열입니다.
4. **절점 집합은 면과 일치합니다.** `boundary`는 면과 같은 태그를 갖고 각 집합은 그
   면들의 중복 없는 절점 목록입니다.
5. **이름 붙은 안쪽 면**([아래](#메시-안쪽의-이름-붙은-면))은 각각 사면체 두 개 사이에 있고, 한 번만 이름을 가지며,
   그 이름은 외부 태그와 겹치지 않습니다. 태그된 외부 면이 있든 없든 같습니다.

벽 위의 변은 절점 소속이 아니라 면에서 유도합니다. 벽 절점 두 개를 잇는 변이 내부를
지날 수 있기 때문입니다.

## 메시 안쪽의 이름 붙은 면

`Mesh3D(..., interior_faces={이름: (F, 3)})`는 얇은 판처럼 메시 안쪽에 있는 면에 이름을 붙입니다. 면 양쪽의 두 사면체는
같은 영역이어도 되고 다른 영역이어도 됩니다. `interfaces`는 서로 다른 영역 한 쌍마다 면 집합 하나만 가지므로 이를 담을 수
없습니다. 감는 방향은 자유이며, 면의 법선이 바깥으로 나오는 쪽 사면체가 1번 쪽입니다. `mesh.faces()`가
주는 면은 감는 방향이 섞여 있어 1번 쪽이 면마다 달라집니다.

- `QuadraticMesh3D`는 이를 `(F, 6)`(꼭짓점, 이어서 변의 중점)으로 가집니다. 적응 세분, `mirror_octant_cell`,
  `region_submesh_3d`(양쪽에 남긴 영역이 있는 면)와 솔버가 결과에 넣는 사본은 이를 유지합니다.
- `write_msh`는 `interior_faces`가 있는 메시를 거부합니다. `read_msh`가 한 영역 안의 표면을 읽지 않아 이름을 잃기 때문입니다.
- 위 표에 있는 gmshio 메시의 `interior_faces`와는 다릅니다. 그것은 `from_mesher`가 `interfaces`로 저장합니다.

## 큰 메시의 외부 면

`boundary_faces()`, `outward_boundary_faces()`와 이를 쓰는 검사는 사면체 하나에만 속한 면을 찾을 때
면 4T개를 행으로 모두 늘어놓지 않습니다. 가장 작은 절점이 한 구간에 드는 면만 한 번에 모아 면마다
int64 키 `((a - start) N + b) N + c` 하나로 정렬하고, 사면체는 65,536개씩 나눠 읽습니다. 구간은 그 키가
절점 수와 상관없이 int64에 들어갈 만큼 좁습니다. 그래서 절점이 2,097,151개를 넘는 메시(`N**3`이 더는
들어가지 않음)에서도 (4T, 3) 행 정렬로 돌아가지 않습니다. `box_mesh`는 사면체 배열을 제자리에서 채우고,
방향·부피·P1 기울기도 청크씩 계산합니다. 배열은 값과 dtype 모두 전과 같습니다
(`tests/galerkin/test_mesh3d_exterior_by_ranges.py`). 모든 면과 그 개수를 주는 `faces()`는 여전히 면을
모두 늘어놓지만, `boundary_faces()`는 더 이상 이를 거치지 않습니다. `tets`는 그대로 int64 배열입니다.

## 가장 작은 요소 부피

이 사면체 위에서 조립하는 솔버는, 부피가 양수이지만 가장 작은 정규 부동소수점 수
`np.finfo(float).tiny` = 2.2250738585072014e-308 m³보다 작은 사면체가 있는 메시를 조립하기 전에
`ValueError`로 거부합니다.

> n of T tetrahedron volumes are below the smallest normal floating-point number,
> 2.2250738585072014e-308 m^3 (the smallest is v m^3), and have lost precision; the mesh is too
> small to solve in metres

대상은 `thermal3d.solve_steady_heat_3d`(직접 풀이와 반복 풀이 경로 모두),
`solve_transient_heat_3d`, `solve_steady_electric_3d`, `solve_transient_joule_heat_3d`, 선형 및
10절점 사면체의 `solve_elasticity_3d`와 `solve_thermoelasticity_3d`,
`solve_thermoelasticity_history_3d`, `solve_structural_modes_3d`, `solve_structural_harmonic_3d`,
`solve_structural_transient_3d`입니다. 이 수보다 작은 부피는 유효 자릿수가 줄어들고, 한 요소의 모든
항이 같은 반올림된 부피로 곱해지므로 잔차나 수지 검사가 그 오차를 보지 못합니다. 이 거부 전에는
사면체 756개의 상자(`meshine.extrude`로 만든 요소 크기 0.2의 1 × 0.8 × 0.6 상자를 L배 한 것)가
L = 1 m인 같은 모델에서 L = 1e-104 m에서 4.2e-10 K, 1e-105 m에서 6.1e-7 K, 1e-106 m에서 5.3e-4 K
벗어난 채(진폭 1 K) 두 경로 모두에서 받아들여졌고, 탄성 변위는 1e-105 m에서 최대값의 7.4e-8만큼
벗어났습니다.

부피는 길이의 세제곱이므로 사면체에서 가장 먼저 정밀도를 잃는 양입니다. 면적, 기울기, 좌표는 길이
약 1e-154 m까지 정규 수로 남습니다. 한계는 선형과 10절점 사면체에서 같습니다. 10절점 사면체의
부피는 곧은 꼭짓점 사면체의 부피이기 때문입니다. 정사면체는 변이 5.7e-103 m보다 짧으면, 위의 상자는
L = 4.2e-102 m보다 작으면 거부됩니다. 한계 바로 위인 L = 5.2e-102 m(가장 작은 부피 4.3e-308 m³)에서
상자의 온도는 두 경로 모두 L = 1 m와 5.7e-14 K 차이이고, 변위는 최대값의 1.8e-15(선형),
1.4e-15(10절점) 차이입니다. 0으로 반올림된 부피나 음수 부피는 각 솔버의 기존 거부를 그대로 받습니다.

검사하지 않는 것: 정규 부피에 작은 재료 값을 곱한 값(k V, ρc V/20, Q V)은 여전히 비정규 수일 수
있습니다. 이는 기하가 아니라 데이터의 문제입니다. 2D 솔버는 대상이 아닙니다. 그 면적은 길이 약
1e-154 m 아래에서야 정밀도를 잃습니다. simcase 문서는 기하가 1 pm 격자 위에 있으므로 이 한계에
닿지 않습니다. 테스트: `tests/galerkin/test_subnormal_volumes.py`.

## 생산자

| 생산자 | 영역 | 면 태그 |
|---|---|---|
| `galerkin.box_mesh`, 공진기 솔버의 교대 상자 | `domain` | `x0`, `x1`, `y0`, `y1`, `z0`, `z1` |
| `meshine.extrude(footprint, z, materials)` | 층마다 준 재료 이름 | `z0`, `z1`(아래, 위), 발자국의 측면 이름(`box_sides`의 `left`, `right`, `bottom`, `top` 또는 임의 namer), 비운 셀과 맞닿은 `void` |
| `gmshio.to_fem3d(generate(geo))` | physical volume 이름, 그 밖은 `-1`(거부) | physical surface 이름, 예: `geo.box_cavity`의 `pec`. 모든 면이 두 사면체 사이에 있는 그룹은 `interior_faces`로 가며 `from_mesher`는 이를 `interfaces`로 저장 |
| `galerkin.read_msh`(3D) | 모든 사면체가 physical volume을 가질 때 그 이름 | physical surface 이름을 그대로. 모든 면이 두 사면체 사이에 있는 그룹은 `from_mesher`처럼 `interfaces`로 감 |

`galerkin.write_msh`는 `Mesh3D`나 평면 `Mesh`를 Gmsh 2.2 파일로 쓰고, `read_msh`가 그대로 되돌려 줍니다: 절점, 요소, 영역 이름마다 부피(평면은
면) 하나, 면 태그마다 면 하나, 그리고 `Mesh3D`의 `interfaces`를 `interface_names`의 이름이나 `"a|b"`로 씁니다. 경계면의 두 영역은 이름
순서로 돌아오고, 면은 첫 영역에서 둘째 영역 쪽으로 감깁니다. 영역이 없는 메시는 부피 `domain` 하나입니다. 2026-12-24까지는 모든 `Mesh3D`를 부피
`domain` 하나로 썼습니다. **재료가 여럿인 메시의 파일은 다시 쓰십시오.** 2차 메시와 육면체는 이름을 대고 거부합니다.

## 메시 파일의 둥근 곡면

메시 파일에는 평평한 면만 있고, 그 면을 만든 곡면은 없습니다. `galerkin.read_msh`(3D)와 `simcase.mesh_formats`의 `read_abaqus`,
`read_nastran`, `read_exodus`는 **면이 둥근 곡면을 나타낸다면** 영역 부피의 2 % 넘게 잘려 나갈 때 경고합니다
(`galerkin.RoundSurfaceWarning`). 메시는 바꾸지 않습니다. 두 경우를 달리 말합니다.

- 매끈하게 이어진 면의 절점이 모두 구, 원기둥, 원뿔 하나 위에 있으면(크기의 1e-5 안) 그 곡면의 이름과, 그 곡면에서 센 부피의 몫을
  적습니다.
- 아니면 면 사이의 각도에서 몫을 어림하고, 어림이라고 적습니다.

물체 속의 둥근 영역은 그 영역의 부피로 판단합니다. 둥근 구멍은 둘레의 물체를 크게 만듭니다. 그 몫이 물체의 2 %를 넘을 때만 알리므로
큰 블록의 작은 구멍은 알리지 않습니다. 39° 넘게 꺾인 면은 그린 모서리에서 만나는 것으로 봅니다.
그런 모서리가 75°까지 꺾이고 반대로 작용할 수 있으면, 예를 들어 둥근 봉에 5–9각의 거친 구멍이 있으면, 세지 않았다고 적습니다. 그때는 작다고 한
물체가 실제로는 클 수도 있습니다.

**변이 많은 다각형에는 헛경고가 납니다.** 변이 10개 이상인 정다각형 막대를 한 변에 요소 하나로 메시하면 거친 원기둥과 절점이 같습니다.
16각이면 2.6 % 작다고 합니다. 그때는 경고를 끄십시오(`warnings.simplefilter("ignore", galerkin.RoundSurfaceWarning)`).
3–9각 기둥과 상자에는 나지 않습니다.

Gmsh 5.0으로 원기둥, 구, 원뿔, 원환, 타원체를 크기 넷으로 만든 메시 20개와 각진 도형 72개에서 쟀습니다.

| 점검 | 한계 | 결과 |
|---|---|---|
| 부피를 2 % 넘게 잃은 곳에서만 경고 | 20개 중 20개 | 20개 중 20개(경고 17개, 가장 큰 손실 53 %) |
| 구, 원기둥, 원뿔을 알아본 메시 11개의 몫 | 0.1 %포인트 | 충족 |
| 각도로 어림한 몫, 참 손실 0.5–13 %인 15개 | 25 % 안 | 15개 중 14개가 19 % 안; 가장 거친 원뿔에서 **등록, 미충족**: 11.2 %를 5.8 %로 |
| 상자와 그 합집합·차집합, 3–9각 기둥(69개) | 조용함 | 조용함 |
| 사면체 201,159개에서 더 걸린 시간 | 읽는 시간의 25 % | 18–22 % |

거친 메시에서 이웃 면이 39° 넘게 꺾이면 모서리로 보므로, 아주 거친 메시에서는 어림이 작습니다(39 %를 잃은 사면체 20개의 공에 7 %).
가장 거친 원뿔은 절점으로 알아보므로 경고는 11 %를 적습니다. 평면 메시와 `gmshio.to_fem3d`는 점검하지 않습니다. 시험:
`tests/galerkin/test_round_surfaces.py`, `tests/simcase/test_mesh_formats.py`.

## 벽 이름

저장소에는 세 가지 체계가 공존합니다.

- **역할 이름**: 전자기 역할 하나에 태그 하나. `geo.box_cavity`는 여섯 벽 전부를
  `pec`, 부피를 `cavity`로 태그합니다.
- **`x0 x1 y0 y1 z0 z1`**: `box_mesh`, 상자 공진기 솔버의 `WALLS`, `extrude`의 `z0`/`z1`.
- **`xmin xmax ymin ymax zmin zmax`**: simcase JSON 공진기 문서. 솔버를 부르기 전에
  `x0..z1`로 바꿉니다.

메시를 받는 솔버는 체계를 강제하지 않습니다. 태그는 임의의 문자열이고, 문제는 메시가
가진 태그로 벽을 지칭합니다. 직접 만드는 메시에는 축 정렬 벽에 `x0..z1`(상자 솔버가
바로 받는 이름이고 `extrude`가 위·아래에 만드는 이름), 그 외에는 역할·부품
이름(`pec`, `port`, `die_top`)을 제안합니다. `xmin..zmax`는 JSON 표기로 남습니다.
이는 제안이며 검사하지 않습니다.

## 예

```python
from meshine import Domain, box_sides, extrude, generate, rectangle
from galerkin import from_mesher

d = Domain(size=0.1)
d.add_region("cavity", rectangle(0, 0, 1.0, 0.8))
tet = extrude(generate(d, box_sides(0, 1.0, 0, 0.8)), [0.0, 0.3, 0.6],
              {"cavity": ["slab", "air"]}, size=0.1)
mesh = from_mesher(tet)           # mesh.check() 실행
mesh.tagged_faces.keys()          # z0, z1, left, right, bottom, top
mesh.by_region({"slab": 2.1, "air": 1.0})
```

소비자는 [공진기 솔버](cavity_solver.md), [재료 공진기](material_cavity.md),
[3D 정상 열전도](thermal3d.md) 문서에 있습니다.
