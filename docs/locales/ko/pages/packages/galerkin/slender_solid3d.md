# 가늘거나 얇은 3D 고체: 사면체가 모자라거나 너무 길 때

[English](../../../../../packages/galerkin/slender_solid3d.md) | **한국어**

[galerkin 개요](overview.md)

막대나 판을 3D 고체로 모델링하면 휘는데, 사면체는 이때 지나치게 뻣뻣할 수 있고 결과에는 아무 표시가 없습니다.
`slender_solids`는 메시와 받침만 보고 위험한 고체를 알려 주고, 구조 풀이 함수는 이것으로 경고합니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.slender_solid3d import slender_solids

mesh = box_mesh(0.12, 0.018, 0.012, 24, 4, 3)
clamp = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
for solid in slender_solids(mesh, prescribed_displacement=clamp):
    print("xyz"[solid.axis], solid.elements_across, "elements across; use at most", solid.advised_extent, "m")
```

다음 풀이 함수는 이것을 스스로 불러, 가장 나쁜 고체에 대해 `LinearTetrahedraLockingWarning`(4절점)이나 `CoarseThinPlateWarning`(10절점)을
부른 자리에서 한 번 냅니다: `solve_elasticity_3d`, `solve_thermoelasticity_3d`, `solve_thermoelasticity_history_3d`,
`solve_structural_modes_3d`, `solve_structural_harmonic_3d`, `solve_structural_transient_3d`, `solve_random_vibration_3d`,
`solve_response_spectrum_3d`. `ThermoelasticOperator3D`는 만들 때 한 번, `solve_elasticity_adaptive_3d`는 마지막 메시에 대해 냅니다. `solve_linear_buckling_3d`,
`solve_prestressed_modes_3d`, `solve_rotating_modes_3d`, `campbell_diagram_3d`, `critical_speeds_3d`는 예응력용으로 따로 준 받침이
아니라 모드의 받침을 보고 냅니다. `solve_connected_elasticity_3d`와 `solve_connected_modes_3d`도 경고하며
[연결이 붙드는 곳](#연결이-붙드는-고체)도 받침으로 셉니다. 경고는 결과를 바꾸지 않습니다. 확인한 풀이의 경고는 `warnings.filterwarnings("ignore", category=LinearTetrahedraLockingWarning)`로 끄고, `slender_solids`를
직접 알리는 코드는 풀이를 `with slender_solids_reported():`로 감쌉니다.

simcase의 3D 구조 문서는 같은 결과를
[`W-P1-LOCKING`과 `W-P2-THIN-PLATE`](../simcase/mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) 경고로 바꿉니다.

육면체는 적은 셀로도 잘 휘지만, 셀마다 평균한 응력에는 셀이 더 필요합니다. `cells_across(mesh, *, prescribed_displacement)`는 `HexMesh3D`를
받아, 받침에서 두께의 2배 이상 뻗은 고체 가운데 두께에 걸친 셀이 가장 적은 것의 `(cells, axis, thickness, reach)`를 주고, 없으면 None을 줍니다.
이 함수를 부르는 풀이는 없고, simcase가 이것으로 경고합니다([`W-CELL-MEAN-STRESS`](../simcase/mechanics_elasticity3d.md#육면체)).

## 알리는 조건

`slender_solids(mesh, *, prescribed_displacement)`는 미터 단위의 `Mesh3D`나 `QuadraticMesh3D`와, 풀이 함수에 주는 것과 같은
받침을 받아 `SlenderSolid3D` 목록을 나쁜 것부터 돌려줍니다. 절점을 공유해 이어진 고체마다 x, y, z 축을 하나씩 봅니다.

| 양 | 뜻 |
|---|---|
| `thickness` t | `axis` 방향의 폭 |
| `reach` S | `axis`에 수직인 평면에서, 절점부터 `axis` 방향 변위가 지정된 가장 가까운 절점까지 거리의 최댓값. 밑면 전체를 고정하면 0 |
| `element_extent` l | 고체 부피의 절반이 이 크기 이상인 사면체에 들어 있는 크기. 사면체의 크기는 x, y, z 방향 폭 중 가장 큰 것 |
| `elements_across` | t / l |
| `plate_ratio` | l² / (t S) |
| `advised_extent` | 메셔에 주면 알리지 않게 되는 요소 크기: t / 9, 10절점 사면체는 √(t S) / 1.5. 요소는 요청한 크기의 1.36배까지 커집니다 |

S ≥ 2 t이고 다음에 해당하면 알립니다.

- **4절점 사면체:** 두께에 걸친 요소가 6개보다 적습니다. 오차는 t / l을 따르고 길이/두께 비에는 거의 무관합니다:
  [표](../simcase/mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고).
- **10절점 사면체:** l² / (t S)가 1을 넘고, 나머지 두 방향의 폭이 모두 2 l 이상입니다.

두께에 요소가 하나인 10절점 판에 균일 하중을 준 처짐의 오차입니다(기준은 27절점 육면체). l² / (t S)가 같으면 S가 두께의
10배든 200배든 같습니다.

| l² / (t S) | 단순 지지 | 네 변 고정 |
|---|---|---|
| 6.25 | −52 … −57 % | −66 … −73 % |
| 3.1 | −22 … −24 % | −32 … −37 % |
| 1.56 | −8 … −10 % | −13 … −18 % |
| 0.78 | −2 … −3 % | −4 … −6 % |
| 0.39 | −1 % | −2 … −4 % |

문턱은 이 표들을 보고 정했습니다. 표에 쓰지 않은 판(2:1, 단순 지지, 푸아송비 0, S가 두께의 30배와 80배, 기준은 Navier 급수)에서는
비 2.5에서 −8 %로 알렸고, 0.5에서 −1 %로 알리지 않았습니다.

## 연결이 붙드는 고체

[링크, 스프링, 볼트](structural_connections3d.md)는 받침이 없는 고체를 붙들 수 있습니다. 두 풀이 함수는 축마다 다음을 받침으로 셉니다.

- 받침이 있는 절점, 그리고 기준점이 그 축으로 고정되었거나 그 축으로 작용하는 스프링으로 바닥에 이어진 링크의 면
- 이 가운데 어느 것도 그 축으로 붙들지 않는 고체에서는, 링크, 스프링, 접합, 예하중 단면이 붙들린 고체와 잇는 면

하중이나 질량만 싣는 링크는 세지 않습니다. 그래서 끝의 링크에 힘을 준 외팔보는 전체 길이로 읽습니다. `slender_solids`를 직접 부르면
받은 `prescribed_displacement`만 봅니다.

## 모델마다 어디까지 되나

두께에 요소가 하나일 때 길이/두께에 따른 오차입니다(기준은 보와 얇은 판 이론). 막대는 한쪽을 고정하고 길이 방향으로 40칸입니다. 판은
단순 지지이고, 고체는 1/4에 8 × 8칸, 셸은 판 전체에 16 × 16칸입니다. "거부"는 풀이가 오류로 멈춘 것입니다.

| 막대 | 100 | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|---|
| 처짐, 4절점 사면체 | **−91 %** | **−97 %** | **−98 %** | **−99 %** | **−100 %** |
| 처짐, 10절점 사면체 | −0.55 % | −0.56 % | −0.56 % | −0.56 % | −0.57 % |
| 첫 진동수, 4절점 사면체 | **+211 %** | **+458 %** | **+696 %** | **+1190 %** | **+2450 %** |
| 첫 진동수, 10절점 사면체 | +0.33 % | 거부 | 거부 | 거부 | 거부 |

| 판 | 100 | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|---|
| 처짐, 10절점 사면체 | −2.7 % | −7.6 % | **−14 %** | **−30 %** | **−60 %** |
| 첫 진동수, 10절점 사면체 | +1.5 % | +4.6 % | **+9.0 %** | 거부 | 거부 |
| 처짐, [셸](shell.md) | +0.57 % | +0.53 % | +0.53 % | +0.52 % | +0.52 % |
| 첫 진동수, [셸](shell.md) | 0.00 % | +0.03 % | +0.04 % | +0.04 % | +0.04 % |

판이나 휜 판에는 [셸](shell.md)이나 [판](mindlin_plate.md)을, 막대에는 [골조](frame3d.md)를 쓰십시오. 3D 고체로 남겨야 하면 10절점
사면체(`QuadraticMesh3D`)나 [육면체](hexahedra.md)를 쓰십시오.

## 놓치거나 잘못 알리는 것

- **경고가 없다고 정확한 것은 아닙니다.** 이 규칙은 가늘거나 얇은 고체의 굽힘만 봅니다.
- 고체 하나를 크기 하나로 나타냅니다. 부피로 정하므로 받침 둘레만 촘촘히 해도 거친 나머지가 가려지지 않습니다. 두께에 6칸, 처음
  10분의 1에 16칸, 나머지에 9칸을 둔 10 × 1 × 1 외팔보는 39 % 덜 처지며, 알립니다. 크기 하나로는 보지 못하는 경우를
  독립 검토가 가는 고체에서 쟀습니다(처짐, 10절점 사면체와 비교):

  | 메시 | 알림 | 오차 |
  |---|---|---|
  | 받침 쪽만 거침 | 없음 | −51 % |
  | 거친 막대 끝에 고운 덩어리 | 없음 | −49 % |
  | 두꺼운 고체에 붙은 얇은 혀 | 없음 | −43 % |
  | 고운 막대 끝에 거친 덩어리 | 있음 | −6 % |
- **하중을 보지 않습니다.** 당김이나 압축만 받는 막대는 잘 풀리는데도 알립니다.
- 10절점 사면체의 넓은 외팔보는 한 방향으로만 휘는데도 알립니다. 길이 방향 8칸에서 l² / (t S)는 3.1이지만 오차는 −4 %였습니다.
- 고체마다 외곽 상자만 읽습니다. 두꺼운 고체의 얇은 부분, 관, 껍데기, L자, x, y, z가 아닌 방향으로 얇은 고체는 알리지 않습니다.
- 두께의 2배보다 짧은 고체는 알리지 않지만, 거친 메시에서는 역시 부정확합니다. 옆으로 민 정육면체는 4절점 요소 2개에서 33 % 덜
  움직입니다.
- 절점을 따로 가진 고체를 잇는 접합 경계는 보지 않습니다. 양쪽을 저마다의 받침으로 따로 읽습니다. 연결이 있는 두 풀이 함수는
  한쪽에 받침이 없을 때 이 경계를 봅니다.
