# 연성 층과 커널 인터페이스

[English](../../../../../packages/galerkin/coupling.md) | **한국어**

`galerkin.coupling`은 한 물리의 값을 다음 물리로 넘깁니다. 한 물리를 푸는 솔버(*커널*)가
다른 커널이 결과를 받아 쓰도록 무엇을 내놓아야 하는지 정합니다. 이 패키지의 유한요소 엔진이
이 계약 뒤에 놓인 첫 커널입니다. API는 0.x 동안 바뀔 수 있습니다
([안정성](../../changelog.md#0x의-안정성)).

```python
import numpy as np
from galerkin.coupling import Field, OneWayChain, transfer
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(.02, .01, 4, 2)  # metres
temperature = Field(mesh, np.full(mesh.num_nodes, 300.), location="node", unit="K")
same = transfer(temperature, mesh)     # identity on the same mesh
```

## 메시 계약

커널은 `galerkin.mesh.Mesh`(2D 선형(P1) 삼각형)나 `galerkin.mesh3d.Mesh3D`(선형 사면체)에서
동작합니다. 좌표는 SI 미터입니다. `MeshSignature`가 일치하면 두 메시는 연성에서 같은 메시입니다.

- 절점 좌표가 허용오차 없이 정확히 같습니다.
- 요소(삼각형 또는 사면체) 연결이 같습니다. 요소 순서와 각 요소 안의 절점 순서도 같아야 합니다.
- 기본으로 요소 영역 번호와 영역 이름도 같아야 합니다. `regions=False`는 기하와 연결만 비교합니다.

경계 태그는 signature에 들어가지 않습니다. 각 물리는 공유 메시 위에 자기 경계조건을 둡니다.
메시를 정확히 같게 복사한 것은 일치합니다. 그 밖의 메시는 다른 메시입니다.

field는 자기 종류의 메시에만 씁니다. 삼각형 field에 사면체 메시를 주거나 그 반대로 주면, 필요한
메시를 이름으로 밝힌 `ValueError`를 냅니다. 2차, 곡선, 육면체 3D 메시(`QuadraticMesh3D`,
`CurvedMesh3D`, `HexMesh3D`)는 거부합니다. 사면체에서는 signature가 연결을 `tets`에 담고
`triangles`는 None이며, 삼각형에서는 그 반대입니다.

## Field 계약

`Field`는 만들 때 쓴 메시의 signature에 묶입니다.

| 항목 | 계약 |
|---|---|
| `location` | `"node"`: 메시 절점마다 값 하나, 모양 (N,). `"element"`: 삼각형이나 사면체마다 그 위에서 일정한 값 하나, 모양 (M,). |
| `values` | 읽기 전용 float64 사본이며 유한한 실수입니다. 불리언·복소수·비수치·비유한·범위 초과 값은 `ValueError`를 냅니다. |
| `unit` | 비어 있지 않은 SI 단위 문자열입니다. 예: `"K"`, `"W/m^3"`. 기록만 하고 변환하거나 추정하지 않습니다. |
| 배열 라이브러리 | NumPy만 받습니다. JAX·PyTorch 배열은 `TypeError`를 냅니다. 물리 사이의 field가 미분을 끊기 때문입니다. |

선택 인자 `name`은 이 오류 메시지에서 값을 부르는 이름입니다. `Field.on_mesh(mesh)`는 signature를
확인한 뒤 값을 돌려주고, 메시가 다르면 호출한 쪽의 메시지로 `ValueError`를 냅니다.

## 전달

`transfer(field, mesh)`는 값·location·단위가 같고 `mesh`에 묶인 field를 돌려줍니다. 같은 메시에서는
항등입니다. 다른 메시는 `ValueError`를 냅니다. 메시 사이의 보간·평균·투영은 없습니다. 격자와 메시
사이의 보존 투영은 둘째 커널과 함께 계획되어 있고 아직 없습니다.

## 사면체 메시 사이 전달

`galerkin.coupling.transfer3d`는 같은 바디들을 따로 메시한 두 사면체 메시(`Mesh3D`) 사이에서 스칼라
장을 옮깁니다. 물리마다 따로 메시하는 연성 해석용입니다(CAD 문서 버전 15, 9절). 공개 이름은
`interpolate_p1`, `transfer_conservative`, `plan_transfer`, `TransferPlan`, `TransferRefused`,
`Interpolated`, `Conserved`입니다.

```python
import numpy as np
from galerkin.coupling.transfer3d import interpolate_p1, transfer_conservative
from galerkin.mesh3d import box_mesh

coarse, fine = box_mesh(.02, .01, .005, 4, 2, 1), box_mesh(.02, .01, .005, 8, 4, 2)  # metres
temperature = interpolate_p1(coarse, 300. + 100. * coarse.nodes[:, 0], fine,
                             outside_distance_limit=0.)
power = transfer_conservative(fine, np.full(len(fine.tets), 2e6), coarse,
                              outside_distance_limit=0.)
temperature.values, power.density, power.relative_error  # relative_error ~ 1e-16
```

- 메시의 바디는 사면체 영역(`Mesh3D.regions`, 없으면 바디 0)이고 두 메시는 같은 번호를 씁니다.
  대상 절점이나 구적점은 자기 바디의 원본 사면체 사이에서 찾습니다. 여러 바디에 걸친 절점은 가장
  낮은 번호를 따릅니다. 여러 사면체가 공유하는 면이나 변 위의 점은 가장 깊이 들어간 사면체를,
  같으면 가장 낮은 사면체 번호를 택하므로 결과가 탐색 순서에 따라 달라지지 않습니다.
- `interpolate_p1(source_mesh, values, target_mesh, *, outside_distance_limit)`는 절점 P1 장 `values`를 대상
  절점에서 계산합니다. 선형 장은 반올림 오차까지 그대로 재현합니다.
- `transfer_conservative(source_mesh, density, target_mesh, *, outside_distance_limit)`는 원본 사면체마다 값
  하나인 밀도(호출자 단위의 아무 부피당 양)를 옮깁니다. 대상 사면체마다 2차 4점 규칙으로 원시
  밀도를 얻고, 바디마다 S_b / R_b(원본 총량 / 원시 총량)로 다시 맞춰 바디별 총량을 반올림 오차까지
  지킵니다. `Conserved`는 원시·보정 밀도, 바디별(`bodies`, 번호별)·전체 총량, 원본 총량에 대한 두
  상대 오차를 돌려줍니다.
- `outside_distance_limit`(메시 단위의 길이, galerkin 메시는 미터. 숫자 하나 또는
  `{바디 번호: 숫자}`, 빠진 바디는 0)는 다른 현으로 메시한 곡면처럼 점이 자기 바디의 원본 메시 밖에
  놓일 수 있는 거리를 제한합니다. 한도 안의 점은 그 바디 원본 경계의 가장 가까운 점을 택하고,
  `nodes_outside`나 `points_outside`와 `max_outside`가 이를 알립니다. 한도를 넘는 점이 있으면
  `TransferRefused`를 내고, 그런 점마다 바디, 거리, 한도를 적습니다. 문자열이나 음수 한도는 거부합니다.
- `plan_transfer(source_mesh, target_mesh, *, outside_distance_limit, moves="both")`는 계획이 옮길
  것을 한 번 찾아 `TransferPlan`을 돌려줍니다. `interpolate(values)`용 대상 절점(`moves="interpolate"`),
  `conserve(density)`용 구적점(`moves="conserve"`), 또는 둘 다입니다. 각 메서드는 다시 찾지 않고 여러
  장(연성 반복의 각 회차)을 옮기며, 결과는 한 번 쓰는 계획인 `interpolate_p1`, `transfer_conservative`와
  비트까지 같습니다. 한 종류 계획의 다른 메서드는 `ValueError`를 냅니다. 계획의 `nodes_outside`,
  `max_outside`, `points_outside`, `max_outside_points`가 밖의 점을 알립니다. `plan_transfer`는 옮기기
  전에, 같은 종류의 한 번 쓰는 함수처럼 거부합니다. 한도를 넘는 절점 전부, 또는 구적점 전부(4 T개
  구적점 가운데 번호, 사면체 t의 것은 4 t부터 4 t + 3)를 적고, `"both"`면 절점이 먼저입니다. 한 종류
  계획은 탐색이 절반이고, 밀도만 옮기는 계획은 보간에만 쓰일 절점 때문에 거부되지 않습니다.
- 스칼라 장만 다룹니다. 벡터·텐서 전달과 서로 다른 바디 사이 전달은 없습니다.

## 한 방향 체인

`OneWayChain(error)`는 한 방향 workflow의 단계를 차례로 실행합니다.

```python
chain = OneWayChain(lambda stage, exc, **context: RuntimeError(f"[{stage}] {exc}"))
with chain.stage("heat"):
    ...
with chain.stage("mechanics", time_index=3):
    ...
chain.completed  # ("heat", "mechanics")
```

실패한 단계는 `error(stage, exc, **context)`가 만든 예외를 원래 원인에 연결해 냅니다. 끝난 단계는
순서대로 기록됩니다. 체인에는 반복이나 되먹임이 없습니다. 고정점 연성(예:
[온도 의존 Joule 가열](temperature_joule_heating.md)이나 기계가 열로 되먹는
[양방향 간극 연성](thermal_mechanical_workflow.md#양방향-간극-연성))은 자기 반복을 그대로 갖습니다.

## 한계

- 삼각형(`Mesh`)이나 사면체(`Mesh3D`)의 P1 메시와 스칼라 값만 다룹니다. 2차, 곡선, 육면체 3D 메시,
  벡터, 변(Nédélec) 장은 이 층의 field가 아닙니다.
- `Field`와 `transfer`는 같은 메시만 다룹니다. 사면체 메시 사이는 위의 `transfer3d`를 씁니다.
  격자↔메시 전달은 없습니다.
- NumPy만 다룹니다. 미분은 field를 건너가지 않습니다.
- 일반 고정점 드라이버는 없습니다. 이 층 안에서 도는 반복은 넷이고, 모두 부르던 쪽에서 그대로 옮긴
  내부 모듈이며 공개 API가 아닙니다. `coupling.fixed_point`(
  [다중물리 문서](../simcase/multiphysics_document.md#풀이-순서와-반복)의 완화 반복)와
  `coupling.picard`(Studio CAD 연구의 반복 셋: 정상과 과도의 전도·열, 열·구조,
  [CAD 문서 14판](../simcase/cad_document_v14.md))입니다. 하나가 아니라 별개의 알고리즘이고(전도·열 반복
  둘은 멈춤 판정이 같고 나머지 둘은 저마다 다릅니다), 풀이는 부르는 쪽이 넘깁니다. 그 밖의 양방향 workflow는
  자기 반복을 돌립니다.

기존 workflow([Joule heating](joule_heating.md),
[온도 의존 Joule heating](temperature_joule_heating.md),
[정상 열→역학](thermal_mechanical_workflow.md),
[과도 열→역학](transient_thermal_mechanical.md))는 각자의 계약을 유지합니다.
