# 맞물린 면의 접촉, 지지와 접촉이 함께 잡는 물체

[English](../../../../../packages/galerkin/matched_contact3d.md) | **한국어**

`galerkin.matched_contact3d.solve_matched_contact_3d`는 접촉면이 절점 하나하나까지 맞물린 사면체 탄성체 사이의
마찰 없는 소변형 접촉을 4절점 또는 10절점 요소로 풉니다. 맞닿은 부품의 CAD 메시를 접촉면을 따라 나누면 이런 면이 됩니다. 접촉이 잡아 주는
방향으로는 물체에 자기 지지가 없어도 됩니다. 잡힌 바닥 위에 놓인 블록은 미끄러짐과 회전을 막는 지지만 있으면
됩니다. 풀기 전에 지지와 접촉이 함께 물체를 잡는지, 압력으로 하중과 평형을 이룰 수 있는지 검사하고, 푼 뒤에는
최종 접촉이 어떤 물체도 풀어 두지 않는지 검사합니다. 검사에 걸리면 남은 자유 운동을 밝혀 `ContactHoldingError`를
냅니다.

메시가 맞물리지 않거나 강체 면과의 접촉이면 [contact3d](contact3d.md)를 쓰십시오. 거기서는 물체마다 자기 지지로
잡혀 있어야 합니다.

```python
import numpy as np
from galerkin.contact3d import ContactPair3D, ElasticBody3D
from galerkin.matched_contact3d import solve_matched_contact_3d
from galerkin.mesh3d import Mesh3D, box_mesh

def block(z, cells):
    m = box_mesh(1.0, 1.0, 1.0, 3, 3, cells)
    return Mesh3D(m.nodes + (0.0, 0.0, z), m.tets, tagged_faces=m.tagged_faces)

def held(mesh, *pairs):
    return {(int(node), axis): 0.0 for tag, axis in pairs for node in np.unique(mesh.tagged_faces[tag])}

floor, top = block(0.0, 2), block(1.0, 3)
bodies = [ElasticBody3D(floor, youngs_modulus=2e11, poisson_ratio=0.3,
                        prescribed_displacement=held(floor, ("x0", 0), ("y0", 1), ("z0", 2))),
          # held only at its sides: the contact holds it along z
          ElasticBody3D(top, youngs_modulus=2e11, poisson_ratio=0.3,
                        prescribed_displacement=held(top, ("x0", 0), ("y0", 1)),
                        traction={"z1": (0.0, 0.0, -1e6)})]
result = solve_matched_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])
result.contact[0].contact_pressure      # Pa at the slave vertices: 1e6 at every vertex
result.contact[0].normal_force          # N
```

## 입력

- `bodies`: [contact3d](contact3d.md)와 같은 `ElasticBody3D` 레코드입니다. 물체의 메시가 요소 차수를 정합니다.
  `Mesh3D`는 4절점 사면체로, `QuadraticMesh3D`나 `CurvedMesh3D`(곡면 위 변 절점)는 10절점 사면체로 풉니다. 어느 쌍에도
  들지 않은 물체는 `solve_elasticity_3d`처럼 꼭짓점에서 지지를 검사합니다. 두 차수 모두 압력은 slave의 꼭짓점 값으로
  그 사이에서 선형입니다. 접촉 쌍에 든 물체는 정해진 변위가 적거나
  없어도 되며, 어느 쌍에도 들지 않은 물체는 자기 지지로 잡혀 있어야 합니다. 쌍에 든 물체는 각각 이어진 한 덩어리여야
  합니다.
- `contact_pairs`: 서로 다른 두 물체의 `tagged_faces` 태그로 된 `ContactPair3D(slave=(body, tag), master=(body, tag))`
  입니다. 두 태그는 같은 면을 담아야 합니다. slave 면 절점마다(2차에서는 변 절점 포함) 물체 크기의 `MATCH`(1e-9) 안에
  master 면 절점이 있고 면끼리 맞아야 하며, 아니면 거절합니다. slave 면은 `tagged_faces`처럼 바깥으로 감겨 있어야 합니다.
- `before_factorization`: `None` 또는 `callable(unknowns)`이며, 어떤 물체가 10절점 요소일 때 접촉 행렬을 분해하기
  직전에 묻습니다. 메모리를 먼저 알아야 하는 호출자를 위한 것으로 `solve_elasticity_3d`가 묻는 것과 같습니다. `False`면
  아무것도 분해하지 않습니다. 그때는 활성 집합마다 변위와 압력을 그 집합의 안장점 계(집합의 행만 더한 강성과 그 틈새)에서
  MINRES로 함께 구하며, 전처리는 집합마다 만든 2차 구조 풀이의 2단계 사이클(선택 의존성 `galerkin[amg]`)과 압력의 W/r입니다.
  마지막 집합의 답은 평형과 틈새가 1e-11 안에 들 때까지 참 잔차로 고칩니다. CAD 판에서 미지수 301,635개(두 판 모두
  지지, 면 일부가 열림)와 314,309개(위 판을 z 방향으로 접촉만 잡음)에 분해 또는 중첩 반복 풀이와 같은 집합을 주었고,
  압력은 그 답과 1.5e-10, 1.7e-9 안에서 같았습니다. 한 스레드로 121 s(집합 8개, MINRES 252걸음)와 447 s(집합 20개,
  1,019걸음), 최대 3.0 GB였으며, 분해는 11.0 GB, 앞의 경우 309 s였습니다. 다른 답이면 분해하며, 없을 때와 같은 비트입니다. 4절점 요소만 있으면 묻지 않습니다.
- `duration`: `None`(제한 없음) 또는 호출부터 센 초이며, 이 시간이 지나면 접촉 행렬로 푸는 일 사이와 그 MINRES
  걸음 사이에서 풀이가 스스로 멈춥니다. 진행 중인 분해는 끝까지 갑니다. 멈추면 `duration`(쓴 초), `sets`(시작한 활성
  집합 수), `inner_solves`, `inner_iterations`, `set_size`(풀던 집합의 접촉 꼭짓점 수), `history`(시도한 집합)를 담아
  `ContactTimeLimitError`를 냅니다. 시간 안에 끝난 풀이는 없을 때와 같은 비트입니다.
- `normals`: `None`이거나 쌍마다 하나씩, `None` 또는 `callable(points (Q, 3), facet_normals (Q, 3)) -> (Q, 3)`입니다.
  접촉 삼각형의 적분점에서 slave 곡면의 바깥 단위 법선(예: CAD 면 자체의 법선)을 줍니다. `None`이면 면 삼각형의 법선을
  씁니다. 법선은 1e-6 안에서 단위 벡터이고 slave 물체 바깥을 향해야 합니다. `takes_faces` 속성이 참인 callable은 `faces=` (Q,)도 받습니다:
  점마다의 slave 면, 곧 slave 태그의 `tagged_faces` 행의 번호이며, 접촉이 여러 곡면에 걸친 호출자가 점을 다시 찾지 않고
  점마다 그 면이 놓인 곡면의 법선을 주게 합니다.

## 방정식

`n`을 slave의 바깥 법선, `ψ_i`를 slave 꼭짓점 `i`의 모자 함수, `G`를 가중 간극 행렬이라 하면:

```text
g_i = ∫ ψ_i (u_master − u_slave) · n dA,   K u = f + Gᵀ p,   g ≥ 0,  p ≥ 0,  p_i g_i = 0
```

압력 `p`는 slave 면에서 꼭짓점 값으로 선형이며 압축이 양수입니다. `u`는 요소에 따라 선형 또는 2차이고, 면의
기하는 절점을 따르므로(등매개) `CurvedMesh3D`의 면은 굽어 있습니다. 간극은 0에서 시작하고, 쌍과 법선은 하중 전
형상의 것입니다(작은 미끄러짐). 곡면에서는 적분점마다 호출자의 법선으로 간극을 재므로, 구멍 안에서 도는 둥근 핀이
자유로 판정됩니다. 면 삼각형의 법선이면 잡힌 것처럼 보입니다. 고르지 않은 메시에서 잡힘 검사의 가장 작은 특잇값이
가장 큰 것의 0.0025에서 0.046이었습니다.

## 물체 잡기

검사는 접촉 쌍에 든 모든 물체의 강체 운동을 한꺼번에, 물체마다 여섯 개씩, 자기 지지가 막는 것을 빼고 봅니다. 지지된
성분도, 상대편에 대한 어떤 접촉 꼭짓점의 법선 방향 움직임도 만들지 않는 운동이 자유로 남는 운동입니다.

| 때 | 검사 | `ContactHoldingError.reason` |
|---|---|---|
| 풀기 전 | 모든 접촉 꼭짓점을 누르는 것으로 보며, 특잇값이 가장 큰 것의 `FREE`(1e-9) 이하인 운동이 자유 | `"free"` |
| 풀기 전 | 지지가 풀어 둔 운동들에 대해 하중과 평형을 이루는 `p ≥ 0`이 있는지, 선형 계획법 | `"lifts"` |
| 푼 뒤 | 누르는 꼭짓점은 양쪽으로, 닿은 꼭짓점은 한쪽(닫히는 쪽)으로 잡고, 열린 꼭짓점은 잡지 않음 | `"unfixed"` |

압력이 가장 큰 압력의 `PRESS`(1e-9)보다 크면 누르는 꼭짓점이고, 간극이 가장 큰 변위의 `TOUCH`(1e-9) 이하이면 닿은
꼭짓점입니다. 그래서 두 벽 사이에 꼭 맞는 블록을 아래로만 누르면 어느 벽도 누르지 않아도 잡힙니다. 한 벽 쪽으로
움직이면 그 벽의 간극이 닫히기 때문입니다. 옆 하중 없이 벽 하나 옆에 놓인 블록은 잡히지 않습니다(`"unfixed"`,
`one_way` 참).

`ContactHoldingError.free` (k, bodies, 6)는 자유로 남은 운동의 기저입니다. 물체마다 병진(단위당)과 부피 중심
(`centroids`, m)에 대한 회전(rad)이며, 행은 물체 순서로 기약 행사다리꼴입니다. 소거에서는 회전에 물체 크기를 곱해
병진과 견주고, 행의 가장 큰 값의 `ROUND`(1e-6) 아래인 성분은 0으로 봅니다. 그래서 메시 중심에서 아주 조금 벗어난
축을 도는 핀은 회전 하나를 줍니다. `"lifts"`에서는 하중이 양의 일을 하면서
어떤 접촉 꼭짓점도 닫지 않는(꼭짓점마다 상대 법선 운동이 음이 아닌) 운동, 즉 선형 계획법의 증명서이며, 그 방향을
그대로 둡니다(첫 0 아닌 성분은 크기만 1로 맞추고 부호는 바꾸지 않습니다). `one_way`가 참인 `"unfixed"`에서도 한쪽으로만 자유로운 그 운동 하나를 그
방향대로 주며, 어떤 접촉 꼭짓점도 닫지 않고 하나는 엽니다. `bodies`는 어느 행에서든 움직이는 물체입니다. 옆만 잡힌
두 블록은 한 행(둘 다 z 방향)을, 지지 없이 판 위에 놓인 블록은 세 행(x, y 병진과 z축 회전)을 줍니다.

## 풀이

모든 꼭짓점을 누르는 것에서 시작하는 원쌍대 능동 집합법입니다. `K + r Gᵀ W⁻¹ G`의 Cholesky 분해 하나를 모든
집합에 씁니다(`W`는 꼭짓점 면적, `r`은 닿은 성분의 강성 대각 평균을 면적 중앙값으로 나눈 값). 집합마다 압력은
GMRES로 구하며 한 단계가 그 분해로 한 번 푸는 것입니다. 지나가는 집합은 `ROUGH`(1e-4)까지, 마지막 집합은
`TOLERANCE`(1e-11)까지 풉니다. 집합 밖의 변수는 비례한 간극이므로 간극이 음이 되면 집합에 들고 압력이 음이 되면
나갑니다. 지지와 눌린 모든 접촉이 물체를 잡으면 이 행렬은 양의 정부호이며, 풀기 전 검사가 이를 보장합니다. `SET_LIMIT`(200)개
집합 안에 정해지지 않거나 되풀이되는(순환) 집합은 시도한 집합을 담아 `ContactConvergenceError`를 냅니다. 두 판의 CAD
메시에서 잰 값: 자기 지지로 잡히면 접촉 꼭짓점 14,117개까지 6~7개 집합에서 정해졌고, 위 판을 z 방향으로 접촉만으로
잡고 가운데를 벗어나 누르면 꼭짓점 1,347개에서 15개, 4,115개에서 19개, 14,117개에서 61개(한 스레드로 약 45분)가
걸렸으며 모두 바른 답이었습니다. 접촉만으로 물체를 잡는 넓은 접촉은 수십 개의 집합이 걸릴 수 있습니다.

잡힘 검사가 접촉만 잡는 강체 운동을 찾으면 가중치 `r`에 `CONTACT_HELD_WEIGHT`(0.1)를 곱하고, 아니면 그대로 두므로
자기 지지로 잡힌 물체의 풀이는 바뀌지 않습니다. 잰 이유: 압력 연산자에서 열린 꼭짓점 행의 가장 작은 고윳값은 (상대)
약 7e-4 / r, 누르는 행은 약 0.1 r입니다. 위 판을 z 방향으로 접촉만으로 잡은 경우 r×0.1은 접촉 꼭짓점 4,115개에서 집합당
GMRES 풀이 29번(r×1에서 69번; 99 s 대 258 s), 14,117개에서 2,120번에 1,461 s(4,842번에 약 45분)였고 집합이 같았으며,
14,117개의 답은 평형·부호·간극이 1e-11까지 맞습니다. 같은 판을 지지로 잡으면 r×0.1은 122번 대신 231번이 걸립니다.
집합마다 GMRES는 앞 집합의 압력에서 시작합니다. r×1에서 마지막 집합으로부터 찬 시작을 하면 꼭짓점 14,117개에서 600번
안에 수렴하지 않았습니다.

## 결과

`MatchedContact3DResult`는 물체마다 변위 (N, 3) m, 변형률과 응력 (T, 3, 3), 가한 하중, 정해진 성분의 반력, 절점
접촉력 (N, 3) N을 담습니다. 또 쌍마다 `MatchedContactSurface3DResult` 하나씩인 `contact`, `iterations`,
`complementarity_residual`(max |p_i g_i|, N m)을 담습니다. `factorized`는 접촉 행렬을 분해했는지(`before_factorization`이
`False`를 답했으면 `False`), `inner_iterations`는 모든 집합에 걸친 그 풀이의 MINRES 걸음 수(분해했으면 0)입니다.

| 필드 | 단위 | 뜻 |
|---|---|---|
| `nodes`, `coordinates` | —, m | 쌍의 면에 있는 slave 꼭짓점 |
| `contact_pressure` | Pa | slave 꼭짓점마다, 압축이 양수 |
| `weighted_gap`, `gap` | m³, m | 변형 뒤의 g_i와 g_i / ∫ψ_i |
| `pressing`, `touching` | — | 꼭짓점마다, 위와 같음 |
| `contact_force` | N | (3,), slave 물체가 받는 힘 −∫ p n dA |
| `normal_force` | N | ∫ p dA |
| `contact_area`, `paired_area` | m² | 선형 압력이 양인 slave 면적; 쌍의 면 면적 |

## CAD 면의 법선

두 함수가 CAD 메시가 가진 것, 곧 접촉면 삼각형의 꼭짓점과 변 가운데의 정확한 곡면 점으로 쌍의 `normals` 항목을 줍니다.

- `fitted_normals(kind, points, rough_normals)`는 `kind`(`SURFACE_KINDS`: plane, cylinder, cone, sphere, torus)의
  곡면을 `points` (K, 3)(길이 단위는 무엇이든)에 맞추며, 점마다의 대략적인 단위 법선(꼭짓점에서는 삼각형 법선의 평균)에서
  시작합니다. 호출 가능 객체와, 맞춘 곡면에서 가장 먼 점의 거리를 돌려줍니다. 정확한 점에서는 법선이 반올림까지
  정확합니다. 종류마다 면의 일부나 전부를 돌리고 옮겨 0.1 rad 틀린 대략적 법선에서 시작해도 1.1e-15 rad 이하였고,
  CAD 경로로 메시한 원기둥·원뿔·구 면에서 3.2e-15 rad였습니다.
- `patch_normals(nodes)`는 접촉 삼각형마다 (F, 6, 3) 세 꼭짓점과 변 01, 12, 20의 점을 받아, 각 점에서 그 점을 담은
  2차 삼각형의 법선을 줍니다. 자유 곡면용입니다. 정확하지 않고 2차 정확도입니다. CAD 메시에서 크기 1 mm에 2.0e-3 rad,
  0.5 mm에 5.0e-4 rad였습니다.

```python
import numpy as np
from galerkin.matched_contact3d import fitted_normals

angle = np.linspace(0.0, 2 * np.pi, 24, endpoint=False)
points = np.column_stack([np.cos(angle), np.sin(angle), np.linspace(0.0, 1.0, 24)])   # on a cylinder of radius 1
rough = np.column_stack([np.cos(angle), np.sin(angle), np.zeros(24)])
normal, distance = fitted_normals("cylinder", points, rough)
normal(points[:3], rough[:3])                                                          # the outward normals
```

**한계.** `patch_normals`로 맞춘 자유 곡면처럼 법선이 근사일 뿐인 면은, 그 면이 풀어 두는 운동을 잡힌 것처럼 보이게 할
수 있습니다. 잡힘 검사가 법선 오차 정도의 특잇값을 보므로 `FREE`보다 훨씬 큽니다. 시험의 둥근 핀에서 법선을 최대
1e-6, 1e-4, 1e-3 rad 돌려 재 보니 검사는 통과했고, 1e-6에서는 압력의 GMRES가 수렴하지 않았으며
(`ContactConvergenceError`), 1e-4와 1e-3에서는 핀을 돌리는 하중이 없는데도 0.05, 0.005 rad 돈 채로, 돌리는 하중에서는
18.7 rad 돈 채로 풀렸습니다. 어느 쪽도 깔끔한 거절이 아닙니다. 접촉만으로 잡힌 자유 곡면의 회전면이 이런 경우입니다.

## 경고

`CoarseContactWarning`과 `ContactPressureWarning`(`galerkin.contact3d`의 것): 누르는 조각을 푼 뒤의 누르는 꼭짓점에서
`galerkin.contact3d`의 규칙으로 봅니다. 가로질러 슬레이브 꼭짓점 3개 미만, 가운데에서 가장자리까지 요소 3개 미만, 또는
너비의 절반 깊이까지 그 아래 요소 1개 미만이면 힘이 어긋날 수 있습니다(`CoarseContactWarning`). 가장자리까지 요소 3~6개,
그 아래 2개 미만, 또는 가장 큰 압력이 그 꼭짓점 둘레 평균보다 12 % 넘게 크면 가장 큰 압력이 맞지 않습니다
(`ContactPressureWarning`). 규칙은 `galerkin._contact_patch`의 함수 `patch_warnings` 하나이며, `galerkin.contact3d`와
`galerkin.contact2d`도 그것을 씁니다. 면 전체를 덮는 조각은 어느 것도 주지 않습니다. 여기서는 짝이 처음부터 꼭짓점마다
겹치므로 놓칠 접촉이 없고, 그래서 `MissedContactWarning`이 없습니다.

`CurvedContactWarning`: 법선이 면 삼각형의 법선과 `CURVED`(1e-6 rad)보다 더 다른 쌍은 곡면에 있습니다. 1차 요소로
풀면 거기서 꼭짓점 압력이 거칩니다. 바깥 압력을 받는 고리 속 심에서 원둘레 32분할로 Lamé 압력과 19에서 21 %
달랐고, 2차 요소는 곧은 변으로 1.4에서 1.7 % 안이었습니다. 전체 힘과 접촉 면적은 믿을 수 있습니다.

## 검증

`tests/galerkin/test_matched_contact3d.py`가 닫힌 값과 견줍니다(상대 1e-9):

- 쌓인 두 블록의 균일 압축: 어느 쪽을 slave로 해도 꼭짓점 압력, 변위, 응력이 정확합니다;
- 떼어 낸 두 블록: 힘이 없고, 간극은 가한 변위이며, 응력이 없습니다;
- ν = 0에서 직렬의 두 재료: 접근량 `p (H₁/E₁ + H₂/E₂)`;
- 잡기: 옆만 잡힌 두 블록(자유 운동 하나, 둘 다 z 방향), 잡힌 바닥 위의 세 블록(접촉마다 하중을 짐), 판 위의
  블록(미끄러지고 돌 수 있음; 대칭면 둘로 잡힘), 떼어 올리는 블록(`"lifts"`);
- 두 벽 사이의 블록(ν = 0에서 벽이 닿기만 하고 누르지 않으며 잡힘, ν = 0.3에서 두 벽 모두 누름), 벽 하나 옆
  (`"unfixed"`, 한쪽), 벽에서 멀어지는 옆 하중(`"lifts"`)과 벽으로 향하는 옆 하중(벽의 힘이 하중과 같음);
- 고리 속 둥근 핀에 원기둥의 참 법선을 주면: 축을 중심으로 돌 수 있어 `"free"`(핀의 회전 하나)이고, 회전을 막고
  옆으로 밀면 `CurvedContactWarning`과 함께 풀리며 접촉 일부가 열리고 가로 방향 접촉력이 미는 힘과 같습니다;
- 밑면 일부에만 놓인 블록을 그 안에서 누르면(전체 접촉력이 하중과 같고 그 중심이 하중의 중심) 풀리고, 밖에서
  누르면 `"lifts"`(회전)입니다;
- CAD 구조 해석이 넘기는 것: 탄성 계수가 다른 두 영역을 붙인 물체(직렬의 세 층), 사면체마다 주어진 두 밀도의
  자중(접촉력이 자중과 같음), 공통 모서리가 두 접촉면에 모두 놓이는 두 쌍 위 모서리 블록(모든 압력이 하중과 같고 응력이
  균일), 떨어진 두 면으로 된 한 쌍, 어느 쌍에도 들지 않고 자기 지지로 잡힌 물체(`solve_elasticity_3d`의 답);
- 2차: 10절점 요소로 균일 압축이 정확하고(압력은 꼭짓점에서), 직렬의 두 재료, 옆만 잡힌 두 블록의 자유 운동, 고리 속
  곡면 심(`CurvedMesh3D`, 원기둥의 참 법선, 원둘레 32분할)이 모든 꼭짓점에서 Lamé 압력의 5 % 안(0.29 % 측정)이며
  경고가 없습니다. `solve_frictionless_contact_3d`는 여전히 10절점 물체를 거절합니다;
- 물체마다 자기 지지로 잡히고 접촉 일부가 열린 경우: 같은 메시에서 `solve_frictionless_contact_3d`의 압력과 변위와
  1e-8 안에서 같습니다.

## 한계

2차에서는 분해가 메모리를 많이 씁니다(미지수 301,635개에 11 GB). `before_factorization`으로 MINRES 안장점 풀이로 바꾸면
그 5분의 1에 들고 시간은 더 걸립니다. 마찰, 큰 미끄러짐, 열변형, 자기 접촉, 처음에 닿지 않은 면은 다루지 않습니다.
조각들이 선으로만 만나는 물체는 잡힘 검사에서 한 강체로 봅니다.
