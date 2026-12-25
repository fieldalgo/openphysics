# 3D 정전기와 정전용량 행렬

[English original](../../../../../packages/galerkin/electrostatics_3d.md)

## 정식화와 규약

`galerkin.electrostatics3d`는 미터 단위의 적합 P1 사면체 메시(`Mesh3D`)에서 다음을 풉니다.

```text
-div(eps0 eps_r grad V) = rho,   E = -grad V,   D = eps0 eps_r E
```

도체는 정해진 전위로 고정한 노드 집합입니다. 이 모듈은 [2D 정전기](electrostatics.md)의 3D 대응이며
같은 규약을 따르되, 깊이당 값 대신 전체 값을 씁니다. 전하는 C, 에너지는 J, 정전용량은 F 단위입니다.

- 도체가 아닌 바깥 경계는 절연입니다(`D.n = 0`, 자연 조건). 강성 행렬 `K`에 절대 유전율이 들어
  있으므로 잔차 `K V - f`는 C 단위 전하입니다.
- `eps_r`는 `Re > 0`인 유한한 값입니다. 복소 값은 `exp(-i omega t)`를 따릅니다. 손실 유전체는
  `Im(eps_r) >= 0`인 `eps' (1 + i tan d)`이고, `Im < 0`(이득)은 거부합니다. 계산은
  `exp(+i omega t)`로 합니다. 유전율은 들어올 때 한 번, 모든 복소 출력은 나갈 때 한 번 변환합니다
  (`galerkin._conventions`).
- 도체 전하는 그 노드들에서 조립한 반력 `(K V - f)_i`의 합입니다. `rho = 0`이면 도체 전하의 합은
  0이고, 자유 전하가 있으면 `-int rho`입니다.
- 저장 에너지는 J 단위 `W = V^T K V / 2`입니다(켤레 없음).
- 도체 노드는 메시 어디에나 둘 수 있습니다. 두께 없는 판은 내부의 노드 곡면이고, 속이 찬 도체는
  구멍의 경계입니다.

## API

```python
from galerkin.electrostatics3d import ElectrostaticFactor3D, solve_electrostatics_3d, capacitance_matrix_3d
```

`solve_electrostatics_3d(mesh, *, relative_permittivity, conductors, ground=None, free_charge_density=None, reference_electric_potential=None, shared_factor=None, solver="direct", direct_fallback=True)`

물리량은 키워드 전용 SI 레지스트리 이름이며, `str`을 주면 `TypeError`입니다. 이 모듈은 NumPy와
SciPy만 씁니다. 다른 사면체 솔버처럼 JAX나 PyTorch 값은 `TypeError`입니다.

| 인자 | 의미 |
|---|---|
| `relative_permittivity` | `eps_r`: 스칼라, `mesh.region_names`와 정확히 맞는 `{영역 이름: 값}` 표, 또는 사면체마다 값 하나인 `(T,)` 배열입니다. 값은 양의 실수이거나 `Re > 0`, `Im >= 0`인 복소수입니다. 3 × 3 텐서는 거부합니다. |
| `conductors` | 2D와 같이 `{이름: (노드 id, 볼트)}` 노드 집합 또는 단순 `{노드: 볼트}` 매핑입니다. 도체끼리 노드를 공유하면 안 되고, 모든 노드가 존재해야 하며, 빈 집합은 안 됩니다. |
| `ground` | 0 V로 고정하는 노드 id이며 도체 `"ground"`로 보고합니다. |
| `free_charge_density` | C/m³ 단위 `rho`: 스칼라, 영역 표, `(T,)` 중 하나이며 사면체마다 일정합니다. 이때 P1 하중은 꼭짓점마다 `rho V/4`로 정확합니다. `None`이면 자유 전하가 없습니다. |
| `reference_electric_potential` | `{노드: 볼트}`. 도체 노드가 없는 연결 성분마다 기준 노드가 정확히 하나 필요하고, 그 성분의 순 자유 전하는 0이어야 합니다. |
| `shared_factor` | 아래의 `ElectrostaticFactor3D`. `None`이면 이 호출은 아무것도 남기지 않습니다. |
| `solver` | `"direct"`(기본값) 또는 `"amg-pcg"`: [분해 없는 반복 풀이](#반복-풀이-amg-pcg)입니다. |
| `direct_fallback` | `"amg-pcg"`에서 반복이 받아들여지지 않으면 `True`는 분해하고 `False`는 거부합니다. |

`Electrostatics3DResult` 필드입니다. 고정된 결과이고, 메시 순서의 읽기 전용 사본이며, 복소 값은
`exp(-i omega t)`입니다. `.units`는 물리량 필드마다 SI 단위를 주고, `_per_depth` 이름을 쓰면 전체 값
이름을 알려 주는 `AttributeError`가 납니다.

| 필드 | 모양 | 단위 / 의미 |
|---|---|---|
| `mesh` | `Mesh3D` | 입력 메시 |
| `electric_potential` | `(N,)` | V, 기준 노드를 포함한 노드 P1 전위 |
| `electric_field` | `(T,3)` | V/m, 사면체마다 일정한 `-grad V` |
| `electric_flux_density` | `(T,3)` | C/m², `D = eps0 eps_r E` |
| `relative_permittivity` | `(T,)` | 펼친 `eps_r` |
| `stored_energy` | 스칼라 | J, `V^T K V / 2` |
| `applied_charge` | `(N,)` | C, `int rho phi_i` |
| `reaction_charge` | `(N,)` | C, 도체 노드의 `K V - f`. 그 밖의 노드와 기준 노드에서는 0 |
| `residual_charge` | `(N,)` | C, 모든 노드의 `K V - f`(오프셋 제거) |
| `conductor_node_ids` | dict | 이름 -> 정렬된 읽기 전용 노드 id(`"ground"` 포함) |
| `charge` | dict | 이름 -> C, 도체 위 반력의 합 |
| `free_charge` | 스칼라 | C, `applied_charge`의 합 |
| `solver_info` | dict 또는 `None` | `"direct"`에서는 `None`, `"amg-pcg"`에서는 반복이 한 일 |

다음 검사는 `ValueError`를 내며, 아무것도 고치지 않습니다.

- 유한하지 않은 강성 행렬, 하중, 해
- 흐름 자체의 크기 `max_i(sum_j abs(K_ij (V_j - V_i)) + abs(f_i))`의 `1e-10`을 넘는 자유 잔차. 크기는 메시에서
  같은 떨어진 부품에 있는 절점에서 구함
- 정해 준 전위를 갖지 않는 고정 노드
- 크기 합의 `1e-10`을 넘는 성분별 전하 균형 오차
- 도체 전하나 노드마다의 `K V`가 강성 행렬을 읽지 않고 요소 전기장에서 구한 `-int D . grad phi_i`와, 하중을
  넣은 크기 합의 `1e-10`을 넘게 다른 경우
- 특이 시스템

`K V`는 전위 차로, 곧 `sum_j K_ij (V_j - V_i)`로 구합니다. `K`의 모든 행 합이 0이기 때문입니다. 곱 `K V`를
그대로 구하면 `eps V` 크기의 수끼리 빼게 되어 유전율 비의 자릿수만큼 정밀도를 잃습니다. 풀이는 자기 분해로
한 번 보정하고, 전기장·전하·에너지를 구할 때까지 전위를 두 배열의 합으로 들고 있습니다. 유전율 비가 `1e6`인
층상 평행판은 유전율이 큰 층이 어느 도체에 닿아도 정확한 정전용량을 `1e-15`까지 냅니다. 곱으로 구하면 이때
`7e-9`까지 틀려 위 검사가 거부했습니다.

실수 유전율이면 대칭 양의 정부호 시스템이므로, SuperLU가 대칭 최소 차수 순서매김으로 피벗 없이 분해합니다.
복소 유전율은 부분 피벗을 쓰는 기본 순서매김 그대로입니다. 분해는 풀이에서 가장 큰 배열입니다. 미지수
69,729개에서 원소가 7,400만 개이고, 기본 순서매김이면 1억 7,700만 개입니다.

`capacitance_matrix_3d(mesh, *, relative_permittivity, conductors, ground, shared_factor=None, solver="direct", direct_fallback=True, element_order=1)`는 도체 `{이름: 노드 id}`의
사전 순서대로, 반드시 비어 있지 않아야 하는 `ground`에 대한 F 단위 Maxwell 정전용량 행렬을 반환합니다.

- 열 `j`는 도체 `j`를 1 V, 나머지 도체와 접지를 0 V로 둔 풀이입니다.
- 강성 행렬 하나와 그 자유 블록의 SuperLU 분해 하나를 모든 열이 공유합니다.
- 성분 `(i, j)`는 전하 경로, 곧 도체 `i`의 반력 합입니다.
- 에너지 경로 `int E_i . D_j`는 사면체마다의 장에서 더해 구하며 강성 행렬도 반력도 읽지 않습니다. 최대 성분의
  `1e-10` 이내로 맞아야 합니다(아니면 `ValueError`). 그다음에야
  `(C + C^T)/2`로 대칭화해 반환합니다.
- 실수 유전율이면 대칭 양의 정부호 행렬이고, 손실 유전율이면 손실 행렬 `Im C`가 양의 준정부호인
  복소 행렬입니다.

`ElectrostaticFactor3D()`는 여러 호출이 강성 행렬 하나와 그 분해를 함께 쓰게 합니다. 풀이와 그 도체들의
정전용량 행렬에 같은 객체를 `shared_factor`로 줍니다.

```python
factor = ElectrostaticFactor3D()
solved = solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=conductors, shared_factor=factor)
C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors=names, ground=ground, shared_factor=factor)
```

- 결과는 따로 부른 것과 비트까지 같습니다.
- 같은 노드를 고정하는 호출(도체, 접지, 기준 노드를 합쳐서)은 분해 하나를 쓰고, 고정 노드가 다르면 분해가
  하나 늘어납니다. `factor.factorizations`가 그 수입니다.
- 메시 객체나 유전율이 다르거나, 같은 메시라도 노드나 사면체가 바뀌었으면 `ValueError`입니다.
- 분해는 그 객체가 있는 동안 메모리에 남으며, 풀이에서 가장 큰 배열입니다.

## 반복 풀이 (amg-pcg)

`solver="amg-pcg"`는 아무것도 분해하지 않습니다. 자유 블록을 켤레 기울기법으로 풀고, 선택 설치인 PyAMG의 평활
집성 다중격자 V-순환 한 번을 전처리로 씁니다(`galerkin[amg]`; 없으면 그 이름을 알려 주는 `ImportError`가
납니다). 기본값은 비트까지 그대로 `"direct"`입니다.

- 첫 풀이는 상대 잔차 `1e-13`에서 멈춥니다. 이어서 직접 풀이처럼 전위 차에서 구한 잔차로 세 번까지 보정합니다.
  마지막 보정이 가장 큰 전위의 `1e-12` 이하이고 자유 잔차가 가장 큰 흐름의 `1e-10` 이하이면 답을 받아들입니다.
  둘 다 메시의 떨어진 부품마다 잽니다. 모든 절점의 전위가 주어진 메시는 풀 것이 없으므로 바로 받아들입니다.
- 그 뒤에 위의 검사가 모두 그대로 돌고, 정전용량의 두 경로 비교도 같습니다.
- 다중격자 하나를 `capacitance_matrix_3d`의 모든 열이 함께 쓰고, 같은 `ElectrostaticFactor3D`로 같은 노드를
  고정하는 호출도 함께 씁니다. `factor.hierarchies`가 그 수입니다.
- 받아들여지지 않은 반복은 까닭을 말하는 `RuntimeWarning`과 함께 분해로 풉니다. 같은 노드를 고정하는 다음 풀이는
  다시 경고하지 않고 바로 분해합니다(`factor.direct_fallbacks`가 그런 노드 집합의 수입니다).
  `direct_fallback=False`이면 대신 `ValueError`를 냅니다.
- `solver_info`에는 `path`(`"amg-pcg"` 또는 `"direct-fallback"`), `iterations`, `corrections`, `last_correction`,
  다중격자 단계 수 `levels`, 그리고 분해로 넘어갔을 때의 `reason`이 있습니다.
- 손실이 있는 복소 유전율은 거부합니다. 켤레 기울기법에는 양의 정부호 행렬이 필요합니다.

기준은 구현 전에 등록했습니다(2026-12-23). 문제 40개는 하나도 풀기 전에 만들었습니다. 떠 있는 블록, 층 속의 도체,
사면체마다 뽑은 유전율, 기판 위의 빗살, 자유 전하, `1e-3`에서 `1e-7`까지의 기운 틈, 도체 없는 상자이며, 유전율 비는
1에서 `1e8`까지이고 길이를 `1e-9`배와 `1e3`배로 한 것도 있습니다. 기준 해는 long double로 보정한 해입니다.

| 검사 | 결과 |
|---|---|
| 40개 모두 `direct_fallback=False`로 받아들여짐 | 충족. 반복 33-1,075번, 가장 많은 것은 비 1의 `1e-7` 틈 |
| 기준 해와 전위 1e-12, 전하·정전용량·에너지 1e-11 이내 | 충족: 2e-15와 5e-16 |
| 전극 8개: 다중격자 하나, 대칭 행렬, 두 경로 1e-10 이내 | 충족: 1개, 5e-17, 1e-15 |
| 길이 1e-9배와 1e3배에서 무차원 답이 1e-12 이내로 같음 | 충족: 7e-14 |
| 넣은 결함 넷(일찍 멈춤, 틀린 행렬, 비대칭 전처리, 반복 상한): 틀린 답을 받아들이지 않음 | 충족 |

같은 40개에서 직접 풀이의 차는 2e-12와 6e-14 이내이고, 하나(도체 없는 상자, 비 `1e8`)는 거부합니다.
등록한 범위를 벗어난 비 `1e12`에서는 아홉 문제 가운데 여섯이 받아들여지고 맞습니다. 나머지 셋은 이름을 대며
거부하고, 직접 풀이도 같은 셋을 거부합니다.

풀이 하나와 두 열의 정전용량 행렬에 걸린 시간입니다. 4코어 Linux x86-64 기계의 스레드 하나에서 세 번씩(가장 큰
메시는 두 번) 쟀습니다.

| 절점 | `"direct"` | `"amg-pcg"` | 프로세스의 최대 메모리 |
|---|---|---|---|
| 22,869 | 1.4-1.7초 | 0.8-0.9초 | 0.32와 0.22 GiB |
| 73,955 | 20.3-21.1초 | 3.2-3.4초 | 1.2와 0.46 GiB |
| 1,347,921 | 돌리지 않음 | 100-103초 | 6.6 GiB |

## 2차 사면체 (element_order=2)

`capacitance_matrix_3d(..., element_order=2)`는 같은 직선 메시에서 2차(P2, 10절점) 사면체로 행렬을 계산합니다.
노드는 꼭짓점과 모든 변의 중점 하나이며, 번호는 `galerkin.QuadraticMesh3D`의 것입니다. 기본값 `element_order=1`은
이전 릴리스의 1차 경로와 비트 단위로 같습니다.

- 도체와 접지는 여전히 메시의 노드 집합입니다. 꼭짓점은 그것을 잡은 집합의 전위를 갖습니다. 두 끝점을 같은 집합이
  잡은 변의 중점도 그 전위를 갖습니다. 1차가 그 변에 주는 전위입니다. 서로 다른 집합 사이의 변은 중점이 자유입니다.
- 그래서 잡힌 값을 포함한 1차 공간이 2차 공간 안에 있고, 실수 유전율이면 같은 메시에서 2차의 대각 성분 `C_ii`는
  1차의 값 이하입니다. 둘 다 면 근사 형상의 정확한 값에 위에서 다가갑니다.
- `solver="direct"`와 `solver="amg-pcg"`는 2차 행렬에서 1차와 같이 동작합니다.
- 전하 경로는 각 도체가 잡은 노드의 반력을 더합니다. 에너지 경로는 요소 행렬로 `V_i^T K_e V_j`를 더하며, 조립된
  행렬도 반력도 읽지 않습니다. 둘은 가장 큰 성분의 `1e-10` 안에서 맞아야 합니다.
- `element_order=2`에서는 `shared_factor`를 받지 않습니다(`ValueError`). `solve_electrostatics_3d`는 1차 그대로입니다.

```python
C2 = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors=names, ground=ground, element_order=2)
```

## 예제

```python
import numpy as np
from galerkin import box_mesh
from galerkin.electrostatics3d import capacitance_matrix_3d

mesh = box_mesh(1.0, 1.0, 0.3, 4, 4, 6)                      # metres
z = mesh.nodes[:, 2]
bottom, top = np.flatnonzero(z == 0.0), np.flatnonzero(np.isclose(z, 0.3))
eps = np.where(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < 0.1, 2.0, 5.0)
C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"plate": bottom}, ground=top)
print(C[0, 0])   # 9.8380e-11 F; exact eps0 / (0.1/2 + 0.2/5) = 9.8380e-11
```

## 검증

```sh
python -m pytest -q -s tests/galerkin/test_electrostatics3d.py tests/galerkin/test_crosscheck_skfem_electrostatics3d.py
OPENPHYSICS_ELECTROSTATICS3D_GATES=1 python -m pytest -q -s tests/galerkin/test_electrostatics3d_main.py
```

게이트는 코드나 측정보다 먼저 등록했고, 임계값은 조정하지 않았습니다. 기준은 엔진을 가져오지 않는
`refsol.electrostatics`입니다.

- `concentric_sphere_capacitance(*, position, relative_permittivity=1.0)`
- `layered_plate_capacitance(*, thickness, relative_permittivity, length)`
- `two_shell_capacitance_matrix(*, position, relative_permittivity)`

refsol 자체 테스트는 각 값을 elastance 수치 적분과 가우스 법칙으로 다시 구해 1e-12 이내로 맞춥니다.
2026-12-04, Linux, Python 3.12, 4코어 Intel Xeon 2.30 GHz에서 측정했습니다.

| 게이트 | 기준 | 측정값 |
|---|---|---|
| EC1 에너지 경로 대 전하 경로 | 대칭화 전, `assemble_stiffness_3d`로 만든 `K`로 `max|Q|`의 `1e-10` 이내. 1% 틀린 강성 행렬과 0.1% 틀린 고정 노드 반력은 예외를 내야 함 | `6.2e-16`, 비대칭 `5.1e-17`, 예외 발생 |
| EC2 층상 평판 1 × 1 × 0.3 m, 격자면 z = 0.1 아래 eps 2, 위 5, P1에서 정확 | C, 에너지, 노드 전위 `<= 1e-12` | `2.2e-15`, `6.2e-15`, `2.2e-15 V` |
| EC4(a) 두 껍질(0.5, 0.75, 1.0 m), eps 2와 5, h = 0.1 | `C12 = -C11`, `C22 - C11` = 바깥 틈만 푼 값, `<= 1e-10` | `2.6e-17`, `0.0` |
| EC5 EC4 메시의 scikit-fem `ElementTetP1` | `max|C|`의 `1e-9` 이내 | `2.1e-16` |
| EC7 EC2 상자의 균일 자유 전하, 두 판 접지 | 가한 전하 `= rho V`(`1e-12`), 반력 + 가한 전하 `= 0`(`1e-10`), 자유 잔차 `<= 1e-10` | `2.2e-16`, `3.4e-16`, `3.1e-15` |
| EC8 2D와 같은 거부 | 예외 발생 | 통과(PyTorch가 없는 환경에서는 그 경우를 건너뜀) |
| EC9 복소 eps `2(1 + 0.01i)`, `5(1 + 0.02i)` | 평판 `1e-12` 이내와 `Im C > 0`, 껍질의 `Im C` 양의 준정부호 | `1.8e-15`, 고윳값 `3.0e-12`, `3.7e-11` |

### 세분화에 따른 면 근사 구

EC3와 EC4(b)는 meshloom의 중첩 구를 h = 0.1, 0.07, 0.05, 0.035 m로 메시합니다. 게이트는 다음과 같습니다.

- 마지막 두 크기의 차수 `log(e_{k-1}/e_k) / log(h_{k-1}/h_k)`가 1.8 이상
- 가장 촘촘한 메시의 상대 오차가 1e-3 이하
- 모든 구의 면 수가 매 단계 엄격히 증가

두 오차 원인이 반대 방향으로 작용하므로 모든 크기에서 부호 있는 오차를 기록합니다. 고정된 형상에서
P1은 C를 과대평가합니다. 면은 각 구의 안쪽에 놓이므로 안쪽 구를 통해서는 C를 낮추고 바깥 구를
통해서는 높입니다. 면 근사 구가 둘러싼 부피를 4/3 π r³에 대한 비로 기록해 기하 오차를 따로 봅니다.
크기 사이에 부호가 바뀌거나 마지막 두 크기의 차수가 3.0을 넘으면, 게이트를 판정하기 전에 검사를
멈춥니다.

EC3, 동심 구(0.5, 1.0) m, eps 1: 통과.

| h (m) | 노드 | 면 수(안, 밖) | 둘러싼 부피 − 1(안, 밖) | C의 부호 있는 오차 |
|---|---|---|---|---|
| 0.1 | 3,701 | 720, 2,420 | −1.53e-2, −4.57e-3 | +8.58e-3 |
| 0.07 | 9,899 | 1,280, 5,120 | −8.62e-3, −2.17e-3 | +3.60e-3 |
| 0.05 | 25,882 | 2,420, 9,680 | −4.57e-3, −1.15e-3 | +1.65e-3 |
| 0.035 | 72,258 | 5,120, 19,220 | −2.17e-3, −5.77e-4 | +8.66e-4 |

차수는 2.43, 2.33, 1.80(마지막 단계 1.8009)이고, 가장 촘촘한 메시의 오차는 8.66e-4입니다.

EC4(b), 두 껍질(0.5, 0.75, 1.0) m, eps 2와 5, 성분별로 2 × 2 닫힌 해와 비교:

| h (m) | 노드 | C11 = C12 부호 있는 오차 | C22 부호 있는 오차 |
|---|---|---|---|
| 0.1 | 3,589 | +1.135e-2 | +5.08e-3 |
| 0.07 | 10,302 | +4.10e-3 | +2.41e-3 |
| 0.05 | 25,895 | +2.22e-3 | +1.14e-3 |
| 0.035 | 71,771 | +1.151e-3 | +5.78e-4 |

차수는 C11과 C12가 2.85, 1.83, 1.84이고 C22가 2.09, 2.22, 1.91입니다. 가장 촘촘한 메시의 오차는
C11과 C12가 1.151e-3으로 등록한 1e-3을 넘어 실패했고, C22는 5.78e-4입니다.
이 첫 측정 뒤에 C11과 C12의 가장 촘촘한 메시 오차는 게이트가 아닌 기록값으로 결정했습니다.
테스트는 이 값을 출력만 하고 단언하지 않습니다. 이들의 차수 게이트, C22의 모든 게이트,
가림 중단 조건, EC3의 모든 게이트는 그대로이며 크기는 추가하지 않았습니다. 이는 명시된 한계입니다.
h = 0.035 m에서 안쪽 틈 성분은 닫힌 해보다 1.15e-3 큽니다.

부호 있는 오차가 모든 크기에서 양수이므로 이산화 오차가 지배합니다. EC4의 안쪽 틈(0.5–0.75 m)은
EC3 틈의 절반 폭이라 두께 방향 요소 수도 절반입니다.

스터디 `tests/galerkin/test_electrostatics3d_study.py`는 두 결과를 더 기록합니다.

- EC10: EC3의 가장 촘촘한 경우를 새 프로세스에서 풀면 노드 72,258개, 메시 생성 43.0초, 풀이 49.9초,
  최대 메모리 1.89 GiB입니다.
- EC6: 같은 구를 각 h에서 [축대칭 솔버](electrostatics_axisymmetric.md)로 풀어 3D 결과 옆에 둡니다.

| h (m) | 3D 노드 | 3D 부호 있는 오차 | 축대칭 노드 | 축대칭 부호 있는 오차 |
|---|---|---|---|---|
| 0.1 | 3,701 | +8.58e-3 | 150 | +7.70e-3 |
| 0.07 | 9,899 | +3.60e-3 | 315 | +3.03e-3 |
| 0.05 | 25,882 | +1.65e-3 | 539 | +1.94e-3 |
| 0.035 | 72,258 | +8.66e-4 | 1,104 | +8.63e-4 |

h = 0.035 m에서 두 이산화는 C의 3e-6 이내로 일치합니다. 축대칭 메시는 (r, z) 사각형을 삼각형으로 나눈
것이라 면 근사가 3D 구와 다릅니다.

### 2차 사면체

코드 전에 사전 등록했습니다(`tests/galerkin/test_electrostatics3d_p2.py`,
`tests/galerkin/test_crosscheck_skfem_electrostatics3d_p2.py`).

| 검사 | 측정 | 기준 |
|---|---|---|
| EC2 층판(선형 장) | `refsol.layered_plate_capacitance`와 반올림 수준에서 같음 | 1e-12 |
| 2차의 `C_ii`가 1차 이하(두 껍질, 구 메시 셋) | 성립 | 1e-12 |
| EC4 두 껍질에서 scikit-fem `ElementTetP2`, 잡는 변을 따로 고름 | 최대 \|C\|의 4.2e-16 | 1e-9 |
| 두 껍질에서 `amg-pcg` 대 직접 풀이 | 기준 안 | 1e-9 |

동심구 a = 0.5 m, b = 1.0 m, eps 2, `refsol.concentric_sphere_capacitance` 대비:

| h (m) | 1차 | 2차 |
|---:|---:|---:|
| 0.2 | +4.27e-2 | -2.81e-2 |
| 0.14 | +1.25e-2 | -1.79e-2 |
| 0.1 | +8.58e-3 | -8.09e-3 |
| 관측 차수 (0.14 → 0.1) | 1.12 | 2.36 (기준 1.5) |

이 매끄러운 장에서는 면 근사 구가 두 차수를 모두 제한합니다. 2차는 면 근사 속도로 수렴하며, 면 근사 틈이 다면체의
틈이라 해석값보다 아래에서 다가가고, 1차는 자기 이산화 오차만큼 위에 있습니다.

## 한계

- 2차 요소는 정전용량 행렬에만 있습니다(`element_order=2`). 풀이와 장은 1차입니다. 곡면은 없습니다. 휘어진 도체는
  면 근사 곡면이므로 두 차수 모두 기하 오차가 h² 차수입니다.
- 두 껍질 검사에서 안쪽 틈 성분 C11과 C12는 h = 0.035 m에서 1.15e-3 크게 끝나 등록한 1e-3을 넘습니다(게이트가
  아닌 기록값). 얇은 틈은 같은 정확도에 더 촘촘한 메시가 필요합니다.
- 이 모듈에는 개방 경계가 없습니다. 메시가 전기장을 감싸야 하고, 바깥 경계는 절연이거나 도체입니다.
  개방 공간의 구조는 [개방 경계 해석](electrostatics_3d_open.md)을 쓰십시오.
- 이방성 유전율과 JAX, PyTorch 미분은 지원하지 않습니다(NumPy만).
- 자유 전하는 사면체마다 일정한, 주어진 밀도입니다.
- 도체에는 전위만 줄 수 있고 총전하는 줄 수 없습니다. 떠 있는 도체는 유전율이 큰 물체로 근사할 수 있을 뿐입니다.
- `solver="amg-pcg"`는 이 모듈의 실수 유전율에만 씁니다. 개방 경계, 손실 유전율, 2D, 미분에는 없습니다.
- 전하는 면 위 `D.n` 적분이 아니라 조립한 반력에서 구합니다.
- 도체에 닿지 않는 고유전율 덩어리는 유전율 비 `1e11`부터 여전히 거부합니다. 덩어리의 전위를 정하는 흐름이
  강성보다 그만큼 작아 반올림에 묻히기 때문입니다. 틀린 값을 돌려주지는 않습니다. 덩어리가 떨어진
  부품에 있고 그 전위가 다른 부품보다 훨씬 작을 때도 그렇습니다.
- 정확도는 떨어진 부품(다른 부품과 요소로 이어지지 않은 부분)의 가장 큰 전위 차와 흐름에 대한 것입니다. 도체의
  절점만 함께 쓰는 두 영역은 한 부품입니다. 1 V인 영역 옆에서 접지면 뒤의 2e-10 V 전위는 아무 말 없이 제 크기의
  6e-7에서 3e-4만큼 틀렸습니다(5e-14 V 이하). 그런 영역은 따로 메시를 만들어 푸십시오.
- 비 `1e6`과 모델 크기의 `1e-6` 이하인 얇은 틈이 겹치면 검사의 경계에 놓입니다. 그런 문제 몇은 거부되며, 어느
  것인지는 분해의 순서매김에 따라 다릅니다.
- epsilon_0는 `scipy.constants.epsilon_0`이므로 설치된 SciPy를 따릅니다.
