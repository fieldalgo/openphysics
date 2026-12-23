# 개방 공간의 축대칭 정전기

[English](../../../../../packages/galerkin/electrostatics_open_boundary.md) | **한국어**

`open_boundary`를 쓰면 [축대칭 정전](electrostatics_axisymmetric.md) 해석과 그 정전용량
행렬이 무한대까지 뻗습니다. (r, z) 메시는 구조를 둘러싼 구면에서 끝나고, 바깥은 정확히
반영됩니다. 유한 거리의 접지 벽이 더는 필요 없습니다.

```python
import numpy as np
from galerkin.electrostatics import capacitance_matrix, solve_electrostatics
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(1.0, np.pi, 8, 24)                   # 두 구 사이의 (r, z) 반평면으로 휨
radius, angle = 1.0 + grid.nodes[:, 0], grid.nodes[:, 1]
nodes = np.column_stack([radius*np.sin(angle), -radius*np.cos(angle)])
nodes[np.isin(angle, (0.0, np.pi)), 0] = 0.0               # 축은 정확히 r = 0
tags = {"sphere": "left", "outer": "right"}                # 반지름 1 m 도체. 메시는 2 m에서 끝남
mesh = Mesh(nodes, grid.triangles, {new: grid.boundary[old] for new, old in tags.items()},
            {new: grid.boundary_edges[old] for new, old in tags.items()}, grid.regions, grid.region_names)
sphere = mesh.boundary["sphere"]
result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"ball": (sphere, 1.0)},
                              coordinate_system="axisymmetric", open_boundary="outer")
C = capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"ball": sphere},
                       coordinate_system="axisymmetric", open_boundary="outer")
```

인자:

```text
solve_electrostatics(mesh, *, relative_permittivity, conductors, ground=None, ...,
                     coordinate_system="axisymmetric", open_boundary="outer")
capacitance_matrix(mesh, *, relative_permittivity, conductors, ground=None,
                   coordinate_system="axisymmetric", open_boundary="outer")
```

## 경계

`open_boundary`는 `mesh.boundary_edges`의 태그입니다. 그 변들은 축에 중심을 둔 한 원
`r^2 + (z - c)^2 = R^2` 위에(`1e-8 R` 안에서) 있어야 하고, 연결된 호 하나로 다음 모양 중
하나여야 합니다.

| 호 | 바깥 | Legendre 차수 |
|---|---|---|
| 축에서 축까지(`theta` 0~`pi`) | 구 바깥 전 공간 | 모든 `n >= 0` |
| 축에서 평면 `z = c`까지(어느 쪽이든 반구), 평면 위 호 절점이 자유 | `R` 바깥에서 평면 `z = c`가 절연인 반공간(거울면) | 짝수 `n` |
| 위와 같되 그 절점이 `ground`(0 V)에 속함 | `R` 바깥에서 평면 `z = c`가 접지인 반공간(접지 평면) | 홀수 `n` |

구 바깥은 균질하고 전하가 없어야 합니다. 그 유전율은 호를 따라 놓인 삼각형들의
유전율이며, 모두 같은 값이어야 합니다. 그 값은 실수, 복소수(NumPy), 또는 JAX·PyTorch
값이어도 됩니다. 무한대의 `V -> 0`이 기준입니다. 호 절점에는 전위를 줄 수 없습니다.
단, 접지 평면의 평면 절점은 예외입니다. 구 안의 메시는 자유이며, 유전체·도체·자유 전하·축은
축대칭 계약과 같습니다.

## 방법과 선택

균질한 바깥에서 `V = sum_n a_n (R/rho)^(n+1) P_n(cos theta)`이고, 구면에서 모드마다
`-dV/drho = (n+1)/R V_n`입니다. 이 정확한 Dirichlet-to-Neumann(DtN) 사상이 약형식에 다음
경계 항으로 들어갑니다.

```text
eps0 eps_out sum_n (n+1)(2n+1) / (4 pi R^3 f) c_n c_n^T,   c_n,i = int phi_i P_n(cos theta) 2 pi r ds
```

여기서 구면은 `f = 1`, 반구면은 `1/2`입니다. 이 항은 경계 trace에서 대칭 양정치이며, 호
절점들 위의 밀집 블록입니다. 사영 `c_n`은 직선 변마다 Gauss 점 8개로 계산합니다. 차수는
호 변의 개수까지 둡니다(반구면에서는 변마다 차수 하나). 이제 강성 `K`가 이 항을 포함하므로
다음이 성립합니다.

- `V^T K V / 2`는 바깥까지 포함한 전 공간의 에너지입니다.
- 정전용량 행렬의 전하 방식과 에너지 방식이 여전히 일치합니다.
  둘과 풀이마다의 전하 검사가 모두 이 항을 그대로 쓰므로, 이 항이 틀린 것은 보지 못합니다.
- `charge["infinity"]`는 무한대의 전하입니다. 구면을 지나는 선속에 음부호를 붙인 값이라
  도체 전하와 자유 전하를 맞춥니다.

이 방법을 고르기 전에 다른 방법들과 비교했습니다.

- **1차 Robin** `dV/dn = -V/R`은 희소한 국소 조건입니다. 단극자에만 정확하므로, 경계
  중심에서 벗어난 구에는 절단 오차가 남습니다. `z = 0.8`에 있는 구 `a = 1`을 같은 Delaunay
  메시(h = 0.08)에서 측정했습니다.

  | R / a | DtN | Robin |
  |---|---|---|
  | 2.5 | 6.8e-4 | -2.1e-2 |
  | 3.5 | 8.1e-4 | -7.0e-3 |
  | 6 | 8.5e-4 | -6.6e-4 |

  DtN에는 이산화 오차만 남습니다. 2차 Robin 조건은 쌍극자 항을 없애지만 그보다 높은
  항은 남습니다.
- **Kelvin 변환**과 **무한 요소**도 정확하거나 고차입니다. 그러나 두 번째 사상 메시나 특수
  요소가 필요하고, 구면 경계에서는 DtN보다 정확하지 않습니다.

DtN의 비용은 호 절점 `B`개에 대한 `B x B` 밀집 블록입니다. 호 절점이 수십~수백 개인 축대칭
자오면에서는 작습니다.

## 예: 고립 원판

```python
# mesh: the quarter disk rho <= 2 a, z >= 0 in (r, z); disk nodes on z = 0, r <= a; arc tagged "outer"
result = solve_electrostatics(mesh, relative_permittivity=1.0, coordinate_system="axisymmetric",
                              open_boundary="outer", conductors={"disk": (disk_nodes, 1.0)})
C = 2 * result.charge["disk"]   # both faces: the mesh is the upper half; exact 8 eps0 a
```

원판 바깥의 평면 `z = 0`은 절연(거울면, 짝수 차수)입니다. 접지 평면 위의 원판이라면 평면
절점과 호의 평면 절점을 `ground`에 넣으세요.

## 검증

```sh
python -m pytest -q tests/galerkin/test_electrostatics_open_boundary.py
```

기준값은 시험 안에 적은 닫힌 형태로, 엔진과 독립입니다. Linux, Python 3.13.18, NumPy
2.5.4, SciPy 1.18.1에서 측정했습니다. 가장 성긴 경계 반지름 경우와 Delaunay 경우의 기준은
측정 스크립트를 한 번 돌린 뒤 정했고 "(사후)"로 표시했습니다.

| 경우 | 기준 | 측정 |
|---|---|---|
| 고립 구 `a = 1`, `eps_r = 2`, `R = 1.5, 2, 4`까지의 정렬 껍질 메시, 세분 3단계 | 차수 > 1.9, 가장 고운 메시 < 5e-4(사후); 전하 C = 에너지 C 1e-12; 구 + 무한대 전하 0 1e-10 | R = 1.5: 5.23e-3, 1.30e-3, 3.25e-4; R = 2: 3.01e-4, 7.77e-5, 1.96e-5; R = 4: 1.63e-3, 4.10e-4, 1.03e-4 (차수 2.0) |
| `z = 0.8`의 구 `a = 1`, Delaunay h = 0.1, `R = 2.5, 3.5, 6` | 각각 < 2e-3, 편차 < 1e-3(사후) | 1.16e-3, 1.33e-3, 1.40e-3 |
| 절연 평면 반구(짝수 차수), `R = 2`: 절반의 두 배 | 차수 > 1.9, 가장 고운 메시 < 1e-4 | 3.01e-4, 7.77e-5, 1.96e-5 |
| 접지 평면 위 `h = 1.5`에 중심을 둔 구 `a = 1`(홀수 차수) 대 영상 급수 `4 pi eps a sinh(alpha) sum 1/sinh(n alpha)` (C = 1.5354 × 4 pi eps a) | (R 3, h 0.1) 대 (R 5, h 0.1) 1e-3 안; (R 3, h 0.05) < 2e-3이고 더 작음(사후); 무한대 포함 전하 균형 1e-10 | 2.29e-3, 2.44e-3, 5.90e-4 |
| 고립 얇은 원판 대 `8 eps0 a`, 1/4 영역 `R = 2 a`, 테두리로 조밀해지는 고리, h = 0.2, 0.1, 0.05 | 감소, 가장 고운 메시 < 6e-3(사후) | 5.97e-3, 3.48e-3, 1.85e-3 (테두리 특이성: 차수 약 0.8) |
| `z = ±1`의 구 두 개 `a = 0.5`, `eps_r = 3`: 정전용량 행렬 | 대칭, 양정치, 대각 2e-3 안에서 같음, 상호 음수 | C / (4 pi eps a) = [[1.0784, -0.2726], [-0.2726, 1.0784]] |
| JAX 유전율: `dC/d eps_r = C / eps_r` | 1e-12 | 통과 |

시험 파일은 `open_boundary=None`일 때 Cartesian·축대칭 결과가 그대로인지도 검사합니다.
거부도 검사합니다. Cartesian 좌표, 알 수 없는 태그, 축 중심 원 위에 있지 않은 호, 호에 준
전위, `"infinity"`라는 도체, 비균질 바깥, 0이 아닌 전위의 평면 절점, 접지도 개방 경계도
없는 `capacitance_matrix`가 그 대상입니다.

## 한계

- 축대칭만 지원합니다. 평면 문제는 무한대에서 전위 0이 없으므로(순 선전하의 전위는
  `ln rho`처럼 자람) 제공하지 않습니다.
- 바깥은 균질하고 전하가 없어야 합니다. 무한대까지 이어지는 기판 같은 층상 바깥에서는
  매질이 하나만 남는 곳에 경계를 두거나, 반공간 형태의 접지 평면을 쓰세요.
- 반구면의 평면은 `R` 바깥에서 전부 절연이거나 전부 접지여야 합니다.
- 호는 다각형이라 `O(h^2)` 기하 오차가 더해집니다.
