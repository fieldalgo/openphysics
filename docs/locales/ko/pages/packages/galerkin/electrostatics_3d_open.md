# 개방 공간의 3D 정전기

[English](../../../../../packages/galerkin/electrostatics_3d_open.md) | **한국어**

`galerkin.electrostatics3d_open`은 [3D 정전 문제](electrostatics_3d.md)를 무한대에서 `V -> 0`인
조건으로 풉니다. 메시는 구면에서 끝나고, 그 바깥 공간은 Kelvin 변환한 사본이 정확히 담당합니다.
유한한 거리의 접지 또는 절연 상자가 더 이상 필요 없고, 그 절단 오차도 사라집니다. 반지름 `a`인
고립 구를 접지 구 `R` 안에 두면 `C = 4 pi eps a R / (R - a)`가 되어 `R = 3a/2`에서 50 % 크게
나오지만, 개방 해석에는 이산화 오차만 남습니다.

```python
import numpy as np
from galerkin.electrostatics3d_open import capacitance_matrix_3d_open
from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets

cube = box_mesh(2.0, 2.0, 2.0, 12, 12, 12)                 # 반지름 1 m 공으로 누름
corner = cube.nodes - 1.0
size = np.abs(corner).max(axis=1)
nodes = corner * (size / np.maximum(np.linalg.norm(corner, axis=1), 1e-300))[:, None]
outside = size[cube.tets].min(axis=1) > 0.4                # 반지름 0.5 m 도체를 비움
used, tets = np.unique(cube.tets[outside], return_inverse=True)
nodes, size = nodes[used], size[used]
bare = Mesh3D(nodes, tets.reshape(-1, 4))
sphere, shell = np.flatnonzero(size < 0.6), np.flatnonzero(size > 0.99)
mesh = Mesh3D(nodes, bare.tets, tagged_faces=tag_faces_by_node_sets(bare, {"ball": sphere, "outer": shell}))
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"ball": sphere},
                               open_boundary="outer")
```

인자:

```text
from galerkin.electrostatics3d_open import (solve_electrostatics_3d_open, capacitance_matrix_3d_open,
                                            kelvin_image_mesh)

solve_electrostatics_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                             free_charge_density=None, image_layers=None, plane=None, plane_condition=None)
capacitance_matrix_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                           image_layers=None, plane=None, plane_condition=None)
kelvin_image_mesh(mesh, open_boundary, *, plane=None, image_layers=None)
```

`relative_permittivity`, `conductors`, `ground`, `free_charge_density`는 `solve_electrostatics_3d`와
같습니다. galerkin.electrostatics3d 자체는 바뀌지 않습니다.

## 경계

`open_boundary`는 메시의 면 태그입니다(`mesh.tagged_faces`, 또는 바깥 면을 찾아 쓰는
`mesh.boundary`의 노드 집합). 그 면들은 닫힌 곡면 하나를 이루고, 노드는 한 구면
`|x - c| = R` 위에 `1e-8 R` 안으로 놓여야 합니다. 중심과 반지름은 맞춤으로 구합니다. 그 바깥은
균질하고 전하가 없어야 하며, 유전율은 구면을 따라 놓인 사면체의 값(하나의 값, 실수 또는 손실
있는 복소수)입니다. 구면 위에 도체나 접지 노드가 있으면 안 되고, 도체 이름으로 `"infinity"`는
쓸 수 없습니다. 안쪽 메시는 자유입니다: 유전체, 노드 집합 도체(속이 찬 것 또는 두께 0), 자유
전하. 메시의 연결된 각 부분은 구면에 닿거나 도체를 가져야 하며, 무한대가 기준이므로 기준 전위는
필요 없습니다.

## 방법

구 바깥에서 조화이고 무한대에서 `u -> 0`인 `u`의 Kelvin 상

```text
w(y) = (R / |y - c|) u(c + R^2 (y - c) / |y - c|^2),   |y - c| < R
```

은 공 전체에서 조화이고 정칙이며(중심이 무한대에 해당), 구면에서 `u`와 같고,

```text
int_{|x-c|>R} |grad u|^2 dx = int_{|y-c|<R} |grad w|^2 dy + (1/R) int_S w^2 dS
```

를 만족합니다. 따라서 바깥 에너지는 상(image) 공 위의 두 번째 P1 강성과 구면 위의 면 질량 항이며,
둘 다 `eps0 eps_out`을 곱합니다. 둘 다 희소·대칭이고 상 공은 구면 노드를 메시와 공유하므로,
문제는 하나의 희소 대칭 연립방정식으로 남습니다.

- **상 메시.** `kelvin_image_mesh`는 구면 삼각형을 반지름 `R (1 - k/L)`, `k = 0 .. L-1`에
  복사하고, 사본 사이의 각 프리즘을 전역 꼭짓점 순서로 사면체 세 개로 나누며(이웃 프리즘이 모든
  사각형 면에서 일치), 가장 안쪽 사본을 중심 노드에 잇습니다. `L`은 `image_layers`이고 기본값은
  `ceil(R / 구면의 평균 변 길이)`입니다. 상 `Mesh3D`, 맞춘 중심과 반지름, 구면의 면, 상 노드에서
  결합 연립방정식 미지수로의 대응, 중심 노드, 가장 큰 이면각을 돌려줍니다.
- **무한원의 전하.** `charge["infinity"]`는 `-(eps0 eps_out / R) int_S V`, 즉 구면을 지나는 선속의
  음수이므로 도체·자유·무한원 전하의 합이 0입니다(`1e-10`으로 확인, 아니면 ValueError).
  `4 pi eps0 eps_out R w(c)`는 이산화에 따라 정확도가 정해지는 순 전하의 독립 추정값입니다.
- **전하 검사.** [닫힌 풀이](electrostatics_3d.md)처럼 도체마다의 전하가 바깥을 포함한 요소 전기장의 흐름과
  크기 합의 `1e-10` 안에서 맞아야 하고, 아니면 ValueError입니다. 이 검사는 풀이가 쓴 기울기, 부피, 경계 항을 그대로 쓰므로
  그것들이 틀린 것은 보지 못합니다.
- **에너지.** `stored_energy`는 바깥을 포함한 전 공간의 에너지입니다.
- **정전용량 행렬.** 무한대(와 선택적 접지)에 대한 도체 행렬이며, 다른 도체는 모두 0 V입니다.
  `capacitance_matrix_3d`와 같이 전하 경로가 바깥을 포함한 요소 전기장의 에너지 `int E_i . D_j`와
  가장 큰 성분의 `1e-10` 안에서 일치해야 하고, 그 뒤 대칭화합니다.
- **큰 유전율 비.** `K V` 가운데 부피의 몫은 전위 차로 구하고, [닫힌 풀이](electrostatics_3d.md)처럼 자기 분해로
  한 번 보정합니다. 전에는 비가 약 `1e5`부터 올바른 문제도 거부될 수 있었고, 이제 비 `1e4`에서 `1e6`까지의 문제
  72개에서 거부가 없습니다.
- **풀이.** 고정 노드 집합마다 자유 블록을 SuperLU의 대칭 모드(`A^T + A`의 최소 차수 순서, 행
  피벗 없음)로 한 번 분해해 모든 열에 다시 씁니다.

다른 방법들과 비교한 뒤 이 방법을 골랐습니다. 1차 Robin 조건 `dV/dn = -V/R`은 중심에 있는 단극에만
정확합니다. [축대칭 개방 경계](electrostatics_open_boundary.md)가 쓰는 구면 조화 Dirichlet-to-Neumann
사상은 정확하지만 구면 노드의 모든 쌍을 잇기 때문에 3D에서는 수천 행의 밀집 블록이 됩니다. 무한
요소는 특수 형상 함수가 필요합니다. 경계 요소 바깥과의 결합은 구가 아닌 경계와 층진 바깥을 허용하지만
밀집 블록과 특이 적분이 필요하며, 제공하지 않습니다.

## 예: 두 구

```python
import numpy as np
from galerkin.electrostatics3d_open import capacitance_matrix_3d_open

# mesh: 두 구형 구멍(반지름 0.5, z = -0.75와 z = 0.75)이 있는 공 |x| < 1.6; 바깥 면 태그 "outer";
# a, b: 두 구멍 표면의 노드 번호
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer",
                               conductors={"a": a, "b": b})
# h = 0.1에서 C / (4 pi eps0): [[0.5761, -0.1965], [-0.1965, 0.5761]]; 급수 해는
# [[0.5731, -0.1945], [-0.1945, 0.5731]]
```

## 검증

```sh
python -m pytest -q tests/galerkin/test_electrostatics3d_open.py \
  tests/galerkin/test_electrostatics3d_open_meshloom.py tests/galerkin/test_electrostatics3d_open_heavy.py
OPENPHYSICS_OPEN3D_HEAVY=1 python -m pytest -q tests/galerkin/test_electrostatics3d_open_heavy.py
```

판정 기준은 엔진을 처음 돌리기 전에 등록했고 완화하지 않습니다. 기준값은 엔진과 독립입니다:
닫힌 꼴(동심 쌍은 `refsol.electrostatics.open_shell_capacitance_matrix`), refsol의 두 구 이구면(bispherical)
급수(`two_sphere_capacitance_matrix`, 영상 전하 재귀와 `1e-12`로 대조), 단위 정육면체에는
저장한 Bempp-cl 0.4.2 값(모서리당 8, 16, 32칸 정육면체 표면 위 P0 단층 퍼텐셜, Richardson 외삽:
`C / (4 pi eps0 L) = 0.660685`; Bempp-cl은 MIT 라이선스이며 어떤 시험도 가져오지 않음). 두 구 경우의
Bempp-cl 값은 급수와 `2.1e-4` 안에서 맞습니다. 오차는 기준값 대비 상대값(행렬 성분은 기준 대각
성분 중 가장 큰 값 대비)입니다. 구조 메시는 주파수 `n`의 측지 구를 기하 간격 반지름에 복사한 것이고,
비구조 메시는 meshloom이 만듭니다. Linux, Python 3.12에서 측정했습니다.

| Id | 경우 | 기준 | 측정값 | 판정 |
|---|---|---|---|---|
| K0b | 모든 풀이 | 도체 + 자유 + 무한원 전하 = 0, 1e-10 | 최대 9e-14 | 충족 |
| K0c | 모든 상 공 | 구면 면으로 둘러싸인 유효 메시, 이면각 < 170도 | 유효, 최대 126도 | 충족 |
| K0d | 중심 밖 구, h = 0.2 | 메시를 옮기고 돌려도 C 변화 < 1e-10 | 2.2e-15 | 충족 |
| K1 | 고립 구 a = 0.5, eps 2, 구조 메시, R = 0.75, 1, 1.5, n = 4, 8, 16 | 차수 > 1.8 (8에서 16), n = 16 < 2e-3, R에 따른 퍼짐 < 1e-3 | n = 16: -3.7e-4, 7.9e-5, 4.9e-4; 차수 2.00, 1.96, 1.99 | 충족 |
| K2 | 같은 메시에서 구면을 접지 | 개방 오차 < 접지 오차의 0.05 | n = 16에서 접지 +200 %, +100 %, +50 % | 충족 |
| K3 | 안쪽 구 0.5, eps 3 간극 0.75까지, 도체 껍질 1까지, eps 2로 R = 1.5까지 | C12 = -C11, 1e-10; n = 16 < 2e-3; 차수 > 1.8 | 3e-16; 8.9e-4; 2.00 | 충족 |
| K4 | z = 0.4의 구 0.5, R = 1.2, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, 감소, 접지 오차의 0.1 미만 | 1.31e-2, 3.22e-3, 1.22e-3; 접지 +92 % | 충족 |
| K5 | z = ±0.75의 구 0.5 두 개, R = 1.6, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, 감소, 대칭 5e-3, C12 < 0, 양의 정부호 | 2.00e-2, 5.23e-3, 2.18e-3; 4.1e-5 | 충족 |
| K6 | z = -0.4의 구 0.5와 z = 0.6의 구 0.25, R = 1.3, h = 0.1, 0.07 | h = 0.1 < 2e-2, 감소 | 9.88e-3, 4.85e-3 | 충족 |
| K7 | 원판 a = 0.5(두께 0), R = 1, h = 0.1, 0.07, 0.05, 8 eps0 a 대비 | h = 0.1 < 5e-2; 감소; 차수 > 0.5 | 7.26e-2, 4.96e-2, 3.50e-2; 차수 1.04 (0.07에서 0.05) | h = 0.1: registered, not met; 감소·차수: 충족 |
| K8 | 상 중심 값으로 구한 순 전하 | < 1e-2 (K1 n = 16, K4 h = 0.1) | 1.2e-3, 1.8e-3 | 충족 |
| K9 | eps 2 (1 + 0.1 i), 균질 | C가 eps 배로 1e-12 안, Im C >= 0 | 2.0e-15 | 충족 |
| K10 | 단위 정육면체, R = 1.2, h = 0.1, 0.07, Bempp-cl 대비 | h = 0.1 < 3e-2, 감소 | 1.38e-2, 9.60e-3 | 충족 |

원판의 기준은 일부러 낮게 등록했습니다. 얇은 원판의 전하 밀도는 가장자리에서 특이하므로(가장자리까지
거리의 `r^-1/2`꼴), 균일 메시에서 에너지와 정전용량은 2차가 아니라 `h`의 1차 정도로 수렴합니다.

기본 시험 파일은 구조 행, n = 4와 8의 K2, K4, K6, K7(기록, 판정 단언 없음), K10을 돌립니다. n = 16
껍질, K5, 더 촘촘한 meshloom 행은 `OPENPHYSICS_OPEN3D_HEAVY=1`이 필요합니다.

## 비용과 상 층 수

기본 `image_layers`에서는 상 공의 노드가 안쪽 메시보다 많아질 수 있고(h = 0.1의 두 구 메시: 안쪽
노드 14857개, 상 노드는 15층에 약 40000개), 희소 분해의 채움도 함께 커집니다. 등록 기준이 아니라
나중에, 같은 메시에서 측정한 값입니다:

| 경우 | 층 수 | 오차 | 초 |
|---|---|---|---|
| K5 h = 0.1 | 15 (기본), 7, 3, 1 | 5.23e-3, 5.29e-3, 5.56e-3, 6.77e-3 | 149, 42, 12, 2 |
| K4 h = 0.1 | 11 (기본), 5, 2, 1 | 3.22e-3, 3.25e-3, 3.39e-3, 3.66e-3 | 20, 6, 1, 1 |
| K1 R = 1.5 n = 16 | 14 (기본), 7, 3, 1 | 모두 4.867e-4 (중심 단극의 상은 상수) | 101, 99, 29, 19 |

`image_layers`를 반으로 줄이면 오차는 1 % 정도 늘고 시간은 대부분 줄어듭니다. 속도가 중요하면 이
값을 넘기십시오. 기본값은 바꾸지 않았습니다.

## 평면 위의 반공간

`plane`(한 평면 위에 놓인 메시의 면 태그)과 `plane_condition`을 주면 개방 공간은 무한 평면 위의 반공간이 됩니다.
평면은 전체가 접지(`"ground"`)이거나 전체가 절연(`"insulated"`, 법선 D가 0인 거울면)입니다. 메시는 평면 위에
서 있고, 평면에 중심을 둔 반구 `open_boundary`에서 끝납니다.

```python
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"pad": pad_nodes},
                               open_boundary="outer", plane="plane", plane_condition="ground")
```

- **방법.** 평면에 대한 반사로 반공간을 전 공간으로 바꾸며, 반사된 전위는 홀(접지 평면) 또는 짝(절연)입니다.
  평면에 중심을 둔 Kelvin 변환은 평면과 홀짝성을 보존하므로 위의 에너지 항등식이 반쪽씩 성립합니다. 상은
  반구의 삼각형으로 만든 반쪽 공이며, 그 평평한 면(태그 `"plane"`, `KelvinImage.plane_nodes`, `plane_normal`)이
  평면 위에 놓입니다. 접지 평면은 메시와 상의 평면 노드를 0 V로 고정하고, 절연 평면은 아무것도 더하지
  않습니다(자연 조건).
- **입력 확인.** 평면 노드가 한 평면 위에, 구의 중심이 그 평면 위에, 반구가 한쪽에 있고 그 테두리가 평면
  위에 있어야 합니다(모두 `1e-8 R`). 접지 평면 위에는 도체 노드가 있으면 안 됩니다.
- **전하.** `charge["ground"]`는 메시와 상의 고정된 평면 노드 반력을 모두 더한 값이며, `charge["ground"]`,
  도체·자유 전하, `charge["infinity"]`의 합은 0입니다. 접지 평면 위에서는 `charge["ground"]`의 메시 부분만
  물리적 전하(반구 안쪽 평면의 전하)입니다. 상의 반력과 무한원 항은 Kelvin 가중치가 붙은 값(상 전하는 물리
  전하에 `R / |x - c|`를 곱한 것)이라 먼 평면의 전하를 물리적으로 나누지 않습니다. 접지 평면 전체의 물리적
  전하는 도체·자유 전하 합의 음수입니다. 절연 평면에서는 전 공간과 같이 무한원 전하가 순 전하의 음수입니다.

### 검증 (반공간)

이 단계의 첫 실행 전에 등록한 기준입니다. 기준값은 엔진과 독립입니다: 접지 평면 위 구는 refsol의 영상 급수
(`sphere_over_ground_plane_capacitance`, 두 구 급수와 대조), 절연 평면은 두 구 급수의 `C_aa + C_ab`, 접지
평면 위 원판은 Love 적분방정식(`disk_over_ground_plane_capacitance`; Bempp-cl 영상 스크린과 1.5e-4 일치), 접지
평면 위 두 구는 저장한 Bempp-cl 0.4.2 값(구와 그 영상 위 P0 단층, Richardson 외삽:
`C / (4 pi eps0) = [[0.421025, -0.074207], [-0.074207, 0.421025]]`).

| Id | 경우 | 기준 | 측정값 | 판정 |
|---|---|---|---|---|
| H0 | 모든 풀이와 상 반쪽 공 | 균형 1e-10; 반구와 평면으로 둘러싸인 유효 반쪽 공 | 균형 최대 4e-15; 유효, 평면 노드 9e-16 R 이내, 이면각 최대 135도 | 충족 |
| H1 | 반쪽 메시와 그 거울 대칭 전체 메시(C21) | 절연 `C = C_full / 2`, 접지 `C` = 거울 도체 -1 V인 전 공간 전하, 1e-10 | 마지막 비트까지 같음(전위 2.4e-15 이내) | 충족 |
| H2 | 높이 0.75의 구 a = 0.5, 접지 평면, R = 1.5, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, 감소, 차수(0.1에서 0.07) > 1.2 | 2.48e-2, 6.58e-3, 2.75e-3; 차수 2.45 | 충족 |
| H3 | 같은 구, 절연 평면 | h = 0.1 < 1.5e-2, 감소 | 9.04e-3, 2.43e-3, 1.01e-3 | 충족 |
| H4 | 높이 1.0의 구 a = 0.5, R = 1.6, h = 0.1, 접지 | < 1.5e-2; `|charge["infinity"]| < 2e-2 |C|` | 4.75e-3; 0.279 | 첫째 충족; 둘째 registered, not met (잘못된 전제: 접지 평면 위에서 무한원 항은 물리 전하가 아님, 위 참조) |
| H5 | 반구도 접지한 H2 메시 | 개방 오차 < 절단 오차의 0.1 | 절단 +39 %, +35 %, +35 % | 충족 |
| H6 | (±0.45, 0, 0.6)의 구 a = 0.3 두 개, 접지 평면, R = 1.5, h = 0.1, 0.07, Bempp-cl 대비 | h = 0.1 각 성분 < 2e-2; 대칭 5e-3; C12 < 0; 양의 정부호; 감소 | 2.03e-2, 8.01e-3; 6.1e-4 | h = 0.1 수준: registered, not met; 나머지 충족 |
| H7 | 높이 0.25의 원판 a = 0.5, 접지 평면, R = 1.2, h = 0.1, 0.07, 0.05, Love 대비 | 감소, 차수(0.07에서 0.05) > 0.5, h = 0.05 < 5e-2 (h = 0.1은 기록만) | 1.12e-1, 7.46e-2, 5.18e-2; 차수 1.08 | h = 0.05 수준: registered, not met; 감소·차수 충족 |
| H8 | 복소 유전율 2 (1 + 0.1 i), 접지 | C가 eps 배로 1e-12 안, Im C >= 0 | 1.4e-17 | 충족 |
| H9 | 전 공간 경로 | 이 변경 전과 출력이 비트 단위로 같음(OpenBLAS 커널별) | 같음(SkylakeX, Haswell) | 충족 |
| H10 | 거부 | 각각 예외 | 예 | 충족 |

`tests/galerkin/test_electrostatics3d_halfspace.py`는 기본 실행에서 H0–H3, H5, H8, H10을 돌립니다(약 40 s).
`test_electrostatics3d_halfspace_heavy.py`는 H2 차수, H4, H6, H7을 `OPENPHYSICS_OPEN3D_HEAVY=1`에서 돌립니다.

## 한계

- 개방 경계는 구면이거나, 평면 위에서는 반구면이어야 하고, 바깥은 균질하며 전하가 없어야 합니다. 층진
  바깥(무한대까지 이어지는 기판)은 제공하지 않으며, 평면은 전체가 접지이거나 전체가 절연이어야 합니다.
- 구 바깥의 전위는 계산하지 않습니다. 상 메시 위의 상 함수 `w`를 돌려주며(`image_potential`,
  `image.mesh`), 위 변환으로 `u`를 얻습니다.
- P1만 지원합니다. 구면과 곡면 도체는 다면체로 근사되어 `O(h^2)` 기하 오차가 더해집니다.
- 직접 희소 분해: 메모리와 시간이 메시와 함께 빠르게 늘어납니다(여기서 돌린 가장 큰 경우는 h = 0.07의
  K5). 반복 풀이기는 제공하지 않습니다.
- NumPy와 SciPy만: JAX·PyTorch 미분과 비등방 유전율은 없습니다.
