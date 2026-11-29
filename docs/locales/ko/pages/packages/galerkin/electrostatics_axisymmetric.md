# 축대칭 정전기

[English](../../../../../packages/galerkin/electrostatics_axisymmetric.md) | **한국어**

`solve_electrostatics(..., coordinate_system="axisymmetric")`와
`capacitance_matrix(..., coordinate_system="axisymmetric")`는 회전체의 자오면 메시
(미터 단위 (r, z))에서 [2D 정전기 문제](electrostatics.md)를 풉니다. 측도
`2 pi r dr dz`로 전체 회전을 적분하므로 전하는 C, 에너지는 J, 정전용량은 F이며 깊이
1 m당 값이 아닙니다. 나머지는 평면 계약과 같습니다. 인자 이름, 도체 절점 집합, 접지,
게이지, `exp(-i omega t)` 복소 유전율, JAX·PyTorch 입력과 검사가 모두 그렇습니다.

```python
from galerkin import AxisymmetricElectrostaticsResult, capacitance_matrix, solve_electrostatics
```

## 정식화

```text
-(1/r) d/dr(r eps0 eps_r dV/dr) - d/dz(eps0 eps_r dV/dz) = rho,   E = -grad V,   D = eps0 eps_r E
int eps0 eps_r grad V . grad phi_i 2 pi r dA = int rho phi_i 2 pi r dA
```

- **강성.** P1 기울기는 삼각형에서 상수이고 `r`은 선형입니다. 따라서 요소 적분은
  무게중심 반지름 `r_c`로 정확히 `eps0 eps_r (grad phi_j . grad phi_i) A 2 pi r_c`입니다.
  축대칭 열해석이 쓰는 측도(`galerkin.core.measure.ScalarMeasure`)와 같습니다. 구적
  오차도, `1/r` 계산도 없습니다.
- **축.** 대칭축 `r = 0`은 물리 경계가 아니며 조건이 필요 없습니다. 그곳에서 `2 pi r`
  가중이 0이 되어, 약형식이 정칙성 `dV/dr = 0`을 자연스럽게 줍니다. 절점은 축 위에
  있어도 되고, `r > 0` 절점도 가진 도체(속이 찬 비아, 구, 축을 덮는 원판 전극)도
  그렇습니다. 절점이 모두 축 위에만 있는 도체나 접지는 거부합니다. 축 위의 선은 회전체에서
  면이 없으므로, 메시를 세분할수록 그 정전용량이 0으로 갑니다.
- **바깥 경계.** 평면과 같은 선택이며, 절점 집합으로 변마다 정합니다. `ground`(또는
  도체)에 넣은 절점은 디리클레입니다. 예를 들어 접지된 외함이나 접지로 둔 먼 경계가
  그렇습니다. 도체가 아닌 외부 변은 모두 절연(`D.n = 0`, 자연 조건)입니다. 예를 들어
  거울면이나, 장이 접선 방향인 절단면이 그렇습니다. 세 번째 선택인 `open_boundary`는 메시를
  구면에서 끝내고 바깥을 정확히 다룹니다(무한대에서 `V -> 0`).
  [개방 공간](electrostatics_open_boundary.md)을 보세요.
- **자유 전하.** `free_charge_density`(C/m³)는 삼각형마다 상수입니다(스칼라, 영역 표,
  또는 무게중심에서 `(r, z)`를 받는 callback). 그 하중
  `int rho phi_i 2 pi r dA = 2 pi rho A (r_1 + r_2 + r_3 + r_i) / 12`는 그 상수에 대해
  정확합니다.
- 좌표는 `r >= 0`이어야 합니다(아니면 `ValueError`). `coordinate_system`은
  `"cartesian"`(기본값이며 동작이 그대로입니다) 또는 `"axisymmetric"`입니다.

## 결과

`solve_electrostatics`는 동결 dataclass `AxisymmetricElectrostaticsResult`를
돌려줍니다. 필드는 `ElectrostaticsResult`의 필드에서 `_per_depth`를 뺀 것입니다.

| 필드 | 모양 | 단위 / 의미 |
|---|---|---|
| `mesh` | `Mesh` | 입력의 복사본 |
| `electric_potential` | `(N,)` | V |
| `electric_field`, `electric_flux_density` | `(M,2)` | V/m, C/m². 삼각형마다 `(r, z)` 성분 |
| `relative_permittivity` | `(M,)` | 펼친 `eps_r` |
| `stored_energy` | 스칼라 | J. 전체 회전의 `V^T K V / 2` |
| `applied_charge`, `reaction_charge`, `residual_charge` | `(N,)` | C. 평면의 `_per_depth` 배열과 같은 뜻 |
| `conductor_node_ids` | dict | 이름 → 정렬된 절점 번호 |
| `charge` | dict | 이름 → C. 도체별 반력의 합 |
| `free_charge` | 스칼라 | C |

`.units`는 각 물리량 필드를 SI 단위로 대응시키고, `result.coordinate_system`은
`"axisymmetric"`입니다. `_per_depth` 이름을 요청하면 총량 이름을 알려 주는
`AttributeError`가 납니다.

`capacitance_matrix(..., coordinate_system="axisymmetric")`는 도체 dict 순서의 Maxwell
행렬을 F로 돌려줍니다. 평면과 같이 `(i, j)` 원소는 도체 `j`를 1 V로, 나머지를 접지로
둔 해에서 도체 `i`의 전하입니다(**전하 방식**). **에너지 방식** `V_i^T K V_j`가 가장 큰
원소의 `1e-10` 안에서 일치해야 하며, 아니면 `ValueError`입니다. 그다음 전하 행렬을
대칭화해 돌려주고, 실수 유전율이면 대칭 양정치입니다. 해 한 번으로도 두 방식을 얻습니다.
도체 하나를 접지에 대해 `U` 볼트로 두면 `charge[name] / U`와 `2 stored_energy / U²`입니다.

## 예: 접지 clearance 안의 비아 배럴

```python
import numpy as np
from galerkin import capacitance_matrix, rectangle_mesh

a, b, length = 0.15e-3, 0.45e-3, 1.6e-3                      # barrel radius, clearance radius, height (m)
mesh = rectangle_mesh(1.0, length, 32, 32)
mesh.nodes[:, 0] = a + (b - a) * mesh.nodes[:, 0]           # (r, z)
C = capacitance_matrix(mesh, relative_permittivity=4.4,
                       conductors={"barrel": mesh.boundary["left"]},
                       ground=mesh.boundary["right"], coordinate_system="axisymmetric")
print(C[0, 0])   # 3.5654e-13 F; the coaxial closed form 2 pi eps0 4.4 length / ln(b/a) = 3.5650e-13 F
```

실제 비아 모델은 패드, 안티패드, 평면을 영역으로 메시하고 그 표면에 도체 절점 집합을
두며, 축 위 절점을 포함할 수 있습니다.

## 검증

```sh
python -m pytest -q tests/galerkin/test_electrostatics_axisymmetric.py
```

기준값은 시험 안에 적은 닫힌 형태로, 엔진과 독립입니다. 기준은 아래 수치를 읽기 전에
P1의 `O(h^2)` 오차 모형으로 정했습니다. Linux, Python 3.13.18, NumPy 2.5.4,
SciPy 1.18.1에서 측정했습니다.

| 경우 | 기준 | 측정 |
|---|---|---|
| 동축 `a = 1`, `b = 3 mm`, `L = 2 mm`, `eps_r = 4`, n_r = 4, 8, 16, 32 (n_z = 2): `C` 대 `2 pi eps L / ln(b/a)` | 차수 > 1.9, 가장 고운 메시 오차 < 2e-4 | 8.11e-3, 2.09e-3, 5.25e-4, 1.32e-4 (차수 1.96~1.99) |
| 동축 전위 대 `U ln(b/r) / ln(b/a)`, n = 8, 16, 32 (r과 z 함께), 최대 절점 오차 / U | 차수 > 1.95, 가장 고운 메시 < 1e-4 | 8.03e-4, 2.04e-4, 5.15e-5 |
| 다층 동축 `eps_r = 2.2 / 9.6`, r = 1.8 mm의 떠 있는 얇은 껍질(절점 선): 2×2 행렬 대 직렬 닫힌 형태 | 가장 고운 메시 최대 오차 < 가장 큰 원소의 1e-3, 차수 > 1.9, 대칭, 양정치 | 3.82e-4, 9.57e-5; 고윳값 1.68e-13, 1.29e-12 F |
| 동심구 `a = 1`, `b = 2 m`, `eps_r = 3`, `theta = 0, pi` 변이 축 위에 있는 반 고리, n_rho = 4, 8, 16 (n_theta = 4 n_rho): `C` 대 `4 pi eps a b / (b - a)` | 차수 > 1.9, 가장 고운 메시 < 1e-3; 전하 C와 에너지 C가 1e-9 안에서 일치; 전하 균형 1e-10 | 1.196e-2, 3.03e-3, 7.59e-4; 전하 대 에너지 2.0e-15 |
| 축을 덮는 원판 전극, `R = 2`, `d = 0.5 mm`, 절연된 테두리: `eps pi R^2 / d` (선형 장, P1에서 정확) | 1e-12 | 0.0 |
| 동축 안의 균일 자유 전하: `free_charge` 대 `rho pi (b^2 - a^2) L`; 전하 균형 | 1e-12; 1e-10 | 2.2e-16 |
| JAX 유전율: `dC/d eps_r = C / eps_r` | 1e-12 | 통과 |

시험 파일은 결과 표면(등록 이름과 단위, `_per_depth` 안내, 동결된 결과)과 Cartesian
기본값이 그대로인지도 검사합니다. 거부도 검사합니다. 알 수 없는 `coordinate_system`,
`r < 0`, 문자열 물리량, 축 위에만 있는 도체나 접지가 그 대상입니다.

## 한계

- P1 삼각형만 지원합니다. 구 같은 곡면은 (r, z)에서 다각형이 되어 `O(h^2)` 기하 오차가
  더해집니다.
- `open_boundary` 없이 자른 바깥 경계는 접지 또는 절연입니다. 절단 거리에 대한 정전용량
  변화를 확인하거나 [`open_boundary`](electrostatics_open_boundary.md)를 쓰세요.
- 장은 삼각형마다 상수입니다. 패드 테두리 같은 모서리·꼭짓점 특이성에서는 장이
  정전용량보다 느리게 수렴합니다.
- 방위각 방향으로 변하는(비축대칭) 장은 표현하지 않습니다.
