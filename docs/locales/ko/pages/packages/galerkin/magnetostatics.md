# 2D 정자기

[English](../../../../../packages/galerkin/magnetostatics.md) | **한국어**

`galerkin.magnetostatics`는 등각 P1 삼각형 위에서 선형 2D 정자기를 SI 단위로 풉니다.
좌표계는 두 가지입니다.

| `coordinate_system` | 미지수 | 방정식 | 원천 | 합계 |
|---|---|---|---|---|
| `"cartesian"`(기본) | `A_z(x, y)` | `-div((1/mu) grad A_z) = J_z` | 단면을 지나는 `J_z` | 깊이 1 m당: 에너지 J/m, 인덕턴스 H/m |
| `"axisymmetric"` | `A_phi(r, z)` | `curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi` | 고리 방향 전류 `J_phi` | 전체 회전: 에너지 J, 인덕턴스 H |

`mu = mu0 mu_r`이고 `mu0 = scipy.constants.mu_0`입니다. `mu_r`는 실수, 양수이며 영역마다
상수입니다. 평면에서 `B = (dA/dy, -dA/dx)`, 축대칭에서 `B = (-dA/dz, dA/dr + A/r)`,
`H = B / mu`입니다.

```python
from galerkin.magnetostatics import inductance_matrix, solve_magnetostatics
```

## 입력

| 인자 | 뜻 |
|---|---|
| `relative_permeability` | `mu_r`: 양의 실수 스칼라 또는 정확한 영역 이름 표(`mesh.region_names` 모두에 대한 `{name: mu_r}`). 복소수, 요소 배열, `<= 0`인 값은 거부합니다. |
| `conductors` | `{name: (selection, current)}`: 영역 이름, 영역 이름 목록 또는 요소 번호 1차원 배열과 그 단면을 지나는 총전류 `I`(A). 전류는 균일하게 나뉩니다(`J = I / S`, `S`는 그 요소들의 넓이). 도체끼리 요소를 공유할 수 없습니다. 축대칭 `I`는 1회 감기이며, `N`회 감기는 인덕턴스에 `N^2`를 곱합니다. |
| `current_density` | 추가로 면에 수직인 `J`(A/m²): 스칼라, 영역 표(빠진 영역은 0), 또는 변 중점에서 값을 읽는 콜백 `(x, y) -> J`(축대칭은 `(r, z)`). |
| `prescribed_magnetic_vector_potential` | `mesh.boundary_edges`의 태그(또는 `mesh.boundary`의 절점 태그)에 대한 `{tag: A}`(Wb/m): 상수 또는 태그 절점에서 읽는 콜백 `(x, y) -> A`. 상수 `A`는 자속 벽(법선 `B = 0`, 완전 도체)입니다. |
| `reference_magnetic_vector_potential` | `{node: A}`, 평면 전용: 고정 절점이 없는 연결 성분의 게이지. |
| `coordinate_system` | `"cartesian"` 또는 `"axisymmetric"`(메시 좌표 `(r, z)`, `r >= 0`). |

고정하지 않은 바깥 변은 모두 **자연 경계**입니다. 접선 `H = 0`, 곧 자기 벽(투자율이 무한한
경계 또는 자력선이 직각으로 지나는 대칭면)입니다.

## 결과

`solve_magnetostatics`는 고정된 `MagnetostaticsResult`(평면) 또는
`AxisymmetricMagnetostaticsResult`를 돌려줍니다. `.units`가 각 물리량 필드의 SI 단위를
알려 줍니다.

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `mesh` | `Mesh` | 입력의 읽기 전용 복사본 |
| `magnetic_vector_potential` | `(N,)` | `A_z` 또는 `A_phi`, Wb/m(축에서 0) |
| `magnetic_flux_density` | `(M, 2)` | 요소별 `B`, T: `(x, y)` 또는 `(r, z)`. 축대칭 `B_z`는 무게중심의 `A/r`를 씁니다 |
| `magnetic_field` | `(M, 2)` | `H = B / (mu0 mu_r)`, A/m |
| `relative_permeability` | `(M,)` | 1 |
| `current_density` | `(M,)` | 요소 `J`, A/m²(도체와 `current_density`의 합, 콜백은 무게중심 값) |
| `magnetic_energy_per_depth` / `magnetic_energy` | float | `A^T K A / 2`: 평면 J/m, 축대칭 J |
| `conductor_element_ids` | dict | `{name: 정렬된 요소 번호}` |
| `current` | dict | `{name: A}` |

평면 결과에는 `magnetic_energy`가, 축대칭 결과에는 `magnetic_energy_per_depth`가 없습니다.
잘못된 이름을 물으면 맞는 이름을 알려 주는 `AttributeError`가 납니다.

`inductance_matrix(mesh, *, relative_permeability, conductors,
prescribed_magnetic_vector_potential=None, coordinate_system="cartesian")`는 인덕턴스 행렬을
NumPy 배열로 돌려줍니다. 평면은 깊이 1 m당 H/m(등록부 이름 `inductance_per_depth`), 축대칭은
H(`inductance`)입니다. `conductors`는 행렬 순서대로 이름을 선택(전류 없음)에 대응시킵니다.
`j`열은 도체 `j`에 1 A를 균일하게 흘린 풀이입니다. 두 경로를 계산합니다.

```text
쇄교 자속   L_ij = int J_i A_j dV           (평면 dV = dA, 축대칭 2 pi r dA)
에너지      L_ij = A_i^T K A_j               (W = I^T L I / 2)
```

두 경로는 가장 큰 성분의 `1e-10` 안에서 같아야 하고(아니면 `ValueError`), 그다음 쇄교 자속
행렬을 대칭화해 돌려줍니다. `prescribed_magnetic_vector_potential`는 자속 벽(`0`)만 받습니다.
0이 아닌 값은 인덕턴스가 아니라 외부 자기장이므로 거부합니다.

## 정식화

축대칭 미지수는 `A_phi` 자체입니다. 다른 선택지인 자속 함수 `psi = r A_phi`를 P1으로 쓰면
축에 변이 닿는 삼각형에서 에너지 밀도 `|grad psi|^2 / r`가 적분되지 않으므로 쓰지 않습니다.
약형은

```text
int nu (dA/dz dv/dz + (dA/dr + A/r)(dv/dr + v/r)) 2 pi r dr dz = int J v 2 pi r dr dz,   nu = 1/(mu0 mu_r)
```

이고 요소 행렬은 세 부분입니다.

- `int r grad phi_i . grad phi_j`: 무게중심 반지름으로 정확합니다(기울기는 상수, `r`는 1차).
- `int (dphi_i/dr phi_j + phi_i dphi_j/dr)`: 정확하며, 반지름 방향 기울기에 `A/3`을 곱한 값입니다.
- `int phi_i phi_j / r`: 꼭짓점 하나가 축에 있는 삼각형은 닫힌 꼴로 정확합니다(그 꼭짓점에서
  나가는 Duffy 사상이 `1/r`를 지우고, 남은 `int psi_a psi_b / rho(t) dt`는 급수 또는 안정한
  점화식으로 계산합니다). 변이 축에 있으면 정확합니다(`phi_k = r / r_k`). 나머지는 반지름이
  가장 작은 꼭짓점에서 나가는 반직선을 따라 정확히, 반직선을 가로질러 24점 Gauss 규칙으로
  적분합니다. 가늘거나 축에 가깝거나 축에 닿는 삼각형에서 적응 구적과 상대 `1e-13` 안에서
  일치합니다(시험).

`r = 0`인 모든 절점에 `A_phi = 0`을 강제합니다(축에서 장이 정칙). 축 절점이 끼는
`int phi_i phi_j / r` 성분은 발산하지만 필요하지 않습니다. 평면 연산자는 `nu`를 곱한 보통의
P1 라플라시안입니다. 요소별 상수 `J`의 하중은 정확합니다(평면 `J A / 3`, 축대칭
`2 pi J A (r_1 + r_2 + r_3 + r_i) / 12`). 콜백은 세 변 중점에서 읽으며 2차 피적분 함수에
정확합니다. 풀이는 자유 블록의 SuperLU 분해이고 정규화 잔차(`1e-10`)를 확인합니다.

평면에서 `A`에 더해진 상수는 장을 만들지 않습니다. 투자율이 훨씬 높은 재료 옆에서는 작은 `B`를 주는 `A`의 차이가
`A`의 반올림보다 작아질 수 있습니다. 그래서 성분마다 고정값 가운데 0에 가장 가까운 것을 뺀 `A`를 풉니다. 선형
풀이(P1과 P2)가 끝나면 퍼텐셜 차이로 잔차를 다시 구합니다. 잔차가 더한 항들의 `1e-10`을 넘으면 반올림에 닿을
때까지 보정합니다. 보정은 따로 둔 배열에 남기고, `B`와 에너지와 힘은 두 배열의 차이에서 구합니다. 투자율 비
1e12까지, 한 칸의 1e-6배까지 얇은 층을 넣은 무작위 문서 3,200개에서 같은 이산 문제를 80비트로 푼 답과 견주면,
각 재료의 `B`는 그 재료의 가장 큰 `B`의 1.1e-4 안에서(비 1e6까지는 1e-8 안에서) 맞고 10개는 거부됩니다. 전에는
그중 143개가 말없이 1 %를 넘게 틀렸습니다.

- 등록, 미충족: 맞던 답은 1e-9 넘게 움직이지 않는다. 1 % 안으로 맞던 3,057개 가운데 664개가 더 움직였습니다.
- 등록, 미충족: 어떤 답도 전보다 참값에서 멀어지지 않는다. 3,057개 가운데 5개가 멀어졌고, 가장 큰 것은 4.3e-5에서
  4.6e-5가 되었습니다. 모두 비가 7e6을 넘습니다.

664개는 전부터 참값에서 1e-9보다 멀던 답입니다. 1e-9 안으로 맞던 2,267개는 1e-9 안에서만 움직였습니다. 5개는 잔차
검사를 통과하는 답이고, `A`에서 뺀 상수 때문에 반올림만 달라졌습니다.

## 거부

각각 `ValueError`를 냅니다(물리량에 `str`을 주면 `TypeError`).

- 축 `r = 0` 위에만 있는 태그에 준 `prescribed_magnetic_vector_potential`(축대칭, 축은 이미
  0으로 고정), 또는 축 절점에 0이 아닌 고정값.
- 자연 경계만 있는 평면 연결 성분에 `reference_magnetic_vector_potential` 절점이 없거나 둘
  이상인 경우, 또는 순전류가 0이 아닌 경우(`|sum f| > 1e-12 sum |f|`: 전류의 귀로가 없음).
- 축에 닿지도 않고 고정 절점도 없는 축대칭 성분(`A_phi = c / r`가 정해지지 않음), 축대칭
  풀이의 `reference_magnetic_vector_potential`.
- `relative_permeability <= 0`, 복소수, 유한하지 않은 값, 불리언 또는 요소 배열.
  `mesh.region_names`와 정확히 맞지 않는 영역 표.
- 보정한 뒤에도 잔차가 `1e-10`을 넘는 평면 선형 풀이. 투자율의 비가, 그 옆 요소의 얇은 정도와 함께, 배정밀도로
  가를 수 있는 것보다 큽니다(메시지에 비를 적습니다).
- 요소를 공유하거나, 없는 영역을 부르거나, 요소가 없는 도체.
- `inductance_matrix`에서 자연 경계만 있는 평면 성분(도체 하나의 전류는 귀로가 없음.
  가고 오는 도체 쌍으로 `solve_magnetostatics`를 풀어 `L = 2 W / I^2`를 쓰세요), 또는 0이 아닌
  고정 퍼텐셜.

## 검증

사례와 기준은 코드보다 먼저 등록했습니다. 시험은
`tests/galerkin/test_magnetostatics_solver.py`이고 메시 크기는 단계마다 절반입니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| X1 축대칭 균일 `B` 패치, 경계에서 `A = B0 r / 2`, 비튼 8×8 메시 | 절점 `A`와 요소 `B`가 `1e-10` 안에서 정확 | `3e-16`(A), `3e-15`(B) |
| P4 평면 제조해 `A = sin(pi x) sin(pi y)`, 8…64 | 가장 고운 메시 에너지 오차 `<= 2e-3`, 마지막 차수 `>= 1.8`(에너지, L2), `>= 0.9`(H1), Richardson `<= 2e-4` | 에너지 `5.35e-4`, 차수 2.00/2.00; L2 2.00/2.00; H1 1.00/1.00; Richardson `3.4e-7` |
| X3 축대칭 제조해 `A = r(1-r) sin(pi z)`, 8…64 | P4와 같음(L2·H1은 `2 pi r dA`) | 에너지 `4.44e-4`, 차수 2.00/2.00; L2 2.00/2.00; H1 1.00/1.00; Richardson `2.2e-7` |
| `mu_r = 1000` 판 위의 평면 도선 두 개; 동축 고리 두 개 | 두 경로 일치 `<= 1e-10`, 대칭 `<= 1e-12`, 고윳값 `>= 0`; `I^T L I / 2`가 풀이 에너지와 같음 | 통과 |
| 거부 | 이름 있는 `ValueError` / `TypeError` | 통과 |
| P1 동축 `L'`, `mu_r` 1 / 심 50, 원판 메시 k = 1…8 | 기준 2(심 50은 기준 4도) | `2.78e-4` / `6.57e-4`; 에너지 차수 1.98/1.99, 1.97/1.99; L2 둘 다 1.98/2.00; H1 0.99/1.00, 0.98/0.99; Richardson `1.6e-6`, `6.1e-6` |
| P2 두꺼운 외도체 동축, 바깥 자연 경계와 게이지 하나 | 기준 2 | `4.36e-4`; 차수 1.99/2.00; L2 1.99/2.00; H1 0.99/1.00; Richardson `1.6e-6` |
| P3 층 슬래브, `mu_r` 1 / 100 | 기준 2, 4 | `1.93e-4`; 차수 2.01/2.00; L2 2.01/2.00; H1 1.00/1.00; Richardson `5.5e-7` |
| X2 긴 솔레노이드, 심 `mu_r = 1`(k = 1…8)과 `1000`(k = 4…32) | 기준 2, 4 | `1.67e-4` / `1.83e-3`; 차수 2.02/2.01, 1.97/1.99; L2 2.03/2.02, 1.97/1.99; H1 1.01/1.00, 1.84/1.62; Richardson `1.4e-6`, `1.4e-5` |

해석 사례 P1–P3, X2(동축선, `mu_r = 100` 층 슬래브, 심이 `mu_r = 1` 또는 `1000`인 긴
솔레노이드)는 독립 기준해 `refsol.magnetostatics`와 `tests/galerkin/test_magnetostatics_refsol.py`에서 비교합니다(아래 표). 심이 `mu_r = 1000`인 솔레노이드는 점근 영역에 늦게 들어갑니다(반지름 칸 1/2 mm부터
차수 1.0, 1.6, 1.9, 2.0). 바깥의 `A = Phi / (2 pi r)`를 심의 투자율이 곱해지는 상대 정확도로
나타내야 하므로 그 사례는 더 고운 메시를 씁니다.

## 2차(P2) 요소

`solve_magnetostatics(..., element_order=2, curved_edges=None)`와 `inductance_matrix(..., element_order=2)`는
직선 변 삼각형 위의 2차 Lagrange 요소로 풀며, 선형 매질만 다룹니다(`magnetic_material`과 함께 주면
거부). 공간, 자유도 번호(절점 다음에 변마다 하나), 등매개 `curved_edges`는
[P2 정전기](electrostatics_p2.md)와 같습니다. 결과 모양은 그대로입니다. `A`는 절점, `B`와 `H`는 요소
무게중심의 값이고, 에너지와 쇄교 자속은 모든 자유도로 계산합니다. 고정한 변 태그는 그 변들의 중점
자유도도 고정합니다. 축대칭에서는 축 자유도(축 위 절점과 축 위 변의 중점)를 0으로 둡니다.

축대칭 P2 연산자는 `2 pi int (dphi_i/dr phi_j + phi_i dphi_j/dr)`(6x6 곱 규칙으로 정확)와
`2 pi int phi_i phi_j / r`를 더합니다. 변이 축에 있는 삼각형에서는 뒤의 것이 다항식입니다(자유 기저마다
`lambda_k = r/r_k`가 곱해져 있음). 꼭짓점 하나가 축에 있으면 그 꼭짓점에서 나가는 Duffy 사상 뒤에
정확합니다. 나머지 삼각형은 반직선을 따라 정확히, 반직선을 가로질러 24점 Gauss로 적분합니다. 중첩
적응 구적과 비교하면 블록 최대 성분의 `1e-13` 안에서 일치합니다. 곡변 축대칭 삼각형은 12 x 12 Gauss
곱 규칙을 쓰며 축에 닿을 수 없습니다.

### P2 검증

결과 전에 사전 등록했습니다. 시험은 `tests/galerkin/test_magnetostatics_p2.py`입니다.
표는 가장 고운 메시의 에너지 상대 오차, 마지막 두 차수(에너지, L2, H1), 4차 Richardson 오차입니다.

| 사례 | 측정 |
|---|---|
| Q1 축대칭 균일 `B` 패치, 비튼 메시 | `A`, `B`가 `1e-15`까지 정확 |
| Q2 층 슬래브(조각별 2차 `A`) | 자유도와 에너지가 `1e-14`까지 정확 |
| Q3 평면 제조해, 4…32칸 | `8.3e-7`; 3.97/3.99, 2.98/2.99, 1.99/2.00; `3.9e-9` |
| Q4 축대칭 제조해, 4…32칸 | `6.4e-7`; 3.98/3.99, 2.97/2.99, 1.99/2.00; `2.6e-9` |
| Q5 솔레노이드, 심 `mu_r` 1 / 1000 | `1.4e-9` / `3.0e-6`; 에너지 약 3.97/3.99, L2 2.96–3.97, H1 1.98 이상 |
| Q6 동축, 다각형인 원형 계면(보고 전용) | P2 `3.7e-5`, P1 `2.8e-4`(`mu_r` 1, 차수 2.0, 기하 제한); `8.2e-7`, `6.6e-4`(심 50) |
| 인덕턴스 두 경로, P2, 평면과 축대칭 | `1e-10` 안에서 일치; 대칭 `1e-12`; 고윳값 `>= 0` |

## 영구 자석과 자기력

`solve_magnetostatics(..., permanent_magnet={region: (remanent_flux_density, recoil_relative_permeability)})`는
영역에 선형 자석 `B = mu0 mu_rec H + B_r`를 줍니다. `B_r`는 T 단위의 상수이며, 평면은 `(x, y)`, 축대칭은
`(r, z)` 성분입니다. 축에 닿는 자석은 `B_r`가 z 방향이어야 합니다. 자석 영역은 `relative_permeability`를
받지 않으며, 자석과 `magnetic_material`을 함께 주면 거부합니다. 약형에는 하중 `int nu B_r . curl v dV`가
더해지고 P1과 P2에서 정확합니다. 자석이 있으면 보고하는 에너지는 `1/2 int nu |B - B_r|^2 dV`이고
`H = nu (B - B_r)`입니다.

`magnetic_force(result, *, body, thickness, moment_origin=None)`는 `body`(영역 이름)가 받는 힘을 Maxwell
응력의 껍질(가상일) 적분 `F = -int T . grad g dV`(`T = nu0 (B (x) B - |B|^2 I / 2)`)로 돌려줍니다. g는
물체에서 1이고, 물체로부터 거리 `d`인 곳에서 `max(0, 1 - d/thickness)`입니다. g가 변하는 껍질은 전류가
없는 진공이어야 하며(자석·`magnetic_material` 없음, `mu_r = 1`) 바깥 경계에 닿으면 안 됩니다. 평면
결과(`MagneticForceResult`)는 `force_per_depth`(N/m)와 `moment_origin` 기준 z 모멘트 `moment_per_depth`(N m/m)를
담습니다. 모멘트는 메시가 하는 회전(절점 회전 `g_n z x (x_n - x0)`를 요소마다 선형으로 보간)의 가상일이므로
이산 에너지의 정확한 도함수입니다. 연속 식 `-int (x x T grad g)_z`는 이것과 O(h)만큼 다릅니다. 축대칭
결과(`AxisymmetricMagneticForceResult`)는 축 방향 힘 `force`(N)를 담으며, 반지름 성분은 0이고 모멘트는
없습니다. 결과 자신의 메서드 `result.magnetic_force(body=..., thickness=..., moment_origin=None)`도 같은 값을
줍니다. 결과를 `copy.copy`한 것은 이 메서드를 그대로 쓸 수 있지만, `copy.deepcopy`와 `pickle`은 결과를
거부합니다(`TypeError`: 분해한 풀이를 담고 있기 때문).

### 힘 검증

결과 전에 사전 등록했습니다. 기준은 다음과 같습니다. 가장 고운 메시 상대 오차 `2e-3`
이하, 마지막 두 차수 1.8 이상, Richardson `2e-4` 이내. 두 껍질(`thickness`와 그 두 배)이 `1e-3` 안에서
일치하고 그 차가 차수 1.5 이상으로 줄어듦. 가상일과 껍질 힘이 `1e-6` 안에서 일치. 시험은
`tests/galerkin/test_magnetostatics_force.py`입니다.

결과를 본 뒤에 정한 것("사후")은 다음과 같습니다.

- 사전 등록 껍질은 메시 변의 고리 수였습니다. 고리 껍질은 메시와 함께 얇아지므로 F1, T1, A1, A2에서
  차수 또는 가장 고운 오차 기준에 미달했습니다. 그래서 껍질을 물리 두께 `thickness`로 바꿨습니다.
- 처음 쓴 평면 모멘트는 O(h)만큼 어긋나는 연속 식이었고, 이산 가상일 식으로 바꿨습니다.
- 유한차분 간격을 `1e-6` 대신 물체 크기의 `1e-4`로 했습니다. 사전 등록 반올림 추정은 에너지가 `F L`
  규모라고 가정했지만, 자석 자체 에너지가 그 `3e5`배 정도입니다.
- F1, T1, A1, A2의 단계 수는 첫 실행 뒤에 정했습니다.

| 사례 | 측정(가장 고운 오차; 마지막 두 차수; Richardson) |
|---|---|
| F1 자속 벽 원통 안 도선 쌍, 도선 1의 힘(영상) | `4.6e-5` / `3.9e-5`(0.4 / 0.8 mm 껍질); 1.99/2.00; `1.7e-7`; 두 껍질 `6.9e-6` 일치 |
| F2 자화 원통, `mu_rec` 1 / 1.05, 에너지 | `5.4e-4` / `5.3e-4`; 1.97/1.99; `4.4e-6`; 힘 `pi a B_r^2/(8 mu0)`의 `1e-12` 이하 |
| T1 균일 장 안의 토크 | `6.1e-4` / `4.1e-4`(1 / 2 mm); 2.00/2.00; `5.8e-7`; 두 껍질 `2.1e-4` |
| F3 `mu = inf` 평면 위 자석(자연 경계, 영상) | `4.2e-5`; 2.00/2.00; `4.6e-8`; 두 껍질 `2.0e-7`(차가 메시 잡음 수준이라 차수 조항 미충족, 보고) |
| A1 자화 구, 에너지 | `5.0e-4`; 1.99/2.00; `1.6e-6` |
| A2 `mu = inf` 평면 위 구, 축 방향 힘 | `2.7e-4` / `2.0e-4`; 2.00/2.00; `9.6e-8`; 두 껍질 `7.1e-5` |
| 자석 하중과 표면 전류 `nu0 B_r x n`(P1, P2) | `1e-10` 이하 |
| 가상일과 껍질 힘(도선; 비균일 장 속 자석의 힘과 모멘트) | `1e-6` 이하 |
| 원통 토크의 P2(보고) | 같은 메시에서 P1 `3.9e-2` 대비 `1.2e-3` |

## 비선형 B-H 재료

`solve_magnetostatics(..., magnetic_material={region: curve}, iteration_limit=50)`는 이름을 준
영역에 `relative_permeability` 대신 단값·등방 B-H 곡선을 붙입니다.

- `FrohlichBH(*, initial_relative_permeability, saturation_flux_density)`:
  `B = mu0 H + H / (a + b H)`, `a = 1/(mu0 (mu_i - 1))`, `b = 1/B_s`. 초기 기울기는 `mu0 mu_i`이고
  기울기는 `mu0`로 다가가며, `H(B)`는 닫힌 꼴의 근(매끄럽고 증가)입니다.
- `BHCurve(*, magnetic_flux_density, magnetic_field)`: `(0, 0)`에서 엄격히 증가하는 3점 이상의
  표입니다. 단조 PCHIP으로 보간하고, 마지막 점 뒤는 기울기 `mu0`로 잇습니다. 마지막 구간의
  `dB/dH`는 `mu0` 이상이어야 합니다.

이산 에너지는 `1/2 A^T K0 A + sum_e V_e [w(B_e) - nu0_e |B_e|^2 / 2] - f.A`이고
`w(B) = int_0^B H dB'`입니다. 여기서 `K0`는 각 곡선의 초기 자기저항률 `nu0 = dH/dB(0)`을 쓴 정확한
선형 연산자, `B_e`는 요소 무게중심의 자속 밀도, `V_e`는 요소 부피(넓이, 또는 `2 pi r_c` 넓이)입니다.
평면 P1 요소에서는 `B`가 상수이므로 이 식이 정확한 에너지입니다. 축대칭에서는 보정 항만 1점
규칙입니다. 선형 곡선은 선형 풀이를 정확히 재현합니다. Newton 방법이 접선
`nu I + (dH/dB - nu) b b^T`(`b = B/|B|`)와 Armijo 선 탐색으로 이 에너지를 최소화하며, 시작값은
`nu0`로 푼 선형 해입니다. 자유 잔차(하중 척도 대비)와 Newton 보정(최대 `|A|` 대비, 평면에서는 0에 가장 가까운 고정값을 뺀 `A`)이 둘 다
`1e-10` 이하인 첫 반복에서 멈춥니다. 2차 에너지는 기울기로 요소마다 더합니다. 크게 늘어난
요소에서는 조립된 `A^T K A`가 자릿수를 잃기 때문입니다.

반복 한도를 다 쓰면 `MagnetostaticsConvergenceError`가 나며 `reason`, `history`(반복 기록),
`last_magnetic_vector_potential`를 가집니다. 결과에 더해지는 것은 다음과 같습니다.

- `magnetic_coenergy(_per_depth)`: `int int_0^H B dH'`
- `flux_linkage(_per_depth)`: `{name: Wb 또는 Wb/m}`, `int J_unit A`
- `secant_inductance(_per_depth)`: 쇄교 자속을 전류로 나눈 값
- `history`(`MagnetostaticsIteration` 또는 `AxisymmetricMagnetostaticsIteration`:
  `iteration_count`, `relative_residual`, `relative_update`, `line_search_fraction`, 에너지)
- 비선형 영역의 `relative_permeability`는 할선 `B/(mu0 H)`

`incremental_inductance_matrix(mesh, *, relative_permeability, magnetic_material, conductors={name:
(selection, current)}, ...)`는 작동점에서 `dLambda_i/dI_j = f_i^T T^-1 f_j`(`T`는 Newton 접선)를
H/m 또는 H로 돌려줍니다. 재료가 선형이면 `inductance_matrix`와 같습니다.

### 비선형 검증

사례와 기준은 결과 전에 등록했고,
시험은 `tests/galerkin/test_magnetostatics_nonlinear_solver.py`입니다. 모든 사례는
`FrohlichBH(mu_i = 1000, B_s = 1.6 T)`를 쓰며, Ampère 법칙이 `H`를 정하는 사례는 두 수준(깊음:
최대 |B| 약 `2 B_s`, 얕음: 약 `0.5 B_s`)에서 풉니다. 표는 가장 고운 메시의 상대 오차, 마지막 두
단계 차수(에너지, L2, H1), Richardson 오차, 메시마다의 Newton 반복 수입니다.

| 사례 | 측정 |
|---|---|
| N1 슬래브, 깊음 / 얕음 | `2.2e-5` / `1.5e-5`; 2.00, 2.01, 1.00; Richardson `5e-8`; 10 / 8–9회 |
| N2 철 고리가 있는 동축, 에너지와 `Lambda'`, 깊음 / 얕음 | `2.7e-4`, `1.6e-4` / `8.1e-5`, `1.0e-4`; 약 2.0, 2.0, 1.0; 4 / 7–9회 |
| N3 철심 솔레노이드, 에너지와 `Lambda`, 깊음 / 얕음 | `1.4e-4`, `7.1e-5` / `1.1e-6`, `1.8e-3`; 차수 `>= 2.0`(에너지, L2), `>= 1.0`(H1); 4 / 6–9회 |
| N4 평면 제조해, 최대 |B| 약 `1.5 B_s`, 32…256 | `4.5e-5`; 2.05/2.00, 2.00, 1.00; Richardson `6e-8`; 13–14회 |
| N5 축대칭 제조해, 8…64 | `2.4e-5`; `>= 2.98`, 2.00, 1.00; Richardson `3e-5`; 10–12회 |
| N6 선형 표와 선형 풀이 | `<= 1e-12`, 1회 |
| 에너지 항등식(철판 위 도선 두 개, N3 솔레노이드) | `W + W' = int B.H` `5e-15`; `dW'/dI = Lambda` `8e-11`; 증분 `L`과 `dLambda/dI` `4e-10`, 대칭, 고윳값 `>= 0` |
| 200점 표와 `FrohlichBH`(N3) | 심 `B` `8e-11` |

`tests/galerkin/test_magnetostatics_nonlinear_refsol.py`는 N1–N3의 에너지, 공에너지, 쇄교 자속을 독립 유도한
닫힌 해 `refsol.magnetostatics_nonlinear`와 같은 기준으로 판정합니다. 얕은 수준에서 N3 에너지 오차는 1e-6
근처에서 0을 지나므로(그 영역의 관측 차수는 뜻이 없음), 공에너지 `I Lambda - W`는 한 단계 고운 메시부터
판정합니다.

메시 두 가지는 첫 실행 뒤에 정했습니다. 판정 기준 자체는 그대로입니다.

- **N1 쏠림.** 깊은 수준에서는 슬래브 철의 `H`가 자연 경계에서 0이 됩니다. 그래서 `B`가 그
  경계에서 약 1 um 안에 0에서 `B_s` 근처까지 올라갑니다. 고른 메시에서는 이 층 때문에 H1 차수가
  0.4 근처에 머물렀으므로, N1은 철 요소를 그 경계 쪽으로 쏠리게 합니다.
- **N4 시작 단계.** 제조해의 `J`는 `|B|`가 무릎을 지나는 곳에서 뾰족합니다. 8에서 64칸까지
  에너지 차수가 1.2, 4.3, 1.2였으므로 N4는 32칸부터 시작합니다.

## 투자율이 큰 재료 옆의 자속

**선형 요소의 축대칭 메시는 철심 둘레에서 인덕턴스를 훨씬 작게 낼 수 있고, 그때 `AxisymmetricFluxWarning`으로 알립니다.** 자속 Φ가 지나는 철심 밖의
공기에서 `A_phi = Phi/(2 pi r)`에는 자기장이 없습니다. 이를 선형으로 이으면 없던 자기장이 생기고, 그 에너지는 철심의 에너지에 견주어 `mu_r (h/r)²`로
커집니다. 반지름 5 mm의 철심이 든 긴 솔레노이드를 0.5 mm 요소로 풀면 인덕턴스가 `mu_r = 100`에서 2 %, 1000에서 18 %, 4000에서 47 % 작습니다. 평면 풀이에는
이 문제가 없습니다. 끝이 열린 막대는 덜 잃습니다. 길이가 반지름의 20배까지이고 `mu_r`가 1e5까지인 무작위 막대 30개는 많아야 4.7 % 틀렸습니다.

경고는 장의 에너지 가운데 메시가 만들어 낸 몫의 어림값, 그 대부분이 있는 영역, 그곳의 요소를 몇 배 줄여야 하는지를 알립니다. 속성은 `share`, `region`, `refinement`입니다. `element_order=2`에는
그런 메시가 필요 없습니다. 이 쪽의 시험에서 가장 거친 메시의 오차가 58 %에서 0.6 %로 줄었습니다.
어림은 같은 절점값의 두 에너지를 견줍니다. 하나는 요소의 에너지이고, 다른 하나는 `r A_phi`를 (r², z)의 1차식으로 이은 것의 에너지입니다. 뒤의 것은 균일한 자기장과 자속관을
정확히 나타냅니다. 몫이 2 %를 넘으면 경고합니다. 장의 모양 하나가 지배하면 이 몫은 L의 오차에 가까워, 긴 솔레노이드에서는 그 0.9~1.0배입니다. 일반적으로는 길잡이일 뿐입니다. 독립 검토에서는
참 오차의 0.22~1.10배였습니다. 풀이의 값은 바뀌지 않습니다.

`solve_magnetostatics`, `inductance_matrix`, `incremental_inductance_matrix`와, 축대칭 [와전류](eddy_current_axisymmetric.md)의 주파수 풀이와
[시간 풀이](transient_eddy_current.md)에서 봅니다. 요소보다 얇은 침투 깊이는 보지 못합니다.

코드보다 먼저 등록했습니다. 경계 2 %만은 다른 무작위 모형 80개를 보고 골랐습니다.

| 확인 | 기준 | 측정 | 판정 |
|---|---|---|---|
| W1, 막대가 든 솔레노이드 200개(무작위), `mu_r` 1~1e6, 가장 작은 부분에 요소 2~8개 | L의 오차가 5 %를 넘으면 모두 경고 | 80개 모두 | 충족 |
| W2, 같은 모형 | 오차가 1 %보다 작으면 경고 없음 | 94개 가운데 0 | 충족 |
| W3, 침투 깊이가 요소 3개 이상인 코일 임피던스 131개(무작위) | R이나 L의 오차가 5 %를 넘으면 경고, 헛경고 2 % 이하 | 20개 모두, 101개 가운데 0 | 충족 |
| W4, 상자 속의 열린 막대 30개(무작위, 일부는 철 껍질이 있음), 두 번 반으로 줄인 메시와 비교 | 차이가 5 %를 넘으면 모두 경고, 1 %보다 작으면 경고 없음 | 5 %를 넘은 것이 없어 앞쪽 절반은 시험되지 않음, 23개 가운데 0 | 충족 |
| W5, 시간 풀이 30개, 주기마다 40단계의 사인, `mu_r` 1e4까지 | W3과 같음 | 5개 모두, 7개 가운데 0 | 충족 |
| W6, W1의 43개를 경고가 말한 배수만큼 줄인 요소로 다시 풂 | 오차 5 % 이하 | 43개 모두 | 충족 |
| W7, 값과 시간 | 비트까지 같음, 5 % 이하 늘어남 | 풀이를 건드리지 않음, 3 % | 충족 |
| W9, 결함: 몫을 뺌, 모든 영역에 한 투자율 | 잡음 | 둘 다 | 충족 |

## 한계

- P1 삼각형과 선형 매질의 P2, NumPy만(JAX/PyTorch 미분 없음). 내부 원형 계면은 다각형으로 남습니다. 매질은 선형이거나 단값·등방 B-H 곡선을 가집니다.
  복소 투자율, 이력, 이방성, 영구자석, 온도 의존, 와전류, 변위전류는 없습니다.
- 면에 수직인 `A_z` 또는 고리 방향 `A_phi`만 다룹니다. 축대칭 물체의 축 방향·반지름 방향 전류
  (`H_phi` 문제, 예를 들어 비아의 인덕턴스)는 이 문제가 아니며 범위 밖입니다.
- 곡선 경계는 메시의 다각형입니다. 도체는 요소 위의 균일한 직류 전류 분포(각각 1회 감기)입니다.
