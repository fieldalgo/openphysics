# 정전 구동과 풀인(2D)

[English](../../../../../packages/galerkin/electrostatic_actuation.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.electrostatic_actuation`은 탄성 전극과 그 아래 간극의 전기장을 함께 풉니다. 값은 깊이 1 m당입니다. 전압에서의
처짐, 전압–변위 곡선, 풀인 전압을 냅니다. 풀인 전압을 넘으면 전극에 평형이 없어 접지 쪽으로 달라붙습니다.

```python
import numpy as np
from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d, solve_electrostatic_actuation_2d
from galerkin.mesh import Mesh, rectangle_mesh

length, beam, gap = 100e-6, 2e-6, 1e-6                        # 두께 2 um, 양끝 고정, 접지에서 1 um 떨어진 보
grid = rectangle_mesh(length, gap + beam, 24, 6)              # 간극에 요소 2개, 보 두께에 4개
solid = grid.nodes[grid.triangles].mean(axis=1)[:, 1] > gap
ends = np.concatenate([grid.boundary_edges["left"], grid.boundary_edges["right"]])
clamps, ground = ends[grid.nodes[ends].mean(axis=1)[:, 1] > gap], grid.boundary_edges["bottom"]
mesh = Mesh(grid.nodes, grid.triangles, {"clamps": np.unique(clamps), "ground": np.unique(ground)},
            {"clamps": clamps, "ground": ground}, solid.astype(int), ["gap", "solid"])

model = dict(youngs_modulus=169e9, poisson_ratio=0.06, ground=mesh.boundary["ground"],
             prescribed_displacement={"clamps": (0, 0)})
curve = electrostatic_actuation_path_2d(mesh, **model)
curve.pull_in_electric_potential                      # 전압의 최댓값, V, 없으면 None. 여기서는 135.7(약 2초)
curve.stability_limit_electric_potential              # 안정성을 처음 잃는 전압: 실제로 쓸 수 있는 한계
curve.travel, curve.electric_potential, curve.stable  # 풀인 뒤까지의 곡선
state = solve_electrostatic_actuation_2d(mesh, electric_potential=[5.0, 10.0], **model)
state.displacement                                    # (2, N + E, 2) m
```

## 방법

- **고체:** 기준 배치에서 P2 삼각형으로 푸는 평면 변형률 St. Venant–Kirchhoff입니다. 고체는 전압 V의 도체입니다.
- **간극:** 변형된 간극의 P2 전위를 기준 메시로 당겨 옵니다. W* = ½∫ε J|F^(−T)∇φ|². 간극 안쪽은 라플라스 늘림으로 표면을
  따라 움직입니다(요소 강성 1/넓이).
- **연성:** 둘 다 하나의 퍼텐셜 U − W*에서 나오고, 늘림은 승수로 묶습니다. 뉴턴법은 정확한 접선을 씁니다. 고체가 받는 힘은
  이산 여에너지의 정확한 미분이며, [한 층 절점력의 합](electrostatic_force.md#모서리와-한-층-합)이 아닙니다.
- **곡선:** V = 0에서 유사 호장법으로 나아갑니다. 풀인은 V의 첫 최댓값이고, 호를 따른 기울기의 근으로 찾습니다. 요청한
  전압은 그 최댓값 앞의 곡선 위에서 찾으며, 건너뛰지 않습니다.
- **안정성:** 전기장과 간극을 소거한 고체 접선 강성에 음의 고유값이 하나도 없으면 안정입니다. 찾는 것이 아니라 셉니다. 고체
  내부는 대칭 분해로, 표면은 소거한 밀집 강성의 모든 고유값으로 셉니다(`unstable_modes`). 안정성을 처음 잃는 상태는 간극의
  1e-6까지 찾습니다.
- **힘:** `reaction_force_per_depth`는 지지부가 고체에 주는 힘이고, 전기력의 합은 그 반대입니다. 표면 절점력을 더한 값이 아니라
  이산 방정식의 평형에서 나옵니다. 기둥에서는 ½εV²w/(g − d)²와 1e-9까지 같습니다.

**거부하는 것.** 수렴하지 않았거나 불안정한 상태를 답으로 돌려주지 않습니다.

| 오류 | 언제 |
|---|---|
| `PullInError` | 요청한 전압이 풀인보다 높거나, 안정성을 잃는 더 낮은 전압보다 높을 때. `path`에 곡선이 있음 |
| `ActuationConvergenceError` | 곡선을 이어 갈 수 없을 때(요소가 접힘, 가장 작은 걸음에서 뉴턴법 실패, 상태 2000개 안에 끝에 못 닿음). `path`에 수렴한 부분이 있음 |
| `ValueError` | 잘못된 입력: 강체로 움직일 수 있는 고체, 고체에 닿은 접지 등 |

## 입력

| 인자 | 뜻 |
|---|---|
| `mesh` | 영역이 정확히 둘인 `Mesh`: `solid_region`("solid")과 `gap_region`("gap") |
| `youngs_modulus`, `poisson_ratio` | 상수, E > 0, ν는 (−1, 0.5) |
| `relative_permittivity` | 간극의 상수(1) |
| `ground` | 간극 바깥 경계에 있는 접지 전극의 절점 번호 |
| `prescribed_displacement` | `{고체의 태그: (0 또는 None, 0 또는 None)}`: 0은 고정, None은 자유 |
| `sliding_boundary` | 단위 셀의 옆면처럼 간극 메시가 따라 미끄러지는 곧은 벽의 태그 |
| `mesh_stiffness`, `arc_step` | 간극의 늘림 "area" 또는 "uniform"; 간극을 단위로 한 최대 호 걸음(0.05) |
| `electric_potential` | (solve) 전압 하나 또는 커지는 순서의 여러 값 |
| `maximum_travel`, `electric_potential` | (path) 곡선의 끝: 표면 변위/간극(0.6), 전압(None) |

고정단 모서리에서는 탄성 응력이 특이합니다. 그 모서리로 메시를 촘촘히 하십시오. 아래 보에서 두께에 요소 둘인 균일 메시는
풀인 전압에 0.1~0.6 %의 오차를 남깁니다.

## 검증

기준은 코드보다 먼저 등록했습니다. Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1에서 쟀습니다.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| B1, 간극 위의 탄성 기둥, 스칼라 식, g/H = 0.01, 0.1, 1, 간극의 0.8까지 | V·전하·풀인 전압 ≤ 1e-9; 풀인 변위 ≤ 1e-6 | ≤ 2.6e-13; ≤ 9.1e-8. 풀인은 간극의 0.3344, 0.3443, 0.4241(g/H → 0이면 1/3) | 충족 |
| B2, 양끝 고정 보, g/h = 1/3, h/L = 1/20, 1/40, 1/80, 늘어남을 넣은 보 방정식과 비교 | h/L에 대한 차수 ≥ 1.7; 1/80에서 ≤ 0.3 % | ν = 0: −1.28, −0.30, −0.068 %(차수 2.09, 2.14); ν = 0.3: −1.41, −0.29, −0.039 %(2.30, 2.89) | 충족 |
| B3, 끝단 전기장이 있는 외팔보, 가장자리 효과가 없는 보 방정식과 비교 | 줄어듦; h/L = 1/80에서 ≤ 2 % | −1.08, −0.51, −0.25 % | 충족 |
| B4, 잔차와 퍼텐셜 차분; 소거한 접선의 대칭 | ≤ 1e-6; ≤ 1e-10 | 힘 항의 1e-6 이내; 5.0e-11 | 충족 |
| B5, V의 최댓값과 강성 고유값의 0; 호 걸음 두 가지 | V가 1e-6까지; 1e-8까지 같음 | 2e-16; 1e-15 | 충족 |
| B6, 움직인 메시에서 번갈아 푸는 scikit-fem, h/L = 1/20, 풀인의 0.5배와 0.9배 | 가장 촘촘한 메시에서 가운데 변위 ≤ 0.1 %, 줄어듦 | 0.85, 0.089, 0.014 %; 1.33, 0.12, 0.004 % | 충족 |
| B7, B2 보의 풀인 전압, 메시 셋 | 변화가 줄고 마지막 ≤ 1e-4 | 3.5e-4, 6.0e-5 | 충족(메시는 결과를 본 뒤 고름, post hoc) |
| B8, 풀인의 0.999배와 1.001배; 접히는 간극; 실패하는 걸음 | 안정한 상태; 정해진 오류 | 등록한 대로 | 충족 |
| B9, 길이 1e-9~1e3 m, E = 1과 1e12 Pa | 무차원 곡선이 1e-9까지 같음 | 1e-9 미만 | 충족 |
| B11, 너무 뻣뻣해 요청한 전압까지 풀인이 없는 구조 | 풀인 없음으로 보고 | None | 충족 |
| B12, 간극 늘림 "area"와 "uniform" | 풀인 전압의 변화 ≤ B7의 마지막 변화 | 6e-12(가장 촘촘함), 3e-11(가장 성김) | 충족 |

- **B2.** 남는 차이는 물리적인 것입니다. 보 방정식에는 전단이 없습니다. 전단의 추정값은 ν = 0에서 −4.8 (h/L)², ν = 0.3에서
  −6.9 (h/L)²이고, ν = 0의 측정과 약 10 % 안에서 맞습니다. ν = 0.3에서는 h/L의 1차인 반대 부호 항이 하나 더 보입니다.
  고정단이 보의 푸아송 수축까지 막기 때문으로 짐작하지만 확인하지 않았습니다.
- **결과를 본 뒤 고른 메시(post hoc).** 등록은 메시와 ν를 정하지 않았습니다. B7은 모서리로 촘촘해지는 메시의 수준 2, 3, 4를
  씁니다. 수준 1, 2, 3이면 마지막 변화가 3.5e-4로 1e-4를 넘습니다. B2는 수준 3을 씁니다. 균일 메시에서는 고정단 모서리의
  오차가 세장비 효과를 가리기 때문입니다. ν = 0은 0.3에 더해 넣었습니다.
- **B3.** 외팔보의 차이는 1차입니다. 보 방정식에 없는 끝단의 실제 가장자리 전기장 때문입니다.
- **기준으로 쓰지 않은 것.** 정적 2D 풀인의 공개값은 원문에서 확인하지 못해 쓰지 않았습니다.

결함 주입: 힘의 부호 반전, 움직이지 않는 간극, ν 누락, Green–Lagrange 대신 선형 변형률은 기둥 확인에서 잡힙니다. 고체가 받는
힘에서 내부 메시 몫을 빼는 결함은 B4만 잡습니다. 외팔보의 풀인 전압을 0.07~0.09 %만 바꾸므로 B3으로는 보이지 않습니다.

안정 표시는 독립 검토 뒤에 고쳤습니다. 전에는 0에 가장 가까운 고유값 셋만 보았는데, 잔물결이 많으면 음의 고유값이 0에서
멀어져 불안정한 상태를 안정이라고 했습니다. 지금은 시험의 기둥 여섯(g/H 0.1~1)과 손으로 한 번 돌린 16칸 기둥의 모든 상태에서 밀집 고유값과 같습니다.
표의 값은 바뀌지 않았습니다.

시험: `tests/galerkin/test_electrostatic_actuation.py`의 빠른 시험과 느린 시험.

## 한계

- **큰 압축.** 고체는 기하 비선형이지만 재료 법칙은 선형입니다(St. Venant–Kirchhoff). 큰 변형률에서는 맞지 않고, 강한 압축에서
  실제와 다르게 물러집니다.
- **무르고 두꺼운 층은 잔물결이 먼저 옵니다.** 간극이 고체 두께와 비슷하면 V가 최댓값에 닿기 전에 표면이 잔물결로 안정성을
  잃습니다. g = H인 기둥은 촘촘한 메시에서 최댓값의 0.872배에서 잃습니다(간극에 2칸이면 0.90, 8칸이면 0.873). g/H = 0.7이면
  0.98배(4칸), 0.5면 0.9991배(3칸), 0.4 이하면 최댓값과의 차이가 1e-4 안입니다. 이때 경로 함수는 경고하고,
  `stability_limit_electric_potential`이 실제로 쓸 수 있는 한계이며, 그보다 높은 전압은 거부합니다.
  `pull_in_electric_potential`은 여전히 V의 최댓값이라 이 경우에는 **안전한 값이 아닙니다**. 위의 보에서는 둘이 같은 상태입니다.
  짧은 잔물결은 촘촘한 메시가 있어야 보이므로, 중요하면 표면 메시를 세분하십시오.
- 한 호 걸음 안에 V의 최댓값이 둘 있으면 놓칩니다. 의심스러우면 `arc_step`을 줄이십시오.
- 곡선은 V = 0에서 시작한 평형을 따라갑니다. 갈라져 나온 가지로 옮겨 가지 않습니다.
- 풀인 뒤의 접촉, 동역학, 공기막 감쇠, 잔류응력, 변형하는 유전체, 3D는 없습니다.
- 도체 고체 하나와 접지 전극 하나입니다. 간극에 닿은 고체의 표면 전체가 같은 전압입니다.
