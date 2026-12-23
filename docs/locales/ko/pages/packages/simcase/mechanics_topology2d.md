# 2D 구성 요소의 위상 최적화(`mechanics.topology2d`)

[English](../../../../../packages/simcase/mechanics_topology2d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.topology2d`는 `2d` 구성 요소 하나에서 고체 재료 하나의 가장 단단한 배치를 찾습니다. 정한 부피 분율에서 하중 아래 순응도가 최소인 배치이며, 평면 응력이나 평면 변형률입니다. 깊이 1미터당, P1 삼각형에서 [`galerkin.topology_optimization.optimize_compliance`](../galerkin/topology_optimization.md)를 부릅니다. 메시된 영역이 모두 설계 영역이고, 빈 특징(`"material": null`)은 설계가 채울 수 없는 구멍입니다. Python, 명령줄, Studio의 [2D 물리 화면](workspace.md#2d-물리-위상-최적화와-주기-셀)에서 실행합니다. 3D 유형은 [`mechanics.topology3d`](mechanics_topology3d.md)입니다.

예제 [`topology_cantilever2d.json`](../../../../../../examples/simcase/topology_cantilever2d.json)은 지름 30 mm 구멍이 있는 200 × 100 × 5 mm 강판입니다. 왼쪽을 고정하고 오른쪽을 10 MPa로 아래로 당기며, 재료 40 %와 필터 반지름 8 mm를 씁니다(삼각형 4,599개, 약 2 s). 한도인 60회 갱신에서 멈추고, 순응도는 깊이 1미터당 3,089.6에서 569.67 J로 줄어듭니다.

```sh
python -m simcase example topology_cantilever2d -o plate.json
python -m simcase run plate.json
```

```python
from simcase import Document, run

result = run(Document.load("plate.json"))
result.filtered_density          # (T,) 삼각형마다 한 값, 0은 빈 곳, 1은 고체
result.compliance_per_depth      # (n + 1,) J/m, 처음과 갱신마다
result.reason                    # "converged" 또는 "iteration_limit"
```

## 키

`materials.<m>`은 `youngs_modulus`와 `poisson_ratio`를 주고, 모든 영역이 같은 재료를 씁니다. `mesh.element_size`는 필수입니다. `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `plane` | 필수: `"stress"` 또는 `"strain"` |
| `prescribed_displacement` | 필수: 지지, `{경계: {"x": "0 mm", "y": "0 mm"}}`. 값은 모두 0이고, 한 성분만 주면 롤러나 대칭선입니다 |
| `traction` | `{경계: [x, y]}`, Pa |
| `body_force_density` | `[x, y]`, N/m³, 상수(밀도에 비례하지 않음) |
| `volume_fraction` | 필수: (0, 1), 모든 설계가 지키는 필터 밀도의 면적 가중 평균 |
| `filter_radius` | 필수: 0보다 큰 길이. 요소 크기의 두 배 이상을 쓰십시오(아래) |
| `penalization_exponent` | p ≥ 1, 기본 3 |
| `minimum_stiffness_ratio` | 기본 1e-9 |
| `move_limit` | 기본 0.2; `relative_tolerance` 이하이면 모든 갱신이 수렴으로 읽히므로 거부합니다 |
| `relative_tolerance` | 기본 1e-2: 갱신의 최대 설계 변화가 이 값 이하이면 멈춥니다 |
| `iteration_limit` | 0–1000, 기본 200. 수렴하지 않고 여기서 끝난 실행은 `W-ITERATION-LIMIT`로 경고합니다. 그 설계는 최적해가 아닙니다 |

하중이 하나는 있어야 합니다. `supports`(3D 키), `gauge_pressure`, 점하중, 강제 변위, 열 키는 이름을 들어 거부합니다. 메시는 삼각형 200,000개까지(`E-MESH-COUNT`), 필터가 묶는 삼각형 쌍은 메시에서 세어 2e7개까지이며, 그만큼이면 메모리를 약 2.4 GB 씁니다(`filter_radius`의 `E-DOMAIN`).

**필터 반지름.** 가장 가는 부재의 크기를 정하고 설계가 메시에 따라 달라지지 않게 하므로, 삼각형 여럿에 걸쳐야 합니다. 예제는 요소 크기의 두 배를 씁니다. 4 mm 요소에서 반지름이 1 mm면 이웃 삼각형에 하나도 닿지 않아 필터가 아무 일도 하지 않고, 순응도가 570이 아니라 404 J/m로 끝납니다. 반지름 안의 다른 삼각형이 평균 3개보다 적으면 `W-FILTER-RADIUS`로 경고하고 설계는 그대로 돌려줍니다. 순응도는 같은 반지름끼리만 견주십시오.

**변의 일부에만 거는 하중이나 지지.** 그 부분을 변 위의 `segment` 피처로 그리고 `boundary_tags`로 이름을 붙이면, 그 태그가 변처럼 견인력이나 지지를 받습니다.

```json
"features": [{"name": "pad", "type": "segment", "points": [[0, 100], [5, 100]]}],
"boundary_tags": [{"tag": "load", "select": {"boundary": {"feature": "pad"}}}]
```

## 결과

실행은 그림이 아니라 숫자를 남깁니다. 배치를 보려면 저장한 결과의 필터 밀도를 그리십시오.

```python
import matplotlib.pyplot as plt
import numpy as np

f = np.load("plate_results/fields.npz")
x, y = f["node_coordinates"].T * 1e3                          # mm
plt.tripcolor(x, y, f["triangles"], facecolors=f["filtered_density"], cmap="gray_r", vmin=0, vmax=1)
plt.gca().set_aspect("equal")
plt.savefig("plate.png", dpi=150)                             # 검정은 재료, 흰색은 빈 곳
```

`fields.npz`에는 메시, `design_density`와 `filtered_density` (T,), 마지막 설계의 `displacement` (N, 2), `compliance_per_depth`와 `volume_fraction` (n + 1,), `relative_update` (n,), `optimality_residual` (n + 1,)가 있습니다. `summary.json`에는 설정, 갱신 횟수, `reason`, 처음과 마지막의 깊이당 순응도, 마지막 `optimality_residual`이 더 있습니다. 구성 요소에 `depth`가 있으면 전체 값 `initial_compliance`와 `compliance`를 J로 함께 줍니다.

`reason`이 `converged`이면 마지막 갱신에서 설계가 조금만 바뀌었다는 뜻이지 가장 좋은 설계라는 뜻은 아닙니다. `optimality_residual`은 마지막 설계가 최적 조건에서 얼마나 벗어났는지를 말합니다. 최적이면 0이고, 멀수록 커집니다. 수렴은 순응도 이력으로도 판단하십시오. 최적성 기준 갱신은 순응도가 자리 잡은 뒤에도 회색 밀도를 계속 바꿀 수 있습니다.

## 실행이 설계에 대해 알리는 것

두 경고 모두 결과를 바꾸지 않으며, 물리 항목의 `"accept": {"<코드>": "이유"}`로 인정합니다. [`mechanics.topology3d`](mechanics_topology3d.md)에서도 같습니다.

- **`W-P1-LOCKING`(`mesh.element_size`에): 마지막 설계에 비해 요소가 너무 뻣뻣합니다.** 배치는 너비가 요소 몇 개인 부재로 이루어지는데 1차 요소는 거의 굽지 못합니다. 그러면 순응도가 작게 나오고,
  설계도 그 값으로 평가됩니다. 실행은 마지막 설계의 변형률이 요소 사이에서 뛰는 정도로 오차를 [추정](../galerkin/stress_recovery.md#강성이-고르지-않은-설계)해 3.75 %부터 경고합니다. 참 오차는 추정의 두 배쯤까지입니다.
  `filter_radius`는 그대로 두고 요소를 작게 하십시오.
- **`W-DESIGN-UNIFORM`(`physics.<n>.relative_tolerance`에): 설계가 아직 거의 고릅니다.** `penalization_exponent`가 1보다 큰데도 모든 밀도가 부피 비에서 0.2 안입니다. 고르게 당긴 부품은 처음 몇 번의 갱신에서 조금만
  바뀌어 기본 `relative_tolerance`보다 작으므로 `converged`로 멈춥니다. 300 × 100 mm 띠는 3번 만에 멈추며, 그때의 순응도는 1e-3으로 더 돌렸을 때의 3.3배입니다.
  고른 설계가 어떤 배치 못지않게 뻣뻣할 때도 있습니다. 첫 표본에서 이렇게 멈춘 셋을 더 돌리니 순응도가 69 %, 26 %, 0.3 % 내려갔습니다. 메시지가 알려 주는
  `relative_tolerance`(기본값에서는 1e-3)와 갱신 400번으로 다시 돌려 두 순응도를 견주십시오.

무작위 외팔보, 반쪽 보, 당긴 판을, 밀도는 그대로 두고 요소를 나눈 메시의 2차 요소와 견주었습니다. 규칙은 첫 표본 50개를 본 뒤 2026-12-24에 등록했습니다. 첫 표본에서는 10개가 10 % 넘게(3D에서 최대 66 %) 틀렸는데
아무 말이 없었습니다.

| 둘째 표본의 검사 | 기준 | 125개 모두 | 2D 100개 | 3D 25개 |
|---|---|---|---|---|
| 순응도가 10 % 넘게(최대 58 %) 틀림: `W-P1-LOCKING` | ≥ 95 % | 26개 중 26개 | 9개 중 9개 | 17개 중 17개 |
| 5 % 이하로 틀림: `W-P1-LOCKING` | ≤ 5 % | 67개 중 0개 | 62개 중 0개 | 5개 중 0개 |
| `converged`인데 1e-3까지 더 돌리면 10 % 넘게 내려감: `W-DESIGN-UNIFORM` | 모두 | 2개 중 2개 | 1개 중 1개 | 1개 중 1개 |
| 더 돌려도 5 % 이하로 내려감: `W-DESIGN-UNIFORM` | ≤ 5 % | 122개 중 2개 | 99개 중 1개 | 23개 중 1개 |

처음 한도는 4 %였습니다. 26개 가운데 하나(푸아송 비 0.489, 평면 변형률의 외팔보, 12 % 틀림)와 배포하는 3D 예제를 놓쳤습니다. 그래서 3.75 %로 정한 뒤 새 난수의 셋째 표본으로
확인했습니다: 125개 가운데 10 % 넘게 틀린 21개를 모두 알렸고, 5 % 이하로 틀린 67개에는 경고가 없었습니다. 푸아송 비가 0.5에 가까우면 추정이 너무 후합니다.
검사에는 실행 시간의 0.1~0.5 %가 듭니다.

## 검증

구현 전(2026-12-23)에 등록했습니다. 시험은 `tests/simcase/test_topology2d_documents.py`와 `tests/simcase/test_crosscheck_skfem_topology2d_documents.py`입니다. Linux, Python 3.12에서 쟀습니다.

| 검사 | 경우 | 문턱 | 측정값 |
|---|---|---|---|
| C1 | 예제: `simcase.run`, 명령줄의 `fields.npz`, 시험이 저장된 메시에서 직접 부른 엔진; 성분별 지지의 평면 변형률 반쪽 보 | 모든 배열의 SHA-256 동일 | 동일 |
| C2 | 예제를 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 |
| C3 | 풀이 전 거부의 코드와 경로 | 모두 | 모두 |
| T1 | 축방향 체적력을 받는 2 × 0.5 m 띠(ν = 0, p = 1, f = 0.5, r = 2h), h = 0.05·0.025 m, 하한 C_LB(V)와 최적값 C* = b²HL³/(4E₀f) | 모든 반복에서 C ≥ C_LB(1 − 1e-12); \|C/C* − 1\| ≤ 1e-2, 고운 쪽 오차가 더 크지 않음; 밀도 L1 ≤ 5e-2 | 성립; 4.2e-5, 2.1e-5; 8.7e-4, 3.1e-4 |
| T2 | 갱신 없음: C를 같은 판의 `mechanics.elasticity2d` 외력 일 W로 구한 W / [ε + fᵖ(1 − ε)]와 비교, ε = 1e-9와 0.1 | ≤ 1e-9 | 1.1e-14, 1.3e-13 |
| T3 | 예제: 모든 반복의 부피; 순응도가 오르지 않음 | \|V − f\| ≤ 1e-6; 상대 1e-9 이하 | 1.7e-16; 항상 감소 |
| T4 | 예제를 4 mm와 2 mm로, r 고정 | 마지막 순응도 차이 5e-2 이내 | 1.72e-2 |
| T5 | 예제의 마지막 설계를 저장된 메시에서 scikit-fem 12.0.2와 비교(자체 조립과 풀이; 필터는 정의에서 다시 씀) | ≤ 1e-9 | 4.3e-14 |

`W-FILTER-RADIUS`의 문턱(고르는 규칙을 재기 전에 등록, 2026-12-23): 반지름을 고정하고 요소를 반으로 줄여도 마지막 순응도가 5e-2 안에서만 바뀌기 시작하는 가장 작은 평균 이웃 수를 올림한 값입니다. 예제와 반쪽 보에서 그 변화는 이웃이 없을 때 0.13과 0.11, 1.5개일 때 0.005와 0.062, 2.5개부터는 0.025 이하여서 문턱은 3입니다. 예제의 값은 44입니다.

C1에서는 하중 변을 메시 태그의 순서로 주어야 합니다. 하중은 변마다 더하므로 순서가 다르면 마지막 비트가 바뀌고(상대 1.2e-16), 갱신이 그 차이를 모든 배열로 옮깁니다(순응도 상대 4e-13).

## 한계

- 고체 재료 하나, 0 변위, P1 삼각형, 선형 탄성, 순응도만, 하중 경우 하나입니다. 0과 1로 투영하지 않고 응력 제한도 없습니다.
- T4의 두 실행은 설계 허용값이 아니라 60회 갱신에서 멈춥니다. 엔진 문서의 고운 메시 수렴 검사는 아직 열려 있습니다.
- macOS와 Windows에서는 돌리지 않았습니다.
