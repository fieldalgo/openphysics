# 적응 2D 정상 열(사후 오차 추정과 재메시)

[English](../../../../../packages/galerkin/adaptive2d.md) | **한국어**

`galerkin.adaptive`는 평면 정상 열전도 -div(k grad T) = Q를 P1 또는 P2 삼각형에서 풀고, 사후 오차
추정이 오차가 있다고 말하는 곳의 메시를 세분한다. 풀이 → 추정 → 표시 → 재메시를 추정 상대 오차가
충분히 작아지거나 노드·반복 한도에 닿을 때까지 되풀이한다. 같은 식은 k를 유전율, Q를 전하 밀도,
T를 전위로 읽으면 평면 정전기다.

```python
from meshine import Domain, generate
from galerkin.adaptive import solve_steady_heat_adaptive

def mesher(size_fn):
    domain = Domain(size=0.25)
    domain.add_region("body", [(-1, -1), (0, -1), (0, 0), (1, 0), (1, 1), (-1, 1)])
    return generate(domain, "outer", size_fn=size_fn)

result = solve_steady_heat_adaptive(mesher, thermal_conductivity=1.0,
                                    prescribed_temperature={"outer": 300.0},
                                    heat_source_density=1e3,
                                    relative_tolerance=1e-2, node_count_limit=50_000)
result.temperature                 # result.mesh 위의 (N,) K (P2: 노드 다음에 변 중점)
result.relative_error_estimate     # 마지막 풀이의 eta / ||k^1/2 grad T_h||
result.history                     # 풀이마다 AdaptiveIteration 하나: 노드, 미지수, 추정, 벽시계 시간
result.reason                      # 반복을 멈춘 한도
```

galerkin은 메시 생성기를 import하지 않는다. `mesher(size_fn)`은 호출자의 것이다. 첫 메시에는
`None`으로, 그다음에는 목표 변 길이(m)를 돌려주는 크기 함수 `size_fn(x, y)`(배열을 받고 배열을
돌려줌)로 불린다. meshine `generate(..., size_fn=...)`의 계약이다. 돌려주는 값은
`galerkin.from_mesher`가 받는 것이면 된다.

## 입력

- `thermal_conductivity`: k > 0, W/(m K), 수 또는 `{영역 이름: k}`.
- `prescribed_temperature`: `{경계 변 태그: T}`, K. 각 값은 수이거나 (Q, 2) 위치(m)를 받아 (Q,) 값을
  돌려주는 콜백. 노드가 반복마다 바뀌므로 노드 번호가 아니라 태그로 준다. 두 태그가 만나는 모서리
  노드는 먼저 준 태그를 따른다. 태그 없는 경계 변은 단열이다.
- `heat_source_density`: Q, W/m^3, 수, `{영역 이름: Q}` 또는 위치 콜백; None이면 열원 없음.
- `element_order`: 1(기본) 또는 2. P2는 곧은 변을 쓴다. 곡선 경계는 현으로 근사된다.
- `relative_tolerance`(기본 1e-2), `node_count_limit`(100000), `iteration_limit`(30): 추정이 허용치
  이하가 된 첫 풀이, 메시 노드 수가 한도 이상인 첫 풀이, 또는 그 횟수의 풀이 뒤에 멈춘다.
- `marking_fraction` θ(0.5): Dörfler 표시는 지표 제곱의 합이 전체의 θ 이상이 되는 가장 적은
  삼각형을 고른다.
- `on_iteration`: 선택 콜백. 풀이마다 그 풀이의 결과로 불린다(마지막 전까지 `reason`은 None).

물리량에 `str`을 주면 `TypeError`. 들어오는 열유속, 대류, 복사, 축대칭 좌표, 비선형 전도도,
JAX·PyTorch 값은 여기서 받지 않는다. 그런 경우는 고정 메시에서 `galerkin.thermal.solve_steady_heat`를
쓴다.

## 방법

**추정기.** 지름 h_K(가장 긴 변)인 삼각형 K와 길이 h_E인 변 E에 대해:

```
eta_K^2 = h_K^2/k_K ||Q + div(k_K grad T_h)||_K^2
        + 1/2 sum over interior edges   h_E/k_E ||[[k grad T_h . n]]||_E^2     (k_E는 큰 쪽 k)
        +     sum over insulated edges  h_E/k_K ||k_K grad T_h . n||_E^2
```

발산 항은 P1에서 0이고 P2에서는 k_K 곱하기 T_h의 (상수) 라플라시안이다. 체적 적분은 36점 Duffy
곱 규칙(10차까지 정확), 변 적분은 3점 Gauss–Legendre. Dirichlet 값은 절점 보간으로 들어가며 그 진동은
추정에 없다. 상대 추정은 sqrt(sum eta_K^2) / ||k^1/2 grad T_h||.

**표시와 재메시.** Dörfler 표시 뒤 옛 삼각형마다 목표 크기를 준다: 표시되면 지름의 절반, 아니면 지름.
`size_fn(x, y)`는 무게중심이 가장 가까운 옛 삼각형의 목표를 돌려준다(정확히 같으면 번호가 작은 쪽).
메시 생성기는 자기 영역 크기와 최솟값을 잡으므로 영역 크기가 위 한계가 되고, 생성기의 품질 규칙이
등급을 만든다. 반복마다 새 메시에서 새로 풀며 해를 옮기지 않는다. 정렬은 안정 정렬이고 무작위가 없어
같은 입력·같은 플랫폼이면 같은 메시와 값을 낸다(아래에서 확인).

## 결과

`AdaptiveSteadyHeatResult`: `mesh`, `temperature`(K), `edges`(P2 변 값의 (E, 2) 노드 쌍; P1은 None),
`heat_flux`((M, 2) W/m^2, 무게중심의 -k grad T), `error_indicator_share`((M,) 합에 대한 eta_K^2),
`relative_error_estimate`, `history`(`AdaptiveIteration` 기록: `mesh_node_count`,
`degree_of_freedom_count`, `relative_error_estimate`, `marked_element_count`, `mesh_wall_time`,
`solve_wall_time`, `estimate_wall_time`(s)), `reason`.

## 검증

판정 기준은 결과 전에 프로젝트의 비공개 연구 노트에 등록했다. 시험: `tests/galerkin/test_adaptive2d.py`,
`test_crosscheck_skfem_adaptive2d.py`, `test_adaptive2d_rates.py`(무거운 행은
`OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`일 때만 돈다). 정확한 오차는 시험 안에서 닫힌 꼴 기울기로
적분하며(`tests/galerkin/adaptive2d_cases.py`) 추정기와 독립이다.

| 기준 | 등록 | 측정(Linux x86-64, Python 3.12, 1 스레드) |
|---|---|---|
| A 패치 시험(P1 선형, P1 두 층 k = 1 \| 4, P2 이차), 풀이 1회 | eta_rel <= 1e-10, 절점 오차 <= 1e-12 max\|T\| | 충족: eta_rel 3e-15–2e-14, 절점 오차 <= 1e-14; OpenBLAS Haswell·SkylakeX 커널 |
| E 결정성, L자 모서리, P1, 노드 2e4 | 두 번 실행과 서브프로세스에서 같은 SHA-256 | 충족 |
| X1 scikit-fem 12.0.2 ex22 메시: 같은 P1 해 | <= 1e-10 max\|u\| | 충족: 2.4e-15(두 커널) |
| X2 같은 메시: eta_K^2의 요소·변 부분 | <= 1e-10 최댓값 | 충족: 3.4e-16, 2.1e-15 |

W. F. Mitchell, *A collection of 2D elliptic problems for testing adaptive grid refinement
algorithms*, Appl. Math. Comput. 220 (2013) 350–364의 NIST 기준 문제 — L자 영역의 재진입 모서리
r^(2/3) sin(2θ/3), 봉우리 exp(-1000 r^2), 완만한 파면 atan(20 (r - 0.7)) — 에서 수렴 차수·효율·적분
검사 행(B, B2, I, X3, C0)은 무거운 행이며, 돌린 결과를 이 절에 기록한다.

## 한계

- 평면 데카르트만; Dirichlet과 단열 경계만; 선형 등방 k.
- 중첩 세분이 아니라 재메시: 반복마다 메시 생성과 풀이를 처음부터 하므로 반복당 비용은 전체 메시와 풀이다.
- 잔차 추정기의 상수를 모르므로 `relative_error_estimate`는 오차의 지표이지 한계가 아니다. 추정 대 실제
  오차의 측정 비는 검증 절에 기록한다.
- 경계 자료의 진동은 추정하지 않는다.
- macOS와 Windows는 돌려 보지 않았다.
