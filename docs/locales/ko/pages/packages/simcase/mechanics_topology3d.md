# 3D 구성 요소의 위상 최적화(`mechanics.topology3d`)

[English](../../../../../packages/simcase/mechanics_topology3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.topology3d`는 버전 1 기하 블록의 `3d` 구성 요소 하나에서 고체 재료 하나의 가장 단단한 배치, 곧 정한 부피
분율에서 하중 아래 최소 순응도를 찾습니다. P1 사면체에서
[`galerkin.topology_optimization3d.optimize_compliance_3d`](../galerkin/topology_optimization3d.md)를 부릅니다:
SIMP 강성 법칙, 물리 반지름이 고정된 밀도 필터, 최적성 기준 갱신. 기하, 메시 경로, 경계 이름은
[`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 같고, 메시된 모든 영역이 설계 영역입니다. Studio의 3D 보기가
이 타입을 설정하고 실행하고 보여 줍니다([Studio 3D](studio_3d.md#좁은-관로와-위상-최적화)).

예제 [`examples/simcase/topology_cantilever3d.json`](../../../../../../examples/simcase/topology_cantilever3d.json)은
3 × 1 × 0.5 m 강철 외팔보(E = 200 GPa, ν = 0.3)로, 왼쪽 면을 고정하고 오른쪽 면을 1 MPa로 아래로 당기며 f = 0.3,
r = 0.15 m, 갱신 최대 60번, 0.1 m 요소(사면체 17,415개, 약 30초)입니다. 반복 한계에서 멈추고 순응도는 10,544 J에서
1,253.7 J로 내려갑니다. 이 메시에서 배치의 가는 부재는 8–10 % 너무 뻣뻣합니다([한계](#한계)).

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/topology_cantilever3d.json"))
result.filtered_density           # (T,) 사면체마다 값 하나, 0은 빈 곳, 1은 고체
result.compliance                 # (n + 1,) J, 처음과 갱신마다
result.summary()["reason"]        # "converged" 또는 "iteration_limit"
```

**예제의 메시는 거칩니다.** 실행이 두 까닭으로 경고합니다([`W-P1-LOCKING`](#한계)). 마지막 설계의 얇은 부재에 비해 요소가 너무 뻣뻣합니다. 그리고 처음 형상은 두께 0.5 m에 요소가 5개로 [6개](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)보다 적습니다. 문서는 이 경고를 인정하고 각각 얼마나 중요한지 적어 둡니다. 하중은 요소가 10개인 1 m 높이 쪽으로 굽히며, 처음 처짐은 27절점 육면체보다 1.6 % 작습니다. 두께에 6개를 두면 실행이 90초를 넘습니다.

## 키

`materials.<m>`는 `youngs_modulus`와 `poisson_ratio`를 줍니다. 모든 영역은 같은 재료를 적습니다(둘째 고체 재료는
`materials`에서 거부). `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `supports` | 필수: `{경계: "fixed"}`, 변위 0; 롤러와 `prescribed_displacement`는 거부(엔진은 지지의 모든 성분을 0으로 묶음) |
| `accept` | `{"W-P1-LOCKING": "이유"}`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)를 인정함 |
| `traction` | `{경계: [x, y, z]}`, Pa, 전체 표면력 |
| `body_force_density` | `[x, y, z]`, N/m³, 상수(밀도로 비례 조정하지 않음) |
| `volume_fraction` | 필수: (0, 1), 모든 설계가 지키는 필터한 밀도의 부피 가중 평균 |
| `filter_radius` | 필수: 길이 > 0. 요소 크기의 두 배 이상을 쓰십시오. 그 안의 다른 사면체가 평균 하나보다 적으면 필터가 거의 없는 셈이라 `W-FILTER-RADIUS`로 경고합니다. 요소를 반으로 줄이면 반지름과 상관없이 순응도가 19~45 % 달라 문턱을 재지 못했고, 이웃 하나라는 문턱은 잰 뒤에 고른 것입니다 |
| `penalization_exponent` | p ≥ 1, 기본 3 |
| `minimum_stiffness_ratio` | 기본 1e-9 |
| `move_limit` | 기본 0.2; `relative_tolerance` 이하이면 모든 갱신이 수렴으로 읽히므로 거부합니다 |
| `relative_tolerance` | 기본 1e-2: 갱신의 가장 큰 설계 변화가 이 값 이하이면 멈춤 |
| `iteration_limit` | 0–1000, 기본 200. 수렴하지 않고 여기서 끝난 실행은 `W-ITERATION-LIMIT`로 경고합니다. 그 설계는 최적해가 아닙니다 |

문서에는 하중(표면력이나 체적력)이 있어야 합니다(없으면 `physics.<n>`에서 `E-KEY-MISSING`). 지지가 묶은 성분에 걸린
하중은 엔진의 말로 거부합니다. 해석은 `{"type": "single"}`이고 `mesh.element_size`는 필수입니다. `gauge_pressure`,
`force`, `element_order`와 엔진이 받지 않는 다른 `mechanics.elasticity3d` 키는 이름으로 거부합니다.

## 결과

`fields.npz`에는 메시, `design_density`와 `filtered_density` (T,), 마지막 설계의 `displacement` (N, 3),
`compliance`와 `volume_fraction` (n + 1,), `relative_update` (n,)가 있습니다. `summary.json`에는 최적화기 설정,
반복 수, `reason`, 처음과 마지막 순응도, 마지막 부피 분율, 마지막 상대 갱신량, 마지막 `optimality_residual`(최적에서 0, 뜻을 적은 문장과 함께), 최대 |u|가 더해집니다.
`simcase.solve_topology3d(doc, mesh)`는 있는 메시(meshloom 경로에서는 그 빌드 결과)에서 풀고,
`simcase.check_topology3d(doc, mesh)`는 풀이 전에 `run`처럼 거부합니다.

`converged`는 마지막 갱신이 작았다는 뜻일 뿐입니다. 최적성 잔차를 보고, 수렴은 순응도 이력으로도 판단하세요. 최적성 기준 갱신은 순응도가 자리 잡은 뒤에도 회색 밀도를 계속 바꿀 수 있습니다.

## 검증

이 검사에서 "예제"는 등록할 때의 0.125 m 메시와 갱신 100번입니다.

`tests/simcase/test_topology3d.py`에 구현 전에 등록한 검사(2026-12-21)가 있습니다. (t1)은 예제이고, (t2)는 엔진의
Q2/Q3 막대를 문서로 쓴 것입니다: 2 × 0.5 × 0.5 m(상자 피처), x0 고정, 축 방향 체적력, ν = 0, p = 1, f = 0.5,
h = 0.05 m, r = 2h, 상대 허용차 1e-3, 갱신 300번. Linux에서 2026-12-21에 측정:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| T1 | `simcase.run`, 실행의 메시에서 `solve_topology3d`, 시험이 면 태그로 만든 지지와 표면력으로 부른 엔진, (t1)과 (t2) | 모든 배열의 SHA-256 같음 | 배열 6개 중 6개 같음, 둘 다 |
| T2 | (t2)를 막대의 하한 C_LB(V)와 최적 C* = b²AL³/(4E₀f)와 | 모든 반복에서 C ≥ C_LB(1 − 1e-12); \|C/C* − 1\| ≤ 1e-2; 2f(1 − x/L)에 대한 ρ의 부피 가중 L1 ≤ 5e-2 | 성립(가장 가까울 때 2.51e-5 위); 2.51e-5; 9.34e-4(갱신 16번, 수렴, 사면체 22,727개) |
| T3 | (t1) 불변량 | 모든 반복에서 \|V − f\| ≤ 1e-6; 순응도가 상대 1e-9보다 더 오르지 않음 | 1.11e-16; 오르지 않음(가장 큰 상대 변화 −4.59e-5) |
| T4 | (t1)을 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트까지 같음 | 같음 |
| T5 | 거부: 롤러, 0이 아닌 변위, f = 0, 1, 1.2, r = 0, p < 1, 1000보다 큰 반복 한계, 재료 둘, ν 없음, 묶인 성분의 하중, 하중 없음, 성분 둘인 표면력, `2d` 구성 요소 | 코드와 경로 | 15개 모두 |

## 한계

- 설계의 수렴은 엔진의 것입니다. T는 막대의 최적과 불변량을 확인하고, 외팔보의 수렴한 모양은 확인하지 않습니다
  (엔진 문서는 수렴 검사 Q6c와 Q8을 열린 항목으로 둡니다).
- **선형 사면체는 굽힘에 뻣뻣하고, 배치는 가는 부재로 이루어집니다.** 예제의 꽉 찬 블록은 0.125 m에서 2.4 % 너무
  뻣뻣하지만 최적 배치는 18–26 % 너무 뻣뻣합니다. 예제의 0.1 m에서는 배치가 8–10 % 너무 뻣뻣합니다: 같은 배치의
  순응도가 10절점 사면체에서는 1,253.7 J이 아니라 1,391 J입니다. 0.125 m에서 찾은 배치는 거기서 1,570 J이므로, 더 고운
  메시는 매끈한 사본이 아니라 더 나은 설계를 찾습니다. 쓰기 전에 두 메시 크기의 배치를 비교하십시오. 추정한 오차가 3.75 %부터면 실행이
  [알립니다](mechanics_topology2d.md#실행이-설계에-대해-알리는-것)(`W-P1-LOCKING`). 예제도 추정이 3.9 %라 여기에 들며, 까닭을 적어 경고를
  인정합니다. 0.08 m 메시로는 6 % 작고 네 배쯤 오래 걸립니다. [가늘거나 얇은 처음 형상](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)에 요소가 모자랄 때의 경고도
  코드가 같습니다. 한 실행은 둘을 담은 경고 하나를 내고, `accept` 하나가 둘을 함께 인정합니다. 설계가 아직 고른 채일 때도 알립니다(`W-DESIGN-UNIFORM`).
- 고체 재료 하나, 고정 지지, P1 사면체, 선형 탄성, 순응도만.
