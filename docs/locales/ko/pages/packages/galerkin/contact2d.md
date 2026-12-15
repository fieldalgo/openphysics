# 평면 탄성체의 마찰 없는 접촉

[English](../../../../../packages/galerkin/contact2d.md) | **한국어**

`galerkin.contact2d.solve_frictionless_contact_2d`는 평면 P1 탄성체끼리, 또는 탄성체와
강체 꺾은선 사이의 마찰 없는 소변형 접촉을 풉니다. 물체들의 메시는 서로 맞지 않아도
됩니다. 결과는 물체별 변위·변형률·응력, 접촉 경계를 따른 접촉압, 접촉 폭, 접촉력, 지지
반력과 능동 집합의 이력입니다.

```python
from galerkin.contact2d import (ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_frictionless_contact_2d)

block = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3,
                      prescribed_displacement={(node, 0): 0.0, ...})
punch = RigidSurface2D(nodes, prescribed_displacement=(0.0, -1e-4))   # 꺾은선 (M, 2), m
result = solve_frictionless_contact_2d([block], [ContactPair2D((0, "top"), punch)], plane="strain")
result.contact[0].contact_pressure      # slave 노드의 Pa, 압축이 양수
result.contact[0].contact_width         # m
result.contact[0].contact_force_per_depth   # N/m, slave 물체가 받는 힘
```

## 입력

- `ElasticBody2D(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
  body_force_density=None, traction=None)`: `galerkin.mesh.Mesh` 하나와,
  `galerkin.elasticity.solve_elasticity`가 받는 데이터입니다. 이름·단위·규칙이 같습니다
  (스칼라 또는 영역 표, Pa; `(노드, 성분)` → m; N/m³; `{boundary_edges 태그: (2,) Pa 또는 함수}`).
- `RigidSurface2D(nodes, *, prescribed_displacement=None)`: `nodes` (M, 2) m를 잇는 강체
  꺾은선이고, (2,) m 병진으로 옮겨집니다. 직선은 노드 두 개로 나타내며, 꺾은선의 방향은
  상관없습니다.
- `ContactPair2D(slave, master)`: `slave`는 `(물체 번호, boundary_edges 태그)`이고,
  `master`는 다른 `(물체 번호, 태그)` 또는 `RigidSurface2D`입니다.
- `plane`: `"strain"` 또는 `"stress"`.

## 방법

- 짝은 기준 형상에서 한 번 찾습니다. 비침투 조건은 곧은 slave 변마다 바깥 법선 방향으로
  선형화합니다(작은 변위, 작은 미끄러짐).
- **mortar segment-to-segment.** slave 변마다, master 변을 그 변의 법선 방향으로 투영했을
  때 시작하고 끝나는 점에서 자릅니다(Puso–Laursen). 한 조각에 master 변이 여럿 투영되면
  틈이 가장 작은 변을 씁니다. 조각 안에서 master 위치는 slave 좌표의 아핀 함수이므로,
  가중 틈 `g_j = ∫ φ_j g ds`와 결합 행렬을 3점 Gauss로 정확히 적분합니다.
- **표준 P1 승수.** slave 경계 노드의 승수 `λ_j`가 접촉압 `p_h = Σ λ_j φ_j`를 줍니다.
  이산 조건은 `λ_j ≥ 0`, `g_j ≥ 0`, `λ_j g_j = 0`입니다. 지지 구간에 master 투영이 하나도
  없는 slave 노드에는 승수를 두지 않습니다.
- **능동 집합(반평활 Newton).** 변형 전 가중 틈이 양수가 아닌 노드에서 시작해,
  `c = E_max / (가장 짧은 slave 변)`으로 `A ← {j : λ_j − c g_j > 0}`를 집합이 되풀이될
  때까지 반복합니다. 자유 자유도의 강성은 한 번만 분해하고, 반복마다 능동 승수에 대한
  작은 조밀 Schur 계를 풉니다. 50회를 넘기거나 앞서 나온 집합이 다시 나오면
  `ContactConvergenceError`(이력 포함)를 냅니다.
- 끝난 상태에서 능동 승수는 양수이고 가중 틈은 반올림 수준에서 0입니다. 비능동 승수는
  정확히 0이고 틈은 음수가 아닙니다. slave 쪽이 덮인 곳에서는 양쪽 mortar 힘이 크기가
  같고 방향이 반대입니다.

## 결과

`FrictionlessContact2DResult`는 물체 순서의 튜플을 담습니다.

- `displacement` (N, 2) m
- 삼각형별 `strain`, `stress` (`[xx, yy, xy]`, 공학 전단; Pa)
- `applied_force_per_depth`, `reaction_force_per_depth`, `contact_force_per_depth`
  (N, 2) N/m. 셋을 물체마다 합하면 0입니다.

그 밖의 필드:

- `contact`: 짝마다 `ContactSurface2DResult` 하나
- `active_set_history`: 반복마다 짝별 능동 slave 노드(초기 집합부터)
- `iterations`
- `complementarity_residual` (Pa m)

`ContactSurface2DResult`의 필드:

- slave 승수 노드의 `nodes`, `coordinates`
- `contact_pressure` (Pa)
- `weighted_gap` (m²), `gap` (m, 가중 틈을 `∫ φ_j`로 나눈 값)
- `active`
- `contact_force_per_depth`: slave 물체가 받는 (2,) N/m
- `contact_width` (m): `p_h > 0`인 변에서 짝이 있는 slave 길이

## 한계

- **접촉만으로 지지되는 물체는 받지 않습니다.** 물체마다 자기 `prescribed_displacement`만으로
  모든 강체 운동이 막혀 있어야 하고, 아니면 그 물체 번호를 적은 ValueError가 납니다. 그런
  물체는 지정 변위(예: 펀치 윗면)로 하중을 주십시오.
- 지원하지 않는 것: 마찰, 대변형·대미끄러짐(짝을 다시 찾지 않음), 자기 접촉, 동역학, 3D,
  축대칭, P2 요소, JAX·PyTorch 값.
- 가중 틈은 승수 노드에서만 지키므로, 노드 사이의 점별 틈은 조금 음수일 수 있습니다. 메시가
  성기면 slave 변 하나 위의 틈 변화보다 얕은 압입이 평균되어 사라질 수 있습니다.
- 짝 구간 끝의 slave 노드는 지지 구간이 master 투영과 겹칠 때만 승수 노드가 됩니다.

## 검증

아래 판정 기준은 모두 엔진 값이 생기기 전에 정했습니다. 숫자는
Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1에서 얻었습니다.

**P 패치 시험(반올림까지 정확; 기준 상대 1e-9).** 균일 단축 압축 `σ_yy = −1 MPa`는 P1이
정확히 담는 일차장입니다. 표준 P1 mortar는 slave 쪽이 완전히 덮이면 상수 압력을 그대로
재현합니다. 정답장은 바깥 위·아래 변에 지정합니다.

| 사례 | 변위 | 응력 | 승수 | 반복 |
|---|---|---|---|---|
| P1 비일치 블록(7×3 / 5×4), 한 재료 | 9.5e-16 | 4.5e-15 | 5.6e-15 | 1 |
| P2 두 재료(E 1 / 3 GPa, ν 0.3 / 0.2), 미끄러짐, slave·master 바꿈 | 9.7e-16 | 8.7e-15 | 5.5e-15 | 1 |
| P3 P2를 30° 회전 | 5.3e-14 | 1.3e-13 | 5.2e-13 | 2 |
| P4 강체 직선 아래 블록 | 2.0e-15 | 2.1e-15 | 6.1e-15 | 1 |

넷 다 이전 기준 1e-10보다도 작고, 모든 사례에서 slave 노드가 전부 능동으로 끝납니다.

**H 정확 Hertz 해와 메시 수렴.** 평면 변형 Hertz 이론은 선형화한 연직 틈
`x²/(2R) + c`를 가진 반평면입니다. 평평한 탄성 블록을 강체 포물선이 누르면 바로 이
틈이 되므로, 정확해는 Hertz 반평면 장(Westergaard 형식)입니다. 이 장을 옆·아래 변에
지정하므로 유한 영역에서 오는 절단 오차가 없습니다.

사례: E 1 GPa, ν 0.3, R 50 mm, a 1 mm, 블록 [−4a, 4a] × [−4a, 0]. 강체 포물선은 노드
20,001개의 꺾은선이고, 16·2^k × 8·2^k 칸 메시(k 0–4)는 접촉 구간에 원소 4–64개를 둡니다.

접촉 끝 근처에서 해는 `u ~ r^{3/2}`, `p ~ r^{1/2}`처럼 행동합니다. 그래서 이론 차수는
변위 H1 1, 접촉압 L2 1(제곱근 끝점의 P1 최선 근사), 변위 L2 1.5입니다. 변위 L2는 변분
부등식에서 쌍대 논증이 2를 주지 않으므로 H1 차수에 1/2을 더한 값을 씁니다. 등록한 하한은
0.85, 0.85, 1.35입니다.

| k | H1 오차 | L2 오차 (m) | 접촉압 L2 오차 | p_max 오차 | 합력 오차 | 반복 |
|---|---|---|---|---|---|---|
| 0 | 6.71e-6 | 1.49e-9 | 7.40e4 | 12.9 % | 5.5 % | 5 |
| 1 | 3.55e-6 | 4.91e-10 | 3.21e4 | 3.4 % | 1.6 % | 8 |
| 2 | 1.82e-6 | 1.40e-10 | 1.51e4 | 0.73 % | 0.44 % | 8 |
| 3 | 9.16e-7 | 3.71e-11 | 7.39e3 | 0.17 % | 0.11 % | 13 |
| 4 | 4.60e-7 | 9.55e-12 | 3.67e3 | 0.042 % | 0.029 % | 14 |

마지막 두 쌍의 관측 차수:

- H1: 0.987, 0.994
- L2: 1.912, 1.957
- 접촉압 L2: 1.029, 1.009

모두 등록한 하한을 넘습니다. 접촉 폭은 모든 수준에서 등록 기준대로 2a의 1.5 h 안에
있고, 실제로는 반올림 수준에서 정확합니다(이 메시들은 ±a에 노드가 있습니다). k = 4에서
최대 압력은 1 %, 합력은 0.5 % 안에 듭니다(등록 기준).

빈 능동 집합에서 시작해도(k = 2) 같은 해에 8회 대신 6회 만에 이릅니다.

**E 두 탄성체: scikit-fem ex04의 문제.** 원통 조각(R = 1, 아래 면이 원)을 블록(E 1000,
ν 0.3)에 3 mm 밀어 넣습니다. 이 엔진은 같은 sinh 등급 격자 선 위의 P1 삼각형으로
k 2–5 수준을 풉니다. 기준은 이 엔진이 생기기 전에 저장한 scikit-fem 자체의 ex04 Quad2
Nitsche 해, 가장 세밀한 수준(저장소 커밋 be3e8121, PyPI 릴리스 아님)입니다. 그 접촉력은
0.727475 N/m입니다.

| k | 접촉력 (N/m) | 차이 | 반복 |
|---|---|---|---|
| 2 | 0.735095 | 1.0 % | 6 |
| 3 | 0.729274 | 0.25 % | 9 |
| 4 | 0.727909 | 0.060 % | 14 |
| 5 | 0.727611 | 0.019 % | 20 |

기준은 k = 5에서 0.3 %였습니다. 이 힘에서 구한 Hertz 반폭 `sqrt(4PR/(πE*))`은
0.04106이고 계산한 반폭은 0.04134입니다. 유한 형상이라 이 비교는 보고만 합니다.

**S scikit-fem, 같은 메시·같은 이산화(맹검).** 저장값은 이 엔진이 생기기 전에 생성기 두
개가 만들었습니다. 하나는 엔진 작성자가, 다른 하나는 글로 쓴 사례 정의만 보고 따로
썼습니다. 둘 다 다음을 씁니다.

- scikit-fem의 P1 강성
- scikit-fem의 Puso–Laursen 분할(`skfem.supermeshing.mortar_quadrature`)
- 승수로 slave 메시의 스칼라 P1 흔적
- 글로 쓴 능동 집합 규칙

두 생성기의 값은 비트까지 같습니다. 이 엔진과의 일치:

| 사례 | 변위 | 승수 | 합력 | 능동 집합 |
|---|---|---|---|---|
| ex04 k = 1 | 6.6e-12 | 3.2e-10 | 6.2e-13 | 같음 |
| ex04 k = 2 | 7.0e-11 | 6.6e-9 | 5.1e-12 | 같음 |
| 패치 P2 | 1.3e-11 | 1.7e-10 | 9.9e-13 | 같음 |

기준은 항목마다 1e-8과 같은 능동 집합이었습니다. k = 2 승수는 기준에 1.5배 안까지
다가갑니다. 시험 `test_crosscheck_skfem_contact2d.py`는 ex04 k = 1과 패치를 저장 기록
`reference_values/scikit-fem/contact2d_mortar.json`과 비교합니다.

S의 한계: 방법과 능동 집합 규칙은 양쪽 모두 같은 글로 쓴 식입니다. 독립성은 scikit-fem의
분할·기저·구적·강성에서 옵니다.

**C 위의 모든 실행에서.**

- 능동 집합은 진동 없이 50회 안에 멈췄습니다.
- 승수는 음수가 없었고, 비능동 승수는 정확히 0이었습니다.
- 가장 작은 노드 틈은 최대 변위의 −2.4e-16 이상이었습니다.
- `|λ g|`는 `max λ · max |u|`의 4.9e-16 이하였습니다.
- 물체마다 힘의 합은 접촉력의 1.3e-11 이하였습니다.
- 양쪽 mortar 힘의 합은 7.6e-16 이하였습니다.

`tests/galerkin/test_contact2d.py`는 패치 P1–P4, 강체 원 아래 부분 접촉(상보성, 평형, 압입이
깊을수록 넓어지는 접촉 폭), 거부 사례와 수렴 오류를 확인합니다.

## Coulomb 마찰

`galerkin.contact2d.solve_frictional_contact_2d`는 같은 이산화에 Coulomb 마찰(점착과 미끄럼에 같은 마찰 계수)을
더합니다. 하중 경로를 풀며, `steps`는 `ContactLoadStep2D(bodies=[...], contact_pairs=[...])`의 열입니다. 모든 단계는
메시·재료·지정 자유도·짝·강체 꺾은선 노드가 같아야 합니다. 지정 변위·하중·강체 병진은 단계마다 달라도 됩니다.
미끄럼은 이전 단계의 수렴 상태부터(첫 단계는 0부터) 재므로 결과가 경로에 따라 달라집니다.

```python
from galerkin.contact2d import ContactLoadStep2D, solve_frictional_contact_2d

steps = [ContactLoadStep2D(bodies=[block_pressed], contact_pairs=[pair]),
         ContactLoadStep2D(bodies=[block_sheared], contact_pairs=[pair])]
result = solve_frictional_contact_2d(steps, plane="strain", friction_coefficient=0.3)  # 짝마다 값도 가능
last = result.steps[-1].contact[0]
last.tangential_traction    # slave 변의 접선 방향 Pa
last.slip                   # m, 누적
last.state                  # 0 열림, 1 점착, 2 미끄럼
```

**방법.**

- 접선 승수 `λ_T,j`는 법선 승수와 같은 slave 노드에 둡니다. slave가 받는 접선 견인은 slave 변마다 접선
  `τ = (n_y, −n_x)`(`n`은 바깥 법선) 방향의 `Σ λ_T,j φ_j`입니다. `tangent`는 노드에서 `τ`의 평균입니다.
- 한 단계 동안 slave가 master에 대해 미끄러진 가중 양은 `Δs_j = ∫ φ_j Δ(u_s − u_m)·τ ds`이고, 법선 틈과 같은
  조각·같은 정확 적분으로 계산합니다.
- Coulomb 조건은 노드마다 적용합니다: `|λ_T| ≤ μ λ_N`. 점착 노드는 미끄러지지 않고(`Δs = 0`), 미끄럼 노드는
  `λ_T = −μ λ_N sign(Δs)`입니다(마찰은 미끄럼 반대).
- 단계마다 능동·점착·미끄럼 집합은 Hüeber·Stadler·Wohlmuth(2008)의 2D 반평활 Newton으로 갱신합니다.
  - `A = {λ_N − c g > 0}`
  - 점착 `= {|λ_T − c Δs| < μ(λ_N − c g)}`
  - `A`의 나머지는 `sign(c Δs − λ_T)` 방향으로 미끄럼

  집합이 정해지면 계는 선형입니다(분해해 둔 강성 위에서 승수에 대한 조밀 비대칭 Schur 계). 집합과 미끄럼 방향이
  되풀이되면 그 단계가 끝납니다. 50회를 넘기거나 앞서 나온 상태가 다시 나오면 `ContactConvergenceError`를 냅니다.
- 첫 단계는 변형 전에 닿은 노드를 모두 점착으로 두고 시작하고, 이후 단계는 이전 단계의 상태에서 시작합니다.
- `solve_frictionless_contact_2d`는 바뀌지 않았습니다. 그 결과는 마찰을 넣기 전과 비트까지 같습니다(위 검증 사례의
  모든 결과 배열 해시로 확인). `friction_coefficient=0`인 마찰 해석은 마찰 없는 해와 1e-15 안에서 같습니다.

**결과.** `FrictionalContact2DResult`가 담는 것:

- `steps`: 단계마다 `FrictionalContactStep2DResult` 하나(필드는 `FrictionlessContact2DResult`와 같음)
- 짝별 `friction_coefficient`
- `plane`

짝마다의 `FrictionalContactSurface2DResult`는 마찰 없는 결과에 다음 필드를 더합니다.

- `tangential_traction` (Pa)
- `weighted_slip_increment` (m²)
- `slip_increment`, `slip` (m)
- `state`
- `stick_width` (m)

**한계.**

- Coulomb는 표준 승수의 노드 조건으로 겁니다(점별 법칙의 약한 형태).
- 점착·미끄럼에 계수 하나를 쓰고, 속도에 의존하지 않습니다.
- 작은 미끄러짐만 다루고, 짝은 기준 형상에서 고정합니다.
- 3D는 없습니다.
- 접촉만으로 지지되는 물체는 마찰 없을 때처럼 받지 않습니다.

### 마찰 검증

판정 기준은 모두 이 사례들의 엔진 값이 생기기 전에 정했습니다. 저장값은 scikit-fem 생성기 두 개가 먼저 만들었고,
그중 하나는 사례 정의만 보고 따로 썼습니다. 숫자는 Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1에서 얻었습니다.
1e-12 수준 확인은 OpenBLAS `OPENBLAS_CORETYPE=Haswell`과 `SkylakeX`에서 같은 판정입니다.

**경사 강체 직선(정확, 1e-9).** 블록(6×3칸)의 윗변을 θ만큼 기운 강체 직선 쪽으로 연직으로 0.1 mm 누르고, 옆변에는
정확한 균일 응력을 줍니다. 재료는 E 1 GPa, ν 0.3, 평면 변형, μ 0.2입니다.

상태는 균일하고 정확합니다. `G tan θ ≤ μ(λ + 2G)`인 동안, 곧 `tan θ* = 0.7`(θ* = 34.99°)까지는 점착하고, 그 위에서는
`s = D_t − sign(D_t) μ(λ+2G)|D_n|/G`만큼 균일하게 미끄러집니다.

교과서의 `tan θ = μ`는 중력과 접촉만으로 지지되는 블록의 임계값입니다. 이 1단계는 그런 물체를 받지 않으므로, 임계가
위 식으로 정확한 변위 구동 블록을 씁니다.

| θ | 예상 | 변위 | 응력 | λ_N | λ_T | 미끄럼 | 힘 비 |
|---|---|---|---|---|---|---|---|
| 33° | 전부 점착 | 7.4e-13 | 1.5e-12 | 3.9e-12 | 1.2e-12 | — | 0.1855 |
| 37° | 전부 미끄럼 | 5.8e-13 | 1.4e-12 | 4.0e-12 | 8.0e-13 | 4.5e-12 | μ, 1.4e-16 |

**Cattaneo–Mindlin 부분 미끄럼과 Mindlin–Deresiewicz 되돌림(정확 반평면 장, 메시 수렴).** 같은 재료(E 1 GPa,
ν 0.3)의 두 물체라 법선·접선 응답이 결합하지 않습니다. 상대 곡률 1/R = 0.1 1/m, 접촉 반폭 a = 1 mm, μ = 0.3입니다.

정확한 반평면 장(타원 법선·전단 하중의 중첩)을 바깥 변에 지정합니다. 위 물체에는 중심이 점착한 채 맞닿도록 강체
병진을 더합니다. slave는 아래 블록(16·2^k × 8·2^k칸)입니다. 위 블록(12·2^k × 6·2^k칸, 비일치)은 아랫면을 포물선
`x²/(2R)`으로 굽혔고, 반평면에서 벗어나는 정도는 최대 8e-4 a입니다.

하중 단계:

1. Hertz 접촉
2. 접선 하중 Q/μP = 0.25(점착 반폭 c = 0.866a)
3. Q/μP = 0.5(c = 0.707a)
4. Q/μP = 0.25로 되돌림(되돌리는 동안 미끄러지지 않는 구역 c' = 0.935a)

압력과 접선 견인은 끝점이 제곱근처럼 행동하므로, 둘의 L2 오차 이론 차수는 1입니다.

| 기준 | 등록 | 결과 |
|---|---|---|
| 점착 반폭 | k ≥ 1, 단계 2–4에서 1.5 h 안 | **registered, not met**: k = 4 단계 3에서 1.63 h; 나머지는 모두 1.31 h 이하 |
| 접선 견인 L2 차수, 마지막 두 쌍 | 단계 2–4에서 ≥ 0.85 | **registered, not met**: 단계 2 0.794 / 0.235, 단계 3 1.277 / 0.394, 단계 4 1.221 / 0.724 |
| 압력 L2 차수, 단계 3 | ≥ 0.85 | 0.943 / 0.974 |
| k = 4 접선력 Q, 법선력 P | Q 1 % 안(단계 2–4), P 0.5 % 안(단계 1–4) | Q 최대 0.46 %, P 최대 0.026 % |

k = 4의 접선 견인 오차는 단계 2–4에서 13.9, 11.2, 18.8 Pa·m^½로, 단계 1의 오차 12.2 근처에서 멈춥니다. 이에 대해
결과 뒤에(post hoc) 확인한 사실은 둘입니다.

- **단계 1에서 이미 어긋납니다.** 정확한 견인은 0인데, 이 비일치 메시에서는 점착 노드에 가짜 마찰 견인이 생깁니다.
  이 견인은 차수 0.98로 수렴하고 하중 경로를 따라 이어집니다.
- **일치 메시면 오차가 줄어듭니다.** 위 메시를 아래와 일치시키면 k = 4 단계 3의 점착 반폭 오차가 1.63 h에서 0.63 h로
  줄어듭니다.

점착 구역은 언제나 이론보다 조금 작게 나옵니다.

**scikit-fem, 같은 메시·같은 이산화(맹검).** 37° 경사와 k = 1의 Cattaneo–Mindlin 경로(네 단계)가 다음 안에서
일치합니다.

- 변위 7.0e-13
- λ_N 3.6e-12
- λ_T 7.2e-13

능동·점착 집합은 모든 단계에서 같습니다. 기준은 1e-8이었습니다. 시험 `test_crosscheck_skfem_contact2d_friction.py`는
저장 기록 `reference_values/scikit-fem/contact2d_friction_mortar.json`을 읽습니다. 한계: 방법과 집합 규칙은 양쪽 모두
같은 글로 쓴 식입니다.

**위 모든 실행의 모든 단계에서:**

- 단계마다 11회 안에 상태가 되풀이되어 끝났습니다.
- 법선 승수는 음수가 없었고, 열린 노드에서는 정확히 0이었습니다.
- 모든 노드에서 `|λ_T| ≤ μ λ_N`가 성립했습니다.
- 미끄럼 노드는 정확히 경계 위에 있었습니다.
- 점착 노드의 미끄럼은 최대 변위의 7.8e-17 이하였습니다.
- 소산은 음수가 아니었습니다(3.0e-17까지).
- 물체마다 힘의 합은 3.3e-12, 짝마다는 3.3e-16 이하였습니다.

`tests/galerkin/test_contact2d_friction.py`가 확인하는 것:

- 경사(정확한 점착·미끄럼, 완전 미끄럼 비)
- μ = 0 경로
- 단계별로 미는 블록의 Coulomb 허용성·소산·전체 미끄럼
- 경로 의존성
- 거부 사례와 수렴 오류
