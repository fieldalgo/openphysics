# 사면체 탄성체의 마찰 없는 접촉

[English](../../../../../packages/galerkin/contact3d.md) | **한국어**

`galerkin.contact3d.solve_frictionless_contact_3d`는 P1 사면체 탄성체끼리, 또는 탄성체와
강체 삼각형 면 사이의 마찰 없는 소변형 접촉을 풉니다. 물체들의 메시가 서로 맞지 않아도 됩니다.
[contact2d](contact2d.md)의 3D 판이며 모양이 같습니다. 결과는 물체별 변위·변형률·응력, 접촉면마다의
접촉압, 접촉 면적, 접촉력, 지지 반력, 능동 집합 이력입니다.

```python
from galerkin.contact3d import (ContactPair3D, ElasticBody3D, RigidSurface3D,
                                solve_frictionless_contact_3d)

block = ElasticBody3D(mesh3d, youngs_modulus=1e9, poisson_ratio=0.3,
                      prescribed_displacement={(node, 2): 0.0, ...})
punch = RigidSurface3D(nodes, triangles, prescribed_displacement=(0.0, 0.0, -1e-4))
result = solve_frictionless_contact_3d([block], [ContactPair3D((0, "z1"), punch)])
result.contact[0].contact_pressure      # slave 노드의 Pa, 압축 양수
result.contact[0].contact_area          # m^2
result.contact[0].contact_force         # N, slave 물체가 받는 힘
```

## 입력

- `ElasticBody3D(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
  body_force_density=None, traction=None)`: `galerkin.mesh3d.Mesh3D`(P1 사면체) 하나와
  `galerkin.elasticity3d.solve_elasticity_3d`가 받는 자료. 이름·단위·규칙이 같습니다(Pa 스칼라
  또는 영역 표, `(node, component)` → m, N/m³, `{tagged_faces 태그: (3,) Pa 또는 callable}`).
- `RigidSurface3D(nodes, triangles, *, prescribed_displacement=None)`: `nodes` (M, 3) m 위의
  `triangles` (F, 3)로 된 강체 면, 병진 (3,) m만큼 움직입니다. 삼각형마다 **법선이 강체 바깥, 닿는
  탄성체 쪽을 향하게** 감습니다. slave를 마주 보는 삼각형만 씁니다. 평면은 삼각형 둘입니다.
- `ContactPair3D(slave, master)`: `slave`는 `(물체 번호, tagged_faces 태그)`, `master`는 다른
  `(물체 번호, 태그)` 또는 `RigidSurface3D`.
- `linear_solver`: `"direct"`(기본: 자유 강성을 SuperLU로 한 번 분해) 또는 `"amg"`(PyAMG 평활 집적
  V-cycle 한 번과 강체 모드로 전처리한 켤레 기울기, 상대 잔차 1e-12; 선택 의존 `pip install
  "galerkin[amg]"`, 없으면 `AMGUnavailableError`). `"amg"`는 분해가 없지만 능동 승수 하나당 켤레 기울기
  풀이를 한 번 합니다.

## 방법

- 짝은 기준 형상에서 한 번 찾고, 비침투 조건은 평평한 slave 삼각형마다 바깥 법선 방향으로
  선형화합니다(작은 변위, 작은 미끄러짐).
- **mortar segment-to-segment.** slave 삼각형을 마주 보는(master 법선 · slave 법선 < 0) master
  삼각형마다 slave 법선 방향으로 slave 삼각형의 평면에 투영하고, slave 삼각형으로 잘라냅니다(볼록
  다각형). 잘린 다각형마다 master 위치가 slave 평면 좌표의 아핀 함수이므로, 가중 틈
  `g_j = ∫ φ_j g dA`와 결합 행렬을 다각형의 부채꼴 삼각형 위 2차 규칙으로 정확히 적분합니다.
- **표준 P1 승수** `λ_j`(slave 면 노드)가 접촉압 `p_h = Σ λ_j φ_j`를 줍니다. 이산 조건은 `λ_j ≥ 0`,
  `g_j ≥ 0`, `λ_j g_j = 0`. 지지 영역이 master 투영과 만나지 않는 slave 노드는 승수가 없습니다.
- **능동 집합(반평활 Newton)**, 2D와 같습니다. 변형 전 가중 틈이 양수가 아닌 노드에서 시작해
  `A ← {j : λ_j − c g_j > 0}`(`c = E_max / (가장 짧은 slave 삼각형 변)`)을 집합이 되풀이될 때까지
  반복합니다. 반복마다 능동 승수의 작은 조밀 Schur 계를 풀고, 새로 능동이 된 승수마다 강성 풀이가 한
  번 듭니다. 50회를 넘거나 이전 집합이 다시 나오면 `ContactConvergenceError`(contact2d의 클래스, 이력
  포함).
- 끝에서 능동 승수는 양수이고 가중 틈이 0(반올림)이며, 비능동 승수는 정확히 0이고 틈은 음이 아닙니다.
  slave가 덮인 곳에서 두 쪽 mortar 힘은 크기가 같고 방향이 반대입니다.

## 결과

`FrictionlessContact3DResult`는 물체 순서의 튜플을 가집니다.

- `displacement` (N, 3) m;
- 사면체마다 `strain`, `stress` (T, 3, 3), 응력 Pa;
- `applied_force`, `reaction_force`, `contact_force` (N, 3) N. 물체마다 합이 0입니다.

또 짝마다 `ContactSurface3DResult` 하나를 담은 `contact`와 다음을 가집니다.

- `active_set_history`: 반복마다 짝별 능동 slave 노드(초기 집합부터);
- `iterations`, `linear_solver`;
- `complementarity_residual` (N m).

`ContactSurface3DResult`의 필드:

- slave 승수 노드의 `nodes`, `coordinates`;
- `contact_pressure` (Pa);
- `weighted_gap` (m³), `gap` (m, 가중 틈을 `∫ φ_j`로 나눈 값);
- `active`;
- slave 물체가 받는 `contact_force` (3,) N;
- `contact_area` (m², 짝지어진 slave 면 중 `p_h > 0`인 넓이). 짝지어진 조각마다 `p_h`의 0 등고선에서
  자릅니다. 비능동 승수가 정확히 0이므로 능동 꼭짓점이 있는 slave 삼각형 전체에서 `p_h > 0`이고, 그래서
  넓이는 그 삼각형들의 짝지어진 넓이입니다. 참 넓이보다 삼각형 한 겹쯤 큽니다. 원형 접촉이면
  `sqrt(A/π)`가 접촉 반지름입니다.

## 한계

- **접촉만으로 지지되는 물체는 거부합니다.** 물체마다 자기 `prescribed_displacement`만으로 강체 운동
  여섯 가지가 모두 막혀야 합니다. 아니면 그 물체 번호를 적은 ValueError가 납니다. 그런 물체는 지정
  변위로 누르십시오(예: 펀치 윗면).
- **겹치는 master 투영은 거부합니다.** 접히거나 겹친 master 면처럼 여러 master 삼각형의 투영이 한 slave
  삼각형 위에서 겹치면, 2D 규칙(틈이 가장 작은 master)은 3D에서 비볼록 다각형 빼기가 필요합니다. 한 slave
  삼각형 위 잘린 넓이의 합이 그 삼각형보다 크면 ValueError를 냅니다. 넓이 합이 넘지 않는 부분 겹침은
  잡지 못하고 두 번 셉니다. 그래프 모양 master(볼록 펀치, 평면, 맞지 않는 평면·곡면)는 겹치지 않습니다.
- 받지 않는 것: 마찰, 대변형·대미끄러짐(짝을 갱신하지 않음), 자기 접촉, 동역학, P2 요소
  (`QuadraticMesh3D`), 결합·스프링 계면, JAX·PyTorch 값.
- 가중 틈은 승수 노드에서 지키므로 노드 사이 점별 틈은 조금 음수일 수 있습니다. slave 삼각형이 접촉
  영역보다 크면 접촉을 노드 하나나 몇 개로만 나타냅니다.
- `linear_solver="direct"`의 분해 메모리는 3D에서 빨리 늘어납니다: 아래 검증 기계에서 자유 미지수
  45,000개에 약 1.8 GB.
- **최대 접촉압은 천천히 수렴합니다**(post hoc 측정, 등록 기준 아님). 아래 검증의 Hertz 사례 H를 결과 뒤에
  같은 엔진, `linear_solver="amg"`로 더 돌렸을 때 최대 승수 오차는 N = 24에서 6.7 %, N = 30에서 5.8 %,
  N = 36에서 5.0 %, 관측 차수 0.66, 0.71, 0.75였습니다. N = 30, 36의 합력 오차는 0.38 %, 0.25 %, δ 오차는
  0.05 %, 0.04 %입니다. 능동 집합은 12회, 15회 반복에 정착해 등록 수준의 10회보다 많았고, 수렴 점검(정착한
  집합, 음이 아닌 승수, 상보성, 평형)은 모두 만족했습니다. 스레드 하나로 N = 30은 1,169 s·1.4 GB,
  N = 36은 3,937 s·3.1 GB였습니다. 외삽하면 3 %에는 N = 60–72 정도가 필요하고, N = 72에서는 저장하는 Schur
  열만 약 15 GB입니다. 정확도는 합력, 접근량, 접촉압 L2 오차로 판단하고, 최대값 자체가 중요하면 국소 세분하십시오.

## 검증

아래 기준은 모두 엔진 값이 생기기 전에 정했습니다. 수치는 Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1.

**P, 패치 시험(반올림까지 정확; 기준 상대 1e-9).** 균일 단축 압축 `σ_zz = −1 MPa`는 P1이 정확히 담는
일차장이고, 표준 P1 mortar는 slave가 완전히 덮이면 상수 압력을 재현합니다. 정확 장을 바깥 윗면·아랫면에
지정합니다.

| 사례 | 변위 | 응력 | 승수 | 반복 |
|---|---|---|---|---|
| Q1 비일치 상자(5×4×3 / 3×5×2 칸), 한 재료 | 1.2e-15 | 3.0e-15 | 9.3e-15 | 1 |
| Q2 두 재료(E 1 / 3 GPa, ν 0.3 / 0.2), 미끄러짐, slave·master 바꿈 | 1.8e-15 | 1.1e-14 | 1.3e-14 | 1 |
| Q3 Q2를 R_z(30°) R_y(20°) R_x(40°) 회전 | 1.5e-13 | 5.0e-13 | 1.9e-12 | 3 |
| Q4 강체 평면 아래 상자 | 2.2e-15 | 5.6e-15 | 3.5e-14 | 1 |

넷 다 1e-10 아래이기도 합니다. 모든 사례에서 모든 slave 노드가 능동으로 끝납니다.

**H, Hertz 정확해와 메시 수렴.** Hertz 이론은 선형화한 연직 틈 `r²/(2R) − δ`를 가진 반공간입니다. 강체
포물면 아래 평평한 탄성 블록은 정확히 이 틈을 가지므로, 정확해는 Hertz 반공간 장입니다. 그 장을 Hertz
압력의 Boussinesq 퍼텐셜(납작한 회전 타원체의 외부 퍼텐셜)로 닫힌 꼴로 썼고, 엔진 값 전에 Boussinesq
점하중 해의 수치 적분(δ의 1.9e-14)과 축 위 Huber 닫힌 꼴(p0의 6e-16)로 확인했습니다. 바깥 면에 지정하므로
유한 블록의 절단 오차가 없습니다.

사례: E 1 GPa, ν 0.3, R 50 mm, a 1 mm, 그래서 p0 = 2aE*/(πR), P = 2πa²p0/3, δ = a²/R. 블록은 1/4 모형
[0, 1.6a]² × [−1.6a, 0](x = 0, y = 0 대칭), Kuhn 칸 N³, N = 6, 9, 12, 18, 24(h = a/3.75 … a/15). 강체 포물면은
간격 0.97 h/8의 삼각형 격자(블록 격자와 어긋남)이고, 보간 틈 오차는 N = 24에서 1.6e-5 δ 이내입니다.

접촉 원 근처에서 정확해는 `u ~ ρ^{3/2}`, `p ~ ρ^{1/2}`처럼 움직입니다. 그래서 이론 차수는 변위 H1 오차 1,
접촉압 L2 오차 1, 변위 L2 오차 1.5(H1 차수 + 1/2; 변분 부등식에서는 쌍대 논증이 2를 주지 않음)입니다.
마지막 두 쌍에 등록한 최소값은 0.85, 0.85, 1.35입니다.

| N | H1 오차 | L2 오차 (m) | 접촉압 L2 오차 | p_max 오차 | 합력 오차 | δ 오차 | 반복 |
|---|---|---|---|---|---|---|---|
| 6 | 1.10e-7 | 8.47e-12 | 2.48e3 | 34.6 % | 7.9 % | 1.5 % | 4 |
| 9 | 7.59e-8 | 4.38e-12 | 1.85e3 | 17.6 % | 3.5 % | 0.57 % | 6 |
| 12 | 5.76e-8 | 2.72e-12 | 1.28e3 | 10.6 % | 2.1 % | 0.33 % | 6 |
| 18 | 3.89e-8 | 1.31e-12 | 8.95e2 | 8.2 % | 0.91 % | 0.14 % | 9 |
| 24 | 2.93e-8 | 7.86e-13 | 6.16e2 | 6.7 % | 0.57 % | 0.08 % | 10 |

관측 차수(연속한 쌍):

- H1: 0.905, 0.961, 0.967, 0.986;
- L2: 1.623, 1.659, 1.808, 1.767;
- 접촉압 L2: 0.718, 1.301, 0.872, 1.303.

마지막 두 쌍 모두 등록 최소값을 넘습니다. 접촉압 차수가 번갈아 흔들리는 것은 세분 비율이 1.5와 1.33으로
번갈아서입니다. 접촉 반지름 `sqrt(4A/π)`은 모든 수준에서 a와 0.35 h 이내입니다(등록 2 h). N = 24에서
합력(0.57 %, 등록 2 %)과 접근량 δ(0.08 %, 등록 1 %)는 기준을 만족하지만, **최대 압력은 6.7 %로 등록
3 %를 넘습니다(registered, not met)**. 최대 승수는 위에서 천천히 수렴합니다(34.6 %, 17.6 %, 10.6 %, 8.2 %,
6.7 %). 결과 뒤에 고치려 하지 않았습니다.

**S, scikit-fem, 같은 메시·같은 이산화(맹검).** 저장값 생성기는 엔진이 생기기 전에 다른 작성자가 글로 된
사례 정의만 보고 썼습니다. scikit-fem 12.0.2의 P1 사면체 강성(PyPI 휠, BSD-3-Clause), 자기 3D mortar
투영·자르기·적분, 글로 된 능동 집합 규칙을 씁니다. 이 엔진과의 차이:

| 사례 | 변위 | 승수 | 합력 | 능동 집합 |
|---|---|---|---|---|
| Q2 두 재료 패치 | 2.1e-14 | 3.0e-13 | 2.7e-15 | 같음 |
| H6 Hertz 1/4 블록 | 1.8e-15 | 3.6e-14 | 4.6e-15 | 같음 |
| H9 Hertz 1/4 블록 | 4.9e-15 | 1.7e-13 | 1.8e-14 | 같음 |
| L 곡면 탄성 master(포물면 바닥 0.1 ((x−½)² + (y−½)²)) | 2.3e-15 | 8.6e-15 | 4.9e-16 | 같음 |

기준은 각각 1e-8과 같은 능동 집합이었습니다. 사례 L의 곡률은 엔진 값 전에 0.5에서 0.1 /m로 바꿨습니다.
0.5에서는 slave 노드 하나만 닿았기 때문입니다. 시험 `test_crosscheck_skfem_contact3d.py`가 Q2, H6, L을 저장
기록 `reference_values/scikit-fem/contact3d_mortar.json`과 대조합니다.

S의 한계: 방법과 능동 집합 규칙은 두 쪽이 같은 글로 된 수식입니다. 독립성은 작성자, 코드, scikit-fem의 강성,
따로 쓴 자르기에서 옵니다.

**A, 반복 풀이 경로.** N = 12에서 `linear_solver="amg"`는 직접 풀이와 변위 4.3e-13, 승수 1.5e-11 안에서
같고 능동 집합도 같습니다(기준 1e-7).

**C, 위 모든 실행에서.**

- 능동 집합이 50회 안(최대 10회)에 진동 없이 정해졌습니다.
- 승수는 음이 아니고 비능동 승수는 정확히 0이었습니다.
- 가장 작은 노드 틈은 가장 큰 변위의 −4.0e-14 이상, `|λ g|`는 `max λ · max |u|`의 3.7e-14 이하였습니다
  (직접 경로에서는 반올림 수준, 가장 큰 값은 AMG 경로).
- 물체마다 힘이 8.7e-14 안에서, 탄성 짝의 두 mortar 쪽은 3.7e-16 안에서 맞았습니다.

`tests/galerkin/test_contact3d.py`는 패치 시험 Q1–Q4, 강체 구면 덮개 아래 부분 접촉(상보성, 평형, 누름에 따라
커지는 접촉 면적), AMG 경로 대 직접 경로, 거부 사례, 수렴 오류를 돌립니다.
