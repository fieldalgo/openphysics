# 정상 2D 경계 열유속과 대류

[English original](../../../../../packages/galerkin/thermal_flux_robin.md)

`galerkin.thermal.solve_steady_heat`를 명시적으로 import합니다. 균질·등방성·상수
열전도율 P1 삼각형 모델은 SI 좌표와 면외 단위 깊이에서
`-div(k grad T)=Q`를 풉니다. 독립 정답은 `refsol.thermal_boundary`에 있습니다.

## API와 단위

```python
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

mesh = rectangle_mesh(0.1, 0.02, 20, 4)
prescribed_node_temperatures = {int(n): 350.0 for n in mesh.boundary["left"]}
result = solve_steady_heat(
    mesh, thermal_conductivity=2.5, prescribed_temperature=prescribed_node_temperatures,
    heat_source_density=5.0,
    inward_heat_flux={"right": -0.7},
    convection={"right": (10.0, 300.0)},
)
```

선택 키워드 두 개의 기본값은 `None`입니다. 처방 열유속은 **내향**으로 줍니다(양수가 몸체로
들어감, galerkin 단계의 부호 규약). solver가 이를 한 번 정확히 부호를 바꿔 아래 식의 외향
g_out = 0.0 - q_in으로 씁니다(콜백 결과도 같음). 선택하지 않은 자연 경계는 단열입니다.
위 오른쪽 경계에는 두 조건이 의도적으로 더해집니다.

`q.n = g_out + h*(T-T_amb)`, `q=-k grad T`, `g_out = -q_in`.

| 입력 | 계약 |
| --- | --- |
| inward_heat_flux | 외부 경계 edge tag→q_in 매핑, W/m². 양수는 열을 주입 |
| convection | tag→(h, T_amb) 쌍 매핑, h는 W/(m² K), 주변 온도는 K |
| 경계 상수 | 유한한 실수 스칼라. bool/complex 제외, h>=0 |
| 경계 콜백 | `(points_m, outward_normals)->values`. 두 인자는 `(Q,2)`, 반환은 정확히 `(Q,)`인 유한 실수. 스칼라·열·벡터 broadcasting 없음 |

세 경계량 모두 콜백일 수 있습니다. 외향 법선은 단위 길이이며 실제 인접 삼각형으로
계산하므로 tag 방향과 무관합니다. 구멍에서는 구멍 안을 향합니다. 콜백 배치는 절점이
아닌 구적점입니다. 콜백은 mesh를 변경하지 않아야 하며 결정적 동작을 권장합니다.
음수 q_in(양수 g_out)은 열을 제거합니다. T<T_amb에서 음수 대류는 주변으로부터의 가열입니다.
h=0은 허용하지만 절대온도를 고정하지 않으며, 이때도 주변 온도를 검증합니다.
h<0 또는 유한하지 않은 데이터는 거부합니다.

Dirichlet와 주변 온도에는 기존 저수준의 유한 실수 수학적 Kelvin 정책을 동일하게
적용합니다. 변환·clamping이나 주변 온도만의 양수 제약은 없습니다. 음수 절대 K는
물리적 유효성 주장 범위 밖입니다. 별도 문서 입력·열탄성 인터페이스는 더 엄격한
물리적 범위를 요구할 수 있습니다.

## 경계 검증과 유일성

선택한 `mesh.boundary_edges` tag는 존재하며 비어 있지 않아야 합니다. 선택한 정수
절점 쌍은 인접 삼각형이 정확히 하나인 실제 edge여야 합니다. 없는·빈 tag, 잘못된
shape/type/index, 길이 0, 고립·내부·비다양체 edge는 거부합니다. 정규화한 절점 쌍
식별자로 방향 반전을 포함한 중복을 같은 종류의 조건에서 tag 내부·사이에 걸쳐 거부합니다.
이 거부들은 `(convection tag 'seam')`처럼 선택한 tag를 밝히고, 중복이면 그 edge를 이미
가진 tag도 밝힙니다. 축대칭에서 대칭축 위의 0이 아닌 flux나 열전달 계수를 거부할 때도
tag를 밝힙니다.
flux 한 개와 convection 한 개는 같은 edge에 더할 수 있습니다. 두 끝점이 모두
Dirichlet인 edge의 자연 조건 선언은 값이 0이어도 거부합니다. 혼합 경계 모서리에서
끝점 하나만 고정하는 것은 허용하며 해당 shape-function 하중을 버리거나 재정규화하지 않습니다.

연결 성분마다 Dirichlet 데이터 또는 양의 이산 적분 Robin 지지가 필요합니다. h=0은
고정 조건이 아닙니다. 순수 Neumann 호환성, 즉 열원과 처방 외향 열률의 일치만으로
상수 nullspace가 없어지지 않습니다. 호환·비호환 여부와 관계없이 고정되지 않은 성분은
거부합니다. 숨겨진 pin·gauge·의사역행렬·단위 의존 h cutoff는 없습니다. 샘플에서 양수인
h는 이산 증거일 뿐 샘플 사이의 콜백 동작을 보장하지 않습니다. 매우 작은 h는 악조건일 수
있습니다. 절점 Dirichlet는 이산계를 고정하지만, 고립된 점 구속만으로 연속체의 양의
경계 측도 조건을 충족한다고 주장하지 않습니다.

`Mesh`는 생성 시 연결 인덱스를 정수로 변환합니다. solver는 호출 시 실제 배열을
검증하며 이미 잘린 인덱스의 출처를 판별하지 않습니다. 기하에는
[기존 가이드](thermal_steady2d.md)의 적합·비중첩 요구가 유지됩니다.

## 약형의 부호, 결과와 열수지

P1 스칼라 shape function에 대해 다음과 같습니다.

```text
K_ij = integral_Omega k grad(N_i).grad(N_j) dA
H_ij = integral_Gamma h N_i N_j ds
fQ_i = integral_Omega Q N_i dA
G_i  = integral_Gamma g_out N_i ds
B_i  = integral_Gamma h T_amb N_i ds
A = K+H; system_rhs = fQ+B-G
r = A*T-system_rhs
reaction = r at fixed nodes, zero at free nodes
C = H*T-B
sum(fQ+reaction) = sum(G+C)   (also separately on every component)
```

| 결과 필드(`PlanarSteadyHeatResult`) | shape | 의미/단위 |
| --- | --- | --- |
| temperature | `(N,)` | 절점 T, K |
| heat_flux | `(M,2)` | 요소별 -k grad T, W/m² |
| generated_heat_rate_per_depth | `(N,)` | 기존 체적원 fQ, W/m |
| reaction_heat_rate_per_depth | `(N,)` | 고정 절점의 열 주입, W/m |
| residual_heat_rate_per_depth | `(N,)` | r의 모든 행, W/m |
| outward_prescribed_heat_rate_per_depth | `(N,)` | G, W/m |
| ambient_convective_heat_rate_per_depth | `(N,)` | B, W/m |
| outward_convective_heat_rate_per_depth | `(N,)` | C, W/m |
| applied_heat_rate_per_depth | `(N,)` | fQ+B-G, W/m |

thermostat의 외향 열률은 **-reaction**이며, 전체 외향 열률은 G+C-reaction입니다.
절점 적분량은 W가 아닌 깊이당 W/m입니다. W를 얻으려면 API 밖에서 실제 깊이(m)를
명시적으로 곱합니다(`_per_depth` 이름이 이를 말하고 `.units`는 W/m를 줍니다). 생성 열률을
경계·system 하중의 합으로 바꾸지 않습니다. `PlanarSteadyHeatResult`를 기존처럼 다섯 위치
인자로 만들 수 있습니다. 추가 네 필드는
기본값 `None`이며 실제 solver 결과에는 아홉 배열이 모두 채워집니다.

4점 선 Gauss가 consistent 경계 행렬과 h*T_amb의 곱을 적분합니다. 길이 ell에서
상수 h이면 `H=h*ell/6*[[2,1],[1,2]]`입니다. 행렬을 lump하지 않으며 주변 하중을
별도 평균의 곱으로 적분하지 않습니다. 불연속·고진동 콜백은 별도의 구적·해상도 연구가
필요합니다. 체적 콜백은 기존 6x6 Duffy 규칙을 유지합니다.

수치 안정성을 위해 성분별 T=offset+increment를 사용합니다. K는 상수를 소거하지만
H는 그렇지 않으므로 이동된 주변 하중은 **h*(T_amb-offset)**을 적분합니다.
큰 절대 Kelvin offset을 복원하기 전에 대류·잔차·flux를 평가합니다. Dirichlet와 주변
온도를 함께 이동하면 flux가 보존되지만 고정된 주변 온도에서 T만 이동하는 것은 null
mode가 아닙니다. 보고된 절대 RHS·ambient 필드에는 내부 이동계보다 큰 상쇄오차가
있을 수 있습니다.

자유 잔차의 무한대 norm은
`max(norm(abs(A)@abs(increment)+abs(shifted_rhs), inf), tiny)`의 1e-10 이하여야 합니다.
성분별 열 불균형은 체적·반력·처방·대류 열률의 절댓값 합(또는 tiny)의 1e-10에, 그 성분 절점 잔차 규모
`abs(K+H)*abs(increment)+abs(shifted_rhs)` 합의 4 eps(합 자체의 반올림 바닥, [정상 2D 열](thermal_steady2d.md))를 더한 값 이하여야
합니다. 유한하지 않은 조립·해 또는 품질 실패는 `ValueError`입니다. 이 검사는 FEM
이산화 오차를 추정하지 않습니다. 요소 gradient는 H(div) flux 복원이 아니므로 점별
경계 gradient가 약형 Robin trace와 정확히 같을 필요는 없습니다.

정상 변분 함수는
`0.5 integral k|grad T|² + 0.5 integral h(T-T_amb)² - integral QT + integral g_out T`입니다.
단위는 W K/m이며 저장된 열에너지가 아닙니다. work 항등식에는 처방 절점에서 0인
허용 시험 함수를 사용합니다.

## 독립 검증과 재현

기존 의존성과 패키지가 설치된 환경에서 저장소 루트로부터 실행합니다.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/galerkin/thermal_flux_robin.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -c pyproject.toml -q -s \
 tests/galerkin/test_thermal_boundary.py \
 tests/galerkin/test_thermal_boundary_convergence.py \
 tests/refsol/test_thermal_boundary_reference.py
```

예제는 상수 Q slab을 독립 다항식 `T=a+b*x-Q*x²/(2*k)`와 직접 비교합니다.
끝점 외향 flux는 k*b와 Q*L-k*b입니다. 정답은 왼쪽 Dirichlet/오른쪽 flux 또는 Robin,
양끝 Robin(한쪽 h=0 포함)을 다루며 FEM engine·assembly·solver를 import하지 않습니다.
직접 미분과 끝점 방정식으로 열원·경계 부호를 독립 확인합니다.

고정 gate는 기존 Dirichlet 시험을 모두 유지하며 다음을 추가합니다.

- 선형 patch의 온도·flux·측면 열률과 정규화 잔차·열수지 <=1e-10.
  양의 온도에서 냉각·주변 가열을 확인합니다.
- 상수 Q slab(flux/mixed/Robin-only)과 sine MMS(all-Robin/mixed),
  n8/16/32/64에서 마지막 두 구간 온도 L2 차수 >=1.8, flux 차수 >=0.9.
  독립 내부 8/10점 Duffy·경계 8/10점 norm 적분 차이는 측정 오차의 1% 미만입니다.
  0이 아닌 이차해 경계 flux trace는 수렴하고 최종 상대오차 <=2%여야 합니다.
  적분 대류는 이미 반올림 수준으로 정확할 수 있으므로 수치 잡음의 차수를 매기지 않고
  별도로 1e-10에서 검사합니다.
- sine MMS는 T=300+sin(pi*x)sin(pi*y)를 직접 미분합니다. 측면 법선 정답은
  명시적 사각형 기하이며 주변 온도는 T-(q.n-g)/h입니다. 기대값 구성에 생산 normal
  helper를 사용하지 않습니다.
- SI 길이 s=1e-3/1/1e3, 계수 c=.1/1/10: k'=c*k, Q'=c*Q/s²,
  g'=c*g/s, h'=c*h/s. T는 같고 flux는 c/s, 단위 깊이 열률은 c배이며
  정규화 일치 <=1e-9입니다. Kelvin 공동 offset 1e8과 h0 불변성도 검사합니다.
- 독립 consistent affine 선 모멘트와 실제 runtime mutation: 처방 부호 오류, 음의 H,
  주변 항·offset 보정 누락, lumped mass, 곱의 분리 평균, 법선 반전이 실패해야 합니다.
- 잘못된 값·shape·위상·겹침, 구멍, 분리 성분, 순수 Neumann 호환성과 유일성 구분을
  검사합니다. gate를 낮추려는 의도는 없습니다.

같은 `inward_heat_flux`/`convection` 입력·부호·변 검증을 시간에 무관하게 한 번 표본화하는
형태로 [`solve_transient_heat`](transient_heat.md)에서도 쓸 수 있습니다. 그 H, G, B는
M/dt+K+H와 단계별 열수지에 들어갑니다. 복사, 가변·이방성 k, 온도 의존 h, 3D, 새 연성
workflow, simcase/Studio 또는 export 연결은 추가하지 않습니다. 기존 NumPy/SciPy만 사용하며 새 runtime 의존성이나
외부 solver 소스는 없습니다. 문서·예제는 배포본에 포함되지 않습니다.

## 거친 망에서의 강한 대류

거친 망에서 표면 온도가 갑자기 바뀌는 모서리 근처에서는 대류면이나 복사면을 지나는 열이 더 큰 오차입니다. 잰 모든
엔진에서 h dx/k = 1일 때 +8.6 %, 50일 때 +100 %를 넘었고, 범위를 벗어난 온도가 있든 없든 그렇습니다.

**잰 것.** 한 변 0.1 m, k = 1 W/(m K), 한 변에 셀 4개인 정사각형(정육면체)입니다. x0은 400 K로 고정하고 위쪽(y1)은
h = c k / dx로 300 K에 대류합니다. 다른 면은 단열이고 열원은 없습니다. 열은 각 엔진이 보고한 대류 열이고, 정확한 급수
해와 견줍니다(3D 상자는 2D 해를 가집니다). 축대칭 행은 같은 엔진의 셀 64개 해와 견줍니다.

| 엔진 | 주변보다 낮은 정도(K), c = 1 / 5 / 50 | 열 오차, c = 1 / 5 / 50 |
|---|---|---|
| 2D P1 정상(과도는 끝에서) | 0 / 0 / 22.3 | +8.6 % / +39.8 % / +339 % |
| 2D P2 정상 | 0 / 0 / 0 | +1.6 % / +11.1 % / +124 % |
| 2D P1 축대칭 | 0 / 0.18 / 22.9 | +9.3 % / +44.4 % / +320 % |
| 2D P2 축대칭 | 0 / 0 / 0 | +1.8 % / +12.9 % / +132 % |
| 3D P1 정상(과도는 끝에서) | 0 / 0.91 / 36.2 | +8.6 % / +39.6 % / +336 % |
| 3D P2 정상 | 0 / 0 / 0 | +1.5 % / +10.9 % / +122 % |
| 3D 8절점 육면체 | 0 / 1.75 / 23.4 | +6.0 % / +34.0 % / +332 % |
| 3D 27절점 육면체 | 0 / 0 / 9.7 | +0.8 % / +7.9 % / +118 % |
| 2D·3D P1 복사(고정 2400 K, 주변 2300 K, c = 4 eps sigma T^3 dx/k) | 0 / 0 / 22.7(2D); 0 / 0.15 / 36.8(3D) | 재지 않음 |

결함은 둘입니다. 일관된 면 질량 h A/12 (1 + delta_ij)가 h dx/k가 클 때 전도보다 커져서, 고정 모서리 옆 면 절점이
주변 온도를 넘어갑니다. 이 과도는 c에만 달려 있고 c = 3(3D), 5(2D) 근처에서 끝납니다. 더 큰 결함은 열입니다. 고정
모서리 옆 두께 k/h의 경계층을 망이 풀지 못하고, 세분해도 오차가 느리게 줄어듭니다(h L/k = 4, 20, 200에서 관측 차수
1.69, 1.55, 1.28). 덩이 면 질량은 과도를 없애지만 열 오차를 두 배로 키우므로 쓰지 않습니다.

**권고.** 표면 온도가 갑자기 바뀌는 모서리(고정한 면, 대류면의 끝) 근처에서는 면을 따라 h dx/k를 1 안팎이나 그
아래로 하십시오. 그보다 크면 범위를 벗어난 온도가 없어도 그 면을 지나는 열이 몇 배 틀릴 수 있습니다. P2와 27절점
요소에서는 모든 온도가 범위 안에 있어도 그 면을 지나는 열이 두 배 이상 틀릴 수 있습니다.

**경고.** `solve_steady_heat`(P1·P2, 직교·축대칭), `solve_transient_heat`, `solve_steady_heat_3d`(P1·P2),
`solve_transient_heat_3d`, `solve_steady_heat_hex_3d`는 풀이 뒤에 해를 읽어 `galerkin.TemperatureBoundWarning`을
냅니다. 어떤 수도 바뀌지 않습니다. 문구는 먼저 이 풀이에서 일어난 일을, 다음에 원인과 권고를 말하고, 위의 발견으로 끝납니다.

- **범위(kind "bounds").** 고정 온도와 주변 온도가 상수이고 전도율이 상수이거나 영역별일 때, 풀이한 온도를 저장한 모든
  시각에서 고정·주변·(과도) 시작 온도에 대해, 성립하는 쪽에서 판정합니다. 열원과 들어오는 열유속이 없으면 양쪽, 열이 더해지기만
  하면 아래쪽(주어진 가장 낮은 온도보다 낮은 온도 없음), 빠지기만 하면 위쪽입니다. tau = max(1e-6 (hi - lo), 1e-9 max(|lo|, |hi|))를
  넘는 벗어남은 기록에 남기고, 경고는 범위의 1e-4를 넘는 것에만 냅니다. 범위는 주어진 범위(hi - lo)이거나, 풀이한 범위가 더 크면 그것입니다(온도가 하나만 주어지면 제 범위가 없음). 이 값은 사용자 검토 뒤에 정했습니다. 이 검사는 극단 온도만 판정하고 전체 열은
  판정하지 않습니다. 열이 더해지기도 하고 빠지기도 하면 범위가 없습니다. 그때는 대류나 복사 원인이 해당하는 곳에서 넘칠 수
  있다고 기록에만 적고 경고하지 않습니다. double의 끝에 있는 입력(온도나 칸 수가 가장 큰 double의 제곱근을 넘음)은 판정하지 않습니다.
- **원인**은 3D 위상 변화 풀이의 범위 경고와 같은 말로 적습니다. `"obtuse"`(요소 꼭짓점의 P1 강성에 양의 비대각
  성분), `"convection"`(h dx/k > 1, dx는 면의 가장 긴 변), `"radiation"`(면의 최고 온도에서 4 eps sigma T^3 dx/k > 1),
  `"consistent mass"`(여기의 과도 풀이는 모두 일관된 질량 행렬을 씁니다).
- **열(kind "heat").** P1 면(2D, 축대칭, 3D)에서 표면 온도의 휨
  E = sum h |A| d J / 12 / sum h integral |T - T_a| dA(J는 법선이 30도 안인 이웃 경계 요소로 넘어가는 표면 기울기의
  가장 큰 뜀)가 0.0243(어떤 검증 사례보다 먼저 보정 실행 61개로 정함)을 넘으면 세분을 시작할 면 요소를 적어
  경고합니다. 검증용으로 남긴 사례 26개에서 열 오차 5 % 넘는 17개 모두, 1 % 아래 3개 중 0개, 그 사이 6개 중 4개에서
  경고했습니다. 이 사례들의 기준 열량은 같은 엔진의 2N·4N 풀이를 Richardson 외삽한 값이고 독립된 해가 아닙니다. 면 절점의 평균
  |T - T_a|가 tau 안인 면은 판정할 열이 없으므로 E를 None과 이유로 기록합니다. 과도는 마지막 시각에서만 판정하므로,
  초기에 열이 틀렸다가 주변 온도 가까이에서 끝나는 물체는 열 경고를 내지 않습니다.
- **기록.** 결과의 `temperature_bounds`(galerkin 결과에 있음; simcase의 `summary.json`에는 없음)에는 범위, 극값과 그 위치, 원인, 넘친 양, 경고가 있든 없든 대류(복사) 태그마다
  가장 큰 h dx/k와 그 문장, 대류 태그마다 E가 들어 있습니다. obtuse 원인은 범위 경고를 낼 때만 계산합니다
  (`obtuse_checked`). `obtuse_checked`가 False이면 빈 원인 목록이 둔각이 없다는 뜻은 아닙니다.
  그 문장은 칸 수가 1 안팎이나 그 아래이면 그렇다고 말하고, 1을 넘을 때만 경고합니다.
- **배포한 내용에서.** 대류가 있는 `examples/` 문서와 스크립트에 돌리면 열 경고는 NAFEMS T4 벤치마크의 거친 두 단계에서만
  2개(세분할 때 5.7 %와 2.3 % 바뀜) 나왔고 거짓 경보는 없었습니다. 표본이 작습니다.
- **simcase 문서에서** 이 경고는 `W-HEAT-BOUNDS`이며, simcase 자신의 검사가 같은 발견을 경고한 곳(그 태그의
  `W-CONVECTION-CORNER`, 과도 문서의 `W-TRANSIENT-OVERSHOOT`)에서는 뺍니다. 저장한 사례에서 둘이 갈린 곳에서는, 판정한
  보류 사례 4개 모두 열 경고가 맞았고 모서리 검사는 하나도 맞지 않았으므로, 조용한 모서리 검사가 이 경고를 대신하지 않습니다.
  `W-TRANSIENT-OVERSHOOT`는 실행 폭의 1 %를 넘을 때, 이 경고는 1e-4를 넘을 때 말합니다. 그보다 작게 벗어난 과도 문서에서는
  의도대로 `W-HEAT-BOUNDS`만 나옵니다(과도에서 1 %보다 훨씬 작은 벗어남도 초기 단계에서 절점 오차 5에서 6 %와 함께 옵니다).

**한계.** 움직임, 자연 대류, 둘러싼 복사, 열 접촉, 전도율 모델, 콜백, JAX/PyTorch 값에서는 검사하지 않습니다
(`applied` False와 이유). E는 P2와 육면체 면에서 정의하지 않습니다. P2의 범위 검사는 꼭짓점 온도를 읽습니다.
