# 2D 부력 유동: 정상 층류 자연 대류(Boussinesq)

[English](../../../../../packages/galerkin/buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.buoyant_flow.solve_buoyant_flow`는 정상 자연 대류를 풉니다: 온도가 무게를 바꾸어 움직이는 유체와 고체 영역의
열전도를 함께 풉니다. 유동과 온도를 함께 풀므로(양방향 연성), 유동이 주어지는
[`galerkin.conjugate_heat`](conjugate_heat.md)와 다릅니다.

깊이 1 m당, 미터 단위의 맞물린 삼각형 메시 하나에서:

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0    (유체 영역)
    rho_c u . grad T - div(k grad T) = Q                                                       (모든 영역)

고체 안과 유체–고체 경계면에서 u = 0(미끄럼 없음)이고 T는 경계면을 가로질러 연속입니다. rho, mu, 열팽창 계수 beta는
유체 영역마다 상수, k와 rho_c는 영역마다 상수입니다. Boussinesq 모형입니다: 밀도는 부력 항에서만 바뀌고, p는 동압입니다
(T_ref에서의 정수압 rho g . x는 들어 있지 않습니다).

```python
import numpy as np
from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(0.044, 0.04, 22, 20)                # 공기 40 mm와 그 오른쪽의 벽 4 mm
row, column = np.divmod(np.arange(22 * 20), 22)
a = row * 23 + column                                     # 칸의 꼭짓점: 아래 a, b, 위 d, c
b, c, d = a + 1, a + 24, a + 23
out = (row < 10) == (column < 10)                         # 공기의 네 모서리에서 나가는 대각선
triangles = np.vstack([np.where(out, [a, b, c], [a, b, d]).T, np.where(out, [a, c, d], [b, c, d]).T])
wall = grid.nodes[triangles].mean(axis=1)[:, 0] > 0.04
mesh = Mesh(grid.nodes, triangles, grid.boundary, grid.boundary_edges, wall.astype(int), ("air", "wall"))

result = solve_buoyant_flow(
    mesh, fluid_regions="air",
    mass_density=1.2, dynamic_viscosity=1.8e-5, volumetric_expansion_coefficient=1 / 300,
    thermal_conductivity={"air": 0.026, "wall": 1.0}, volumetric_heat_capacity={"air": 1200.0, "wall": 2e6},
    reference_temperature=300.0, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "bottom": (0, 0), "top": (0, 0)},     # 벽에서는 공기가 저절로 멈춤
    prescribed_temperature={"left": 310.0, "right": 290.0})
result.velocity            # (n_f + e_f, 2) m/s, 유체 부분 메시의 P2 자유도에서
result.temperature         # (N + E,) K, 메시의 P2 자유도에서
result.heat                # 수렴한 속도로 푼 galerkin.conjugate_heat 결과(태그마다 열률)
result.relative_energy_balance, result.continuation, result.warnings
```

## 이산화와 풀이

- **공간.** 유체 영역의 부분 메시([`region_submesh`](conjugate_heat.md), 경계면 태그 `"interface"`)에서 속도 P2와 압력
  P1(Taylor–Hood), 메시 전체에서 온도 P2. 열 항, SUPG 안정화(`stabilization="supg"`, 기본, 또는 `"none"`), 경계 조건은
  `element_order=2`인 `galerkin.conjugate_heat`의 것이고, 유동 항은 `galerkin.navier_stokes`의 것입니다.
- **Newton.** (u, p, T)를 한 계로 전체 야코비안의 Newton 방법으로 풉니다: 대류, 부력의 T 의존, 열 이류의 u 의존을
  모두 넣습니다. SUPG 매개변수 tau만 현재 반복값에서 계산하고 미분하지 않으므로 `stabilization="none"`이면 야코비안이
  정확합니다(2차 수렴, 검사 B8a). 정규화 잔차 1e-10에서 수렴으로 봅니다.
- **이어 풀기.** 전체 중력에서 Newton이 수렴하지 않으면 중력을 g/2^(n−1), …, g/2, g로 올리며 앞 걸음의 해에서
  시작합니다(`continuation_steps=n`, 기본 8; 걸음마다 `newton_iterations`, 기본 30; 10번 반복 뒤 잔차가 1000배 줄지 않은 걸음은
  일찍 멈춤). `initial=`은 앞선 결과(예: 더 낮은 Rayleigh 수)에서 시작합니다. `result.continuation`은 시도한 걸음마다
  (중력의 비율, 반복 수, 잔차, 수렴 여부)를, `result.continuation_requested`는 요청한 한도를 남깁니다.
- **실패.** 어떤 경로도 전체 중력에서 수렴하지 않으면 `BuoyantFlowConvergenceError`를 냅니다: 메시지와 `fraction`,
  `residual`, `path`가 중력을 어디까지 올렸는지 말합니다. 결과는 돌려주지 않습니다.
- **서로 떨어진 유체 부분.** 유체 부분 메시가 변을 공유하지 않는 여러 부분으로 나뉠 수 있습니다(유리판을 사이에 둔 두
  공기층). 부분마다 하나의 Newton 계 안에 자기 유동 블록을 두고, 온도는 메시 전체에서 하나의 장입니다.
  `result.fluid_parts`는 부분을 첫 유체 삼각형의 순서로 나열하며, 각 부분에 `regions`, `nodes`(`fluid_mesh`의 절점
  번호), `enclosed`가 있습니다. `velocity`와 `pressure`는 그대로 `fluid_mesh` 전체의 배열입니다. 부분마다 운동량 행과
  연속 행을 자기 척도로 판정하므로 느린 부분이 빠른 부분 뒤에 숨지 않습니다. 연속법이 실패하면 오류가 잔차가 가장 큰
  부분도 알려 줍니다. Rayleigh 추정, Peclet 수, 경고는 여전히 유체 영역마다입니다. 꼭짓점 하나만 공유하는 부분은
  거부하고, 오류가 그 점을 알려 줍니다: 변으로 잇거나 사이에 고체를 두십시오.
- **압력.** 경계 전체에 속도를 지정한 부분(`enclosed`)에서는 압력이 상수만큼 정해지지 않습니다. 풀이 중에 그 부분의
  압력 절점 하나를 고정하고, 결과를 그 부분에서 평균 0으로 옮깁니다(평균값 구속과 같은 해이며 분해가 훨씬 성깁니다).
  그래서 압력의 0은 닫힌 부분마다 따로 정해집니다. 닫힌 두 공기층의 압력은 서로 비교할 수 없고, 한 공기층 안의
  차이만 뜻이 있습니다. 열린 경계(견인력이나 아무 조건도 없는 변)가 있는 부분은 경계가 압력을 정하므로 옮기지 않습니다.
  한 번의 풀이에 두 종류가 섞여도 됩니다.
- **결과.** `heat`는 수렴한 속도로 부른 `galerkin.conjugate_heat.solve_conjugate_heat`이므로 열률과 항등식이 그 문서와
  같습니다. `temperature`는 그 온도이며 연성 해의 온도와 Newton 허용오차 안에서 같습니다(`temperature_agreement`).
  `relative_energy_balance`는 |들어온 열 − 나간 엔탈피|를 가장 큰 항으로 나눈 값입니다. Taylor–Hood 속도는 이산적으로만
  발산이 없으므로 열린 영역에서는 0이 아니며, 옆면 가열 공동의 점대칭이 없는 닫힌 영역에서도 0이 아닙니다(균일하지 않은 벽 온도에서 1.6e-4; P4 참고). `rayleigh_number`는 유체 영역마다 추정값 g beta dT L^3 / (nu alpha)입니다
  (dT는 그 영역의 온도 범위, L은 g 방향의 크기).
- **경고**(`result.warnings`의 문자열): 유체에서 beta · max|T − T_ref|가 0.1을 넘으면 비-Boussinesq, Rayleigh 추정값이
  1e8을 넘으면 난류 가능성.

세 꼭짓점이 모두 속도 지정 변 위에 있는 유체 삼각형(모서리)은 galerkin.stokes처럼 거부합니다: 나누어 주세요.
`body_force_density`는 부력 말고 다른 힘을 더합니다(상수 또는 콜백).

## 검증

`tests/galerkin/test_buoyant_flow.py`와 `tests/galerkin/test_crosscheck_skfem_buoyant_flow.py`가 구현 전(2026-12-22, 같은
날 수정안 하나)에 등록한 검사를 담습니다. 따로 적지 않으면 무차원입니다: L = 1, k = rho_c = rho = 1, mu = Pr = 0.71,
beta = 1e-3, |g| = Ra Pr / beta, T_ref = 1/2, 유체의 모서리 삼각형을 무게중심에서 나눈 `rectangle_mesh`. Linux,
2026-12-22 측정.

공동 기준값(원문은 보지 못했고 2차 출처 "Spectral element simulations of buoyancy-driven flow", arXiv
physics/0305049에서 인용): Hortmann, Perić, Scheuerer(1990), Int. J. Numer. Methods Fluids 11, 189–207, Ra 1e4, 1e5,
1e6에서 평균 Nu 2.245, 4.522, 8.825; de Vahl Davis(1983), Int. J. Numer. Methods Fluids 3, 249–264, Ra 1e3에서 1.118.
Ra 1e6에서 Le Quéré(1991), Comput. Fluids 20(1), 29–41, 8.8252(2차 출처에서 인용; 보고만 하고 판정하지 않음).

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| B1 | 단위 정사각형의 제조해 (u, p, T), 유체만과 고체층 y < 0.25(k 5, rho_c 0) 포함, h = 1/8, 1/16, 1/32, none과 SUPG | 마지막 쌍의 L2 차수: u, T ≥ 2.8; p ≥ 1.8; u와 T의 H1 ≥ 1.8 | u 2.99(고체층 3.02), T 3.00, p 2.02(2.05), H1 1.99, 두 안정화 모두 |
| B2 | 완전 발달 세로 틈(높이 20 w), v = (g beta dT w² / (12 nu)) xi (1 − xi)(1 − 2 xi), 뜨거운 쪽 고체층 w/2 포함; w/4, w/8, w/16 | 가장 고운 메시에서 중간 높이 오차 / max\|v\| ≤ 1e-3, 차수 ≥ 2.8 | 모든 크기에서 ≤ 1.3e-9(w/16에서 2.4e-15). 이 1D 문제의 Galerkin 해는 절점에서 정확하므로 차수는 반올림이며 아무것도 말하지 않습니다. 사후 확인으로 유체 전체의 L2 오차: 1.56e-2, 1.95e-3, 2.44e-4(차수 3.00) |
| B3 | 옆면 가열 공동 Ra 1e3, 1e4, 1e5, h = 1/32, 1/64, 1/128 | 가장 고운 메시: \|Nu/기준 − 1\| ≤ 1e-2(Ra 1e3), ≤ 2e-3(Hortmann); 차이가 비 ≥ 2로 줄어듦 | 1.117790(1.9e-4), 2.244816(8.2e-5), 4.521635(8.1e-5); 비 15.6, 15.5, 15.7 |
| B3 | Ra 1e6, h = 1/16, 1/32, 1/64(1/128은 10분을 넘음; 아래 참고) | Hortmann에 대해 ≤ 2e-3; 비 ≥ 2 | 8.700199, 8.821746, 8.824920(9.1e-6; Le Quéré 3.2e-5); 비 38 |
| B4 | scikit-fem 12.0.2, 같은 이산화(안정화 없음), 이 엔진이 계산하기 전에 쓰고 저장: Ra 1e4 공동과 고체층 포함, 16 × 16 | u, p(평균 제거), T에서 max\|차이\| / 범위 ≤ 1e-9 | ≤ 9.1e-11(아래 참고) |
| B5 | 열률 항등식, 에너지 수지, 두 벽 | 항등식 ≤ 1e-10; B3의 가장 고운 메시에서 수지 ≤ 1e-3; 뜨거운 벽과 찬 벽의 Nu가 수지 안에서 같음 | 항등식 ≤ 1e-13; 수지 ≤ 4.3e-14(닫힌 공동); 그 범위에서 두 벽이 같음 |
| B6 | (a) rho, mu × k; (b) k, rho_c × s; (c) beta × c와 g / c; (d) T_ref ± 0.3 dT; Ra 1e4 공동 | u, T(그리고 p, (a)에서는 k배) 1e-9 안에서 같음; (d)에서는 p만 바뀜 | (a)–(c) ≤ 2.3e-14; (d) u, T ≤ 1.9e-15, p는 범위의 1.2만큼 바뀜 |
| B7 | beta = 0, 체적력, 고체층: 유체 부분 메시의 galerkin.navier_stokes 다음 galerkin.conjugate_heat와 비교 | u, p, T 상대 1e-10 안 | u 1.6e-9, p 2.6e-9, T 1.0e-10: 등록했으나 미충족(아래 참고) |
| B8a | Ra 1e5, h = 1/32, none의 Newton | 마지막 세 잔차의 차수 ≥ 1.8 | 2차(잔차 … 5.3e-6, 4.0e-9, 1.1e-15) |
| B8b | Ra 1e9 공동, h = 1/64(보고) | — | BuoyantFlowConvergenceError: 어느 걸음도 수렴하지 않고 첫 걸음 g/128에서 이미 멈춤(잔차 0.23), 114 s |
| B8c | Ra 1e6에서 continuation_steps=1, newton_iterations=4 | 오류가 도달한 비율과 잔차를 말하고 결과 없음 | 요구대로; 기본값은 수렴(g/128부터 8걸음) |
| B9 | 위에서 데운 공동(정확한 해 u = 0), Ra 1e4와 1e6, h = 1/32, 1/64, 1/128 | 가짜 속도의 L2 차수 ≥ 2.5 | 4.00과 4.00; max\|u\|는 한계 절에 |
| 고장 주입 | (a) 부력 부호; (b) 야코비안에서 d(부력)/dT 뺌; (c) rho_c 자리에 rho; (d) T_ref 무시; (e) 미끄러지는 경계면 | 각각 잡힘 | (a) B2(1.98)와 B1(u L2 4.4); B3은 보지 못함: Nu가 1e-4 움직여 허용 범위 안; (b) B8a: Newton이 멈춤(g의 1/64에서 BuoyantFlowConvergenceError); (c) B6a(u 1.0); (d) B6d(압력이 더는 바뀌지 않음); (e) B1(u L2 3.8e-2 대 9.8e-4) |
| 경고 | beta dT = 0.5에서 비-Boussinesq; Ra 추정 2e8(안정 성층) | 그곳에서 나고 B3에서는 나지 않음 | 둘 다 |

참고:

- **B4, 기준값의 사후 수정.** 처음 저장한 scikit-fem 기록은 대류를 scikit-fem의 `dot(grad(u), u)`로 썼는데, 이것은 첫
  첨자를 줄여 (grad u)ᵀ u가 됩니다. 비교가 속도 범위의 6e-2만큼 어긋났고, 각 코드의 잔차를 상대의 해에서 계산하니
  차이가 모두 운동량 행에 있었으며, 대류 항만 전치한 꼴과 5e-15까지 같았습니다. 그 비교 뒤에 기준값을
  `mul(grad(u), u)`로 고쳤고 다른 것은 바꾸지 않았습니다. 기록이 그렇게 적습니다(`failed_or_discarded`).
- **B7, 등록했으나 미충족.** galerkin.navier_stokes는 정규화 잔차가 1e-10 바로 아래일 때 멈추므로 그 해 자체가 수렴값에서
  1.6e-9 떨어져 있습니다: 자기 결과에서 다시 풀면 그만큼 움직입니다. 사후 확인으로, 자기 결과에서 한 번 더 푼
  navier_stokes와 비교하면 u 9.8e-11, p 8.5e-11, T 9.4e-12입니다. 기준 1e-10이 비교 대상 풀이기 자체보다 엄격했습니다.
- **달라진 점.** Ra 1e6의 단계는 1/16, 1/32, 1/64입니다: 1/64가 277 s 걸렸고 1/128은 등록한 10분을 넘습니다. B2의 차수는
  (절점 정확성 때문에) 정보가 없으며, 사후 L2 행은 보고만 하고 판정하지 않습니다.

### 서로 떨어진 유체 부분

서로 떨어진 유체 부분의 확인은 `tests/galerkin/test_buoyant_flow_parts.py`와
`tests/galerkin/test_crosscheck_skfem_buoyant_flow_parts.py`에 있습니다. 코드보다 먼저 등록했습니다(2026-12-22, 같은 날
보정 하나). 사례는 이중 유리입니다: `rectangle_mesh(24/11, 1, 24, 8)`을 삼각형 무게중심으로 세 띠로 나눕니다. 공기층
1(x < 1), 유리판(k 5, rho_c 0), 공기층 2(x > 13/11)이며, 공기층마다 모서리를 나눕니다. 뜨거운 벽은 x = 0(T 1), 찬 벽은
x = 24/11(T 0)이고 위아래는 단열이며, Ra는 공기층 폭 기준입니다. Linux에서 2026-12-22에 측정했습니다.

| 확인 | 사례 | 기준 | 측정 |
|---|---|---|---|
| P1 | 연결된 유체 하나: Ra 1e4의 공동(16 × 16, none과 SUPG), 고체층이 있는 공동, Ra 1e6의 공동(32 × 32) | 배열과 연속법 기록이 변경 전과 비트 단위로 같음 | 같음(u, p, T의 SHA-256, 네 사례); 테스트는 부분별 생성기를 거쳐 다시 계산: 같음 |
| P2 | 유리판의 모든 자유도를 T 0.5로 고정한 이중 유리 대 공기층을 하나씩 따로 푼 해; Ra 1e4와 1e5, none과 SUPG | u, p, T의 max\|차이\| / 범위 ≤ 1e-10 | ≤ 6.1e-12 |
| P3 | scikit-fem 12.0.2, 같은 이산화(안정화 없음), 이 엔진이 사례를 계산하기 전에 작성·저장: Ra 1e4의 이중 유리 | ≤ 1e-9 | u 1.2e-10, p 6.5e-11, T 2.3e-11 |
| P4 | 세 층을 지나는 열, Ra 1e4 | 수지 ≤ 1e-10; 그 안에서 뜨거운 쪽 = 찬 쪽; 유리판의 열(그 영역의 수지)이 뜨거운 벽의 열과 1e-10 안 | 수지 9.2e-14, 뜨거운 쪽 = 찬 쪽; 유리판 −9.6e-5: 등록했으나 미충족(아래) |
| P5 | 공기층 2의 윗변을 연 경우(견인력 0) 대 공기층을 하나씩 따로 푼 해 | ≤ 1e-10; 공기층 1의 평균 압력 ≤ 범위의 1e-12 | ≤ 2.0e-11; 2.3e-17; 공기층 2는 옮기지 않음 |
| P6 | 삼각형 순서를 뒤집고 영역 이름 순서를 바꿈 | ≤ 1e-10; 같은 부분 | ≤ 3.3e-15; 같음 |
| A2 | 공기층 2의 beta를 1e-7로 한 P2(Ra 1e5와 1e1) | 공기층마다 자기 범위의 1e-10 안 | ≤ 3.2e-11 |
| A1, A4 | 한 점에서 닿는 두 부분; Ra 1e5에서 Newton을 짧게 끊음 | 그 점을 알리며 거부; 오류가 부분을 알림 | 요구대로 |
| 고장 주입 | (a) 첫 부분의 압력 절점만 고정; (b) 둘째 부분을 평균 0으로 옮기지 않음; (c) 두 부분의 자유도 사상을 맞바꿈; (d) 두 부분 전체에 평균 0 하나; (e) 모든 부분에 잔차 척도 하나(보고만) | (a)–(d) 각각 P2–P6이 잡음 | (a) 못 잡음: 등록했으나 미충족(아래); (b) P3 p 0.32; (c) P3 u 2.8e-2; (d) P3 p 0.38; (e) 못 잡음(공기층 2가 어느 쪽이든 3.2e-11) |

참고:

- **P4, 등록했으나 미충족.** 유리판의 열이 뜨거운 벽의 열과 그 9.6e-5만큼 다릅니다. 차이는 공기층 1의 이류 행,
  공기층에서의 int u · grad T = −int T div u(8.5e-5 W/m)입니다. Taylor–Hood 속도는 P1 함수에 대해서만 발산이
  없고(여기서 4e-16), 공기층의 P2 온도는 P1이 아닙니다. 공기층 2의 행은 사례의 점대칭으로 부호가 반대여서 전체 수지는
  여전히 닫힙니다. 벽 온도가 둘 다 균일한 공기층 하나에서 이 항이 사라지는 것은 대칭 때문일 뿐입니다: T에서 평균을
  뺀 값은 중심에 대해 홀함수이고 div u_h는 짝함수입니다. 한 벽의 온도가 균일하지 않으면(0.3 + 0.4 y²) 공기층 하나에서도
  1.8e-4 W/m이고 상대 에너지 수지가 1.6e-4입니다. 같은 이산화의 P3 scikit-fem 해가 이 해와 1.2e-10까지 같으므로 같은 차이를 가집니다. 사후 확인으로,
  유리판의 열은 뜨거운 벽의 열에서 공기층 1의 이류 행을 뺀 값과 1e-10까지 같습니다. 보정에서 정한 유리판 단면
  (x = 1 + 1/22)의 −k dT/dx 적분은 뜨거운 벽의 열과 4.8e-3 다릅니다: 선 위 P2 기울기의 오차입니다. 보고만 하며 기준은
  등록하지 않았습니다.
- **고장 주입 (a), 등록했으나 미충족.** 둘째 부분의 압력 절점을 고정하지 않으면 그 부분의 상수 압력이 자유로워
  야코비안이 특이합니다. 그래도 SuperLU가 (반올림 수준의 피벗으로) 분해하고, 평균 0 이동이 그 상수를 지우므로 어떤 장도
  바뀌지 않습니다: P3의 어긋남이 정상 실행과 같습니다.

## 한계

- **정상과 층류.** Ra가 크면 유동이 비정상(공기 정사각 공동에서 약 1e8 이상)이거나 정상해가 여럿일 수 있습니다.
  그러면 Newton이 실패하거나(`BuoyantFlowConvergenceError`, Ra 1e9에서처럼) 시작점과 이어 풀기 경로에 따라 그중 하나로
  수렴합니다. 수렴한 결과가 유동이 정상이라거나 관찰되는 해라는 것을 보여 주지는 않습니다.
- **Boussinesq.** 일정한 물성; 밀도는 부력에서만 바뀝니다. 큰 온도 차는 경고만 하고(beta dT > 0.1) 모형화하지 않으며,
  난류 모형이 없습니다(Rayleigh 추정 1e8 초과는 경고).
- **정지 상태의 가짜 유동.** P1 압력이 담지 못하는 압력이 부력과 맞서는 곳(위에서 데운 유체, y에 선형인 T)에서
  Taylor–Hood는 가짜 유동을 만듭니다. Pr 0.71의 닫힌 정사각 공동에서 그 최대 속도는 alpha/L 단위로 Ra 1e4일 때 h = 1/32,
  1/64, 1/128에서 5.7e-4, 7.1e-5, 8.9e-6이고 Ra 1e6에서는 그 100배(5.7e-2, 7.1e-3, 8.9e-4)이며, L2에서 차수 4로 줄어듭니다.
  기대하는 유동과 견주어 보세요.
- **비용.** 연성 계를 직접 희소 분해합니다: Ra 1e6의 옆면 가열 공동은 1/64(삼각형 약 8,200개, 미지수 52,900개)에서 약
  5분 걸리고 1/128은 훨씬 오래 걸립니다.
- **떨어진 부분.** 변 없이 꼭짓점만 공유하는 유체 부분은 거부합니다. 닫힌 부분마다 압력의 0(평균)이 따로 있으며, 닫힌
  두 부분의 압력 수준을 잇는 것은 없습니다.
- **SUPG.** tau를 늦추어(미분하지 않아) SUPG에서는 수렴 근처에서 Newton이 2차가 아닙니다. 그래도 허용오차까지 수렴합니다.
