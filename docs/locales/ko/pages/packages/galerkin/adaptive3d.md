# 적응 3D 정상 열(사후 오차 추정과 newest-vertex bisection)

[English](../../../../../packages/galerkin/adaptive3d.md) | **한국어**

`galerkin.adaptive3d`는 정상 열전도 -div(k grad T) = Q를 P1 사면체에서 풀고, 잔차 오차 추정이 오차가 있다고 말하는
곳의 메시를 세분한다: 풀이 → 추정 → 표시 → 이분을 추정 상대 오차가 충분히 작아지거나 노드·반복 한도에 닿을 때까지
되풀이한다. 호출자 메시 생성기로 다시 메시하는 2D 짝은 [adaptive2d](adaptive2d.md).

```python
import numpy as np
from galerkin.adaptive3d import kuhn_mesh, solve_steady_heat_adaptive_3d

# 피케라 영역 (-1,1)^3에서 [0,1]^3을 뺀 것, 변 0.5인 정육면체 56개
cells = np.array([(i, j, k) for i in range(4) for j in range(4) for k in range(4)
                  if not (i >= 2 and j >= 2 and k >= 2)])
mesh = kuhn_mesh(cells, element_size=0.5, position=(-1.0, -1.0, -1.0))
result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=1.0,
                                       prescribed_temperature={"outer": 0.0},
                                       heat_source_density=1.0,
                                       relative_tolerance=0.05, node_count_limit=200_000)
result.temperature, result.mesh          # 세분된 Mesh3D 위의 (N,) K
result.history                           # 풀이마다 galerkin.adaptive.AdaptiveIteration 하나
```

## 입력

- `mesh`: **한 축 정렬 격자의 셀들의 Kuhn 분할**: `galerkin.box_mesh`, 또는 격자 정육면체 합집합에 대한
  `kuhn_mesh(cells, element_size=h, position=origin)`(바깥 면은 모두 `"outer"` 태그). 그 밖의 메시는 Kuhn 경로가
  아닌 첫 사면체를 밝히며 `MeshNotKuhnError`(`ValueError`)로 거절한다. 한계 절 참고.
- `thermal_conductivity`: k > 0, W/(m K), 수 또는 `{영역 이름: k}`.
- `prescribed_temperature`: `{바깥 면 태그: T}`, K. 각 값은 수 또는 (Q, 3) 위치(m)의 콜백. 두 태그가 만나면 먼저 준
  태그가 공유 노드를 정한다. 태그 없는 바깥 면은 단열. 태그는 세분을 따라간다: 태그 붙은 면의 자식이 그 태그를 갖는다.
- `heat_source_density`: Q, W/m^3, 수, `{영역 이름: Q}` 또는 위치 콜백; None이면 열원 없음.
- `relative_tolerance`(1e-2), `node_count_limit`(200000), `iteration_limit`(60), `marking_fraction` θ(0.5):
  [adaptive2d](adaptive2d.md)와 같다.
- `preconditioner`: 자유 노드 1만 개 초과에서 쓰는 켤레 기울기의 전처리, `"diagonal"`(기본) 또는 `"amg"`.
  [thermal3d](thermal3d.md)와 같다(그 아래는 SuperLU; 수락 규칙과 직접 풀이 대체도 같음).
- `on_iteration`: 풀이마다 부르는 선택 콜백.

## 방법

**세분: newest-vertex bisection.** 사면체마다 순서 있는 꼭짓점 (x0, x1, x2, x3)과 태그 d ∈ {1, 2, 3}를 둔다. 변
x0–xd의 중점 z에서 (x0, …, x_{d-1}, z, x_{d+1}, …, x3)와 (x1, …, xd, z, x_{d+1}, …, x3)로 나누고 둘 다 태그 d − 1
(1 다음은 3)을 준다(Maubach 1995). 표시된 사면체를 한 번 이분한 뒤, 다른 곳에서 이분된 변을 가진 사면체를 모두
이분하기를 메시의 어떤 변에도 중점이 없을 때까지 되풀이한다(순응 닫기). 초기 순서가 각 사면체 꼭짓점을 x + y + z로
정렬한 것이고 태그가 모두 3인 Kuhn 메시에서는, 순응하고 중첩되며 모양이 유한한(정육면체 셀에서 닮음 부류 3개) 메시를
주고, 적응 유한요소의 최적성 이론이 성립한다(Stevenson 2008; Cascón, Kreuzer, Nochetto, Siebert 2008). 최장변
이분은 어떤 메시에도 쓸 수 있지만 3D에서 두 성질 모두 증명되지 않았다.

**추정기.** 지름 h_K인 사면체 K와 가장 긴 변이 h_F인 면 F에 대해:

```
eta_K^2 = h_K^2/k_K ||Q||_K^2
        + 1/2 sum over interior faces   h_F/k_F ||[[k grad T_h . n]]||_F^2     (k_F는 큰 쪽 k)
        +     sum over insulated faces  h_F/k_K ||k_K grad T_h . n||_F^2
```

열원 적분은 64점 축약 Gauss–Jacobi 규칙(7차까지 정확). Dirichlet 값은 절점 보간. 표시는 Dörfler(안정 정렬).
반복마다 세분된 메시에서 새로 푼다.

## 결과

`AdaptiveSteadyHeat3DResult`: `mesh`(Mesh3D), `temperature`(K), `heat_flux`((T, 3) W/m^2),
`error_indicator_share`, `relative_error_estimate`, `history`, `reason`. `history`의 `mesh_wall_time`은 그 풀이
앞의 세분 시간(첫 풀이는 0).

## 검증

결과 전에 프로젝트의 비공개 연구 노트에 등록했다. 시험: `tests/galerkin/test_adaptive3d.py`,
`test_adaptive3d_rates.py`, `test_crosscheck_skfem_adaptive3d.py`; 무거운 행은
`OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY=1`일 때만. 문제: E, 재진입 모서리 해 r^(2/3) sin(2θ/3)를 가진 L자 기둥
(-1,1)² × (0,1)에서 [0,1] × [-1,0] × (0,1)을 뺀 것; P, 단위 정육면체의 봉우리 exp(-200 |x - c|²); F, Q = 1,
T = 0인 피케라 영역(||e||² = J* − J_h, J*는 scikit-fem 저장값).

| 기준 | 등록 | 측정(Linux x86-64, Python 3.12, 1 스레드) |
|---|---|---|
| A 패치, T = 1 + 2x − 3y + 4z | eta_rel <= 1e-10, 절점 오차 <= 1e-12 max\|T\| | 충족: 0, 0 |
| U box_mesh(n)를 세 번 이분하면 box_mesh(2n)의 사면체 | 같은 집합 | 등록, 미충족: 노드가 같고 사면체는 box_mesh(2n)의 것과 합동이지만 반사된 Kuhn 삼각분할로 놓인다(등록의 기대가 틀림; 2D에서도 "criss" 삼각분할의 이분은 "union jack"이 된다) |
| U′(**사후**, U 실패를 본 뒤 작성; U 판정은 그대로): 세 번 이분을 한두 차례 하면 더 촘촘한 격자의 노드, 사면체 8^k배, 각 사면체가 더 촘촘한 Kuhn 단체와 합동(거울상 포함), 부피가 정확히 h³/6(정수 격자 좌표, 정수 행렬식 ±1), validate() 깨끗 | 모두 성립(box_mesh n = 1, 2; 피케라 0.5 → 0.25) | 5경우 모두 성립: 모든 행렬식이 정확히 ±1(`test_adaptive3d_uniform_posthoc.py`) |
| Q 순응과 모양(기본 실행의 모든 메시) | validate() 깨끗, 매달린 노드 없음, 부피 1e-14, 서명이 Kuhn 가족 안 | 충족; 모양 부류 3개 |
| E 결정성, 피케라, 3e4 노드 | 두 번 실행과 서브프로세스에서 같은 SHA-256 | 충족 |
| X1 균일 Kuhn 피케라 메시(셀 0.5, 0.25)에서 scikit-fem 12.0.2 해 | <= 1e-8 max\|u\| | 충족: 4.6e-15(OpenBLAS Haswell·SkylakeX) |
| X2 같은 메시: 요소 항과 면 도약 적분 | <= 1e-10 최댓값 | 충족: 4.4e-16, 4.3e-16 |

무거운 행(θ = 0.5, node_count_limit 2e5; 기울기 = N >= N_end / 30인 풀이에서 log ||e||를 log N에 최소제곱 맞춘 기울기,
4개 이상):

| 기준 | 등록 | 측정 |
|---|---|---|
| B 적응 기울기, E와 P(최적 -1/3) | <= -0.30 | 충족: E -0.342, P -0.347 |
| B-E′ 균일 E 기울기(이론 -2/9) | [-0.26, -0.18] 안 | 등록, 판정 불가: 균일 규칙(단계마다 세 번 이분, N >= 2e5까지)이 N = 815425에서 끝나 창에 메시 2개(등록: 4개). 결과 뒤 보고: 그 기울기 -0.225 |
| I 효율 eta / ‖e‖, N >= 1000 | [0.5, 20] 안, 창의 최대/최소 <= 2 | 충족: E 3.62–3.82, P 5.42–5.62; 퍼짐 <= 1.03 |
| C0 정확 오차 적분(방향당 8점, red 3단계) | ‖e‖ 변화 <= 1e-3 | 충족: <= 1.5e-4 |
| X3 F, scikit-fem 외삽 J* 기준(‖e‖² = J* − J_h, J* − J_h가 불확도의 20배 이상인 풀이) | 기울기 <= -0.30, I [0.5, 20] 안 | 충족: -0.335, I 5.88–6.69(20개 중 15개 사용) |
| X4 scikit-fem 자체 적응 순열(보고만) | — | galerkin과 같음: 이 Kuhn 메시에서 scikit-fem의 최장변 이분이 같은 변을 골라 두 반복이 같은 메시를 만들었다(J_h 약 1e-12까지 같음) |

추정은 에너지 오차를 꾸준히 약 3.6배(E), 5.5배(P), 6배(F) 과대 추정한다. E의 마지막 풀이(232807 노드, 사면체 125만 개,
1 스레드) 비용: 세분 1.8 s, 조립·풀이 13.3 s, 추정 5.8 s; 시험의 오차 적분을 포함한 최대 메모리 약 2 GB.

## 한계

- **Kuhn 초기 메시만.** 초기 메시는 한 축 정렬 격자 셀들의 Kuhn 분할이어야 한다. 일반 사면체 메시(gmshio, meshloom)는
  `MeshNotKuhnError`로 거절한다. 일반 메시에서의 newest-vertex bisection 초기화(Arnold–Mukherjee–Pouly, Kossaczký)는
  하지 않았다.
- P1만; Dirichlet과 단열 경계만; 선형 등방 k.
- 잔차 추정기의 상수를 모르므로 `relative_error_estimate`는 오차의 지표이지 한계가 아니다.
- macOS와 Windows는 돌려 보지 않았다.
