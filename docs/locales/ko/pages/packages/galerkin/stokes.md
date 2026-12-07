# 2D Stokes 유동(Taylor–Hood)

[English](../../../../../packages/galerkin/stokes.md) | **한국어**

`galerkin.stokes`는 비압축성 점성 유체의 정상 크리핑(Stokes) 유동을 2D, 깊이 1 m당, SI 단위로
Taylor–Hood 삼각형(속도 2차 P2, 압력 1차 P1) 위에서 풉니다.

```text
-div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T) / 2
```

대칭 기울기 형식이라 자연 경계 조건이 물리적 traction `sigma n = (-p I + 2 mu eps(u)) n`이 됩니다.
아무 조건도 주지 않은 경계는 무응력이고, 압력 출구는 traction `-p_out n`입니다. 관성(Navier–Stokes의
대류항)은 없으므로 레이놀즈 수가 1보다 훨씬 작을 때 성립합니다.

```python
from galerkin.stokes import solve_stokes
```

## 입력

| 인자 | 뜻 |
|---|---|
| `dynamic_viscosity` | Pa s 단위 `mu`: 양의 실수 스칼라 또는 정확한 영역 표. |
| `prescribed_velocity` | `mesh.boundary_edges` 태그(그 절점과 변 중점) 또는 `mesh.boundary` 태그(절점, 그리고 두 절점 사이 바깥 변의 중점)에 m/s 단위 `{tag: 속도}`: 상수 `(u_x, u_y)` 또는 콜백 `(x, y) -> (..., 2)`. 두 태그에 걸친 점(구석)은 첫 값을 씁니다. 두 값의 차가 둘 중 큰 값(또는 그 태그의 최대 경계 속도)의 `1e-12`를 넘으면 거부합니다. |
| `traction` | 바깥 경계 태그에 Pa 단위 `{tag: traction}`: `sigma n`(`n` 바깥 방향), 상수 또는 콜백. 어느 쪽에도 없는 경계는 무응력입니다. |
| `body_force_density` | N/m³ 단위 `f`: 상수 2성분 벡터 또는 콜백 `(x, y) -> (..., 2)`. |
| `element_order` | `2`, Taylor–Hood. 제공하는 유일한 요소입니다. |

경계 전체에 속도를 주면 압력은 평균 0(`int p = 0`, 라그랑주 승수 하나)으로 정하고, 주어진 속도의 경계
순유량은 0이어야 합니다. 그 밖에는 자연 경계가 압력을 정합니다.

## 결과

`StokesResult`(고정, `.units`는 물리량 필드마다 단위):

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `velocity` | `(N + E, 2)` | P2 자유도의 m/s: 절점 `N`개, 그다음 `edges`의 중점 |
| `edges` | `(E, 2)` | 그 중점의 절점 쌍(작은 번호, 큰 번호) |
| `pressure` | `(N,)` | 절점의 Pa |
| `volumetric_flow_rate_per_depth` | dict | 경계 변 태그마다 바깥 방향 유량 `int u . n ds`, m²/s |
| `wall_shear_stress` | dict | `{tag: (E_tag,) Pa}`, 유체가 벽에 주는 전단: 벽 traction `-sigma n`(`n`은 유체의 바깥 법선)의 `mesh.boundary_edges[tag]`에 적힌 변 방향(첫 절점에서 둘째 절점) 성분, 변 중점에서. 변을 `+x`로 적으면 아래 벽 `+mu du/dy`, 위 벽 `-mu du/dy` |
| `viscous_dissipation_per_depth` | float | `int 2 mu eps(u):eps(u)`, W/m |

## 안정성과 거부

Taylor–Hood P2–P1은 모든 삼각형이 속도 고정 경계 밖에 꼭짓점을 하나 이상 가질 때 이산 inf-sup(LBB)
조건을 만족합니다. 같은 차수 P1–P1은 만족하지 않아 제공하지 않습니다(`element_order=1` 거부). 세
꼭짓점이 모두 속도 고정인 삼각형(대개 경계 변이 둘인 구석 삼각형)은 국소적으로 조건을 잃어 가짜 압력
모드를 남기므로, 나누거나 뒤집으라는 메시지와 함께 거부합니다(`galerkin.mesh.rectangle_mesh`는 두 구석에
이런 삼각형이 있습니다). 그 밖의 거부(`ValueError`, 문자열은 `TypeError`): `mu <= 0`·복소수, 두 값이 주어진
점(위 `1e-12` 허용을 넘는 경우), 경계 전체 고정인데 순유량이 0이 아님, 없는 태그, 비유한 자료, JAX/PyTorch 값, 연결되지 않은 메시.

## 정식화

`A = int 2 mu eps(phi_i):eps(phi_j)`, `B = -int psi_q div phi_j`와 하중은 galerkin 2차 요소의 6×6
Gauss–Duffy 곱 규칙으로 적분하고(요소별 상수 `mu`에서 다항식 피적분 함수에 정확, 콜백 힘은 그 점에서
표본), traction 하중은 변마다 5점 Gauss로 적분합니다. 안장점 계 `[[A, B^T], [B, 0]]`(필요하면 평균 구속
포함)은 희소 LU로 풀고 정규화 잔차(`1e-10`)를 확인합니다. 상수가 압력 공간에 있으므로 경계 순유량이
0이면 `int div u_h = 0`이 정확히 성립하고 평균 압력 승수 `lambda`도 0이 됩니다(`int div u_h + lambda |Omega| = 0`).
소산은 이산 문제에서 체적력과 경계 traction(속도 고정 경계에서는 반력)의 일과 정확히 같습니다.

## 검증

사례와 기준은 결과 전에 등록했습니다(2026-12-07 사전 등록). 시험: `tests/galerkin/test_stokes_solver.py`,
메시와 정확해는 `tests/galerkin/stokes_cases.py`.

| 사례 | 기준 | 측정 |
|---|---|---|
| S1a Poiseuille, 전 경계 속도 고정, 평균 0 압력 | 속도·압력·유량·벽 전단 `1e-12`까지 정확 | 통과 |
| S1b Poiseuille, 출구 traction | S1a와 같음 | 통과 |
| S2 Couette | `1e-12`까지 정확, `p = 0` | 통과 |
| S4 두 층 Couette, 영역 점도 `1e-3` / `5e-3` Pa s | `1e-12`까지 정확 | 통과 |
| S3 제조해 `u = (pi sin²(pi x) sin(2 pi y), -pi sin(2 pi x) sin²(pi y))`, `p = cos(pi x) cos(pi y)`, `n = 8 ... 64` | 마지막 차수 속도 L2 `>= 2.8`, H1 `>= 1.8`, 압력 L2 `>= 1.8`; 가장 고운 `5.6e-4`, `3.0e-2`, `6.95e-2` 이하 | 차수 2.99, 2.00, 2.98; 가장 고운 `2.80e-5`, `9.80e-3`, `1.86e-4`(압력 오차 / 보간 오차 0.76, 보고) |
| `int div u_h`, 순유량, 승수 | 척도의 `1e-12` 이하 | 통과, `|lambda| <= 1.9e-13` |
| 소산 = 체적력 + 경계 일 | `1e-10` 이하 | 통과(무응력 경계가 있는 하나 포함 네 설정) |
| 거부 | 이름 있는 오류 | 통과 |

S3 문턱은 결과 전에 같은 메시의 정확해 보간 오차(`n = 64`에서 속도 L2 `2.09e-5`, H1 `1.00e-2`, 압력 L2
`2.46e-4`)와 메시 계열의 이산 inf-sup 상수(`n` = 8 ... 64에서 `beta_h` = 0.444, 0.441, 0.439, 0.437)로
정했습니다: `||p - p_h|| <= 3 (mu |u - Iu|_1 / beta_h + ||p - Ip||)`,
`||u - u_h|| <= 3 (||u - Iu|| + (h/pi)(|u - Iu|_1 + ||p - Ip||/mu)/beta_h)`. 압력은 이 구조 메시에서 요구 차수보다
빠르게(2.98) 수렴했습니다.

**등록대로는 판정 불능, 사후 검사:** 발산 기준의 등록 척도 `int |u . n|`(경계)는 S3에서 0입니다(경계에서
속도 0). 그래서 등록 판정식이 `0 <= 0`이 되어 판정할 수 없습니다. 척도를 `int |div u_h|`로 둔 사후 검사는
통과합니다(측정 `|int div u_h| = 3.2e-16`). 등록 기준이 아닙니다.

**결과 뒤 변경**(기준 불변): (1) 위 벽의 벽 전단 부호가 틀렸습니다. 반시계 변 접선 방향 성분이었는데 위 벽에서는
그 방향이 `-x`입니다. 독립 `refsol.stokes` 채널 해와의 비교가 찾았습니다. 등록 시험은 위 벽을 같은 접선 규약에서
얻은 기대값과 비교해 서로 맞았습니다. 이제 값은 적힌 변 방향을 따릅니다. (2) 구석에서 겹치는 고정 값을 정확
일치 대신 상대 `1e-12`로 비교합니다. 그래서 `U y / h` 같은 콜백이 반올림만큼 벽 값 `U`와 달라도 받습니다(사용성
변경, 상대 `1e-9` 같은 진짜 상충은 여전히 거부).

## 한계

- 정상 크리핑 유동만: 관성(Navier–Stokes), 시간 의존, 자유 표면 없음.
- 평면 2D, 뉴턴 유체, 비압축성. 축대칭·3D, 미끄럼·Navier 미끄럼 경계, 안정화된 같은 차수 요소 없음.
- 직선 변 삼각형만(곡선 등매개 변 없음), NumPy만, 미분 없음.
