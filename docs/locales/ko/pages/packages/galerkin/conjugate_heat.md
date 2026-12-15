# 2D 정상 공액 열전달(대류–확산)

[English](../../../../../packages/galerkin/conjugate_heat.md) | **한국어**

`galerkin.conjugate_heat`는 고체와 유체 영역을 함께 지나는 정상 열 전달을 2D, 깊이 1 m당, SI 단위로 풉니다.
유체는 주어진 속도로 열을 나르고, 모든 영역이 열을 전도합니다.

```text
rho_c u . grad T - div(k grad T) = Q
```

온도 `T`는 메시 전체에서 하나의 연속 장이므로, 유체–고체 계면에서는 계면 자료 없이도 온도와 법선 열유속이
연속입니다. 결합은 한 방향입니다. 속도는 주어지고(예: [`galerkin.navier_stokes`](navier_stokes.md) 결과) 온도에
따라 바뀌지 않으므로 부력은 없습니다.

```python
from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
```

## 입력

| 인자 | 뜻 |
|---|---|
| `thermal_conductivity` | `k`, W/(m K), `> 0`: 스칼라 또는 영역 표. |
| `volumetric_heat_capacity` | `rho_c`, J/(m³ K), `>= 0`: 스칼라 또는 영역 표. 고체에서는 어차피 속도가 0이므로 `0`이어도 됩니다. |
| `prescribed_velocity` | 모든 곳의 유동 장, m/s(`galerkin.stokes`에서처럼 경계값이 아님). 다음 중 하나: 메시 또는 그 부분 메시에서 푼 평면 `StokesResult`·`NavierStokesResult`; 메시 P2 자유도(절점, 그다음 `edges` 순서의 변 중점)의 `(N + E, 2)` 배열; 호출 가능 객체 `(x, y) -> (..., 2)`; 상수 2-벡터. |
| `prescribed_temperature` | `{경계 태그: K}`는 태그의 외부 변 위 온도 자유도를 모두(P2 중점 포함) 고정합니다. `{자유도 번호: K}`는 절점 하나를, `element_order=2`이면 중점 `N + e`도 고정합니다. `element_order=2`에서 외부 변의 두 끝을 번호로 주고 중점을 주지 않으면 거부합니다. |
| `heat_source_density` | `Q`, W/m³: 스칼라, 영역 표 또는 콜백 `(Q, 2) 위치 -> (Q,)`; `None`은 0. |
| `inward_heat_flux` | `{태그: q}`, W/m², 물체로 들어가면 양수. 스칼라. |
| `convection` | `{태그: (h, ambient_temperature)}`, `h >= 0`, W/(m² K). 스칼라. |
| `element_order` | `1`(P1 온도, 기본값) 또는 `2`(P2). |
| `stabilization` | `"supg"`(기본값) 또는 `"none"`. |

태그가 없는 외부 변은 전도 열유속이 0입니다. 단열 벽이고, 출구에서는 흔한 유출 조건(열이 유동으로만 나감)입니다.
메시의 연결된 부분마다 지정 온도나 양의 대류 계수가 있어야 합니다.

**속도 장.** 각 삼각형 안의 속도는 여섯 P2 점 값의 2차(P2) 장입니다. 호출 가능 객체는 그 점에서 계산하고, 배열은
모아 씁니다. 부분 메시에서 푼 유동 결과는 절점 좌표로(메시 크기의 `1e-12`까지) 메시에 맞추고, 그 밖의 삼각형에서는
속도가 0입니다. 그 삼각형들과 공유하는 자유도에서 속도가 0이 아니면(가장 큰 속력의 `1e-12` 초과) 거부합니다:
유체–고체 계면은 미끄럼 없는 벽이어야 합니다.

**`region_submesh(mesh, kept_regions, interface_tag="interface")`**는 이름 붙은 영역만의 메시를 돌려줍니다.
유동을 유체에서만 풀 때 씁니다. 외부 변 태그는 여전히 외부인 변을 유지하고, 남긴 영역과 나머지 사이의 변에는
`interface_tag`를 붙여 유동이 그곳에 미끄럼 없음 조건을 받을 수 있게 합니다.

```python
fluid = region_submesh(mesh, ["fluid"])
flow = solve_navier_stokes(fluid, mass_density=1000.0, dynamic_viscosity=1e-3,
                           prescribed_velocity={"inlet": inflow, "walls": (0.0, 0.0), "interface": (0.0, 0.0)})
heat = solve_conjugate_heat(mesh, thermal_conductivity={"fluid": 0.6, "chip": 150.0},
                            volumetric_heat_capacity={"fluid": 4.18e6, "chip": 0.0}, prescribed_velocity=flow,
                            prescribed_temperature={"inlet": 300.0}, heat_source_density={"fluid": 0.0, "chip": 1e8})
```

## 결과

`ConjugateHeatResult`는 뜻이 같은 곳에서 [`galerkin.thermal`](thermal_steady2d.md)의 이름을 씁니다. 열률은
자유도별, W/m입니다.

- `temperature`(K, 온도 자유도); `edges`(P2: 중점의 절점 쌍, P1은 `None`); `element_order`, `stabilization`.
- `heat_flux`(M, 2): 각 삼각형 중심의 전도 열유속 `-k grad T`, W/m².
- `generated_heat_rate_per_depth`(원천 하중), `residual_heat_rate_per_depth`, `reaction_heat_rate_per_depth`(지정
  온도가 넣는 열), `outward_prescribed_heat_rate_per_depth`, `ambient_convective_heat_rate_per_depth`,
  `outward_convective_heat_rate_per_depth`: 정상 열 결과와 같습니다.
- `advective_heat_rate_per_depth`: 대류항과 SUPG 항의 행. 합이 `int rho_c u . grad T`이므로
  `sum(generated) + sum(reaction) - sum(outward_prescribed) - sum(outward_convective) = sum(advective)`.
- `outward_enthalpy_flow_per_depth`: `boundary_edges` 태그마다 `{태그: int rho_c T u . n}`;
  `exterior_enthalpy_outflow_per_depth`는 외부 전체.
- `velocity_divergence_heat_rate_per_depth`(`-int rho_c T div u`)와 `interior_jump_heat_rate_per_depth`(내부 변의
  `int [rho_c u . n] T`, `rho_c`나 속도가 뛰는 곳에서만 0이 아님): 대류 열률의 합은 외부 유출에 이 둘을 더한 것입니다.
- `peclet_number`(M,): 각 중심의 셀 Péclet 수 `rho_c |u_K| h_K / (2 k)`.

선형(P1) 온도와 유체 위 Taylor–Hood 속도에서는 발산 항이 반올림 수준으로 사라집니다. P1 온도가 압력 공간에 있기
때문이며, 유입 엔탈피·벽 열·원천이 유출 엔탈피와 정확히 같습니다. P2 온도는 작은 발산 항을 남기고 그 값을
보고합니다(아래 V3c).

## 이산화

Galerkin 형식은 `int rho_c (u . grad T) phi + int k grad T . grad phi`에 경계항을 더한 것입니다.
`stabilization="supg"`이면 삼각형 `K`마다 다음을 더합니다.

```text
tau_K int_K (u . grad phi_i) (rho_c u . grad T - k lap T - Q)
```

`u_K`는 중심의 속도, `h_K = 2 |u_K| / sum_a |u_K . grad lambda_a|`는 유선 길이,
`Pe_K = rho_c |u_K| h_K / (2 p k)`(`p`는 요소 차수), `tau_K = h_K / (2 p |u_K|) (coth Pe_K - 1/Pe_K)`입니다.
`lap T`는 P1에서 0, P2에서 요소 Laplacian이므로 P2 형식은 일관됩니다. `u_K = 0`이거나 `rho_c = 0`이면 `tau_K`는
0이라, 유동이 없으면 결과가 Galerkin과 정확히 같습니다. 부피 적분은 6×6 Gauss–Duffy 규칙, 변 적분은 5점
Gauss–Legendre이며 둘 다 이 피적분 함수에 정확합니다. 비대칭 계를 정상 열 풀이처럼 기준 온도(지정값의 평균) 위의
상승분으로 희소 LU로 풀고, 정규화한 자유 잔차가 `1e-10` 이하여야 합니다.

## 검증

기준 V1–V6은 2026-12-15 실행 전에 등록했습니다. V5의 scikit-fem 값은 이 엔진이 그 사례를 풀기 전에 저장했습니다.
충족하지 못한 기준은 숫자와 함께 아래에 기록하고 시험에서 단언하지 않습니다. 임계값은 바꾸지 않았습니다. 시험:
`tests/galerkin/test_conjugate_heat_manufactured.py`, `_plates.py`, `_exponential.py`, `_balance.py`, `_chip.py`,
`tests/galerkin/test_crosscheck_skfem_conjugate_heat.py`(저장된 scikit-fem 값), 사례는
`tests/galerkin/conjugate_heat_cases.py`.

| 사례 | 기준 | 측정 |
|---|---|---|
| V1 제조해, 단위 정사각형, `U = 0, 1, 100`, `n = 8 … 64` | 마지막 쌍의 L2 / H1 차수: P1 `>= 1.9 / 0.95`(`U = 100` SUPG `1.5 / 0.9`, none `1.8 / 0.9`), P2 `>= 2.9 / 1.9`(`U = 100` SUPG `2.5 / 1.8`, none `2.8 / 1.8`) | 모든 경우 충족; 예: `U = 100` SUPG P1 1.94 / 1.00, P2 3.00 / 2.00 |
| V1e `U = 0`: SUPG = none | 비트 단위 | 충족 |
| V2a 평판 사이 일정 벽 열유속, 정확한 4차 분포, `ny = 8, 16, 32` | 절점 차수 P1 `>= 1.9`, P2 `>= 2.9`; 중간 위치 Nusselt 수가 140/17의 `1e-3`(P1) / `1e-5`(P2) 이내 | P1 none 1.97, P2 none 2.95, P2 SUPG 3.11; Nu `8.0e-4`(P1), `4.2e-6`(P2); **P1 SUPG 차수 1.22: 미충족** |
| V2b 같은 문제에 고체 벽(k 200), 정확한 1차 고체 장 | V2a와 같고, 계면 오차도 같은 차수 | P1 none 1.94(계면 2.47), P2 none 2.96(3.83), P2 SUPG 2.93(3.91); Nu는 V2a와 같음; **P1 SUPG 1.22: 미충족** |
| V2b 유체에서 `solve_navier_stokes`로 푼 속도(do-nothing 출구) | 정확한 분포일 때의 온도와 폭의 `1e-8` 이내로 같음 | **미충족: 1.3e-2** |
| V2c 1D 지수해, Pe = 10 | 절점 차수 P1 `>= 1.9`(none, SUPG), P2 none `>= 2.9` | 1.98, 1.97, 2.97 |
| V2c-2 P1 SUPG, Pe 1–200, `nx = 4, 8, 20` | 절점에서 정확(`<= 1e-9`)하고 `0 <= T <= 1` | **미충족**: 오차 `3.1e-5`(Pe 1)–`0.23`(Pe 200); 최솟값 `-0.18`까지 |
| V2c-3 안정화 없음, Pe 200, 셀 Pe 12.5 | 진동: `min T < -1e-2` | `-1.80` |
| V2c-4 V2c-2 점들에서 P2 SUPG | 측정만 | 오차 `1.1e-6`(Pe 1)–`0.22`; 최솟값 `-0.053`까지 |
| V3a 모든 풀이 | 두 열률 항등식이 절댓값 합의 `1e-10` 이내 | 충족(최대 `7e-12`) |
| V3b Taylor–Hood 속도의 P1 | 발산 항이 처리량의 `1e-10` 이하; 유출 − 유입 엔탈피 = 원천 + 입구 반력, `1e-10` 이내 | 충족(`<= 3e-12`, `<= 5e-13`) |
| V3c V6 Navier–Stokes 속도의 P2 | 가장 고운 메시에서 발산 항이 처리량의 `1e-3` 이하이고 줄어듦 | `6.7e-4, 1.3e-4, 1.9e-5`: 충족 |
| V4 `u = 0`, 그리고 속도가 있는데 `rho_c = 0`: `solve_steady_heat`(두 영역, 원천, 열유속, 대류)과 비교 | 온도와 공통 열률 모두 `1e-12` | 충족(`<= 4.7e-14`) |
| V5 scikit-fem 12.0.2, 같은 이산화의 맹검 풀이 저장값(두 영역, P2 자유도의 속도, 셀 Pe 최대 5.8) | P1/P2 × none/SUPG 각각 `max |dT| / 폭 <= 1e-9` | `4.7e-15`, `6.4e-15`, `8.3e-14`, `8.9e-14` |
| V6 물 채널의 발열 칩, Re 50 Navier–Stokes 유동, `h = 1, 0.5, 0.25` mm | 칩 온도 상승과 출구 혼합 평균 온도의 연속 차이가 `>= 2`(P1) / `>= 3`(P2)배로 줄어듦 | 칩 P1 160.8, 199.0, 209.1 K(비 3.8); P2 207.5, 211.3, 211.9 K(6.1); 혼합 평균 P2 8.06, 7.74, 7.67 K(4.8); P1 혼합 평균은 반올림 수준으로 같음: 충족 |
| V6 가장 고운 메시의 P1·P2 칩 온도 상승 | 1% 이내 | **미충족: 1.31%** |

**미충족: P1 SUPG 차수(V2a, V2b).** 선형 요소의 SUPG는 잔차에서 `-k lap T`를 뺍니다. 정확한 4차 분포는
`lap T != 0`이고, 셀 Péclet 수 3 근처에서 이 불일치가 차수 하나를 잃게 합니다. `lap T`를 남기는 P2에서는 차수를
충족합니다.

**미충족: Navier–Stokes 속도 = 정확한 분포(V2b).** `galerkin.navier_stokes`의 대칭 기울기 형식에서는 do-nothing
출구 조건 `sigma n = 0`이 Poiseuille 유동을 허용하지 않습니다. 그곳에서 전단 `mu du/dy`가 0이 아니기 때문입니다.
출구 근처 유동이 달라지고 온도가 폭의 `1.3e-2`만큼 다릅니다. 결과 뒤에 붙인 사후(post hoc) 검사는 출구에 Poiseuille
유동의 견인력을 주며, 이때 온도는 `4e-14`까지 일치합니다.

**미충족: P1 SUPG 절점 정확성(V2c-2).** 등록은 1D 논증(이 `tau`의 SUPG는 1D에서 절점 정확)이 그대로 옮겨진다고
보았습니다. `rectangle_mesh`에서 내부 행은 그렇지만, 단열된 위·아래 변의 행은 한쪽으로 치우칩니다. 그곳에서 장이
`y`에 의존하게 되고 오차는 유출 모서리에서 가장 큽니다. 이산 공간 안의 다항식 해는 같은 단열 변과 어떤 Péclet
수에서도 `1e-15`까지 재현되므로 방법은 일관되며, 차이는 지수 경계층에서 옵니다.

**메시 대각선(V2b, V6).** V2b와 V6 메시는 첫 실행 전에 정한 대각선으로 셀을 나눠, 유체 삼각형의 세 꼭짓점이 모두 입구나 미끄럼 없는 벽에 놓이지 않게 합니다. `solve_navier_stokes`는 그런 삼각형을 거부하므로(Taylor–Hood 모서리 규칙) 모든 셀을 기본 대각선으로 두면 V2b와 V6의 유동 경로를 풀 수 없습니다. 기본 대각선에서 정확 분포 V2b 사례(사후 측정, 판정 밖)는 안정화 없는 P2 절점 차수가 2.82로 등록 기준 2.9보다 낮습니다(선택한 대각선에서는 2.96). 나머지 V2b 판정은 같습니다(P1 none 1.94, P1 SUPG 1.22, P2 SUPG 2.92; Nusselt 수 변화 없음).

**미충족: P1·P2 1% 이내(V6).** P1 칩 온도 상승은 아직 아래에서 수렴 중이며(비 3.8), 0.25 mm 메시에서 1.31%가
남습니다.

**결과 뒤에 정한 해석**(임계값 변경 없음): 두 번째 V3a 항등식의 척도는 자유도별 대류 열률 절댓값의 합에 외부·발산·
도약 항의 절댓값을 더한 것입니다. 대류 열률을 먼저 더하고 절댓값을 취하면, 모든 항이 0에 가까울 때(V1, 경계에서
속도가 접선 방향) 척도 자체가 반올림이 됩니다. 기준 온도 위 상승분으로 푸는 방식은 첫 V2b 측정에서 300 K 근처
절대 온도의 반올림으로 P2 수지가 `4e-10`이 나온 뒤 도입했으며, 모든 V3a 값을 `1e-11` 아래로 낮췄습니다.

## 한계

- 정상, 평면 2D, 한 방향 결합: 부력(Boussinesq), 축대칭, 시간 의존, 복사, `k(T)` 없음; NumPy만, 미분 없음; 곧은
  변 삼각형.
- 안정화가 없으면 층 근처에서 셀 Péclet 수가 1을 넘을 때 해가 진동합니다(V2c-3: 셀 Pe 12.5에서 `-1.80`).
- SUPG는 유선 방향 확산만 더합니다. 날카로운 층의 교차 방향 넘침·모자람을 없애지 못하고, P2 SUPG는 단조롭지
  않으며, P1 SUPG는 셀 Péclet 수가 1보다 큰 곳에서 해에 곡률이 있으면 차수 하나를 잃습니다(V2a, V2c-2, V2c-4).
- 경계 자료는 태그마다 스칼라입니다(콜백 없음).
- 등온 벽 Nusselt 수 7.54는 확인하지 않습니다. 채널 방향 전도가 Péclet 수에 따라 극한을 바꾸므로 Péclet에 의존하는
  기준이 필요합니다.
