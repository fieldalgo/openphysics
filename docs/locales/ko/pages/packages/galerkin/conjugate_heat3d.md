# 3D 정상 공액 열전달(대류–확산)

[English](../../../../../packages/galerkin/conjugate_heat3d.md) | **한국어**

`galerkin.conjugate_heat3d`는 하나의 사면체 메시에서 고체와 유체 영역을 함께 지나는 정상 열 전달을 SI 단위로
풉니다. 유체는 주어진 속도로 열을 나르고, 모든 영역이 열을 전도합니다.

```text
rho_c u . grad T - div(k grad T) = Q
```

온도 `T`는 메시 전체에서 하나의 연속 장이므로, 유체–고체 계면에서는 계면 자료 없이도 온도와 법선 열유속이
연속입니다. 결합은 한 방향입니다. 속도는 주어지고(예: [`galerkin.navier_stokes3d`](navier_stokes3d.md) 결과) 온도에
따라 바뀌지 않습니다.

```python
from galerkin.conjugate_heat3d import region_submesh_3d, solve_conjugate_heat_3d
```

## 입력

| 인자 | 뜻 |
|---|---|
| `thermal_conductivity` | `k`, W/(m K), `> 0`: 스칼라 또는 영역 표. |
| `volumetric_heat_capacity` | `rho_c`, J/(m³ K), `>= 0`: 스칼라 또는 영역 표(고체에서 `0` 가능). |
| `prescribed_velocity` | 모든 곳의 유동 장, m/s(`galerkin.stokes3d`에서처럼 경계값이 아님). 다음 중 하나: 메시 또는 그 부분 메시에서 푼 `Stokes3DResult`·`NavierStokes3DResult`; `QuadraticMesh3D(mesh)` 절점의 `(N + E, 3)` 배열; `(n, 3)` 점을 받아 `(n, 3)`을 돌려주는 호출 가능 객체; 상수 3-벡터. |
| `prescribed_temperature` | `{면 태그: K}`는 태그 면의 온도 자유도를 모두(P2 중점 포함) 고정합니다. `{자유도 번호: K}`는 꼭짓점 하나를, `element_order=2`이면 `QuadraticMesh3D(mesh)`의 절점도 고정합니다. `element_order=2`에서 외부 변의 두 끝을 번호로 주고 중점을 주지 않으면 거부합니다. |
| `heat_source_density` | `Q`, W/m³: 스칼라, 영역 표 또는 `(n, 3)` 점을 받아 `(n,)`을 돌려주는 호출 가능 객체; `None`은 0. |
| `inward_heat_flux` | `{면 태그: q}`, W/m², 물체로 들어가면 양수. 스칼라. |
| `convection` | `{면 태그: (h, ambient_temperature)}`, `h >= 0`, W/(m² K). 스칼라. |
| `element_order` | `1`(P1, 기본값) 또는 `2`(P2). |
| `stabilization` | `"supg"`(기본값) 또는 `"none"`. |

경계 자료가 없는 외부 면은 전도 열유속이 0입니다(단열 벽; 출구에서는 흔한 유출 조건). 메시의 연결된 부분마다 지정
온도나 양의 대류 계수가 있어야 합니다. 계는 희소 LU로 풀고, 미지수가 300,000을 넘으면 거부합니다.

**속도 장.** 각 사면체 안의 속도는 열 개 P2 점 값의 2차(P2) 장입니다. 부분 메시에서 푼 유동 결과는 절점 좌표로(메시
크기의 `1e-12`까지) 맞추고, 다른 사면체에서는 속도가 0입니다. 그 사면체들과 공유하는 절점에서 속도가 0이 아니면(가장
큰 속력의 `1e-12` 초과) 거부합니다: 유체–고체 계면은 미끄럼 없는 벽이어야 합니다.

**`region_submesh_3d(mesh, region_names, interface_tag="interface")`**는 이름 붙은 영역만의 `Mesh3D`를 돌려줍니다.
유동을 유체에서만 풀 때 씁니다. 면 태그는 여전히 외부인 면을 유지하고, 남긴 영역과 나머지 사이의 면에는
`interface_tag`를 붙여 유동이 그곳에 미끄럼 없음 조건을 받을 수 있게 합니다.

**유동용 메시.** `solve_stokes_3d`와 `solve_navier_stokes_3d`는 네 꼭짓점이 모두 속도를 완전히 지정한 면 위에 있는
사면체를 거부합니다(국소적인 inf-sup 안정성 상실). 입구와 미끄럼 없는 벽을 가진 `box_mesh` 덕트에는 모서리 변을 따라
그런 사면체가 있습니다(16 × 4 × 4 덕트에서 114개). 아래 검증은 그런 사면체를 각각 중심에서 넷으로 나눕니다. 면은 그대로라
메시가 정합을 유지하고, 새 사면체마다 자유 꼭짓점이 하나 생깁니다. 유체 메시가 전체 메시의 부분 메시로 남도록 같은
사면체를 (고체와 유체) 전체 메시에서도 나눠야 합니다.

## 결과

`ConjugateHeat3DResult`는 뜻이 같은 곳에서 [`galerkin.thermal3d`](thermal3d.md)의 이름을 씁니다. 열률은 자유도별
합계, W입니다.

- `temperature`; `edges`(P2: 중점의 꼭짓점 쌍, P1은 `None`); `element_order`, `stabilization`.
- `heat_flux`(T, 3): 각 사면체 중심의 전도 열유속 `-k grad T`, W/m².
- `generated_heat_rate`, `residual_heat_rate`, `reaction_heat_rate`, `outward_prescribed_heat_rate`,
  `ambient_convective_heat_rate`, `outward_convective_heat_rate`: 3D 열 결과와 같습니다.
- `advective_heat_rate`: 대류항과 SUPG 항의 행. 합이 `int rho_c u . grad T`이므로
  `sum(generated) + sum(reaction) - sum(outward_prescribed) - sum(outward_convective) = sum(advective)`.
- `outward_enthalpy_flow`: 면 태그마다 `{태그: int rho_c T u . n}`; `exterior_enthalpy_outflow`는 외부 전체.
- `velocity_divergence_heat_rate`(`-int rho_c T div u`)와 `interior_jump_heat_rate`(내부 면의 `int [rho_c u . n] T`):
  대류 열률의 합은 외부 유출에 이 둘을 더한 것입니다.
- `peclet_number`(T,): 각 중심의 셀 Péclet 수 `rho_c |u_K| h_K / (2 k)`.

P1 온도와 유체 위 Taylor–Hood 속도에서는 발산 항이 반올림 수준으로 사라집니다(P1 온도가 압력 공간에 있음). 유입
엔탈피·벽 열·원천이 유출 엔탈피와 정확히 같습니다.

## 이산화

Galerkin 형식 `int rho_c (u . grad T) phi + int k grad T . grad phi`에 경계항을 더합니다. `stabilization="supg"`이면
사면체 `K`마다 `tau_K int_K (u . grad phi_i)(rho_c u . grad T - k lap T - Q)`를 더합니다. `u_K`는 중심의 속도,
`h_K = 2 |u_K| / sum_a |u_K . grad lambda_a|`, `Pe_K = rho_c |u_K| h_K / (2 p k)`(`p`는 요소 차수),
`tau_K = h_K / (2 p |u_K|) (coth Pe_K - 1/Pe_K)`; `lap T`는 P1에서 0, P2에서 요소 Laplacian입니다. `u_K = 0`이거나
`rho_c = 0`이면 `tau_K`가 0이라, 유동이 없으면 결과가 Galerkin과 정확히 같습니다. 부피 적분은 접힌 5 × 5 × 5 Gauss
규칙, 면 적분은 접힌 6 × 6 규칙이며 둘 다 이 피적분 함수에 정확합니다. 기준 온도(지정값의 평균) 위 상승분으로 희소
LU로 풀고, 정규화한 자유 잔차가 `1e-10` 이하여야 합니다.

## 검증

기준 V1–V7은 2026-12-15 열 풀이 실행 전에 등록했고, V5의 scikit-fem 값은 이 엔진이 그 사례를 풀기 전에 저장했습니다.
충족하지 못한 기준은 숫자와 함께 기록하고 시험에서 단언하지 않습니다. 임계값은 바꾸지 않았습니다. 시험:
`tests/galerkin/test_conjugate_heat3d_manufactured.py`, `_channels.py`, `_duct_flow.py`, `_balance.py`, `_chip.py`,
`_skfem_values.py`, 사례는 `tests/galerkin/conjugate_heat3d_cases.py`.

| 사례 | 기준 | 측정 |
|---|---|---|
| V1 제조해, 단위 정육면체, `U = 0, 1, 50`, P1 `n = 4, 8, 16`, P2 `n = 2, 4, 8` | L2 / H1 차수: P1 `>= 1.85 / 0.9`(`U = 50` SUPG `1.5 / 0.85`, none `1.7 / 0.85`), P2 `>= 2.8 / 1.8`(`U = 50` SUPG `2.5 / 1.7`, none `2.7 / 1.7`) | 모든 경우 충족(P1 1.92–2.03 / 0.97–1.00, P2 2.92–3.02 / 1.86–1.87); `U = 0`에서 SUPG = none 비트 단위 |
| V2a 일정 열유속 평판(정확한 4차 분포, Nu = 140/17), 상자 셀 `(4n, n, 1)`, `n = 4, 8, 16` | 절점 차수 P1 none `>= 1.85`, P2 `>= 2.8`; Nu `2e-3`(P1) / `2e-5`(P2) 이내 | **미충족**: 차수 P1 1.10, P2 2.33(none), 2.52(SUPG); Nu `3.1e-3`(P1), `1.5e-4`(P2) |
| V2b 같은 문제에 0.5 mm 고체 벽(k 200) | V2a와 같고, 계면 오차도 같은 차수 | P2 계면 차수 3.37 / 3.57, Nu `5.6e-7` / `2.1e-7`: 충족; **미충족**: 절점 차수 P1 0.97, P2 2.69(none), 2.79(SUPG); P1 계면 1.72 |
| V2c Graetz 발달 영역, Pe_Dh 1000, 안정화 없음; 기준 급수는 Chebyshev 배치(N = 64와 128이 `6e-14`까지 일치; 극한 7.54070) | 가장 고운 메시에서 `x* = 0.01, 0.02, 0.05`의 평균 Nu가 1% 이내, 오차가 줄어듦 | P1 `0.53%, 0.41%, 0.35%`, P2 `0.19%, 0.11%, 0.05%`: 충족 |
| V2d 정사각 덕트, 일정 벽 열유속, Pe_Dh 10 | Nu가 3.091(H2)의 1.5% 이내 | P1 `+0.25%`, P2 `-0.20%`(두 안정화 모두): 충족 |
| V2e 같은 덕트에 0.25 mm 벽, `k_s / k = 1e4` | Nu가 3.091과 3.608 사이이고 3.608(H1)의 3% 이내 | **미충족: 3.736(+3.6%)** |
| V2f V2d에 `solve_navier_stokes_3d` 속도(Re 10) | P2 Nu가 3.091의 1.5% 이내 | `-0.23%`: 충족(P1 `+1.25%`, 보고만) |
| V3a 모든 풀이 | 두 열률 항등식이 자유도별 절댓값 합의 `1e-10` 이내 | 충족(최대 `1.3e-13`) |
| V3b Taylor–Hood 속도의 P1(V2f, V6) | 발산 항이 처리량의 `1e-10` 이하; 출구 − 입구 엔탈피 = 칩 열 + 입구 반력 | `<= 1.6e-16`; `<= 3e-13`: 충족 |
| V3c V6 속도의 P2 | 가장 고운 메시에서 발산 항이 처리량의 `1e-3` 이하이고 줄어듦 | **미충족(메시 거부, 아래)**; 수준 0, 1에서 `1.65e-3`, `6.0e-4` |
| V4 `u = 0`, 그리고 속도가 있는데 `rho_c = 0`: `solve_steady_heat_3d`(P1)·2차 정상 열 풀이(P2)와 비교 | 온도와 공통 열률 `1e-12` | 충족(`<= 2.2e-14`) |
| V5 scikit-fem 12.0.2, 같은 이산화의 맹검 풀이 저장값(두 영역, 셀 Pe 최대 26) | P1/P2 × none/SUPG 각각 `max |dT| / 폭 <= 1e-9` | `5.0e-15`, `5.0e-15`, `1.4e-14`, `1.7e-14`: 충족 |
| V6 덕트 안 발열 칩, Re 20 Navier–Stokes 유동, 상자 셀 `(16, 4, 4) × 2^l`, `l = 0, 1, 2` | 칩 온도 상승과 출구 혼합 평균의 차이가 `>= 2`(P1) / `>= 3`(P2)배로 줄어듦; `l = 2`에서 P1·P2 칩 상승 2% 이내 | **미충족(메시 거부)**: `l = 2` 유동은 미지수 423,328개로 한도 300,000 초과; `l = 0, 1`에서 칩 상승 P1 84.8, 125.9 K, P2 136.8, 149.5 K |

V3a–V3b는 위의 모든 풀이에서 확인합니다. V4와 V5는 OpenBLAS Haswell·SkylakeX 커널로도 돌렸습니다. V7(3D 평판과 2D 풀이
비교, 보조이며 독립 아님)은 제품 시험이 아닙니다.

**미충족: 평판 차수와 Nusselt 수(V2a, V2b).** 등록한 평판 메시는 깊이 방향을 1 mm 셀 하나로 두고 x와 y만 세분하므로,
Kuhn 사면체가 점점 길쭉해져 차수를 잃습니다. 사후 측정(판정 밖)으로 깊이를 y와 함께 세분하면(`dz = dy`) V2a에서 P1
1.98, P2 2.85입니다. P2 공액 평판의 계면 차수와 Nusselt 수는 충족합니다.

**미충족: 공액 덕트(V2e).** 둘레 방향 벽 온도는 H1이 가정하듯 `1e-3` K 이내로 균일하지만, 이렇게 잘 전도하는 벽에서는
등록한 4 mm 덕트가 열적으로 완전히 발달하지 않습니다. Nu가 덕트를 따라 줄어들고(1, 2, 3 mm에서 5.31, 4.03, 3.74), 혼합
평균 기울기는 발달값 10,000 K/m 대비 9511 K/m입니다. 사후 측정으로 8 mm 덕트는 5 mm에서 `+0.38%`, 7 mm에서
`+0.05%`입니다. 완전 발달 단면을 독립 유한차분으로 풀면 `Nu_H1 = 3.6079`로, 기준과 Nusselt 정의를 확인합니다.

**미충족: V6과 V3c(메시 거부).** 등록대로, 거부된 메시는 기록하고 바꾸지 않습니다.

**결과 뒤에 정한 것**(임계값 변경 없음): 시험 도우미의 오류 두 개를 그 사례를 기록하기 전에 고쳤습니다. 벽 둘레 평균이
모서리 셀의 대각 변을 넣었고(V2d가 처음 `-2.2%`), 공액 덕트의 축 방향 기울기가 안쪽 둘레를 썼습니다(V2e가 처음 5.62).
유동 풀이가 유입을 받도록 급수 덕트 분포를 벽에서 정확히 0으로 했습니다. V2e의 고체 입구·출구는 V2b의 출구처럼 발달
전도 `-+k_s C`를 받습니다. 제안했던 태그별 경계 열유속 도우미는 넣지 않았습니다.

## 한계

- 정상, 한 방향 결합: 부력(Boussinesq), 시간 의존, 복사, `k(T)` 없음; NumPy만, 미분 없음; 곧은 변 사면체; 직접 희소
  LU만, 미지수 300,000 초과는 거부.
- 안정화가 없으면 층 근처에서 셀 Péclet 수가 1을 넘을 때 해가 진동합니다(V5 P1 안정화 없음: 입구·주변 300, 290 K인데
  115 K까지 내려감).
- SUPG는 유선 방향 확산만 더합니다. P1 SUPG는 셀 Péclet 수 1 초과에서 해에 곡률이 있으면 정확도를 잃습니다.
- 크게 늘어난 사면체는 수렴 차수를 잃습니다(V2a, V2b).
- 경계 자료는 면 태그마다 스칼라입니다(콜백 없음).
