# 2D 변포화 유동(Richards 방정식)

[English](../../../../../packages/galerkin/richards.md) | **한국어**

`galerkin.richards`는 변포화 토양을 지나는 물의 흐름을 2D, 깊이 1 m당, SI 단위로 풉니다.

```text
dW(h)/dt + div q = 0,      q = -K(h) (grad h - g_hat),      W(h) = theta(h) + S_s max(h, 0)
```

`h`는 압력 수두(m, 불포화 토양에서 음수), `theta`는 체적 함수비, `K`는 수리 전도도, `g_hat`은 중력 방향의 단위
벡터입니다. `S_s`는 선택적 비저류 계수로 `h > 0`인 곳에서만 작용합니다. 수두는 P1 삼각형 위에 놓입니다. 압력을
Pa로 다루는 완전 포화 유동은 [`galerkin.porous_flow`](porous_flow.md)를 보십시오. 포화 극한에서 둘은 같은 이산
방정식을 풉니다(아래 SAT1, SAT2).

```python
from galerkin.richards import (ExponentialGardner, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)
```

## 토양

| 클래스 | 법칙(`h < 0`; `h >= 0`이면 포화) |
|---|---|
| `VanGenuchtenMualem(residual_water_content, saturated_water_content, van_genuchten_alpha, van_genuchten_exponent, saturated_hydraulic_conductivity, pore_connectivity=0.5)` | `Se = [1 + (alpha |h|)^n]^(-m)`, `m = 1 - 1/n`; `theta = theta_r + (theta_s - theta_r) Se`; `K = Ks Se^l [1 - (1 - Se^(1/m))^m]^2` (van Genuchten 1980, Mualem 1976) |
| `ExponentialGardner(residual_water_content, saturated_water_content, gardner_alpha, saturated_hydraulic_conductivity)` | `K = Ks e^(alpha h)`, `theta = theta_r + (theta_s - theta_r) e^(alpha h)`: theta가 K에 선형인, Srivastava와 Yeh(1991), Tracy(2006)의 꼴 |

모든 인수는 키워드 전용입니다. `0 <= theta_r < theta_s <= 1`, `alpha > 0`, `Ks > 0`(m/s), `n > 1`, 유한한 `l`이
필요합니다. 각 클래스에는 `water_content(pressure_head=...)`, `conductivity(pressure_head=...)`,
`capacity(pressure_head=...)`(`C = d theta/dh`, 1/m)가 있습니다.

## 입력

| 인수 | 뜻 |
|---|---|
| `soil` | 토양 하나, 또는 `mesh.region_names`와 정확히 맞는 `{영역 이름: 토양}`. 토양 경계면의 절점은 각 쪽의 물을 그쪽 법칙으로 저장합니다. |
| `gravity_direction` | 필수입니다. `(2,)` 단위 벡터(1e-12 이내), 예를 들어 y가 위쪽이면 `(0, -1)`, 중력이 없으면 `(0, 0)`. |
| `time` | `solve_richards` 전용: s 단위로 증가하는 시각(두 개 이상). 각 구간이 후진 오일러 한 단계입니다. |
| `initial_pressure_head` | m 단위의 스칼라, 절점의 `(N,)`, 또는 콜백 `(points)`. `solve_steady_richards`에서는 초기 추정값입니다(기본값: 지정 수두의 평균, 없으면 0). |
| `prescribed_pressure_head` | `{mesh.boundary_edges의 태그: m 또는 콜백 (points[, t])}`. 각 단계 끝에 태그의 절점에 고정됩니다. |
| `inward_volumetric_flux` | `{태그: m/s 또는 콜백 (points, outward_normals[, t])}`, 몸체로 들어가는 쪽이 양수. `h`가 어떻게 되든 그대로 적용되므로 담수(ponding)는 모형화하지 않습니다. `max_flux_tag_head`가 그런 태그마다 가장 큰 수두를 알려 줍니다. |
| `free_drainage` | `grad h . n = 0`인 태그. 밖으로 나가는 유속은 `K(h) g_hat . n`이며 절점 `K`로 적분합니다. 중력을 거스르는 변이 있는 태그는 거부합니다. |
| `seepage_face` | 침출하는 동안 절점이 `h = 0`에 고정되고, 아니면 흐름이 없는 태그(아래 규칙). 지정 수두 태그에도 속한 절점은 지정 수두를 따릅니다. |
| `specific_storage` | 1/m 단위의 `S_s`(`>= 0`), 스칼라 또는 영역 표. `None`은 0입니다. |
| `mass` | `"lumped"`(행 합, 기본값) 또는 `"consistent"`(단조가 아님; `porous_flow`와의 포화 일치용). |
| `nonlinear_solver` | `"picard"`(수정 Picard, 기본값) 또는 `"newton"`(같은 잔차의 정확한 야코비안, 역추적 포함). 정상 해석기는 늘 Newton을 씁니다. |
| `head_tolerance`, `residual_tolerance` | 정지 규칙(아래). `None`은 1e-8 m이고 잔차 허용오차의 기본값은 1e-10입니다. |
| `iteration_limit`, `step_halvings`, `seepage_passes` | 기본값 100, 8, 20. 수렴하지 않거나 침출면이 자리 잡지 않는 단계는 반 단계 둘로 다시 풀며, 재귀적으로 최대 `step_halvings`번까지 합니다. 그래도 안 되면 시각과 마지막 잔차를 밝히고 해석을 거부합니다. |
| `continuation_steps` | 정상 해석 전용, 기본값 4: 유속과 `(h_data - h_guess)`를 같은 비율로 나눠 앞 단계의 해에서 Newton으로 풉니다. |

한 태그에는 한 종류의 조건만 줍니다. 태그가 없는 외곽 변에는 흐름이 없습니다. 공유 모서리는
[`porous_flow`](porous_flow.md)의 규칙을 따릅니다. 한 절점의 두 지정값은 같아야 하고, 한 행의 잔차는 그 행을
지정한 태그들에 똑같이 나뉩니다.

## 결과

`RichardsResult`(인덱스 0은 초기 상태, 배열은 읽기 전용):

| 필드 | 뜻 |
|---|---|
| `time`, `pressure_head` | `(S+1,)` s; `(S+1, N)` m |
| `water_content`, `saturation` | `(S+1, N)`: `theta`와 `theta/theta_s`. 경계면 절점에서는 인접 토양의 면적 가중 평균 |
| `darcy_flux` | 각 삼각형 중심의 `(S+1, M, 2)` m/s, `-K_e (grad h - g_hat)` |
| `outward_flow_rate_per_depth` | `{태그: (S+1,)}` m²/s. 지정 수두 행과 활성 침출 행은 잔차의 음수, 유속·배수 태그는 그 적분. 반으로 나눈 구간은 하위 단계의 dt 가중 평균 |
| `cumulative_inflow_per_depth` | `{태그: (S+1,)}` m², `dt × (−유량)`의 합 |
| `stored_water_per_depth` | `(S+1,)` m², `sum_i m_i W_i(h_i)` |
| `mass_balance_residual` | 각 단계의 `(ΔW − dt × 순유입)`을 해석 전체에서 가장 큰 `|ΔW| + dt × 태그 유량 절댓값의 합`으로 나눈 값 |
| `mass_balance_step_residual` | 같은 값을 그 단계 자신의 합으로 나눈 것; 보고만 함 |
| `iterations`, `substeps`, `seepage_passes` | 구간별 `(S+1,)` 정수; 보고만 하고 판정하지 않음 |
| `seepage_active`, `seepage_nodes` | `{태그: (n,)}` 절점에서의 `{태그: (S+1, n)}` 불리언 |
| `max_flux_tag_head` | `{태그: (S+1,)}` m |

`SteadyRichardsResult`는 시간 축 없이 같은 필드를 갖고, `balance_residual`(태그 유량의 합을 절댓값의 합으로 나눈
값)과 Newton 반복의 총수 `iterations`를 더합니다.

## 거부

텍스트, 단위 문자열, NumPy가 아닌 값은 거부합니다(`TypeError`). 다음은 `ValueError`입니다. `galerkin.mesh.Mesh`가
아닌 메시, 맞지 않는 영역 표, 범위를 벗어난 토양 매개변수(다른 형의 토양은 `TypeError`), 단위 벡터도 0도 아닌
중력 방향, 모르는 태그, 두 종류에 걸친 태그, 공유 모서리의 다른 수두, 위를 향한 자유 배수 태그, 1이 아닌
`element_order`와 모든 `time_integration`, 모르는 `mass`나 `nonlinear_solver`, 증가하지 않거나 시각이 둘 미만인
시간 격자, 유한하지 않은 초기 수두, 지정 수두·침출·자유 배수 태그가 하나도 없는 정상 해석, `S_s = 0`으로 포화
상태에서 시작하면서 수두나 침출 자료가 없는 과도 해석.

수렴하지 않은 풀이는 `ValueError`의 하위 클래스인 `galerkin.richards.RichardsConvergenceError`를 냅니다. 그래서
위의 거부를 잡는 코드는 이것도 잡습니다. `step_halvings`번 나눈 뒤에도 실패한 과도 단계(`solve_richards: the step
to t = … s failed after … halvings: …`, 시각과 마지막 이유), 그리고 수렴한 해가 없는 정상 이어 풀기 단계
(`solve_steady_richards: no converged solution at continuation step … of …: …`)입니다. 그 밖의 거부는 모두 그냥
`ValueError`입니다.

## 수치 기법

- **혼합형, 후진 오일러**(Celia, Bouloutas, Zarba 1990):
  `m_i (W_i(h^{n+1}) − W_i(h^n))/dt + sum_e K_e int grad w_i . (grad h^{n+1} − g_hat) − 경계 항 = 0`.
  행을 모두 더하면 저장된 물의 변화가 경계를 지난 순유입과 같아지며, 차이는 비선형 잔차뿐입니다.
- **집중 저장.** `m_i W_i`는 절점 `i`를 둘러싼 삼각형마다 `area/3`에 그 삼각형 자신의 토양으로 계산한 `h_i`의
  값을 곱해 더한 것입니다. 일관 질량은 날카로운 건조 전선에서 진동합니다(아래 결함 주입 I4).
- **전도도.** `K_e`는 요소의 세 절점 `K`를 요소의 토양으로 계산한 평균입니다. 산술 평균은 성긴 격자에서 건조
  전선을 너무 빨리 밀어냅니다(Szymkiewicz 2009).
- **수정 Picard.** 반복값에서 `K`를 고정하고, 저장 항을 `C = dW/dh`로 선형화하며, 혼합형 잔차 전체를 씁니다.
  자유 배수 항은 두 해석기 모두 도함수를 포함합니다.
- **정지 규칙.** 둘 다 성립해야 합니다. 가장 큰 수두 갱신량이 `head_tolerance` 이하이고, 자유 행의 `dt × sum
  |R_i|`가 `residual_tolerance × max(|ΔW| + dt × 태그 유량 절댓값의 합, 64 eps × 저장된 물)` 이하입니다. 질량
  수지의 척도이므로 `mass_balance_residual`은 대략 `residual_tolerance` 이하가 됩니다.
- **침출 전환**은 각 단계 안에서 반복합니다. 단계 끝에 활성인 절점은 활성으로 남습니다(처음에는 `h >= 0`).
  반복값마다 `h > 10 × head_tolerance`인 비활성 절점은 `h = 0`으로 활성이 됩니다. 수렴 뒤 유출이 그 단계 유량
  척도의 `−10 × residual_tolerance`보다 작은 활성 절점은 비활성이 되고, 그 상태에서 단계를 다시 풉니다. 규칙은
  절점 단위이며(Scudeler 외 2017이 대안을 논의), 유출점은 메시에 따라 달라집니다.

## 검증

`tests/galerkin/test_richards.py`(기본, 한 스레드로 43 s)와 `tests/galerkin/test_richards_convergence.py`(`slow`,
157 s). 기준은 엔진 코드보다 먼저 등록했고 한 번 수정했습니다(한 요소 폭, `dz` 너비의 띠; 질량 수지 척도의 정지
규칙; 침출 허용오차; LAY-W, M2, VG2D). 참조해는 `tests/galerkin/richards_references.py`에 있고
`tests/galerkin/test_richards_references.py`에서 따로 검사합니다. 띠는 옆면에 흐름이 없는 한 요소 폭의 기둥이고,
`g_hat = (0, −1)`이며, 따로 밝히지 않으면 오차는 절점 수두입니다.

| 기준 | 검사 | 한계 | 측정값 | 판정 |
|---|---|---|---|---|
| VG | Celia 토양의 `theta`, `K`, `C`(수두 4개)와 Gardner(3개)를 닫힌 꼴과 비교; `C`를 중앙 차분과 비교 | 상대 1e-12; `C` 1e-7 | 충족; theta(−0.75 m) = 0.2003657839 | 충족 |
| FD | 자유 배수, Gardner, 2 m 띠, 유입 0.5 Ks, 정상, nz = 10, 40 | `h = ln 0.5` 1e-10 m 이내; 유출 = 유입 1e-12 이내 | 2.8e-14 m; 2.2e-14 | 충족 |
| FDT | 같은 기둥, h = −2 m에서 dt = 0.05 단위로 60 단위까지(nz = 40) | 1e-6 m 이내; 유출/유입 − 1 ≤ 1e-6 | 2.4e-14 m; 1.7e-14 | 충족 |
| LAY | Gardner 두 층, 정상, nz = 20, 40, 80 | 80에서 최대 1e-4 m 이하; 차수(40 → 80) ≥ 1.9 | 4.72e-5 m; 1.98 | 충족 |
| LAY-W | nz = 80의 LAY: 저장된 물을 `폭 × ∫ theta(h_exact) dz`와 비교 | 상대 1e-4 이하 | 3.7e-5 | 충족 |
| SY | Srivastava–Yeh형 기둥, nz = 25, 50, dt = (25/nz)²/100 단위, T = 0.25, 1, 4 | nz = 50: 1.5e-2, 6e-3, 1.5e-3 m; 차수 ≥ 1.8 | 1.07e-2, 4.49e-3, 1.15e-3 m; 2.14, 1.97, 2.00 | 충족 |
| SYs | nz = 100의 SY(slow) | 3.5e-3, 1.5e-3, 4e-4 m; 차수(50 → 100) ≥ 1.85 | 2.59e-3, 1.12e-3, 2.86e-4 m; 2.05, 2.00, 2.01 | 충족 |
| SYt | nz = 200, dt = 1/40, 1/80, 1/160 단위 | 쌍과 T마다 차수 ≥ 0.85 | 0.91–1.01 | 충족 |
| ROT | 메시와 `g_hat`을 30° 돌린 nz = 25의 SY | 수두 범위의 1e-9 이내; 유량 1e-9 | 3.3e-15; 2.1e-14 | 충족 |
| TR1 | Tracy(2006) 정상, h_r = −2 m, n = 16, 32, 64 | 64에서 L2 ≤ 2e-4 m; L2와 최대 차수 ≥ 1.9 | 1.40e-4 m; 1.99, 1.98 | 충족 |
| TR2 | Tracy 정상, h_r = −10 m | L2(K/Ks) ≤ 4e-3, 차수 ≥ 1.2; L2(h) ≤ 8e-2 m | 3.10e-3, 1.42; 5.8e-2 m | 충족 |
| TR3 | Tracy 과도, n = 32, dt = tau/400, 0.2 tau와 tau | L2 ≤ 3.5e-3, 1.6e-3 m | 2.47e-3, 1.13e-3 m | 충족 |
| TR3s | n = 64, dt = tau/1600(slow) | ≤ 1.2e-3, 6e-4 m | 6.40e-4, 2.81e-4 m | 충족 |
| TR4 | n = 32, dt = tau/100, /200, /400; tau에서 연속 차이(slow, 시간 예산 때문에 옮김) | 차수 ≥ 0.9 | 0.99 | 충족 |
| C1 | Celia, 1일의 누적 유입을 저장된 물의 변화로 나눈 값 | 1e-8 이내 | 1.7e-12 | 충족 |
| C2 | 저장한 분포와 전선, 침투량, 분포 비교 | 전선 0.3 cm 이내; 침투량 4.1080 cm의 1 % 이내; 분포 2 % 이내 | 50.335 대 50.382 cm; 4.0940 cm(−0.34 %); 0.25 % | 충족 |
| MON | Celia 해석, 모든 절점과 단계 | [−10, −0.75] m, 1e-9 m 이내 | 최소 −10 − 7e-15 m | 충족 |
| N1 | Newton으로 푼 Celia, 둘 다 하위 단계 없음 | 1e-6 m 이내 | 2.7e-9 m | 충족 |
| M1, M2 | 모든 과도 해석(16개) | 1e-9 이하 | M1 ≤ 7.5e-12, M2 ≤ 2.5e-12 | 충족 |
| SAT1 | 포화 정상 상자를 `solve_darcy`와 비교 | 범위의 1e-10; 유량 1e-10 | 8.9e-16; 1.2e-15 | 충족 |
| SAT2 | 포화 과도, 일관 질량, `solve_transient_darcy`(BE)와 비교 | 1e-10; 유량 1e-10 | 1.5e-13; 4.3e-13 | 충족 |
| SP1 | 바닥이 침출면인 라이시미터, nz = 100, 80 단위까지 | 상보성; 유출/유입 − 1 ≤ 1e-6; 정확한 정상 상태와 4e-4 m 이내 | 성립(8.88 단위에 처음 활성); 8.1e-11; 1.98e-4 m | 충족 |
| SP2 | 직사각형 댐, 80 × 48, alpha = 5, 10, 20 1/m | 상보성과 상태; Kirchhoff 항등식 5e-4 이내; `Q > Q_D`, 초과분 감소 | 성립; 9.8e-5, 1.05e-4, 1.45e-4; 초과분 4.9e-7, 3.0e-7, 1.7e-7 m²/s | 충족 |
| SP2s | 40 × 24, 80 × 48, 160 × 96의 항등식(slow) | 마지막 쌍 차수 ≥ 1 | 1.91, 1.85, 1.90 | 충족 |
| G1 | nz = 25의 SY와 C1을 같은 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 단위 동일 | 동일 | 충족 |
| G2 | 위의 거부 | 이름 있는 오류 | 모두 | 충족 |
| VG2D | 유속 구간과 자유 배수가 있는 2D Celia 토양 상자, Newton 대 Picard, 둘 다 하위 단계 없음 | 1e-6 m 이내 | Picard는 하위 단계 4개 필요; 0.095 m | **등록했으나 충족하지 못함** |

Celia 사례(1.00 m 기둥, 초기와 바닥 수두 −10 m, 윗면 −0.75 m, 1일, nz = 200, dt = 600 s)는 후속 문헌이 다시 적은
것으로, 기둥 길이와 종료 시각은 원 논문과 대조하지 못했습니다. 참조값
`tests/galerkin/reference_values/richards/celia1990_vg_1d.json`은 같은 기법을 1D, nz = 800, dt = 10 s로 풀고 자기
수렴 사다리를 함께 적은 것으로, 옆의 생성 스크립트가 씁니다. 같은 저자의 코드 대 코드 증거이며 출판된 값이
아닙니다. Celia의 그림과의 비교는 등록하지 않았습니다.

### VG2D

VG2D는 **등록했으나 충족하지 못했습니다.** 첫 단계(dt = 300 s, −2 m 토양으로 0.1 Ks 유입)에서 수정 Picard는 유속
구간 절점이 약 +8 m인 상태와 약 −2 m인 상태를 오가며 반복을 아무리 늘려도 수렴하지 않습니다. 단계가 하위 단계
4개로 나뉘므로 두 해석은 더 이상 같은 이산 방정식을 풀지 않고, 수두가 최대 0.095 m 다릅니다. Newton은 하위 단계
없이 단계마다 5–8번 반복으로 수렴합니다. 시험은 판정을 출력하고 Newton의 하위 단계만 단언하며, 두 해석 모두
M1과 M2(1.8e-14 이하)를 지킵니다. 다음 조치: 등록하지 않았습니다. Picard 기본값을 유지하며, 건조 토양으로 강한
유입이 있으면 Newton을 선택합니다.

### 결함 주입

각 결함을 작업용 사본에 넣고 그것을 겨냥한 기준을 실행했습니다.

| Id | 결함 | 기준 | 결과 |
|---|---|---|---|
| I1 | 수두형 `C(h)(h^{n+1} − h^n)` | M1 ≥ 1e6배; C1 ≥ 1e6배 | M1 0.74(7e8배); C1 0.27(3e7배) |
| I2 | Mualem 제곱 → 1 | C2 전선 ≥ 10배; VG | 전선 80.75 cm(101배); K가 2.2e3만큼 어긋남 |
| I3 | 중력 부호 반전 | SY ≥ 10배; FD; C2 | SY 35배; FD 3.1 m; 전선 28.61 cm(73배) |
| I4 | Celia 해석의 일관 질량 | MON ≥ 1e6배 | 아래로 0.216 m 넘침(2e8배) |
| I5 | 침출면을 h = 0에 고정 | SP1 (b) ≥ 1e6배; SP2 (d) | 첫 단계에 윗면 유속의 14.2배가 들어오고 198단계에서 유입(5e8배); SP2: 활성 절점 24개가 물을 받아들임 |
| I6 | 침출면을 늘 무유동으로 | SP1 (c); SP2 (d) | SP1은 기둥이 포화되면 거부됨(유출 없음, 특이 단계); SP2: 1e-7 m를 넘는 비활성 절점 6개(최대 0.047 m) |
| I7 | 단계마다 Picard 한 번 | M1 ≥ 1e3배 | M1 0.93(9e8배) |
| I8 | Gardner `theta`를 `e^(alpha h/2)`로 | TR3 ≥ 10배 | 21배 |
| I9 | `lambda_k²`가 빠진 `gamma_2`를 TR3 참조로 | TR3 ≥ 10배 | 그 급수는 0.2 tau에 1089개 중 480개 절점에서 실수 수두가 없어 TR3 값이 유한하지 않음; K/Ks의 L2 차이는 5.5e-4 대신 17.6 |
| I10 | 한 꼭짓점의 요소 `K` | LAY ≥ 10배와 차수 | 3.41e-3 m(34배); 차수 1.01 |
| I11 | 경계면 절점마다 토양 하나 | LAY-W ≥ 10배 | 4.0e-3(40배) |

### 등록 문안과 다른 점

- 토양 클래스는 키워드 전용 레지스트리 이름(`van_genuchten_alpha`, `van_genuchten_exponent`, `gardner_alpha`,
  `saturated_hydraulic_conductivity`)을 받고, 그 함수는 키워드 `pressure_head`를 받습니다. 유속 인수는
  `inward_volumetric_flux`입니다. 공개 API의 단위 규약이 키워드 전용 레지스트리 이름을 요구합니다.
- `specific_storage`와 `head_tolerance`의 기본값은 `None`(0과 1e-8 m)입니다. 같은 규약이 차원 있는 기본값을
  거부합니다.
- 수두나 침출 태그 없이 자유 배수 태그가 있는 정상 해석을 받습니다. 자유 배수가 `K(h)`로 수준을 정하며, FD에
  필요합니다.

## 한계

- 2D 평면, 등방 스칼라 `K`, 이력 현상과 공기 유입 없음. `n < 2`이면 `h → 0−`에서 `dK/dh`가 유계가 아니므로
  (Ippisch 외 2006) Newton에는 Picard 기본값이 필요할 수 있습니다.
- 탄성 저장은 `h > 0`인 곳에서만.
- 요소 `K`의 산술 평균: 성긴 격자에서 건조 전선이 빨리 갑니다.
- 단조성은 시험한 범위의 둔각 없는 메시에서 성립합니다. `alpha h_e`가 크면 중력 항이 이를 깰 수 있으며, 시험하지
  않았습니다.
- 담수는 모형화하지 않습니다. 유속 태그는 주어진 유속을 강제합니다.
- 침출 규칙은 절점 단위이고 유출점은 메시에 따라 달라집니다(SP2s).
- 후진 오일러만, 시간 1차(SYt, TR4). 건조 토양으로 강한 유입이 있으면 수정 Picard가 수렴하지 못할 수 있으며
  (VG2D), 그때는 단계를 나눕니다.
- Celia 비교는 코드 대 코드입니다(C2).
