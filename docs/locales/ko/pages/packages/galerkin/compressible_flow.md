# 2D 압축성 유동: 이상기체의 Euler·Navier–Stokes 방정식

[English](../../../../../packages/galerkin/compressible_flow.md) | **한국어**

`galerkin.compressible_flow`는 galerkin의 첫 밀도 기반 고속 기체 유동 풀이기입니다. 삼각형 메시에서 열량적 완전
이상기체의 2D Euler 방정식을 충격파·접촉 불연속·팽창과 함께, SI 단위로, 깊이 1 m당 풉니다. `transport_model`을 주면 층류
Navier–Stokes 방정식을 풉니다. 점성 응력, 열전도, 점착 벽이 들어갑니다(2단계, [아래](#점성-유동2단계)).

```python
from galerkin.compressible_flow import (IdealGas, AIR, SupersonicInflow, SupersonicOutflow, SubsonicInflow,
    SubsonicOutflow, SlipWall, NoSlipWall, Periodic, ConstantTransport, SutherlandTransport,
    solve_compressible_flow_2d, CompressibleFlowPositivityError)
```

**왜 galerkin에 있는가.** 셀 중심 유한체적 기법은 차수 0의 불연속 Galerkin 방법입니다. 해는 조각별 상수로의 L2 투영이고,
요소는 모서리의 수치 플럭스로 이어집니다. 2차 재구성은 재구성일 뿐 더 높은 차수의 공간이 아닙니다. 풀이기는 galerkin의
`Mesh`, `rectangle_mesh`, `edge_table`, `triangle_geometry`, `read_msh`와 결과 규약을 쓰고, NumPy와 SciPy 말고는
필요한 것이 없습니다.

## 정식화

- **방정식.** 보존량 `U = (rho, rho u, rho v, rho E)`, `E = p/((gamma - 1) rho) + |u|^2/2`, `p = rho R T`.
  `gamma`와 `R`은 `IdealGas`에서 옵니다(`AIR`: 1.4와 287.05 J/(kg K), 기본값).
- **공간.** 삼각형마다 값 하나(셀 평균).
- **플럭스.** Roe 평균에서 얻은 Einfeldt/Davis 파동 속도를 쓰는 HLLC(Toro, Spruce, Speares 1994),
  `riemann_solver="hllc"`(기본) 또는 `"hlle"`.
- **카벙클 대책.** 혼합 플럭스이며 기본으로 켜져 있습니다(`carbuncle_remedy=True`). 모서리의 압력비는 양쪽 셀 평균의
  max/min입니다(경계 모서리는 셀과 그 유령 상태). 압력비가 1.5를 넘는 모서리가 있는 셀을 표시하고, 표시된 셀의 모든
  모서리는 HLLE, 나머지는 HLLC를 씁니다.
- **2차 정확도.** 각 셀의 꼭짓점 이웃(꼭짓점을 하나라도 공유하는 모든 셀, 주기 쌍 너머까지)에서 `(rho, u, v, p)`의 최소제곱
  기울기를 구합니다. 2 × 2 정규 행렬의 조건수가 1e12를 넘는 셀은 기울기 0을 유지합니다(`first_order_cells`).
  기울기는 다음으로 제한합니다.
  - `limiter="venkatakrishnan"`(기본): 척도화한 변수(`rho/rho_ref`, `u/c_ref`, `v/c_ref`, `p/p_ref`, 기준값은 초기·경계
    값의 최댓값)에 Venkatakrishnan 제한자, `eps^2 = (5 d/L)^3`, `d`는 셀의 내접 지름, `L`은 메시 넓이의 제곱근.
    그래서 단위를 바꿔도 아무것도 바뀌지 않습니다(판정 U1).
  - `limiter="barth_jespersen"` 또는 `"none"`.
  - `reconstruction="constant"`는 1차 기법입니다.

  제한한 셀의 모서리 상태가 `rho <= 0` 또는 `p <= 0`이면 그 단계에서 그 셀의 기울기를 0으로 둡니다
  (`first_order_cell_stages`에 셈). 셀 평균은 결코 바꾸지 않습니다.
- **시간.** 3차 SSP Runge–Kutta(Shu–Osher), `dt = courant_number · min r_in / (|u| + c)`(기본 0.5)를 매 단계 다시
  계산하고, 출력 구간의 마지막 단계는 그 시각에 맞게 줄입니다.
- **양성.** 어느 단계 뒤에든 셀 평균이 `rho <= 0` 또는 `p <= 0`이면 시각·단계·Runge–Kutta 단계·셀 중심·물리량을 담은
  `CompressibleFlowPositivityError`를 냅니다. 아무것도 자르지 않습니다. `courant_number`를 낮추거나 메시를 세분하세요.
- **정상 유동**은 고른 끝 시각까지 시간 전진해서만 얻습니다. `density_residual`(매 단계 시작의 `d rho/dt` 넓이 가중 RMS)이
  정상에서 얼마나 떨어졌는지 보여 줍니다.

### 점성 유동(2단계)

- **방정식.** `transport_model`을 주면 운동량·에너지 플럭스에 점성 응력
  `tau = mu (grad u + grad u^T - 2/3 (div u) I)`(Stokes 가정, 체적 점성 없음), 일 `tau u`, 열유속 `-k grad T`가 더해집니다.
- **수송 물성은 사용자가 주며 기본값은 없습니다.** `ConstantTransport(dynamic_viscosity, thermal_conductivity)` 또는
  `SutherlandTransport(reference_dynamic_viscosity, reference_temperature, sutherland_temperature, prandtl_number)`:
  `mu = mu_ref (T/T_ref)^(3/2) (T_ref + S)/(T + S)`, `k = mu c_p / Pr`. 계수는 출처에서 가져오세요. 시험은 White의 공기
  값(*Viscous Fluid Flow*, 3판, 표 1-2: 1.716e-5 Pa s, 273 K, 111 K)을 쓰고 출처를 밝힙니다.
- **모서리 기울기.** 두 셀의 제한하지 않은 `(u, v, T)` 최소제곱 기울기의 평균에서, 중심-중심 방향 성분을 차분 몫으로
  바꿉니다(모서리 법선 보정). 모서리의 `mu`와 `k`는 두 셀 온도의 평균에서 구합니다.
- **점착 벽.** `NoSlipWall(prescribed_velocity=None, prescribed_temperature=None)`: 정지하거나 제 면을 따라 움직이는 벽,
  등온 또는(None이면) 단열. 비점성 유령은 속도를 벽 속도에 대해 거울 반사합니다(`2 u_w - u`). 점성 플럭스는 셀 기울기에서
  법선 성분을 벽 값까지의 한쪽 차분으로 바꿔 씁니다(단열 벽의 온도는 0). 벽 거리에 대해 1차이며, Blasius처럼 벽에서 곡률이
  0인 분포에서는 더 정확합니다(N0).
- **모서리와 제한자.** 조건이 다른 두 벽이 만나는 곳에서는 각 모서리가 제 벽을 쓰고, 모서리 셀의 기울기에는 벽 데이터가
  들어가지 않습니다(최소제곱 스텐실에 유령이 없음). 움직이는 벽 모서리의 속도 점프는 셀에 맡깁니다. 제한자는 비점성 재구성에만
  작용합니다. 점성 기울기는 제한하지 않으며, 단열 벽의 열유속은 제한자와 무관하게 0입니다.
- **다른 경계**는 점성 플럭스를 갖지 않습니다(유입·유출, 미끄럼 벽. 주기 쌍은 내부 모서리로 자기 플럭스를 가짐).
- **시간 간격.** `dt = courant_number · min r_in^2 / (r_in (|u| + c) + 2 nu_eff)`, `nu_eff = max(4/3, gamma/Pr) mu/rho`.
  명시적 전진은 몇 1e5 걸음까지가 적당합니다. **음해법이나 이중 시간 방법이 필요한 범위**(이번 릴리스에는 없음):
  M 0.1 아래의 자유류(음향 간격이 유동에 비해 아주 작아짐), Re_L ≥ 1e6의 벽 해상 메시(Δy⁺ ≈ 1이면 점성 한계
  `r^2/(2 nu)`가 지배), 약 2e5 걸음을 넘는 모든 경우.

### 경계 조건

모든 경계 모서리는 태그로 조건을 정확히 하나 가져야 합니다. 태그 없는 모서리는 거부합니다(말없이 넣는 기본 벽은
없습니다). 모두 유령 상태입니다.

| 조건 | 유령 상태 |
|---|---|
| `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | 주어진 상태 |
| `SupersonicOutflow()` | 경계 셀의 평균(외삽) |
| `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | 안쪽의 나가는 Riemann 불변량 `u_n + 2c/(gamma - 1)`, 그것과 `T0`·등엔트로피에서 `flow_direction` 방향 속력, `p0`·`T0`에서 `p`와 `rho` |
| `SubsonicOutflow(pressure)` | `p`는 주어짐, 엔트로피와 나가는 불변량은 안쪽에서(초음속 모서리는 안쪽 상태) |
| `SlipWall()` | 거울 상태(법선 속도 반전) |
| `NoSlipWall(prescribed_velocity=None, prescribed_temperature=None)` | 벽 속도에 대해 거울 반사한 속도(점성 풀이에서만) |
| `Periodic(tags=(first, second), translation)` | 맞은편 셀: `translation`으로 짝지은 두 태그의 모서리, 모서리 길이의 1e-9까지 |

아음속 조건과 미끄럼 벽은 안쪽에서 재구성한 모서리 상태를 씁니다. `SupersonicOutflow`는 일부러 셀 평균을 씁니다. 나가는
유동이 초음속이면 플럭스가 유령 상태와 무관하고, 아음속 상태에 쓰이면(충격파관의 끝, 정지한 기체) 재구성한 복사본이
선형 불안정하기 때문입니다(선형화한 기법의 고유값 실수부가 h = 1/200에서 단위 시간당 약 +100이었고, h = 1/400의 Sod
끝에서 반올림 오차를 4e-3까지 키웠습니다). 셀 평균은 그렇지 않습니다.

**`SupersonicOutflow`는 기체가 나가는 곳에만 쓰세요.** 기체가 이 조건으로 들어오면 경계 삼각형의 평균이 모서리 맞은편
상태가 아니어서(분할 정사각형에서는 벽을 따라 h/3 떨어짐), 그런 면을 지나는 충격이 영역 안으로 오차를 들여보냅니다(아래 X1).
그곳에는 `SupersonicInflow`로 상태를 주세요. 결과는 그런 모서리-단계를 `extrapolated_inflow_edge_stages`에 셉니다
(경계 셀이 음속의 1e-3보다 빠르게 안쪽으로 움직일 때). 바르게 쓰면 0입니다.

**`SubsonicInflow`에서 기체가 되밀 때**(모서리를 지나 밖으로 움직여 전압·전온도에 맞는 유입 속력이 없을 때) 유입 속력을
0으로 자르고 그 모서리-단계를 `clipped_inflow_edge_stages`에 셉니다.

**이 조건들은 반사합니다.** 무반사 조건이 아닙니다. `SubsonicOutflow`에 닿은 음파는 압력 진폭이 뒤집혀 돌아오고
(반사 계수 −1, 압력 고정), `SubsonicInflow`에 닿은 음파는 `−(1 − M)/(1 + M)`(M = 0.3에서 −0.54, `p0`와 `T0` 고정)으로
돌아옵니다. 아래 B1이 둘 다 잽니다. 반사파가 빠져나가도록 경계를 충분히 멀리 두거나 충분히 오래 계산하세요.

## 입력

| 인수 | 뜻 |
|---|---|
| `mesh` | m 단위 galerkin `Mesh`, 반시계 방향 삼각형, 모든 경계 모서리에 태그 |
| `gas` | `IdealGas(heat_capacity_ratio > 1, specific_gas_constant > 0)`, 키워드로; 기본 `AIR` |
| `initial_mass_density`, `initial_pressure` | kg/m^3, Pa: 수, (T,) 배열(셀별) 또는 중심 (T, 2)의 함수 |
| `initial_velocity` | m/s: 수 두 개, (T, 2) 배열 또는 함수; 함수는 셀 중심의 점값 |
| `boundary_conditions` | {태그: 조건}, 모든 경계 태그 |
| `end_time`, `output_times` | s; 결과는 `0`, 출력 시각, `end_time`을 담음 |
| `courant_number` | (0, 1], 기본 0.5 |
| `transport_model` | None(Euler) 또는 `ConstantTransport` / `SutherlandTransport`(Navier–Stokes) |
| `riemann_solver`, `carbuncle_remedy` | `"hllc"` 또는 `"hlle"`; True 또는 False |
| `reconstruction`, `limiter` | `"linear"` 또는 `"constant"`; `"venkatakrishnan"`, `"barth_jespersen"` 또는 `"none"` |
| `max_steps` | `end_time` 전에 닿으면 ValueError |

단계를 시작하기 전에 이름 붙은 오류로 거부하는 것: 태그 없는 경계 모서리나 조건 없는 태그, 알 수 없는 조건, 0 이하의
초기 밀도나 압력, `gamma <= 1`, 모서리가 맞지 않는 주기 쌍, 문자열, 수 자리의 불리언, 살아 있는(JAX/PyTorch) 값.
조건과 기체의 물리량은 키워드로만 받습니다.

## 결과

`solve_compressible_flow_2d`는 `CompressibleFlow2DResult`를 돌려줍니다.

| 필드 | 단위 | 뜻 |
|---|---|---|
| `time` | s | (K,) 남긴 시각 |
| `cell_centroids` | m | (T, 2) |
| `density`, `pressure`, `temperature` | kg/m^3, Pa, K | (K, T) 삼각형별 |
| `velocity` | m/s | (K, T, 2) |
| `mach_number` | 1 | (K, T) |
| `density_residual` | kg/(m^3 s) | (단계 수,) 각 단계 시작의 `d rho/dt` 넓이 가중 RMS |
| `boundary_impulse_per_depth`, `boundary_tags` | N s/m, — | (B, 2) 계산 동안 각 태그로 빠져나간 운동량(미끄럼 벽에서는 벽에 걸린 압력의 시간 적분) |
| `step_count`, `first_order_cell_stages`, `first_order_cells` | — | 위와 같음 |
| `wall_edge_midpoints` | m | (W, 2) NoSlipWall 모서리 |
| `wall_traction` | Pa | (K, W, 2) 기체가 벽에 주는 면적당 힘, 압력과 점성 |
| `wall_shear_stress` | Pa | (K, W) 기체 쪽 `mu du_t/dn`, `t = (-n_y, n_x)`, `n`은 바깥 법선(아래쪽 벽이면 t = +x) |
| `inward_heat_flux` | W/m^2 | (K, W) 벽에서 기체로 들어가는 열유속 |
| `extrapolated_inflow_edge_stages`, `clipped_inflow_edge_stages` | — | 경계를 잘못 쓴 횟수(경계 조건 참조); 바르게 쓰면 0 |

배열은 읽기 전용입니다.

## 검증

사례·기준·판정은 코드보다 먼저 등록했습니다(판정을 돌리기 전에 정정 하나). 기준은 정확해입니다: 이상기체의 Riemann
문제(Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics* 4장, 테스트 안에 작성), θ–β–M 관계, Prandtl–Meyer
함수, 등엔트로피 넓이–마하 관계, Shu의 등엔트로피 소용돌이, 경계 조건의 선형 반사 계수. 독립 도구 하나, Clawpack
5.15.0(BSD-3-Clause)이 2D Riemann 문제의 저장값을 줍니다. GPL·LGPL 유동 풀이기는 돌리지도 읽지도 않았습니다.

**환경.** Linux 컨테이너, BLAS 스레드 1개, Python 3.12. 테스트: `tests/galerkin/test_compressible_flow_*.py`. 판정
대부분은 느린 테스트입니다.

| Id | 사례 | 판정 기준 | 측정 |
|---|---|---|---|
| R1 | 정렬 삼각형 1 × 0.05 띠의 Sod(Toro 시험 1), 미끄럼 벽, h = 1/100, 1/200, 1/400 | 1/400에서 L1 rel(ρ) ≤ 1.0e-2; 1/200 → 1/400 차수 ≥ 0.6; 주기 옆면에서 한 열의 같은 종류 삼각형이 1e-10 안에서 일치 | 9.1e-3, 4.9e-3, 2.7e-3; 차수 0.87; 퍼짐 1.2e-14(가장 큰 \|v\| 8.5e-3): 충족. 미끄럼 벽(보고): 퍼짐 0.26, 가장 큰 \|v\| 0.054 |
| R2 | 강한 충격(Toro 시험 3) | 끝까지 계산; 1/400에서 L1 rel(ρ) ≤ 5.0e-2; 차수 ≥ 0.5 | 0.123, 0.069, 0.044; 차수 0.65; 1/400에서 1차로 돌아간 셀-단계 363,507개: 충족 |
| R3 | 진공 근처(Toro 시험 2) | 끝까지 계산; 최소 ρ, 최소 p > 0; 1/400에서 L1 rel(ρ) ≤ 5.0e-2 | 2.1e-2, 1.1e-2, 5.8e-3; 최소 ρ 0.013, 최소 p 0.0026: 충족 |
| R4 | 흔든 비정렬 삼각형(Gmsh, h = 1/200)에서 x, y, 대각선 방향의 R1–R3 | R1 ≤ 2.0e-2; R2, R3 끝까지 계산 | R1 5.3e-3, 5.1e-3, 6.0e-3; R2 5.5e-2, 5.6e-2, 5.9e-2와 R3 1.0e-2, 1.0e-2, 1.2e-2 끝까지 계산: 충족 |
| U1 | 1/100의 R1, 단위 문제와 SI로 척도 변경(ρ × 1.2, p × 1e5, 길이 × 1e-3) | ρ, u, v, p 상대 ≤ 1e-10 | 7.8e-15: 충족 |
| W1 | 10° 쐐기로 가는 M = 2(Gmsh), t = 1.2에서 정상; 정확해 β = 39.31°, p2/p1 = 1.7066 | h = 1/160에서 평탄부 1.0 % 안, 충격 각 0.5° 안; 평탄부 오차가 세분하며 줄어듦 | 평탄부 −8.4e-5, 1.1e-5, 5.9e-6(h = 1/40, 1/80, 1/160); 각 39.45°, 39.08°, 39.25°: 충족. 1/160 실행은 다른 실행 하나와 함께 1,723 s(예산 1,800 s) |
| P1 | 10° 모서리를 도는 M = 2(Gmsh), t = 1.0에서 정상; 정확해 M = 2.3849, 팬 광선 30.00°와 14.79° | h = 1/160에서 평탄부 마하 1.0 % 안; 두 팬 광선 1° 안 | 마하 오차 5.4e-4, 6.3e-5, 4.6e-5; 1/160에서 광선 30.60°와 14.07°(1/40에서 32.55°, 11.76°): 충족. 1/160 실행은 혼자 1,775 s(다른 실행 하나와 함께 1,825 s; 예산 1,800 s) |
| V1 | 주기 10 × 10 상자를 한 주기 도는 Shu 소용돌이, n = 32, 64, 128, 정렬과 흔든 메시 | 마지막 쌍의 차수가 제한자 없이 ≥ 1.8, Venkatakrishnan으로 ≥ 1.5 | 없음: 2.25(정렬), 2.24(흔듦); Venkatakrishnan: 2.24, 2.23(n = 128에서 L1 2.5e-4): 충족. 제한자 없이 다섯 주기(보고): 5.4e-3, 유계 |
| F1 | 흔든 메시의 자유류: SubsonicInflow·SubsonicOutflow·미끄럼 벽을 지나는 30°의 M = 0.5(Gmsh); 초음속 조건을 지나는 30°의 M = 2(Gmsh); 주기 쌍을 지나는 M = 0.5와 2; 200단계 | 모든 원시 변수 ≤ 1e-12(속도는 c∞로 나눔) | 넷 모두 ≤ 1.0e-15: 충족 |
| C1 | 주기 상자(흔듦), 무작위 매끈한 상태, 244단계 | 질량·운동량·에너지 ≤ 1e-13 | 9.1e-15, 1.3e-15, 6.2e-16, 8.3e-15: 충족 |
| C2 | 미끄럼 벽으로 닫은 상자, 233단계 | 질량과 에너지 ≤ 1e-13; 운동량 변화에서 벽 충격량을 뺀 값 ≤ 1e-12 | 8.5e-15, 8.4e-15; 2.6e-16(변화 자체는 0.24와 0.12): 충족 |
| B1 | SubsonicInflow와 SubsonicOutflow 사이의 균일 M = 0.3 통로, 2,000단계; 1e-4 압력 펄스를 양 끝으로 | 1e-11까지 균일; 반사/입사가 −1(출구)과 −0.538(입구)에서 0.05 안 | 2.1e-14; −0.986과 −0.538: 충족 |
| K1 | Quirk의 홀짝 시험: 200 × 20 분할 정사각형 통로를 내려가는 마하 6 충격, 중심선 절점을 ±1e-6 h 이동 | 대책을 켜면 최대 \|v\| / 충격 속도 ≤ 1e-3 | **대책을 켜면 0.244(순수 HLLC 0.078): 등록, 미충족** |
| K1′ | K1 뒤의 두 번째 등록: 같은 시험을 400 × 20 통로에서 길이의 0.85까지, 메시 S(대각선 한 방향), A(번갈아), X(십자), P(흔듦); ±1e-6 h 흔들기 유무 쌍의 v 차이 D를 충격 속도로 나눔 | 순수 HLLC가 어느 메시에서 자람(D ≥ 1e-3, 성장 ≥ 10배); 그곳에서 처방과 HLLE는 ≤ 1e-5 | 순수 HLLC: A 7.6e-2(233배), X 3.3e-2(10배); 처방 1.5e-7과 4.5e-8, HLLE 1.1e-7과 4.3e-8: 충족; 기본값 `carbuncle_remedy=True` 유지 |
| Q1 | 가는 노즐(반각 ≤ 3°), SubsonicInflow에서 SupersonicOutflow로, h = 0.05 | 출구면 평균 마하가 넓이–마하 관계의 2 % 안 | 1.4647, 정확해 1.4674(−0.18 %): 충족 |
| X1 | 저장된 Clawpack 5.15.0 값(HLLE, 1200 × 1200)과 비교한 Lax–Liu 배치 3, 우리 쪽 n = 50, 100, 200 분할 정사각형 | n = 200에서 L1 rel(ρ) 차이 ≤ 3.0e-2; 사다리를 따라 감소 | **6.9e-2, 6.4e-2, 6.3e-2(감소): 등록, 미충족** |
| S1 | 거부와 양성 | 단계 전에 거부; 0 이하 상태는 위치와 함께 `CompressibleFlowPositivityError` | 모든 경우: 충족 |
| D1 | 반복 실행 | 비트 단위 동일 | 충족 |
| T1 | 비용, 스레드 1개 | 1/400의 R1 ≤ 120 s; 각 테스트 파일의 기본(느리지 않은) 선택 ≤ 120 s | 1/400의 R1: 혼자 84 s와 86 s(다른 실행 둘과 함께 121 s, 다섯과 함께 165 s); 각 파일의 기본 선택 ≤ 7 s(일곱 파일 25 s): 충족 |
| (a)–(f) | 주입 결함 | (a)–(e) 탐지 | (a) HLLC 별 속도 부호: 거부(R1이 끝나지 않음); (b) 제한자 무시: R2 L1 5.2e-2 > 5e-2; (c) SubsonicInflow 법선 뒤집기: F1 8.5e-2; (d) RK3 가중치: V1 발산; (e) γ − 1 대신 γ: 첫 단계에서 거부: 모두 탐지. (f) 대책 끔: K1 0.078 > 1e-3, 보고(대책을 켠 값도 기준을 넘음) |

**K1, 미충족.** 정렬된 분할 정사각형 삼각형에서는 움직이는 마하 6 충격 자체가 벽 근처에 가로 속도를 만듭니다(대각선이
만나는 위쪽 벽을 따라 충격 면이 앞서 나감). 그래서 등록한 측정은 잡으려던 홀짝 불안정을 따로 떼어 내지 못합니다.
nx = 100의 1차 HLLE도 0.075–0.09입니다. *사후*: ±1e-6 h 흔들기가 없는 같은 실행과의 차이는 대책을 켜면 충격 속도의
2.8e-7, 끄면 9.2e-8 이하라 흔들기가 자라지 않습니다. 테스트는 이것(≤ 1e-5)을 회귀 방지로 확인합니다. 혼합 플럭스는 벽
효과를 줄이지 않고 키웁니다(0.244 대 0.078).

**K1′, 처방의 기본값.** K1 뒤의 두 번째 등록으로, 기본값을 바꾸기 전에 돌렸습니다. 끝에서의 v 쌍 차이 D(흔들기 유무)를 충격
속도로 나눈 값, 첫 출력 대비 성장, 단일 실행의 최대 |v| / 충격 속도:

| 메시 | 순수 HLLC | 처방(기본) | HLLE |
|---|---|---|---|
| S, 대각선 한 방향(K1의 메시) | 4.9e-8 (0.5배); 0.100 | 4.2e-8 (1.0배); 0.371 | 2.1e-8 (0.5배); 0.077 |
| A, 번갈아 분할 | **7.6e-2 (233배)**; 0.223 | 1.5e-7 (1.1배); 0.048 | 1.1e-7 (1.2배); 0.040 |
| X, 십자 | **3.3e-2 (10배)**; 0.152 | 4.5e-8 (1.1배); 0.044 | 4.3e-8 (1.0배); 0.045 |
| P, 0.2 h 흔듦 | 7.1e-8 (0.9배); 0.055 | 4.4e-8 (1.5배); 0.096 | 4.2e-8 (1.4배); 0.062 |

홀짝 모드는 번갈아 분할과 십자 메시에서 순수 HLLC로 자라고 K1의 메시에서는 자라지 않으며, 처방이 그것을 막습니다. 그래서
처방은 기본으로 켜 둡니다. K1의 메시에서는 처방이 벽 효과를 키웁니다(0.371 대 0.100). K1의 판정은 기본 설정에서 그대로
유지됩니다.

**X1, 미충족.** 원인은 *사후*에 찾았습니다. Clawpack 자신의 해는 0.55 %까지 수렴했고(400 × 400 실행과 저장된 1200 × 1200
비교), 우리 HLLE 플럭스도 HLLC와 같은 차이를 냅니다(n = 200에서 6.1e-2). 차이는 기체가 외삽한 왼쪽·아래쪽 면으로 들어오는
곳에 있습니다. x = 0.1에서 y = 0.5를 가로지르는 정확해는 y ≈ 0.38의 충격 하나이고(Clawpack은 그렇게 나옴), 우리 해는
y = 0.28–0.64에 걸쳐 번진 평탄부입니다. 분할 정사각형에서는 경계 삼각형의 평균이 모서리 맞은편 삼각형보다 벽을 따라 h/3
떨어진 곳에 있어서, 외삽한 유령 상태가 안쪽 법선 방향으로 균일한 흐름에서도 정확하지 않습니다(직교 격자에서는 정확함).
유입이 초음속이면 플럭스는 그 유령 상태의 플럭스입니다. 옆면을 외삽한 y 방향 1D 문제는 1차에서도 2D가 되고(x에 걸친
퍼짐 2.1), 옆면이 주기면 1e-14까지 1D로 남습니다. 그 교란이 t = 0.3까지 단위 정사각형에 닿을 수 없게 옆면을 멀리 둔
영역 [−0.5, 1.5]²에서는 [0, 1]² 안의 차이가 1.6e-2(n = 50)와 8.0e-3(n = 100)입니다. 접선 방향으로 재구성한 유령 상태도,
완전히 재구성한 유령 상태도(후자는 불안정) 도움이 되지 않았습니다. 기체가 들어오는 곳에는 상태를 주세요
(`SupersonicInflow`).

**구현 중에, 판정을 돌리기 전에 고친 것**(F1과 R1의 가로 검사가 찾음):

- `SubsonicInflow`가 나가는 Riemann 불변량 대신 들어오는 `u_n − 2c/(γ − 1)`을 썼습니다. 그때 균일 M = 0.5 통로의
  선형화 기법은 h = 0.05에서 초당 +2,273까지의 실수 고유값을 가졌고(1차에서도 +49), 나가는 불변량으로는 모두 음수입니다.
- `SupersonicOutflow`의 유령 상태는 셀 평균입니다(경계 조건 참조).
- 제한자는 경계값을 꼭짓점마다 구한 뒤 셀의 세 꼭짓점에서 취합니다. 이웃 집합은 같고 일은 네 배 적습니다.

**등록과 달라진 것(판정 기준은 그대로):**

- 단위 등록부에 맞춘 이름: `initial_mass_density`(등록부는 `density`를 거부), `SupersonicInflow`의 `mass_density`와
  `prescribed_velocity`(`velocity`는 인수 이름에서 은퇴), `SubsonicOutflow(pressure)`, `Periodic(tags=(first, second),
  translation=...)`. 조건과 `IdealGas`는 물리량을 키워드로만 받고 `IdealGas`에는 기본값이 없습니다(공기는 `AIR`).
  physmat은 `heat_capacity_ratio`, `specific_gas_constant`, `total_pressure`, `total_temperature`, `end_time`,
  `courant_number`, `translation`을 더하고, `pressure`에 api 자리와 initial_ 역할을, `mass_density`에 initial_ 역할을
  더합니다. 이름을 바꾼 모듈은 비트 단위로 같은 결과를 냅니다.
- C2를 위해 결과에 `boundary_impulse_per_depth`와 `boundary_tags`를 더했습니다.
- 플럭스 합에 SciPy 희소 행렬(이미 galerkin의 의존성)을 씁니다. 등록은 NumPy만이라고 했습니다.
- 등록이 열어 둔 것을 평가 실행 전에 정함: W1과 P1의 영역·끝 시각·측정 창, 팬 광선 측정(모서리 둘레 반지름 0.4, 0.5,
  0.6의 호에서 마하 수에 맞게 늘인 정확한 중심 팬), Q1 노즐과 메시, X1 기준 격자(1200 × 1200, 890 s; 1600 × 1600은
  30분 예산을 넘음)와 우리 X1 사다리(n = 50, 100, 200; 400은 예산을 넘음), B1 측정점 방법.

테스트는 충족한 조항만 확인하고, 미충족 조항의 확인은 테스트 모음 밖에 둡니다.

**연구 실행, 테스트 모음 밖.** 테스트 모음은 싼 단계만 둡니다: W1과 P1은 h = 1/40과 1/80, V1은 n = 32 → 64(n = 128은
한 경우), K1은 nx = 100 통로, Q1은 h = 0.1, X1은 n = 50과 100, R2와 R3는 h = 1/100 → 1/200, B1은 h = 1/400. 위 표의 가장
세밀한 단계(W1, P1의 1/160; 흔든 메시와 제한자의 V1 128; K1의 nx = 200; Q1의 h = 0.05; X1의 n = 200; R2와 R3의 1/400)와 다섯 주기 V1 실행은 1단계 코드로 돌린 연구
실행이며, 숫자는 위와 같습니다.

## 한계

- 비점성만(점성·열전도·점착 벽 없음), 2D, 열량적 완전 이상기체 하나.
- 전역 시간 간격의 명시적 시간 전진. 정상 상태는 시간 전진으로만.
- 양성 보존 제한자 없음: 양성을 잃은 상태는 고치지 않고 거부합니다.
- 아음속 경계 조건은 소리를 반사합니다(위).
- `SupersonicOutflow`는 기체가 들어오는 곳에서 정확하지 않습니다(위, X1).
- 정렬된 분할 정사각형 삼각형에서 움직이는 강한 충격파는 벽 근처에 가로 속도를 만듭니다(K1).
