# 3D 변포화 유동(Richards 방정식)

[English](../../../../../packages/galerkin/richards3d.md) | **한국어**

`galerkin.richards3d`는 변포화 토양을 지나는 물의 흐름을 선형 사면체의 3D 메시 위에서 SI 단위로 풀며, 2D 엔진의
깊이 1 m당 값 대신 총량(m³/s, m³)을 줍니다.

```text
dW(h)/dt + div q = 0,      q = -K(h) (grad h - g_hat),      W(h) = theta(h) + S_s max(h, 0),      g_hat in R^3
```

방정식, 토양, 규칙은 2D 엔진 [`galerkin.richards`](richards.md)의 것을 `galerkin.Mesh3D` 위에 그대로 씁니다. 토양
법칙, 공기 유입형, 정지 규칙, 단계 나눔, 침출 전환은 그 문서를 읽으세요. 상수까지 같습니다. 이 문서는 3D에서
달라지는 것과 3D 엔진의 검증을 적습니다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.richards3d import ExponentialGardner, solve_steady_richards_3d

mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)                       # tags x0, x1, y0, y1, z0, z1
soil = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                          saturated_hydraulic_conductivity=1e-5)
r = solve_steady_richards_3d(mesh, soil=soil, gravity_direction=(0.0, 0.0, -1.0),
                             inward_volumetric_flux={"z1": 0.5e-5}, free_drainage=("z0",))
print(np.ptp(r.pressure_head), r.outward_flow_rate["z0"])     # uniform h = ln 0.5; 1.25e-6 m^3/s out
```

## API

```python
from galerkin.richards3d import (ExponentialGardner, VanGenuchtenMualem, RichardsConvergenceError, Richards3DResult,
                                 SteadyRichards3DResult, solve_richards_3d, solve_steady_richards_3d)
r = solve_richards_3d(mesh, *, soil, gravity_direction, time, initial_pressure_head, prescribed_pressure_head=None,
                      inward_volumetric_flux=None, free_drainage=(), seepage_face=(), specific_storage=None,
                      mass="lumped", nonlinear_solver="newton", head_tolerance=None, residual_tolerance=1e-10,
                      iteration_limit=100, step_halvings=8, seepage_passes=20, element_order=None,
                      time_integration=None, atmospheric_boundary=None, water_level_elevation=None)
```

- `mesh`: `tagged_faces`가 있는 미터 단위 선형 사면체 `galerkin.Mesh3D`(`box_mesh`, `from_mesher`, `read_msh`).
  태그는 그 면 태그이고, 태그 없는 바깥 면은 흐름이 없습니다. 토양 표는 `mesh.region_names`와 정확히 맞아야 합니다.
- `gravity_direction`: `(3,)`, 1e-12까지 단위 길이, 또는 `(0, 0, 0)`. 콜백은 2D 엔진의 형식으로 `(Q, 3)` 점과
  바깥 단위 법선을 받습니다.
- `solve_steady_richards_3d`는 경계 인자, `initial_pressure_head`(추정값), `head_tolerance`, `residual_tolerance`,
  `iteration_limit`, `continuation_steps=4`, `seepage_passes`, `element_order`, 미룬 두 키워드를 받습니다.
- **토양 클래스와 `RichardsConvergenceError`는 2D 모듈의 객체 그 자체**를 다시 내보낸 것입니다. 한 토양을 두 엔진이
  함께 쓰고, `except` 하나로 두 엔진의 수렴 거부를 잡습니다.
- **아직 없음:** `atmospheric_boundary`와 `water_level_elevation`은 키워드로 있고 `None`이 아니면 이름을 밝혀
  거부합니다. 그래서 3D로 옮긴 2D 코드는 이유와 함께 실패합니다. 둘은 이 엔진 뒤에 자체 등록을 거칩니다. 저수지는
  `seepage_face` 옆에 `prescribed_pressure_head`(`h = z_w − z`)로 고정하세요.
- 반복, 선형 풀이기(`scipy.sparse.linalg.splu`), 비선형 반복은 2D 엔진의 것입니다. `galerkin.richards.ENGINE_INTERNALS`
  (API가 아님)로 넘겨받은 그 코드가 이 모듈의 사면체 조립 위에서 돕니다.

| 필드 | 뜻 |
|---|---|
| `time`, `pressure_head`, `water_content`, `saturation` | 2D와 같음; `(S+1, N)`; 경계면 절점의 theta는 그 토양들에 대한 부피 가중 평균 |
| `darcy_flux` | 사면체 무게중심의 `(S+1, T, 3)` m/s |
| `outward_flow_rate` | `{tag: (S+1,)}` m³/s (2D: `outward_flow_rate_per_depth`, m²/s) |
| `cumulative_inflow`, `stored_water` | `{tag: (S+1,)}` m³, `(S+1,)` m³ |
| `mass_balance_residual`, `mass_balance_step_residual` | 2D와 같은 척도와 하한 |
| `iterations`, `substeps`, `seepage_passes`, `seepage_active`, `seepage_nodes` | 2D와 같음 |
| `max_flux_tag_head`, `infiltration_head`, `front_resolution`, `front_conductivity_ratio`, `warnings` | 2D와 같음(위를 향한 면: `n · (−ĝ) > 0`; 비율은 네 절점에 대해) |

`SteadyRichards3DResult`는 정상 짝이며 `balance_residual`과 `iterations`가 있습니다. 결과는 `BASIS = "3d"`이므로
`*_per_depth` 이름을 물으면 총량 필드와 그 단위를 밝히는 `AttributeError`가 납니다. 절점이
`LARGE_MESH_NODES` = 4e4개를 넘으면 `warnings`가 비용을 한 문장으로 알립니다: Newton 반복마다 직접 LU로 야코비안을
분해하며, 한 스레드에서 35937 절점일 때 반복당 약 8.5 s(등록의 비용 표)이고 절점 수보다 빠르게 늘어납니다. 반복
풀이기는 없습니다.

## 거부

2D 엔진의 거부를 면에 맞춘 것(수위를 정하는 조건이 없는 정상 몸체를 포함)에 더해:

- `Mesh3D`가 아닌 메시(2D `Mesh`에는 `galerkin.richards`를 쓰라고 알림; `QuadraticMesh3D`는 P2로 거부); 어느
  사면체에도 속하지 않는 절점이나 부피 0인 사면체가 있는 메시;
- `(3,)` 모양이 아니거나 단위 길이도 0도 아닌 `gravity_direction`;
- `mesh.tagged_faces`에 없는 태그, 또는 바깥 면이 아닌 면을 가진 태그;
- 유속·배수·침출 자료에서 한 면을 함께 가진 두 태그(`Mesh3D.check` 없이 만든 메시에서만 가능), 지정 수두 면 위의
  유속 태그, `ĝ·n < −1e-12`인 자유 배수 면;
- `None`이 아닌 `atmospheric_boundary`나 `water_level_elevation`; `element_order=2`, 어떤 `time_integration`이든;
- 자유 배수만 수위를 정할 때 배수 면이 중력으로 내보낼 수 있는 양, 곧 각 면 사면체의 토양으로 쓴 `Σ K_s (ĝ·n) A`보다
  많은 유입(`RichardsConvergenceError`, `no steady state exists: more water enters …`): 검토 뒤 고친 2D
  규칙(`b6468d3609`, E1)을 길이 대신 넓이로 씁니다. 단위 경사 시작에서 Newton이 실패하면 `h = 0`을 한 번 더 시도하고,
  거부는 두 시작을 모두 밝힙니다(E2).

나눔을 다 써도 실패한 단계는 시각을 밝히는 `RichardsConvergenceError`를 내며, 2D의 힌트(Picard는 Newton을 권함,
가파른 van Genuchten 토양은 `air_entry_head`를 밝힘, 닫힌 몸체는 얼마나 찼는지 말함)를 함께 줍니다.

## 수치 기법(2D와 다른 점)

- **저장.** 집중: `m_i W_i`는 절점 `i`에 붙은 사면체들에 대해 `vol/4`와 그 사면체 자신의 토양으로 본 `h_i`의 값을
  곱해 더한 것입니다. `mass="consistent"`: `assemble_mass_3d`처럼 `vol (1 + δ_ab)/20`.
- **전도도.** `K_T`는 사면체 네 절점 `K`의 평균(그 토양으로)이고, 유속 항은 상수 기울기로
  `K_T vol_T ∇λ_i · (∇h − ĝ)`입니다. Newton 야코비안에 `e_i dK_j/4`가 더해집니다.
- **유입 유속.** 면마다 5차까지 정확한 대칭 7점 삼각형 규칙(Dunavant). 시간에 대해서는 2D와 같은 단계 평균
  (`integral`이 있으면 정확히, 없으면 3점 Gauss–Legendre).
- **자유 배수.** 절점 `K` 보간으로 쓴 유출 `K(h) ĝ·n`: 면과 절점마다 `area/12 (2K_i + K_j + K_k)`이며, 두 풀이기
  모두 그 야코비안을 씁니다.
- **지정 수두와 침출.** 태그 면의 절점에서 2D와 같음; 고정된 행의 유량은 그 잔차의 음수이고, 그 절점을 지정하는
  태그들이 똑같이 나눕니다.
- **정지 규칙, 하한, 단계 나눔, 침출 전환, 이어 풀기, 자유 배수 기본 추정값:** 2D 엔진의 것이며, `A`는 사면체에
  대해 더하고 상수는 같습니다. 2D 모듈의 코드입니다.
- **포화 가까운 단계**(등록, [아래](#포화-가까운-단계) 참고): 2D 엔진의 Newton 단계 사상을 사면체에서 같은 규칙으로
  씁니다. `n < 2`이고 공기 유입이 없는 van Genuchten-Mualem 흙에서 정상 해석은 각 출발점에서 먼저 그것을, 그다음
  `h`에서의 단계를 시도합니다. 시간 단계는 마지막 반분에서 `h`로 실패한 곳에서만 쓰므로 전에 끝난 해석은 비트 단위로
  그대로입니다. 거부될 해석은 실패하는 단계를 먼저 마지막 깊이까지 반분하며, `iterations`는 수렴한 시도를 셉니다.
  구조 뒤 이후 단계 시도는 2D처럼 사상을 먼저 씁니다([구조 뒤 사상 먼저](richards.md#구조-뒤-사상-먼저); 관문 RS4).
- **단조성.** `box_mesh`(Kuhn) 메시에서는 어떤 간격에도 강성이 7점 M-행렬입니다. 집중 저장이면 2D 논증이 내부와
  저장 항에 대해 성립합니다. 자유 배수 면 항은 이웃의 `K`를 양의 도함수로 한 행에 넣으므로 논증 밖입니다(관문 MON2).

## 검증

어떤 엔진 코드보다 먼저 등록했습니다(연구 `openphysics-galerkin-richards3d`, 그 검토의 수정 1과 MON2에 대한
검토자의 추가 하나). 시험: `tests/galerkin/test_richards3d.py`, `test_richards3d_references.py`(REF),
`test_richards3d_injections.py`(결함 주입)가 한 스레드에서 기계의 부하에 따라 함께 31–65 s이므로, PH도 `slow`로 표시합니다(9절의 순서는 SP1, N1, PH; N1은 SY, ROT, M1과 기둥을 함께 쓰므로 남음); `test_richards3d_convergence.py`(`slow`,
702 s: PHs 230 s, TRSs 216 s, SP3s 144 + 8 s, TRTs 79 s, SP1 16 s, 2 × 2 기둥 8 s). 기준은
`tests/galerkin/richards3d_references.py`(연구에서 유도하고 REF가 검사한 Tracy형 3D 급수와 Philip 점 원천)와 2D
시험의 `richards_references.py`에 있습니다. 따로 적지 않으면 `box_mesh` uniform, `ĝ = (0, 0, −1)`, Newton, 집중
질량이며, 기둥은 정육면체 칸 하나 너비, 층은 `rectangle_mesh(a, L, n, n)`과 비교하는 `box_mesh(a, a/n, L, n, 1, n)`
입니다. L2는 격자 위 사다리꼴 가중 절점 RMS입니다. 반복 횟수는 보고만 하고 관문으로 쓰지 않습니다.

| 관문 | 검사 | 기준 | 측정 | 판정 |
|---|---|---|---|---|
| EX1 | 닫힌 1 m 상자 4³, `h = −0.5 + ĝ·x`에서 1 h × 24: Celia, `h_s` −0.02 m인 `n` 1.09 점토, 두 영역; `ĝ` 수직과 기울임; Newton과 Picard | 하위 단계 1; `max |h − h0|` ≤ 1e-12 m | 모두 하위 단계 1; ≤ 1.1e-16 m(12회) | 충족 |
| EX2 | 단위 경사, 0.5 × 0.5 × 2 m를 2 × 2 × 8로, `z1`에 0.5 Ks, `z0`에 자유 배수; −1 m에서 시작한 해석이 판정 | ≤ 1e-10 m; 유출/유입 − 1 ≤ 1e-12 | 2.0e-15 m; 8.9e-16(기본 추정값도 같음) | 충족 |
| EX2T | −2 m에서 EX2, dt 0.2 단위, 600단계 | ≤ 1e-6 m; ≤ 1e-6 | 5.1e-15 m; 4.1e-15 | 충족 |
| EX2R | x–z에서 30° 기운 `ĝ`의 EX2, `z1`, `x0`에 유속, `z0`, `x1`에 배수 | ≤ 1e-10 m | 1.8e-15 m(`K/Ks − 0.5` 8.3e-16) | 충족 |
| EX3 | 지하수면, 1 m 상자 4 × 4 × 8, Celia, `z0`에 `h = 0`, −0.5 m에서 | `max |h + z|` ≤ 1e-10 m | 4.4e-16 m | 충족 |
| FX | (a) 절점을 옮긴 상자 윗면의 5차 유속; (b) t에 대한 5차 유속, 10단계 | (a) ≤ 1e-13; (b) ≤ 1e-12 상대 | 1.8e-15; 1.8e-15 | 충족 |
| SAT1 | 포화된 단위 상자 8³, 두 영역, `x0`에 y로 바뀌는 수두, `solve_steady_heat_3d`와 비교 | 범위의 1e-10 이하; 유량 ≤ 1e-10 | 2.0e-15; 8.5e-15 | 충족 |
| SAT2 | SAT1 과도, `S_s` 1e-4, 일관 질량, 100 s × 10, `solve_transient_heat_3d`와 비교 | ≤ 1e-10; 유량 ≤ 1e-10 | 2.0e-15; 1.0e-14 | 충족 |
| PD | `*_per_depth` 이름 | `outward_flow_rate`, m³/s를 밝히는 `AttributeError` | 등록대로 | 충족 |
| TRS | Tracy형 3D 정상, n = 8, 16 | L2(16) ≤ 6e-3; max ≤ 1.9e-2 m; 차수 L2 ≥ 1.7, max ≥ 1.5; 16에서 `z1` 유입 ≤ 2.5e-3 상대, 차수 ≥ 1.7 | 1.99e-3, 6.32e-3 m; 1.86, 1.86; 1.02e-3, 1.87 | 충족 |
| TRSj | 내부 절점마다 최대 0.2칸의 제 추출로 옮긴 TRS(아래) | L2 차수(8 → 16) ≥ 1.5 | L2 7.86e-3, 2.35e-3 m, max 3.33e-2, 1.17e-2 m; 차수 1.74(max 1.51) | 충족 |
| TRSs | n = 32의 TRS(slow) | L2(32) ≤ 1.6e-3; 차수 L2 ≥ 1.85, max ≥ 1.6 | 5.12e-4 m; 1.96, 1.78 | 충족 |
| TRT | Tracy 과도, n = 8, dt τ/100 | L2 ≤ 4.8e-2(0.2 τ), 2.7e-2 m(τ) | 1.41e-2, 1.05e-2 m | 충족 |
| TRTt | dt τ/25, τ/50, τ/100; τ에서 연속 차이 | 차수 ≥ 0.9 | 0.97 | 충족 |
| TRTs | n = 12와 16(slow) | 12: ≤ 2.6e-2, 1.4e-2; 16: ≤ 1.85e-2, 9e-3 m; τ의 L2가 줄어듦 | 7.90e-3, 5.28e-3; 5.53e-3, 3.34e-3 m; 줄어듦 | 충족 |
| PH | 단위 정육면체 위 Philip 점 원천, n = 8, 16(slow로 옮김, 9절) | L2(16) ≤ 3.2e-4, max ≤ 1.5e-3 m; 차수 ≥ 1.8, 1.7; 8에서 유입 ≤ 1e-8 | 1.73e-4, 1.39e-3 m; 2.01, 1.87; 2.6e-9 | 충족 |
| PHs | n = 32의 PH(slow) | 차수 L2 ≥ 1.9, max ≥ 1.8 | 4.32e-5, 3.62e-4 m; 2.00, 1.94 | 충족 |
| REF | 3D 기준 | 방정식 잔차 ≤ 1e-8; 경계 ≤ 1e-14; x 전용 = 2D `Tracy2D` ≤ 1e-14 | Tracy ≤ 1.5e-10, Philip 2.9e-10; 충족; 충족 | 충족 |
| EQS | 포화된 층 n = 8, 2D 엔진과 비교 | 범위의 1e-10 이하; 유량 = `dy` × 2D ≤ 1e-10 | 4.7e-16; 3.8e-15 | 충족 |
| EQL | 층 8, 16, 32에서 x 전용 Tracy, 2D와 비교; 차수가 판정 | ≤ 8.2e-2, 2.25e-2, 5.8e-3 m; 차수 ≥ 1.5; L2(32) ≤ 1.6e-3 m | 2.43e-2, 9.51e-3, 2.99e-3 m; 1.67; 5.9e-4 m | 충족 |
| EQT | 층 n = 16에서 x 전용 과도, 2D와 비교 | ≤ 8.5e-2 m; L2 ≤ 1.85e-2, 9e-3 m | 3.06e-2 m; 9.2e-3, 4.5e-3 m | 충족 |
| CEL | Celia 기둥(nz = 200, dt = 600 s), 2D 띠와 비교 | 전선 50.3352 cm에서 0.1 cm 이내; 유입 4.09395 cm의 0.2 % 이내; 비율 − 1 ≤ 1e-8 | 50.3351 cm; 4.09388 cm(−1.7e-5); −6.2e-13 | 충족 |
| MON | CEL 해석 | [−10, −0.75] m 안, 1e-9 m까지 | 최소 −10 − 7.1e-15 m | 충족 |
| MON2 | 윗면 모서리 4분의 1에 0.5 Ks, 자유 배수, 4³와 2³ | [−2, 0] m 안, 1e-9 m까지 | 최소 정확히 −2; 최대 −0.213, −0.169 m | 충족 |
| N1 | SY nz = 25를 1 단위까지, Picard와 Newton | ≤ 1e-6 m; 하위 단계 1 | 2.1e-11 m; 하위 단계 1 | 충족 |
| SY | Srivastava–Yeh 기둥, nz = 25, 50 | nz = 50: 1.5e-2, 6e-3, 1.5e-3 m; 차수 ≥ 1.8 | 1.16e-2, 4.64e-3, 1.17e-3 m; 2.24, 2.01, 2.04 | 충족 |
| LAY | Gardner 두 층, nz = 20, 40, 80 | 80에서 ≤ 1e-4 m; 차수 ≥ 1.9 | 6.63e-5 m; 2.00 | 충족 |
| LAYW | nz = 80의 저류수 | ≤ 1e-4 상대 | 3.7e-5 | 충족 |
| SP1 | 라이시미터 nz = 100, 80 단위까지(9절에 따라 slow로 옮김) | 2D SP1의 (a)–(d), (d) ≤ 4e-4 m; 첫 활성 8.88 ± 0.1 단위; 바닥 네 절점 모두 활성 | 지켜짐(8.88 단위에 첫 활성, 끝에 넷 모두); 유출/유입 − 1 = 8.4e-11; 2.13e-4 m | 충족 |
| SPX | 층으로 만든 댐 40 × 1 × 24, 2D 40 × 24와 비교 | (a), (d); 항등식 결함 ≤ 8e-4; `|Q/(dy Q2D) − 1|` ≤ 1e-3 | 지켜짐; 3.8e-4; −3.3e-5 | 충족 |
| SP3 | 부분 저수지, 20 × 10 × 12 | (a), (d); 결함 ≤ 3.1e-3(값을 놓치면 기록; SP3s의 차수가 판정); BAL | 지켜짐; 1.47e-3; Q 2.660e-6 m³/s, 활성 절점 11, 전면 저수지 Q의 0.919 | 충족 |
| SP3s | 40 × 20 × 24, 그리고 20 × 10 × 12에서 α = 10, 20(slow) | 결함이 줄어듦, 차수 ≥ 1; (a), (d) | 결함 1.47e-3 → 4.17e-4, 차수 1.82; 셋 모두 지켜짐(α = 10, 20: 결함 1.56e-3, 2.31e-3) | 충족 |
| M1, M2 | 모든 과도 관문 해석 | ≤ 1e-9 | M1 ≤ 4.2e-13, M2 ≤ 6.2e-13(slow 파일의 SP1, TRTs: ≤ 1.1e-13); EX1 닫힌 상자: M1 0 | 충족 |
| BAL | 모든 정상 관문 해석 | ≤ 1e-9 | EX3 밖의 모든 해석에서 ≤ 1.2e-14 | 충족 |
| BAL (EX3) | 정지한 지하수면 | ≤ 1e-9 | **판정 불가**: 유일한 태그의 유량이 반올림 크기(6.6e-21 m³/s, `K_s` × 넓이의 7e-17)이라 비율이 그 반올림을 자기 자신으로 나눈 ±1 | **판정 불가** |
| ROT | 오일러 각 (30°, 20°, 45°)로 돌린 TRS n = 8과 SY nz = 25 | 범위의 1e-9 이하; 유량 ≤ 1e-9 | 8.9e-16, 4.1e-16; 2.7e-15, 1.5e-14 | 충족 |
| G1 | CEL과 TRS n = 8, 한 프로세스에서 두 번과 새 프로세스에서 | 비트 단위로 같음 | 같음 | 충족 |
| G2 | 위의 거부, 공기 유입 힌트, Picard 문장 | 이름 붙은 오류와 힌트 | 모두 | 충족 |
| NR | 2D 시험과 simcase의 Richards 시험; TR1(n = 16), C1, SP2(α = 5), AE7의 모든 배열 해시 | 그대로; 같음 | `richards.py`의 코드는 그대로(이름 공간 `ENGINE_INTERNALS` 하나를 덧붙임); 바꾸기 전후 네 해시가 `043989b16d`와 `b6468d3609` 두 바탕에서 모두 같음 | 충족 |

정지 상태 EX3의 수지만 판정하지 않았습니다. 물을 주고받지 않는 몸체에는 수지 비율이 없습니다(2D 문서의 RED가 M1과
M2에 대해 같은 것을 기록함). 지하수면 자체는 4.4e-16 m로 EX3를 충족합니다. 다음 조치: 유량이 `K_s` × 넓이의 반올림보다
큰 곳에서만 수지를 판정합니다(검토의 제안; 아직 등록하지 않음).

**TRSj의 추출.** 내부 절점마다 칸 크기의 ±0.2 안의 균등한 3-벡터를 각 n에서 `numpy.random.default_rng(20261224)`로 뽑아
옮깁니다. 수정 1의 "두 n에서 모든 절점에 같은 추출"은 같은 씨앗과 규칙으로 읽습니다(사후: 첫 읽기, 곧 모든 절점에 벡터
하나는 면 옆의 칸만 비틀어 차수 1.82를 주었고, Kuhn에서 벗어난 메시를 판단하지 못합니다).

**MON2의 정하지 않은 매개변수.** 등록은 `α` = 4 1/m와 0.5 `K_s`를 적습니다. `θ` 0.06–0.40와 `K_s` = 1e-5 m/s는
EX2의 값입니다. 검토자의 추가: 바닥을 닫은 같은 경우를 물이 바닥에 닿기 전 단계에 대해 보고만 합니다. 1 h 단계에서
바닥 절점은 첫 단계에 모두 0.69 m(4³), 0.72 m(2³) 오르므로 그 앞의 단계가 없습니다. 첫 단계 동안 두 해석 모두
[−2, 0] 안에 있습니다(닫힘 최대 −0.3742, −0.3776 m; 배수 −0.3742, −0.3776 m). 출구가 없는 닫힌 상자는 그 뒤 차오르며
(48 h까지 최대 +0.42 m), 가장 낮은 수두는 모든 단계에서 정확히 −2 m입니다. 이 경우에는 몸체의 중력 항도 배수 면도
아래로 넘치지 않습니다.

**시간 때문에 옮긴 것.** 등록은 기본 시험을 46 s로 추정했습니다. 측정하니 SP1을 넣고 71 s였으므로, 9절의 순서대로
SP1(16.5 s)을 slow 파일로 옮겼고, CEL 옆에 보고하는 2 × 2 기둥(8.6 s, 관문 없음)도 함께 옮겼습니다. N1과 n = 16의
PH는 옮길 필요가 없었습니다.

**2 × 2 기둥**(수정 1, 보고만, 관문 없음): 전선 50.3351 cm, 윗면 유입 4.09389 cm, M1 7.1e-14.

### 포화 가까운 단계

코드 전에 등록했고 수정 하나가 있습니다(불규칙 사면체 위 몸체 40개, 거부까지의 시간 보고). 바꾸기 전 3D 엔진은
`h`에서만 단계를 잡았고, 2D의 G2 기둥은 3D에서도 멈췄습니다. 0.9 `K_s`의 1 × 1 × 20 Kuhn 기둥에서 점토, 점토 롬, 실트
롬, 롬이 거부되었습니다(수두 갱신 189 m에서 2e3 m). 기본, Haswell, Sandybridge 커널에서 측정했습니다
(`tests/galerkin/test_richards3d_near_saturation.py`).

| 관문 | 확인 | 한계 | 측정 | 판정 |
|---|---|---|---|---|
| N1 | 0.9 `K_s`의 점토, 점토 롬, 실트 롬 기둥; 롬 | 1e-10 m 이내로 `h*`; 롬은 권고와 함께 거부 | 17, 20, 22번 반복으로 1.1e-14, 3.6e-16, 1.9e-15 m; 롬 거부 | 충족 |
| N2 | 그 셋, 6e-16 k m/s의 유속 변화 200번 | 모든 해석이 풀림; 가장 큰 반복 횟수 ≤ 가장 작은 것 + 5; 수두 1e-12 m 이내 | 모두 각각 17, 20, 22번 반복으로 풀림; 수두 퍼짐 1.4e-19, 2.0e-10, 8.6e-10 m | **등록했으나 충족하지 못함**(수두 조항) |
| N3 | 시드 정상 몸체 280개(Kuhn 메시 240, 내부 절점을 최대 0.2 h 옮긴 40), 사상이 있을 때와 없을 때 | 잃은 것 없음; 수두 1e-9 m 이내; 거부 문장 같음 | 252개 풀림(전에는 234–235); 잃은 것 없음; 최대 1.2e-13 m; 같음 | 충족 |
| N4 | 앞의 3D 관문 94개; 시드 과도 몸체 60개, 6단계, 반분 5번 | 그대로; 끝났던 곳에서 비트 단위로 같음 | 94개 통과; 53개 끝남, 모두 비트 단위로 같음; 둘 다 거부 7개, 다른 시각은 없음; 거부까지 시간의 가장 큰 비 1.25–1.84(보고) | 충족 |
| N5 | 2D G13 경우, 각각 유속 변화 20번 | 여전히 풀림 | 각각 6번 반복 | 충족 |
| NI | (a) 3D 사상 끔; (b) `h`로의 대비 제거; (c) 마지막 반분의 3D 재시도 제거 | (a) N1 실패; (b) N3가 몸체를 잃음; (c) 재시도로 끝나는 탐침 과도 해석이 거부됨 | (a) N1 시험 4개 중 3개 실패; (b) 몸체 201을 잃고 거부 문장 둘이 다름; (c) 1 × 1 × 40과 × 80, 200단계의 −3 m 점토: 거부(있으면 부분 단계 274와 221로 끝남) | 충족 |

N2의 수두 조항은 최대 1.2e-13 m/s 떨어진 유속에서의 수두를 비교했고, 정확한 수두가 유속과 함께 움직입니다. 점토 롬과
실트 롬의 변화에서 `h*` 자체가 1.99287e-10과 8.55231e-10 m 움직이고, 풀린 퍼짐은 1.99286e-10과 8.55232e-10 m입니다.
조항은 등록했으나 충족하지 못함입니다. 사후로, 모든 수두는 제 `h*`에서 3.8e-15 m 이내이며, 시험은 그것을 N1의 1e-10 m
이내로 확인합니다. 다음 조치: 등록하지 않음; 반올림 문제는 N2의 반복 조항이 맡습니다.

### 결함 주입

결함마다 엔진의 임시 사본(`richards3d_cases.injected`, 모듈 소스를 글자로 바꿔 따로 실행한 모듈; 제품 파일은
바꾸지 않음)에 넣거나, 호출자의 선택인 결함(I7, I8)은 사례에 넣습니다. I9는 기준의 결함입니다.
`tests/galerkin/test_richards3d_injections.py`가 각 배수를 검사합니다.

| Id | 결함 | 관문 | 결과 |
|---|---|---|---|
| I1 | 수두형 저장 `m_i C (h^{n+1} − h^n)/dt` | CEL의 M1 ≥ 1e6배 | M1 0.745(7.4e8배); Celia 비율 − 1 = 0.30 |
| I2 | `(0, 0, g_z)`만으로 쓴 중력 항 | EX2R ≥ 1e6배; ROT | 0.199 m(2.0e9배); TRS n = 8의 ROT 범위의 1.23 |
| I3 | 네 절점 중 셋으로 쓴 `K_T` | LAY 차수와 값 | 차수 1.11; 8.2e-4 m(기준의 8.2배) |
| I4 | 유속 하중의 면 넓이 두 배 | EX2 ≥ 1e6배 | 0.693 m(6.9e9배) |
| I5 | 바깥 법선 뒤집음 | EX2 | 거부: `z0`의 자유 배수가 중력을 거슬러 향함 |
| I6 | 집중 질량 `vol/3` | LAYW ≥ 1e3배 | 0.333(3.3e3배) |
| I7 | CEL의 일관 질량 | MON ≥ 1e6배 | 아래로 0.302 m(3.0e8배) |
| I8 | 전환 없이 `h = 0`에 고정한 침출면(처음 2 단위) | SP1 (b) ≥ 1e6배 | 4.7e8배; 첫 단계가 윗면 유속의 14.2배를 받아들임 |
| I9 | 기준의 xy 모드 감쇠율에서 `(2π/b)²`를 뺌 | REF ≥ 1e6배 | 방정식 잔차 5.1e-2(5.1e6배) |
| I10 | 요소 기울기의 y 성분을 버림 | SAT1 ≥ 1e6배 | 범위의 5.6e-2(5.6e8배) |
| I11 | 경계면 절점이 첫 사면체의 토양을 씀 | LAYW ≥ 10배 | 1.4e-3(14배) |

### 비용

한 스레드에서 측정(다른 프로세스 하나가 기계를 함께 씀): TRS n = 16 2.2 s(반복 18), TRSs n = 32 216 s(반복 20,
반복당 약 10.8 s, 대부분 LU), PHs 230 s, TRTs 79 s, 40 × 20 × 24의 SP3s 144 s, SP1 16 s. 33³ 절점 메시는
`warnings`가 비용을 알리는 크기 가까이입니다.

## 한계

- 토양과 기법에 대해 2D 문서가 적은 모든 것: 산술 평균 `K`(거친 메시에서 마른 전선이 빨리 감), 후진 오일러만,
  `n < 2`에서 포화 근처 `dK/dh` 무한(`air_entry_head`가 처방), 전선 해상도는 판단하지 않음, 강제 유속(담수 없음).
- 포화 가까운 단계는 Kuhn 메시의 기둥과 상자, 그리고 흐트러뜨린 40개에서 유속·수두·침출면이 있는 정상·과도 해석으로
  관문을 두었습니다. 0.9 `K_s`의 롬 기둥은 2D처럼 거부된 채입니다.
- 단조성은 Kuhn 메시에서 논증하고 MON과 MON2로 관문을 둡니다. 둔각 이면각이 있는 메셔 메시는 넘칠 수 있습니다.
  TRSj(모든 내부 절점을 최대 0.2칸 옮김)는 차수 1.74로 수렴합니다. Kuhn에서 먼 메시는 관문이 없습니다.
- Kuhn 메시의 상자 모서리 절점은 집중 질량과 면 가중치가 2 : 1이므로, 포화 극한 밖에서는 기둥이 정확히 1D가 아니고
  층이 정확히 2D가 아닙니다(EQL, EQT, CEL이 차이를 묶고, EQS는 정확함).
- 침출 규칙은 절점 단위이므로 3D 유출선은 메시에 따릅니다(SP3s). 침출 태그와 지정 수두 태그가 함께 가진 절점에서는
  합만 정확합니다.
- 직접 LU(`splu`)만: 33³ 절점에서 Newton 반복당 약 8.5 s이므로 약 4e4 절점을 넘는 메시는 느립니다. 이는
  `warnings`로 알리며 거부하지 않습니다.
- 대기 경계, 수위, 담수, 이방성, 이력, 내부 원천이 없고, simcase 문서 유형도 아직 없습니다.
- Tracy의 3D 자료와 Philip의 논문은 읽지 않았습니다. 두 닫힌 형식 모두 연구에서 유도하고 REF로 검사했습니다.
