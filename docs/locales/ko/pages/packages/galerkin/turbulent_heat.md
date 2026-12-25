# 2D 난류 강제 대류 열전달

[English](../../../../../packages/galerkin/turbulent_heat.md) | **한국어**

`galerkin.turbulent_heat`는 주어진 난류 유동 위에서 고체 영역과 함께(복합) 정상 열전달을 2D로, 깊이 1 m당, SI 단위로
풉니다.

```text
rho_c u . grad T - div((k + c_p mu_t / Pr_t) grad T) = Q
```

> 이 모듈이 쓰는 [RANS 유동](rans.md)처럼 **실험적**입니다. 호출마다 `TurbulentHeatExperimentalWarning`을 냅니다.
> 검증 평판의 가장 고운 메시는 벽 셀의 가로세로비가 1e4 단위(약 3e4)이고 첫 꼭짓점이 y⁺ ≈ 0.4에 있습니다. 거기서
> 마찰과 열전달이 3–7 % 높게 나옵니다. 등록 비교 T1–T3은 미충족입니다([검증](#검증) 참고).

속도 u와 와점성 μ_t는 RANS 결과(`galerkin.rans`)에서 받습니다. 그 결과는 메시 전체에서 풀어도 되고 유체 부분에서만
풀어도 됩니다. 방정식은 [`galerkin.conjugate_heat`](conjugate_heat.md)의 것에 유체 쪽 난류 전도도 c_p μ_t / Pr_t를 더한
것입니다. 결합은 강제 대류뿐입니다. 유동은 온도에 의존하지 않고 부력이 없습니다. P2 `velocity`와 `eddy_viscosity`를
가진 유동 결과면 무엇이든 쓸 수 있으므로, 같은 결합을 다른 RANS 모형도 씁니다.

```python
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.turbulent_heat import solve_turbulent_heat_2d
```

## 입력

`solve_turbulent_heat_2d(mesh, *, flow, thermal_conductivity, volumetric_heat_capacity, specific_heat_capacity,
dynamic_viscosity, prescribed_temperature, turbulent_prandtl_number=0.85, heat_source_density=None,
inward_heat_flux=None, convection=None, element_order=2, stabilization="supg")`

| 입력 | 뜻 |
|---|---|
| `flow` | `mesh` 또는 그 부분 메시(`region_submesh(mesh, ["fluid"])`)에서 푼 RANS 결과로, P2 `velocity`(m/s)와 `eddy_viscosity`(Pa s)를 가집니다. 그 밖에서는 속도와 μ_t가 0이고, 유체–고체 경계면은 미끄럼 없는 벽이어야 합니다. `wall_distance`와 `wall_shear_stress`가 있으면(`galerkin.rans`처럼) 벽 y⁺를 확인합니다. |
| `thermal_conductivity` k, `volumetric_heat_capacity` ρc_p | `conjugate_heat`처럼 스칼라 또는 `{영역: 값}`. 유체의 ρc_p를 c_p로 나눈 값이 그 밀도입니다. Spalart–Allmaras 유동(`spalart_allmaras_working_variable`)이면 유동의 것이 아닌 밀도를 거부합니다. 유동의 ρ는 μ_t = ρ ν̃ f_v1(ρν̃/μ)에서 반올림 수준으로 되찾습니다. |
| `specific_heat_capacity` c_p, `dynamic_viscosity` μ | 유체의 값. c_p μ_t / Pr_t, Prandtl 수 μ c_p / k, 벽 y⁺에 씁니다. `wall_shear_stress`가 있는 유동에서는 유동의 것이 아닌 μ를 거부합니다. 유동의 벽 전단을 μ와 그 속도 기울기의 곱에 견주면 드러납니다(k와 μ를 모두 열 배로 주면 Pr은 같지만 Stanton 수가 바뀝니다). |
| `turbulent_prandtl_number` Pr_t | 0보다 큰 상수, 기본 0.85. 0.5–2 밖이면 경고합니다. |
| `element_order` | 기본 2(`conjugate_heat`의 기본은 1). 검증 평판 M2에서 P1의 벽 열유속은 끝을 빼고도 매끈한 맞춤에서 31 %까지 벗어나고 P2는 1 %입니다(M3에서는 둘 다 흔들림: P1 5 %, P2 10 %; 평판 참고). |
| `prescribed_temperature` | `conjugate_heat`와 같되 하나가 다릅니다. 두 태그가 공유한 모서리 자유도에 다른 온도를 주고 그중 하나만 벽(모든 자유도에서 속도 0)이면 벽의 값이 그 자유도를 갖습니다. 가열 수로의 입구와 벽이 만나는 모서리가 그렇습니다. `wall_corner_dofs`가 그런 자유도를 알려 줍니다. 두 벽이 다르면 거부합니다. 유동이 들어오기만 하는 태그(입구)에는 온도를 지정해야 하며, 아니면 그 태그를 알리며 거부합니다. 온도를 지정하지 않은 채 유동의 일부가 들어오는 태그(재순환을 자르는 출구)는 들어오는 온도가 정해지지 않으므로, 유입량에서 그 몫을 담은 `InflowWithoutInletValueWarning`을 냅니다. |
| 그 밖 | `conjugate_heat`와 같음: 자유도별 온도, 열원, 들어오는 열유속, 대류(두 태그의 변이나 온도를 지정한 변의 하중은 거부), P1 또는 P2, SUPG 또는 없음. |

경고:
- `TurbulentHeatExperimentalWarning`: 호출마다.
- `TurbulentHeatPrandtlWarning`: 유체의 Prandtl 수가 검증 범위 0.7–1 밖일 때. 상수 Pr_t는 액체금속(Pr ≪ 1)에는 맞지 않고,
  물이나 기름 같은 액체(Pr ≫ 1)에는 검증되지 않았습니다.
- `TurbulentHeatResolutionWarning`: 유동의 첫 벽 꼭짓점이 y⁺ = 1보다 위일 때. 벽은 모형으로 대신하지 않고 해상하며,
  열 벽 함수는 없습니다.

## 예

호출을 보이기 위한 작은 수로입니다(벽이 너무 성겨서 풀이가 그렇게 알립니다).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.turbulent_heat import solve_turbulent_heat_2d

nu, rho, cp, pr = 1e-4, 1.0, 1.0, 0.71
mesh = rectangle_mesh(4.0, 1.0, 16, 8)                       # 벽 "bottom"과 "top", 입구 "left"
flow = solve_rans_spalart_allmaras_2d(
    mesh, mass_density=rho, dynamic_viscosity=rho * nu, wall_tags=("bottom", "top"),
    prescribed_velocity={"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)},
    prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 30 * nu * 4 * y * (1 - y)},
    initial_velocity=(1.0, 0.0))
heat = solve_turbulent_heat_2d(
    mesh, flow=flow, thermal_conductivity=rho * cp * nu / pr, volumetric_heat_capacity=rho * cp,
    specific_heat_capacity=cp, dynamic_viscosity=rho * nu, turbulent_prandtl_number=0.85,
    prescribed_temperature={"left": 300.0, "bottom": 310.0, "top": 310.0})
print(heat.largest_wall_y_plus)            # 여기서는 43.9: 이 성긴 메시는 벽이 해상되지 않았다고 경고합니다
```

## 결과

`TurbulentHeatResult`는 `ConjugateHeatResult`의 모든 필드(온도, 열량 항등식, 엔탈피 흐름)를 가지고, 그 밖에 다음을
가집니다.
- `turbulent_prandtl_number`;
- `turbulent_conductivity`: 각 삼각형 P2 점의 c_p μ_t / Pr_t, W/(m K);
- `fluid_prandtl_number`;
- `largest_wall_y_plus`;
- `wall_heat_flux` `{tag: (D,)}` W/m²: `prescribed_temperature`의 각 태그의 온도 자유도에서 영역으로 들어가는 열유속.
  반력에서 일관되게 복원합니다(태그의 경계 질량 행렬을 반력에 대해 풂). 위치는 `wall_heat_flux_points` `{tag: (D, 2)}` m;
- `wall_corner_dofs` `(C,)`: 모서리에서 벽의 값을 받은 온도 자유도(입력 참고);
- `wall_heat_flux_near_an_end` `{tag: (D,)}`: 태그의 양 끝, 곧 다른 경계(입구, 출구, 단열 벽, 다른 벽)를 만나는 곳에서
  `END_CELLS` = 3개 변 안이면 True(가열 수로의 입구 모서리에서는 P1의 복원 열유속이 부호를 바꿉니다). 거기서는 복원한 열유속이 진동합니다([평판](#평판testsgalerkintest_turbulent_heat_platepy-slow) 참고). 표시된 곳에서는 읽지 마십시오.
- `flow_density_checked`: 유동의 밀도를 되찾을 수 없으면(μ_t ≡ 0, 또는 Spalart–Allmaras 작업 변수가 없는 유동) False이며,
  이때 ρc_p / c_p를 그것과 견주지 않았습니다.

`heat_flux`는 각 무게중심의 열유속 −(k + c_p μ_t / Pr_t) ∇T입니다.

## 이산화

전도도는 장입니다. k에 c_p μ_t / Pr_t의 P2 보간을 더하되, 0 이상인 절점 값의 보간이 0 아래로 내려가는 곳에서는 값과 기울기를
함께 0으로 자릅니다. 이런 일은 μ_t가 가파르게 오르는 경계층 가장자리에서 생깁니다. 2026-12-23까지는 그곳에서 전체 전도도가
음수가 되어 온도가 범위를 벗어났습니다(경계 온도 0과 1, μ_t/μ = 30의 계단에서 1.59까지). SUPG 잔차에는 그 기울기 항 ∇k·∇T가 들어갑니다. 이 항이
없으면 제조해의 P2 차수가 3에서 약 2.2로 떨어집니다. μ_t ≡ 0이면 풀이는 `conjugate_heat`와 비트까지 같습니다.

SUPG 매개변수는 `conjugate_heat`의 것을 그대로 씁니다. 흐름 방향으로 납작한 벽 셀에서는 P2 SUPG가 온도 계단을 넘습니다([공액
열전달 한계](conjugate_heat.md#한계)). 가열 수로에서는 벽 310 K에 대해 316.36 K이고, P1은 300–310 K 안이며, 해상 경고가 이를
알립니다. 검증 평판에서는 벽 온도가 자유류의 0에서 1로 바뀌는 앞전 바로 위쪽에서 온도가 아래로 벗어납니다. M1과 M2에서 P2는
범위의 10.6과 11.2 %, P1은 4.3과 5.8 %이며(사후, 2026-12-24), 모두 앞전에서 1.1e-3 안입니다. Stanton 측정점은 x ≥ 0.5에 있습니다.

## 검증

검사는 모듈을 쓰기 전에 등록했습니다. 등록과 기준 계산은 2026-12-23의 것입니다.

### 코드 검사(`tests/galerkin/test_turbulent_heat_code.py`, `test_turbulent_heat_channel.py`)

| 검사 | 기준 | 결과 | 판정 |
|---|---|---|---|
| H1 층류 극한 | μ_t ≡ 0이 `conjugate_heat`와 1e-12 안 | 비트까지 같음(P1, P2, 고체 판 포함) | 충족 |
| H2 열수지 | 두 열량 항등식이 입력의 1e-9 안 | 충족; 속도 발산 항을 따로 보고(평판에서 입력의 −0.47 %) | 충족 |
| H3 복합 벽 | 판의 온도 낙차가 q t / k_s와 1e-6 안 | 1.1e-7 | 충족 |
| H4 단위 | L, T, M, 온도 단위 × 2^±10에서 비트 동일, × 10^±3에서 1e-8 안 | 충족 | 충족 |
| H5 제조해, 변하는 μ_t | L2 차수 ≥ 1.8(P1), ≥ 2.8(P2) | 2.01, 3.00 | 충족 |
| H6 발달 채널, 주어진 단면 | Nu가 1D 구적과 1e-3 안 | 38.5781 대 38.5790 | 충족 |
| H7 고장 주입 | c_p 빠짐, Pr_t 뒤집힘, ∇k·∇T 빠짐을 모두 잡음 | 잡음 | 충족 |

### 평판(`tests/galerkin/test_turbulent_heat_plate.py`, slow)

사례:
- RANS 평판(ν = 2e-7, M1 → M2 → M3 순차);
- 앞전부터 일정한 벽 온도;
- Pr = 0.71, Pr_t = 0.85, M3에서 x = 0.5, 0.97, 1.5, 1.9.

기준:
- Lienhard(A Heat Transfer Textbook v6.00, 식 6.111, White의 c_f 사용), 출처가 밝힌 95 % 구간 ±11 %;
- 같은 모형(SA, 상수 Pr_t)의 독립 경계층 행진 풀이(galerkin 밖에서, 격자 다섯 개, 2차). c_f(0.97) = 2.7182e-3,
  s = 2 St/c_f = 1.211–1.215.

| 검사 | 기준 | 결과(P2) | 판정 |
|---|---|---|---|
| T1 Stanton 수 | Lienhard에 ±11 % 안 | +8.5, +10.9, +11.8, +10.9 % | 등록, 미충족 |
| T2 유사 인자 s | 행진 풀이에 ±3 % 안 | +5.0, +4.3, +5.5, +3.0 % | 등록, 미충족 |
| T3 St(0.97)의 격자 수렴 | 차이가 줄고 마지막이 2 % 이하 | −5.9 %, 이어 +6.7 % | 등록, 미충족 |
| T4 열 저층 | y⁺ ≤ 2에서 T⁺ = Pr y⁺가 2 % 안 | 0.9994–1.0006 | 충족 |

- **Pr_t = 0.9:** P2의 St가 2.4–2.9 % 낮고 s는 1.210–1.245입니다.
- **가열 벽의 끝:** P1도 판정이 같습니다. 복원한 벽 열유속은 가열 벽이 단열 출구를 만나는 끝에서 진동합니다. P1은 끝에서
  한 셀 떨어진 x = 1.9에서 35 % 낮고, M3에서 끝의 세 셀 안은 거듭제곱 맞춤의 0.03–2.5배입니다. P2는 끝의 세 셀 안이 M3에서
  0.81–1.12배, M2에서 0.93–1.17배입니다(사후, 2026-12-23). **온도를 지정하지 않은 경계에서 끝나는 가열 벽의 마지막 세 셀에서는 차수와 관계없이 벽 열유속을
  읽지 마십시오.** `wall_heat_flux_near_an_end`가 그 값들을 표시합니다.
- **원인(사후, 결과를 읽은 것이며 판정이 아님):**
  - M2와, 첫 벽 간격을 5.4배로 늘린 M3에서는 평판이 행진 풀이와 맞습니다. c_f는 2.7204e-3과 2.7261e-3, St(0.97)은
    1.6496e-3과 1.6465e-3(행진 1.6480e-3), s는 1.213과 1.208입니다.
  - 벗어나는 것은 등록한 M3뿐입니다. x = 0.97에서 그 첫 벽 꼭짓점은 y⁺ ≈ 0.37에 있습니다(M2: 0.8, 간격을 5.4배 한
    M3: 2.0). 그곳 벽 셀의 가로세로비는 약 3e4이지만 M2도 약 3e4이므로, 가로세로비만으로는 맞는 메시와 맞지 않는
    메시가 갈리지 않습니다.
  - 그래서 기준을 벗어난 것은 열 모형의 방정식이 아니라 그 메시를 따릅니다. 마찰을 나눠 없앤 s도 다른 메시에서는
    행진 값으로 돌아옵니다. 그 메시에서 차이를 지는 것이 유동인지 열 풀이인지, 그리고 RANS의 격자 수렴 검사(RANS
    쪽의 T4)가 기준을 벗어난 것과의 연결은 아직 시험하지 않았습니다.
  - 다음 조치는 벽 셀의 가로세로비와 첫 간격이 M3의 c_f를 올리는지 묻는 등록 연구입니다. 유동 풀이기를 바꾸기 전에,
    후보 원인마다 가려내는 실행을 하나씩 둡니다.

- **M3에서 복원한 열유속(사후, 2026-12-23):** M3에서는 일관된 벽 열유속이 판 전체에서 두 셀 주기로 번갈아 흔들립니다. 거듭제곱
  맞춤에 대해 P2는 약 ±10 %, P1은 ±5 %입니다(M2의 P2는 끝을 빼면 1 % 안). 위의 Stanton 수는 이 값을 측정점에서 읽은 것이므로,
  M3에서는 그 흔들림을 지닙니다. M3 벽의 운동량 수지에도 같은 종류의 어긋남이 있습니다(벽 반력이 속도 기울기로 읽은 전단보다
  5–7 % 큼). 둘 다 아직 설명하지 못했습니다.

**St를 읽는 방법(사후, 2026-12-23).** 같은 해를 세 가지로 읽었습니다. (a) 등록한 대로 측정점에서 복원한 열유속, (b) 측정점에
가장 가까운 판 변 2개 또는 4개에서 적분한 열유속, (c) 판 평균을 Lienhard의 판 평균에 견준 값. M3의 P2:

| 검사 | (a) 점 | (b) 변 2개 | (b) 변 4개 | (c) 판 평균 |
|---|---|---|---|---|
| T1 St 대 Lienhard(±11 %) | +8.5 ~ +11.8 % | +1.5 ~ +4.2 % | +1.8 ~ +5.6 % | +1.8 % |
| T2 s 대 행진(±3 %) | +3.0 ~ +5.5 % | −1.8 ~ −3.3 % | −1.5 ~ −2.5 % | — |
| T3 St(0.97), M1→M2, M2→M3(줄고, 마지막 ≤ 2 %) | −6.3, +6.7 % | −3.9, +1.2 % | +2.6, −1.0 % | +1.6, +0.2 % |

P2에서 T1과 T3의 결과는 읽는 방법에 달려 있습니다. 점 읽기로는 벗어나고, 평균한 읽기로는 모두 맞습니다. T2는 변 4개 평균에서만
범위 안입니다. 위의 등록 판정은 점 읽기를 쓰며 그대로 둡니다. P1에서는 T3이 모든 읽기에서 벗어납니다.

벽 해상(W1): 등록한 M3를 기준으로 두고 첫 간격을 늘립니다.

| 첫 간격 × | 가장 큰 첫 꼭짓점 y⁺ | St(0.97), P2 | 기준 대비 |
|---|---|---|---|
| 1 | 1.17 | 1.7677e-3 | — |
| 2.7 | 3.0 | 1.6955e-3 | −4.1 % |
| 5.4 | 5.7 | 1.6465e-3 | −6.9 % |
| 10.8 | 11.3 | 1.6533e-3 | −6.5 % |
| 21.6 | 20.9 | 1.5831e-3 | −10.4 % |

늘린 경우 중 기준과 2 % 안인 것이 없으므로, 경고 문턱은 등록한 y⁺ = 1로 남습니다. 행진 풀이와 맞는 것은 오히려
5.4배와 10.8배(y⁺ 6–11)로 늘린 경우들입니다(c_f 0.4 % 안, s 1.208–1.212). 2.7배는 그 사이입니다(c_f +1.4 %, s 1.231). 21.6배(y⁺ 21)에서는 벽이 더는 해상되지 않습니다. c_f가 행진
값보다 6.5 % 높고 s는 1.094입니다.

### 처음 돌린 평판(2026-12-24)

벽 근처 처리를 이 실행보다 먼저 등록했습니다. 처리는 해상한 벽, P2, 공액 열의 SUPG 매개변수, 일정한 Pr_t이고, St는 측정점에
가장 가까운 판 변 4개에서 적분한 벽 열유속으로 읽습니다. 판정은 앞선 검사에서 쓰지 않은 두 평판에서 했습니다. 기준은 같은
모형의 독립 경계층 행진 해(격자 변화 ≤ 0.12 %)와 Lienhard입니다. 첫 꼭짓점이 level 2에서 y⁺ ≈ 0.8, level 3에서 0.37에 오도록
첫 간격을 바꿨습니다.

- ν = 1e-6(Re_L = 2e6), level 3에서 모든 기준을 충족합니다.
  - Lienhard 대비 St는 x = 0.97, 1.5, 1.9에서 −0.4, +0.4, +2.4 %이고, x = 0.5의 −3.9 %는 기록만 합니다.
  - s = 2 St / c_f는 Pr 0.71과 7, Pr_t 0.85와 0.9에서 행진 해에 대해 −0.70 ~ +0.45 % 안이며, 각각 제 Pr_t의 값에 더
    가깝습니다.
  - 세 level에 걸쳐 St(0.97)이 +2.1 %, 이어 −0.8 % 변합니다.
  - T⁺ = Pr y⁺는 0.2 % 안이고, 열수지는 1e-12입니다.
  - c_f는 행진 해보다 0.5–0.9 % 높습니다. 고른 처리가 아닌 P1은 s가 5.8–8.5 % 벗어납니다.
- ν = 5e-8(Re_L = 4e7)은 판정하지 않습니다. 가장 고운 메시에서 RANS 유동이 수렴하지 않았고(400걸음 뒤 잔차 7.4e-3),
  level 1과 2는 기록만 합니다(level 2: Lienhard 대비 St +4–9 %, 행진 해 자체가 +5–7 %; s는 −1.4 ~ +2.1 %).

### 채널

C2(완전 발달 채널, Gnielinski에 ±20 %)는 아직 돌리지 않은 연구 실행입니다. 같은 채널의 1D SA 계산은 Nu_Dh가
Gnielinski보다 16 % 높습니다. C1과 C3은 기준이 없습니다. 그 Reynolds 수에서 공개적으로 읽을 수 있는 DNS 표를 찾지
못했습니다.

## 한계

- **실험적:** 쓰는 난류 유동이 검증되지 않았고([RANS](rans.md) 참고), 호출마다 경고합니다.
- **벽 해상:** 유동의 첫 벽 꼭짓점은 y⁺ ≤ 1에 있어야 합니다. 그보다 위이면 `TurbulentHeatResolutionWarning`이 가장 큰 y⁺
  (`largest_wall_y_plus`)와 함께 알립니다. 2026-12-25까지는 이 경고가 나오지 않았습니다. Re_Dh 30,000의 수로에서 Nusselt 수는
  y⁺ 2와 15에서 1 % 안이었지만 y⁺ 29에서 8 %, y⁺ 36에서 65 % 높았습니다(Pr 0.71. Pr 7에서는 +132, +435 %. 검토에서 잼). Pr 7에서 등록 검사는
  첫 꼭짓점 y⁺ 0.37에서 충족했습니다.
- **확인한 레이놀즈 수:** 난류 평판 Re_L = 5e6(등록 평판)과 2e6(처음 돌린 평판, 모든 기준 충족)까지입니다. Re_L = 4e7에서는 가장
  고운 메시(판 끝 벽 셀의 가로세로비 약 2.4e5)의 RANS 유동이 400걸음 안에 수렴하지 않았습니다. 그 범위의 사용자는 유동
  풀이에서 `RansConvergenceError`를 받고 온도는 얻지 못합니다. 5e6을 넘는 곳은 검증되지 않았습니다.
- **온도:** 방정식에는 차이만 들어가므로 °C로 돌리면 켈빈 결과에서 273.15를 뺀 값이 나옵니다(5e-13 안). 음수 값도 그대로
  받습니다.
- **메시:** 가로세로비가 1e4 단위이고 첫 꼭짓점이 y⁺ = 1보다 훨씬 아래인 벽 셀에서는 마찰과 열전달이 3–7 % 높게
  나올 수 있습니다. 원인은 아직 밝히지 못했습니다.
- **벽 열유속:** 온도를 지정하지 않은 경계에서 끝나는 가열 벽의 마지막 세 셀에서는 읽지 마십시오(P1, P2 모두). 결과가 그 값들을
  표시합니다.
- **유체:** 상수 난류 Prandtl 수만 있고, Pr = 0.71에서 검증했습니다. 0.7–1 밖이면 경고합니다. 액체금속(Pr ≪ 1)은 범위
  밖입니다. 모형 자체도 Prandtl 수에 따라 Gnielinski 상관식에서 벗어납니다. H6의 완전 발달 수로(Re_Dh 27,698, Pr_t 0.85)에서
  정확한 1D Nusselt 수가 Pr 0.71에서 16.0 % 크고, Pr 7에서 1.3 %, Pr 100에서 18.9 % 작습니다(사후). Pr가 크면 열 저층이 점성
  저층보다 얇아서, 유동에 맞춰 해상한 메시가 그것을 해상하지 못할 수 있습니다.
- **벽:** 모형으로 대신하지 않고 해상합니다. 열 벽 함수가 없고, 첫 벽 절점은 y⁺ ≤ 1에 있어야 합니다.
- **물리:** 강제 대류뿐(부력 없음), 정상, 평면.
