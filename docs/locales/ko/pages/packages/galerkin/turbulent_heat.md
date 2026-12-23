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
inward_heat_flux=None, convection=None, element_order=1, stabilization="supg")`

| 입력 | 뜻 |
|---|---|
| `flow` | `mesh` 또는 그 부분 메시(`region_submesh(mesh, ["fluid"])`)에서 푼 RANS 결과로, P2 `velocity`(m/s)와 `eddy_viscosity`(Pa s)를 가집니다. 그 밖에서는 속도와 μ_t가 0이고, 유체–고체 경계면은 미끄럼 없는 벽이어야 합니다. `wall_distance`와 `wall_shear_stress`가 있으면(`galerkin.rans`처럼) 벽 y⁺를 확인합니다. |
| `thermal_conductivity` k, `volumetric_heat_capacity` ρc_p | `conjugate_heat`처럼 스칼라 또는 `{영역: 값}`. 유체의 ρc_p를 c_p로 나눈 값이 그 밀도입니다. |
| `specific_heat_capacity` c_p, `dynamic_viscosity` μ | 유체의 값. c_p μ_t / Pr_t, Prandtl 수 μ c_p / k, 벽 y⁺에 씁니다. |
| `turbulent_prandtl_number` Pr_t | 0보다 큰 상수, 기본 0.85. |
| 그 밖 | `conjugate_heat`와 같음: 태그나 자유도별 온도, 열원, 들어오는 열유속, 대류, P1 또는 P2, SUPG 또는 없음. |

경고:
- `TurbulentHeatExperimentalWarning`: 호출마다.
- `TurbulentHeatPrandtlWarning`: 유체의 Prandtl 수가 검증 범위 0.7–1 밖일 때. 상수 Pr_t는 액체금속에는 맞지 않습니다.
- `TurbulentHeatResolutionWarning`: 유동의 첫 벽 꼭짓점이 y⁺ = 1보다 위일 때. 벽은 모형으로 대신하지 않고 해상하며,
  열 벽 함수는 없습니다.

## 결과

`TurbulentHeatResult`는 `ConjugateHeatResult`의 모든 필드(온도, 열량 항등식, 엔탈피 흐름)를 가지고, 그 밖에 다음을
가집니다.
- `turbulent_prandtl_number`;
- `turbulent_conductivity`: 각 삼각형 P2 점의 c_p μ_t / Pr_t, W/(m K);
- `fluid_prandtl_number`;
- `largest_wall_y_plus`.

`heat_flux`는 각 무게중심의 열유속 −(k + c_p μ_t / Pr_t) ∇T입니다.

## 이산화

전도도는 장입니다. k에 c_p μ_t / Pr_t의 P2 보간을 더한 것입니다. SUPG 잔차에는 그 기울기 항 ∇k·∇T가 들어갑니다. 이 항이
없으면 제조해의 P2 차수가 3에서 약 2.2로 떨어집니다. μ_t ≡ 0이면 풀이는 `conjugate_heat`와 비트까지 같습니다.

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
- **P1:** P1도 판정이 같습니다. 그 벽 열유속은 가열 벽이 단열 출구를 만나는 끝에서 진동해, 끝에서 한 셀 떨어진
  x = 1.9에서 35 % 낮습니다. **가열 벽 끝의 마지막 몇 셀에서는 P1 벽 열유속을 읽지 마십시오.** 그 자리에는 P2를
  쓰십시오.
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

### 채널

C2(완전 발달 채널, Gnielinski에 ±20 %)는 아직 돌리지 않은 연구 실행입니다. 같은 채널의 1D SA 계산은 Nu_Dh가
Gnielinski보다 16 % 높습니다. C1과 C3은 기준이 없습니다. 그 Reynolds 수에서 공개적으로 읽을 수 있는 DNS 표를 찾지
못했습니다.

## 한계

- **실험적:** 쓰는 난류 유동이 검증되지 않았고([RANS](rans.md) 참고), 호출마다 경고합니다.
- **메시:** 가로세로비가 1e4 단위이고 첫 꼭짓점이 y⁺ = 1보다 훨씬 아래인 벽 셀에서는 마찰과 열전달이 3–7 % 높게
  나올 수 있습니다. 원인은 아직 밝히지 못했습니다.
- **P1 벽 열유속:** 단열 경계에서 끝나는 가열 벽의 마지막 몇 셀에서는 읽지 마십시오.
- **유체:** 상수 난류 Prandtl 수만 있고, Pr = 0.71에서 검증했습니다. 0.7–1 밖이면 경고합니다. 액체금속(Pr ≪ 1)은 범위
  밖입니다.
- **벽:** 모형으로 대신하지 않고 해상합니다. 열 벽 함수가 없고, 첫 벽 절점은 y⁺ ≤ 1에 있어야 합니다.
- **물리:** 강제 대류뿐(부력 없음), 정상, 평면.
