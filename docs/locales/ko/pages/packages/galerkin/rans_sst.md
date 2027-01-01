# k-ω SST 모델의 2D RANS

[English](../../../../../packages/galerkin/rans_sst.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.rans_sst.solve_rans_k_omega_sst_2d`는 정상 비압축성 레이놀즈 평균 Navier–Stokes 방정식을 Menter의 k-ω SST 모델로 풉니다. 2D이고 깊이 1 m당입니다.
요소, 벽, 반복은 [`galerkin.rans`](rans.md)(Spalart–Allmaras)와 같은 것을 씁니다. 문서 타입은 없습니다.

> **실험적.** 검증과 방법 개발에만 쓰고 난류 공학 결과에는 쓰지 마세요. 부를 때마다 `RansExperimentalWarning`을 냅니다. 완전 발달 채널은 1D 기준과
> 0.02 % 안에서 같습니다. 난류 평판의 c_f는 가장 고운 메시에서 공개값과 0.6 % 안에서 같지만, 반복은 알맞은 출발점에서만 수렴합니다. 박리 유동은 검증하지 않았습니다. [검증](#검증)과 [한계](#한계)를 보세요.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.rans_sst import solve_rans_k_omega_sst_2d

mesh = rectangle_mesh(2.0, 0.5, 6, 6)      # m, 공학 답을 얻기에는 너무 거침

def rise(y):                               # 벽에서 0, 1/8 m부터 1
    return np.minimum(1.0, 8 * y)

flow = solve_rans_k_omega_sst_2d(
    mesh, mass_density=998.0, dynamic_viscosity=1.0, wall_tags="bottom",
    prescribed_velocity={"left": lambda x, y: np.stack([rise(y), 0 * y], axis=-1),      # m/s
                         "top": (None, 0.0)},                                           # 대칭선
    prescribed_turbulent_kinetic_energy={"left": lambda x, y: 0.004 * rise(y)**2},      # m^2/s^2
    prescribed_specific_dissipation_rate={"left": 4.0},                                 # 1/s
    initial_velocity=(1.0, 0.0), characteristic_velocity=1.0)
print(flow.skin_friction_coefficient["bottom"], flow.wall_y_plus["bottom"])
```

## 식

모델은 Menter의 1994년 모델(*AIAA Journal* 32(8))이며, NASA Turbulence Modeling Resource(TMR)가 **SSTm**이라고 부르는 형식입니다. ν = μ/ρ,
S² = 2 S_ij S_ij이고 Ω는 와도입니다.

- 운동량: ρ (u·∇)u − ∇·(2 (μ + ρ ν_t) ε(u)) + ∇p = f, 그리고 ∇·u = 0;
- k: u·∇k = min(ν_t S², 20 β* k ω) − β* k ω + ∇·((ν + σ_k ν_t) ∇k);
- ω: u·∇ω = γ S² − β ω² + ∇·((ν + σ_ω ν_t) ∇ω) + 2 (1 − F₁) σ_ω2 ∇k·∇ω/ω;
- ν_t = a₁ k/max(a₁ ω, Ω F₂). 섞는 함수 F₁과 F₂는 벽 거리를 씁니다.

상수는 `galerkin.rans_sst.CONSTANTS`에 있습니다.

- **압력에는 2k/3이 들어 있습니다.** SSTm은 운동량 식에서 이 항을 뺍니다. 그래서 돌려주는 압력은 p + (2/3) ρ k입니다.
- **미지수는 ω가 아닙니다.** 풀이기는 g = ω^(−1/2)(`inverse_root_dissipation_rate`)를 씁니다. g는 벽에서 0이고 벽 옆에서 선형입니다. 어떤 유동에서든
  그곳에서 g = √(β₁/(6ν)) d입니다. 메시에 따라 달라지는 벽값이 없습니다. 벽에서 `specific_dissipation_rate`는 무한대입니다.
- 교차 확산의 공개된 바닥값 1e-20은 단위가 있는 숫자입니다. 여기서는 그 극한인 0을 쓰므로 모델이 단위에 따라 달라지지 않습니다.

## 경계 조건

- `wall_tags`: 미끄럼 없음, k = 0, g = 0. 벽 거리를 여기서 잽니다.
- `prescribed_turbulent_kinetic_energy`(≥ 0)와 `prescribed_specific_dissipation_rate`(> 0): 지정 속도로 유체가 들어오는 모든 태그에 둘 다 필요합니다. 없으면 호출을
  거부합니다. TMR 평판은 k = 1.125 U²/Re_L, ω = 125 U/L을 씁니다.
- 다른 경계는 자연 조건입니다. 견인력을 주지 않고 k와 ω의 플럭스가 0입니다.
- **유체가 들어오는 열린 경계**에는 주어진 분포가 없어 답이 정해지지 않습니다. 경계를 지나는 유량의 0.1 %보다 많이 이렇게 들어오면 `RansInflowWarning`이
  알립니다. 양 끝이 열린 채널 띠는 메시 대각선의 방향에 따라 0.7 % 또는 2.2 % 틀렸습니다.

## 이산화와 풀이

속도, k, g는 P2이고 압력은 P1입니다. 흐름 방향(SUPG) 안정화와 기울기 도약 벌칙은 [`galerkin.rans`](rans.md)와 같습니다. k와 g에만 있는 것은 세 가지입니다.

- **모델 항에 넣는 g**는 s exp(ln(g/s)의 P2 보간)입니다. s는 벽 거리의 선형 보간입니다. 절점값과 정확도가 g와 같고, 절점값이 양수이면 어디서나 양수입니다.
  g가 몇 배 넘게 변하는 삼각형 안에서는 P2 장 자체가 0 아래로 내려갑니다. 평판의 앞전이 그런 곳입니다.
- **흐름을 가로지르는 확산**(Codina 1993): 확산 계수는 |R| h²/(가장 큰 절점값)이고 R은 강한 잔차입니다. 경계층의 날카로운 바깥 가장자리에서 k와 g가
  넘치지 않게 합니다. 매끄러운 해에서는 h³으로 사라집니다. 거친 메시에서는 답에 보일 만큼 들어갑니다.
  삼각형 1024개인 평판에서 이 항을 빼면 c_f(0.97)이 난류가 시작되는 위치에 따라 4–6 % 낮아집니다. 아래 평판 P2와 P3에서 이 항의 몫은 재지 않았습니다.
- 점에서 k가 음수가 되는 것을 허용하고 알립니다(`minimum_k_ratio`). 생성 항과 와점성은 max(k, 0)을 씁니다.

반복은 `galerkin.rans`처럼 의사 시간 단계를 둔 Newton이며, 운동량과 k와 g의 잔차로 단계를 조절합니다. 잔차를 두 배 넘게 키운 걸음은 되돌립니다. 정규화한 잔차가 1e-8에 이르지 못하면
`RansConvergenceError`를 냅니다.

## 출발점

**반복은 출발점에 달려 있고, 나쁜 출발점에서는 실패할 수 있습니다.** 같은 메시에서 Spalart–Allmaras 유동을 먼저 풀고 거기서 출발하세요.

```python
import numpy as np
from galerkin.rans import wall_distance

def start_from(flow, nu, wall_tags, k_least, omega_least):
    """Initial fields for the k-omega SST solver from a Spalart-Allmaras flow (nu: the kinematic viscosity)."""
    def at(x, y):
        return np.stack([np.ravel(x), np.ravel(y)], axis=1)

    def fields(x, y):
        nt = np.maximum(flow.evaluate(at(x, y))["spalart_allmaras_working_variable"], 0.0)
        eddy = nt * (nt / nu)**3 / ((nt / nu)**3 + 7.1**3)                    # nu_t of the Spalart-Allmaras model
        d = np.maximum(wall_distance(flow.mesh, wall_tags, at(x, y)), 1e-12)
        k = k_least + np.maximum(eddy - nu, 0.0)**2 / (0.05 * d**2)           # as in the logarithmic layer: 0.05 = 0.3 kappa^2
        omega = omega_least + (eddy / 0.05 + 80 * nu) / d**2
        return k.reshape(np.shape(x)), omega.reshape(np.shape(x))

    return {"initial_velocity": lambda x, y: flow.evaluate(at(x, y))["velocity"].reshape(*np.shape(x), 2),
            "initial_turbulent_kinetic_energy": lambda x, y: fields(x, y)[0],
            "initial_specific_dissipation_rate": lambda x, y: fields(x, y)[1]}
```

```python
turbulent = solve_rans_spalart_allmaras_2d(mesh, ..., prescribed_spalart_allmaras_working_variable={"inflow": 3 * nu})
flow = solve_rans_k_omega_sst_2d(mesh, ..., **start_from(turbulent, nu, "wall", 0.015, 100.0))
```

`k_least`와 `omega_least`는 유입값입니다. 이 출발점에서 아래의 평판 P1과 P2가 수렴하고, 후향 계단의 가장 거친 메시도 수렴합니다. P1은 균일한 흐름에서 출발해도 111걸음에
수렴합니다. 더 고운 메시는 그 출발점으로 돌려 보지 않았습니다. 평판에서 난류가 시작되는 위치는 거친 메시에서 출발점에 따라 다를 수 있습니다. P1에는 해가 둘 있고 c_f(0.97)이 0.05 % 다릅니다. P2는 세 출발점에서 같은 해에
이르렀습니다.

## 결과

`RansKOmegaSstResult`에는 `RansSpalartAllmarasResult`의 필드가 있고, 작업 변수 대신 `turbulent_kinetic_energy`, `inverse_root_dissipation_rate`,
`specific_dissipation_rate`가 있습니다. 점검값은 세 가지입니다.

- `minimum_k_ratio`: 구적점에서 가장 작은 k를 가장 큰 k로 나눈 값;
- `minimum_g_ratio`: P2 장 g의 가장 작은 값을 그 삼각형의 가장 큰 값으로 나눈 값. 앞전 옆에서 0 아래입니다;
- `floor_active_points`: g의 안전 바닥값이 쓰인 점의 수. 0이어야 하며, 아니면 `RansResolutionWarning`을 냅니다.

## 검증

기준은 풀이기를 쓰기 전에 등록했고, 날짜가 있는 보충이 열네 개입니다. 보충은 방법을 바꿨고 한계값은 하나도 바꾸지 않았습니다.

Linux에서 배정밀도로 쟀습니다. 평판은 TMR의 것으로 단위 길이당 Re = 5e6입니다. P1, P2, P3은 삼각형이 2048, 8192, 32,768개이고 첫 꼭짓점의 가장 큰 y⁺는 4.5, 2.6, 1.5입니다.

| 검사 | 등록한 한계 | 측정 | 판정 |
|---|---|---|---|
| E1, 모델 항을 시험에 따로 적은 ω식과 비교 | 1e-12 | 1e-12 안 | 충족 |
| V1a, V1b, 제조해, n = 16 → 32: L2 차수 | u, v, k, g ≥ 2.7; p ≥ 1.8 | 2.94–3.05; p 2.35, 2.32 | 충족 |
| V1w, 벽이 있는 제조해 | u, v, k, g ≥ 2.5; p ≥ 1.8 | 3.04–3.22; p 2.01 | 충족 |
| C1과 C2, 양 끝이 열린 채널 띠, Re_τ 1000과 5200, n = 64: 평균·중심 속도와 가장 큰 k를 1D와 비교 | 0.3 % | Re_τ 1000: 대각선의 방향에 따라 +0.65 % 또는 +2.20 %; Re_τ 5200: n = 16이 수렴하지 않음 | 등록, 미충족 |
| C1p, C2p, 같은 띠를 주기 조건으로(C1 뒤에 추가) | 0.3 % | 평균 +0.014 %, 중심 +0.013 %, k 0.01 % 안; 마지막 변화 0.10 % | 충족 |
| U1, 단위 × 2^±10인 P1(길이, 시간, 질량) | 같은 걸음 수; 1e-10 | 같은 걸음 수, 비트까지 같음(앞의 두 판은 2.0e-9와 2.3e-9) | 충족 |
| U2, 단위 × 10^±3인 P1 | 같은 걸음 수; 1e-8 | 질량은 56걸음에 7.6e-9 안; 길이와 시간은 최대 3.0e-6, 56걸음 대신 56–65걸음(마지막 보충 이전의 걸음 조절로) | 등록, 미충족 |
| U3, ρ = 998과 1.2인 P1, 같은 ν | 1e-8 | 5.1e-9 | 충족 |
| N1, 모든 평판 풀이가 수렴 | 잔차 ≤ 1e-8 | 54, 26, 26걸음에 5.4e-9, 3.7e-11, 8.7e-10. 알맞은 출발점에서(아래 참고) | 충족 |
| N2, P1을 두 번 | 비트까지 같음 | 비트까지 같음 | 충족 |
| T1, P3: c_f(0.97)을 2.722e-3과 비교 | 2 % | 2.7067e-3, −0.56 %(P1 −5.30 %, P2 −1.51 %) | 충족 |
| T1b, P3: 0.5, 1.5, 1.9의 c_f를 CFL3D와 비교 | 4 % | +0.37, +0.59, +2.13 % | 충족 |
| T2, P3: 0.5, 0.97, 1.5에서 dθ/dx를 c_f/2와 비교 | 3 % | +0.61, −0.02, +0.13 % | 충족 |
| T3, P3: 0.97에서 1 ≤ y⁺ ≤ 1000의 u⁺를 CFL3D와 비교 | 3 % | 최대 0.41 % | 충족 |
| T4, 메시에서 메시로 c_f(0.97)의 변화 | 줄어듦; 마지막 ≤ 2 % | 4.00 %, 그다음 0.96 % | 충족 |
| T5, P3: 0.97에서 가장 큰 ν_t/ν를 221.4와 비교 | 5 % | 218.4, −1.36 % | 충족 |
| T6, P3: 음의 c_f 없음; 가장 작은 k를 가장 큰 k로 나눈 값 | ≥ −1e-3 | 음의 c_f 없음; 층의 바깥 가장자리에서 −6.4e-3(P1 −0.13, P2 −1.2e-2) | 등록, 미충족 |
| T7, P3: 모든 구적점에서 g > 0, 바닥값을 쓴 점 없음 | 없음 | 없음(P2에서는 앞전 옆 3점에서 P2 장 g가 0 아래) | 충족 |
| S0, Spalart–Allmaras 풀이의 결과 | 그대로 | 5개 사례에서 비트까지 같음 | 충족 |

**기준을 넘은 세 가지.** C1: 등록한 띠는 유체가 들어오는 곳의 분포를 주지 않아 답이 정해지지 않습니다. 주기 띠를 더했고 C1은 그대로 둡니다. 더 할 일은 계획하지 않았습니다. U2: 2의 거듭제곱이 아닌 단위에서는 반복이 다른 길로 가고,
장은 풀이의 허용 오차까지만 같습니다. 다음 할 일: 잔차 1e-11로 P1을 등록하기. T6: 층의 날카로운 바깥 가장자리에서 k의 P2 장이 0 아래로 내려갑니다. u가 바깥 흐름과 1 % 안에서 같은 곳이고, x = 0.01부터 유출구까지 나타나며 x = 0.4 아래에서 가장 큽니다. 앞전에서 생기는 것이 아닙니다.
메시를 줄이면 작아지고 와점성에는 들어가지 않습니다. P2의 모든 절점 k를 유입값까지 올리고 유동을 다시 풀면 c_f가 0.001 % 미만으로 바뀝니다. 다음 할 일: k를 양수로 지키는 수송 이산화를 등록하기.

**이 평판들의 출발점**은 나중에 만든 [출발점](#출발점)의 것이 아닙니다. 그것은 P3에서 시험하지 않았습니다. 여기서는 Spalart–Allmaras 유동에서 k = ν_t S/0.3, ω = S/0.3을 씁니다. 앞전까지 ω = S/0.3으로 두면 P1과 P2는
수렴하고 P3은 수렴하지 않습니다. x < 0.01에서 ω를 유입값으로 두면 P2는 같은 해로(c_f 3e-7 안), P3도 수렴하지만 P1은 수렴하지 않습니다.

**기울기 도약 벌칙은 필요합니다.** 벌칙이 없으면 평판 P2가 22걸음 대신 65걸음 걸리고(둘 다 앞의 걸음 조절로), 매끄러운 곡선 둘레로 c_f가 흩어지는 정도가 rms 0.29 %에서 1.54 %로 커집니다.

**기준값의 변형.** 풀이기는 SSTm입니다. T1의 값 2.722e-3은 세 코드의 공개된 비압축 결과를 등록할 때 외삽한 것이며, 그 결과는 «SST/SST-V»로 적혀 있습니다. T1b, T3, T5는
SST-Vm(생성 항 ν_t Ω²)으로 푼 CFL3D와 FUN3D의 결과입니다. T1b는 Mach 0.2의 압축성 결과라 약 1.2 % 낮습니다. 공개된 평판 결과에서 두 변형의 c_f 차이는 1.7e-5
이하입니다. 후향 계단에서는 재부착 길이가 3 % 다릅니다(SSTm 6.54 H, SST-Vm 6.35 H). 이 유동은 여기서 검증하지 않았습니다.

## 한계

- 정상, 평면, 완전 난류 유동만 풉니다. 천이 모델, 벽 함수, 거칠기, 열, 압축성은 없습니다. 평판에서 천이가 일어나는 위치는 수치 결과이며 예측이 아닙니다.
- 벽을 해상해야 합니다. 첫 꼭짓점은 y⁺ = 1 아래여야 합니다. 5보다 크면 `RansResolutionWarning`을 냅니다.
  벽 전단이 벽 모서리마다 번갈아 튈 때도 냅니다([RANS](rans.md#결과)).
- 후향 계단은 평판의 N1, T1, T4를 통과해야 시작하도록 등록했습니다. 관문은 열렸습니다. 등록한 세 메시 가운데 거친 두 메시는 수렴했고 재부착은 6.66 H와 6.54 H입니다. 가장 고운 메시는
  1e-8까지 수렴하지 않습니다. 계단 윗면 높이의 얇은 셀에서 반복이 멈춥니다. **그래서 계단의 기준(가장 고운 메시에서 재부착 5 % 안, 마지막 변화 2 % 이하)은 등록 기준 미충족**이며, 이 유동에 대해 아무것도 주장하지 않습니다. 다음 단계는
  계획하지 않습니다.
- Linux에서만 쟀습니다. P3은 코어 하나로 2시간과 10.4 GB가 들었고, 그 출발점인 Spalart–Allmaras 유동에 3시간이 더 들었습니다.
