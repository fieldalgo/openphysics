# 2D 정상 점탄성 유동(Oldroyd-B, Giesekus)

[English](../../../../../packages/galerkin/viscoelastic_flow2d.md) | **한국어**

`galerkin.viscoelastic_flow2d`은 점탄성 유체의 정상 비압축성 유동을 2D, 깊이 1 m당, SI 단위로 풉니다. 요소는
[`galerkin.stokes`](stokes.md)의 Taylor–Hood 삼각형(2차 속도, 1차 압력)이고, 고분자 응력은 로그 형태 형상
텐서(log-conformation)로 씁니다.

```text
rho (u . grad) u - div(2 eta_s eps(u)) - div(tau_p) + grad p = f,     div u = 0
tau_p = (eta_p / lambda) (c - I),     lambda c^nabla + P(c) = 0
Oldroyd-B: P(c) = c - I;     Giesekus: P(c) = (c - I) + alpha (c - I)^2,   0 < alpha <= 1/2
```

`c`는 형상 텐서(무차원, 대칭 양의 정부호), `c^nabla`는 그 상류 대류 미분, `eta_s`는 용매 점성, `eta_p`는 고분자
점성, `lambda`는 완화 시간, `alpha`는 Giesekus 이동도 인자입니다. 미지수는 `Psi = log c`이므로 `c = exp(Psi)`는
늘 양의 정부호입니다. `rho = 0`은 크리핑 유동입니다. 정상 상태만, 메시 전체에 모델 하나만 다룹니다.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.viscoelastic_flow2d import OldroydB, channel_inflow_conformation, solve_viscoelastic_flow

grid = rectangle_mesh(8.0, 4.0, 16, 8)                    # a channel 4 m high: left is the inlet, right the outlet
row, column = np.divmod(np.arange(16 * 8), 16)
a = row * 17 + column                                     # the corners of each cell: a, b below, d, c above
b, c, d = a + 1, a + 18, a + 17
out = (row < 4) == (column < 8)                           # diagonals that leave all four corners of the channel
triangles = np.vstack([np.where(out, [a, b, c], [a, b, d]).T, np.where(out, [a, c, d], [b, c, d]).T])
mesh = Mesh(grid.nodes, triangles, grid.boundary, grid.boundary_edges)


def profile(x, y):
    return np.stack([1.5 * (1.0 - (y / 2.0 - 1.0) ** 2), 0.0 * y], axis=-1)     # fully developed, mean 1 m/s


model = OldroydB(polymer_viscosity=0.41, relaxation_time=0.3)
inflow = channel_inflow_conformation(model, solvent_viscosity=0.59, width=4.0, mean_velocity=1.0,
                                     wall_coordinate=0.0)
result = solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
                                 prescribed_velocity={"left": profile, "right": profile, "bottom": (0.0, 0.0),
                                                      "top": (0.0, 0.0)},
                                 inflow_conformation={"left": inflow})
result.force_per_depth["bottom"], result.first_normal_stress_difference
```

## 모델과 이름

| 레코드 | 매개변수 |
|---|---|
| `OldroydB` | `polymer_viscosity` `eta_p`(Pa s, > 0), `relaxation_time` `lambda`(s, > 0) |
| `Giesekus` | `OldroydB`와 같고, `mobility_factor` `alpha`(1, `0 < alpha <= 1/2`)를 더함 |

`solvent_viscosity` `eta_s`(Pa s, > 0)는 풀이 인자입니다. **전체(영전단) 점성은 `eta_0 = eta_s + eta_p`**이고
`beta = eta_s / eta_0`입니다. 뉴턴 해석기에서 옮겨 오는 사용자는 그 해석기의 `dynamic_viscosity`를 둘로 나누어야
하며, 거기에 `eta_p`를 더하면 안 됩니다. `eta_s = 0`(상류 대류 Maxwell 모델)은 거부합니다. 아래 DEVSS-G 안정화는
용매 없이는 검증하지 않았습니다. `mobility_factor`는 무차원 Giesekus alpha이며 운반자 이동도가 아닙니다(galerkin
반도체의 `electron_mobility`는 m²/(V s)). `alpha > 1/2`에서는 정상 Giesekus 전단 응력이 전단율에 대해 단조가
아니므로 거부합니다. 풀이의 바이센베르크 수는 `weissenberg_number`로 보고합니다(아래).

## 입력

| 인자 | 뜻 |
|---|---|
| `model` | `OldroydB` 또는 `Giesekus` 레코드 |
| `solvent_viscosity` | `eta_s`, Pa s, > 0; 필수 |
| `mass_density` | `rho`, kg/m³, `>= 0`(`0`: 크리핑 유동); 필수 |
| `prescribed_velocity`, `traction`, `body_force_density`, `element_order` | [`solve_stokes`](stokes.md)와 같음; `element_order`는 2여야 함 |
| `inflow_conformation` | `{tag: c}`: 대칭 양의 정부호 2x2 상수 또는 콜백 `(x, y) -> (..., 2, 2)`, 무차원. 유입이 있는(주어진 속도가 순 유입을 나르는 변, 변의 5점 Gauss 규칙으로 `int u . n ds < -1e-9 int |u| ds`; 자기 자신을 따라 미끄러지는 벽은 유입이 아님) 모든 속도 지정 태그에 필수이고 다른 태그에는 거부. 빠진 태그는 이름으로 거부하고, 두 유입 태그가 한 꼭짓점을 서로 다른 형상 텐서로 고정하면 두 태그와 그 꼭짓점을 밝혀 거부 |
| `initial_state` | `None`(`eta_0`의 Stokes 시작 후 `lambda` 이어 풀기) 또는 같은 메시·같은 모델 클래스의 이전 `ViscoelasticFlowResult`(그 완화 시간에서 사용자가 이어 풀기) |
| `coordinate_system` | `"cartesian"`만; `"axisymmetric"`은 거부(형상 방정식의 원주 방향 항을 구현하지 않음) |

구성 방정식은 쌍곡형입니다. 형상 텐서는 유체가 들어오는 곳에만 주고 벽이나 유출에는 주지 않습니다.
`channel_inflow_conformation(model, *, solvent_viscosity, width, mean_velocity, wall_coordinate=None)`은 벽
`y = wall_coordinate`와 `wall_coordinate + width`(m; `None`은 0 m) 사이에서 주어진 평균 속도(m/s)로 x 방향
평판 Poiseuille 유동의 정확한 완전 발달 형상 텐서를 줍니다. Oldroyd-B는 닫힌 꼴, Giesekus는 정상 Giesekus 전단의
닫힌 꼴과 평균 속도의 근으로 구한 벽 전단율로 구합니다. 유체가 들어오는 자연 경계에는 형상 텐서의 유입 조건이
없으므로, 풀이 뒤 속도를 지정하지 않은 모든 외부 변(견인력 태그, 또는 조건이 없어 응력이 0인 변) 중 한 꼭짓점이나 변의 5점 Gauss
점에서 `u . n < 0`인 것은 이름으로 거부합니다(`ValueError`). 음수는 `-1e-12 max |u|`보다도, 하중의 반올림 바닥 `100 eps sum |load| / eta_0`(체적력과 견인력)보다도 작다는 뜻이므로, 위가 응력 없는 끝인 채 중력 아래 정지한 유체는 반올림 크기의 속도 때문에 거부되지 않습니다(사후; 단위 상자에서 셀 4 x 4부터 64 x 64까지 바닥은 가장 큰 반올림 역류의 460~13,700배).
속도도 견인력도 주지 않은 유출 변은 용매와 고분자 응력을 합친 `sigma n = 0`인 응력 없는 끝이며, 유동이 그대로 이어지게 하는 조건이 아닙니다. 완전 발달 채널 유동은 이 조건을 만족하지 않으므로, 그런 유출구에서 채널 높이 하나쯤 안쪽부터 속도가 그 유동에서 벗어납니다. 길이 4 H인 Oldroyd-B 채널(`eta_s = eta_p`, 벽 바이센베르크 수 1.8, 셀 32 x 8과 64 x 16)에서 마지막 채널 높이 안의 속도는 최대 속력의 22 %만큼 벗어나고, x = 3 H 앞에서는 0.08 % 안입니다. 벽 바이센베르크 수 0.01에서도 그곳은 18 % 벗어납니다. 유출 속도 분포를 주거나, 유출구를 관심 영역보다 채널 높이 하나만큼 더 멀리 두십시오.

JAX, PyTorch 값은 거부하고(`TypeError`), 문자열 물리량도 거부합니다.

## 풀이

이산화(등록): 속도와 압력은 Taylor–Hood P2/P1이며, 36점 규칙, 경계 조건, 게이지, inf-sup 거부는 `galerkin.stokes`와
같습니다. `Psi`는 연속 P1(세 성분)에 SUPG를 쓰고, `tau_s = ((2 |u| / h)^2 + lambda^-2)^(-1/2)`는 삼각형마다
(`|u|`는 무게중심의 속력, `h`는 가장 긴 변) 정하며 한 Newton 단계 안에서 고정합니다. DEVSS-G: `grad u`의 연속 P1
사영 `G`(네 성분)와 더한 점성 `eta_a = eta_p`를 운동량 방정식에 `int 2 eta_a eps(u):eps(v) - int eta_a (G +
G^T):grad v`로 넣고, 구성 방정식에서는 `grad u` 대신 씁니다. 정상 로그 형상 방정식은 다음 닫힌 꼴로 씁니다.

```text
u . grad Psi = Dlog(c)[G c + c G^T] - S(Psi) / lambda
S = I - exp(-Psi)  (Oldroyd-B),   그리고 Giesekus는 alpha (exp(Psi) - 2 I + exp(-Psi))를 더함
```

(`c`의 서로 교환하는 거듭제곱에 대해 `Dlog(c)[c^k] = c^(k-1)`.) `Dlog(exp Psi)[H]`는 대칭 2x2 행렬의 스펙트럼
사영으로 `Psi` 자체에서 씁니다. `grad u`의 고유분해가 없고, 같은 고유값을 지나도 매끄러우며, `exp(Psi) - I`와
`exp(-Psi) - I`는 상쇄 없이 계산합니다(고유값 반간격 제곱의 급수).  자연(견인력) 경계에는 전체 응력 `-p I + 2 eta_s eps(u) + tau_p`와 DEVSS-G 항이 걸립니다. `Psi`는 유입 태그의 유입 변(순 유입이 있는 변)들의 모든 P1 꼭짓점(벽과 공유하는 모서리 포함)에서만 강하게(Dirichlet) 고정하며(벽이나 유출이 같은 태그에 있어도 그곳에는 고정하지 않음), 그 꼭짓점에서는 구성 방정식도 SUPG도 작용하지 않습니다.

결합계는 정확한 행렬을 쓴 Newton 방법으로 풉니다. 선형·쌍선형 항은 해석적 블록, `Psi`의 점별 행렬 함수는
복소 단계 미분(반올림까지 정확; 함수가 해석적)입니다. 정규화 잔차가 `1 - 1e-4 s`배로 줄지 않으면 단계를 반으로
줄입니다(최대 10번). Stokes 시작에서 `lambda` 이어 풀기: 단계 `lambda k / 4`, `k = 1..4`; 실패한 단계는 간격을
반으로 줄여 `lambda / 64`까지; 단계마다 Newton 최대 30번, 잔차를 0.9배보다 덜 줄이는 단계가 5번 이어지면 그
단계를 멈춥니다. 고정한 유입 `Psi`는 단계를 따라갑니다. 허용 오차는 정규화 잔차 `1e-10`입니다. 운동량, 연속,
게이지, 구성 방정식 행, `G` 사영을 각각 자기 척도(항 절댓값의 합)로 나누고 가장 큰 비를 씁니다. 선형 풀이는
희소 LU에 정밀화 두 번입니다. SuperLU의 COLAMD 순서와 부분 피벗을 쓰고, 미지수 20,000개부터는 메시의 중첩 분할 순서로 행을
바꾸지 않고 분해합니다. 뒤의 것은 정밀화한 단계의 후방 오차가 모든 행에서 `1e-13` 이하일 때만 쓰고, 아니면 앞의 것으로 다시 풉니다.
수렴에 가까워지면 마지막 분해를, 그것으로 정밀화해 같은 오차에 이르는 동안 다시 씁니다.
응력 척도 `eta_p / lambda`가 아주 크면(점도가 매우 높은 유체의 마이크로미터 유로, 아주 짧은 완화 시간) COLAMD 분해가 첫 단계에서
실패할 수 있습니다. 그때 미지수 20,000개 미만의 메시는 거절되고("did not converge from the Stokes start") 더 촘촘한 메시는 풀립니다.

적어도 한 단계가 수렴한 뒤 Newton이 실패하면 `ViscoelasticConvergenceError`(`RuntimeError`)가 **높은
바이센베르크 수 문제**를 밝힙니다. 그 메시에서 그 바이센베르크 수의 정상 해가 없거나 풀리지 않을 수 있다는
뜻입니다. `history`(모든 정규화 잔차), `stages`(시도한 완화 시간), `last_converged_relaxation_time`을 지니며 부분
결과는 돌려주지 않습니다. 첫 단계부터 실패하면 같은 오류를 평범한 메시지로 냅니다.

**비용.** Newton 단계 하나에 결합계 희소 LU가 많아야 하나 들고, 첫 분해를 받아들이지 못한 단계에서만 둘 듭니다. 한 스레드에서 Stokes 시작부터 푼 측정(Oldroyd-B, Wi 0.3,
Newton 23~24단계): 원기둥 메시 C1(삼각형 3,154개)은 26초, 0.4 GB; C2(10,040개)는 90초, 1.2 GB; C3(23,071개)는 3.5분,
2.8 GB. COLAMD 순서만 쓰면 58초, 3.9분, 14.7분이고 마지막은 3.6 GB였습니다. 장은 5e-15까지 같습니다. 직접 풀이로는 삼각형 약 30,000개가 실용 한계입니다.

## 결과

`ViscoelasticFlowResult`(고정, 읽기 전용 배열, `.units`):

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `mesh`, `model` | | 푼 메시의 사본; 모델 레코드 |
| `velocity`, `edges`, `pressure` | `StokesResult`와 같음 | m/s, 노드 쌍, Pa |
| `conformation`, `log_conformation` | `(N, 2, 2)` | 1, 꼭짓점의 `c`와 `Psi` |
| `polymer_stress` | `(N, 2, 2)` | Pa, `tau_p` |
| `first_normal_stress_difference` | `(N,)` | Pa, `tau_p,xx - tau_p,yy` |
| `velocity_gradient_projection` | `(N, 2, 2)` | 1/s, `G`(`[c, d] ~ du_c/dx_d`) |
| `volumetric_flow_rate_per_depth`, `wall_shear_stress` | dict | `StokesResult`와 같음; 벽 응력은 용매와 고분자의 합 |
| `force_per_depth` | `{tag: (2,)}` | N/m, 완전한 이산 운동량 잔차의 일관 반력에서 얻은, 속도 지정 태그마다 유체가 주는 힘 |
| `devss_force_per_depth` | `{tag: (2,)}` | N/m, `force_per_depth` 중 DEVSS-G 항의 몫 |
| `weissenberg_number` | float | 1, `lambda` 곱하기 적분점의 최대 전단율 `sqrt(2 eps:eps)` |
| `newton_residuals`, `iteration_count`, `continuation` | | 모든 정규화 잔차, 그 수, 푼 완화 시간(s) |

**힘에는 DEVSS-G 항이 들어 있습니다.** 일관 반력은 `eta_a (2 eps(u) - (G + G^T))`를 포함하며, 이 항은 `G = grad
u`인 극한에서만 0입니다. `devss_force_per_depth`가 그 몫을 보고합니다. 원기둥 메시에서는 끌림 약 120–132 N/m 중
최대 0.018 N/m입니다(C1, Wi 1e-6; C3에서 0.003).

## 검증

2026-12-23에 미리 등록했고 개정 세 번(A1–A10; 개정 2는 V2 속도, 개정 3은 V8, V1 (a), V1 (b), V2와 주입 점검)을
거쳤습니다. 기준은 나중에 느슨하게 하지 않으며, 놓친 기준은 그 판정을 유지하고, 관련 결과를 본 뒤 정한 것은
"사후"로 표시합니다. Linux, Python 3.12.3, 한 스레드, `OPENBLAS_CORETYPE=Haswell`(고정한 값은 SkylakeX에서도). 실행 열은 각 기준을 마지막으로 돌린 커밋과 날짜입니다. 원기둥 기준은 2026-12-24에 경우별로 나눈 파일로 다시 돌렸으며, 각 경우를 앞 Wi의 결과에서 잇지 않고 해석기의 시작에서 풀었습니다(방법의 변경, 사후 기록; 모든 K가 상대 4e-13 안에서 같음).

| 기준 | 확인 | 결과 | 실행 |
|---|---|---|---|
| V1 (a) | Oldroyd-B 채널, lambda = 1e-6 s, ny 16: 속도와 압력이 eta_0의 `solve_stokes`와 1e-10 안 | 속도 5.2e-11, 충족; 압력 1.16e-8, **등록했으나 미충족**(정확한 출구 견인력의 tau_p,xx에 든 P1 Psi 오차, O(Wi h²)) | 이 헤드(dc7424ca), 2026-12-23 |
| V1 (a), 개정 3 | 같은 조건, lambda = 1e-8 s, ny 32 | 속도 2.5e-11, 충족; 압력 5.47e-10, **등록했으나 미충족**(lambda와 함께 줄지 않음: 유입을 c로 주므로 입구의 log c에 약 1e-16의 반올림 오차가 남고 eta_p/lambda가 이를 키움; 사후로, 유입에 정확한 log c를 주면 1.19e-10으로 줄지만 여전히 문턱 위이며, lambda 1e-6에서는 변하지 않음) | 이 헤드(dc7424ca), 2026-12-23 |
| V1 (b) | 원기둥 C1: d(Wi) = max \|u(Wi) − u(1e-6)\| / max \|u(1e-6)\|, Wi 1e-4, 1e-3, 1e-2; 기울기 ≥ 1.8, d(1e-4) ≤ 1e-8 | d = 8.1e-6, 8.2e-5, 8.1e-4, 기울기 1.00, **등록했으나 미충족**(이탈이 O(Wi), 계수 0.081) | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V1 (b), 개정 3 | Wi 1e-3과 1e-2 사이 기울기 ≥ 1.8; a = d(1e-4)/1e-4가 C1에서 C2로 줄어듦 | 기울기 0.997, **등록했으나 미충족**; a = 0.0811(C1), 0.0793(C2): 줄어들며 h^0.02(h는 원기둥 표면 변 길이 2πR/95, 2πR/240) | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V1 (c) | C3: K(0.01)/K(1e-6) − 1이 [−3e-4, −0.5e-4] 안 | −1.83e-4, 충족 | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V1 (e) | 덮개 공동, Wi 1e-6, n = 8, 16, 32: `solve_stokes`에 대한 e(n)이 줄고 마지막 차수 ≥ 1.8 | 4.35e-7, 8.71e-7, 1.74e-6(차수 −1.0), **등록했으나 미충족**: 이 기준의 전제(개정 1: P1 응력 극한이 Taylor–Hood Stokes와 다름)가 이 구현에서는 성립하지 않습니다. eta_a = eta_p와 대칭 DEVSS-G 항에서는 P1에서 Psi = lambda (G + G^T) + O(lambda²)가 G 항을 상쇄하므로 Wi → 0 극한은 O(Wi)까지 Taylor–Hood Stokes 해입니다. 남는 것은 덮개 모서리의 O(Wi) 이탈로 1/h처럼 커집니다(사후 분석) | 이 헤드(dc7424ca), 2026-12-23 |
| V1 (e), 원기둥 보고 | C1, C2, C3에서 K(1e-6)와 `solve_stokes`의 K | 132.19419 / 132.19419, 132.33261 / 132.33261, 132.34477 / 132.34477(상대 1e-11까지 같음) | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V2 | Oldroyd-B 채널, Wi_wall 0.5, 2, 5, rho 0과 10, ny 8–32(개정 2): e_u가 줄고 마지막 차수 ≥ 1.8, e_u(32) ≤ 3 e_I(32); N1 ≤ 3 e_I, 줄고 차수 ≥ 1.8; 개정 3: N1, e_u ≤ 1e-2와 압력 e_p(32) ≤ 3 e_I(32), ≤ 1e-2, 줄어듦 | e_u(32) 2.1e-6, 6.3e-5, 2.2e-4(차수 2.4, 2.1, 2.1; e_u / e_I ≤ 0.03); N1 7.2e-4, 6.7e-4, 1.0e-3; e_p(32) 2.0e-4, 5.2e-4, 3.4e-3; 충족(개정 2: 검토자가 블라인드 값을 본 뒤 정한 문턱이며, A2 수치는 1차원 시제품에서 나와 철회됨) | 이 헤드(dc7424ca), 2026-12-23 |
| V3 | Giesekus 채널, alpha 0.1, 0.3, 0.5, Wi_wall 0.5, 2, 5, beta 0.59와 1/9, ny 32: 속도와 유량 ≤ 1e-4, 벽 전단 ≤ 1e-3, N1과 N2 ≤ 3 e_I, 모두 줄어듦 | 18경우 중 15 충족; **등록했으나 미충족**: alpha 0.1, Wi 0.5, N2 4.64e-3 > 3.51e-3(beta 0.59), 5.01e-3 > 3.29e-3(beta 1/9); alpha 0.1, Wi 5, beta 1/9, 속도 2.13e-4 > 1e-4(alpha 0.1에서 N2는 작고 N2/N1 ≈ −alpha/2; 속도 오차는 차수 2.1로 줄어듦) | 이 헤드(dc7424ca), 2026-12-23 |
| V4 | 평면 신장 패치, Oldroyd-B lambda e 0.1, 0.25, 0.45, Giesekus alpha 0.3에서 0.25, 1, 4: c와 u가 1e-12 안 | ≤ 5.7e-15와 ≤ 6.7e-16, 충족 | 이 헤드(dc7424ca), 2026-12-23 |
| V5 | 중심 차분에 대한 Newton 행렬(서로 다른, 거의 같은, 같은 고유값), ≤ 1e-6 | ≤ 2.0e-10, 충족 | 이 헤드(dc7424ca), 2026-12-23 |
| V6 (a) | C3 끌림 대 Knechtges 외(2014) M5, ≤ 1e-3(Wi 0.7에서 2e-3) | Wi 0.1, 0.3, 0.5, 0.6, 0.7에서 1.6e-4, 9.2e-5, 4.6e-4, 5.2e-4, 2.8e-4, 충족 | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V6 (b) | 성긴 쪽이 2e-4 아래가 아니면 모든 Wi에서 오차가 C1 → C2 → C3로 줄어듦 | Wi 0.1, 0.3, 0.6, 0.7 충족; Wi 0.5 **등록했으나 미충족**(C2 4.10e-4, C3 4.62e-4) | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V6 (c) | C1, Wi 0.3, 5e-3 안 | 4.6e-5, 충족 | 이 헤드(dc7424ca), 2026-12-23 |
| V7 | C3의 Giesekus 원기둥 대 Becker 외(2023) 표 3, M3, ≤ 1e-3(Wi 0.7에서 2e-3); beta = 0.59는 그 5.1.1절에서 확인 | alpha 0.01: 1.8e-4, 3.1e-5, 2.3e-4, 2.2e-4; alpha 0.1: 1.5e-4, 1.1e-4, 7.8e-5, 5.2e-5(Wi 0.1, 0.3, 0.5, 0.7); 등록한 rho = 0에서 충족. Becker 외는 rho = 1 kg/m³를 썼으며 이는 조건의 차이입니다; 사후로, 같은 이어 풀기를 rho = 1 kg/m³로 하면 Wi 0.1, 0.3, 0.5, 0.7에서 K가 1.8e-3, 2.4e-3, 2.9e-3, 3.2e-3(alpha 0.01), 1.6e-3, 7.2e-4, 2.5e-4, 8.7e-5(alpha 0.1)만큼 커져 출판값에서 멀어집니다 | rho = 0 기준과 사후 rho = 1 kg/m³ 실행: 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V8 | 4:1 수축, beta 1/9, 반 영역 삼각형 ≤ 30k, Niethammer 외 M5 대비 L_c 0.02 안(Wi 1.5에서 0.03), 감소; 길이 점검 ≤ 0.005 | 개정 3(상류 수평 벽에서 L_c; 값을 본 뒤 정의를 바꿈): 정의 점검(뉴턴, `solve_stokes`) 1.496; Wi 0.5, 1.0, 1.5에서 L_c 1.446, 1.368, 1.274(참고값 1.445, 1.367, 1.275), 감소; 길이 점검 0.0018; 충족. 등록한 수직 벽에서는 2.981, 2.958, **등록했으나 미충족**(출판 길이에 맞지 않는 벽). 참고값은 Re = 0.01, 여기서는 rho = 0 | 이 헤드(dc7424ca), 2026-12-23–2026-12-24; 정의 점검과 L_c 네 값은 마지막 자리까지 그대로; 길이 점검의 기본 영역 Wi 1.0 L_c가 2.1e-14 움직임(1.367512140819827에서 1.3675121408198063으로, 반올림), 1.5배 영역은 그대로, 차 0.0018 그대로 |
| V9 (a) | C1, 목표 Wi 3.0: 높은 바이센베르크 수 문제를 밝히며 실패한 단계에서 오류, 마지막 수렴 < 3.0 s | 거부; 마지막 수렴 1.828 s, 실패한 단계 1.875 s; 충족 | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V9 (b) | 보고: lambda e = 0.75, 유입 I의 신장 패치 | 수렴; 최대 c_xx 19.08 | 이 헤드(dc7424ca), 2026-12-23 |
| V9 (d) | C2가 Wi 0.7에서 수렴, K가 117.3157의 5e-3 안 | 117.2607(4.7e-4), 충족 | 2026-12-24, ca918f8f 위, 경우별로 나눈 파일(각 경우를 해석기의 시작에서); 해석기 파일은 이 헤드에서도 같음; 값은 상대 4e-13 안에서 그대로 |
| V10 | 블라인드 scikit-fem 구현, 같은 메시와 규칙, ≤ max(1e-9, 10 바닥값): Giesekus 채널; Oldroyd-B 원기둥 C1, Wi 0.3 | 채널: 속도 4.1e-6, 압력 1.1e-4, Psi 8.2e-6; 원기둥: 1.6e-3, 1.1e-3, 3.3e-3(끌림 2.3e-5); **등록했으나 미충족**: 등록이 DEVSS-G 형식을 열어 두었고, 블라인드 코드는 기울기 형식 eta_a (grad u − G):grad v, 이 엔진은 대칭 형식을 씀 | 이 헤드(dc7424ca), 2026-12-23 |
| V10b(사후) | 약형식을 정한 뒤 대칭 형식으로 푼 블라인드 기록과 같은 비교 | 채널 1.5e-15, 4.4e-14, 4.0e-15; 원기둥 4.9e-13, 2.1e-12, 3.1e-12(끌림 5.3e-15); 충족 | 이 헤드(dc7424ca), 2026-12-23 |
| A5 | 역류가 있는 견인력 경계를 이름으로 거부 | 충족 | 이 헤드(dc7424ca), 2026-12-23 |

V10 채널 메시에서 안정화의 요소 크기 h를 고르는 방식이 해를 압력에서 최대 1e-4(로그 형상 텐서에서 5e-4)까지
움직이며, 이는 이산화 오차의 일부입니다.

**끌림 중 DEVSS-G 몫**(A8): C1에서 Wi 1e-6일 때 0.018 N/m, Wi 0.7일 때 −0.026; C3에서 Wi 0.3일 때 0.0011, Wi
0.7일 때 −0.0048(끌림 117–132 N/m 중).

**주입**(각각 스크래치 사본에서 한 번; 개정 3이 j5, j6, j9, j10에 직접 점검을 더함):
| 주입 | 돌린 기준 | 결과 |
|---|---|---|
| j1 회전 항 제거 | V2 | 여섯 경우 모두 실패(속도 차수 0.01) |
| j2 tau_p 절반 | V2 | 여섯 모두 실패(N1 오차 0.5) |
| j3 exp(±Psi) − I를 그냥 exp로 | lambda 1e-6과 1e-8의 V1 (a) | 둘 다 실패: Newton이 잔차 바닥 1.7e-11, 2.0e-9에서 멈춤 |
| j4 Giesekus 항 절반 | V3 | 18경우 모두 실패 |
| j5 SUPG 제거 | 직접 점검; V6 (c) | 직접 점검 실패(구성 방정식 잔차 0.65); V6 (c)는 구별 못 함(7.0e-5) |
| j6 DEVSS-G 제거 | 직접 점검 | 실패(운동량 잔차 0.36); V8은 비용 때문에 이 주입으로 돌리지 않음 |
| j7 행렬 함수 접선 제거 | V5 | 넷 모두 실패 |
| j8 원기둥 유입 형상 텐서를 I로 | V6 (c) | 구별 못 함(끌림이 1e-12까지 그대로: 입구가 14 R 상류) |
| j9 표면 적분 힘 | 직접 점검; V6 (c) | 직접 점검 실패(3.0e-3); V6 (c)는 구별 못 함(1.7e-3 < 5e-3) |
| j10 이어 풀기 끔 | 직접 점검 | 실패(단계 (lambda,)); Wi 0.7의 V6은 이 주입으로 돌리지 않음 |
| j11 마지막 반복값 반환 | V9 (a), V9 (b) | V9 (a) 실패(오류 없음); V9 (b)는 구별 못 함(수렴함) |
| j12 저장 기록의 값 하나를 1e-7 바꿈 | V10, V10b | 기록 해시가 거부; 해시를 다시 계산하면 V10b는 실패, 고정한 V10은 통과 |
| j13 단계 반감 없음 | V9 (d) | 구별 못 함(Wi 0.7까지 이어 풀기에서 실패한 단계 없음) |

시험은 `tests/galerkin/test_viscoelastic_flow2d_*.py`, `test_log_conformation.py`,
`test_crosscheck_skfem_viscoelastic_flow2d.py`이며 원기둥, 수축, V7 시험은 느린 시험입니다. 기준을 충족하지 못하면
시험은 "등록했으나 미충족"을 기록하고 측정값을 고정합니다(사후로 표시).

## 한계

- **정상, 평면, 단일 모드.** 비정상(기동) 유동, 축대칭·3D 형식, 다중 모드, PTT, FENE-P, UCM(`eta_s = 0`), Giesekus
  `alpha > 1/2`, 온도 의존, 자유 표면, 불연속 응력 요소는 없습니다.
- **높은 바이센베르크 수 문제.** 원기둥에서 Wi 약 0.7 위로는 어떤 출판 연구에서도 후류 응력이 메시 수렴하지 않고,
  약 0.9–1.0 위로는 정상 해를 찾지 못했습니다. 해석기는 수렴하지 않은 상태를 돌려주는 대신 거부합니다. 성긴
  메시는 그래도 정상 해가 없는 곳에서 정상 상태로 수렴할 수 있습니다.
- **Wi 0.9–1.0 위의 수렴은 해의 증거가 아님:** Newton은 그곳에서도, 특히 성긴 메시에서, 출판 연구가 찾지 못한
  정상 상태로 수렴할 수 있습니다.
- **후류 응력**은 검증하지 않았습니다. 끌림만 검증했습니다(뒤쪽 중심선 응력보다 훨씬 빨리 수렴).
- **원기둥의 최대 응력은 끌림이 수렴하는 곳에서도 수렴하지 않음:** Wi 0.7에서 최대 tau_xx는 삼각형 1,783개,
  3,154개(C1), 10,040개(C2)에서 66, 97, 119 eta U / R입니다(여기서 다시 돌리지 않음).
- **채널 폭 방향 해상도:** 벽 Wi 6, 정확한 유입에서, V2 채널(길이 0.5 m, 길이 방향 2칸, 폭 방향 ny칸)의 N1 오차는
  모든 꼭짓점에서 폭 방향 2, 4, 8, 16칸에 9.2 %, 11 %, 2.1 %, 0.39 %입니다
  (`test_the_documented_channel_measurements`). 길이 2 m, 폭 1 m 채널(Oldroyd-B, eta_s 0.59, eta_p 0.41,
  lambda 1 s, 평균 속도 1 m/s, 길이 방향 4칸, 폭 방향 2, 4, 8, 16칸)에서는 응력 오차가 모든 꼭짓점에서 83 %, 13 %,
  1.7 %, 0.26 %, 가운데 선에서 45 %, 6.0 %, 1.6 %, 0.26 %입니다(여기서 다시 돌리지 않음).
- **직접 풀이만:** 삼각형 약 30,000개가 실용 한계입니다(위의 메모리와 시간).
- **유입 형상 텐서는 사용자 몫:** 잘못된 유입 상태는 거부되지 않고 조용히 수렴합니다. 입구에 c = I를 주면 N1은
  입구에서 100 %, 입구 뒤 높이의 4분의 1에서 16 %, 입구 뒤 한 높이에서 1.5 % 틀립니다. 앞의 둘은 Wi 0.5의 V2
  채널(길이 0.5 m, 폭 1 m, 길이 방향 2칸, 폭 방향 16칸; Newton 16단계, 속도 1.8 % 틀림), 마지막은 길이 2 m, 폭
  1 m 채널(Oldroyd-B, eta_s 0.59, eta_p 0.41, lambda 0.2 s, 평균 속도 1 m/s, 정사각형 10 x 12칸; 여기서 다시
  돌리지 않음)입니다. `channel_inflow_conformation`이 완전 발달 채널 상태를 줍니다.
- **여기서 검증하지 않음:** macOS와 Windows(플랫폼 실행에 맡김); SkylakeX 코어 유형은 고정한 값만 확인했습니다.
