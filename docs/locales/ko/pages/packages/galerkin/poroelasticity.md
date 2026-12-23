# 2D 준정적 다공 탄성(Biot), 평면 변형

[English](../../../../../packages/galerkin/poroelasticity.md) | **한국어**

`galerkin.poroelasticity`는 유체로 포화된 다공성 고체의 Biot 준정적 압밀을 풉니다. 평면 변형, 깊이 1 m당,
SI 단위로 계산하며, 골격과 간극 유체를 완전히 결합합니다.

```text
-div(sigma) = f,                 sigma = C eps(u) - alpha p I
d/dt(alpha div u + S p) + div q = Q_f,        q = -(kappa/mu)(grad p - rho_f g)
```

응력은 인장이 양수이고, 간극수압 `p`는 압축이 양수입니다. `C`는 등방 평면 변형 탄성(`E`, `nu`)이고, `alpha`는
Biot 계수, `S`는 저류 계수입니다. `kappa`, `mu`, `rho_f g`, `Q_f`는 [`galerkin.porous_flow`](porous_flow.md)와
같습니다. 변위와 압력은 Taylor–Hood 쌍을 씁니다. `u`는 P2, `p`는 P1입니다. 이 쌍은 inf-sup 안정이라서 비배수
극한 `S = 0, dt → 0`에서 압력 진동이 없습니다(관문 B3). 각 단계는 후진 오일러 또는 BDF2로 결합계를 한 블록으로
풉니다.

```python
from galerkin.poroelasticity import solve_poroelasticity
```

문서로는 [`mechanics.poroelasticity2d`](../simcase/porous2d.md)입니다.

## 입력

| 인수 | 뜻 |
|---|---|
| `youngs_modulus`, `poisson_ratio` | Pa 단위의 `E > 0`과 `-1 < nu < 1/2`입니다. 스칼라 또는 영역 표를 받습니다. |
| `biot_coefficient` | `alpha`(`0 <= alpha <= 1`)입니다. 스칼라 또는 영역 표를 받으며, `alpha = 0`이면 두 장이 분리됩니다. |
| `storage_coefficient` | 1/Pa 단위의 `S`(`>= 0`)입니다. `S = 0`은 비압축 구성 성분을 뜻합니다. |
| `permeability`, `dynamic_viscosity` | `galerkin.porous_flow`와 같습니다. m² 단위의 스칼라 또는 대칭 양의 정부호 `(2, 2)` 텐서를 영역별로 받고, `mu`는 Pa s입니다. |
| `time`, `time_integration` | s 단위로 증가하는 시각입니다. `"bdf2"`(기본값)는 후진 오일러 한 단계 뒤 균일 격자([반올림까지](transient_eddy_current.md#시간-격자))에서 BDF2로 진행합니다. `"backward_euler"`는 어떤 격자든 받습니다. 자료는 각 단계의 끝에서 표본화합니다. |
| `prescribed_displacement` | `{(태그, 성분 0 또는 1): m 또는 콜백}`입니다. 콜백은 `(points)`, `(points, t)` 또는 `(t)`를 받습니다. 지지는 두 방향 이동과 회전을 모두 막아야 하며, 그렇지 않으면 해석을 거부합니다. 같은 변을 가진 두 태그에 한 성분을 함께 지정할 수 없고, 압력도 그렇습니다. 보고하는 반력이나 유량이 둘로 나뉘기 때문입니다. |
| `prescribed_pore_pressure` | `{태그: Pa 또는 콜백}`이며, 배수면을 뜻합니다. |
| `traction` | `{태그: (2,) Pa, 또는 콜백 (points, outward_normals[, t]) 또는 (t)}`입니다. 한 태그가 어떤 변위 성분을 지정하면서 그 성분의 표면력을 함께 줄 수는 없습니다. 그 표면력 성분이 상수 0이면 예외입니다. 같은 변을 가진 두 태그에도 이 규칙을 적용하며, 그 두 태그에 표면력을 함께 줄 수는 없습니다. |
| `inward_volumetric_flux` | `{태그: m/s 또는 콜백}`입니다. 한 태그에 지정 압력을 함께 줄 수 없습니다. 태그가 없는 변은 불투수입니다. |
| `body_force_density` | `(2,)` N/m³ 또는 콜백입니다. 유속 안의 유체 무게는 `fluid_mass_density`와 `gravitational_acceleration`에서 오며, 체적력과는 따로입니다. |
| `fluid_source_density` | 1/s 단위의 `Q_f`입니다. 스칼라, 영역 표 또는 콜백을 받습니다. |
| `initial_displacement`, `initial_pore_pressure` | P2 자유도의 `(N + E, 2)` m와 Pa(스칼라 또는 `(N,)`)입니다. 둘 다 기본값은 0입니다. |
| `plane` | `"strain"`만 받습니다. 평면 응력과 축대칭 형식은 거부합니다. |

공유 모서리 규칙은 `galerkin.porous_flow`의 규칙을 압력과 각 변위 성분에 적용한 것입니다. 여러 태그가 지정한
행의 반력은 그 태그들에 똑같이 나뉩니다.

## 결과

`PoroelasticityResult`는 색인 0에 초기 상태를 둡니다.

| 필드 | 뜻 |
|---|---|
| `displacement` | P2 자유도에서의 `(S+1, N+E, 2)` m입니다. 절점 다음에 `edges`의 중점이 옵니다. |
| `pore_pressure` | 절점에서의 `(S+1, N)` Pa입니다. |
| `effective_stress`, `total_stress` | 각 삼각형 중심에서 `[xx, yy, xy]`로 놓인 `(S+1, M, 3)` Pa입니다. 각각 `C eps(u)`와 `C eps(u) − alpha p I`입니다. |
| `volumetric_strain`, `fluid_content` | 중심에서의 `(S+1, M)`입니다. 각각 `div u`와 `alpha div u + S p`입니다. |
| `darcy_velocity` | `(S+1, M, 2)` m/s입니다. |
| `reaction_force_per_depth` | `{태그: (S+1, 2)}` N/m이며, 지지가 몸체에 가하는 힘입니다. |
| `applied_force_per_depth` | `{태그: (S+1, 2)}` N/m이며, 각 표면력 태그의 적분 표면력입니다. |
| `applied_body_force_per_depth` | `(S+1, 2)` N/m입니다. |
| `outward_volumetric_flow_rate_per_depth` | `{태그: (S+1,)}` m²/s입니다. |
| `fluid_source_rate_per_depth`, `fluid_volume_per_depth` | m²/s와 m²(`int zeta`)입니다. |
| `fluid_balance_residual` | `(S+1,)`입니다. 기법 자체의 수지를 실행 전체에서 가장 큰 항 절댓값 합으로 나눈 값입니다. 관문 B6은 1e-10 이하를 요구합니다. |
| `force_balance_residual` | `(S+1,)`입니다. 반력, 표면력, 체적력을 모두 더한 합의 가장 큰 성분을, 그 절댓값 합의 가장 큰 값으로 나눈 값입니다. 관문 B6은 1e-10 이하를 요구합니다. |

## 한계와 지침

- 평면 변형, 선형 등방 골격, 작은 변형, 포화된 단상만 다룹니다.
- 물성은 영역마다 상수입니다.
- 메시의 떨어진 부분과, 나머지와 점 하나로만 만나는 부분은 저마다 두 이동과 회전이 잡혀 있어야 합니다. 그렇지 않은 부분은 풀기 전에 영역
  이름과 위치를 알려 주며 거부합니다.
- 압력의 기준이 없는 떨어진 부분도 거부합니다. 지정 압력이 없고 `S = 0`이며, 일정한 압력에 움직일 골격도 없는(경계가 모두 잡혔거나 `alpha = 0`인)
  부분입니다. 저장된 유체만이 잇는 압력 기준은 단계마다 [다공성 유동에서처럼](porous_flow.md#거부) 확인합니다.
- 단계 잔차는 double 두 개의 쌍으로 정밀화하며 모든 플랫폼에서 같습니다.
  [정밀화 설명](porous_flow.md#수치-방법)을 보십시오.

**초기 과도 초과.** Taylor–Hood는 inf-sup 안정이지만 단조는 아닙니다. 배수면 옆에서 경계층 `sqrt(c dt)`가 한
셀보다 얇을 수 있습니다. 그러면 아주 작은 첫 단계가 비배수 압력을 넘어섭니다. 이 해석기에서 측정한 값입니다
(Terzaghi, `S = 0`, ny = 16, h = H/16, 후진 오일러 한 단계; `max p / sigma0 − 1`).

| dt / T_c | 1e-8 | 1e-6 | 1e-4 | 1e-3 | 3e-3 | 1e-2 |
|---|---|---|---|---|---|---|
| 초과 | 0.414 | 0.413 | 0.328 | 4.6e-3 | 0 | 0 |

여기서 `h²/(4 c)`는 9.8e-4 T_c입니다. 첫 단계는 `h²/(4c)`의 몇 배 이상으로 잡으십시오(3e-3 T_c, 곧 약
3 h²/(4c)이면 사라집니다). 아니면 배수면 옆을 세분하십시오. 배수면 옆 두 셀을 벗어난 비배수 응답은 영향을
받지 않습니다(관문 B4). 이 표를 단언하는 시험은 없습니다.

## 검증

`tests/galerkin/test_poroelasticity.py`와 `test_reference_poroelasticity2d.py`입니다. 모든 관문은 해석기 코드보다
먼저 [`refsol.poroelasticity`](../galerkin-refsol/poroelasticity.md) 기준으로 등록했습니다.

| 관문 | 확인 | 한계 | 측정 |
|---|---|---|---|
| T1 | Terzaghi, T_v 0.5까지 BDF2 2000단계; ny = 32, T_v 0.01, 0.1, 0.5에서 p 오차 / p0 | ≤ 5e-3, 1e-3, 1e-3; 차수 ≥ 1.8; 침하 ≤ 2e-3, 5e-4, 5e-4 | 1.64e-3, 3.76e-4, 1.03e-4; 2.01, 2.00; 6.4e-4, 1.2e-4, 5.8e-5 |
| T2 | Terzaghi 시간, ny = 32 | BE 차수 ≥ 0.9; BDF2 400단계 ≤ 3e-4 | 0.93; 1.02e-4 |
| T3 | 배수 극한, 20 T_c | 침하 ≤ 1e-5; p ≤ 1e-5 p0 | 8.2e-14; 충족 |
| M1 | Mandel, t = 0.05, 0.1, 0.5 a²/c에서 y = 0 위의 p | n = 16 ≤ 6e-3; n = 32 ≤ 2e-3 | 2.49e-3, 2.49e-3, 1.07e-3; 7.7e-4, 6.6e-4, 3.1e-4 |
| M2 | 중심의 Mandel–Cryer 최고점, n = 32 | > 1.05, 1.10595와 2e-3 이내, 시각은 0.0725 a²/c와 5% 이내 | 0.0725에서 1.10634 |
| M3 | 마지막 단계의 판 하중, n = 32 | F의 1e-3 이하 | 2e-5; 첫 단계 −1.0020부터 단계마다 보고 |
| B1 | 제조해 공간 차수, n = 8 … 64 | p, u L2 ≥ 1.9 | 2.00, 2.01 |
| B2 | 제조해 시간 차수, n = 4 | BE ≥ 0.9; BDF2(80 → 160) ≥ 1.8 | 1.00, 1.00; u 1.98, p 1.94 |
| B3 | 비배수 inf-sup, S = 0, n = 8, 16, 32 | n = 32에서 p L2 ≤ 1e-3; p 차수 ≥ 1.9; u 차수 ≥ 2.8 | 4.6e-4; 2.16; 3.09 |
| B4 | 비배수 Terzaghi, 1e-8 T_c 한 단계 | 배수면에서 떨어진 곳의 `|p − sigma0| / sigma0` ≤ 0.1 | 0.043 |
| B5 | 골격 고정 대 `solve_transient_darcy`; `alpha = 0` 대 `solve_elasticity(element_order=2)` | ≤ 1e-12 | 충족; 1.5e-14 |
| B6 | T, M, 제조해 실행, SK의 모든 단계에서 유체 수지와 힘 수지 | 단계 자신의 절댓값 합의 1e-10 이하(등록) | 등록한 정규화에서는 T3의 배수된 단계가 1.0(모든 항이 반올림 오차): 그 단계에서 **등록 기준 미충족**, 나머지는 충족; 이 결과를 본 뒤 정한(사후) `fluid_balance_residual`의 실행 전체 정규화로는 모두 한계 이내 |
| SH | 모든 모서리 공유, BE와 BDF2 | 태그 합 ≤ 1e-12 | 충족 |
| SK | 저장된 [scikit-fem](../../../../../stored-reference-values.md) 값, 두 영역, 비등방, 중력, BE 3단계와 BDF2 4단계 | 범위의 1e-9 이하 | u 2.0e-14, p 1.9e-14 |
| G1, G2 | 결정성(같은 프로세스와 새 프로세스); 이름 붙은 거부 | 동일; 이름 붙은 오류 | 충족 |

결함 주입입니다. 각각 임시 사본에서 했고, 각각 등록한 배수만큼 해당 관문을 실패시켜야 합니다.

- I1 결합 제거: T1 × 2155.
- I2 `alpha p` 부호 반전, T1 또는 M1을 10배 이상 실패시켜야 함: **등록 기준 미충족**(배수를 잴 수 없음; 거부로 잡힘: T1과 M1 모두 첫 단계를 특이로 거부).
- I3 같은 차수 P1/P1: B3 × 18, B4 × 25.
- I4 BDF2 계수 3/2 → 1.45: B2 차수 −1.2.
- I5 텐서 회전 누락: D2 차수 −0.02.
- I6 중력 제거: D3 × 1e12.
- I7 저류 제거: D4 × 1.5e5, T1 × 349.
- I8 Mandel 배수면 불투수화: M1 × 683.
