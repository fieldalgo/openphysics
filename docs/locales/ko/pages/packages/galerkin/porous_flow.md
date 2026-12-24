# 2D 다공성 매질의 다르시 유동, 정상과 과도

[English](../../../../../packages/galerkin/porous_flow.md) | **한국어**

`galerkin.porous_flow`는 강체 다공성 몸체를 지나는 단상 다르시 유동을 풉니다. 2D, 깊이 1 m당, SI 단위로
계산합니다.

```text
S dp/dt + div q = Q_f,        q = -(kappa/mu)(grad p - rho_f g)
```

`p`는 간극수압, `q`는 다르시 속도(단위 면적당 체적 유속)입니다. `kappa`는 투수율(스칼라 또는 대칭 양의 정부호
텐서, 영역별)이고 `mu`는 점성계수, `S`는 저류 계수입니다. `Q_f`는 체적 원천이고 `rho_f g`는 유체 무게입니다.
정상 해석기는 `S dp/dt`를 뺍니다. 압력은 P1 또는 P2 삼각형 위에 놓입니다. 골격이 변형하는 경우는
[`galerkin.poroelasticity`](poroelasticity.md)를 보십시오. 문서로는 [`flow.darcy2d`, `flow.darcy_transient2d`](../simcase/porous2d.md)입니다.

```python
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
```

## 입력

| 인수 | 뜻 |
|---|---|
| `permeability` | m² 단위의 `kappa`입니다. `> 0`인 스칼라, 대칭 양의 정부호 `(2, 2)` 배열, 또는 `{영역 이름: 그중 하나}`를 받습니다. |
| `dynamic_viscosity` | Pa s 단위의 `mu`(`> 0`)입니다. 스칼라 또는 영역 표를 받습니다. |
| `prescribed_pore_pressure` | `{mesh.boundary_edges의 태그: Pa 또는 콜백}`입니다. 같은 변을 가진 두 태그에 함께 줄 수 없습니다. 보고하는 유량이 둘로 나뉘기 때문입니다. 태그의 변 위 모든 압력 자유도(절점, P2이면 변 중점까지)에 값이 고정됩니다. 콜백은 점 `(Q, 2)`를 받고, 과도 해석기에서는 `(t)` 또는 `(points, t)`도 받습니다. |
| `inward_volumetric_flux` | `{태그: m/s 또는 콜백}`이며 몸체로 들어가는 쪽이 양수입니다. 콜백은 `(points, outward_normals)`를 받고, 과도 해석기에서는 `(t)` 또는 `(points, outward_normals, t)`도 받습니다. 한 태그에 압력과 유속을 함께 줄 수 없습니다. 태그가 없는 외곽 변은 불투수입니다. 같은 변을 가진 두 태그에 유속을 함께 주거나, 하나에 압력을 다른 하나에 유속을 줄 수도 없습니다. |
| `fluid_source_density` | 1/s 단위의 `Q_f`(초당 체적당 유체 체적)입니다. 스칼라, 영역 표 또는 콜백을 받으며, `None`은 0입니다. |
| `fluid_mass_density`, `gravitational_acceleration` | kg/m³ 단위의 `rho_f`(스칼라 또는 영역 표)와 m/s² 단위의 `(2,)` 벡터 `g`입니다. 둘이 함께 유속의 중력 항을 이룹니다. 둘 다 주거나 둘 다 생략합니다. |
| `element_order` | `1`(P1, 기본값) 또는 `2`(P2)입니다. |
| `storage_coefficient` | 과도 해석 전용입니다. 1/Pa 단위의 `S`(`>= 0`)로, 스칼라 또는 영역 표를 받습니다. |
| `time`, `time_integration` | 과도 해석 전용입니다. s 단위로 증가하는 시각(두 개 이상)입니다. `"bdf2"`(기본값)는 후진 오일러 한 단계 뒤 BDF2로 진행하며, 균일 격자([반올림까지](transient_eddy_current.md#시간-격자))가 필요합니다. `"backward_euler"`는 어떤 격자든 받습니다. 자료는 각 단계의 끝에서 표본화합니다. |
| `initial_pore_pressure` | 과도 해석 전용입니다. Pa 단위의 스칼라 또는 압력 자유도의 `(n,)`입니다(`n = N`, P2이면 `N + E`). |

**공유 모서리.** 한 절점에서 만나는 두 태그는 두 값 중 큰 값의 1e-12 이내로 같을 때에만 그 절점의 압력을 함께 지정할 수
있습니다(정확한 0은 0과만 같습니다). 값이 다르면 해석을 거부합니다. 지정된 행의 잔차는 그 행을 지정한
태그들에 똑같이 나뉩니다. 유속 태그는 적분한 주어진 유속을 보고합니다. 그래서 태그별 유량의 합은 언제나 원천
유량(정상), 또는 원천 유량에서 저류율을 뺀 값(과도)과 같습니다.

## 결과

`DarcyResult`:

| 필드 | 뜻 |
|---|---|
| `pore_pressure` | 압력 자유도에서의 `(n,)` Pa입니다. 절점 다음에 P2이면 `edges`의 중점이 옵니다(P1이면 `edges`는 `None`). |
| `darcy_velocity` | 각 삼각형 중심에서의 `(M, 2)` m/s입니다. |
| `outward_volumetric_flow_rate_per_depth` | `{태그: m²/s}`이며 몸체 밖으로 나가는 쪽이 양수입니다. 압력 태그는 자기 행 잔차에 음의 부호를 붙인 값이고, 유속 태그는 주어진 유입 유속 적분에 음의 부호를 붙인 값입니다. |
| `fluid_source_rate_per_depth` | m²/s 단위의 `Q_f` 적분입니다. |
| `balance_residual` | (태그 유량의 합 − 원천 유량) / (그 절댓값의 합)입니다. 정수압 상태처럼 아무것도 흐르지 않으면 모든 항이 반올림 오차라서 이 비가 작지 않습니다. 유량과 함께 읽으십시오. |

`TransientDarcyResult`는 색인 0에 초기 상태를 둡니다. `time`, `pore_pressure (S+1, n)`, `darcy_velocity`, 태그별
유량 `(S+1,)`, `fluid_source_rate_per_depth`, `fluid_volume_per_depth`(저류된 유체 `int S p`)를 담습니다.
`fluid_balance_residual`도 담는데, 이는 기법 자체의 수지 `(a0 Z^{n+1} + a1 Z^n + a2 Z^{n-1})/dt + Q_out − Q_src`를
실행 전체에서 가장 큰 항 절댓값 합으로 나눈 값입니다. 후진 오일러는 `a = (1, −1, 0)`, BDF2는 `(3/2, −2, 1/2)`를
씁니다. BDF2에서 `fluid_volume_per_depth`의 단순 차분은 이 수지와 `(Z^{n+1} − 2 Z^n + Z^{n−1})/(2 dt)`만큼
다릅니다.

## 거부

- 텍스트, 단위 문자열, NumPy가 아닌 배열은 거부합니다.
- 대칭 양의 정부호가 아닌 투수율 텐서를 거부하고, `mu <= 0`과 `S < 0`도 거부합니다.
- 한 태그에 지정과 유속을 함께 준 경우, 지정 값이 다른 공유 모서리도 거부합니다.
- BDF2에서 비균일 격자도 거부합니다.
- 특이한 계도 거부합니다. 정상 해석에 지정 압력이 없는 경우, 그리고 모든 곳에서 `S = 0`인데 지정 압력이 없는
  경우가 그렇습니다.

## 수치 방법

전도 행렬의 요소 행렬은 대각을 비대각 성분 합의 음수로 둡니다. 그래서 상수가 정확히 핵에 들어갑니다. 각 단계는
대칭 대각 평형화 뒤에 풉니다. 이어서 double 두 개를 쌍으로 쓰는 산술로 정밀화하며, 전도 곱은 차분형
`sum_j H_ij (p_j − p_i)`로 계산합니다. 그래서 큰 절대 압력 수준(예: 1e5 Pa)이 반올림을 통해 유량에 들어가지
않습니다.

**double-double 정밀화.** 각 단계의 잔차를 double 두 개의 쌍(오차 없는 합과 곱, 약 106비트)으로 계산합니다.
그래서 모든 플랫폼에서 비트까지 같습니다. 이전에는 `np.longdouble`을 썼는데, 이 형은 Windows와 ARM의 macOS에서
그냥 double입니다. 거기서 다공 탄성의 비배수 관문 B3(dt = 1e-10)의 유체 수지는 한계 1e-10에 대해 5.6e-9(ARM의
macOS)였습니다. 오른쪽 항에 있는 지난 단계의 저장량도 쌍으로 계산합니다. double로 계산하면 그 반올림이 작은 `dt`로
나뉘어 수지에 들어갑니다. 대칭 메시에서는 일부 컴퓨터에서만 상쇄됩니다(ARM의 macOS는 여전히 3.6e-9였고, 리눅스에서도
B3의 번호를 무작위로 바꾸면 2.0e-9였습니다). 지금 B3은 리눅스에서 2.4e-14, 번호를 바꾸면 최대 3.8e-14입니다. 한계는
바꾸지 않았습니다.

## 검증

`tests/galerkin/test_porous_flow.py`입니다. 모든 관문은 해석기 코드보다 먼저 등록했습니다.

| 관문 | 확인 | 한계 | 측정 |
|---|---|---|---|
| D1 | 직렬과 병렬 두 층, P1과 P2 | 절점 p와 유량 ≤ 1e-12 | 충족(공간 안에서 정확) |
| D2 | 비등방 `kappa = R(30°) diag(1, 0.1) R^T`, 중력, 제조 p, n = 8 … 64 | 마지막 쌍 차수 P1 L2 ≥ 1.9, H1 ≥ 0.95; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 2.00, 1.00; P2 3.00, 2.00 |
| D3 | 닫힌 상자의 정수압, 중력, P1과 P2 | p ≤ `rho_f g H`의 1e-12; `|q|` ≤ 1e-12 | 0, 0 |
| D4 | `c t/L² = 0.05, 0.2`에서 1D 확산 대 급수, BDF2 400단계, ny = 32 | P2 ≤ 5e-5, 5e-6; P1 ≤ 3e-3, 1.5e-3 (p_init 대비) | P2 1.15e-5, 1.16e-6; P1 8.3e-4, 3.5e-4 |
| D4 | P1 공간 안의 p로 본 시간 차수, 10 … 160단계 | BE ≥ 0.9; BDF2 ≥ 1.8 | 1.00; 2.05 |
| D5 | BE가 `k = kappa/mu`, `c = S`인 `solve_transient_heat`와 같음 | ≤ 1e-12 | 2.6e-15 |
| D6 | 모든 해석의 수지 | ≤ 1e-10 | ≤ 4.3e-15 |
| SH | 두 태그가 모든 모서리를 공유; 태그 합 | ≤ 1e-12 | 충족 |
| SK | P2 과도 다르시, 두 영역, 비등방, 중력, 저장된 [scikit-fem](../../../../../stored-reference-values.md) 값과 비교 | 범위의 1e-9 이하 | 1.3e-15 |

SK 기록은 `tests/galerkin/reference_values/scikit-fem/poroelasticity2d.json`이고, 그 옆의
`generate_poroelasticity2d.py`가 만듭니다. 같은 저자가 같은 이산화로 한 코드 대 코드 증거이며, 해석해 증거는
아닙니다.

## 한계

- 단상, 강체 골격이며, `mu`, `kappa`, `S`는 영역마다 상수입니다.
- 불포화 유동([`galerkin.richards`](richards.md) 참고)과 포르히하이머 항은 없습니다.
- 평면 문제만 다룹니다.
