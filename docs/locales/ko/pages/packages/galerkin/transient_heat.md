# 고정 P1 메시의 과도 열전도

[English](../../../../../packages/galerkin/transient_heat.md) · [검증](transient_heat_validation.md)

**한눈에 보기**

- **하는 일:** `galerkin.transient_heat.solve_transient_heat`는 고정된 적합 P1 삼각형 메시에서 일관 질량과 후진 Euler로 2D 열전도 c·dT/dt − div(k·grad T) = Q를 시간 진행합니다. 입력은 상수 등방 k[W/(m K)]와 c[J/(m³ K)], 열원 Q[W/m³], 명시 시간[s], 초기 온도장[K], 시간에 따라 온도가 바뀌는 고정 Dirichlet 절점, 그리고 태그가 붙은 외곽 변의 처방 내향 열유속 q_in[W/m²](양수가 들어옴, 아래 식의 g = −q_in) 또는 대류 h·(T − T_amb)(정상 솔버와 같은 입력 형식; 각각 상수, 공간 변화 또는 시간 의존)이며 나머지 경계는 단열입니다.
- **축대칭:** `coordinate_system="axisymmetric"`은 메시를 (r, z)로 읽고 [축대칭 정상 열전도](thermal_axisymmetric.md)의 측도로 전체 회전을 적분합니다. [축대칭 과도 열](#축대칭-과도-열) 참조.
- **한계:** 복사나 온도 의존 h는 없습니다. 시간 의존 경계 데이터는 엔진 기능이며(simcase 문서 adapter는 상수만 받음), JAX·PyTorch 입력에서는 시간 의존 h를 거절합니다. restart, 자동 열전도→기계 연성이 없습니다. 유한한 음의 Kelvin을 clamp하지 않으며 이산 최대 원리를 약속하지 않습니다.
- **검증:** [검증 계약](transient_heat_validation.md)과 [독립 수용 검증](transient_heat_independent_validation.md)은 정확한 이산 고유모드 곱 대비 후진 Euler 차수 0.9–1.1, 사인 제조해에서 온도 L2 차수 ≥ 1.8과 열유속 L2 차수 ≥ 0.9를 고정합니다. [열유속·대류 기준](transient_heat_validation.md#외향-열유속과-대류-기준)은 대류 slab과 상수 열유속 slab을 독립 급수·정상 솔버·단계별 열수지와 비교하고, [시간 의존 기준](transient_heat_validation.md#시간-의존-열유속과-대류-기준)은 정현파 주변 온도와 ramp 열유속을 닫힌 형식과 비교합니다. 특정 커밋의 결과는 그 커밋의 CI 실행에서 확인하세요.

## 근거

이 페이지는 API 계약을 정의합니다. 특정 커밋의 결과는 그 커밋의 CI
종료값·로그·artifact입니다. 고정 기준과 재현 명령은
[검증 가이드](transient_heat_validation.md)에 있습니다.

## 명시적 하위 모듈과 최소 사용법

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import solve_transient_heat

mesh = rectangle_mesh(1., 1., 4, 4)  # metres
result = solve_transient_heat(
    mesh, thermal_conductivity=2.5, volumetric_heat_capacity=4.0,
    time=np.array([0., .1, .3]),
    initial_temperature=np.full(mesh.num_nodes, 300.),
    prescribed_temperature={}, heat_source_density=8.0)
outward_dirichlet_per_depth = -result.reaction_heat_rate_per_depth.sum(axis=1)   # W/m
```

이 단열·상수 source 예제의 수학적 목표는 T=300+(8/4)*t K이며 flux와 thermostat
reaction은 0입니다. 이는 정확한 기준 기대값이며 **관측한 실행 결과가 아닙니다**.

정확한 keyword-only API는 다음과 같습니다.

```text
solve_transient_heat(
    mesh, *, thermal_conductivity, volumetric_heat_capacity,
    time, initial_temperature, prescribed_temperature, heat_source_density=None,
    inward_heat_flux=None, convection=None, checkpoint_every=None,
    coordinate_system="cartesian", motion=None)
```

하위 모듈을 명시적으로 import합니다. 자동 최상위 export는 추가하지 않습니다.
모델은 c*dT/dt-div(k*grad T)=Q이며 상수·등방성 k>0, c>0(재료 하나, 또는
[multimaterial](multimaterial.md)의 이름 있는 영역별 구간 상수. 이 문서의 기준은 재료 하나를 씁니다), 고정 적합 CCW
scalar P1 삼각형, consistent mass와 backward Euler를 사용합니다. 선택하지 않은
자연 경계는 단열입니다. 완전 단열 또는 분리된 성분에도 Dirichlet anchor가 필요하지
않습니다. 유효한 사용 절점 형상에서 M/dt+K는 양의 정부호입니다. 정상 해석의 필수
anchor 규칙을 가져오면 안 됩니다.

## 입력과 단위

| 입력 | 계약 |
|---|---|
| mesh | galerkin Mesh, 유한한 m 좌표; 사용 절점·적합·비중첩 manifold CCW 삼각형 |
| thermal_conductivity | 유한한 양의 scalar k, W/(m K), 또는 `{영역 이름: k}`; 또는 단독이나 표 안의 `ThermalConductivityModel` k(T)([k(T)](thermal_nonlinear_conductivity.md#과도-2d)) |
| volumetric_heat_capacity | 유한한 양의 scalar c, J/(m³ K), 또는 `{영역 이름: c}` |
| time | 유한 실수 1D 초, 최소 두 개, 음이 아니며 유한 양의 차이로 엄격히 증가 |
| initial_temperature | time[0]의 유한 실수 정확히 (N,) K |
| prescribed_temperature | 고정 정수 절점(외부나 내부, [정상 열](thermal_steady2d.md)과 같음) -> scalar K 또는 callback(time)->scalar K |
| heat_source_density | `None`(열원 없음, 기본값), 유한 scalar W/m³, `{영역 이름: Q}`, 또는 callback(position,time)->정확히 (Q,) W/m³ |
| inward_heat_flux | `None` 또는 `{boundary_edges 태그: q_in}`, q_in은 W/m²(양수면 열 주입; solver는 g = 0.0 − q_in을 정확히 씀); scalar, callback(position, outward_normal)->정확히 (Q,), callback(time)->scalar 또는 callback(position, outward_normal, time)->정확히 (Q,) |
| convection | `None` 또는 `{boundary_edges 태그: (h, T_amb)}`, h ≥ 0은 W/(m² K), T_amb는 K; 각각 scalar 또는 같은 callback 형식 중 하나 |

Source callback은 (Q,2) m 좌표와 한 scalar 초 값을 받습니다.
열유속과 대류는 [정상 외향 열유속·대류](thermal_flux_robin.md)와 정확히 같습니다.
선택한 변에서 q·n = g + h·(T − T_amb)이며, 같은 4점 변 구적, 같은 변 검증(비어 있지
않은 태그의 외곽 변, 인접 삼각형 하나, 중복이나 양끝 Dirichlet 변 없음, h ≥ 0),
같은 단위 길이 외향 법선을 사용합니다. g, h, T_amb는 각각 네 형식 중 하나이며 callback의
필수 위치 인자 수로 구분합니다. scalar 또는 `callback(points_m, outward_normals)`는
**정적** 데이터로 이전과 똑같이 시간 진행 전에 한 번 표본화합니다. scalar를 돌려주는
`callback(time)`과 정확히 (Q,)를 돌려주는 `callback(position, outward_normal, time)`은
**시간 의존** 데이터입니다. 시간 의존 값은 검증을 위해 `time[0]`에서 표본화한 뒤
**각 단계의 끝 t_{n+1}**에서 표본화합니다. Dirichlet·source callback을 평가하는 것과 같은
시점이며 후진 Euler는 오른쪽 끝 데이터를 사용합니다. 그 밖의 서명(인자 없음, 넷 이상,
가변 위치 인자, 인자 이름이 `time_s`/`time`인 두 인자 callback)은 표본화 전에
ValueError로 거절합니다. 변 형상과 검증은 한 번 수행하며 `time[0]`의 표본화·조립 실패는
time index 0으로, 이후 실패는 해당 단계로 chaining합니다. Robin 행렬 H는 h 자체가 시간
의존일 때만 단계마다 다시 조립하고 그 외에는 한 번 조립합니다. G와 B는 어떤 값이든 시간
의존이면 단계마다 다시 평가합니다(변 국소 비용으로 단계별 factorization에 비해 작음).
자연 경계 변은 Dirichlet 절점처럼 무언가를 고정하지 않습니다. Robin만 있는 성분도
M/dt + K + H_n이 양의 정부호이므로 잘 정의됩니다. Callback 출력의
scalar broadcasting은 없습니다. bool·complex·비유한 값, 잘못된 shape와
bool/비정수/내부/범위 밖 Dirichlet ID를 거절합니다. 혼합 Python sequence는 dtype
변환 전에 bool을 검사합니다. 이미 변환된 float 배열에서는 생성 이력을 알 수 없습니다.
좌표·시간·섭씨·재료 단위를 추론하지 않습니다.

상수 열용량의 **선형 수학 API**에서는 standalone 정상 열전도처럼 유한한 음의 K도
허용합니다. 물리 온도·재료 유효성 인증이 아닙니다. 부호 있는 source/sink를 허용합니다.
Consistent mass 진화가 음이 아닌 절점 값을 보존하지 않을 수 있습니다. clamp, mass
lumping 또는 discrete maximum principle을 약속하지 않습니다. 별도 열→기계
snapshot 정책은 계속 음의 K를 거절하며 이 모듈은 전달 API를 바꾸지 않습니다.

온도 의존 h, 온도 의존 열용량(k(T)는 [따로](thermal_nonlinear_conductivity.md#과도-2d)) 또는 연속적으로 변하는 재료, 변경 메시, adaptive time step,
Crank–Nicolson, mechanics, schema/CLI/Studio, 저장 또는 restart API는 없습니다.
예상하지 않은 keyword를 조용히 무시하지 않습니다.

## 초기 일치와 callback 수명

각 지정 절점에서 초기값과 t0 경계 표본은 다음 범위 안에서 일치해야 합니다.

```text
32*eps*max(1 K, abs(initial_i), abs(d_i))
```

허용 반올림 범위 안에서도 초기값을 projection하거나 덮어쓰지 않습니다. 첫 old-state
mass 항은 실제 초기 장을 사용합니다. 0이 아닌 시작 시간도 허용하며 초기 데이터는
첫 제공 시간에 속합니다.

Source와 경계 callback은 순수하고 결정적이어야 합니다. Source는 t0에서 검증하고
f0 진단용으로 보존합니다. 이후 각 요청 시간마다 한 번 표본화하며 BE는 **오른쪽 끝**
하중을 사용합니다. 각 지정 경계 callback도 시간마다 한 번 표본화하며, 시간 의존 열유속·대류
callback도 그렇습니다(정적 데이터는 시간 진행 전에 한 번). 점 batch나
절점 평가 순서는 보장하지 않습니다. 초기 rate 또는 reaction을 만들지 않습니다.

형상/연결, 시간, 초기 데이터, scalar 입력과 고정 Dirichlet 선택은 callback 전에
복사/캡처합니다. 캡처·해석 중 caller의 동시 변경을 지원하지 않습니다. Callback 좌표는
복사본입니다. 이후 caller의 변경은 반환 history나 캡처 형상을 바꾸지 않습니다.

해석은 eager all-or-error입니다. 구조적 입력 오류는 ValueError입니다. 준비·표본화·
해석·파생 history·최종 복사 실패는 time_index와 time을 갖는 ValueError 하위 클래스
TransientHeatStepError로 chaining합니다. __cause__는 원래 예외를 보존합니다.
준비 실패는 index0, 최종 복사 실패는 마지막 index/time입니다. 부분 성공 결과를
반환하지 않으며 실패한 trial로 이전 수용 내부 상태를 바꾸지 않습니다. 외부 callback의
부작용은 rollback하지 않습니다.

## 이산화와 이동 온도

```text
M_e = c*A/12 * [[2,1,1],[1,2,1],[1,1,2]]
K_ij = integral k*grad(N_i).grad(N_j)
H_n,ij = integral_Gamma h(t_n)*N_i*N_j ds        (대류 변)
G_n,i  = integral_Gamma g(t_n)*N_i ds            (inward_heat_flux 변, g = -q_in)
B_n,i  = integral_Gamma h(t_n)*T_amb(t_n)*N_i ds
f_i(t) = integral N_i*Q(x,t)
A_n = M/h_n + K + H_n
r_n = M*(T_n-T_n-1)/h_n + K*T_n + H_n*T_n - B_n + G_n - f_n

(A_FF)*T_F,n =
    f_F,n + B_n,F - G_n,F + M_FF*T_F,n-1/h_n
    - A_FC*d_n + M_FC*d_n-1/h_n
```

Old와 new M_FC 항이 모두 필요합니다. 구현은 전체 old M*T를 포함하고 전체 new
A_FC*d를 뺍니다. 정상 문제의 반복 해석이 아닙니다. H_n, G_n, B_n은 한 번 계산한 변 형상 위의
정상 솔버 4점 변 적분입니다. 정적 데이터는 한 번 조립하고(H, G, B), 시간 의존 데이터는
G_n·B_n을 단계마다 다시 평가하며 H_n은 h가 변할 때만 다시 조립합니다. 열유속·대류
데이터가 없으면 이 항이 없고 시스템과 하중은 Dirichlet만 있는 경우와 정확히 같습니다. 공간 source 적분은 기존 6x6 Duffy 규칙입니다.

각 형상 성분은 전체 실행에서 하나의 **시간에 무관한** 초기 offset을 사용해
차분/미분합니다. Stiffness image는 수학적으로 0이고 mass 미분도 0입니다. H는 offset을
소거하지 않습니다. 정상 열전도처럼 증분 u = T − offset으로 풀고 h·(T_amb − 성분
offset)을 적분한 shifted 주변 하중을 사용하며, 대류 열률은 C_n = H_n·u_n − shifted B_n =
H_n·T_n − B_n입니다. 시간마다 offset을 재설정하지 않습니다. 각 요청 dt마다 sparse factorization을 다시 계산하며
dt와 무관한 재사용이나 성능을 주장하지 않습니다. 파생 부동소수점 overflow나
residual/balance 검사 실패는 잘못된 성공 history 대신 예외를 발생시킵니다.

## 결과 배열, 수명과 메모리

Cartesian 풀이는 `PlanarTransientHeatResult`(frozen, `TransientHeatResult`의 한 종류)를
돌려줍니다. registry 이름의 다음 배열을 소유하며 read-only 복사본으로 보존하고, `.units`가
각 배열의 SI 단위를 줍니다. N은 절점, M은 삼각형, Nt는 요청 시간, D는 정렬된 고유 지정 절점 수입니다.

| 필드 | Shape | 의미 / 단위 |
|---|---|---|
| time | (Nt,) | 요청 초 |
| temperature | (Nt,N) | 절점 K, 정확한 초기 복사 장 포함 |
| heat_flux | (Nt,M,2) | 요소 q=-k*grad(P1 T), W/m², t0 포함 |
| generated_heat_rate_per_depth | (Nt,N) | 절점 f, W/m; f0는 진단용만 |
| reaction_heat_rate_per_depth | (Nt-1,N) | 고정 절점의 원래 residual, 자유 절점은 0, W/m |
| residual_heat_rate_per_depth | (Nt-1,N) | 모든 절점의 원래 전체 BE residual, W/m |
| heat_storage_rate_per_depth | (Nt-1,N) | M*(T_n-T_n-1)/h_n, W/m |
| stored_heat_per_depth | (Nt,) | H=1ᵀ M T, J/m |
| thermal_energy_functional_per_depth | (Nt,) | V=.5 Tᵀ M T, J K/m |
| prescribed_node_ids | (D,) | 정렬된 고유 고정 절점 인덱스 |
| prescribed_temperature | (Nt,D) | 표본화한 지정 K |
| node_coordinates / triangles | (N,2) / (M,3) | 복사한 SI 형상/연결/순서 |
| outward_prescribed_heat_rate_per_depth | (Nt-1,N) 또는 None | 단계별 G_n, W/m; inward_heat_flux/convection이 없으면 None |
| outward_convective_heat_rate_per_depth | (Nt-1,N) 또는 None | C_n = H_n*T_n-B_n, W/m; inward_heat_flux/convection이 없으면 None |

두 경계 열률은 외향이 양수입니다. `inward_heat_flux`와 `convection`을 모두 주지 않으면 0 배열이
아니라 `None`이므로 Dirichlet만 있는 결과의 필드와 메모리는 그대로입니다.
`residual_heat_rate_per_depth`와 `reaction_heat_rate_per_depth`는 H, G, B 항이 있으면 이를 포함합니다.

두 metadata 필드 thermal_conductivity와 volumetric_heat_capacity는
제공한 상수를 기록합니다(float, 또는 영역별 입력이면 `{영역 이름: float}` 사본). 단위·provenance·hash·source 출처 인증을 주장하지 않습니다.
Read-only 배열과 frozen container는 적대적 코드에 대한 암호학적 보호가 아닙니다.

History만 O(Nt*(N+M)) 메모리를 사용하며 sparse system/factor와 임시 복사본이
추가됩니다. 최종 결과 생성에도 복사 메모리가 필요합니다. 숨은 downsampling,
streaming, restart는 없습니다. 큰 요청은 할당에 실패할 수 있으며 부분 성공 history를
반환하지 않습니다.

JAX·PyTorch 입력이면 history가 그 라이브러리 배열(읽기 전용 아님)로 나오고 역방향
미분을 지닙니다. 그 메모리와 `checkpoint_every` 옵션은
[JAX·PyTorch로 미분하기](differentiation.md)에 있습니다. 이런 입력에서 시간 의존 g·T_amb는
지원하고, 시간 의존 h는 ValueError로 거절합니다(미분하는 단계 안에서 H를 다시 조립해야 함).

## 열량 회계와 이차 functional

모든 절점 rate는 단위 면외 깊이당 W/m이며 전체 W가 아닙니다. 실제 m 두께를 rate와
H에 곱하면 W와 J입니다. 온도나 flux에는 곱하지 않습니다. 기계 N/m는 열률이 아닙니다.

```text
H_n = 1^T*M*T_n                         [J/m]
V_n = .5*T_n^T*M*T_n                   [J K/m]
storage_n = M*(T_n-T_n-1)/h_n           [W/m]
reaction_n = residual_n on fixed DOFs  [W/m]
outward_D,n = -sum(reaction_n)
(H_n-H_n-1)/h_n = sum(f_n)+sum(reaction_n)-sum(G_n)-sum(C_n)
outward_D,n = sum(f_n)-sum(storage_n)-sum(G_n)-sum(C_n)
```

열유속·대류 데이터가 있으면 G와 C_n은 두 경계 결과 필드이며 항등식은 연결 성분마다
따로 성립합니다. 없으면 G와 C 항이 없습니다. 자유 잔차는 절대 항 scale(이제 |H|·|u|,
|shifted B|, |G| 포함)의 1e-10 이내, 각 성분의 불균형은 그 성분의 절대 storage·열원·
reaction·처방·대류 열률 합의 1e-10에 합 자체의 반올림 바닥, 곧 그 성분의 |M| |rate| + |K| |중심화된 T| + |load|
(대류·복사 항 포함) 합의 4 eps를 더한 값 이내여야 하며([정상 3D 열](thermal3d.md)) 아니면 그 단계에서 예외를 냅니다.
바닥은 그 열률의 1e-6까지만 셉니다. 대류 항 자신의 합산 항(그 성분의 |H| |u|, |shifted B|, |G|)의 4 eps 이내인
불균형은 그 상한을 넘어서도 받아들입니다([상변화](phase_change.md)와 같습니다). 주변 온도까지 식은 물체는 순 열률이
반올림 크기인데 그 합산 항은 h A |T_시작 - T_a|로 남습니다. 이 규칙은 순 열률이 합산 항의 약 1e-9 아래일 때만
받아들임을 더하며, 열이 흐르는 동안 이전 한계를 조금 넘는 불균형은 여전히 거부합니다. 단계의 보정은 점수가 가장
작은 후보를, 점수가 같으면 자유 잔차가 가장 작은 후보를 남깁니다. 주변 온도 근처에서는 균일한 오차
(cond x eps x |T - T_시작|)를 지닌 첫 풀이와 그 보정이 모두 점수 1일 수 있고, 전에는 첫 풀이를 남겼습니다. 둘을 함께
쓰면 강철, 알루미늄, 구리(5 mm에서 50 um), 실리콘, 주물(h L/k 1.3e-6에서 0.17)을 60에서 200 시간 상수까지 식혀도
끝까지 풀립니다. 전에는 30에서 50 시간 상수 뒤에 거부됐습니다. 다른 물체, 메시, 단계 수는 이 사례로 확인하지
않았습니다.
이 규칙이 보지 못하고 넘기는 것: 대류 합산 항(약 2 h A |T_시작 - T_a|)의 4 eps 안의 잃은 열, 곧 단계마다 물체 온도로
약 8 eps |T_시작 - T_a| 이하입니다(주위보다 50 K 높게 시작한 물체에서 9e-14 K). 그보다 큰 손실은 전처럼 거부합니다.
양의 reaction은 열을 주입합니다. H는 0K를 선택한 기준으로 삼는 선형 상수 열용량의
현열량이며 보편적 절대 enthalpy 모델이 아닙니다. V는 이차 functional이지 **저장 열량이
아닙니다**. 균질한 0 Dirichlet 또는 완전 단열 무강제 진화에서는 BE 이차 항등식이
V 비증가를 뜻합니다. Source나 0이 아닌/이동 경계 온도가 있으면 H/V 단조성이나
maximum principle을 주장하면 안 됩니다. 복원한 셀 flux는 H(div)-conforming이
아닙니다. 직접 경계 법선 적분은 일반적으로 유한 메시의 약형 thermostat reaction과
다르므로 별도로 보고해야 합니다.

고정 gate, 독립 대수/reference 경계와 재현은
[검증 가이드](transient_heat_validation.md)를 보세요.

## 축대칭 과도 열

`coordinate_system="axisymmetric"`은 같은 후진 Euler 계를 회전체에서 풉니다. 메시 좌표는
m 단위 (r, z)이고 r ≥ 0이며, 모든 적분은 [축대칭 정상 열전도](thermal_axisymmetric.md)의
측도 `2πr`(`core.measure.ScalarMeasure`)을 씁니다. 강성은 상수 피적분함수의 정확한 셀
인자 `2π r_centroid`를, 일관 질량은 **선형 반지름의 정확한 3차 모멘트**
`∫ c N_i N_j 2πr = 2π|T| c Σ_m r_m ∫ N_i N_j N_m`(`core.kernels.p1_mass_axisymmetric`,
구적 없음; 꼭짓점 중복도에 대해 `∫ N_i N_j N_m = |T| a!b!c!/60`)를 쓰고, 열원과
열유속·대류 표본은 기존 Gauss 점에서 가중하며, 요소 열유속은 W/m²의 `(q_r, q_z)`
그대로입니다. 절점 열량(생성·reaction·residual·저장 열률, 경계 열률)은 **전체 회전의 W**,
저장 열은 J, 에너지 functional은 J K입니다. 풀이는 `AxisymmetricTransientHeatResult`를 돌려주며
그 열률·열 필드는 registry의 기본 이름(`generated_heat_rate`, `reaction_heat_rate`,
`residual_heat_rate`, `heat_storage_rate`, `stored_heat`, `thermal_energy_functional`,
`outward_prescribed_heat_rate`, `outward_convective_heat_rate`)이고 `.units`는 W, J, J K를
줍니다. `_per_depth` 이름을 물으면 이유를 말하는 `AttributeError`입니다
([simcase 영역 adapter](../simcase/thermal_regions2d.md#축대칭-문서)가 이 이름으로 읽습니다). 정상 페이지의 축 규칙이 그대로 적용됩니다. 축에만 놓인 절점의 Dirichlet
데이터와 축 변의 비영 열유속·h는 거부하며(경계 거부는 그 값을 처음 표본화한 시각 index에
연결됨: 정적 데이터는 index 0, 축에서 뒤늦게 비영이 되는 콜백은 그 시각), 축 자체에는 조건이
필요 없습니다. 기본값은 Cartesian 풀이와 bit 단위로
같습니다. JAX·PyTorch 입력은 Cartesian과 같이 지원하며 측도는 정적 기하입니다.

검사 G7-1~G7-4(`tests/galerkin/test_transient_heat_axisymmetric.py`, 2026-11-08 HQ 작업
기록에 사전 등록, 같은 날 Linux·Python 3.12 고정 환경에서 측정): 표면을 293.15 K로 고정한
균일 원통(R 3 mm)이 350 K에서 식는 과정을 Bessel 급수와 비교, 반지름 분할 8/16/32에 단계
수를 분할의 제곱으로 늘리고 초기 낙차 대비 절점 최대 노름 오차: 구간마다 차수 ≥ 0.9, 최세
메시에서 ≤ 2e-2(관측 1.4e-2, 2.7e-3, 8.6e-4); 열유속·대류 유무 모두 매 단계
`storage = source + reaction − prescribed − convective`가 합산 열량의 1e-10 이내이고 끝면의
처방 열유속은 `g πR²`로 적분; 단열 균일 원통은 `H = c T0 πR²L`로 시작(1e-12)하고 초당 `Q/c`씩
데워짐(1e-10 K); 기하급수로 커지는 단계가 열원·Dirichlet·대류·열유속을 가진 축대칭 정상
풀이에 상승의 1e-8 이내(열량 1e-6)로 도달; Cartesian 기본값은 명시적 `"cartesian"` 호출과
배열마다 동일; 가중 질량 커널은 36점 구적과 1e-13 이내; JAX·PyTorch에서 열량의 열용량·열원
미분이 `T0 πR²L`·`t πR²L`(해당 라이브러리가 설치된 곳에서 실행).

## 별도의 headless 문서 adapter

직사각형 `thermal.transient2d` JSON/API/CLI와 저장 이력은 별도 simcase adapter가 제공합니다. [입력·결과·저장 계약](../simcase/thermal_transient2d.md)은 simcase 문서에 있습니다. 이 engine 함수의 임의 callback/메시 범위가 문서 직렬화 범위인 것은 아닙니다. 문서는 균일/affine 초기장과 변 상수/요청 시간별 표본을 사용하며 초기 일치·무projection·finite K/no clamp를 유지합니다. 문서 adapter는 상수 외향 열유속·대류 변만 노출하며, 엔진의 시간 의존 경계 callback은 문서 범위가 아닙니다. Studio·restart·자동 연성은 추가하지 않습니다. 엔진 수용과 headless source/설치/저장/CI 수용은 구분합니다.
## 제한된 공간 잔차 보정

초기 성분 상태 offset은 전체 해석에서 고정합니다. 강성과 기울기를 평가할 때만
각 성분의 현재 대표 절점값을 뺍니다. 온도, 이력 또는 질량 미분을 재정의하지 않습니다.
성분 상수 E에 대해 정확한 산술에서는 K E=0이므로 원래 backward-Euler 방정식과
old/new 경계 질량항을 모두 유지합니다. 반올림된 조립 K에서는 비트 단위 K E=0이
아닐 수 있으며, 반올림된 행렬이 불변이라고 주장하지 않습니다.

자유 DOF가 있는 각 단계는 원래 행렬과 LU를 유지하고 물리 잔차 평가 6회와 같은 LU를 사용하는
자유 DOF 보정 5회를 수행합니다. 지정 절점의 보정은 0입니다. 물리 잔차가 가장 작은
반복값을 선택한 뒤 원래 자유 잔차·성분 평형 검사를 허용치 변경 없이 적용합니다.
해석적 평균 대입, projection 또는 새 수용 기준이 아닙니다. 최종 검사 실패는
여전히 오류입니다. 추가 분해 없이 단계당 삼각 풀이 최대 5회와 추가 행렬-벡터
평가가 필요하며 수렴이나 성능을 보장하지 않습니다.

제작자 시험 `test_transient_heat_tiny_domain.py`와
`test_transient_heat_general_state.py`는 작은 균일장·ramp 및 비균일장, 이동 경계,
전체 고정, 분리·재정렬 상태를 독립 dense consistent-mass 재구성과 함께 다룹니다.
검증 가이드의 모든 고정 수치 기준이 그대로 적용됩니다.

## 거친 망에서의 강한 대류

거친 망에서 표면 온도가 갑자기 바뀌는 모서리 근처에서는 대류면이나 복사면을 지나는 열이 더 큰 오차입니다. 잰 모든
엔진에서 h dx/k = 1일 때 +8.6 %, 50일 때 +100 %를 넘었고, 범위를 벗어난 온도가 있든 없든 그렇습니다. 이 풀이는
풀이 뒤에 `galerkin.TemperatureBoundWarning`을 내고 결과에 `temperature_bounds`를 기록합니다. 어떤 수도 바뀌지
않습니다. 잰 표, 권고(표면 온도가 갑자기 바뀌는 모서리 근처에서 h dx/k를 1 안팎이나 그 아래로), 원인과 한계는
[정상 2D 경계 열유속과 대류](thermal_flux_robin.md)에 있습니다.
