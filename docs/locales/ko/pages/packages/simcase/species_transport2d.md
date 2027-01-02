# 화학종 수송 문서(`species.transport2d`)

[English](../../../../../packages/simcase/species_transport2d.md) | **한국어**

[문서 홈](../../index.md) · [simcase 개요](overview.md) · [문서 형식 0.3](document_format.md)

이 유형은 재료 영역에서 질량작용 반응이 있는 희석 화학종의 수송을
[`galerkin.species_transport`](../galerkin/species_transport.md)로 P1 삼각형에서, 깊이 1 m당, 정상 또는 시간에 따라 풉니다.
핵심 규칙은 **속도 상수의 단위가 그 반응의 차수와 맞아야 한다**는 것이며, 맞지 않는 문서는 격자를 만들기 전에 거부합니다.

```python
from simcase import Document, run, examples

reactor = run(Document.from_dict(examples.EXAMPLES["species_tubular_reactor"]))
reactor.concentration["C"]                     # 절점의 (N,) mol/m^3
reactor.summary()["balance"]["A"]["closure"]   # 깊이 1 m당 화학종 수지
```

제공 예제: [`species_tubular_reactor.json`](../../../../../../examples/simcase/species_tubular_reactor.json). 1 mm/s로 흐르는
100 mm × 5 mm 관에서 직렬 반응 A → B → C이며, 입구는 Danckwerts 조건(k_m = u와 공급 bulk 농도의 물질 전달), 출구는 자연
조건입니다.
두 번째 예제: [`species_channel_stokes_reactor.json`](../../../../../../examples/simcase/species_channel_stokes_reactor.json).
문서가 Stokes 흐름을 함께 푸는 20 mm × 2 mm 채널에서 A + B → C입니다(아래 `flow` 블록).

## 형상과 격자

`2d` 구성요소 하나를 가진 version 1 블록이며, [`flow.stokes2d`](flow2d.md)의 영역 경로로 `mesh.element_size`에 따라 격자를
만듭니다. 배경에는 재료가 있어야 합니다. 매질의 이름만 주는 로컬 기록이면 되고(`source`만 있어도 됩니다), 빈 특징은 구멍이며
그 경계는 `outer`입니다. 축대칭 구성요소는 이름으로 거부합니다. 엔진에 축대칭 형식이 없기 때문입니다.

## 물리 키

- `species: {이름: {...}}`: 각각 `diffusion_coefficient`(값 하나) 또는 `diffusion_coefficient_per_region`
  (`{영역: 값}`, 모든 재료 영역)과 선택적 `elements: {원소: 개수}`. 모든 화학종에 원소를 주면, 원소를 보존하지 않는 반응(부피나 표면)은
  거부합니다.
- `reactions: [ ... ]`와 `surface_reactions: {경계: [ ... ]}`. 반응마다:
  - `stoichiometry: {화학종: ν}`, 반응물은 ν < 0;
  - `forward_rate_constant` 또는 `forward_arrhenius: {pre_exponential_factor, activation_energy}`;
  - 선택적 `reverse_rate_constant` 또는 `reverse_arrhenius`;
  - 선택적 `forward_orders`와 `reverse_orders`(`{화학종: 정수}`). 촉매와 생성물을 포함해 어떤 화학종이든 가리킬 수 있습니다;
  - 선택적 `reaction_enthalpy`, 부피 반응에만(그러면 결과에 반응열 `heat_source_density`가 들어갑니다). 표면 반응에서는
    거부합니다.
- `advection_velocity: [x, y]`: 상수 벡터. 이것도 `flow`도 없으면 확산만 합니다.
- `flow: {...}`: 문서가 푸는 흐름([흐름 블록](#흐름-블록) 참고). `advection_velocity`와 함께 쓸 수 없습니다.
- `temperature`: Arrhenius 속도에 필요하며, 아니면 쓰지 않는다고 알립니다(`I-UNUSED-PROPERTY`).
- 경계 지도. 각각 `{경계: {화학종: ...}}`이며, 화학종–경계 쌍은 하나의 지도에만 들어갑니다:
  - `prescribed_concentration`;
  - `inward_species_flux`(확산 플럭스 n·D∇c, n은 바깥 법선, 안쪽이 양);
  - `mass_transfer`, `{mass_transfer_coefficient, bulk_concentration}`: 안쪽 플럭스 k_m (c_b − c).

  어떤 지도도 이름을 대지 않은 경계는 확산 플럭스가 0입니다(유출 또는 대칭, `I-DEFAULT-BOUNDARY`).
- `stabilization`: `"none"`(기본값) 또는 `"supg"`.
- 과도 연구(`{"type": "transient", "time": ...}`)에서는 모든 화학종의 `initial_concentration`, `time_stepping`(`"adaptive"`
  기본값 또는 `"fixed"`), `relative_tolerance`, `concentration_tolerance`.

## 속도 상수와 반응 차수

반응의 방향마다 n은 그 차수의 합입니다. 문서가 준 차수, 없으면 반응물(정방향) 또는 생성물(역방향)의 기본 |ν|입니다. 상수는
그 n과 자리에 해당하는 등록부 물리량으로 읽습니다:

| n | 부피 반응 | 표면 반응 |
|---|---|---|
| 0 | `zeroth_order_rate_constant`, mol/(m^3 s), mmol/(cm^3 s) | `surface_zeroth_order_rate_constant`, mol/(m^2 s), mol/(cm^2 s) |
| 1 | `first_order_rate_constant`, 1/s, 1/min | `surface_first_order_rate_constant`, m/s, cm/s |
| 2 | `second_order_rate_constant`, m^3/(mol s), cm^3/(mol s) | `surface_second_order_rate_constant`, m^4/(mol s), cm^4/(mol s) |
| 3 | `third_order_rate_constant`, m^6/(mol^2 s), cm^6/(mol^2 s) | `surface_third_order_rate_constant`, m^7/(mol^2 s), cm^7/(mol^2 s) |

다른 차원의 단위는 격자를 만들기 전에 상수의 경로에서 physmat의 코드로 거부합니다. 2A → B에 m^3/(mol s) 상수를 주고
`forward_orders: {"A": 1}`(따라서 n = 1)로 쓰면 거부 메시지는 다음과 같습니다:

```text
physics.s.reactions[0].forward_rate_constant: the forward rate of reactions[0] has total order n = 1 (its orders as given), so its constant is a first_order_rate_constant in 1/s (volume reaction); '3 m^3/(mol s)' does not read as one (E-UNIT-DIMENSION). With n = 1 the constant's SI unit is 1/s (E-UNIT-DIMENSION)
```

차수를 빼면 n은 기본값 2이고, 같은 상수를 받아들입니다. Arrhenius의 `pre_exponential_factor`도 같은 규칙을 따릅니다. 합이
3을 넘는 차수, 정수가 아닌 차수, 0이 아닌 Arrhenius `temperature_exponent`는 문서에서 거부하며, Python API는 이를 받습니다.

## 흐름 블록

`flow`는 [`thermal.conjugate2d`](conjugate_heat.md)처럼 [`flow.stokes2d`와 `flow.navier_stokes2d`](flow2d.md)의 키와 뜻을
그대로 받습니다:

- `model`: `"flow.navier_stokes2d"`(기본값) 또는 `"flow.stokes2d"`;
- `prescribed_velocity`(경계 하나 이상, 벽은 `[0, 0] m/s`, 입구는 [발달한 분포나 표](flow2d.md#속도-분포)도 됨), `traction`, `body_force_density`. 두 이름이 공유하는 점은 먼저
  쓴 이름의 값을 가지므로, 입구보다 벽을 먼저 씁니다;
- 흐름 키가 이름을 대지 않은 경계는 응력이 없습니다(`physics.<이름>.flow.traction.<변>`에 `I-DEFAULT-BOUNDARY`).

모든 영역의 재료는 `dynamic_viscosity`를, Navier–Stokes이면 `mass_density`도 각각 상수 하나로 줍니다.

**결합은 한 방향입니다.** 농도는 밀도도 점성도 바꾸지 않습니다. 흐름은 화학종 스텝보다 먼저, 정상 상태로 한 번만 풉니다.
과도 연구에서도 같습니다. 영역 격자는 먼저 flow2d의 모서리 규칙으로 나눕니다(세 꼭짓점 모두에 지정 속도가 있는 삼각형을
무게중심에서 나눕니다). 그다음 흐름과 화학종을 같은 격자에서 풉니다.

**출구의 속도.** 수송은 경계를 포함한 모든 곳에서 흐름 자신의 P2 속도를 씁니다. 변 위에서 u·n은 두 꼭짓점 값과 중점 값
사이의 2차식입니다. 응력이 없는 출구에서는 흐름 해석이 그곳에서 준 속도이며, 화학종 유형은 속도를 부과하지 않습니다.

**이산 흐름이 발산 없는 흐름에서 얼마나 떨어져 있는가.** Taylor–Hood P2/P1은 div u_h를 P1 압력 공간에 직교하게 만들 뿐,
요소마다 0으로 만들지는 않습니다. 요약의 `flow.maximum_divergence_ratio`는 삼각형들 중 |div u_h| · h_T / U의 최댓값입니다
(|div u_h|는 변 중점에서, h_T는 가장 긴 변, U는 가장 큰 |u_h|. 미끄럼 없는 벽에서 0으로 나누지 않도록 U는 전체 값입니다).
화학종에 미치는 영향: 방정식이 이류형이므로 수지에 `divergence_term` = ∫ c div u_h dA 항이 들어가며, 이것은 거짓 원천 또는
흡수원입니다. 농도는 압력과 같은 격자의 P1이므로 이 적분은 반올림 오차 수준으로 사라지고, 수지 closure는 영향을 받지
않습니다. 국소 오차는 사라지지 않습니다. 각 절점의 방정식은 ∫ w c div u_h dA를 보며, 이는 격자를 줄이면 작아집니다.
`flow.divergence_term_share`는 화학종마다 이 항을 가장 큰 경계 이류 유량으로 나눈 값이고,
`flow.maximum_divergence_ratio_at`은 가장 큰 비가 있는 삼각형의 무게중심 (x, y)입니다. 이 비율이 크면 흐름의 질량 오차가
화학종에 영향을 줍니다. 그 위치 근처에서 격자를 줄이십시오(그곳의 문서 격자 제어, 또는 더 작은 `element_size`). 흐름이 가장 빨리 변하는
곳으로, 보통 입구가 벽과 만나는 모서리입니다.

기준이 아닌 보고 값: 풀린 흐름에서의 가장 큰 셀 Péclet 수(`maximum_cell_peclet_number`), 경계별 바깥쪽 체적 유량, 경계 전체(변마다 한 번)의 순 체적 유량
`flow.net_volume_flow_per_depth` 및 가장 큰 경계 유량에 대한 비율, 압력 범위와 기준, 나눈 삼각형 수, Navier–Stokes이면
Newton 잔차와 반복 수.

흐름의 거부는 `physics.<이름>.flow`에 붙습니다: 수렴하지 않는 Navier–Stokes 반복(`E-DOMAIN`, 스텝 포함), 흐름 해석기의 거부,
알 수 없는 키나 모델, 경계 이름. 흐름 자신의 Python 경고는 그대로 전달합니다.

제공 채널, 0.25 mm(삼각형 2332개, 2026-12-22 측정): 가장 큰 |div u_h|·h/U는 0.099, 순 체적 유량은 입구 유량의
3.5e-16, 발산 항은 가장 큰 이류 유량의 1.5e-16~2.8e-16, 가장 큰 셀 Péclet 수는 17(SUPG), C는 2개 절점에서 0 아래(최소
−9.1e-5 mol/m^3)입니다. 가장 큰 비는 입구가 위쪽 벽과 만나는 모서리 옆 (0.065, 1.86) mm에 있습니다. 실행은 한 스레드에서
0.9 s 걸립니다(격자, 흐름, 화학종).

**아무것도 정하지 않는 정상 수준**은 격자 전에 `physics.<이름>.species.<화학종>`에서 거부합니다. 규칙은 엔진의 것
(`undetermined_levels`)입니다. 빠져나갈 곳이 없는 화학종, 또는 모든 반응이 보존하고 어떤 경계도 붙잡지 않는 조합입니다.
속도는 수준을 붙잡지 않습니다(들어오는 유체가 모르는 수준을 함께 가져옵니다). `advection_velocity`나 흐름 블록이
나르는 화학종도 어딘가에 지정 농도나 물질 전달(Danckwerts 입구), 또는 그것을 소비하는 반응이 있어야 합니다. 그 화학종에 대해 차수 0인 소비는 세지 않습니다. 수준과 상관없이 고정된
속도로 진행하므로 어떤 수준도 정하지 않습니다. 해석 뒤 엔진의 closure 검사는 두 번째
안전장치로 남습니다.

**변과 그 위에 놓인 선택**은 한 화학종에 둘 다 조건을 주거나 둘 다 표면 반응을 가질 수 없습니다. 격자를 만든 뒤 두 번째
이름을 그 경로(`physics.<이름>.<지도>.<경계>.<화학종>`)에서 거부합니다. 이 검사 전에는 둘에 쓴 플럭스를 두 번 셌습니다.
변 위에 놓인 쓰지 않는 선택은 이류 유입에 아무것도 더하지 않고 `W-INFLOW-NO-INLET`도 내지 않습니다. `flow` 블록도 같습니다. 같은 변에 놓인 `prescribed_velocity`와 `traction`의 두
이름은 두 번째 이름의 경로에서 거부하고(전에는 공유한 점에서 먼저 쓴 이름이 이기거나 traction이 버려졌습니다), 순 체적
유량은 바깥 변마다 한 번만 셉니다.

## 격자를 한 번 만들고 그 위에서 풀기(Python)

`simcase.species_transport2d_mesh(doc)`는 `run`이 만드는 영역 격자(`flow` 블록의 모서리 분할 전)와 영역 재료를
`(mesh, {region: material})`로 돌려주고, `simcase.solve_species_transport2d(doc, meshed)`는 그 위에서 풉니다.
`flow` 블록이 있으면 그 모서리 분할과 흐름 풀이, galerkin의 화학종 풀이, 결과까지이며 배열은 `run`과 비트 단위로 같습니다
(`tests/simcase/test_species_transport2d_exports.py`: `flow` 블록이 있는 정상 상태와 없는 정상 상태, 과도 상태).
요약은 진단을 포함해 벽시계 시간만 다릅니다. 격자 변이 없는 경계 이름은 `run`처럼 둘 다 거부하고, 다른 종류는 그 type에서
거부합니다.

`simcase.solve_species_transport2d(doc, meshed, progress=...)`는 `progress`를 galerkin의 풀이에 넘깁니다
([API](../galerkin/species_transport.md#api)). 시간 해석에서는 받아들인 걸음마다 그 뒤에 도달한 시각(s)과 그때까지의
걸음 수로 `progress(t, accepted, rejected)`를 부르고, 정상 해석에서는 부르지 않습니다. 읽기만 하므로 배열과 요약(벽시계
시간 빼고)은 있든 없든 같습니다. `run`은 콜백을 받지 않습니다.

`simcase.species_transport2d_least_steps(doc)`는 문서의 시간 해석에서 그 풀이가 적어도 밟는 걸음 수를 줍니다.
`time_stepping: "adaptive"`(기본)이면 출력 간격마다 1 / galerkin의 `MAX_STEP_SHARE`(8: 적응 걸음은 모두 제 간격의 그
몫 이하), `"fixed"`이면 간격마다 한 걸음입니다. 거절된 걸음, 끊는 시각, 오차 제어는 걸음을 더할 뿐입니다. 정상
해석은 0입니다. galerkin의 상수를 읽으므로 그 값을 따릅니다(`test_species_transport2d_exports.py`: 실행은 적어도 그만큼,
고정 걸음 실행은 꼭 그만큼 밟음).

## 결과

`species.transport2d-result-v1`, 필드 배치 `species-transport2d-p1-v1`(`flow` 블록이 있으면
`species-transport2d-p1-taylor-hood-flow-v1`). `fields.npz`에는 격자, `concentration`(화학종 × 절점.
과도 계산에서는 시각 × 화학종 × 절점이며 첫 시각은 초기 상태), `reaction_rate_density`(반응 × 절점, mol/(m^3 s), 마지막 상태),
그리고 엔탈피가 있으면 `heat_source_density`(W/m^3)가 들어갑니다. 요약에는 화학종별 엔진 수지(경계별 확산·이류 유입, 생성,
축적, closure, 깊이 1 m당. 시간 계산에서는 초기 농도가 지정 농도와 다른 경계가 첫 시각에 받아들인 양인 `first_instant_inflow`도 있으며 `diffusive_inflow`의 일부입니다), 최소 농도와 음수 절점 수, 가장 큰 셀 Péclet 수, Newton 반복 수 또는 수락·기각 스텝 수가
들어갑니다. `flow` 블록이 있으면 `fields.npz`에 `edges`, P2 자유도(절점, 그다음 변 중점)의 흐름 `velocity`, 절점의
`pressure`도 들어가고, 요약에는 위 보고 값을 담은 `flow` 블록이 있어 화학종을 나른 흐름을 확인할 수 있습니다.

**`W-INFLOW-NO-INLET`.** 속도가 경계로 들어오는데(u·n < 0) 그곳에 지정 농도도 물질 전달도 없는 화학종이 있으면, 그 경계의
`prescribed_concentration` 경로에 이 경고가 붙습니다. `simcase validate`에서는 영역의 변에 대해, `simcase run`에서는 모든 태그
경계에 대해 냅니다. 이류형에는 그곳의 유입 값이 필요하며, 없으면 Newton이 멈출 수 있습니다. 그래서 풀이가
실패하면 `E-DOMAIN`은 세분하거나 안정화하라는 조언 대신, 유입 값 없이 유동이 들어오는 변과 그 화학종을
알립니다(예: 입구 속도의 부호를 뒤집은 경우).

**`W-PRESCRIBED-FLOW`.** `flow` 블록의 입구를 지나는 풀린 유량이 `prescribed_velocity`의 유량과 1 % 넘게 다릅니다. 입구의
끝점이 먼저 적힌 벽의 속도를 갖는데 요소가 너무 적어 메우지 못한 것입니다(채널을 요소 하나가 가로지르면 3분의 1을 잃음).
`mesh.element_size`를 줄이세요. 요약의 `flow.prescribed_flow`가 밖으로 나가는 유량의 `requested`와 `actual`을 줍니다.
[`flow.stokes2d`](flow2d.md)와 같습니다.

**`W-LAMINAR-LIMIT`.** `flow` 블록의 흐름은 층류입니다. `mass_density`가 있는 유체 하나의 곧은 평판 채널이면 그
Reynolds 수 ρ v D_h / μ(풀린 평균 속도, D_h = 2H)가 요약의 `flow.duct_flow`에 있고, 2300을 넘으면 `physics.<name>.flow`에서
실제 흐름은 흔히 난류이며 그것이 나르는 화학종이 푼 것과 다를 수 있다고 경고합니다. [`flow.navier_stokes2d`](flow2d.md#관과-채널의-레이놀즈-수)와
같은 판정이고 같은 수입니다. 유체에 밀도가 없는 채널은 `duct_flow`에 `"judged": false`와 그 까닭을 적습니다. 다른 꼴은
판정하지 않습니다([층류 한계가 판정하지 않는 것](flow2d.md#층류-한계가-판정하지-않는-것)). 검사 자체가 실패하면 흐름 블록의 `W-CHECK-FAILED`가 그렇다고 알리고 결과는 그대로입니다.

**`W-CREEPING-INERTIA`.** `flow.stokes2d` 블록은 관성을 빼며, [`flow.stokes2d`](flow2d.md#느린-흐름이-빼는-관성) 문서와 같은
방식, 같은 수로 판정합니다(요약의 `flow.inertia_check`). 0.0447을 넘으면 `physics.<name>.flow`에서 흐름의 압력 강하나 유량이
1 % 넘게 어긋날 가능성이 크다고 경고하고 `"model": "flow.navier_stokes2d"`를 쓰라고 합니다. 이 수는 화학종이 아니라 흐름을
판정합니다. 배포한 흡수 채널(경고는 Re 86의 0.0446과 Re 100 사이에서 시작)에서 Stokes 블록과 Navier–Stokes 블록은 이만큼 다릅니다(채널의
Reynolds 수, 벽 흡수량, 출구로 나가는 양):

| Re | 벽 흡수량 | 출구 유출 |
|---|---|---|
| 86 | 0.08 % | 1.7 % |
| 200 | 0.18 % | 4.0 % |
| 600 | 0.47 % | 11 % |
| 2000 | 1.1 % | 32 % |

벽 흡수량은 1 % 안팎에 머물지만 유출은 그렇지 않습니다(Re 86에서 벌써 1.7 %). 벽 흡수량만 중요하면 그 까닭과 함께 경고를
`accept`해도 됩니다. 유출이 중요하면 `"model": "flow.navier_stokes2d"`(기본값)를 쓰십시오. 유체에 밀도가 없는 블록은 판정하지
않고 `inertia_check`가 까닭을 적습니다.

**`W-NEGATIVE-CONCENTRATION`.** 정상 결과나 어느 출력 시각에서든 화학종의 풀린 농도가 엔진의 허용치(가장 큰 |c|의
`1e-3`)보다 더 0 아래로 내려가면, 문서의 `physics.<이름>.species.<화학종>`에 가장 낮은 값과 함께 이 경고가 붙습니다.
이 경고는 `summary.json`에 들어가고, `simcase run --strict`는 3으로 끝납니다(결과는 기록됨). physics 블록의
`"accept": {"W-NEGATIVE-CONCENTRATION": "<이유>"}`로 승인합니다.

메시지는 가장 낮은 값이 있는 곳(과도 실행의 출력 시각, 절점의 위치)과 거기의 셀 페클레 수를 적고, 그 수로 가능성이 큰
원인을 댑니다. 1보다 크면 메시가 풀지 못하는 앞면입니다. 거기서 메시를 세분하십시오. 과도 실행에서는 시간 단계를
줄여도 없어지지 않습니다. 1보다 작고, 과도 실행에서 거기의 확산층 √(D t)가 셀 두 개(h는 그 절점의 가장 긴 변)보다
얇으면 메시보다 얇은 변화입니다. 시작에서 뛰어오르는 지정 값 옆에서 일관된 질량이 아래로 넘칩니다. 거기서 메시를
세분하십시오. 시간 단계를 줄여도 없어지지 않습니다. 약 h²/(6 D)보다 긴 단계는 층을 풀지 않은 채 그 골을 가릴 수
있으나 권하지 않습니다. t는 실행의 시작부터 셉니다. 켜지는 열원이나 유동도 그렇습니다. 그 밖에는 메시가 풀지 못하는
변화입니다. 반응 속도가 농도에 비선형이면
반응에 두 번째의 음의 해가 있을 수 있다는 것도 적습니다. 반응에 들지 않는 화학종이 주어진 가장 큰 값보다 높아지면
그것도 알립니다. 다만 `W-CONCENTRATION-RANGE`가 그 상승을 알리면 이 글은 음의 부분만 말합니다(한 발견에 한 경고). 함께 배포하는 Stokes 채널(`species_channel_stokes_reactor`)을 빈 상태에서 1 mm로 시간에 따라 풀면,
1 s에 입구 가까운 벽에서 셀 페클레 수 17로 −0.308 mol/m³까지 내려갑니다. 상대 허용치를 1e-3 대신 1e-6으로 하면
−0.3077이지만, 메시는 0.5 mm에서 −0.165, 0.25 mm에서 −0.086, 0.125 mm에서 −0.025로 셀 크기에 거의 비례합니다.
단계가 아니라 메시를 세분하십시오. 여기서는 세분이 비쌉니다. 4 s까지의 실행이 0.125 mm에서 162단계, 22분 걸렸고,
1 mm에서는 약 4 s였습니다. 아래로의 넘침은 미끄럼 없는 벽을 따라 앞면을 타고 가며, 앞면이 지나가면 사라집니다
(20 s부터 가장 낮은 값은 +0.08 mol/m³).

**모서리에서 만나는 지정 농도.** `prescribed_concentration` 값이 다른 두 경계의 절점은 무엇을 먼저 적었든, 그 절점 옆에서
유체가 더 많이 들어오는 경계의 값을 갖습니다. 그래서 벽 옆의 입구는 지정한 농도를 그대로 싣습니다
([규칙](../galerkin/species_transport.md#정식화)). 그곳으로 들어오는 유체가 없으면 나중에 적은 경계가 값을 정합니다. 요약에는
`corner_nodes_taken_from`(`{화학종: {경계: {값을 정한 경계: 절점 수}}}`)과 `prescribed_inflow`(지정 농도가 있는 입구마다 요청한
이류 유입 `∫ c max(0, −u·n) ds`와 실제 값, mol/(m s). 같은 경계로 나가는 양은 빼지 않습니다)가 있습니다.

유입을 지키면, 입구를 먼저 적었던 문서에서는 모서리의 도약이 더 가팔라져 그 옆의 최댓값이 커집니다. 입구 농도 1 mol/m^3에서
위 채널의
0.5 mm는 1.081에서 1.096으로, 셀 Péclet 수 63(폭 방향 요소 8개, D = 10⁻³ u H)에서는 `supg`가 1.017에서 1.182로, 안정화가 없으면
1.019에서 1.457로 커집니다. 벽을 먼저 적은 같은 문서가 전부터 내던 값이며, 메시를 곱게 하면 줄어듭니다. 폭 방향
요소 8, 16, 32, 64개에서 1.182, 1.165, 1.136, 1.088입니다.

**`W-PRESCRIBED-INFLOW`.** 농도가 다른 입구 둘이 만나면 둘 다 지킬 수 없습니다. 유입이 작은 쪽의 실제 유입이 그 화학종의 가장 큰
지정 유입의 1 %보다 많이 어긋나면 이 경고가 붙습니다. 차이는 요소 크기에 비례해 줄어듭니다.

**`W-CONCENTRATION-JUMP`.** 두 경계의 지정 농도가 다르고 틈 없이 맞닿으면(흡수하는 벽 옆의 입구도 그렇습니다) 각 θ인 모서리 옆의
확산 플럭스가 D Δc/(θ r)입니다. 요소를 반으로 줄일 때마다 한쪽의 `diffusive_inflow`는 (D Δc/θ) ln 2만큼 커지고 다른 쪽은 그만큼
작아집니다(직각에서 2 D Δc/π · ln 2). 그래서 각각은 메시의 값입니다. 둘의 합, 이류 유입, 모서리에서 떨어진 농도는 영향을 받지
않습니다. 합을 쓰거나 두 경계 사이에 틈을 두세요.

**`W-CONCENTRATION-LAYER`.** 빠른 반응은 농도의 변화를 두께 sqrt(D/k)의 층에, 지정한 값을 향한 흐름은 두께 D/u의 층에 가둡니다. 선형 요소는
곧으므로 층만큼 두꺼우면 농도와 총 반응량이 틀립니다. 풀이는 수렴하고 수지도 닫힙니다. D = 1e-8 m²/s, k = 0.1 m³/(mol s), 표면 1 mol/m³인
2 A → B는 10 mm를 요소 10개로 나누면 29 %, 40개면 4 %, 80개면 1 % 더 많이 소비합니다. 이제 정상 풀이가 요소마다 빠뜨린 굽음
|u·∇c − R| h²/(8 D)을 어림하고(흐름이 더 빠르면 h²/(8 D) 대신 h/(2 |u|), 흐름 없는 1차 반응 하나면 c의 (h √(k/D))²/8), 가장 큰 농도의 6.5 %를
넘으면 경고합니다. 경고는 `physics.<이름>.species.<화학종>`에 붙고 위치와 요소 크기를 알립니다.

- 이 어림은 살펴볼지를 정할 뿐, 값이 얼마나 틀렸는지를 말하지 않습니다.
- 과도 풀이는 판정하지 않습니다.
- 모든 화학종이 가장 큰 농도를 함께 척도로 씁니다. 다른 것보다 옅은 화학종은 자기 크기에 비해 더 틀려도 알리지 않을 수 있습니다.

**`W-CONCENTRATION-RANGE`.** 확산, 흐름, 소비로는 지정·벌크·초기 농도의 가장 큰 값보다 높아질 수 없고, 확산, 흐름, 생성으로는 가장 작은 값보다
낮아질 수 없습니다. 반응이나 들어오는 유속이 그 화학종을 만들지(또는 쓰지) 않는 쪽으로 해가 폭의 1 % 넘게 벗어나면, 어느 출력 시각이든 그
화학종에 이 경고가 붙습니다. `"supg"`가 줄이지만 없애지는 못하는 유출 층 옆의 넘침과, 메시에 비해 너무 짧은 시간 단계를 잡습니다. 가장 큰 값의
0.1 %보다 많이 0 아래로 내려가면 `W-NEGATIVE-CONCENTRATION`이 대신 말합니다. 두 경고 모두 위처럼 `accept`로 승인하며, 해는 바뀌지 않습니다.

**`W-TIME-STEP`.** `"time_stepping": "fixed"`이면 연구 시각 사이가 아무리 멀어도 한 걸음으로 풉니다. 실행이 적분기가 걸음마다 어림한 오차를 더해, 그 합이 한 화학종의 가장 큰 농도의
4 %를 넘으면 `study.time`에 경고합니다. 두 걸음 만에 한 점을 지나간 전선은 그곳에서 말없이 49 % 틀렸습니다. 고치는 길은 기본값 `"adaptive"`이고, 같은 시각의 결과를 줍니다. 갑자기 시작한
뒤에는 고정 걸음을 늘려도 천천히 나아집니다. 적응 걸음은 판정하지 않습니다. 코드는 위처럼 승인합니다.

무작위 문서 396개를 32배 짧은 걸음과 견주었더니, 5 % 넘게 틀린 242개를 모두 알렸고, `"adaptive"`로 다시 푼 63개 가운데 62개가 1 % 안이었으며 경고는 모두 사라졌습니다.
1 % 안인 72개 가운데 5개에서도 울렸습니다(6.9 %, 오차 0.5–0.9 %). 기준은 5 % 이하였으므로 등록 후 미충족입니다. 걸음마다의 어림을 부호 없이 더하므로 합이 오차보다 클 수
있습니다.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

기준은 코드보다 먼저 등록했습니다(해석기는 [엔진 검증](../galerkin/species_transport.md#검증)). 시험은
`tests/simcase/test_species_transport2d.py`입니다. 2026-12-22 측정:

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| K1 | n = 0~3, 부피와 표면, 준 차수와 기본 차수, 두 방향: 모든 (n, 차수 m의 단위) 쌍 | m = n이면 실행되고 상수가 SI로 엔진에 전달; m ≠ n이면 격자 전에 기대 단위와 함께 거부 | 120개 경우: 충족; Arrhenius A와 위의 2A → B 경우: 충족 |
| K2 | 문서 실행과 같은 격자에서 엔진 직접 호출 비교: (a) Danckwerts, (b) Robertson 과도, (c) 물질 전달과 표면 반응, SUPG 있음과 없음 | 농도, 속도, 수지가 비트까지 같음 | 같음: 충족 |
| K3 | mmol/cm^3, cm^2/s, 1/min, cm^3/(mol s), 분 단위로 쓴 Robertson 문서; kJ/mol의 Arrhenius 경우 | 1e-12까지 같은 SI 결과 | 충족 |
| K4 | 요소 크기 2, 1, 0.5 mm의 Danckwerts 반응기(Pe = 1, Da = 1)를 `refsol.reacting_species`와 비교 | 출구 비 ≤ 1e-3; L2 차수 [1.85, 2.15] | 2.1e-7; 1.92: 충족 |
| K5 | 알 수 없는 화학종, 원소 불균형, 온도 지수, 온도 없는 Arrhenius, 알 수 없는 경계, 두 지도에 든 쌍, 부피 원천, 정상 연구의 과도 키, 축대칭 | 이름으로 거부 | 충족 |
| K6 | 유입 값이 없는 유입 변 | validate와 run에서 `W-INFLOW-NO-INLET`; 유입 값이 있으면 없음 | 충족 |

`flow` 블록은 수정안 1로 추가했습니다(첫 실행 전에 등록):

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| K2(d) | 채널: 0.25 mm와 1 mm(모서리 삼각형 분할)의 Stokes, 0.25 mm의 Navier–Stokes | 흐름이 `flow.stokes2d` / `flow.navier_stokes2d` 실행과 비트까지 같음; 화학종이 그 흐름 결과로 한 엔진 직접 호출과 비트까지 같음 | 같음: 충족 |
| K5 | 알 수 없는 모델이나 키, `advection_velocity`와 함께 쓴 `flow`, 빠진 점성이나 밀도, 알 수 없는 경계, 두 흐름 지도에 든 경계, 지정 속도 없음 | 경로와 함께 이름으로 거부 | 충족 |
| 진단 | 흐름의 `I-DEFAULT-BOUNDARY`; 수렴하지 않는 Navier–Stokes 반복; 유입 값이 없는 입구 | `physics.<이름>.flow…`에; `physics.<이름>.flow`에 `E-DOMAIN`; validate와 run에서 `W-INFLOW-NO-INLET` | 충족 |
| 필드 | 속도, 압력, 변 저장 | 흐름 결과와 같음 | 충족 |
| 예제 | 제공 채널 | closure ≤ 가장 큰 수지 항의 1e-10 | 최대 2.6e-15(A, B, C): 충족. 2026-12-24부터 엔진이 어긋난 수지에 Newton을 한 단계 더 합니다. 그전에는 1.95e-10, 2.46e-10 |

모서리에서 만나는 지정 농도(2026-12-23, 코드보다 먼저 등록한 기준. 시험은
`tests/simcase/test_species_transport2d_corners.py`와 `tests/galerkin/test_species_transport_corners.py`):

| 사례 | 기준 | 측정 |
|---|---|---|
| 2 mm 채널, 입구 1, 벽 0 mol/m^3, 경계를 세 가지 순서로 적음: 상수 속도와 `flow` 블록에서 0.5, 0.25, 0.125 mm, 과도는 0.5 mm | 입구의 이류 유입이 c u H와 1e-10 안; 어느 순서에서나 농도가 비트까지 같음 | 반올림 안; 같음: 충족. 고치기 전에는 `flow` 블록에서 입구를 먼저 적으면 20.8 %(0.5 mm)에서 5.2 %(0.125 mm)를 잃었습니다 |
| 벽을 먼저 적은 문서와 배포 예제 | 농도가 고치기 전과 비트까지 같음; 확산 유입의 합이 1e-12 안 | 같음; 3e-17: 충족 |
| 모서리에서 만나는 입구 둘 | 잃은 양이 어느 순서에서나 \|Δc\| u h/2와 1e-10 안; 1 %를 넘으면 경고 | 충족 |

`flow` 블록의 층류 한계(코드 전에 등록, 2027-01-02; `tests/simcase/test_laminar_limit_carried_flows.py`):

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| L1 | 흡수 채널의 점성을 1, 43, 50, 1150, 2400, 5000으로 나눔(Re 2–10,000), Stokes와 Navier–Stokes 블록, 같은 흐름의 `flow.stokes2d` / `flow.navier_stokes2d` 문서와 견줌 | 같은 코드, 같은 Reynolds 수; 2300 위에서 조용한 것 없음 | 비트까지 같음; Re 4800과 10,000에서 `W-LAMINAR-LIMIT`, 2300.0에서는 없음: 충족 |
| L1 | 배포 예제와 기존 시험 | 새 경고 없음; 결과 배열 비트 그대로 | 화학종 시험의 새 경고 0; `flow` 블록이 있는 배포 예제 둘의 배열이 같음: 충족 |
| L1 | 유체에 밀도가 없는 블록(배포한 반응기) | 경고 없음, 요약이 까닭을 적음 | 충족 |
| L1 | 더한 시간 | 실행의 1 % 아래 | 흡수 채널 10.3 s 중 76 ms(0.74 %): 충족 |
| L1i | `flow.stokes2d` 블록의 느린 흐름 관성을 `flow.stokes2d`처럼 판정 | 점성 / 1, 43, 50, 1150, 5000에서 `flow.stokes2d`와 같은 수와 코드 | 비트까지 같음: 충족 |
| L1i | `flow.stokes2d` 블록의 느린 흐름 관성: 그 비용 | 더한 시간이 실행의 1 % 아래 | 10.3 s 중 415 ms(4.0 %; 아래의 번호 매기기 뒤 11.5 s 중 약 290 ms, 2.5 %): **등록, 미충족**. 그래도 넣었으며, 등록의 "미충족이면 넣지 않음"에서 벗어납니다: 검사는 실행마다 0.05–0.4 s이고, 없으면 Stokes 블록이 최대 32 % 다른 유출을 말없이 돌려줍니다. P2 번호는 다시 만들지 않고 풀이의 변에서 읽습니다(같은 정수) |

### 메시 경고(2026-12-24)

코드보다 먼저 등록했고 수정안이 하나 있습니다. 무작위 문서(화학종 1~3개; 반응 없음, 1차, 2차, 연쇄, 표면 반응; 셀 Péclet 수 150까지)를 따로 짠
1차원 유한 체적 풀이와 비교했습니다. 오차는 농도와 총 반응량의 오차 가운데 큰 것입니다. 문턱은 바꾸지 않았습니다. 시험:
`tests/simcase/test_species_resolution.py`.

| Id | 기준 | 첫 표본(19,286개) | 수정 뒤 새 표본(14,092개) |
|---|---|---|---|
| R1 | 5 % 초과인데 아무 경고도 없는 것 0.5 % 이하, 10 % 초과는 0개 | 5,167개 중 6개, 최대 7.2 % | 3,648개 중 3개, 최대 6.2 %: 충족 |
| R2 | 1 % 미만에서 `W-CONCENTRATION-LAYER` 2 % 이하 | 11,891개 중 73개 | 8,841개 중 65개: 충족 |
| R3 | 권한 크기로 다시 풀면 90 %에서 경고가 사라지고 95 %에서 오차 5 % 이하 | 837개 중 752개에서 사라짐: 미충족; 5 % 초과 24개 | 633개 중 631개에서 사라짐; 5 % 초과 0개: 충족 |
| R4 | `W-CONCENTRATION-RANGE`는 해가 범위를 1 % 벗어난 곳에서만, 빠짐없이 나고, 기준 답은 벗어나지 않음 | 고른 농도의 반올림을 알림: 미충족 | 479개, 놓침 0: 충족 |

첫 표본 뒤의 수정: 권하는 크기가 D/u도 따르고, 농도의 1e-6보다 작은 벗어남은 반올림으로 봅니다.

## 한계

- 상수 값만: 위치나 시간 콜백, 부피 원천이 없습니다.
- 합 3 이하의 정수 차수; 지수 0의 Arrhenius.
- 엔진의 한계가 그대로 적용됩니다. `stabilization`이 `"none"`이고 셀 Péclet 수가 1을 넘으면 실행은
  `W-CELL-PECLET-UNSTABILIZED`(엔진의 `CellPecletWarning`)를 냅니다. 0차 소비는 0에서 멈추지 않습니다. 반응은 모든 영역에서 일어납니다
  ([엔진 한계](../galerkin/species_transport.md#한계)).
- 상수 속도, 또는 `flow` 블록이 한 번 푸는 정상 흐름(한 방향: 농도에 따른 밀도나 점성 없음, 과도 흐름 없음).
  다중물리 속도 포트는 지금 계획하지 않습니다.
- `flow` 블록은 층류이며, 층류 한계로는 곧은 채널에서 Re 2300을 넘을 때만 판정합니다. `flow.stokes2d` 블록은 이제 흡수
  채널에서 Re 약 86 위에서 뺀 관성을 경고합니다. 그곳에서 벽 흡수량은 Navier–Stokes와 1.1 %까지, 출구 유출은 32 %까지 다릅니다(위).
  이 수는 채널 전체의 흐름을 판정하므로 긴 채널은 늦게 경고합니다. 흡수 채널을 높이의 100배 길이로 늘리면(요소 0.1 mm) Re 약
  425까지 조용하지만, 출구 유출은 Re 300에서 6.0 %, Re 420에서 8.3 %(0.0440, 한계 바로 아래) 다르고 벽 흡수량은 0.03 % 안입니다.
- 구성요소 하나, 평면 2D. Python, 명령줄, Studio의 2D 물리 화면
  ([Studio](workspace.md#2d-화면의-화학종-수송)); Studio의 다른 경로는 거절합니다.
