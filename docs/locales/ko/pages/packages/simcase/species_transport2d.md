# 화학종 수송 문서(`species.transport2d`)

[English](../../../../../packages/simcase/species_transport2d.md) | **한국어**

[문서 홈](../../README.md) · [simcase 개요](overview.md) · [문서 형식 0.3](document_format.md)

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

## 형상과 격자

`2d` 구성요소 하나를 가진 version 1 블록이며, [`flow.stokes2d`](flow2d.md)의 영역 경로로 `mesh.element_size`에 따라 격자를
만듭니다. 배경에는 재료가 있어야 합니다. 매질의 이름만 주는 로컬 기록이면 되고(`source`만 있어도 됩니다), 빈 특징은 구멍이며
그 경계는 `outer`입니다. 축대칭 구성요소는 이름으로 거부합니다. 엔진에 축대칭 형식이 없기 때문입니다.

## 물리 키

- `species: {이름: {...}}`: 각각 `diffusion_coefficient`(값 하나) 또는 `diffusion_coefficient_per_region`
  (`{영역: 값}`, 모든 재료 영역)과 선택적 `elements: {원소: 개수}`. 모든 화학종에 원소를 주면, 원소를 보존하지 않는 반응은
  거부합니다.
- `reactions: [ ... ]`와 `surface_reactions: {경계: [ ... ]}`. 반응마다:
  - `stoichiometry: {화학종: ν}`, 반응물은 ν < 0;
  - `forward_rate_constant` 또는 `forward_arrhenius: {pre_exponential_factor, activation_energy}`;
  - 선택적 `reverse_rate_constant` 또는 `reverse_arrhenius`;
  - 선택적 `forward_orders`와 `reverse_orders`(`{화학종: 정수}`). 촉매와 생성물을 포함해 어떤 화학종이든 가리킬 수 있습니다;
  - 선택적 `reaction_enthalpy`(그러면 결과에 반응열 `heat_source_density`가 들어갑니다).
- `advection_velocity: [x, y]`: 상수 벡터. 없으면 확산만 합니다.
- `temperature`: Arrhenius 속도에 필요하며, 아니면 쓰지 않는다고 알립니다(`I-UNUSED-PROPERTY`).
- 경계 지도. 각각 `{경계: {화학종: ...}}`이며, 화학종–경계 쌍은 하나의 지도에만 들어갑니다:
  - `prescribed_concentration`;
  - `inward_species_flux`(확산 플럭스 −n·D∇c, 안쪽이 양);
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

## 결과

`species.transport2d-result-v1`, 필드 배치 `species-transport2d-p1-v1`. `fields.npz`에는 격자, `concentration`(화학종 × 절점.
과도 계산에서는 시각 × 화학종 × 절점이며 첫 시각은 초기 상태), `reaction_rate_density`(반응 × 절점, mol/(m^3 s), 마지막 상태),
그리고 엔탈피가 있으면 `heat_source_density`(W/m^3)가 들어갑니다. 요약에는 화학종별 엔진 수지(경계별 확산·이류 유입, 생성,
축적, closure, 깊이 1 m당), 최소 농도와 음수 절점 수, 가장 큰 셀 Péclet 수, Newton 반복 수 또는 수락·기각 스텝 수가
들어갑니다.

**`W-INFLOW-NO-INLET`.** 속도가 경계로 들어오는데(u·n < 0) 그곳에 지정 농도도 물질 전달도 없는 화학종이 있으면, 그 경계의
`prescribed_concentration` 경로에 이 경고가 붙습니다. `simcase validate`에서는 영역의 변에 대해, `simcase run`에서는 모든 태그
경계에 대해 냅니다. 이류형에는 그곳의 유입 값이 필요하며, 없으면 Newton이 멈출 수 있습니다.

## 검증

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

## 한계

- 상수 값만: 위치나 시간 콜백, 부피 원천이 없습니다.
- 합 3 이하의 정수 차수; 지수 0의 Arrhenius.
- 이 판에서는 상수 속도만.
- 구성요소 하나, 평면 2D. headless입니다(Python과 명령줄; Studio는 돌리지 않습니다).
