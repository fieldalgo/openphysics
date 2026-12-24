# 2D 전기화학 (`electrochemistry.secondary2d`, `electrochemistry.tertiary2d`)

[English](../../../../../packages/simcase/electrochemistry2d.md) | **한국어**

[문서 홈](../../index.md)

두 형식은 평면 전기화학 셀의 전류 분포를 [`galerkin.electrochemistry`](../galerkin/electrochemistry.md)로 P1
삼각형 위에서, 깊이 1 m당으로 풉니다.

- `electrochemistry.secondary2d`는 조성이 균일한 옴 전해질입니다. 모든 전극이 전위 고정이면 **1차** 분포이고,
  Butler–Volmer나 선형 전극, 또는 다공성 전극이 있으면 **2차** 분포입니다.
- `electrochemistry.tertiary2d`는 희박 화학종을 정상 상태나 시간에 따라 수송합니다(**3차** 분포). 수송은
  전기적 중성을 쓰는 Nernst–Planck이거나, 지지 전해질 속 확산과 옴 전위입니다.

기하는 `2d` 성분 하나인 version 1 블록이고, [`em.electrostatics2d`](em_electrostatics2d.md)의 영역 경로로
`mesh.element_size`에 따라 메시를 만듭니다. 빈 특징은 절연된 구멍이고, 그 경계는 `outer`입니다.

```python
from simcase import Document, run

cell = run(Document.load("examples/simcase/electrochemistry_secondary_cell.json"))
cell.inward_current_per_depth()   # {"left": 2.88e-3, "right": -2.88e-3} A/m, 전해질로 들어가면 양수
layer = run(Document.load("examples/simcase/electrochemistry_binary_layer.json"))
layer.concentration["M"]          # 절점마다 (N,) mol/m^3
layer.summary()["relative_species_balance"]
```

제공되는 예제:
- [`electrochemistry_secondary_cell.json`](../../../../../../examples/simcase/electrochemistry_secondary_cell.json):
  - 절연 막대가 있는 2 mm × 1 mm 셀;
  - 왼쪽의 Butler–Volmer 양극(α_a = 0.3, α_c = 0.7, 0.1 V)과 0 V로 고정한 상대 전극.
- [`electrochemistry_binary_layer.json`](../../../../../../examples/simcase/electrochemistry_binary_layer.json):
  양이온을 1 mm Nernst 층을 지나 석출하는 이원 전해질(z₊ = 2, z₋ = −1).
- [`electrochemistry_porous_transient.json`](../../../../../../examples/simcase/electrochemistry_porous_transient.json):
  - 다공성 분리막 뒤의 다공성 전극. 분리막 바깥 면에 이원 전해질을 고정합니다;
  - 집전체를 1초 동안 −50 mV로 바꿉니다.

## 재료

영역의 재료는 로컬 레코드입니다. 그 `electrical_conductivity`(S/m)는 전해질의 전도도이고, 다공성 영역에서는
그곳의 유효 전도도입니다.

- **읽는 경우:** `electrochemistry.secondary2d`, 그리고 `"transport": "supporting-electrolyte"`인
  `electrochemistry.tertiary2d`.
- **Nernst–Planck:** 전도도는 농도에서 나옵니다. 주어진 값은 `I-UNUSED-PROPERTY`로 알립니다.
- **라이브러리 레코드 없음:** physmat 라이브러리에는 전해질 레코드가 없습니다.

## 물리 키

**두 형식 공통:**
- `temperature`: 필수(f = F/(R T)를 정함).
- `electrodes: {boundary: reaction}`: 경계마다 반응 하나. 옆변과 그 위의 선택처럼 메시 변을 공유하는 경계에 함께 줄 수 없고, 하나가 전극이고 다른 하나가 지정 전위일 수도 없습니다. 반응은 다음을 받습니다:
  - `exchange_current_density`: 필수;
  - `electrode_potential`: 경계에서 필수;
  - `kinetics`: `"butler-volmer"` 또는 `"linear"`, 필수;
  - `anodic_transfer_coefficient`와 `cathodic_transfer_coefficient`: 기본값 0.5;
  - `equilibrium_potential`: 기본값 0 V.
- `prescribed_electric_potential: {boundary: V}`: 1차 전극이나 기준.
- `inward_current_density: {boundary: A/m^2}`: 2차, 그리고 3차의 지지 전해질 모드.
- `porous_electrodes: {region: {...}}`:
  - `specific_interfacial_area`;
  - `electrical_conductivity`: 고체의 유효 전도도;
  - `porosity`와 `effective_transport_factor`: 기본값 1;
  - `reaction`: `electrode_potential`을 뺀 전극 키.
- `prescribed_electrode_potential: {boundary: V}`: 다공성 전극의 집전체.

**`electrochemistry.tertiary2d`에 더해지는 키:**
- `transport`: `"nernst-planck"` 또는 `"supporting-electrolyte"`, 필수.
- `species: {name: {charge_number, diffusion_coefficient}}`.
- `eliminated_species`: Nernst–Planck에서 필수. 전기적 중성이 이 화학종을 풀고, 적힌 위치와 상관없이 엔진에
  마지막으로 넘어갑니다(엔진은 마지막 화학종을 소거하며, 여기서는 JSON 키 순서가 물리를 나르지 않습니다).
- 각 반응에: `electrons`(기본값 1), `stoichiometry`, `anodic_orders`, `cathodic_orders`,
  `reference_concentration`. 화학종을 키로 씁니다. Nernst–Planck에서는 Σ z ν가 `electrons`와 같아야 합니다. 요약의
  `reactions`는 엔진이 받는 대로 반응마다 값을 줍니다. `electrons`를 빼먹은 반응에는 `electrons_defaulted`가 true입니다
  (`simcase summary`는 "n = 1 (default)"로 찍습니다).

**`stoichiometry`의 부호.** ν_j는 **산화(양극) 반응에서 n 전자당 생성되는** 화학종 j의 몰 수입니다. 전해질로
들어가는 j의 유속은 ν_j i_n/(n F)이고, i_n은 양극 방향이 양수입니다. 따라서 환원 반응이 소비하는 화학종의 ν는 양수,
환원 반응이 만드는 화학종의 ν는 음수입니다. 구리 석출 Cu²⁺ + 2e⁻ → Cu를 양극 방향 Cu → Cu²⁺ + 2e⁻로 쓰면 다음과 같습니다:

```json
"left": {"kinetics": "butler-volmer", "exchange_current_density": "10 A/m^2", "electrode_potential": "-0.03 V",
         "electrons": 2, "stoichiometry": {"Cu": 1}, "cathodic_orders": {"Cu": 1},
         "reference_concentration": {"Cu": "100 mol/m^3"}}
```

이 음극에서 i_n < 0이므로 Cu는 전해질을 떠나고(ν i_n/(n F) < 0), 그곳에서 고갈됩니다. `"Cu": -1`로 쓰면 음극이
소비해야 할 구리를 만듭니다. 2 mm 셀(100 mol/m³, D 7.2e-10 m²/s)에서 Cu는 82로 떨어져야 할 곳에서 126 mol/m³까지
올랐고, 전류는 64 % 컸습니다.

**돌기는 하지만 의도한 것이 아닐 반응.** 아래는 반응의 경로(`physics.<entry>.electrodes.<boundary>` 또는
`physics.<entry>.porous_electrodes.<region>.reaction`)에 붙는 경고이며, `"accept"`로 받습니다. 그렇지 않으면
`simcase validate --strict`가 거부합니다.
- `W-STOICHIOMETRY-SIGN`(지지 전해질 모드). 양의 환원 차수를 가진 화학종의 ν ≤ 0이거나, 양의 산화 차수를 가진
  화학종의 ν ≥ 0입니다. 거부가 아니라 경고인 까닭은, 제 반응을 빠르게 하는 생성물은 일부러 이런 부호를 갖기
  때문입니다. Nernst–Planck에서는 Σ z ν = n이 하전 화학종 하나의 틀린 부호를 이미 거부합니다.
- `W-REACTION-NO-SPECIES`. 반응이 `stoichiometry`에 화학종을 적지 않았거나 모든 ν가 0입니다. 그 전류는 화학종을
  옮기지 않으므로 아무것도 고갈되지 않고 한계에 이르지 않습니다. 위 셀에서는 0.0176 대신 0.0222 A/m가
  나왔습니다.
- `W-REACTION-CONCENTRATION-INDEPENDENT`. 반응에 `anodic_orders`도 `cathodic_orders`도 없거나, 선형 운동론입니다.
  그 전류는 어떤 농도에도 의존하지 않고 한계 전류가 없습니다. 위 셀에서는 0.0222 A/m가 나왔습니다.
- `bulk: {boundary: {"concentration": {species: c}, "electric_potential": V}}`: 모든 화학종. Nernst–Planck에서는
  1e-12까지 전기적으로 중성이어야 합니다.
- `prescribed_concentration`(지지 전해질 모드만)과 `inward_species_flux`. 이름들이 함께 갖는 메시 변에서 한 화학종은 농도 하나만 받고, 농도가
  지정된 곳에서는 유속을 받지 않습니다.
- `initial_concentration: {species: c}`: 과도 해석에서 필수. 없으면 엔진은 첫 bulk 경계의 값에서 시작하는데,
  그것은 키 순서에 달려 있습니다.
- `porous_media: {region: {porosity, effective_transport_factor}}`: 반응 없는 다공성 영역(분리막).

**경계.** 경계 하나는 조건을 하나까지 받습니다. 어떤 키도 이름 짓지 않은 경계는 절연되며(전류와 화학종 유속
없음), `I-DEFAULT-BOUNDARY`로 알립니다. 이 알림은 이름이 아니라 곡선을 비교합니다: 곡선이 모두 이름 지은 경계 선택
아래에 있는 변에는 알림이 없고, 일부만 그 아래에 있는 변에는 "part of boundary … has no condition"(경계 …의 일부에
조건 없음)이라고 적습니다. 변과 그 위의 선택처럼 같은 메시 변을 가리키는 두 이름은 하나가 전극이고 다른 하나가 `bulk`이거나,
그 전극의 `stoichiometry`에 있는 화학종의 `prescribed_concentration`일 수 없습니다. 농도를 지정한 곳에서는 반응이 만들거나 쓰는 양이
아무 효과도 내지 못하기 때문입니다.

**스터디.**
- 2차: `{"type": "single"}`.
- 3차: `{"type": "single"}`(정상), 또는 `{"type": "transient", "time": ...}`(`initial_concentration`에서
  출발해 그 시각들에서 후진 Euler). 과도 해석은 따로 있는 형식이 아니라 `electrochemistry.tertiary2d`의 스터디입니다.
  정상 3차 해석에는 bulk 경계가 필요합니다. 닫힌 셀에는 정상 해가 없습니다.

**단위.**
- **농도:** mol/m^3 또는 `mmol/cm^3`. `mmol/cm^3`는 mol/L와 같으며, physmat에는 리터 기호가 없습니다.
- **확산 계수:** m^2/s 또는 cm^2/s.
- **화학종 유속:** mol/(m^2 s) 또는 mol/(cm^2 s).
- **전극 전위:** V 또는 mV.
- **비계면적:** 1/m 또는 1/cm.
- **교환 전류 밀도:** A/m^2, mA/cm^2 또는 A/cm^2.

**받지 않는 것.** 각각 이름으로 거부합니다:
- 주어진 유동에 의한 대류(엔진의 대류 수송은 따로 추가되는 중);
- 체적 원천(제조해용으로 galerkin에만 있음);
- 균일 반응;
- `element_order`;
- 전극당 둘 이상의 반응;
- 축대칭이나 3D 성분;
- format 0.2 문서;
- `results.plots`.

## 결과

`Electrochemistry2DRunResult`(정상)와 `Electrochemistry2DTransientRunResult`(필드는 마지막 시각의 것이고,
`solved.states`에 모든 시각이 있음)는 다음을 줍니다:
- `electric_potential`;
- `electrode_potential`(다공성 전극만);
- 화학종마다 `concentration`;
- `inward_current_per_depth()`;
- `units`: 각 필드와 수의 단위.

`fields.npz`는 `"results": {"save_fields": true}`일 때만 기록합니다. 메시, `electric_potential`,
`electrode_potential`(다공성 전극), `concentration`(화학종 × 절점, 요약의 `species` 순서)이 들어 있습니다. 과도 해석은
`time`을 더하고, 각 필드의 맨 앞에 시간 축이 붙습니다(상태 0은 초기 상태).

시간에 따른 전류는 `save_fields`와 상관없이 `summary.json`에 있습니다. `steps`에는 첫 시각 뒤의 해석 시각마다
항목이 하나씩 있고, 각 항목은 그 `time`과 그 상태의 전류·균형·농도를 담습니다. 맨 위의 수는 마지막 시각의 것입니다:

```python
steps = result.summary()["steps"]
[(s["time"]["value"], s["inward_current_per_depth"]["left"]["value"]) for s in steps]
```

**요약이 경계와 영역마다 주는 것:**
- **전류.** 깊이당 유입 전류와 `depth`에 대한 합계. 전해질로 들어가면 양수이며, 전극의 양극 전류가 양수입니다.
  다공성 영역마다의 Faraday 전류.
- **전하 균형.** `relative_charge_balance` = |유입 전류의 합| / 그중 가장 큰 값.
- **화학종 균형.** 화학종마다 `relative_species_balance`:
  - 정상: |유입·반응 속도의 합| / 모든 화학종 속도 중 가장 큰 값;
  - 과도: 마지막 단계의 |Δ∫ε c − Δt Σ 속도| / ∫ε c. `steps`에는 단계마다의 값.
- **과전압.** `maximum_overpotential`: 각 운동론 전극 절점(η = V_e − φ − U)과 각 다공성 전극 절점
  (η = φ₁ − φ − U)에서 가장 큰 |η|. 기준 농도에서 엔진의 활성화 과전압이며, 농도 과전압이 아닙니다.
- **농도.** 화학종마다 최솟값과 최댓값. 0보다 작아지면 `W-NEGATIVE-CONCENTRATION`을 더하고, 가능한 두 원인을
  적습니다:
  - 업윈딩 없는 P1 수송은 아래로 넘칠 수 있으니 메시를 촘촘히 합니다;
  - 화학량론 계수의 부호가 반대여서 반응이 만들어야 할 화학종을 소비할 수 있으니 부호를 확인합니다.
    `W-STOICHIOMETRY-SIGN`이 났다면 경고가 그 경로를 적습니다.

  시간에 따른 실행에서 0보다 뚜렷이 작으면(가장 큰 초기 농도의 −1e-3배 아래) 그 시간 단계에 해가 여럿일 수도 있어,
  경고에 시간 단계를 줄이라는 말이 붙습니다. 그때 엔진도 `UserWarning`을 냅니다. 다시 시작한 첫 단계가 뚜렷이 음인 농도에
  닿아 거부할 때는 먼저 부호를 확인한 다음 시간 단계를 줄이라고 말합니다.
  physics 블록이 `"accept": {"W-NEGATIVE-CONCENTRATION": "<이유>"}`로 승인하지 않으면
  `simcase run --strict`는 3으로 끝납니다(결과는 기록됨).
- **두 경계의 절점.** 두 경계가 전위나 화학종 농도를 다른 값으로 고정하고 절점을 함께 가지면, **그 절점은 나중에 정한 값을
  갖습니다.** `bulk`, `prescribed_concentration`, `prescribed_electric_potential` 순서이고, 각각은 적은 순서입니다.
  [`em.electrostatics2d`](em_electrostatics2d.md#공유-절점-prescribed_electric_potential의-순서가-정함)와 반대입니다.
  `corner_nodes_taken_from`이 이런 절점을 `{필드: {경계: {값을 정한 경계: 절점 수}}}`로 세고, `concentration` 아래에는 화학종
  단계가 하나 더 있습니다. 없으면 비어 있습니다. 그 절점의 전류와 화학종 속도는 어느 값을 갖든 변의 길이에 따라 두 경계에
  나눕니다.
- **맞닿은 전위.** 두 경계가 전위를 다른 값으로 고정하고(`prescribed_electric_potential`, `bulk`의 전위, 집전체 둘) 절점을 함께
  가지면 `W-POTENTIAL-JUMP`를 더합니다. 그곳의 전류 밀도가 κ V/(θ r)이므로 각 경계의 전류는 요소를 반으로 줄일 때마다
  (κ V/θ) ln 2만큼 커지며, 메시의 값입니다. 절연 틈을 두거나 모서리에서 떨어진 경계의 전류를 쓰세요.
- **맞닿은 농도.** 두 경계(`bulk`, `prescribed_concentration`)가 한 화학종을 다른 농도로 고정하고 절점을 함께 가지면
  `W-CONCENTRATION-JUMP`를 더합니다. 각 경계의 속도는 요소를 반으로 줄일 때마다 (D Δc/θ) ln 2씩 서로 반대 부호로 바뀌며, 메시의
  값입니다. 둘의 합은 영향을 받지 않습니다.
- **분포:** 1차, 2차, 또는 수송 방식과 함께 3차.
- **풀이:** Newton 반복 수와 마지막 상대 잔차, 그리고 전류 행 묶음마다 `rounding_floor_excess`(엔진의 값: 1보다 크면 절대
  수준 항의 반올림 바닥이 그 행의 크기를 정했으며, 그때 실행 기록에 출력합니다). 그 바닥이 행 자신의 크기의 1e6배를 넘으면
  `W-ROUNDING-RESOLUTION`(`porous_electrodes`에서, 전해질이면 항목에서)을 더합니다. 그곳의 전위 차이는 대략 eps |φ| / Δφ까지만
  풀리며, 메시지는 그 값이 유한할 때 그것을 주고 자기 행의 초과가 가장 큰 전극을 밝힙니다. 그 전류는 틀리거나 0일 수
  있습니다. 1e6과 1e10 사이에서 검토는 초과 5.6e7에서 1e-4, 1.3e10에서 1 %까지의 오차를 쟀습니다. 입력이 허락하면 가까운
  수준에서 잰 전위로 푸십시오. 1e10을 넘으면 실행을 거부합니다(다음 절).

**수렴하지 않는 풀이.** 엔진의 Newton 반복이 허용 오차에 닿지 않거나 선 탐색이 잔차를 줄이지 못하면, 실행은
`physics.<entry>`에서 `E-SOLVE-STOPPED`로 거부되고 엔진의 말(반복 번호와 상대 잔차)을 그대로 담습니다. 결과는 돌려주지 않습니다. 거부는 다음 단계 하나를 줍니다: 전극 전위를
평형에 더 가깝게(또는 교환 전류 밀도를 더 작게) 하여 풀고, 여러 번의 실행에 걸쳐 원하는 값으로 다가가라는 것입니다. 시간에 따른
실행에서는 해석 시간 가운데 하나에서 실패했다고만 말합니다. 엔진이 어느 걸음인지 알려 주지 않기 때문입니다. 엔진의
멈춤 가운데 둘은 다음 단계가 따로 있습니다.
- 전류를 모는 문서에서, 다공성 전극의 전류 행이 자기 크기의 1e10배를 넘는 반올림 바닥을 가진 받아들인 상태("...: its
  currents may be wrong or zero"). 전류 밀도나 원천, 또는 (집전체 전위 − U)가 서로 다른 집전체가 전류를 몹니다. 그런 것이 없는
  셀은 `W-ROUNDING-RESOLUTION`과 함께 전류 0으로 받아들입니다. 다음 단계: 가까운 수준에서 잰 전위로 풀거나(평형 전위와 그 집전체를 함께 낮춤), 더 큰 전류를 청하십시오.
- 다시 시작한 첫 단계가 뚜렷이 음인 농도에 닿았거나(다음 절), 그 전류와 같은 구간을 반 단계 둘로 푼 전류가 부호가 반대이거나
  두 배 넘게 다른 경우(단계가 너무 성기거나 해가 여럿임): 연구 전체에서 시간 단계를 줄이거나, 전류가 바뀌는 곳의 단계를
  세분하십시오. 다음 단계가 길면 첫 단계만 줄여서는 도움이 되지 않습니다.

**시간 단계가 충분히 고운가?** 엔진은 일부 단계를 같은 시작에서 같은 구간을 반 단계 둘로 다시 풀어 판정합니다:
- 어느 단계: 첫 단계는 늘. 이후 단계는 마지막으로 판정한 단계의 두 배보다 길거나, 어떤 화학종이 그 단계 시작 값의
  절반보다 더 떨어지거나, 마지막으로 판정한 단계가 의심스러울 때(추정값이 아래 문턱의 절반인 1 %를 넘거나 어긋남).
  판정한 단계가 다시 조용해질 때까지 이어집니다;
- 무엇을 비교: 전극마다의 전류(전류가 정해진 다공 전극은 평균 고체 전위). 전류가 가장 큰 전류나 자신의 크기의 1e-9 안인,
  쉬고 있는 전극은 건너뜁니다.

판정한 단계는 두 경고 가운데 하나를 받습니다. 다공 전극마다 하나(경계 전극이면 항목에)이며, 첫 그런 단계의 말과 해당하는
판정 단계의 수를 담습니다:
- `W-STEP-HALVES-DISAGREE`: 전류의 부호가 반대이거나 두 배 넘게 다름(다시 시작한 첫 단계이면 위의 거부);
- `W-STEP-ERROR-ESTIMATE`: 그 밖에, 전류 오차의 단계 배가 추정값 2 |I − I_half| / |I_half|(후진 Euler는 1차)가
  2 %를 넘을 때. 그 말은 2 %를 넘은 판정 단계의 수를 적고, 단계마다 시각과 추정값을 적습니다. 10개를 넘으면 가장 큰 10개를(시각
  순서로) 적고, 나머지 몇 개는 세기만 하고 적지 않았다고 말합니다. 요약의
  `step_error_estimates`가 판정한 단계마다 추정값을 줍니다.

이 문턱은 참 오차 5 % 한계를 위해 개발 사례로 골랐습니다. 추정은 국소적입니다. 이후 단계는 앞 단계의 오차도 지니고,
판정하지 않은 단계는 전혀 추정하지 않습니다. 잰 비율은 [검증](#한-단계와-반-단계-둘)에 있습니다.

**급변 직후의 첫 단계는 본래 틀립니다.** 시작의 전위나 농도 계단은 후진 Euler 한 단계가 분해할 수 있는 것보다 빠르게
전류를 바꿉니다. 한계 전류(Cottrell 계단)에서 첫 단계의 전류는 길이와 상관없이 약 75–81 % 크고, 이후 단계는 그 오차가
줄어들 때까지 그것을 이어받습니다:
- [0, 20] s: 0.0653 대신 0.1155 A/m;
- [0, 5, 10, 15, 20] s: 5 s에서 +77 %, 20 s에서 +11 %;
- 0.5 s 단계: 같은 메시의 고운 단계와 비교해 첫 단계에서 81 %, 4 s에서도 5 %.

첫 단계에서는 경고가 이를 말합니다. 오차를 숨기지 않습니다. 시간을 등급화하고(작은 첫 단계, 이어서 많아야 두 배씩
커지는 단계), 첫 단계들의 전류는 읽지 마십시오.

physics 블록이 `"accept": {"<code>": "<이유>"}`로 승인하지 않으면 두 코드 모두에서 `simcase run --strict`는 3으로
끝납니다(결과는 기록됨). 같은 `accept`가 `W-NEGATIVE-CONCENTRATION`도 받으며, 코드마다 따로 승인합니다(어느 단계를
판정하고 비용이 얼마인지는 galerkin 전기화학 쪽).

**0 V에서 먼 다공 고체.** 정상 풀이는 과전압 0에서 시작합니다. 다공 전극마다 고체는 집전체 전위에서, 집전체가 없으면 U에
전해질의 시작 전위를 더한 값에서 시작하고, 전해질 전위가 주어지지 않으면 전해질은 붙잡힌 전극들에 걸친 (집전체 전위 − U)의
평균에서 시작합니다(galerkin 전기화학 쪽). 시간에 따른 실행은 초기 상태에서 시작하며, 다공 고체는 0 V입니다. 첫 단계가 거기서
멈추면 그 단계를 과전압 0인 시작에서 한 번 더 풉니다. 농도는 초기 상태 그대로입니다. 0.1 V와 3.9 V의 다공 전극 둘로 된
셀(집전체 0 V와 3.6 V)에서 0 V로부터의 첫 단계는 정확히 특이한 분해로 끝났는데, 이제는 다시 시작해서 수렴하며 전류는 같은 셀을
0 V로 옮긴 것과 1e-9 안에서 같습니다. 멈춘 첫 단계만 다시 풉니다. 엔진의 다공 전극 시험을 빼고 전기화학 시험과 배포 예제에서 잰 결과: 전해질 전위를 주는 수렴한 호출은 비트까지 같습니다(정상 265, 시간 29). 주지 않는 정상 호출은 많아야 7.1e-10 바뀌었고(103 가운데 21), 반복은 늘지 않았습니다. 다시 시작한 시간 실행은 많아야 9.3e-12 바뀌었고, 0 V에서 수렴하는 실행은 비트까지 같습니다. 검토의 무작위 셀에서는 시간 셀 50 가운데 23, 정상 셀 17 가운데 17이 많아야 1.3e-10 바뀌었습니다. 엔진의 다공 전극 시험에서는 반복이 느는 정상 호출이 있습니다(엔진 쪽, [정식화](../galerkin/electrochemistry.md#정식화)).

전위는 대수 변수이므로(이중층 용량이 없음) 단계의 해가 하나일 때는 시작이 해를 고르지 않습니다. 생성물이 제 반응을 빠르게
하면 한 단계에 0 아래 농도와 반대 부호의 전류를 가진 둘째 해가 생길 수 있습니다. 다시 시작한 첫 단계가 뚜렷이 음인 농도에
닿으면 거부하고, 다른 단계가 그러면 `W-NEGATIVE-CONCENTRATION`이 시간 단계를 줄이라고 조언합니다. 농도가 조금만 음인 둘째 해는
이 규칙이 잡지 못합니다.

요약은 `first_step_restarted`, `first_attempt`(첫 시도가 멈춘 까닭, 엔진의 말; 다시 풀지 않았으면 빈 문자열),
`first_step_halved`(첫 단계를 판단하려고 같은 구간을 반 걸음 둘로도 풀었는지; 첫 단계는 늘 판단하므로 true),
`halved_steps`(판단하려고 반 걸음 둘로도 푼 단계의 번호, 엔진의 `halved_steps`와 같은 정수 목록), `step_error_estimates`
(판단한 단계마다, 그 번호를 문자열 키로, 비교한 전극마다의 단계 배가 추정값)와 정보 메모 `I-FIRST-STEP-RESTARTED`(`physics.<entry>`)를 줍니다. 메모는
첫 시도가 멈춘 까닭을 적습니다. 예를 들어 Newton 걸음이 닿은 과전압에서 Butler-Volmer 지수가 넘친 것입니다. 두 시작 모두에서 멈춘 첫
단계는 `E-SOLVE-STOPPED`로 거부되며, 둘 다에서 멈췄다고 말합니다. 엔진이 꾸밈없는 `RuntimeError`로 내는
특이한 분해도 같은 식으로 거부됩니다. 전극의 평형 전위와 집전체 전위를 같은 만큼 옮기면 과전압, 전류, 농도는 바뀌지 않습니다(고체가
다른 전극과 닿지 않는 전극이면). 그 전극 전위는 그때 자기 평형 전위에서 잽니다.

전류, 속도, Faraday 전류는 엔진이 낸 수이므로, 균형은 엔진이 보고하는 수를 검사합니다. `prescribed_concentration`
경계가 bulk 경계와 모서리에서 만나는 경우도 검사하는 사례 하나입니다
(`test_a_concentration_tag_meeting_the_bulk_at_a_corner_balances`).

## 검증

`tests/simcase/test_electrochemistry2d.py`에는 구현 전에 등록한 검사가 있습니다(2026-12-22. 수정 하나가 전달
계수 뒤바꿈을 잡아야 할 검사를 정하고, 입력을 슬롯마다 먼저 비교하게 했습니다). 2026-12-22 Linux x86-64,
Python 3.12, `OPENBLAS_CORETYPE=Haswell`에서 측정했습니다. `SkylakeX`에서도 모든 기준이 성립하며, 거기서 T1은 6.9e-16과 7.1e-16, T4 집전체는 3.4e-14, T5는 1.3e-15이고 나머지 수는 보인 자릿수까지 같습니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| K1 | `simcase.run`과, simcase의 메시에 문서 JSON에서 시험이 자기 단위 표로 만든 인수로 부른 엔진. 사례: 1차; Butler–Volmer(0.3/0.7); 선형; 분리막·집전체·유입 전류가 있는 다공성; 이원 Nernst–Planck; 소거 화학종을 먼저 적은 세 이온; 지지 전해질 모드; 다공성 전극과 다공성 분리막이 있는 과도 Nernst–Planck(5개 시각); 예제 3개 | 모든 필드와 경계별 수가 비트 단위로 같음; 요약의 합계·균형·최대 \|η\|가 시험 자체 계산과 같음 | 같음, 11개 모두 |
| K2 | 표준 단위 문서와, 단위 있는 모든 값을 둘째 단위로 쓴 문서(2차, 정상·과도 3차) | SI 입력이 슬롯마다 같고, 이어서 결과가 비트 단위로 같음; 두 형식의 단위 있는 슬롯이 모두 두 단위로 쓰임 | 같음; 같음; 모두 포함 |
| T1 | 지지 전해질 Nernst 층, f V = −40, 닫힌 해와 비교 | 0.999 ≤ i/i_lim ≤ 1 + 1e-6; 분포 ≤ c_b의 1e-4 | 0.9999999998(근과 3.5e-16 차이); 5.3e-16 |
| T2 | 이원 전해질(z₊ = 2 반응, z₋ = −1), f V = −2, Newman 이원 층과 비교, h = 0.1, 0.05, 0.025 mm | 가장 고운 메시에서 ≤ 1e-3, 차수 ≥ 1.8 | 2.8e-6, 7.4e-7, 1.8e-7; 차수 2.01 |
| T3 | Cottrell(농도 계단), dt ∝ h² | 고운 수준에서 T에서 ≤ 1e-3, T와 T/4에서 차수 ≥ 1.8 | **처음 고른 수준(h = 0.02, 0.01 mm)에서 1.19e-3: registered, not met**; 차수 2.13, 2.09. 사후로 h = 0.005 mm: 3.0e-4, 차수 1.99, 2.00 |
| T4 | Newman–Tobias 다공성 전극, 선형 운동론, ν = 2, σ/κ = 1, h = 0.1, 0.05, 0.025 mm | η ≤ max\|η\|의 1e-3, 차수 ≥ 1.8; 집전체 전류 = I(1e-9까지) | 1.5e-3, 4.2e-4, 1.1e-4; 차수 1.94; 3.0e-14 |
| T5 | 선형 운동론 평행판 | ≤ 1e-9 | 2.9e-15 |
| K4 | 등록한 거부를 코드·경로·문구로; `I-DEFAULT-BOUNDARY`, `I-UNUSED-PROPERTY`; 메시 생성 뒤 엔진 거부 | 모두 | 23개 모두 |
| K7 | 예제 3개를 PYTHONHASHSEED 0과 1의 두 프로세스에서 | 요약이 같음 | 같음 |

문서 경로를 지나는 2D 닫힌 해는 없습니다. 영역 경로는 특징이 있는 직사각형을 메시하고, 엔진의 2D 기준(편심
원통, 고리)은 원형 바깥 경계가 필요합니다. 2D 동작은 K1, 곧 엔진과의 비트 일치에 기대며, 엔진 자체의
[검증](../galerkin/electrochemistry.md#검증)이 2D를 다룹니다.

주입한 결함(각각 저장소 사본에서, 새 모듈과 이름 목록 고정 시험을 돌림):
G6을 빼고 모두 등록한 검사가 잡습니다.
- **잡힌 결함:**
  - G1, 유입 전류의 부호 반대: K1과 T1, T2, T4, T5;
  - G2, 배율 1인 `mmol/cm^3`: K2와 physmat 단위 시험;
  - G3, 둘째 단위 문서에서 빠진 단위 있는 슬롯: 포함 검사;
  - G4, 적힌 자리에 남은 소거 화학종: K1;
  - G5, 깊이를 곱하지 않은 합계: K1;
  - G7, 저장 항이 빠진 과도 화학종 균형: K1의 과도 사례;
  - G8, 양극·음극 전달 계수 뒤바꿈: K1의 Butler–Volmer 사례(한계 전류에서 도는 T1은 잡을 것으로 기대하지 않음);
  - G9, 모든 영역에 배경의 전도도: K1의 다공성 사례;
  - G10, 두 맵에 이름이 오른 경계를 받아들임: K4.
- **G6, φ − V_e + U로 쓴 과전압: registered, not met.** 요약은 가장 큰 |η|를 주므로 부호가 어떤 출력도 바꾸지
  않고, K1의 검사는 이를 보지 못합니다. 사후로 `overpotentials`의 절점별 η를 보는 시험을 더했고, 그 시험이 G6을
  잡습니다.

### 한 단계와 반 단계 둘

`tests/simcase/test_electrochemistry_step_estimate.py`에는 단계 배가 추정의 검사가 있습니다. 구현 전에 등록했으며
(2026-12-24), 수정 하나가 정확한 보류 사례 넷을 더했습니다. 2026-12-24 Linux x86-64, Python 3.12에서 측정했습니다.

- **한계와 문턱.** 전류의 참 상대 오차 한계 L은 5 %입니다. 추정값 2 |I − I_half| / |I_half|에 대한 문턱 τ는 개발 사례만으로
  고르도록 등록했습니다. {5, 4, 3, 2.5, 2, 1.5, 1} % 가운데 다음 둘을 만족하는 가장 큰 값입니다: (a) 참 오차가 L을 넘는
  판정 단계마다 추정값이 문턱을 넘고, (b) L/2 아래인 실행은 경고하지 않음. 그 규칙이 τ = 2 %를 주었습니다. 2.5 %에서는
  단계 하나(참 오차 7.2 %, 추정값 2.50 %)를 놓칩니다.
- **참 오차**는 같은 메시의 같은 문서를 구간마다 32와 64 소단계로 풀어 Richardson 외삽한 값과 비교합니다(불확도 많아야
  7.4e-4). 공간 오차는 들어 있지 않습니다.
- **사례.** 개발 사례는 한계 전류와 혼합 제어 전류에서의 구리 석출이며, 단계는 1–55개입니다. 이어서 보류 사례 14개를
  한 번씩 풀었습니다:
  - 다른 D와 셀 길이의 Cottrell 계단;
  - 다공 과도 해석;
  - 성기거나 등급화한 단계의 Nernst–Planck 석출;
  - 정전류 계단 둘;
  - 혼합 제어.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| P1 | 가장 큰 참 오차가 L을 넘는 보류 실행 | 모두 경고 | 4개 중 4개(참 오차 0.73–0.77) |
| P2 | 가장 큰 참 오차가 L/2 아래인 보류 실행 | 경고는 많아야 1개(그런 실행이 3개 이상) | 10개 중 0개 |
| P3 | 참 오차가 L을 넘는 판정 보류 단계 | 보고 | 3개 중 3개가 τ 위 |
| P4 | 배포 예제 | 경고 없음 | 없음(다공 과도: 추정값 1.4e-6) |

판정 단계에서 참 오차에 대한 추정값의 비:
- 한계 전류의 첫 단계에서 1.07–1.23;
- 메시가 분해하지 못할 만큼 짧은 첫 단계에서 0.7–0.85;
- 판정하지 않은 단계의 오차를 지닌, 기하 등급 시간의 이후 판정 단계에서 0.3–0.7.

**한계: 판정하지 않은 단계는 오차를 숨길 수 있습니다.** 비 1.3으로 등급화한 실행(0.01 s부터 기하 시간)에서 3–6번째
단계는 10–73 % 틀렸는데, 어느 것도 판정하지 않았습니다. 그곳에서는 증가 규칙이 걸리지 않습니다. 2–9번째 단계가 첫 단계
(0.01 s)보다 짧아서, 한 단계가 0.02 s를 넘을 때까지 첫 단계가 기준으로 남기 때문입니다. 그 실행은 첫 단계로만
경고했습니다(추정값 3.5 %).

**의심스러운 단계 다음 단계의 판정**(두 번째 수정, 실행 전에 등록). 1 %(τ/2)를 넘거나 어긋난 판정 단계는 이제 다음
단계도 판정하게 합니다. 그 기준을 한 번 돌렸습니다:
- 다른 D와 셀 길이로 비 1.2, 1.3, 1.6으로 등급화한 새 실행 셋. 각 실행이 참 오차가 가장 큰 단계를 시각으로 적었습니다
  (273, 30, 73 %). 10 %를 넘은 단계 가운데 이름이 빠진 것은 0, 0, 1개입니다. 빠진 하나(15 %, 추정값 4.2 %)도 경고는
  했지만, 그 실행에서 τ를 넘은 판정 단계가 19개였고 가장 큰 10개만 적습니다. 이제 경고는 나머지 9개를 세었으나 적지
  않았다고 말합니다;
- 배포한 다공 과도 예제는 풀이 6번을 유지했습니다;
- 조용한 보류 실행 10개는 계속 조용했습니다;
- 2–10 % 오차를 노린 다공 사례는 5e-4로 나왔고(추정값 3e-4, 조용함), 그대로 보고합니다.

첫 단계가 조용하고 다음 단계들이 그보다 짧은 실행은 여전히 그곳에서 판정하지 않습니다.

다공과 정전류 보류 사례는 이 시간 척도에서 참 오차가 1e-9 아래이므로, 거짓 경고를 약하게만 시험합니다.

## 한계

- **엔진의 한계:** 평면 2D, P1, 희박 용액, 전극당 반응 하나 등 엔진의 한계.
- **시간 단계:** 후진 Euler. 단계 검사는 국소적이며, 첫 단계와 이후 단계 일부만 판정합니다. 의심스러운 단계 다음
  단계를 판정하기 전에는, 비 1.3으로 등급화한 실행에서 10–73 % 틀린 단계를 판정하지 않았습니다. 조용한 첫 단계보다 짧은
  단계는 여전히 판정하지 않습니다([위](#한-단계와-반-단계-둘)).
- **상수만:** 값은 상수입니다. 위치 함수와 체적 원천은 galerkin에만 있습니다.
- **대류 없음:** 주어진 유동에 의한 대류는 없습니다.
- **Studio:** 페이지가 없습니다.
- **다중물리:** 결합이 없습니다.
