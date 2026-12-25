# 2D 반도체 소자 (`semiconductor.steady2d`)

[English](../../../../../packages/simcase/semiconductor2d.md) | **한국어**

[문서 홈](../../index.md)

이 형식은 평면 소자의 정상 상태 drift–diffusion을 깊이 1 m당으로, 공개 함수
[`galerkin.semiconductor.solve_drift_diffusion`](../galerkin/semiconductor.md)으로 풉니다.
- 전자·정공 연속 방정식과 함께 푸는 Poisson 방정식;
- Boltzmann 통계, 완전 이온화, 영역마다 상수인 이동도;
- SRH와 Auger 재결합;
- 문서가 나열한 영역의 충돌 이온화(Chynoweth의 국소 모형);
- P1 삼각형 위의 Scharfetter–Gummel 박스 방법.

이 kind는 그 함수만 부르고 그 결과 클래스만 읽습니다. 그래서 엔진 내부 변수가 바뀌어도 문서는 바뀌지 않습니다.

```python
from simcase import Document, run

diode = run(Document.load("examples/simcase/semiconductor_pn_diode.json"))
diode.currents()["anode"]["inward_current"]   # 점마다 A/m, 평형이 먼저; 0.6 V에서 9.59e-3 A/m
diode.summary()["contacts"]["anode"]["below_rounding"]
diode.save("out/diode")                       # summary.json, fields.npz, iv.csv
```

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

제공되는 예제:
- [`semiconductor_pn_diode.json`](../../../../../../examples/simcase/semiconductor_pn_diode.json): 2 µm × 0.1 µm의
  계단형 실리콘 pn 다이오드. 양쪽 모두 1e16 cm⁻³이고 SRH가 있습니다. 양극은 −0.5, 0, 0.2, 0.4, 0.6 V로 훑습니다.
- [`semiconductor_mos_capacitor.json`](../../../../../../examples/simcase/semiconductor_mos_capacitor.json):
  10 nm 산화막(ε_r 3.9) 아래의 p형 1e17 cm⁻³ 몸체. 위쪽 게이트(φ_ms = 0 V)를 −1, −0.5, 0, 0.3 V로 훑고, 아래쪽
  옴 접촉이 몸체를 잡습니다. 전류는 모두 반올림 한계 아래입니다. 커패시터에는 정상 전류가 흐르지 않습니다.
  산화막 아래 0.5 nm 셀의 20 nm 실리콘 층이 −1 V의 축적층을 풀고, 표면 전위는 모든 점에서 Poisson–Boltzmann 첫
  적분과 0.33 mV 안입니다. 막대 폭은 0.025 µm(물리는 1차원)이고, 깊이당 양은 그 폭의 값입니다. 2026-12-23
  전에는 폭 0.05 µm에 그곳 셀이 10 nm였고, −1 V에서 20.6 mV 틀렸습니다.

## 기하와 격자

기하는 `2d` 성분 하나인 version 1 블록입니다.
- `domain`과 `background` 재료;
- `rect` 특징. 각각 `material`과 선택적인 `element_size`가 있습니다;
- 영역의 한 변 위에 있는 `segment` 특징. `boundary_tags`
  (`{"tag": t, "select": {"boundary": {"feature": <segment>}}}`)로 접촉이 됩니다.

변 `left`, `right`, `bottom`, `top`은 각각 경계입니다. 영역은 배경이거나 이름으로 부르는 rect이고, rect가 겹치면
나중 rect가 이깁니다. 다른 특징 형식은 거부하고(`E-SHAPE`), 영역 밖으로 나가는 rect도 거부합니다.

메시는 simcase의 영역 메시가 아니라 **텐서 격자**입니다.
- **격자선:** 영역의 변, 모든 rect 모서리, 모든 segment 끝.
- **분할:** 연속한 두 선 사이를 ⌈길이 / h⌉개로 똑같이 나눕니다. 이 수는 문서의 숫자에서 정확한 유리수로
  셉니다. 0.9 µm를 0.03 µm로 나누면 30입니다. 배정밀도로는 0.9/0.03 = 30.000000000000004라서 31이 됩니다. h는
  그 구간을 덮는 rect들과 배경의 `element_size` 중 가장 작은 값이고, 없으면 `mesh.element_size`입니다.
- **절점 위치:** galerkin의 `layered_rectangle_mesh`처럼 구간 끝은 정확히 선 위에 놓입니다. 각 칸은
  `rectangle_mesh`처럼 대각선 하나로 나눕니다.
- **띠 세분화:** `element_size`는 그 rect가 걸친 x와 y의 띠 전체를 세분화합니다.
- **크기 제한:** 절점이 50,000개를 넘는 격자는 만들기 전에 거부합니다(`mesh.element_size`에서 `E-DOMAIN`).

텐서 격자를 쓰는 이유: 박스 방법에는 그 방법에 대해 Delaunay인 메시가 필요합니다. 축 방향 선 위의 직각삼각형은
그 조건을 만족합니다. 이제 엔진은 meshine의 영역 메시도 받지만, 이 문서 종류는 그런 메시를 만들지 않습니다.

## 재료

- **모든 재료:** `relative_permittivity`. 정적 해석이므로 허수부가 0이 아닌 복소수는 거부합니다.
- **반도체:**
  - `intrinsic_carrier_concentration`(`1/cm^3` 또는 `1/m^3`);
  - `electron_mobility`와 `hole_mobility`(`cm^2/(V s)` 또는 `m^2/(V s)`);
  - SRH에는 `electron_lifetime`과 `hole_lifetime`;
  - Auger에는 `electron_auger_coefficient`와 `hole_auger_coefficient`;
  - 충돌 이온화에는 `electron_impact_ionisation_coefficient`와 `hole_impact_ionisation_coefficient`(Chynoweth의 `a`,
    `1/cm` 또는 `1/m`, 0 이상), `electron_impact_ionisation_critical_field`와 `hole_impact_ionisation_critical_field`
    (`b`, `kV/cm` 또는 `V/m`, 양수). 기본값은 없습니다. 발표된 실리콘 값들은 서로 다른 전기장 구간에서 서로 다른 맞춤으로
    나온 것이라, 문서가 수를 줍니다.
- **절연체:** `relative_permittivity`만. 절연체 재료의 캐리어 성질은 읽히지 않으므로 거부합니다(`E-UNREAD`).

## 물리 키

- `temperature`: 필수, 기본값 없음.
- `statistics`: 필수. `"boltzmann"`만 받고, `"fermi_dirac"`은 이름으로 거부합니다(`E-STATISTICS`).
- `insulator_regions`: 영역 이름 목록.
- `recombination`: 필수이고, 두 형식 중 하나입니다.
  - `["srh", "auger"]`에서 고른 목록은 모든 반도체 영역에 적용합니다. `[]`는 재결합이 없다는 뜻입니다;
  - 객체 `{"srh": [영역], "auger": [영역]}`는 메커니즘마다 영역을 지정합니다.

  나열한 메커니즘은 그 영역 재료에 계수가 있어야 합니다(`E-KEY-MISSING`). 어떤 메커니즘도 읽지 않는 계수는
  거부합니다(`E-UNREAD`).
- `impact_ionisation`: 반도체 영역 이름 목록. 없거나 `[]`이면 충돌 이온화가 없습니다. 그 영역 재료에는 네 계수가 있어야
  하고(`E-KEY-MISSING`), 나열되지 않은 영역의 재료가 그 계수를 주면 거부합니다(`E-UNREAD`). 모르는 영역은
  `E-SELECTION-UNKNOWN`, 절연체 영역은 `E-UNREAD`입니다. 나열하지 않은 영역에는 충돌 이온화가 없습니다(`a = 0`). 항복을
  넘으면 엔진은 아주 많은 반복 끝에 직렬 저항과 공간 전하가 정하는 전류로 수렴할 수 있습니다. 바이어스 점은 엔진의 반복
  한계(11,000)에서 `E-SOLVE-STOPPED`로 멈춥니다. 엔진의 [한계](../galerkin/semiconductor.md#한계)를 보십시오.
  게이트 접촉이 있으면 운반자마다 그 전류 방향의 전기장에서 `alpha`를 잡으므로, 작은 드레인 전압의 채널은 생성이 없습니다
  (엔진의 개정 3).
- **`W-AVALANCHE-BREAKDOWN`**(풀이 뒤, `physics.<이름>.impact_ionisation`): 어떤 바이어스 점의 증배 추정
  (`1 / (1 - e int G / I)`)이 1e3을 넘어, 그 점은 사태 항복을 넘었습니다. 그곳의 전류는 직렬 저항과 공간 전하가 정하고,
  Chynoweth의 국소 모형은 적용 범위 밖입니다. 첫 그런 점과 그 아래 마지막 점을 밝힙니다. `--strict`는 여기서 멈추고,
  `accept`로 확인할 수 있습니다.
- **`W-AVALANCHE-CONTACT`**(풀이 뒤, `physics.<이름>.contacts`): ohmic 접촉 옆에서 생성에서 빠진 요소의 `alpha h`가 1e-2를
  넘어, 공핍 영역이 접촉에 닿았고(도달 관통) 그 셀들의 증배가 세어지지 않습니다.
- **`W-AVALANCHE-SHARP-CORNER`**와 **`I-AVALANCHE-SHARP-CORNER`**(풀이 뒤, `physics.<이름>.impact_ionisation`;
  등록함): 사각 도핑의 접합 모서리(둘레 네 셀의 순 도핑 부호가 1 대 3이거나 대각인 격자 절점; 두 사각이 이루는 곧은 변,
  절연체 셀 옆의 절점, 바깥 경계는 모서리가 아님)가 증배 추정 1.1 이상인 점에서 이온화하고, 모서리 요소의 alpha가 장치
  최대의 절반 이상일 때. 모서리의 셀이 가벼운 쪽의 Debye 길이(모서리 옆 가벼운 영역의 순 도핑에서, 메시지가 그 영역을
  밝힘)보다 크면 W-: 잰 경우(사각 p+ 모서리, 1e24를 3e22 m^-3에, 항복 약 16.5 V)에서 1.7 Debye 길이일 때 항복 전압이 약
  2 % 벗어났습니다(40 nm에서 0.3 V); 모서리를 세분하십시오. 작으면 I-: 실제 모서리는 둥글어 더 높은 전압에서 항복하므로,
  날카로운 값은 장치의 비관적인 모형입니다. 실행마다 처음 그런 점에서 한 번; `--strict`는 W-에서 멈추고(I-에서는 아님)
  `accept`가 인정합니다. 문서는 도핑을 사각과 1D 분포로만 나타내므로 문서의 접합 모서리는 날카롭습니다. 둥근 모서리는
  엔진의 [둥근 접합 결과](../galerkin/semiconductor.md#충돌-이온화)를 보십시오.
- **`W-AVALANCHE-MESH`**(풀이 뒤, `mesh.element_size`): 정점 전기장에서 이온화 길이 `1/alpha`에 걸친 셀이 5개보다 적어,
  증배가 해상되지 않습니다.
- **도핑** — 다음 중 하나만 씁니다. 둘 다 쓰면 거부합니다(`E-CONTRACT`).
  - `doping`: 영역 표 `{영역: {"donor_concentration", "acceptor_concentration"}}`.
    - 빠진 반도체 영역은 거부합니다. 0을 가정하지 않으므로 `"0 1/cm^3"`라고 적습니다.
    - 절연체의 도핑은 읽히지 않으므로 거부합니다(`E-UNREAD`).
  - `doping_profile`: `type: "erf_junction"`, `peak_net_concentration`, `junction`, `transition_length`,
    `axis`(`"x"` 또는 `"y"`), `donors`(`"above"` 또는 `"below"`)로 적는 erf 접합. 순 도핑은
    N erf((s − s_j)/a)이고, 양수인 곳이 도너입니다.
- `contacts: {이름: {...}}`:
  - `type`: `"ohmic"` 또는 `"gate"`;
  - `boundary`: 변이나 태그;
  - `voltage`: 값 하나나 목록;
  - 게이트에는 `gate_work_function_from_midgap`이 필수입니다(`"0 V"`는 진성 준위 게이트). 게이트 일함수에서
    반도체의 진성 준위를 뺀 값(q로 나눔)이며, 평탄 대역은 `V_g = gate_work_function_from_midgap + psi_bulk`,
    `psi_bulk = (kT/q) asinh((N_D - N_A)/(2 ni))`에 있습니다. 교과서의 `phi_ms`(평탄 대역이 `V_g = phi_ms`)에서는
    `phi_ms - psi_bulk`를 적습니다. 300 K, 1e17 cm^-3 p 몸체에서 `psi_bulk`는 -0.417 V입니다. 이전 키
    `work_function_difference`는 이 변환을 알려 주며 거부합니다(`E-KEY-UNKNOWN`).

  전압 목록이 바이어스 스윕이고, 목록의 길이는 모두 같아야 합니다(`E-BIAS-LENGTHS`). 값 하나는 스윕 내내 그대로
  둡니다.
- `method`: `"newton"`(기본값) 또는 `"gummel"`. `bias_step`: 기본값 `"0.05 V"`.
- `accept`: 다른 kind처럼 경고를 인정합니다.

**스윕.** 엔진은 먼저 모든 접촉을 0 V로 둔 평형을 풉니다. 그다음 모든 접촉을 함께 각 점까지, 한 번에 `bias_step`
이하씩 올립니다.

**거부**는 풀기 전에, 코드와 경로로 합니다.
- **접촉:**
  - `E-CONTACT-MATERIAL`: 반도체에 닿지 않은 절점이 있는 옴 접촉, 또는 반도체에 닿는 게이트; 옴 접촉에 닿지 않는
    연결된 반도체 부분(셀의 변으로 연결), 그 영역 이름으로; 모서리로만 만나는 반도체 셀(대각선의 두 셀이 반도체이고
    나머지 둘은 아님), 메시가 그 한 절점으로 전류를 흘리므로 영역과 그 점을 들어 거부하며, 변으로 잇거나 떼어 놓으라고
    알립니다;
  - `E-CONTACT-SPAN`: 한 변의 일부가 아닌 segment, 절점을 함께 쓰거나 같은 경계를 지정한 두 접촉, 그 변 전체가 아닌
    segment에 붙인 변 이름 태그, 또는 segment 둘에 붙인 한 태그.
- **`E-VALUE-FORM`:** 빈 목록으로 준 접촉의 `voltage`.
- **`E-HETEROJUNCTION`:** ni가 다른 두 반도체 영역이 모서리를 포함해 격자 절점을 함께 쓰는 경우.
  `materials.<m>.intrinsic_carrier_concentration`에서 거부합니다. 메시지는 두 영역과 그 절점을
  `length_unit`으로 적습니다. 엔진은 이종접합을 모델링하지 않습니다.
- **엔진의 `ValueError`:** 엔진의 말을 그대로 둔 `E-VALUE`.

**도중에 멈춘 스윕.** 엔진이 8번 반으로 줄인 뒤에도 바이어스 한 단계가 실패하면, 실행은
`physics.<entry>.contacts`에서 `E-SOLVE-STOPPED`를 냅니다. 결과는 돌려주지 않습니다. 메시지에는 다음이 들어갑니다.
- 실패한 점과 각 접촉의 전압;
- 마지막으로 수렴한 점(하나도 없으면 "the equilibrium");
- 엔진의 메시지.

**`W-DEGENERATE`.** 도핑이 하나라도 1e25 m⁻³ 이상이면 `physics.<entry>.doping`에 붙습니다. 300 K 근처의 실리콘에서
Boltzmann 통계가 맞지 않기 시작하는 곳입니다. 엔진에는 상태 밀도 입력이 없어 다른 재료는 확인할 수 없습니다. 이
문턱값이 실리콘의 것이므로 거부가 아니라 경고입니다.

**`W-DEBYE-MESH`.** 반도체 영역의 가장 큰 셀 간격이 그 도핑의 외인성 Debye 길이를 넘으면 붙습니다. 영역, 간격,
L_D를 적고, 그 간격을 정한 요소 크기(`mesh.element_size`, 배경의 것 또는 rect의 것)에 붙습니다. 거부가 아니라
경고이며 `accept`로 인정할 수 있습니다. 규칙과 측정한 오차는 [한계](#한계)에 있습니다.

**해의 밀도로 내는 `W-DEBYE-MESH`.** 풀이 뒤 엔진은 바이어스가 층을 만든 절점(`n + p > 2 |N_D − N_A|`)마다
전위 기울기 방향의 셀 폭을 국소 Debye 길이 `sqrt(ε k T / (q² (n + p)))`와 비교합니다. 어떤 점에서 그 비가 0.25를
넘는 실행은 `W-DEBYE-MESH`를 하나 받고, 그 첫 점, 위치, 층을 가로지르는 데 맞는 셀 크기를 알려 줍니다. 경고는 그곳
영역의 요소 크기에 붙습니다. 임계값은 엔진의 MOS 표에서 골랐고(사후), 실행 전에 따로 둔 MOS 세 경우로 확인했습니다.
표면 전위가 1 mV 넘게 틀린 점은 모두 경고되었고, 0.05 nm 셀의 경우는 하나도 경고되지 않았습니다. 0.3–0.9 mV인
점도 경고됩니다. 오차 한계가 아니라 해상도 검사입니다. 도핑의 경고처럼 `accept`로 인정합니다.

## 결과

`SemiconductorRunResult`는 엔진의 스윕(`sweep`), 메시, 격자를 담습니다. 점은 평형이 먼저이고, 그다음 각 바이어스
점입니다.

**필드**는 절점에서, 점마다 한 행입니다.
- `electric_potential`;
- `electron_concentration`과 `hole_concentration`;
- `electron_quasi_fermi_potential`과 `hole_quasi_fermi_potential`;
- `recombination_rate`.

캐리어 필드는 엔진이 주는 대로 절연체 절점에서 NaN입니다.

**요약은 접촉과 점마다** 다음을 줍니다.
- 전압;
- 안으로 들어오는 전자, 정공, 전체 전류(A/m, `depth`가 있으면 A);
- `rounding_bound`, 그 전류에 대한 엔진의 반올림 척도: 흐름 항의 반올림에 풀이가 남긴 잔차 가운데 그 몫을 더한 값;
- `below_rounding`, |I| ≤ 한계이거나, 그 점에서 모든 ohmic 접촉의 전압이 같으면 참(그때 정확한 단자 전류는 0이므로,
  계산한 전류는 모두 오차).

한계 아래의 전류는 누설이 아니라 반올림 잡음입니다. 함께 주는 pn 다이오드에서 평형과 0 V 전류(약 1e-45, 1e-39 A/m)는
두 이유 모두로 표시되고, −0.5 V 누설 1.28e-11 A/m는 그 한계 3.1e-23 A/m의 4e11배입니다. MOS 커패시터는 몸체가 유일한
ohmic 접촉이므로, 그 전류(최대 2.5e-45 A/m)는 두 번째 이유로 모든 점에서 표시됩니다. 요약에는 다음도 있습니다.
- 전류 불균형과 그 한계(반올림 척도에 가장 큰 전류의 1e-12를 더한 값);
- 전위 범위;
- Newton 반복 횟수.

**`iv.csv`**에는 점마다 한 행이 있습니다. 접촉마다 전압, 전류, 반올림 한계, 표시를 적습니다.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

`tests/simcase/test_semiconductor2d.py`와 `tests/simcase/test_crosscheck_semiconductor2d_devsim.py`에 구현 전에
등록한 검사(2026-12-22, 수정 하나)가 있습니다. Linux x86-64, Python 3.12, BLAS 스레드 하나, 2026-12-22에
측정했습니다. 아래 숫자는 `OPENBLAS_CORETYPE=SkylakeX`와 `Haswell`에서 모두 같습니다. 예외는 −2 V에서 S3 (H2)의
양극 비(2.49e11과 2.51e11)입니다. (처음 해석기에서는 0.6 V의 S5 전류가 달랐습니다: 1.46e-13과 1.94e-13. 이제 둘 다
5.7e-14입니다.)

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| S1 | 테스트가 만든 메시에서 `solve_drift_diffusion`과 비교: (a) 바이어스 두 개의 계단형 pn 띠; (b) 위쪽 부분 접촉과 0.03 µm로 나누는 0.9 µm 구간이 있고, 두 접촉에 서로 다른 목록을 거는 2D 다이오드; (c) 10 nm 산화막, φ_ms = −0.3 V의 MOS 커패시터 | 절점 같음; 모든 필드의 SHA-256과 모든 전류의 비트 같음 | 셋 모두 같음 |
| S2 | µm와 m; `1/cm^3`와 `1/m^3`; `cm^2/(V s)`와 `m^2/(V s)`; ns와 s; mV와 V | 바이트까지 같음 | 다섯 모두 같음 |
| S3 | S1(a, b)와 S4의 모든 점에서 전류 균형; `depth` 1 µm | \|Σ I\| ≤ 1e-12 max\|I\| + 반올림 한계; depth × 깊이당 전류와 정확히 같음 | 모든 점에서 만족; 정확히 같음 |
| S3 (H2) | −2 V의 계단형 띠 | 표시가 \|I\| ≤ 한계(또는 같은 ohmic 전압)와 같음 | \|I\|/한계 2.5e11(양극)과 1.5e12(음극), 표시 없음; 평형에서 0.26, 표시 [처음 해석기: 325, 105; 0.0098] |
| S4(a) | G1, 1e22와 1e24 m⁻³의 평형 | n p/ni² − 1 ≤ 1e-9; 내부 전위 ≤ 1e-12 V; 전류 ≤ 1e-10 I_s | 만족 |
| S4(b) | G2, 1e23 m⁻³의 공핍층 폭 | 2 V_T 항을 넣은 공핍 근사의 1e-3 이내 | 2.1e-4(0 V), 9.0e-5(1 V), 2.8e-5(5 V) |
| S4(c) | G3, 긴 다이오드의 이상 법칙, 0.10–0.30 V, SRH는 먼 영역에만(`recombination` 객체 형식) | I_0 1e-2 이내, \|m − 1\| ≤ 5e-3 | −1.6e-3; 1.4e-4 |
| S4(d) | G10, MOS 표면 전위, galerkin 테스트의 가장 고운 메시 | ≤ 1e-3 V | 2.5e-4 V(−1 V), 6.3e-7 V(0 V), 4.3e-7 V(0.5 V) |
| S5 | DEVSIM 2.13.1의 erf 경사 다이오드(저장 기록)를 µm 문서로, 100 µm × 0.1 µm, 10행 | 전류 상대 1e-6 이하; 모든 절점에서 ψ ≤ 1e-6 V | −2 V에서 3.1e-8 [1.0e-7], 나머지 ≤ 1e-10; 3.4e-14 V |
| S5 | 같은 경우: 맨 아래 행의 x를 기록과 비교 | ≤ 1 ulp | **2 ulp: 등록했으나 미충족.** 601개 중 303개가 다름 |
| S6 | 풀기 전에 코드와 경로로 하는 모든 거부; `E-VALUE`; `E-SOLVE-STOPPED`(2 V의 MOS 게이트, 첫 점 뒤에 엔진을 Newton 1회로 묶음; 준페르미 엔진은 그 메시에서 2 V에 닿습니다); `W-DEGENERATE`와 그 인정; 거친 도핑 표, rect, erf 프로파일 격자의 `W-DEBYE-MESH`와 그 인정, 고운 격자와 두 예제에서는 없음 | 모두 | 20개 모두와 다섯 경우 |

S5의 좌표 기준은 기록의 절점이 µm 숫자에 가장 가까운 배정밀도 값에서 나온다고 가정했습니다. 기록의 49 µm 층 끝은
4.9000000000000005e-05 m로, 가장 가까운 배정밀도 값보다 1 ulp 위입니다. 그래서 앞쪽 층 안의 균등 간격이 다르게
반올림됩니다. 이 개수는 보고만 하고 단언하지 않습니다. 전류와 전위 기준은 이 절점에서 만족합니다.

주입한 결함은 각각 등록한 검사로 실행했고, 모두 잡혔습니다.
- K1, `1/cm^3`를 `1/m^3`로 읽음: S2. S4(a)는 `1/m^3`로 적혀 있어 볼 수 없습니다.
- K2, 도핑 표를 영역 순서로 적용: S1(b). 그 표는 영역 순서가 아닙니다.
- K3, 일함수 차의 부호가 반대: S1(c). G10은 φ_ms = 0 V라서 볼 수 없습니다.
- K4, 격자선 하나만큼 긴 접촉 범위: S1(b).
- K5, 도너와 억셉터를 바꾼 erf 프로파일: S5.
- K6, 이종접합 거부를 없앰: S6.
- K7, depth를 두 번 곱함: S3.
- K8, 첫 바이어스 점을 평형으로 보고: S1(a).
- K9, 문서의 µm 숫자로 배정밀도 분할 수를 셈: S1(b). 같은 수를 미터 배정밀도로 세면 9e-7/3e-8 = 30이 정확히
  나오므로, 그 변형은 우연히 맞습니다.
- K10, 두 접촉의 전압 목록을 바꿈: S1(b).

## 한계

- **격자는 Debye 길이를 분해해야 합니다(`W-DEBYE-MESH`).** 격자는 적응하지 않으며, Debye 길이나 공핍 폭보다
  거친 격자는 오류 없이 틀린 전류를 냅니다.
  - **규칙.** 반도체 영역이 가진 셀들에서 x나 y 방향의 가장 큰 셀 간격이 L_D = √(ε k T / (q² N))를 넘으면
    경고합니다. N은 영역의 |N_D − N_A|, 또는 그 셀 절점에서 본 `doping_profile`의 가장 큰 |net|이고, 적어도
    2 n_i입니다. 300 K 실리콘에서 L_D는 1e16 cm⁻³에서 40.9 nm, 1e18 cm⁻³에서 4.09 nm입니다.
  - **왜 가장 큰 간격인가.** 문서의 요소 크기는 x와 y에서 같고, 2D 소자에서 접합이 어디 있는지는 풀어야 압니다.
    그래서 규칙은 접합이나 접촉에 수직인 방향을 찾지 않습니다. 접합을 따라서만 거친 간격도 경고합니다.
  - **측정.** 대칭 계단형 실리콘 pn 띠, 길이 2 µm, 셀 한 줄, 1 µs 수명의 SRH, 300 K. 0.5 nm 격자에 대한 양극
    전류의 오차(`h` 1 nm는 그것과 1e-4 이하로 맞습니다):

    | 도핑 (cm⁻³) | h (µm) | h / L_D | −0.5 V | 0.3 V | 0.6 V | `W-DEBYE-MESH` |
    |---|---|---|---|---|---|---|
    | 1e16 | 0.5 | 12 | +225 % | +67 % | +31 % | 있음 |
    | 1e16 | 0.05 | 1.2 | +1.5 % | +0.97 % | +0.51 % | 있음 |
    | 1e16 | 0.01 | 0.24 | −0.01 % | +0.02 % | +0.02 % | 없음 |
    | 1e18 | 0.5 | 122 | +3729 % | +1486 % | +77 % | 있음 |
    | 1e18 | 0.05 | 12 | +284 % | +137 % | +3.6 % | 있음 |
    | 1e18 | 0.01 | 2.4 | −21 % | +21 % | +0.22 % | 있음 |
    | 1e18 | 0.004 | 0.98 | −2.4 % | +4.0 % | +0.04 % | 없음 |
    | 1e18 | 0.002 | 0.49 | +0.10 % | +0.46 % | +0.01 % | 없음 |

    경고가 없다고 오차가 작다는 보장은 아닙니다. 0.98 L_D에서도 오차는 4 %에 이릅니다. 더 고운 격자로 다시
    풀어 전류를 비교하세요.
- **강한 반전에는 산화막 쪽에 고운 셀이 필요합니다.** 제공되는
  [`semiconductor_mos_capacitor.json`](../../../../../../examples/simcase/semiconductor_mos_capacitor.json)은
  게이트를 공핍 영역인 0.3 V까지만 훑습니다. 2 V까지 이어 훑으면 수렴합니다(엔진의 Newton 풀이가 대칭 소거 순서를
  쓰기 전에는 1.05 V에서 멈췄습니다. 문턱 전압은 약 1.3 V로, 2 φ_F = 0.83 V에 공핍 전하를 산화막 커패시턴스로 나눈
  0.48 V를 더한 값입니다). 표면 전위가 1e-3 V 안에 드는 것은 계면 셀이 약 0.1 nm일 때뿐입니다. 도핑의 `W-DEBYE-MESH`는
  그 층을 보지 못하고, 해의 밀도로 내는 것(아래)이 봅니다. 엔진의 [한계](../galerkin/semiconductor.md#한계)를
  보세요.
- **n_i는 온도를 따르지 않습니다.** `intrinsic_carrier_concentration`은 재료의 입력이며 적힌 대로 씁니다.
  `temperature`는 열 전압 k T / q(그래서 L_D)만 정합니다. 온도를 바꿔도 n_i, 이동도, 수명은 바뀌지 않으니
  푸는 온도의 값을 주세요.
- **텐서 격자만.** simcase의 영역 메셔(meshine)는 쓰지 않습니다. 이 종류를 만들 때는 엔진이 그 메시를 거부했고,
  지금은 받습니다. 곡선 도형과 다각형은 적을 수 없고, 세분화는 x와 y의 띠 전체를 덮습니다.
- **전류 밀도 필드 없음.** 엔진의 공개 결과에는 접촉 전류만 있습니다. 밀도는 엔진 내부의 플럭스로 다시 만들어야
  하는데, 이 kind는 그것을 읽지 않습니다.
- **메시 크기 설정 없음.** 50,000 절점 제한은 고정입니다. `max_nodes` 설정(기본값 50,000으로 등록): 등록했으나
  미충족.
- **높은 드레인 전압의 짧은 채널에서 충돌 이온화**는 크게 나옵니다. 국소 전기장 모형은 운반자가 데워지는 데 거리가
  필요하다는 것을 보지 않습니다. 엔진의 [한계](../galerkin/semiconductor.md#한계)를 보십시오.
- **엔진의 한계.** Boltzmann 통계만(`W-DEGENERATE`는 실리콘의 문턱값을 줍니다); 상수 이동도; 온도 하나; 정상
  상태; 이종접합과 터널링 없음.
- **Studio:** [2D 물리 화면](workspace.md#2d-화면의-반도체)이 실행합니다. 훑기를 슬라이더로, n과 p를 로그 눈금으로 그리고 전류–전압 그래프를 보입니다. Studio의 다른 경로는 이 형식을 거부합니다.
- **스터디 루프 없음.** 스터디는 `{"type": "single"}`이고, 바이어스 스윕은 접촉의 전압 목록입니다.
