# Studio 3D 보기(실험적)

[English](../../../../../packages/simcase/studio_3d.md) | **한국어**

[문서 홈](../../index.md)

상태: **실험적.** 3D 보기는 버전 1 형상 문서([계약](geometry_document.md))의 `3d`
구성 요소를 `/geometry-lab`의 [형상 실험실](geometry_lab.md) 페이지에서 보여 줍니다.
읽기 전용이며, 5단계 엔진(`simcase.geometry_engine3d`)이 받는 것, 곧 상자와 `layers`
기능의 슬래브 층, 그리고 표시 모양으로 그리는 meshloom builder 모양의 원통과 구([원통과 구](#원통과-구)), 그리고 검사·표시·단면이 받는 rect, trapezoid, polygon
extrude([보내는 것과 응답](#보내는-것과-응답))를 받으며, 이를 메시하고([메시](#메시)) 서버에서 3D 정상 열을 풀 수 있습니다([실행](#실행)). [작업 공간 빌더](workspace.md)에서 이 피처를 추가하고 편집할 수 있습니다. 페이지, 조작, HTTP 응답은 어느 릴리스에서든 바뀔 수 있습니다.

## 사용

모델 작업 공간의 3D 카드는 [3D 튜토리얼](studio_3d_tutorial.md)에서 단계별로 다룹니다. 이 페이지는 형상 실험실을 다룹니다.

Studio를 시작하고 형상 실험실을 엽니다.

```sh
python -m simcase.studio            # 그다음 http://127.0.0.1:8765/geometry-lab 을 엽니다
```

**Start from**에서 **Via in a layer stack (3D example)**를 고르거나, 보여 줄 구성 요소가
`3d`인 문서를 엽니다. 2D 구성 요소가 있는 문서는 예전처럼 그것을 먼저 보여 주므로
**Component**에서 `3d` 구성 요소를 고릅니다. 카드 문서
(`simcase/studio/static/model3d-via-stack.json`, 단위 µm)는 10 × 10 영역에 슬래브 층
세 개(기판 0–2, 산화막 2–3, 위 실리콘 3–4, `layers` 기능 `stack` 하나)와 산화막을
관통하는 구리 상자 `via`(x, y는 [4, 6], z는 [2, 3])로 되어 있습니다.

같은 보기가 작업 공간 3D 모델의 Model 페이지이며, 거기서 문서를 편집하고 고른 면으로 선택을
만듭니다: [3D 모델](workspace.md#3d-모델실험적)을 보십시오.

같은 보기가 작업 공간 3D 모델의 Model 페이지이며, 거기서 문서를 편집하고 고른 면으로 선택을
만듭니다: [3D 모델](workspace.md#3d-모델실험적)을 보십시오.

| 동작 | 포인터 | 키보드(보기에 초점) |
|---|---|---|
| 회전 | 끌기 | 화살표 키(한 번에 15°) |
| 이동 | Shift 끌기 또는 오른쪽 끌기 | Shift + 화살표 키 |
| 확대·축소 | 보기가 활성일 때(클릭하거나 Tab으로 들어간 뒤) 휠, 또는 Ctrl/Cmd + 휠 | `+`, `−` |
| 영역 전체 맞춤 | **Fit** | `F` |
| 축 보기 +X, −X, +Y, −Y, +Z, −Z | 버튼 | `1`–`6` |
| 등각 보기 | **Iso** | `0` 또는 `I` |
| 면 고르기 | 클릭 | **Faces** 목록: Tab으로 항목에 가서 Enter |

- **Names**는 고른 면의 평면, 정확한 넓이, 양쪽 영역, 태그, 그리고 그 면이 가진 모든
  출처 이름을 정렬해 보여 줍니다(예: `stack.oxide.top`, `stack.top.bottom`, `via.z1`).
- **Faces**는 복합체의 모든 면을 이름과 함께 나열합니다. 내부 면을 포함해 모든 면에
  키보드로 가는 길입니다.
- **Regions**에는 영역마다 숨기기·보이기 상자가 있습니다. 면은 양쪽 가운데 빈(void)
  영역이 아닌 쪽이 보일 때 그립니다.
- **Section**은 x, y 또는 z가 슬라이더 값 이하인 부분만 남기고, 잘린 면의 정확한
  윤곽을 서버가 빨간 선으로 그립니다. 면 고르기는 지운 부분을 무시합니다.
- 거부 메시지는 엔진의 문구 그대로입니다. 5단계 엔진이 아직 받지 않는 기능은 이름으로
  말합니다(`E-3D-COMBINATION`, 예: `cylinder 'pin' is not taken yet in a 3d component;
  boxes, slab layers and rect, trapezoid and polygon extrudes are, …`).

3D 보기는 메시 모서리를 그리지 않습니다. 정확한 형상을 보여 줍니다. 메시는
**Mesh** 아래 자기 보기에 그립니다.

## 메시

**Mesh**는 보이는 `3d` 구성 요소의 사면체 메시를 `simcase.build_mesh3d`(meshloom)로
서버의 자식 프로세스에서 만들고, 메시의 겉면을 보여 줍니다. 물리 계산은 하지 않고
파일도 바꾸지 않습니다.

- **추정 먼저.** 3D 보기가 구성 요소를 보여 줄 때마다 페이지는 `I-MESH-ESTIMATE`
  추정(`simcase.estimate_mesh3d`, 메시하지 않음)을 받아 예를 들어 "Estimate 48,000
  tetrahedra · about 15 s"로 보여 줍니다. T = 6.3 ∫ dV / s³(s는 얇은 층과 틈에서 더 작아지는 요소
  크기, [추정](geometry_engine3d.md#사용))를 유효숫자 두 자리로
  반올림한 값과, 2 s에 추정 사면체당 0.26 ms를 더해 Studio 3D와 같은 형식으로 올림한 추정 시간입니다(상한이 아닌 추정: [메시 시간](geometry_engine3d.md#메시-시간)).
  `mesh.element_count_limit`를 넘으면 **Mesh**가 꺼지고 추정의 문구 그대로 거부를
  보여 줍니다(`E-MESH-ESTIMATE`). 서버도 그런 요청은 프로세스를 시작하기 전에 거부합니다. 메시한 뒤에
  한도보다 큰 것으로 드러난 메시는 엔진의 문구(사면체 수, 한도, 추정값) 그대로 `E-MESH-COUNT`로 작업을
  끝내고 아무것도 남기지 않습니다. 메시 단계가 그렇게 끝난 3D 열 실행도 같은 내용을 보여 줍니다.
- **진행.** 작업 중에는 Studio가 아는 단계 "Forming geometry → Meshing (expected about
  N s) → Checking the mesh → Ready"와 경과 시간(m:ss)을 보여 줍니다. 경과 시간이 추정의
  두 배를 넘으면 "taking longer than the estimate"를 덧붙입니다. 백분율은 없습니다.
  meshloom이 진행률을 알려 주지 않기 때문입니다.
- **Cancel meshing**은 자식 프로세스를 끝내고 "Meshing cancelled; nothing kept."라고
  알립니다. 이 동작의 이름은 어디서나 Cancel 하나입니다(실행에는 그대로 "Stop run").
  meshloom은 중간에 멈출 수 없으므로 작업을 끝내는 것은 자식 프로세스입니다. 배경 안에서
  영역 대각선의 6e-8만큼 떨어져 마주 보는 상자 두 개는 몇 분 동안 메시하던 입력인데, 이제
  meshloom의 "thin gap" 메시지로 곧바로 끝납니다. 어림이 상한 아래인 틈은 여전히 몇 분 동안
  메시할 수 있습니다(면이 0.2 µm 조각에서만 6e-8 떨어져 마주 보는 상자 둘; 기록된 실행은
  [메시 시간](geometry_engine3d.md#메시-시간)에 있습니다). 그런
  작업은 Cancel로 끝냅니다(어떤 틈을 검사하는지는 meshloom 개요의 한계 항목에 있습니다).
- **한 번에 하나.** 서버는 3D 모델을 한 번에 하나만 메시합니다. 두 번째 요청에는 429
  "Studio is already meshing one 3D model; wait for it or cancel it."으로 답합니다.
- **재사용.** 서버는 메시를 최대 네 개까지 서버 프로세스가 살아 있는 동안 보관하며, 각
  메시는 구성 요소 이름과 정규화한 `geometry`와 `mesh` 블록(키 정렬, 공백 없음, 숫자는
  쓴 그대로)의 SHA-256으로 구분합니다. 블록이 그대로면 **Mesh**가 보관한 메시를 바로
  답하고, 나중의 Run도 구성 요소와 키가 같으면 그것을 다시 씁니다. 구성 요소 이름이 같은
  두 문서(예: `t_ox`가 다른 카드 1의 두 탭)도 메시를 하나씩 보관합니다. 네 개를 넘으면
  가장 오래전에 쓴 메시를 버립니다. 메시를 만들 때, **Mesh**가 보관한 메시로 답할 때,
  Run이 보관한 메시를 가져갈 때가 모두 쓴 것으로 셉니다. 문서가 바뀌면 다음 메시 전까지 메시
  보기를 흐리게 합니다.
- **메시 보기**는 메시의 바깥 삼각형과 경계면 삼각형을 영역별 색과 메시 모서리로
  그리며, 3D 보기와 같은 키, 카메라, 숨긴 영역, 단면을 씁니다. 메시 보기에서 고르면
  같은 면 id로 같은 면을 고르고 **Names** 패널은 같은 이름(메시의 `provenance_faces`)을
  보여 줍니다. 통계는 절점, 사면체, 영역 수와 형상 품질 q = 3 r_in/R_circ(정사면체에서
  1)의 최솟값과 중앙값입니다. 이 품질은 meshloom 검증이 쓰는 척도입니다
  ([meshloom](../meshloom/overview.md)). meshloom의 `stats`에는 사면체별 품질이 없어
  Studio가 메시에서 q를 계산합니다.
- **경로**는 `thermal.steady3d` 종류의 것입니다(`simcase.build_thermal3d_mesh`). 판 `layers` 피처
  하나만 가진 구성 요소(E1)는 `meshine.extrude`로, 그 밖에는 `simcase.build_mesh3d`로 메시합니다.
  압출 경로의 추정은 그 경로의 개수로, 발자국 삼각형 10,000개까지는 정확하고 그 위로는 하한입니다. 하한일 때는
  한도 확인이 자식 프로세스에서 발자국 메시 뒤, 압출 전에 추정과 같은 문구로 일어날 수 있습니다
  ([추정](geometry_engine3d.md)). 추정 응답에 `route`와 `count`가 더해집니다.

## 실행

`POST /api/model3d/run`은 `thermal.steady3d` 문서([3D 정상 열](thermal_steady3d.md)) 또는
`thermal.transient3d` 문서([3D 과도 열](thermal_transient3d.md); [시간 의존](#시간-의존)) 또는
`joule.steady3d` 문서([전류](#전류정상-줄-가열))를 서버에서 풀고
값, 겉면 지도, 단면, 탐침을 응답합니다. 사면체와 해는 서버 밖으로 나가지 않습니다.

- **프로세스 전에 거부**합니다. 읽기 또는 추정의 문구 그대로입니다: `thermal.steady3d` 항목 하나가 아닌
  문서, 이 종류의 읽기가 거부하는 문서(그 코드와 함께), `mesh.element_count_limit`를 넘는 메시 추정.
- **종류에 따라.** 실행, 확인의 `run` 부분, 메시 자식 프로세스는 문서의 종류를 표 하나
  (`simcase.studio.run_kinds.RUN_KINDS`)에서 찾습니다: 기록 형식, 메셔, 솔버, 그리고 풀이를 자식 프로세스에서
  돌리는지. 표에는 `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`, 그다음 `mechanics.elasticity3d`, `mechanics.modes3d`, [비선형 고체 종류](#접촉-소성-대변형), [전자기와 음향 종류](#전자기와-음향-종류), [공액 열전달](#공액-열전달), [하중을 받는 고유진동수](#하중을-받는-고유진동수)가 있습니다. 물리 항목 하나가 다른 종류인 문서는
  확인과 실행 모두 아무것도 시작하기 전에 거부합니다(400, `E-CONTRACT`): *Studio's 3D run does not take
  thermal.transient2d documents yet; it takes acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.* 문자열이 아닌 `type`은
JSON으로(40자까지) 보입니다: *Studio's 3D run takes a physics type written as a name in quotes; this entry's type
is 5. It takes acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.* 메시만 있는 문서는 전처럼
  `thermal.steady3d` 메셔로 메시합니다.
- **두 단계.** `mesh`: 구성 요소에 보관한 메시의 재사용 키가 같으면 바로 씁니다(`reused: true`, 프로세스
  없음). 아니면 [메시](#메시) 작업 그 자체를 자식 프로세스에서 돌리고, **Mesh**처럼 그 구성 요소의 메시로
  보관합니다. `solve`: 서버 스레드에서 `simcase.mesh3d_from_arrays`로 되읽은 보관 메시에
  `simcase.solve_thermal3d`를 돌리므로([이미 있는 메시에서](thermal_steady3d.md#이미-있는-메시에서)) 결과가
  `simcase.run`과 비트까지 같습니다. 상태는 메시 작업과 같은 필드입니다: `steps` `mesh`, `solve`, `done`
  가운데 `step`, 경과·예상 시간, `longer_than_estimate`(메시 단계에서만: 예상 시간은 메시 추정), `route`.
- **한 번에 실행 하나**, 서버마다 메시 자식 프로세스 하나. 메시가 필요한 실행은 메시 작업이 도는 동안 거부합니다(429,
  "Studio is already running one 3D heat model; wait for it or cancel it." 또는 메시 작업의 문구). 메시를 보관한
  실행은 자식 프로세스가 필요 없으므로 도는 메시 작업 옆에서 풉니다. 다만 시간 의존 실행은 풀이 자식 프로세스가
  그 자리 하나를 차지하므로, 메시 작업이 도는 동안 거부하고(메시 작업의 문구) 그것이 푸는 동안 메시 작업은
  시작하지 않습니다.
- **도는 풀이와 메시는 화면을 붙듭니다.** 끝나기 전에는 파일, 카드, 다른 3D 문서가 열리지 않고, 기다리거나 취소하라고 말합니다.
  서버가 15초쯤 답하지 않거나 취소에 5초 안에 답하지 않으면 그렇게 말하고, 그때부터 다른 모델을 열 수 있습니다. 돌던 것은 잃을 수 있습니다.
  늦게 온 답도 받습니다. 라이브러리에서는 그 말 옆에 취소 단추가 있는 화면으로 돌아가는 단추가 있고, 새로 고침은 먼저 묻습니다.
- **답은 물어본 문서의 것입니다.** 서버가 답하지 않는 동안 다른 문서를 열면, 서버가 번호를 주는 대로 메시나 실행의 시작을 취소하고, 늦게 온
  단면, 점 값, 장은 버립니다. 그 전에 **Mesh**나 **Run**을 한 번 더 눌러도 아무것도 시작하지 않습니다.
- **실행 전의 경고.** 메시지에는 문서를 읽는 쪽이 낸 경고(예를 들어 보통 범위를 크게 벗어난 영률)가 Run이 받는 모든 종류에서
  나옵니다. 문서가 그 경고를 받아들이면 빠집니다.
- **값은 적힌 대로 둡니다.** 칸은 문서를 읽는 쪽이 그 값에 받는 모든 단위(25 degC, 2 GHz, 0.4 W/(cm K))를 받고, 그 단위로
  적습니다. 형상의 길이는 m, mm, um, nm를 받습니다. 아무것도 고치지 않은 칸을 적용하는 것은 편집이 아닙니다.
- **경고를 받아들인 값.** `{"value": …, "accept": {…}}`로 적은 값은 값만 보여 주고 값만 고칩니다. 보내고 저장하는 모델은 그
  값이 그대로인 동안 까닭을 지닙니다. 값을 바꾸면 까닭이 빠지고, 실행 취소하면 둘 다 돌아옵니다.
  목록의 항목을 옮기거나 지우면 까닭은 제 항목을 따라갑니다. 같은 항목이 여럿이라 어느 것인지 가릴 수 없으면 까닭을 떼고 그렇게 말합니다.
- **Cancel**은 mesh 단계에서 **Cancel meshing**처럼 자식 프로세스를 끝냅니다. 정상 실행의 풀이는 중단할 수 없으므로
  solve 단계의 Cancel은 실행을 취소로 표시하고("Run cancelled; nothing kept.") 풀이가 돌아오면 결과를
  버립니다.
- **고정 온도가 없는 연결된 영역 묶음**은 영역 이름을 들어 거부합니다: "Fixed temperature is missing on the
  connected group of regions 'B': each connected group of regions needs one (galerkin: each connected component of
  the mesh needs a Dirichlet node)". 2026-12-07부터는 종류가 풀이 전에 찾고(`simcase.thermal3d.check_anchors`,
  `joule.steady3d`·열응력 종류와 공유), 그 거부가 몸체마다의 영역 이름(`unanchored_regions`)을 지닙니다. 그래도
  Studio에 닿는 galerkin 거부는 전처럼 `heat3d_runs._unanchored`가 사면체의 연결 성분에서 다시 읽습니다. 내부 면의 고정
  온도는 읽기가 거부합니다("Fixed temperature needs an outer face; …").

응답(`/api/model3d/runs/{run}/…`; 위치는 보기의 `origin_m`에서 잰 float32, 요청의 길이는 단면처럼 구성
요소의 단위):

| 경로 | 응답 |
|---|---|
| `values` | `heat_rate_by_selection`(`prescribed_temperature` 이름마다 W, 실행의 `heat_rates_by_boundary()`: [모서리를 공유하는 이름은 나눔](thermal_steady3d.md#고정-온도-이름별-열률)), `heat_rate_rule`(`"boundary-flux"`. 그 전에 저장된 실행에는 없고, 거기서는 모서리를 공유한 이름들이 그 모서리를 앞 이름에 셈), `total_source`, `balance_residual`(바깥으로 나간 열에서 열원을 뺀 W)과 `relative_balance_residual`, 노드·위치·영역이 붙은 `temperature_min`과 `temperature_max`, 메시 통계, 경로, 재사용 키, `document_sha256`(정규화한 문서의 해시). `thermal.steady3d` 실행은 문서에 `convection`, `radiation`, `natural_convection`이 있을 때만 각각 `outward_convective_heat_rate`, `outward_radiative_heat_rate`, `outward_natural_convective_heat_rate`(W, 요약의 합계)를 더함 |
| `extremes` | `{run, temperature_min: {node, regions}, temperature_max: {node, regions}}`: 각 극값 노드를 나누는 사면체들의 서로 다른 영역, 메시의 영역 순서로, 서버가 가진 메시에서(HTTP 보기; `values`, 내보내기, 기록은 그대로). 서버가 갖지 않은 실행은 다른 실행 경로처럼 거부(404, *no such 3D heat run*) |
| `surface` | 메시 응답의 면, 영역, 위치, 삼각형과 면 id, 그 노드의 `temperature`(float32) |
| `cut {axis, at}` | 평면에 의한 정확한 P1 절단: 사면체마다 평면 위 노드와 모서리 교점, 교점의 T는 그 모서리에서 보간; 평면에 놓인 면은 한 번만; 삼각형은 +축을 봅니다 |
| `probe {point}` | 점을 담은 사면체에서 P1 보간 T, 영역, 무게중심 좌표; 메시한 영역 밖이면 거부 |
| `export/cut.csv?axis=&at=` | `# cut plane: z = 1.2345 mm (0.0012345 m)`, `# run: …`, `# document_sha256: …` 다음에 `x_m,y_m,z_m,temperature_K`(float64, `repr`) |
| `export/surface.csv` | 겉면 노드, `x_m,y_m,z_m,temperature_K,face`(노드의 첫 삼각형이 속한 면의 provenance 이름), 같은 머리 줄 |
| `export/run.json` | `{values, document}` |
| `record?maps=kept` | 실행 기록 `thermal-steady3d-run-v1`: `document`, `document_sha256`, `values`, `mesh`, `maps`(`kept`이면 `surface`, `not kept`이면 그 개수; [멀티피직스 실행의 maps](workspace.md)와 같음) |

`cut`, `probe`, `export/cut.csv`, `export/probe.csv`와 단면(`POST /api/model3d/section`)이 읽는 수(`at`, `point`의 각 좌표)는 무엇을 계산하기 전에 그 글자로
읽습니다: ASCII 숫자의 십진수, 64자 이하, 10의 거듭제곱이 −300에서 300(첫 유효 숫자부터 세므로 `1e300`과
`0.001e303`은 읽고 `1e301`은 읽지 않습니다). 그 밖의 수는 400 "at: the number is out of range (at most 64
characters, with a power of ten from -300 to 300)"(또는 "point: …")로 답하므로, 읽은 수는 어느 길이 단위에서도
미터로 유한한 길이입니다.

정상 실행의 응답은 `time`을 받지 않고, 주면 거부합니다(400, *time: a steady run has no study times*).

### 시간 의존

**Study 1 · Time dependent**는 `thermal.transient3d` 문서 하나([3D 과도 열](thermal_transient3d.md))를 쓰고,
**Steady**는 `thermal.steady3d`를 씁니다. 바꾸기는 편집 한 번이고 Undo 한 단계입니다. Steady로 바꾸면 정상
읽기가 거부하는 키(`initial_temperature`, `heat_source_window`, `inward_heat_flux`, `convection`, 연구)를
지우고 *Time settings removed; Undo restores them.*라고 알립니다. 앞선 실행은 자기 문서를 그대로 두며
**Use this run's inputs**가 그 문서를 되돌립니다.

- **트리.** Heat transfer (3D) 아래: **Heat capacity**(Materials에서, J/(m³ K); 없는 재료가 있으면 표시),
  **Initial temperature**, 열원마다 창(*always on* 또는 *on 0–2 ms*). Study 1은 *Time dependent 0–20 ms ·
  40 steps*로 읽힙니다.
- **시각.** 범위(시작, 끝, 걸음 수)나 목록으로 넣고, `study.time` `{"unit": "s", "values": […]}`로 씁니다.
  많아야 200개(엔진 상한), 증가해야 합니다.
  문서의 시각은 fs부터 h까지 어느 단위여도 됩니다. 칸을 고치지 않고 **Set times**를 누르면 문서가 그대로 남습니다.
  간격이 고르지 않은 시각은 목록 칸에 들어 있고, 옆에 범위를 적으면 범위가 그 자리를 대신합니다.
- **Studio의 가드**는 엔진의 읽기보다 먼저, 화면과 실행 경로가 같은 문구로 검사합니다:
  - *The study has 201 times; the 3D transient run takes at most 200 times.*
  - *Study times must increase; 2 ms comes after 3 ms.*
  - *Heat capacity of Cu is 5e9 J/(m³ K); Studio takes 1e3 to 1e8.*
  - *Initial temperature 0.5 K is outside 1 to 2000 K.*

  시각은 연구의 표시 단위로 보입니다: s, ms, µs, ns 가운데 마지막 시각이 1 이상이 되는 가장 큰 단위.
- **엔진의 거부를 Studio 문구로.** 코드와 경로로 대응시킵니다:
  - *Heat capacity is missing for SiO2 (Materials).* (`E-PROPERTY-MISSING`)
  - *Heat source 1 turns off at 1.5 ms, which is not a study time; add it to the times.*
  - 초기 온도 거부는 엔진 문구 그대로입니다: *Initial temperature 300 K differs from Fixed temperature
    301 K on z1; at t = 0 they must agree.*
  - 나머지 거부도 엔진 문구 그대로입니다.
- **열원 전체에 창 하나.** 창은 열원 노드에서 정하고 모든 열원이 같이 씁니다. 엔진이
  `heat_source_window` 하나만 받기 때문입니다. 창이 서로 다르면 실행 전에 거부합니다: *Heat sources 1
  and 2 have different on times; the 3D transient run takes one window for all heat sources.*
- **크기.** 실행 하나에 연구 시각 수 × 메시 노드 수가 20,000,000 값 이하여야 합니다(float64로 약 160 MB).
  넘으면 *200 times × 105,633 nodes is over the 20,000,000 values a run keeps; use fewer times or a coarser
  mesh.*로 거부합니다(400, `E-CONTRACT`). 노드 수는 메시가 있어야 알 수 있습니다:
  - 구성 요소의 메시를 보관하고 있으면 어떤 프로세스보다 먼저 거부합니다.
  - 아니면 메시 단계가 돌고, 메시 자식 프로세스 뒤, 풀이 자식 프로세스 전에 거부로 실행이 끝납니다.
- **풀이는 spawn 자식 프로세스에서** 메시처럼 돌므로 **Cancel run**이 그것을 끝냅니다. galerkin 풀이에는 걸음
  콜백이 없습니다. 풀이는 서버의 자식 프로세스 자리 하나를 차지하므로, 도는 동안 메시 작업은 시작하지 않습니다
  (429). 자식은 보관 메시를 `simcase.mesh3d_from_arrays`로 되읽어 `simcase.solve_transient_thermal3d`로 풀고,
  시각, 온도 이력(S × N), 저장 열, 엔진 요약을 정해진 이름으로 임시 디렉터리에 씁니다. 부모는 그것을 되읽고
  디렉터리를 지운 뒤에야 실행이 끝났다고 알립니다. 정상 실행은 지금처럼 스레드에서 돕니다.
- **연구 시각에서의 응답.** `surface?time=i`, `cut {axis, at, time}`, `probe {point, time}`,
  `extremes?time=i`, `&time=i`를 붙인 `export/cut.csv`와 `export/surface.csv`는 연구 시각의 번호를 받습니다.
  없거나 범위 밖이면 400입니다: *time: the index of a study time, 0 to 4*. 보간한 시각은 없습니다.
  `probe {point, time: "all"}`은 T(t) 계열을 응답하고, `export/probe.csv?point=x,y,z`는 `# probe over time:
  (100, 100, 600) um`, `# run`, `# document_sha256`, `# point_m: …`, `# region: …` 다음에
  `time_s,temperature_K`로 씁니다. 탐침의 사면체 네 꼭짓점 온도가 모두 같으면 그 온도를 정확히 응답합니다
  (초기 시각의 표본은 초기 온도입니다).
- **값**은 엔진 요약의 키를 그대로 담습니다(`time`, 시각마다 `minimum_temperature`, `maximum_temperature`와 그
  `_location`, `stored_heat`, `generated_heat_rate`, `heat_storage_rate`, `outward_heat_rate_by_boundary`,
  `heat_rate_imbalance` 등). 벽시계 `timing`은 뺍니다. Studio는 `run`, `component`, `document_sha256`과 `mesh`
  안의 메시 키를 더합니다.
- **기록** `thermal-transient3d-run-v1`: F3의 최상위 키(`result`, `run`, `document`, `document_sha256`,
  `values`, `mesh`, `maps`, 그다음 `surface` 또는 `counts`)에 `frames`를 더합니다. `frames`는 겉면 지도를 보관한
  시각 번호를 정렬한 것입니다: 첫 시각, 마지막 시각, 그리고 `record?frames=2,7`이 요청한 시각이며 많아야
  12개입니다. `surface.temperature`는 frames × 겉면 노드, float32입니다. 값만 있는 기록은 `frames: []`입니다.
- **보관하는 실행.** 끝난 시간 의존 실행이 서버 메모리에 차지하는 크기는 모두 합해 512 MiB가
  상한입니다(`heat3d_transient.HELD_BYTES`). 가장 오래된 것부터 버리고 가장 새 것은 늘 남깁니다. 버린 실행의
  응답은 다시 계산하라고 합니다: *Recompute this run to show t = 0.5 ms.*
- **결과.** 정확한 연구 시각 위의 시간 슬라이더, 그 시각의 겉면 지도, 실행 전체에 걸친 색 범위 하나(또는
  *This time*). 그 시각의 값 표, T max(t)와 경계별 열률 그래프, 그래프와 CSV가 있는 **Probe over time**.
  파일에서 연 실행은 보관한 프레임을 보여 주고, 나머지는 *Recompute this run to show t = 0.1 ms.*로
  읽힙니다. Compare는 같은 종류의 실행끼리 짝지으며 정상 실행만 내놓습니다.
- **에너지 균형 줄.** 한 걸음에서 값 표는 *Energy balance residual: <imbalance> W (<key> of <D> W, the largest
  gross heat rate of the run)*로 읽힙니다. `heat_rate_imbalance`, 그리고 `largest_gross_heat_rate`에 대한
  `relative_conservation_residual`입니다([정의](thermal_transient3d.md#결과)). 표 아래의 안내는 *gross*가 무엇인지,
  이 잔차가 각 걸음 자체의 정확도가 아니라 실행의 가장 큰 흐름의 척도에서 본 실행 전체의 균형을 검사한다는 것을
  말합니다. 엔진이 `largest_gross_heat_rate`를 보고하기 전에 쓴 기록은 그때의 문구를 그대로 씁니다:
  *(… of the summed heat rates)*.
- **보관한 프레임**은 풀이의 float64 절점 온도를 그 인덱스에서 float32로 바꾼 값과 정확히 같으므로, 각 값에서
  2⁻²⁴ 이내입니다. 기록의 `frames`는 순증가합니다.
- **세션.** 문서나 실행 하나가 시간 의존이면 model3d 세션 버전 2([F2](workspace.md))로 저장합니다. 아니면
  버전 1로, 전과 바이트까지 같게 저장합니다. T1 이전 Studio는 버전 2를 자기 문구로 거부합니다(*newer than
  this Studio reads*). 프로젝트 봉투(F1)는 그대로입니다.

### 전류(정상 줄 가열)

Heat transfer (3D) 페이지의 **Add Electric currents**는 정상 열 모델을 `joule.steady3d` 문서 하나로
바꿉니다([3D 구성 요소의 정상 줄 가열](joule_steady3d.md)). 열원은 *Heat sources removed; a Joule run is
heated by its current only. Undo restores them.*라는 알림과 함께 사라집니다. **Remove Electric currents**는
*Electric settings removed; Undo restores them.*라는 알림과 함께 `thermal.steady3d`로 되돌립니다. 둘 다 편집
한 번이고 Undo 한 단계입니다. 줄 모델은 정상 상태입니다:
- Time dependent는 *Time-dependent Joule heating comes later; remove Electric currents first.*로 거부합니다.
- 시간 의존 모델에 Electric currents를 더하면 *Time-dependent Joule heating comes later; set Study 1 to
  Steady first.*로 거부합니다.

- **트리.**
  - Electric currents (3D): **Electrical conductivity**(Materials에서, S/m, 상수), **Fixed potential n**과
    **Ground n** 행, 나머지 바깥 면은 **Insulating**.
  - **Multiphysics**: **Electromagnetic heating**, Electric currents → Heat transfer(J·E, 사면체마다).
  - 0 V 고정 전위는 접지입니다. 행 번호는 묶음마다 문서 순서로 매기며, 실행 경로도 같은 이름으로 부릅니다.
- **초안 문구의 거부와 트리 표시.**
  - 읽기의 거부는 아무것도 시작하기 전에 확인에서 오며, 경로를 담아 그 행을 표시합니다:
    - *Fixed potential needs an outer face; via.z1 is inside.*
    - *Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).*
  - 메시가 있어야 하는 거부는 메시 단계 뒤 실행을 끝내고, 실패한 실행에서 그 행을 표시합니다:
    - *Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch.* 엔진은 키 이름으로
      말하고 Studio는 트리의 이름으로 말합니다.
    - *The connected group of regions via has no fixed potential.*
- **풀이**는 정상 열처럼 서버 스레드의 `simcase.solve_joule3d`이므로 Cancel은 결과를 버립니다. 메시는
  `build_joule3d_mesh`의 것이고 이는 `build_thermal3d_mesh`의 것이므로, 한 기하의 열 실행과 줄 실행이 보관
  메시를 같이 씁니다.
- **값**은 엔진의 balance 키를 그대로 나열합니다: 단자마다 `inward_current`(모델로 들어가는 방향이 양수),
  단자가 둘이면 `potential_difference`와 `resistance`, `joule_power`, `inward_electric_power`(공급 전력),
  `electric_power_imbalance`, 열률, `reaction_heat_rate_by_boundary`. 그다음에 실행 기록의 정상 열 키가
  옵니다: `heat_rate_by_selection`, `total_source`(줄 열), `balance_residual`, `temperature_min`과
  `temperature_max`, `mesh`.
- **기록** `joule-steady3d-run-v1`: 정상 기록의 키에 더해, 겉면에 `electric_potential`(겉면 노드마다
  float32)과 `current_density_magnitude`(겉면 삼각형마다 float32, 삼각형을 칠하는 영역 쪽 사면체의 값)를
  보관합니다. 줄 열 밀도는 기록에 없습니다. 서버가 가진 실행은 그것을 응답하고
  (`surface?field=joule_power_density`), 파일에서 연 실행은 *Recompute this run to show its Joule heat
  density.*로 읽힙니다.
- **필드.** `surface`, `cut`, CSV 내보내기는 `field`를 받습니다:
  - `temperature`(기본), `electric_potential`, `current_density_magnitude`, `joule_power_density`.
  - 열 실행은 다른 필드를 거부합니다(400, *field: a heat run has temperature only*).
  - T와 V의 단면은 정확한 P1 절단입니다. |J|와 줄 열 밀도의 단면은 단면 삼각형마다, 그 삼각형이 놓인
    사면체의 값으로 상수입니다.
  - `cut.csv?field=`는 T와 V를 점 행으로, |J|와 줄 열 밀도를 삼각형 무게중심 행으로, 미터 단위로 씁니다.
  - 줄 실행의 탐침은 T, V, 그 사면체의 전류 밀도 벡터와 |J|를 응답합니다.
- **결과.** 겉면과 단면에 쓰는 Quantity 선택(Temperature, Electric potential, |J|, Joule heat density).
  값 표는 단자별 전류, ΔV, R, 줄 전력과 공급 전력, 균형을 보인 뒤 열 행을 보입니다.
- **Compare**는 모든 실행을 내놓습니다. 연구 종류가 다른 짝은 *Compare takes two runs of one study type;
  Run 2 is time dependent, Run 1 is steady.*로, 종류가 다른 짝은 *Compare takes two runs of one kind; Run 2
  is Joule heating, Run 1 is heat transfer.*로 거부합니다. 시간 의존 실행 둘은 *Compare of two
  time-dependent runs comes later.*로 읽힙니다. 줄 실행 짝은 열 행에 단자별 전류, R, 줄 전력을 더합니다.
- **세션.** 줄 문서나 기록은 시간 의존처럼 model3d 세션 버전 2로 저장합니다. 정상 열은 바이트까지 같은
  버전 1 그대로입니다. Studio는 물리 항목을 `physics.heat`로 쓰고, 줄 문서의 전기 설정은 이름과 상관없이 그
  문서의 물리 항목 하나에서 읽습니다. 그래서 엔진의 시험처럼 `physics.joule`로 손으로 쓴 문서도 고정 전위와
  접지가 보이게 열립니다.

### 고체 역학(열응력)

`mechanics.thermoelastic3d` 문서([3D 구성 요소의 정상 열 후 열응력](mechanics_thermoelastic3d.md))도 같은 경로로
실행합니다. physics 항목은 하나이고 Studio는 이를 `physics.heat`로 씁니다. 그 항목에 열 키, `supports`,
`stress_free_temperature`가 들어갑니다.

- **Studio 문구의 거절.** 읽기 거절은 검사에서 무엇이든 시작하기 전에 오며 경로를 담습니다.
  - *Thermal expansion coefficient is missing for Cu.* *Young's modulus*, *Poisson ratio*,
    *Thermal conductivity is missing for Cu.*도 같습니다.
  - *Poisson ratio must be between −1 and 0.5.*
  - 그 밖의 거절은 엔진의 문구 그대로입니다.
- **물체를 풀어 두는 지지.** 엔진의 문장에서 구성 요소를 트리의 이름으로 부릅니다: *Supports leave Component 1
  free to move or turn in 3 independent ways (translation along x and y; rotation about z); fix one face, or add
  rollers on three faces, normal to x, y and z.* 수는 지지가 풀어 두는 독립 운동의 개수이고 괄호 안은 그 이름이며, 따로 떨어진 몸체는 영역 이름으로 부릅니다("…, a separate
  body of Component 1, …"). 엔진의 검사는 메시가 있어야 합니다. 구성 요소의 메시가 문서의 재사용 키로
  보관되어 있으면 검사 경로가 편집할 때마다 프로세스 없이 답합니다(`simcase.check_thermoelastic3d_supports`).
  보관된 메시가 없으면 Run이 메시 단계 뒤, 풀이 전에 거절합니다. 어느 쪽이든 열이나 탄성 풀이는 돌지
  않습니다.
- **풀이**는 정상 열처럼 서버 스레드에서 `simcase.solve_thermoelastic3d`로 하므로 Cancel은 결과를 버립니다.
  메시는 `build_thermal3d_mesh`의 것이므로, 한 형상의 정상·시간 의존·줄·응력 실행은 보관된 메시를 함께 씁니다.
- **크기.** Studio에는 응력 실행만의 한도가 없습니다. 한도는 엔진의 변위 미지수 경계(3 × 절점, 1,500,000;
  [한계](mechanics_thermoelastic3d.md#한계)) 하나이며, 메시 단계 뒤 어느 풀이보다 먼저 엔진의 문구로 거절합니다:
  *mesh.element_size: 500,001 nodes × 3 = 1,500,003 displacement unknowns; the limit is 1,500,000. Use a
  larger mesh.element_size; the elastic solve's memory and time grow quickly with size and depend on shape.*
  미지수 100,000개를 넘으면 엔진은 반복만으로 풀고, 반복이 풀지 못한 모델은 같은 코드로 엔진의 문구로 거절합니다.
  10 µm의 카드 1(미지수 78,516개)은 전과 같이 풀립니다. 8 µm의 카드 1(미지수 144,828개)은 2026-12-08까지 100,000
  경계가 거절했으나 이제 반복만으로 풀립니다: 경로로 26.1초, 서버 프로세스 최대 1,964 MiB(arm64 노트북, macOS, BLAS
  스레드 하나, `ru_maxrss`, 메시 자식 프로세스는 세지 않음. 이 페이지 표의 Linux 기계에서는 재지 않았습니다).
  6 µm의 카드 1은 메시 전에 `mesh.element_count_limit`가 거절합니다.
  사면체 수로 정하는 Studio 한도를 등록했으나(PX5: 가장 큰 정상 점의 시간과 메모리 안에 드는 가장 큰 응력 점),
  잰 뒤에 규칙의 전제가 바뀌어 버렸습니다. 처음 점들은 다른 체크아웃의 예전 엔진을 가져와 쟀습니다: 응력 10 µm
  56.75초, 1,937 MiB; 8 µm 269.87초, 5,495 MiB; 정상 6 µm(사면체 570,226개) 129.42초, 3,266.5 MiB. 이 페이지가
  설명하는 엔진에서 다시 재면(점마다 새 프로세스, BLAS 스레드 하나, 2026-12-04 10:53–10:57 UTC): 응력 10 µm(사면체
  129,462개) 11.20초, 899.7 MiB; 8 µm(246,398개) 39.44초, 1,616.9 MiB; 정상 6 µm 7.88초, 711.6 MiB. 정상 풀이는 16배,
  응력 풀이는 5배 빨라졌으므로 10 µm도 그 규칙을 넘지 못하지만 절대 비용은 작습니다. 어느 분해보다 먼저 거절하는
  그날 엔진의 경계(미지수 100,000개, 2026-12-08부터는 분해해도 되는 개수의 경계)는 등록했던 한도처럼 10 µm와 8 µm
  사이에 있었습니다.
  **절대 상한.** 분해 경계인 미지수 100,000개 바로 아래의 실행이 이 경로(서버 프로세스, 메시 자식, 기록)에서 얼마를 쓰는지를
  2026-12-06에 시간이나 메모리를 읽기 전에 등록했습니다: 사례마다 최대 메모리 4,096 MiB 이하, 1,800초 안에
  끝나야 합니다. 엔진의 경계를 정한 두 선과 같습니다. 사례는 9.5 µm의 카드 1(10, 9.5, 9, 8.5 µm 중 경계 안의
  가장 작은 크기; 9 µm는 미지수 105,336개)과 경계를 정한 조밀한 정육면체의 meshloom 경로 0.32 mm, extrude 경로
  0.37 mm이며, 각각 Studio가 돌리는 그대로와 반복을 끈 채(반복이 거부될 때 돌아가는 분해)로 돌립니다. 최대
  메모리는 프로세스의 VmHWM과 자식들의 최대 RSS 중 큰 값이고, 시간은 POST부터 `done`까지입니다. main 전용 job
  `studio-stress3d-caps`가 판정합니다(`tests/simcase/test_studio_stress3d_caps.py`). 2026-12-06에 잰 값(4코어,
  15 GiB, BLAS 스레드 하나, 사례마다 새 프로세스)으로 여섯 모두 지킵니다:

  | 사례 | 크기 | 미지수 | 사면체 | Studio가 돌리는 그대로 | 반복을 끈 채 |
  |---|---|---|---|---|---|
  | 카드 1 | 9.5 µm | 90,300 | 149,859 | 42.43초, 1,103.7 MiB | 118.37초, 3,071.4 MiB |
  | 정육면체, meshloom | 0.32 mm | 90,204 | 153,006 | 39.70초, 1,149.6 MiB | 185.49초, 3,490.4 MiB |
  | 정육면체, extrude | 0.37 mm | 94,743 | 172,032 | 13.08초, 1,226.7 MiB | 277.13초, 3,958.1 MiB |

  반복을 끈 extrude 경로의 정육면체가 메모리 선의 97 %로 가장 가깝습니다. 같은 점의 엔진 실행([한계](mechanics_thermoelastic3d.md#한계))보다
  80 MiB 많은데, 이것이 서버와 기록의 몫입니다. 메시 자식의 최대는 209–335 MiB였습니다. 경계 아래의 다른
  모양의 모델은 더 필요할 수 있습니다. 이 상한은 이 사례들의 비용을 말할 뿐, 모든 모델이 들어간다는 뜻은
  아닙니다.
- **값**은 실행 기록의 정상 열 키(`heat_rate_by_selection`, `heat_rate_rule`, `total_source`, `balance_residual`,
  `relative_balance_residual`, `temperature_min`, `temperature_max`, `mesh`) 다음에 다음을 둡니다.
  - `maximum_displacement`: 값(m), 절점, `position_m`, 영역
  - `maximum_von_mises_stress_by_region`: 영역마다 값(Pa), 사면체와 그 도심
  - `reaction_force_by_support`: 쓴 그대로의 지지 키마다 `[x, y, z]`(N)
- **기록** `mechanics-thermoelastic3d-run-v1`: 정상 기록의 키에 더해 표면에 `displacement`(float32,
  표면 절점 × 3)와 `von_mises_stress`(표면 삼각형마다 float32, 그 사면체의 값)를 두고,
  `displacement_max`, `von_mises_stress_min`, `von_mises_stress_max`를 `{value, unit}`으로 둡니다. 응력
  성분은 기록에 없습니다. 서버가 들고 있는 실행이 답하고, 파일에서 연 실행은 *Recompute this run to show*
  다음에 그 필드를 씁니다.
- **필드.** `surface`, `cut`, CSV 내보내기는 `field`를 받습니다.
  - 절점(P1): `temperature`(기본), `displacement`(벡터), `displacement_magnitude`, `displacement_x`,
    `displacement_y`, `displacement_z`
  - 사면체(각각 상수): `von_mises_stress`, `stress_xx`, `stress_yy`, `stress_zz`, `stress_xy`,
    `stress_yz`, `stress_xz`
  - 열 실행의 `field` 응답은 바뀌지 않습니다.
  - 응력 실행의 탐침은 T, u, |u|, 그 사면체의 응력 여섯 성분과 von Mises 응력을 답합니다.

### 구조와 고유진동수

`mechanics.elasticity3d` 문서([3D 컴포넌트의 선형 탄성](mechanics_elasticity3d.md))와
`mechanics.modes3d` 문서([지지된 3D 컴포넌트의 고유진동수](mechanics_modes3d.md))도 같은 경로로,
열 종류와 같은 보관 메시에서 실행합니다. 둘 다 온도가 없습니다. Studio는 하나뿐인 물리 항목을
`physics.solid`로 씁니다.

- **구조(`mechanics.elasticity3d`).** `supports`(고정 또는 롤러), `traction`, `gauge_pressure`,
  `body_force_density`. 값은 최대 변위, 영역별 최대 von Mises 응력, 지지별 반력, 변형 에너지, 힘
  불균형입니다. 필드는 열응력 실행의 필드에서 `temperature`를 뺀 것이고 기본은
  `displacement_magnitude`입니다. 기록(`mechanics-elasticity3d-run-v1`)은 표면 절점의 `u`와 표면
  삼각형의 von Mises 응력을 범위와 함께 둡니다.
- **고유진동수(`mechanics.modes3d`).** `supports`와 `mode_count`(1–100). 하중은 받지 않습니다. `element_order` 2인
  문서도 실행하며, 그때 화면, 탐침, 기록은 꼭짓점에서의 모드를 보입니다. 연 문서에
  [성분별로 붙잡은 면](mechanics_modes3d.md#성분별로-붙잡기)이 있으면 트리에 *고정된 성분*으로 보이고 그대로 풀리며
  보존됩니다. Studio에서 더하거나 고치지는 못합니다. 값은
  모드별 진동수(Hz)와 상대 잔차, 가까운 쌍, 전체 질량입니다. 필드 답(`surface`, `cut`, `probe`, CSV
  내보내기)은 한 모드의 것입니다: `mode`, 1부터 모드 수까지, 없으면 모드 1. 필드는
  `mode_shape`(벡터), `mode_shape_magnitude`(기본), `mode_shape_x`, `mode_shape_y`,
  `mode_shape_z`입니다. 모드 모양은 질량 정규화(φᵀMφ = 1)라 단위가 *relative*이고 미터가 아닙니다.
  `frequencies.csv`는 모드마다 한 줄(`mode,frequency_Hz,relative_residual`)입니다.
  기록(`mechanics-modes3d-run-v1`)은 모든 모드의 표면 절점 모양(`mode_shapes`, 모드 × 절점 × 3,
  float32)과 모드별 최대 크기를 둡니다.
- **엔진과 같음.** 경로의 `u`, `σ`, 반력과 진동수·모양·잔차는 같은 문서의 `simcase.run`과 비트
  단위로 같습니다.
- **거부.** *Young's modulus*, *Poisson ratio* 또는 *Mass density is missing for Cu.*; *Poisson
  ratio must be between −1 and 0.5.*; 물체를 풀어 두는 지지는 열응력 실행의 말로; 그 밖의 키(범위
  밖 모드 수, 고유진동수 탐색의 하중, 지정 변위)는 엔진의 말로; 엔진의 크기 한도는 메시 단계 뒤
  풀이 전에. 필드 질의는 1–모드 수 밖의 `mode`(*mode: 1 to 6*), 다른 종류의 `mode`, 시간, 그리고
  `extremes`(온도 없음)를 거부합니다.

#### 화면에서

열 페이지(열전달 (3D))에 **구조 추가**와 **고유진동수 추가**가 있습니다. 둘 중 하나가 모델의
물리 항목을 `physics.solid`로 바꾸고, 형상과 재료는 그대로 둡니다. 지워진 설정은 실행 취소로
되돌릴 수 있다는 알림으로 이름을 밝힙니다. 각 종류의 페이지에서 다른 종류로 바꾸거나(지지는
옮겨 가고 하중은 옮겨 가지 않음) 지웁니다.

모델의 재료가 막는 물리 전환은 문서가 바뀌기 전에 거부하고, 먼저 바꿀 재료와 물성을 이름으로 밝힙니다
(`workspace-model3d-switches.mjs`; 영어와 한국어). **해석 1 · 시간 의존**, **전류 추가**, **고체역학 추가**, 이 절의
전환, 비선형 종류, 양해법 동역학과 다른 물리 메뉴는 영역이 physmat 라이브러리 재료(`"physmat:copper_vs_temperature"`)를
가리키는 모델을 거부합니다. 그 판독기는 로컬 물성만 받습니다(`slot_table.json`: `thermal.steady3d` 말고는 모두;
`em.driven3d`는 `"physmat:vacuum"`만 읽음). 거부는 라이브러리 재료마다 형상의 어디에서 쓰는지 함께 밝힙니다. **음압
추가**와 **음향 모드 추가**는 고체 모델을 거부합니다. `youngs_modulus`나 `poisson_ratio`를 주는 재료(다공성 흡음재의 골격은 빼고)를 그 물성과
함께 밝히고, 유체는 대신 `mass_density`와 `speed_of_sound`를 준다고 말합니다. 다른 재료에서는 전환이 전과 같습니다.
한계: 검사는 특징, 층, 배경이 가리키는 재료를 모두 읽으므로, 뒤 특징이 완전히 덮어 셀을 하나도 메시하지 않는 고체 특징도
전환을 막습니다. 그 특징에 유체 재료를 주거나 지우세요.
검사: `studio_model3d_library_switch.cjs`, `studio_model3d_fluid_switch.cjs`.

- **트리.** *구조 (3D)* 또는 *고유진동수 (3D)*, 그리고 *탄성 재료*(재료의 E와 ν, 진동수는 ρ도),
  *모드 수*, *고정 n*과 *롤러 n*, *표면력 n*, *게이지 압력 n*, *체적력*, *자유*. 물성이 없는 재료는
  그 줄에 이름이 나옵니다.
- **구조 실행.** 이름 붙은 배율로 변형한 표면을 |u|, u_x, u_y, u_z, von Mises 응력 또는 응력
  성분으로 칠합니다(성분은 서버가 가진 실행이 답함). 값: 최대 변위, 영역별 최대 von Mises 응력,
  지지별 반력, 변형 에너지, 힘 불균형. 탐침: u와 사면체의 응력.
- **고유진동수 실행.** 모드 선택, 진동수 표(Hz, 상대 잔차, 가까운 쌍 표시)와 질량. 고른 모드의
  모양을 변형한 표면에 그리며, 최대 크기를 영역 대각선의 5 %로 하고, |φ|, φ_x, φ_y, φ_z를
  *relative* 단위로 칠합니다. 내보내기: 기록에서 *진동수(CSV)*와 보이는 모드의 모양(CSV), 서버가
  가진 실행의 표면 CSV.
- **프로젝트.** 두 종류 모두 버전 2 세션입니다. 이전 Studio는 그 파일을 자기 말로 거부합니다.
  비교는 구조 쌍(변위, von Mises 응력, 반력, 변형 에너지)이나 고유진동수 쌍(모드 번호별 진동수,
  질량)을 받고, 섞인 쌍은 거부합니다.
- **말.** 두 종류의 화면 말은 같은 키의 영어·한국어 표에 있습니다. 화면은 영어를 보입니다.

#### 육면체에서

구조와 고유진동수에서는 Mesh 1에 **Element type**(요소 종류)이 있습니다: *Tetrahedra, 4 nodes*(기본), *Hexahedra, 8 nodes*, *Hexahedra, 27 nodes*. 고르면
[`mesh.element_type`과 `element_order`](mechanics_elasticity3d.md#육면체)를 한 번의 편집으로 쓰고, 사면체로 돌아가면 둘 다 지웁니다. 자동으로 고르지 않습니다.

- **쓸 때.** 판, 띠, 외팔보입니다. 육면체는 두께에 셀 하나로도 바르게 휘지만 4절점 사면체는 지나치게 뻣뻣합니다. 한 변을 고정한 20 × 10 × 0.5 mm 판은
  1 mm 크기에서 첫 진동수가 육면체로 1,045 Hz, 사면체로 2,281 Hz이고, 얇은 판 이론으로는 1,045 Hz입니다.
- **형상.** 상자, 전면 층, 사각 단면 extrude와 요소 크기 하나입니다. 다른 형상은 메시를 만들기 전에 Mesh 1에서 피처 이름을 대며 거부하고, 사면체로
  대신 만들지 않습니다. 이때 Messages가 요소 종류에서 사면체를 고르라고 말합니다. 보이는 셀 수는 정확한 값입니다.
- **응력**은 표면, 절단, 탐침, 값 표에서 모두 셀 꼭짓점의 값입니다. 값 표에는 셀 평균의 최댓값도 곁에 있습니다. 평균에는 셀 안의 굽힘이 빠집니다. 이웃
  셀과 평균하지 않아 셀 사이에서 색이 끊길 수 있습니다.
- **탐침**은 셀의 형상 함수로 계산합니다. 표면과 절단은 셀을 사면체 6개나 48개로 나눠 그 안에서 선형으로 그립니다. 위 판에서 그린 변위와 셀의 변위는
  가장 큰 변위의 0.1 %(8절점), 0.03 %(27절점)까지 다릅니다.
- **기록.** `mechanics-elasticity3d-hexahedra-run-v1`과 `mechanics-modes3d-hexahedra-run-v1`입니다. 육면체를 모르는 Studio는 이름을 대며 거부합니다.
  Compare는 육면체 실행과 사면체 실행을 함께 받으며, 그때 von Mises 행은 꼭짓점 값과 사면체 값을 견줍니다.
- **여기 없는 것.** 열응력과 다른 종류의 육면체, 피처마다의 크기, 실행 전의 받침 점검입니다. 받침은 Run이 풀기 전에 알려 줍니다.

### 접촉, 소성, 대변형

`mechanics.contact3d`, `mechanics.plasticity3d`, `mechanics.hyperelasticity3d` 문서([3D 접촉](mechanics_contact3d.md), [3D 소성](mechanics_plasticity3d.md),
[3D 초탄성](mechanics_hyperelasticity3d.md))도 같은 경로로, 다른 종류와 같은 보관 메시에서 실행합니다. 셋 다 온도가
없습니다. Studio는 하나뿐인 물리 항목을 `physics.solid`로 씁니다. 각각 구조의 `supports`와
`traction`(접촉과 소성은 `gauge_pressure`도), `body_force_density`, 그리고
`prescribed_displacement`({경계: {x?, y?, z?}})를 받습니다.

- **접촉(`mechanics.contact3d`).** `contact` 쌍: 종속 경계와 다른 물체의 주 경계, 또는 강체 평면·구.
  주어진 하중에서 한 번 풀므로 필드 질의는 `step`을 거부합니다. 필드: 구조의 것과 절점별
  `contact_pressure`(Pa, 기본)와 `gap`(m). 모든 쌍의 종속 승수 절점에서는 엔진 값(두 쌍이 나누는
  절점은 큰 압력과 작은 틈), 다른 절점에서는 0입니다. 값: 구조의 것, 그다음 쌍마다 종속면·주면,
  접촉력, 접촉 면적, 최대 압력, 활성·승수 절점 수; 물체 목록, 힘 불균형, 활성 집합 반복 수,
  상보성 잔차.
- **소성(`mechanics.plasticity3d`).** `load_factors`(필수)와 재료별 `yield_stress`,
  `isotropic_hardening_modulus`, `kinematic_hardening_modulus`(없으면 0으로 보고
  `hardening_taken_as_zero`에 적음). 필드: 구조의 것, `equivalent_plastic_strain`(기본)과
  `plastic_strain_xx` … `_xz`, 사면체별·무차원(단위 `1`). 값: 구조의 것, 최대 등가 소성 변형률,
  항복한 사면체 수, 주어진 하중 계수, 수렴한 하중 계수마다 한 줄(`steps`: 계수, 뉴턴 갱신 수, 최대
  등가 소성 변형률, 지지별 반력). 다른 `model`이나 `load_cases`가 든 문서는 열리지만 실행은 이름으로 거부합니다. Studio에 그 입력 칸이
  없습니다.
- **대변형(`mechanics.hyperelasticity3d`).** `load_steps` 또는 `load_factors`. 응력은 코시 응력입니다.
  필드: 구조의 것, `stretch`(최대 주 신장비 √λmax(FᵀF), 기본)와 `volume_ratio`(J = det F), 사면체별·
  무차원. 값: 구조의 것, 변형 에너지, 최소·최대 부피비와 신장비, 수렴한 하중 계수마다 한
  줄(`steps`: 계수, 뉴턴 갱신 수, 변형 에너지).
- **하중 단계.** 소성·대변형의 답(`surface`, `cut`, `probe`, CSV 내보내기)은 수렴한 하중 계수 하나의
  것입니다: `step`, 1부터 수렴한 계수 수까지, 없으면 마지막. 표면 답은 `step`, `steps`,
  `load_factor`를 밝히고, CSV는 `# load step:` 줄로 단계를 밝힙니다. 변위 필드(와 등가 소성
  변형률)는 모든 단계에 남고, 다른 필드는 경로 끝에만 남아 다른 단계에서는 거부합니다(*field:
  stress_xx is kept at the end of the load path only; ask for step 4*). 범위 밖 `step`(*step: 1 to
  4*), 하중 단계가 없는 종류의 `step`(*step: a mechanics.contact3d run has no load steps*), 이 세
  종류의 `mode`를 거부합니다.
- **보관하는 하중 경로.** 하중 계수마다 이력이 있는 종류(소성, 대변형, 마찰 접촉)의 끝난 실행이 서버 메모리에
  차지하는 크기는 모두 합해 512 MiB가 상한입니다(`heat3d_runs.HELD_STEP_BYTES`, 결과의 모든 배열을 셈). 가장
  오래된 것부터 버리고 가장 새 것은 늘 남깁니다. 버린 실행은 최신 10개 밖으로 밀린 실행처럼 답합니다: 페이지는
  기록(마지막 단계, 표)을 두고 다른 단계, 단면, 탐침, 내보내기에는 Recompute를 내놓습니다.
- **기록.** `mechanics-contact3d-run-v1`, `mechanics-plasticity3d-run-v1`,
  `mechanics-hyperelasticity3d-run-v1`은 경로 끝에서 구조처럼 표면 절점의 `u`와 표면 삼각형의 von
  Mises 응력, 그리고 종류의 필드(표면 절점의 `contact_pressure`, 표면 삼각형의
  `equivalent_plastic_strain` 또는 `stretch`)를 각각 `_min`/`_max`와 함께 둡니다. 다른 단계나 필드는
  서버가 가진 실행이 답합니다.
- **요소 차수 2.** 10절점 결과의 절점 배열은 꼭짓점을 먼저 둡니다. 표면·단면·탐침은 구조처럼
  꼭짓점 값을 사면체 안에서 선형으로 답합니다.
- **엔진과 같음.** 경로의 배열은 경로의 보관 메시에서 푼 `simcase.solve_<kind>`, 같은 문서의
  `simcase.run`과 각 배열의 최대 성분의 10⁻⁹ 안에서 같고(한 프로세스에서는 비트 단위로 같음), CLI의
  `fields.npz`도 같은 한도 안입니다.
- **거부.** *Yield stress is missing for steel.*, 그리고 영률·푸아송 비·느슨한 지지는 구조의 말로;
  그 밖의 키(접촉의 `element_order` 2나 하중 경로, 대변형의 압력, `load_factors` 없는 소성 문서, 주면이
  둘인 쌍)는 엔진의 말과 경로로. 한계 하중을 넘는 경로는 엔진의 말과 경로(`physics.<name>.load_factors`)로
  실행을 끝내고 결과를 남기지 않습니다.

#### 마찰과 재료 모형

- **마찰(`mechanics.contact3d`).** 물리 항목이나 쌍(그 쌍에서는 항목의 값을 대신함)에 `friction_coefficient`를 주면
  접촉이 `load_factors`(없으면 `[1]`)를 따라 쿨롱 마찰이 됩니다. 그런 문서는 자기 실행 종류를 씁니다: 기록
  `mechanics-contact3d-friction-run-v1`과 하중 경로라 모든 답이 하중 계수 하나의 것입니다(`step`, 없으면 마지막).
  엔진이 모든 필드를 모든 단계에 남깁니다. 새 절점 필드: `contact_state`(0 열림, 1 고착, 2 미끄럼),
  `tangential_traction`(|t_t|, Pa), `slip`(|s|, m)이며 접촉 압력처럼 놓입니다. 값에는 쌍마다 계수, 고착·미끄럼 절점
  수, 고착 면적, 최대 접선 표면력과, 하중 계수마다 한 줄(뉴턴 반복 수, 상보성 잔차, 쌍별 접촉력과 고착·미끄럼 수)이
  더해집니다. 기록은 접촉 압력 옆에 접촉 상태를 둡니다. 마찰 없는 문서는 전처럼 답하고 기록합니다.
- **대미끄러짐(`mechanics.contact3d`).** `sliding: "large"`인 문서는 마찰이 있든 없든 같은 실행 종류와 기록을 쓰며
  `load_path`의 행을 따릅니다([대미끄러짐](mechanics_contact3d.md#대미끄러짐)). 마찰 없는 행은 활성 절점에서 상태 1,
  그 밖에서 0이고 접선 표면력과 미끄럼이 없습니다. 단계 표에는 행마다 쌍별 접촉력과 강체 면의 평행 이동이 더해지고,
  마찰 없는 실행이면 절점 열은 활성 절점 수입니다. 편집기는 `sliding`과 `load_path`를 쓰지 않습니다: 그런 문서는
  **File › Open**으로 여십시오(예제 `sliding_block_on_plane.json`).
- **재료 모형(`mechanics.hyperelasticity3d`).** `model`이 네오-후크(없음, 기본), 무니–리블린(`c01_fraction`, 0–1),
  오그던(`terms`: `weight`와 `exponent`의 항 1–6개, 가중치 × 지수 > 0)을 고릅니다. 값에 문서의 `model`이 더해집니다.
- **같음.** 마찰 예제, 쌍 계수가 있는 같은 예제, 무니–리블린과 오그던 모형에서 경로는 같은 문서의 `simcase.run`·
  CLI와 각 배열 최대 성분의 10⁻⁹ 안에서 같습니다(한 프로세스에서는 비트 단위). 이 키들의 거부는 엔진의 말과
  경로입니다.

#### 화면에서(접촉, 소성, 대변형)

열 페이지에는 **접촉 추가**, **소성 추가**, **대변형 추가**도 있습니다. 각각 구조처럼 모델의 물리
항목을 `physics.solid`로 바꾸고 실행 취소로 되돌릴 수 있다는 알림을 냅니다. 접촉은 쌍 없이, 소성은
하중 계수 `[1]`로, 대변형은 하중 단계 10으로 시작합니다.

- **트리.** *접촉 (3D)*, *소성 (3D)* 또는 *대변형 (3D)*, 그리고 재료(*탄성 재료*, 또는 σy와 경화
  계수가 있는 *탄소성 재료*), *고정 n*과 *롤러 n*, *지정 변위 n*, 그리고 *접촉 쌍* 줄이나 *하중
  계수*·*하중 단계 수* 줄. 확인이 거부한 줄에는 표시가 붙습니다.
- **설정.** 경계 이름에 지지나 지정 변위(x, y, z 각각 선택, 길이); 주 경계나 강체 평면(점, 법선,
  그 변위)에 대한 접촉 쌍; 하중 계수 목록("0.25, 0.5, 1"; 대변형은 0 초과에서 1까지 증가) 또는 하중
  단계 수(1–200); 재료별 항복 응력과 경화 계수. 형식 밖의 값은 문서를 바꾸기 전에 이름 있는 말로
  거부합니다.
- **실행.** 이름 붙은 배율로 변형한 표면을 종류의 필드(기본), |u|, 그 성분, von Mises 응력 또는 응력
  성분으로 칠합니다. 소성과 대변형에는 **하중 단계** 메뉴와 단계 표(하중 계수, 뉴턴 갱신 수, 최대
  등가 소성 변형률 또는 변형 에너지)가 있습니다. 경로 끝에만 남는 필드는 이전 단계에서 |u|를
  보이며 그 사실을 알립니다. 색 막대는 무차원 양을 *1 (dimensionless)*로 적습니다. 값: 구조의 줄,
  그리고 쌍의 접촉력·면적·최대 압력·활성 절점, 항복한 사면체 수, 또는 신장비·부피비·변형 에너지.
  탐침은 보이는 단계에서 답합니다.
- **프로젝트.** 세 종류 모두 버전 2 세션입니다. 이전 Studio는 그 파일을 자기 말로 거부합니다.
  비교는 같은 종류의 쌍을 받고 섞인 쌍은 거부합니다.
- **말.** 세 종류의 화면 말은 같은 키의 영어·한국어 표에 있습니다. 화면은 영어를 보입니다.

#### 화면에서(마찰과 재료 모형)

- **접촉.** 접촉 페이지에 *마찰 계수* 칸(모든 쌍의 μ; 비우면 마찰 없음), 쌍 양식에 쌍 자신의 μ(선택), 계수를 주면
  *하중 계수* 칸이 있습니다. 트리는 *마찰 계수* 줄, 쌍마다 μ, 하중 계수를 보입니다. 마찰 실행은 **하중 단계**
  메뉴와 단계 표(하중 계수, 뉴턴 반복 수, 쌍별 고착 / 미끄럼 절점)를 갖고, 표면을 접촉 압력, 접촉 상태, |t_t|,
  |s|, 틈, |u|, 그 성분이나 응력으로 칠합니다.
- **대변형.** *재료 모형* 메뉴(네오-후크, 무니–리블린, 오그던)와 C01 비율이나 오그던 항("1:1.3, 0.0019:5,
  -0.0159:-2"), 그리고 *재료 모형* 트리 줄. 값이 모형을 밝힙니다.
- **하중 계수.** 모든 하중 계수 칸은 배포 예제처럼 태그 배열(`{"values": [...]}`)을 씁니다.
- **프로젝트.** 마찰 기록은 버전 2 세션이며, 이전 릴리스의 Studio는 그 파일을 자기 말로 거부합니다. 모형 문서는
  새 기록이 필요 없어 그 Studio도 읽습니다.

#### 대변형 소성과 하중 경로 곡선

`mechanics.finite_strain_plasticity3d`([그 페이지](mechanics_finite_plasticity3d.md))는 여기서 네 번째 비선형 고체
종류로 실행됩니다. **Add Large-strain plasticity**는 하중 계수 `[1]`로 `physics.solid`에 씁니다.

- **트리와 설정.** *대변형 소성 (3D)*, 그리고 재료(σy와 등방 경화 계수; 이 종류에는 이동 경화가 없어 그 줄을 내놓지
  않음), 지지, 지정 변위, 하중 계수, *요소 차수*(1 또는 2; 없으면 2), *평균 팽창*(없으면 켬), 구성 요소에 구형 공동이
  있으면 *곡면 공동 면*, 차수 1에서는 `W-P1-LOCKING`의 인정. 견인력은 공칭(기준 면적당 Pa)이며 설정이 그렇게 밝힙니다.
- **실행.** 경로는 보관한 메시에서 `simcase.solve_finite_strain_plasticity3d`로 풉니다(기록
  `mechanics-finite-strain-plasticity3d-run-v1`). u, 등가 소성 변형률, det F는 수렴한 하중 계수마다 남고, Cauchy
  응력(von Mises와 성분), 제1 Piola–Kirchhoff 응력, F, Cp⁻¹은 마지막 계수에만 남으며 페이지가 그런 필드의 수를
  밝힙니다. 실행 전에는 설정이 추정 사면체 수와 하중 계수를 보여 주고, 실행의 메시 줄이 절점 수를 줍니다(미지수는
  절점의 3배). 실행 중에는 취소하면 곧바로 취소로 표시되고 풀이는 뒤에서 끝난다고 밝힙니다. 막대 예제는 4 s, 공동
  예제는 스레드 하나로 약 20 s입니다.
- **곡선.** 종류 자체의 표(`force_displacement.csv`의 행)에서 그린 힘–변위 그래프입니다. 가로와 세로는 그 열의
  메뉴입니다. 기본은 값이 0이 아닌 첫 지정 이름과 그런 첫 성분이고(모든 성분이 0인 이름은 지지), 없으면 하중 계수에
  대한 마지막 계수에서 크기가 가장 큰 지지 반력입니다. 점 하나가 수렴한 하중 계수 하나이며, 점을 누르면 그 단계를
  보여 줍니다(단계 메뉴, 표의 표시 줄, 표시선, 3D 보기가 따라감). **Force–displacement (CSV)**는 `simcase.run`이 쓰는
  것과 같은 바이트를 내려받습니다.
- **멈추는 경로.** 실행은 *stopped*(*done*이 아닌 고유 상태)로 끝납니다. 배너가 도달한 하중 계수, 목표, 종류의
  말(`E-PATH-STOPPED`)을 보이고, 실행 줄은 *Run n · Stopped at load factor x of y*로 읽힙니다. 곡선, 표, 내보내기,
  3D 보기는 수렴한 부분이며 내보내기가 그렇게 밝힙니다(`# stopped at load factor …`, `"complete": false`). 프로젝트는
  멈춘 실행을 멈춘 채로 두고, 비교는 그것을 거부합니다(*Compare takes complete runs; run n stopped at load factor
  x.*). 첫 계수 전에 멈추면 아무것도 남지 않으며 보통 오류입니다.
- **P1 경고.** 요소 차수 1에서는 `W-P1-LOCKING`을 실행 페이지와 트리의 *요소 차수* 줄에 보이며, `accept`가 이유를
  주면 그 이유와 함께 인정으로 표시합니다.
- **다른 비선형 종류.** 소성은 단계 행에서 같은 곡선을 그립니다: 하중 계수, 또는 지정 이름의 값 × 계수(지정된 면에서는
  평균 절점 변위와 정확히 같음)에 대한 계수별 지지 반력. 마찰 접촉도 같으며, 이제 그 단계가 이름별 반력을 담습니다.
  대변형은 계수별 반력을 남기지 않아 하중 계수에 대한 변형 에너지 그래프입니다. 마찰 없는 접촉은 풀이 한 번이라
  그래프가 없습니다.

확인(구현 전에 등록; `tests/simcase/test_studio_finite_plasticity3d.py`, 테스트 34개; 페이지 함수는 node에서 실행):
경로의 배열이 `simcase.run`의 것과 비트 단위로 같음(차수 2와 1의 막대, 공동 블록, 멈추는 막대의 수렴한 부분); 기록이
직접 결과로 만든 기록과 같음; 곡선이 표와 같음; 모든 단계의 표면(u, ep, det F)이 이력 행과 1e-6 안에서 같음; 끝에만
남는 필드는 앞 단계에서 거부; 보이는 모든 숫자가 페이지가 반올림하듯 반올림한 엔진 값과 같음; 실행 상태를 읽는 모든
곳이 모든 상태를 앎; CSV가 `simcase.run`의 것과 바이트 단위로 같음; 경고, 낡음 표시, 세션, 두 언어의 말, 페이지의 편집과
거부 여섯 가지; 주입한 결함 열여섯 가지를 모두 잡음. `tools/studio_browser/model3d_finite_plasticity_browser.mjs`는
1440 × 900과 390 × 844에서 곡선, 점 누르기, 끝에만 남는 필드, 멈춤 배너, 경고를 확인합니다.

B1의 마지막 항목인 한국어 페이지 확인은 **등록했으나 미충족**입니다: 3D 모델 페이지는 모든 종류에서 영어 말 표를
보여 주므로(한국어 표는 키 하나하나 같게 두며 L3가 확인함) 확인할 한국어 페이지가 없었습니다.

한 항목은 적힌 대로 등록을 넘어섰습니다: 실행 전에 설정이 추정 사면체 수와 하중 계수를 보여 주고, 메시 추정이 사면체 수만
주므로 미지수는 실행과 함께 나옵니다.

### 전자기와 음향 종류

3D 실행은 `em.driven3d`, `em.induction_heating3d`, `acoustics.pressure3d`, `acoustics.modes3d`도 받습니다. 각각
`thermal.steady3d`처럼 메싱하고(메시 1을 같이 쓰고 다시 씁니다), 남긴 메시에서 공개 `simcase` 함수
`solve_em_driven3d`, `solve_induction_heating3d`, `solve_acoustics3d`로 풉니다. 복소값은 exp(−iωt) 규약을 따릅니다.

- **메뉴.** 구동 도파관은 한 포트에서 구동한 장을, 음압 실행은 한 주파수를, 모드 실행은 한 모드를 답합니다. `mode`가
  항목을 고릅니다(문서 순서로 1부터 N, 없으면 1). 1..N 밖의 번호는 *port: 1 to N*, *frequency: 1 to N*,
  *mode: 1 to N*으로 거부합니다. 유도 가열 실행은 메뉴가 없고 `mode`를 거부합니다.
- **구동 도파관.** 값: 주파수, 요소 차수, 포트, TE10 산란 행렬 S[q, d](포트 d로 단위 전력이 들어갈 때 포트 q로 나오는
  전력파)의 re, im, |S|, 20 log10 |S| dB, 위상(도). 구동 포트마다 손실 전력 비율 1 − Σ_q |S[q, d]|²(S의 열), 가장 큰
  상반성 잔차 |S[q, d] − S[d, q]|. 장은 사면체마다(풀이기의 무게중심 장) |E|(√Σ|E_i|², V/m, 기본)와 E_x, E_y, E_z의
  위상(도)입니다. 크기가 그 포트의 최대 |E|의 10⁻⁶보다 작은 곳의 위상은 값이 없습니다(회색).
  `results.save_fields`가 false인 문서는 S 행렬만 있고 장은 없습니다. 내보내기: 표면·단면 CSV와 함께 `scattering.csv`.
- **유도 가열.** 값: 주파수, 유도 전력, 발생 열량과 밖으로 나가는 열량, 코일마다 R, L, 리액턴스 ωL, 영역마다 유도
  전력, 고정 온도 경계마다 열량, 온도 범위. 장: 절점마다 온도(기본), 사면체마다 |B|(√(|Re B|² + |Im B|²), T),
  손실 밀도(W/m³), 열유속 크기(W/m²).
- **음압.** 값: 주파수마다 최대 |p|, 그 위치, 레벨. 절점마다 장: |p|(Pa, 기본), arg p(도; |p|가 그 주파수의 최댓값의
  10⁻⁶보다 작은 곳은 값 없음), 음압 레벨 SPL = 20 log10(|p| / (√2 · 20 µPa)) dB(|p|는 진폭이므로 레벨은 실효값
  20 µPa 기준; |p| = 0인 절점은 레벨이 없음).
- **음향 모드.** 값: 모드마다 고유 주파수. 장: 모드마다 음압 형상(Pa, simcase의 크기: 절점 |p|의 최댓값이 1 Pa이고
  |p| ≥ 0.1 Pa인 첫 절점이 양수).
- **기록.** `em-driven3d-run-v1`은 구동 포트마다 표면 삼각형별 |E|와 세 위상(`port_fields`)을,
  `em-induction-heating3d-run-v1`은 표면 절점별 온도와 표면 삼각형별 |B|, 손실 밀도, 열유속 크기를,
  `acoustics-pressure3d-run-v1`은 모든 주파수의 표면 절점별 |p|, arg p, SPL(`frequency_fields`)을,
  `acoustics-modes3d-run-v1`은 모든 모드의 표면 절점별 형상(`mode_pressures`)을 남깁니다. 그래서 파일에서 연 실행도
  모든 항목과 장을 그립니다.
- **엔진과 같음.** 경로의 배열은 경로가 남긴 메시에서의 `simcase.solve_<kind>`와 같은 문서의 `simcase.run`과 각
  배열 최댓값의 10⁻¹² 안에서 같고(한 프로세스에서는 비트까지 같음), CLI의 `fields.npz`도 같은 한계 안에서 같습니다.
- **거부.** 엔진 자신의 말, 코드, 경로: 도파관의 투자율이나 이득 재료, 포트이자 흡수 면인 면, 정사각형 포트(메싱 뒤),
  도체를 지나는 코일, 유도 가열의 `element_order`, 0 주파수, 모드 문서의 구동 키, 한도를 넘는 모드 수.

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

#### 화면에서(전자기와 음향 종류)

열 페이지에 **구동 도파관 추가**, **유도 가열 추가**, **음압 추가**, **음향 모드 추가**도 있습니다(화면은 영어
낱말을 보여 줍니다). 각각 모형의 물리 항목을 바꾸고(`physics.guide`, `physics.heat`, `physics.acoustics`,
`physics.modes`), 실행 취소로 되돌리는 알림을 냅니다.

- **트리.** 종류, 주파수나 모드 수, 포트, 흡수 면, 요소 차수, 코일, 자속 벽, 조건(고정 온도, 들어오는 열유속, 대류,
  지정 음압, 바깥 법선 속도, 비음향 임피던스), 재료. 검사가 거부한 행은 표시합니다.
- **설정.** 주파수(값 하나; 음압은 목록을 받고 `{"unit", "values"}`로 씀), 순서 있는 포트, 흡수 면, 요소 차수(1이나
  2), 재료마다 εr(수나 re + im i, Im ≥ 0), 코일의 중심, 반지름, z 범위, 감은 수, 전류, 재료마다 σ, μr, k, 재료마다
  c, ρ, 경계 이름의 조건. 형식 밖의 값은 문서가 바뀌기 전에 이름을 밝힌 말로 거부합니다(Im εr < 0, 안쪽 반지름이
  바깥 반지름 이상, 정수가 아닌 감은 수, 음수 σ, c, ρ, 1–100 밖의 모드 수, 음향 모드의 0이 아닌 음압).
- **실행.** **Port**, **Frequency**, **Mode** 메뉴, 종류의 장을 고르는 **Colour by** 메뉴(위상과 레벨에는 아래 주석),
  값 표(구동 도파관은 S 행렬도). 색 막대는 유한한 값에 걸치고, 값이 없는 항목은 회색으로 그립니다. 탐침은 보이는
  항목에서 답합니다.
- **프로젝트.** 네 기록은 버전 2 세션입니다. 이전 릴리스의 Studio는 이 종류를 실행하지 않으므로 그 파일을 자기 말로
  거부합니다. 비교는 같은 종류의 쌍을 받습니다.
- **낱말.** 네 종류의 화면 낱말은 키가 같은 영어·한국어 표에 있고, 화면은 영어를 보여 줍니다.

### 자기와 압전 종류

3D 실행은 `em.magnetostatics3d`, `em.eddy_current3d`, `piezoelectric.modes3d`, `piezoelectric.harmonic3d`도
받습니다. 각각 `thermal.steady3d`처럼 메싱하고(메시 1을 같이 쓰고 다시 씁니다), 남긴 메시에서 공개 `simcase` 함수
`solve_magnetic3d`(두 자기 형식), `solve_piezoelectric_modes3d`, `solve_piezoelectric_harmonic3d`로 풉니다.
복소값은 exp(−iωt) 규약을 따릅니다. 키와 엔진의 한계는 [3D 정자기와 와전류](em_magnetic3d.md),
[압전 모드](piezoelectric_modes3d.md), [압전 조화 응답](piezoelectric_harmonic3d.md)의 것입니다.

- **메뉴.** 압전 모드 실행은 한 모드(공진의 번호)를, 응답 실행은 한 주파수를 답합니다. `mode`가 항목을 고릅니다(1부터
  N, 없으면 1). 1..N 밖의 번호는 *mode: 1 to N*이나 *frequency: 1 to N*으로 거부합니다. 자기 종류는 메뉴가 없고
  `mode`를 거부합니다.
- **정자기.** 값: 포트마다 전류와 쇄교 자속, 자기 에너지, 공에너지와 뉴턴 반복 수·잔차(비선형 문서), 인덕턴스
  행렬(선형 문서). 사면체마다 장: |B|(T, 기본), B_x, B_y, B_z, |H|(A/m, 재료마다의 법칙), μr(B-H 재료에서는 할선
  |B| / (μ0 |H|)), 원천의 |J|(A/m²).
- **와전류.** 값: 주파수, 임피던스 행렬 Z = R − iωL(re, im, |Z|, 위상), R과 L, 유도 전력, 영역마다 전력. 사면체마다
  장: |B| = √(|Re B|² + |Im B|²)(T, 기본), |J| = √Σ|J_i|²(A/m²), 줄 발열 밀도 ½ Re(J · E*)(W/m³).
- **압전 모드.** 모드마다 값: 공진 f_r(단자 단락), 반공진 f_a(단자 개방), 그 쌍의 k², 짝짓기 상태, MAC, 상대 잔차.
  장: 모드마다 꼭짓점 절점의 질량 정규화 변위 형상(상대값)을 고유 주파수처럼 변형된 표면에 그립니다. 크기(기본)와
  x, y, z 성분입니다.
- **압전 응답.** 주파수마다 값: 최대 |u|, 그리고 구동 전극이 하나이면 어드미턴스 Y = −iωQ/V와 임피던스 1/Y(re, im,
  |·|, 위상(도)). 주파수마다 꼭짓점 절점의 장: |u| = √Σ|u_i|²(m, 기본), |φ|(V), arg φ(도; |φ|가 그 주파수의
  최댓값의 10⁻⁶보다 작은 곳은 값 없음). 응답은 변형하지 않은 표면에 색으로 그립니다.
- **기록.** `em-magnetostatics3d-run-v1`과 `em-eddy-current3d-run-v1`은 모든 장을 표면 삼각형마다,
  `piezoelectric-modes3d-run-v1`은 모든 모드의 형상을 표면 절점마다(`mode_shapes`, 고유 주파수 실행처럼),
  `piezoelectric-harmonic3d-run-v1`은 모든 주파수의 |u|, |φ|, arg φ를 표면 절점마다(`frequency_fields`) 남깁니다.
  그래서 파일에서 연 실행도 모든 항목과 장을 그립니다.
- **엔진과 같음.** 경로의 배열은 경로가 남긴 메시에서의 `simcase.solve_<kind>`, 같은 문서의 `simcase.run`과 SHA-256이
  같고(한 프로세스에서 비트까지 같음), CLI도 같은 배열을 저장합니다.
- **거부.** 엔진 자신의 말, 코드, 경로: 와전류 재료의 `bh_model`, 비선형 재료와 포트 둘, 자속 벽 밖의 단자와 도체를
  지나는 코일(둘 다 메싱 뒤), 밀도 없는 재료, 자유 성분보다 많은 모드 수, 자유로운 물체의 0 Hz, 형식이 받지 않는 키.

검사: `tests/simcase/test_studio_magnetic_piezo3d.py`(같음, 경로를 거친 닫힌 해: 선형 철 막대, 직류 동축 선로, 포화하는
Fröhlich 막대, 표피 깊이 하나인 솔레노이드 속 막대, 두께 모드와 그 어드미턴스; 메뉴, 유도한 장, 거부),
`test_studio_magnetic_piezo3d_fixtures.py`(저장한 메시의 기록 고정물 넷), `studio_model3d_magnetic_piezo.cjs`(화면).

#### 화면에서(자기와 압전 종류)

열 페이지에 **정자기 추가**, **와전류 추가**, **압전 모드 추가**, **압전 응답 추가**도 있습니다(화면은 영어 낱말을
보여 줍니다). 각각 모형의 물리 항목을 바꾸고(`physics.field`나 `physics.piezo`), 실행 취소로 되돌리는 알림을 냅니다.
연 문서는 자기 항목 이름을 그대로 둡니다.

- **트리.** 종류와 그 포트 수나 구동, 주파수나 모드 수, 도체(영역, 단자, 전류), 코일, 자속 벽; 요소 차수, 지지, 접지·
  단자·부유 전극이나 전극마다 전압; 재료. 검사가 거부한 행은 표시합니다.
- **설정.** 자기: 유도 가열과 같은 코일, 도체(영역, 서로 다른 단자 경계 둘, 양의 전류), 자속 벽, 재료마다 μr, B_r(x,
  y, z, T), Fröhlich B-H 곡선(μi > 1, B_s > 0)(표 곡선은 적힌 대로 보이고 유지), 와전류의 σ. 압전: 경계의 지지(고정이나
  롤러), 접지 전극, 단자 전극, 부유 전극, 전극마다 전압(V), 모드 수(1–100), 주파수(목록; 0 Hz 허용), 요소 차수,
  재료마다 ρ; 텐서는 적힌 대로 보이고 유지합니다. 형식 밖의 값은 문서가 바뀌기 전에 이름을 밝힌 말로 거부합니다(서로
  다른 단자 둘이 없는 도체, 양수가 아닌 μr, 음수 σ나 B_s, 와전류의 양수가 아닌 주파수나 응답의 음수 주파수, 두 번
  적거나 두 역할을 맡은 전극, 1–100 밖의 모드 수, 1이나 2가 아닌 요소 차수, 음수 ρ).
- **실행.** 압전 종류의 **Mode**나 **Frequency** 메뉴, 종류의 장을 고르는 **Colour by** 메뉴(상대 형상과 위상에는
  아래 주석), 값 표. 탐침은 보이는 항목에서 답합니다.
- **프로젝트.** 네 기록은 버전 2 세션입니다. 이전 릴리스의 Studio는 이 종류를 실행하지 않으므로 그 파일을 자기 말로
  거부합니다. 비교는 같은 종류의 쌍을 받습니다.
- **낱말.** 이 종류의 화면 낱말은 전자기와 음향 종류의 영어·한국어 표(같은 키)에 들어 있고, 화면은 영어를 보여 줍니다.

### 좁은 관로와 위상 최적화

3D 실행은 `mechanics.topology3d`도 받고, `acoustics.pressure3d` 문서는 `narrow_ducts`를 줄 수 있습니다. 둘 다
`thermal.steady3d`처럼 메싱하고(메시 1을 같이 쓰고 다시 씁니다), 남긴 메시에서 공개 `simcase` 함수
`solve_acoustics3d`, `solve_topology3d`로 풉니다. 키와 엔진의 한계는
[3D 음압과 음향 모드](acoustics3d.md#좁은-관과-틈), [3D 위상 최적화](mechanics_topology3d.md)의 것입니다.

- **좁은 관로.** `narrow_ducts`에 적은 영역은 주변 온도에서 좁은 관(`circle`, `radius`)이나 슬릿(`slit`, `gap`) 속의
  기체이고, 그 재료는 η, κ, c_p도 줍니다. 값에 영역마다 단면, 그 크기, 주파수마다 유효 밀도 ρ_eff와 유효 체적
  탄성률 K_eff(re, im, |·|, 위상(도))가 더해집니다. `narrow_ducts`가 없는 문서는 이전과 같은 기록을 키 없이
  저장합니다.
- **위상 최적화.** 값: 처음과 마지막 순응도, 갱신마다 순응도와 부피 분율, 마지막 부피 분율, 마지막 상대 갱신량, 갱신
  수와 멈춘 까닭(`converged`나 `iteration_limit`), 최대 |u|. 장: 사면체마다 필터한 밀도 ρ(기본)와 설계 밀도("1"),
  꼭짓점 절점마다 |u|(m). ρ 아래 주석은 0이 빈 곳, 1이 고체이며 수렴은 순응도로도 판단하라고 말합니다. 이 종류는
  메뉴가 없고 `mode`를 거부합니다.
- **기록.** `mechanics-topology3d-run-v1`은 세 장을 남깁니다(사면체 장은 표면 삼각형마다, |u|는 표면 절점마다).
  그래서 파일에서 연 실행도 모든 장을 그립니다.
- **엔진과 같음.** 경로의 배열은 경로가 남긴 메시에서의 `simcase.solve_<kind>`, 같은 문서의 `simcase.run`과 SHA-256이
  같습니다(한 프로세스에서 비트까지 같음).
- **거부.** 엔진 자신의 말, 코드, 경로: 모르는 좁은 영역, 다른 단면의 크기 키, 빠진 기체 물성, 롤러 지지, 둘째 재료,
  하중 없는 문서.

`em.transient_eddy2d`는 명령줄과 API에서만 쓰는 문서 종류이고, Studio는 실행하지 않습니다.

검사: `tests/simcase/test_studio_round12_engines.py`(같음, 좁은 관로 없는 기록, numpy와 비교한 표면 장, 메뉴 거부와
탐침), `test_studio_round12_engines_fixtures.py`(저장한 메시의 기록 고정물 둘), `studio_model3d_round12.cjs`(화면).

#### 화면에서(좁은 관로와 위상 최적화)

열 페이지에 **위상 최적화 추가**도 있습니다(화면은 영어 낱말을 보여 줍니다). 모형의 물리 항목을 바꾸고, 실행 취소로
되돌리는 알림을 냅니다. 음압 항목에는 **좁은 관로 추가** 양식이 있습니다.

- **트리.** 음압 아래 좁은 관로(영역, 단면, 크기, 온도)와, 하나라도 있으면 재료 주석 c, ρ, η, κ, c_p. 위상 최적화
  아래: 지지, 표면력, 체적력 밀도, 부피 분율, 필터 반지름, 최적화기 설정. 검사가 거부한 행은 표시합니다.
- **설정.** 좁은 관로: 영역, 슬릿이나 원, 간격이나 반지름, 주변 온도; 재료마다 η, κ, c_p. 위상 최적화: 고정 지지(롤러는
  말로 거부), 경계마다 표면력(x, y, z, Pa), 체적력 밀도, 부피 분율, 필터 반지름, p, 최소 강성비, 이동 한계, 상대 허용차,
  반복 한계; E와 ν는 보여 줍니다. 형식 밖의 값은 문서가 바뀌기 전에 이름을 밝힌 말로 거부합니다((0, 1) 밖의 부피
  분율, 양수가 아닌 필터 반지름, 1보다 작은 p, 0–1000 밖의 반복 한계, 양수가 아닌 크기나 온도).
- **실행.** 종류의 장을 고르는 **Colour by** 메뉴와 값 표. 탐침은 그 점에서 답합니다.
- **프로젝트.** 기록은 버전 2 세션입니다. 이전 릴리스의 Studio는 이 종류를 실행하지 않으므로 그 파일을 자기 말로
  거부합니다. 비교는 같은 종류의 쌍을 받습니다.
- **낱말.** 이 종류의 화면 낱말은 영어·한국어 표(같은 키)에 들어 있고, 화면은 영어를 보여 줍니다.

### 공액 열전달

3D 실행은 `thermal.conjugate3d`([공액 열전달](conjugate_heat.md))도 받습니다. `thermal.steady3d`처럼 메시를 만들고(메시 1을
함께 쓰고 다시 씁니다) 보관한 메시에서 `simcase.solve_conjugate_heat3d`로 풉니다. 실행 전에
`simcase.check_conjugate_heat3d`가 그 메시에서 경계 이름, 유동의 모서리와 크기 한계, 온도 미지수를 검사합니다.

- **페이지는 보여 주고 실행하며, 키는 고치지 않습니다.** 트리는 유동 모형, 지정 속도와 표면력 하나하나, 열 조건,
  열원, 안정화와 함께 요소 차수, 재료를 보여 줍니다(지정 속도나 고정 온도가 없는 문서는 표시합니다). 행을 고르면
  파일에 쓰인 값과 키를 파일에 쓰라는 안내를 보여 주며, 이 페이지는 공액 열전달 항목을 추가하지 않습니다. 물리는
  지울 수 있습니다(실행 취소로 되돌립니다).
- **값.** 영역마다 최고와 평균 온도, 유출 경계마다 혼합 평균 온도, 고체마다 유체로 주는 열, 압력 강하, 상대 에너지
  수지, 최대 셀 페클레 수, 경고.
- **장.** 꼭짓점 노드마다 온도(K, 기본)와 유속 |u|(m/s, 고체에서 0). 이 종류는 메뉴가 없어 `mode`를 거부하고,
  탐침은 두 장을 답합니다.
- **기록.** `thermal-conjugate3d-run-v1`은 열 기록처럼 표면 노드마다 온도를, 그리고 표면 노드마다 유속을 지니므로
  파일에서 연 실행도 두 장을 그립니다. 비교는 이 종류의 쌍을 받습니다(영역마다 최고 온도와 압력 강하).
- **엔진과의 동일성.** 경로의 배열은 경로가 보관한 메시에서의 `simcase.solve_conjugate_heat3d`, 같은 문서의
  `simcase.run`과 SHA-256이 같습니다.

`thermal.conjugate2d`는 2D 물리 화면에서 실행합니다([작업 공간](workspace.md)).

검사: `tests/simcase/test_studio_conjugate3d.py`(동일성과 기록, numpy와 비교한 표면 장, 메뉴 거부와 탐침)와 화면의
종류·세션 테스트(`studio_model3d_session_kinds.cjs`와 다른 model3d 세션 테스트).

### 정상 유동(스토크스와 나비에–스토크스)

3D 실행은 `flow.stokes3d`와 `flow.navier_stokes3d`도 받습니다. 둘 다 `thermal.steady3d`처럼 메싱하고(메시 1을 같이
쓰고 다시 씁니다), 남긴 메시에서 `simcase.solve_flow3d`로 푸는 일은 **Cancel**로 끝낼 수 있는 자식 프로세스에서
합니다. 키와 엔진의 한계는 [3D 정상 유동](flow3d.md)의 것입니다.

- **한도.** 메싱 뒤 `simcase.check_flow3d`가 모서리 분할 뒤의 사면체 수와 galerkin의 미지수를 셉니다. Studio는
  사면체 **10,000개**까지 풉니다. 더 큰 메시는 풀기 전에 거부하고(`mesh.element_size`에서 `E-MESH-COUNT`), 그 수와
  들어맞는 요소 크기(후보를 8개까지 실행처럼 메싱하고 세어 한도 안에 든 첫 값. 찾지 못했거나 형상의 구성 요소가 여럿이면
  값을 대지 않습니다)를 말하며, Python API(`simcase.run`, `simcase.solve_flow3d`)와 명령줄에는 이런 한도가 없어
  문서를 그대로 엔진 자신의 한도(미지수 300,000개)까지 풀 수 있다고 덧붙입니다. 한도와 추정 계수는 풀이기마다 한
  표에 있습니다(`flow3d_runs.LIMITS`; 지금은 galerkin의 희소 LU만). `solver`가 `"gmres"`나 `"minres-amg"`인 문서는 메싱
  전에 `physics.<e>.solver`에서 거부하며, 그 문서는 Python이나 명령줄로 풉니다.
- **추정.** 한도 안에서는 풀기 전에 한 컴퓨터에서 잰 실행에 맞춘 추정을 그렇게 밝혀 보여 줍니다: 메모리는 최대 115 MB
  + 사면체마다 0.19 MB(스토크스) 또는 0.21 MB(나비에–스토크스)(꽉 찬 블록 기준), 시간은 가는 관에서 꽉 찬 블록까지의
  범위 a × (사면체 / 1000)^b(스토크스 a 0.061–0.31, b = 2.6; 나비에–스토크스 a 0.16–0.49, b = 3.15, 뉴턴 반복이
  많으면 더 걸린다고 적음). 따로 잰 값: 사면체 9,216개의 꽉 찬 블록은 78–98 s와 1.8 GB(스토크스), 446–530 s와 2.0 GB
  (나비에–스토크스, 뉴턴 5회); 함께 주는 관은 11.2 s(4,608개, 스토크스), 49.3 s(6,144개, 나비에–스토크스). 한도
  가까이의 나비에–스토크스는 "about 3–9 min"으로 읽힙니다. 범위는 풀이만 다루며 메싱 시간은 따로 더해집니다(함께 주는
  스토크스 관은 경로로 17.3 s가 걸렸고 범위는 3–17 s).
- **긴 풀이는 한 번 묻습니다.** 추정의 느린 끝이 2분을 넘으면 Run은 메싱하고 메시를 남긴 채 추정과 함께 멈춥니다
  ("Waiting for you to confirm the solve"). **Solve**는 남긴 메시에서 풀고, **Not now**는 두고 갑니다. 그사이 편집하면
  Run을 새로 해야 합니다. 함께 주는 나비에–스토크스 관도 묻습니다(약 49초–2분). 푸는 동안 진행 줄은 지난 시간과 추정을
  보여 줍니다. galerkin은 풀이가 끝날 때까지 뉴턴 반복을 알리지 않으므로 반복 수와 잔차는 결과와 함께 옵니다.
  **Cancel**은 풀이 프로세스를 끝내고 그 메모리도 풀어 줍니다.
- **값.** 경계 이름마다 바깥 방향 유량과 그 경계를 지나 유체가 받는 힘, 곧 그 삼각형들 위 σn의 적분(σ = −pI +
  μ(∇u + ∇uᵀ), n은 유체 밖 방향, 삼각형마다 그 사면체의 P2 속도와 P1 압력으로 6점 규칙). 힘은 주어진 메시에서
  근사입니다. 스토크스는 힘의 균형(힘들과 체적력의 합)을 가장 큰 힘에 견준 크기와 함께 보여 주고, 나비에–스토크스는
  경계를 지나는 운동량 유속을 더해야 하므로 균형을 계산하지 않습니다. 질량 수지(유량의 합을 가장 큰 유입에 견줌),
  압력 범위와 기준, 점성 소산, 나눈 모서리 사면체 수, 나비에–스토크스면 뉴턴 반복 수와 마지막 잔차도 줍니다.
- **장.** 절점마다 |u|(기본), u_x, u_y, u_z(m/s)와 p(Pa). 기록은 다섯 장을 표면 절점마다 남깁니다
  (`flow-stokes3d-run-v1`, `flow-navier-stokes3d-run-v1`). 탐침은 그 점의 P2 속도와 P1 압력을 줍니다.
- **단면.** x, y, z = 상수 단면이 모든 사면체를 자릅니다. 그 위의 속도 장은 점마다 그 사면체의 P2 장입니다(두 사면체가
  나누는 면 위의 점은 낮은 번호를 따릅니다. 장은 거기서 연속입니다). 압력은 정확한 P1 단면입니다. 화살표는 면 안의
  속도를 규칙 격자(단면의 긴 쪽에 24개)에 그리며, 밑점은 잘린 삼각형 안에 있고(두 삼각형이 나누는 모서리 위면 낮은
  사면체 번호), 가장 긴 것이 격자 간격의 0.9가 되게 늘입니다. 범례에 그 수와 면 안 최대 속력을 적습니다. 메시
  절점 층을 지나는 평면은 그 안에 놓인 면을 한 번씩만 씁니다.
- **엔진과 같음.** 자식 풀이의 모든 결과 배열은 경로가 남긴 메시에서의 `simcase.solve_flow3d`, 같은 문서의
  `simcase.run`과 SHA-256이 같습니다.

검사: `tests/simcase/test_studio_flow3d.py`(같음, 경로를 거친 3D 쿠에트, galerkin 자신의 P2 기저와 비교한 단면,
화살표 밑점, 절점 층 위의 평면, 한도, 취소, 추정과 비교한 최대 메모리, 시간, 기록 고정물), `studio_model3d_flow3d.cjs`(화면),
`tools/studio_browser/model3d_flow3d_browser.mjs`(로컬 브라우저 검사).

개발 컴퓨터(Linux x86_64, OpenBLAS 스레드 1개)에서 잰 값: 함께 주는 스토크스 관(사면체 4,608개)은 경로로 15.9 s와
617 MB, 나비에–스토크스 관(6,144개)은 64.1 s와 905 MB; 꽉 찬 블록(9,216개)은 94.6 s와 1,824 MB(스토크스), 575 s와
2,028 MB(나비에–스토크스).

경계 힘은 응력의 직접 적분이라 응력의 이산화 오차(그리고 유입구가 미끄럼 없는 벽과 만나는 곳의 특이한 전단)를
지닙니다. 등록했으나 미달(2026-12-22): 함께 주는 스토크스 관의 힘의 균형이 가장 큰 힘의 1e-8 이내(0.25 mm에서 잰
값 1.5e-3). 3D 쿠에트 유동에서는 힘이 닫힌 식과 2.3e-15 이내로 같고 3.1e-15까지 균형을 이룹니다.

#### 화면에서(정상 유동)

열 페이지에 **Add Stokes flow**와 **Add Navier–Stokes flow**도 있습니다(화면은 영어 낱말을 보여 줍니다). 모형의
물리 항목을 바꾸고, 실행 취소로 되돌리는 알림을 냅니다.

- **트리.** 문서 순서대로 속도(첫째는 뒤의 것과 나누는 모서리에서 자기가 우선이라고 적습니다), 표면력, 체적력 밀도,
  유체 값(η, 나비에–스토크스면 ρ). 속도가 없으면 종류 행이 그렇게 말하고 표시되며, 검사가 거부한 행도 표시합니다.
- **설정.** 유형(바꿔도 조건은 남습니다), 경계마다 속도(x, y, z; m/s 또는 mm/s; 벽은 0, 0, 0)나 표면력(x, y, z; Pa, kPa,
  MPa), 체적력 밀도(N/m³ 또는 kN/m³), 점성 계수(Pa s), 나비에–스토크스면 밀도. 한 경계는 속도나 표면력 가운데 하나만
  받습니다. 형식 밖의 값은 문서가 바뀌기 전에 이름을 밝힌 말로 거부합니다.
- **실행.** 푸는 동안 진행 줄이 지난 시간과 추정을 보여 주며, 긴 풀이는 먼저 한 번 묻습니다. 다섯 장을 고르는 **Colour by** 메뉴, 값 표, 화살표가 있는 단면;
  탐침은 그 점에서 답합니다.
- **프로젝트.** 기록은 버전 2 세션입니다. 이전 릴리스의 Studio는 그 파일을 자기 말로 거부합니다. 비교는 같은 종류의
  쌍을 받습니다(유량, 소산, 최대 압력).
- **낱말.** 화면 낱말은 영어·한국어 표(같은 키)에 들어 있고, 화면은 영어를 보여 줍니다.

### 움직이는 도체

3D 실행은 `em.moving_conductor3d`([움직이는 도체](em_moving_conductor3d.md))도 받습니다.
`simcase.build_moving_conductor3d_mesh`(`thermal.steady3d` 메시: 메시 1을 함께 쓰고 다시 씀)로 메시하고, 남겨 둔
메시에서 `simcase.solve_moving_conductor3d`로 풉니다. 풀이는 취소로 끝나는 별도 프로세스에서 돕니다.

- **페이지는 보여 주고 실행할 뿐, 키를 고치지 않습니다.** 트리는 운동 항목마다 영역과 속도(또는 각속도와 축), 코일
  또는 거는 자속 밀도, 자속 벽을 나열합니다. 행을 고르면 파일에 적힌 값과, 키는 파일에 쓰라는 안내가 나옵니다.
  페이지는 움직이는 도체 항목을 더하지 않습니다. 물리를 지울 수 있고, 실행 취소로 되돌립니다.
- **특징을 고쳐도 몸은 그대로.** 운동 항목은 몸을 영역 이름으로 가리킵니다: 특징, 층, 또는 layers 특징의 재료
  영역입니다. 그 특징이나 층의 이름을 바꾸면 운동의 region도 함께 바뀝니다. 그것을 지우거나 비우거나
  `electrical_conductivity`가 0보다 크지 않은 재료를 주면 문서가 바뀌기 전에 거부하고, 운동 항목과 재료와 물성을
  이름으로 밝힙니다(페이지는 운동 키를 고치지 않으므로 먼저 파일에서 region을 바꿉니다). 검사:
  `studio_model3d_moving_edits.cjs`.
- **상한과 추정.** 풀기 전에 남겨 둔 메시의 변을 셉니다. Studio는 변 170,000개까지 풉니다. 서버 메모리 안에서 잰
  가장 큰 메시입니다(변 171,022개에 5.75 GiB, 스레드 하나). 더 큰 메시는 `mesh.element_size`에서 `E-MESH-COUNT`로
  거부되고, 문장에 개수가 나옵니다. `simcase.run`과 명령줄에는 이 상한이 없습니다. 상한 아래에서는 한 컴퓨터의
  실행 다섯 개에 맞춘 시간·메모리 추정을 그렇다고 밝혀 보여 주고, 느린 쪽이 2분을 넘으면 한 번 묻습니다.
- **값.** 움직이는 몸마다 로런츠 힘과 그 주석(J × B, μr ≠ 1이면 전체 힘이 아님), 토크, 손실, 그 숫자의 범위
  (메시한 몸); 도체 손실; 엔진의 운동 수치(정식화, 최대 요소 페클레 수, 표피층 셀, 자속 벽 출구, 벽의 상); 원천,
  자속 벽, 영역, 변 수. 경고마다 코드, 엔진 문장, 영어·한국어 문장, 인정 여부(문서의 `accept`가 준 이유)가 나오고,
  화면은 코드와 상관없이 값 표의 한 행으로 보여 주며, 문서가 받아들인 경고에는 "(인정함: <이유>)"를 붙입니다.
- **장.** 사면체마다 |B|(T, 기본), |J|(A/m²), 줄 발열 밀도(W/m³), 도체 속력 |v|(m/s, 정지 시 0), 자기 페클레 수(1).
  메뉴는 없고, 탐침은 다섯 값과 로런츠 힘 밀도 J × B(N/m³, 그 점에서 도체가 받는 부피당 힘이며 몸 전체로 적분하면 그 몸의
  로런츠 힘)를 답합니다. 탐침 줄은 |B|, |J|, J × B와 |J × B|, 줄 열 밀도, |v|, Péclet 수를 적습니다. Péclet 수의 색 막대는
  양 끝에 "(dimensionless)"를 적습니다.
- **기록.** `em-moving-conductor3d-run-v1`은 다섯 장을 표면 삼각형마다 범위와 함께 담습니다. 비교는 이 종류의 두
  실행을 받습니다(도체 손실과 몸마다의 손실).
- **엔진과 같음.** 경로의 배열은 경로가 남긴 메시에서 `simcase.solve_moving_conductor3d`를 푼 것, 같은 문서의
  `simcase.run`과 SHA-256이 같습니다.
- **거부.** 종류의 거부가 그 문장·코드·경로 그대로 페이지에 옵니다. 모르는 키, 코일과 거는 자기장을 같이 준 것,
  재료가 없는 영역은 메시 전에 곧바로; 몸의 면을 가로지르는 병진, 미끄럼 접촉, `accept_peclet` 없이 1을 넘는
  페클레 수는 풀이에서.

검사: `tests/simcase/test_studio_moving_conductor3d.py`(같음, 값, 장, 기록, 상한, 취소, 거부, 경고),
`tests/simcase/test_studio_moving_conductor3d_fixtures.py`(저장한 메시에서 구와 판 기록),
`tests/simcase/studio_model3d_moving_conductor.cjs`(세션, 그린 장, 값 행, 문장, 설정기 없음).

### 양해법 동역학

3D 실행은 `mechanics.explicit_dynamics3d`도 받습니다. `thermal.steady3d`처럼 메싱하고(메시 1을 같이 쓰고 다시
씁니다), 남긴 메시에서 `simcase.solve_explicit_dynamics3d`로 푸는 일은 **Cancel**로 끝낼 수
있는 자식 프로세스에서 합니다. 키, 엔진의 검사와 한계는 [3D 양해법 동역학](mechanics_explicit3d.md)의 것입니다.

- **실행 전 비용.** 비용은 이 종류 자신의 추정 `explicit_dynamics3d_cost`입니다: 안정 시간 간격, 시간 간격(엔진의
  접촉 간격 상한이 정했는지도), 예상
  단계 수와 요소-단계 수, 이 종류가 밝힌 속도로 계산한 시간. 서버가 구성 요소의 메시를 남겨 두었으면 검사의 실행
  부분이 비용을 주고, 스터디 페이지가 Run 전에 보여 줍니다. 그렇지 않으면 Run이 메시 단계 뒤, 풀이 자식이 시작하기
  전에 줍니다. 이 종류의 거부가 먼저 나오며 그 말 그대로입니다(추정보다 큰 고정 시간 간격,
  `maximum_element_steps`, 저장할 출력, 표면 안에서 시작하는 접촉 절점). 그다음이 Studio의 한도입니다: Studio는
  **요소-단계 200,000,000**까지 실행합니다(Studio의 선택이며, 이 종류의 속도로 약 5분). 더 큰 실행은 풀이 자식이
  하나도 시작하기 전에 거부하고(`study.time`에서 `E-EXPLICIT-COST`), 그 수, 들어맞을 끝 시각과 요소 크기, 그리고
  문서를 그대로 Python(`simcase.run`)이나 명령줄로 자신의 `maximum_element_steps`까지 실행할 수 있다는 말을 함께
  냅니다.
- **출력 시각.** 모든 응답은 출력 시각 하나에 대한 것입니다: `time`은 그 번호로 0부터 S − 1까지이고, 없으면
  마지막입니다. 다른 값은 "time: the index of an output time, 0 to S − 1"로 거부합니다. 두 단계 사이에 놓여(시간에
  선형으로) 보간한 출력은 표면, 단면, 탐침과 CSV 머리말에서 그렇다고 밝힙니다(`interpolated`).
- **장.** |u|(기본), u_x, u_y, u_z(m), |v|, v_x, v_y, v_z(m/s), 접촉이 있으면 절점별 접촉력 크기(N). 표면은 다른
  배율을 고르지 않으면 배율 1로 변형해 그리고, 1이 아닌 배율은 그림에 밝힙니다. 이 종류에는 응력장이 없으며
  페이지가 그렇게 말합니다.
- **이력.** 모든 출력 시각에 대해, 이 종류의 `history.csv`에서: 에너지(K, W, W_ext, D, E_c, D_f, W_s), 척도와
  비율을 곁들인 에너지 수지 오차, 접촉이 있으면 전체 접촉력과 최소 간극. 접촉력 그래프에는 비정렬 면에서 샘플링한
  힘이 벌칙 진동수로 떨린다는 말을 붙입니다. 값 표는 실행 동안 물체 선운동량의 변화, 곧 물체에 작용한 모든 힘의
  충격량을 줍니다. 지지, 정해진 운동, 하중, 감쇠가 없을 때만 그것이 접촉의 충격량이며, 문서에 그런 항목이 있으면
  값 표가 그것을 밝힙니다.
- **실행 최댓값.** 최대 |u|와 |v|, 에너지 검사, 접촉 최댓값은 모든 출력 시각을 담은 이 종류의 요약과 이력에서
  가져오며, 기록이 남긴 순간에서 가져오지 않습니다.
- **기록.** `mechanics-explicit-dynamics3d-run-v1`은 `time`(`{values, unit}`, 모든 출력 시각)과 `steps`를 줍니다.
  `steps`는 남긴 순간마다 하나로, 번호, 시각, 보간 여부, 표면 절점별 u, 접촉이 있으면 표면 절점별 접촉력 크기를
  담습니다. 최상위는 마지막 출력 시각입니다. 기록은 순간을 101개까지, 그 인코딩한 배열을 16 MiB까지 남깁니다(u는
  표면 절점·순간마다 12바이트, 접촉력까지 16바이트, base64로 16과 21.3바이트). 넘치면 첫째와 마지막을 넣어 번호로
  고르게 덜 남기고, 페이지가 "M of S times kept"라고 말합니다. 다른 순간은 서버가 쥔 실행에서 가져옵니다.
- **내보내기.** `history.csv`(이 종류의 바이트 그대로), 출력 시각 하나의 `cut.csv`와 `surface.csv`, `probe.csv`(모든
  출력 시각에서 그 점의 u와 v), `run.json`.
- **경고.** `W-EXPLICIT-ENERGY-BALANCE`는 스터디 행에, `W-PENETRATION`은 접촉 행에 보여 주며, 이 종류가 낼 때만
  나오고 `accept`가 이유를 주면 확인 표시를 곁들입니다. 접촉 실행에서는 에너지 경고에 이 종류의 문장(`contact_step_limit`를
  0.35나 0.25로 낮추라)을 붙입니다. 접촉 경고 `W-CONTACT-SPHERE-SIZE`, `W-CONTACT-RESOLUTION`, `W-CONTACT-STEP`은
  실행 페이지와 그 경로가 가리키는 행(접촉의 행, `contact_penalty_factor`면 걸음 행)에 보입니다. 면 변 중앙값의 두 배보다
  작은 구는 `W-CONTACT-SPHERE-SIZE`만, 그와 가장 긴 변의 두 배 사이인 구는 `W-CONTACT-RESOLUTION`만 보입니다. 이 경고들이 없다고
  정확한 것은 아니며 에너지 수지, 침투, 접촉의 공간·시간 분해만 확인한다는 줄이 함께 나옵니다.
- **인공 점성.** 걸음 행에 `C_l, C_q`를 적는 칸이 하나 있습니다(비우면 꺼짐). 주면 에너지 그래프에 점성이 한 일 D_q를
  더합니다. 가장 큰 속도에 계단 앞면의 떨림이 들어 있으면 값 표가 그렇게 말합니다
  ([계단의 앞면은 떨립니다](mechanics_explicit3d.md#계단의-앞면은-떨립니다)).
- **J2 소성.** `model: {"type": "j2_plasticity"}`인 문서는 이 종류가 실행하는 대로 실행합니다. 재료 행은 모델과 그
  경화를 밝히고, `W-EXPLICIT-PLASTIC-SHOCK`은 실행 페이지와 그 경로가 가리키는 행(초기 속도, 지정 운동, 지지, 표면력)에
  보입니다. 에너지 그래프에 소성 일 D_p를 더하므로 그린 에너지가 충돌 에너지를 지닙니다. 값에는 가장 큰 등가 소성
  변형률과 그 시각, 사면체, 영역, 소성 일과 그 에너지 척도 대비 비, 압력 범위가 나옵니다. 표면에는 변위와 속도만
  보이며, 소성 변형률과 압력 장은 CLI의 `fields.npz`에 있습니다.
- **멈춘 실행.** `E-SOLVE-STOPPED`(뒤집힌 요소)는 아무것도 남기지 않는 오류이며, 띠에 도달한 시각과 요소를 담은
  이 종류의 말을 보여 줍니다. 모델을 고친 뒤에는 그 띠를 모델의 것으로 보이지 않고, 이전 판이 멈췄다고 말합니다.
- **서버가 쥐는 실행.** 끝난 실행은 서버가 쥐는 단계 실행 512 MiB에 들어가며, 가장 오래된 것부터 놓습니다.
- **엔진과의 동일성.** 풀이 자식의 배열(시각, 보간 여부, u, v, 접촉력)은 `simcase.run`의 것과 비트까지 같고, CLI의
  `fields.npz`와는 그 척도의 1e-9 안에서 같습니다.

검사: `tests/simcase/test_studio_explicit_dynamics3d.py`(배포 예제 둘과 μ = 0.3의 움직이는 평면·구·속도 표 문서의
동일성, 자식 전에 하는 비용과 한도, 시간 축과 64 KiB 상한 경우, 한 시각의 응답, 경고, Cancel, 멈춘 실행, 쥐는
실행의 상한, 거부, 기록 고정본), `studio_model3d_explicit.cjs`(화면), `tools/studio_browser/model3d_explicit_browser.mjs`
(로컬 브라우저 검사).

개발 컴퓨터(Linux x86_64, OpenBLAS 스레드 하나)에서 잰 값: 배포한 막대(사면체 1,944개, 접촉 간격 상한 아래 2,280단계, 출력 121개)는 경로를
거쳐 메시 단계를 포함해 5.2 s, 6.25 mm로 0.11 ms까지 출력 151개로 푼 막대(사면체 111,696개, 요소-단계 184,298,400,
한도 바로 아래)는 브라우저에서 Run부터 그려진 결과까지 124 s로, 이 종류의 대략 4.3분보다 짧았고, 그 기록은 시각
151개 가운데 88개를 남겼습니다.

기록의 16 MiB 상한에서 슬라이더 다시 그리기 100 ms 이내를 등록했고, 첫 판은 이를 넘었습니다. 그 막대를
1440 × 900에서 20번 옮긴 중앙값이 143 ms(128–328 ms, 한 번은 13 ms)였습니다. 프로파일로 한 번 옮길 때의 시간을 나누면
표면 색칠이 약 56 ms, 남긴 순간의 해독이 23 ms, 나머지가 9 ms였습니다. 이제 표면은 삼각형 꼭짓점마다가 아니라 위치마다
색을 한 번 매기며, 그린 픽셀은 같습니다. 20번 옮긴 중앙값은 이제 94 ms(80–133 ms, 한 번은 11 ms)로 기준 안이지만
여유는 작습니다. 상한은 바꾸지 않습니다.

#### 화면에서(양해법 동역학)

열 페이지에는 **양해법 동역학 추가**도 있습니다. 모델의 물리 항목을 바꾸고(실행 취소가 알림에 답합니다) 영역마다
초기 속도 0을 쓰며 접촉은 쓰지 않습니다. 문서에 시간 스터디가 없으면 1 ms에 걸친 출력 시각 21개의 스터디를 씁니다.
속도, 운동, 하중, 움직이는 접촉면 가운데 하나를 줄 때까지 트리는 이 종류의 행에 "움직이는 것이 없음"을 표시합니다.

- **트리.** 재료(E, ν ≤ 0.45, ρ)와 모델, 지지, 구동을 곁들인 지정 변위와 속도, 영역별 초기값, 계수 구동을 곁들인
  표면력과 체적력, 감쇠, 접촉 항목(평면이나 구, μ, 움직이는 면), κ와 시간 간격·안전 계수·접촉 간격 상한 β·`maximum_element_steps`,
  출력 시각을 곁들인 스터디. 검사가 거부한 행은 표시합니다.
- **구동.** 글로 씁니다: `2 mm`(상수), `sine 1 mm, 100 Hz, 0.5 rad`(진폭, 진동수, 위상), `table 0 s = 0 m/s; 5 ms =
  -1 m/s`(시각 = 값 쌍, 단위는 하나씩). 계수 구동에는 단위가 없습니다.
- **실행 페이지.** 슬라이더는 모든 출력 시각을 마지막부터 지나며, 그 말(시각, 순서, 보간 여부)을 `aria-valuetext`에
  둡니다. **Colour by** 메뉴, 변형 배율, 경고, 값 표, 이력 그래프가 있고, 탐침은 보이는 시각이나 모든 출력 시각에서
  답합니다.
- **프로젝트.** 기록은 버전 2 세션입니다. 이전 릴리스의 Studio는 그런 파일을 자신의 말로 거부합니다. 비교는 이
  종류의 실행 둘을 받습니다(최대 |u|와 |v|, 끝의 운동 에너지, 에너지 비율, 단계 수, 충격량).
- **말.** 화면의 말은 영어와 한국어 표에 함께 있고(같은 키), 화면은 영어를 보여 줍니다.

### 수분, 팽윤, 직교이방성 재료

3D 실행은 `moisture.transient3d`와 `mechanics.hygrothermal3d`([수분과 팽윤 응력](moisture3d.md)), 그리고
[직교이방성 재료](mechanics_thermoelastic3d.md#직교이방성-재료)가 있는 `mechanics.elasticity3d`와
`mechanics.thermoelastic3d` 문서도 받습니다. **File › Open**으로 열거나
화면에서 만듭니다.

- **입력.** Heat transfer 화면의 **Add Moisture diffusion**과 **Add Swelling stress**는 모델의 물리를 그 형식으로 바꿉니다.
  초기 습도 0 %만 넣고, 빠진 것은 트리에 표시합니다. 초기 습도, 이름을 준 면마다 유지하는 습도(그 면에서 흡습인지 건조인지
  알립니다), 재료마다 D(값 하나, 또는 `8e-12, 8e-12, 1e-12 m^2/s`처럼 재료 축을
  따른 값 셋)와 C_sat 또는 *수분을 흡수하지 않음*, 저장 시각(범위나 목록, 일은 시간으로 저장), 풀이의 가장 긴
  시간 간격을 고칩니다. 가장 긴 간격이 없으면 리더의 권고(`W-STEP-UNBOUNDED`)가 시각 옆에 보입니다. 팽윤 응력에는 지지,
  팽윤이 없는 습도, 온도와 무응력 온도의 짝, 요소 차수, 재료마다 β·E·ν·α가 더 있습니다. 두 형식을 서로 바꿔도 습도 조건은
  남습니다. 편집 하나는 Undo 한 단계이고 자기 키만 바꿉니다.
- **재료 축을 따른 값.** Structure, Solid mechanics, 팽윤 응력의 재료 화면에는 재료마다 *orthotropic* 전환이 있습니다. 켜면
  재료가 그대로이도록 E1·E2·E3, ν12·ν13·ν23, G12·G13·G23, α1·α2·α3을 채웁니다(같은 값 셋과 G = E / (2 (1 + ν))). 그 뒤
  `140, 10, 10 GPa`처럼 값 셋으로 고칩니다. 끄면 기록을 지우고 E와 ν를 비워 둡니다. 화면이 셋 가운데 하나를 고르지
  않습니다. 정상 열, 시간에 따른 열, Solid mechanics의 열전도율 k와 D는 값 하나 또는 셋을 받습니다.
- **재료 축.** 이런 값이 있는 재료 아래에 그 영역들이 나옵니다. z축 둘레로 돌릴 각도(도)를 주거나, 축 1과 축 2를
  `x, y, z`로 줍니다. 고치고 지울 수 있습니다. 90°의 배수는 정확한 방향으로 씁니다. 한 항목이 그 영역의 강성, 팽창,
  열전도율, 확산을 함께 돌립니다. 없는 것: 축을 3D 화면에 그리기, 면을 눌러 방향 잡기, 균질화 결과를 재료로
  불러오기([`simcase material`](homogenization.md#결과를-재료로-쓰기)이 써 줍니다).
- **함께 지워지는 값.** 물리를 바꾸면 새 물리가 읽지 않는 직교이방성 기록과 값 셋인 열전도율, 거기서 아무것도 돌리지 않는
  축을 지웁니다. 재료를 수분을 흡수하지 않는 것으로 표시하면 D, C_sat, β가 지워지고, 수분 물리를 지우면 재료의 수분
  값과 저장 시각이 모두 지워집니다. 리더가 그 자리에서 거부하는 값이기 때문입니다. 지웠다고 알리며 Undo로 되돌립니다.
- **풀이.** 수분 두 형식은 `thermal.steady3d`처럼 메시를 만들고, 시간에 따른 열 실행처럼 따로 띄운 프로세스에서
  `simcase.solve_moisture3d`로 풉니다. 그래서 **Cancel**은 풀이를 끝내고 아무것도 남기지 않습니다. 엔진의 크기 한계는
  풀이 전에 검사하며, 거부는 엔진의 문장·코드·경로 그대로입니다.
- **시각.** 메뉴는 저장 시각을 열둘까지 보입니다. 더 많으면 처음과 마지막을 넣어 고르게 열둘을 고릅니다. 서버는 `mode`로
  1부터 그 개수까지 받으며, 없으면 마지막입니다. 첫 시각은 노출 전 상태이므로 실행은 마지막 시각으로 열립니다.
- **장.** 절점별 `relative_humidity`(불투과 재료에만 속한 절점은 회색), 사면체별 평균인 `moisture_concentration`. 응력
  형식에는 `von_mises_stress`(기본)와 `displacement_magnitude`가 더 있고, 응력 여섯 성분(`stress_xx` …)은 서버에 실행이
  있을 때만 답합니다.
- **값.** 보이는 시각마다 흡수한 질량, 습도의 범위, 최대 변위와 von Mises 응력. 영역별 평균 농도, 마지막 시각의 반력, 질량
  수지.
- **기록.** `moisture-transient3d-run-v1`과 `mechanics-hygrothermal3d-run-v1`은 보이는 시각의 장을 모두
  담으며(`time_node_fields`, `time_triangle_fields`) 버전 2 세션에 저장됩니다. 이전 Studio는 이런 파일을 자기 문장으로
  거부합니다.
- **von Mises 응력**은 직교이방성 재료의 파손을 판단하지 못합니다. 이런 재료가 있는 실행은 값 아래에 이를
  알립니다(`von_mises_note`).

검사: `tests/simcase/test_studio_moisture3d.py`(`simcase.run`과 값·장·기록 비교, 취소, 크기 한계),
`studio_model3d_moisture.cjs`(화면의 함수). 손으로 돌리는 `tools/studio_browser/model3d_moisture_browser.mjs`는 문서 셋을
File › Open으로 열어 Chromium에서 풀고, 보이는 값을 같은 파일의 `simcase run`과 비교하며, 풀이 중 취소를 확인합니다(검사
4개, 약 25초). 입력은 `tests/simcase/test_studio_moisture_editing.py`(화면의 함수로 만든 문서와 손으로 쓴 문서의 비교, 값
69개를 문서 리더와 비교)와 `studio_model3d_moisture_edit.cjs`, 그리고 손으로 돌리는
`tools/studio_browser/model3d_moisture_edit_browser.mjs`(빈 모델에서 흡습·건조·팽윤 모델을 만들어 풀고, 확산 계수 셋,
편집 20가지의 Undo와 Redo, 복구를 봅니다. 검사 6개, 약 2분)가 확인합니다. 재료 축을 따른 값은
`tests/simcase/test_studio_directions.py`(화면의 함수로 만든 문서 셋과 손으로 쓴 문서의 비교, 값 47개를 문서 리더와 비교,
직교이방성으로 바꾼 재료와 등방 재료의 비교 5.1e-15, 결함 넷의 주입)와 `studio_model3d_directions.cjs`, 그리고 손으로 돌리는
`tools/studio_browser/model3d_directions_browser.mjs`(빈 모델에서 교차 적층판을 만들어 풀고 이어서 이방성 열전도를 풀어
`simcase run`과 비교, 거부된 값, 편집 9가지의 Undo와 Redo, 복구, 지운 Structure가 남긴 직교이방성 기록. 검사 5개, 약 1분)가 확인합니다.

### 하중을 받는 고유진동수

3D 실행은 `mechanics.prestressed_modes3d`([정적 하중을 받는 고유진동수](mechanics_prestressed_modes3d.md))도 받습니다. 정적
하중으로 이미 응력이 생긴 물체의 가장 낮은 고유진동수입니다. 문서를 **File › Open**으로 열거나 Heat transfer 화면에서 **하중을
받는 고유진동수 추가**를 누릅니다. 구조 모델을 이 종류로 바꾸면 지지와 하중이 남습니다.

- **입력.** 진동할 때의 지지, 하중을 줄 때의 지지(둘이 다를 때), 표면력, 게이지 압력, 체적력, 모드 수, 요소 차수, 재료마다
  E·ν·밀도를 고칩니다. 온도가 있는 문서에서는 k와 α도 고칩니다. 온도장의 키와 성분별 지지는 보이고 그대로 남지만 파일에서 고칩니다. 거부는
  그 값의 자리에 보입니다.
- **실행의 두 보기.** *모드 모양*은 고른 모드를 그립니다. 크기가 상대값이라 단위도 응력도 없습니다. *하중을 받은 정적 상태*는
  하중을 줄 때의 지지에서 생긴 변위(m)와 응력(Pa)이며 어느 모드에도 속하지 않습니다. 10절점 사면체의
  표면과 단면은 꼭짓점 값 사이를 선형으로 이어 그리고, 점 조회는 그 점에서 요소 자신의 이차 값을 답합니다.
- **진동수를 쓸 수 없을 때.** 하중을 줄 때의 지지에서 이미 물체를 좌굴시키는 하중(`W-PRESTRESS-UNSTABLE`)의 진동수는 실제
  상태의 값이 아닙니다. 표 위에 그렇게 적고, 그 실행의 진동수마다 *(실제 상태의 값이 아님)*을 붙입니다. 표, 모드 메뉴, 그림 아래
  글, 점 조회, 목록, 비교가 모두 그렇고, 비교는 차이를 내지 않습니다. 그 정적 상태의 변위와 응력에도 같은 말을 붙입니다. `W-PRESTRESS-SUPPORT-RELEASED`는 어떤 조건에서 진동수가
  맞는지 알립니다. 두 경고는 CSV 파일의 머리, 실행의 JSON, 저장한 기록에도 있습니다.
- **완료가 아니라 끝남.** 경고가 있는 실행은 *해석 1 끝남 — 확인할 것 1개*로 끝나며 성공의 색을 쓰지 않습니다. 다른 종류의
  말은 그대로입니다.
- **풀이.** `simcase.solve_prestressed_modes3d`를 따로 띄운 프로세스에서 돌리므로 **Cancel**이 풀이를 끝냅니다.
- **크기.** 풀이에 4 GB가 넘게 드는 모델은 시작하기 전에 거부하고, `simcase run`으로는 풀 수 있다고 알립니다. 메모리는 행렬의
  띠 너비로 어림하므로 가는 봉은 정육면체보다 절점이 많아도 됩니다.
  한도 바로 아래에서 10 × 10 × 200 mm 봉은 메시 절점 3,485개와 10절점 요소로 25초와 3.6 GB, 절점 23,925개와 1차 요소, 모드
  100개로 177초와 3.6 GB가 들었습니다. 60 mm 정육면체는 절점 1,160개와 10절점 요소, 모드 100개로 52초와 2.5 GB입니다(x86-64,
  스레드 하나).
- **하중이 없을 때와의 비교.** 화면이 두 번 풀지 않습니다. 요약의 안내대로 체적력 0만 준 같은 문서를 풀어 비교합니다.
- **기록.** `mechanics-prestressed-modes3d-run-v1`은 모든 모드와 정적 상태 전체를 표면에 담아 버전 2 세션에 저장합니다. 연
  파일은 다시 풀지 않고 모두 보입니다. 이전 Studio는 이런 파일을 자기 문장으로 거부합니다.
- **낱말.** 이 종류의 낱말은 작업 공간의 언어를 따라 영어나 한국어로 보입니다.

검사: `tests/simcase/test_studio_prestressed_modes3d.py`(`simcase.run`과 비트 비교, 경고, 거부, 취소, 크기 한도),
`studio_model3d_prestressed.cjs`(화면의 함수). 손으로 돌리는 `tools/studio_browser/model3d_prestressed_browser.mjs`는
Chromium에서 10가지를 봅니다(약 1분 30초). 하중을 줄 때의 지지에서 좌굴하는 하중의 0.99배와 1.01배, 창 크기 셋, 키보드만으로
쓰기가 들어 있습니다.

### 주기 셀

3D 실행은 `mechanics.homogenization3d`와 `thermal.homogenization3d` 문서도 받습니다([셀의 유효 물성](homogenization.md)). **File › Open**으로 엽니다. 셀과 재료는 파일에 있는 그대로 보여 주고, 모양과 요소 크기는 다른 3D 모델처럼 고칩니다.

- **풀이.** 별도 프로세스에서 `simcase.solve_homogenization3d`로 풀며 **Cancel**이 그것을 끝냅니다. 셀 전체의 미지수는 20,577개까지입니다(엔진은 110,000개). 재기 전에 정한 규칙은 10,125, 20,577, 41,472, 81,000개 가운데 120초와 2 GB 안에 풀리는 가장 큰 값입니다. 차례로 4초와 0.4 GB, 22초와 0.9 GB, 165초와 3.0 GB였고 마지막은 끝까지 돌리지 않았습니다. 더 큰 셀은 명령줄로 돌리고 아래처럼 두 파일을 고르십시오.
- **결과.** 유효 텐서 표, 지역마다의 부피 비, 셀 크기, 상대 비대칭을 보여 줍니다. **Load**에서 단위 변형률이나 단위 기울기를 고릅니다. 재료가 열팽창을 주면 1 K 데운 자유로운 셀도 있습니다. **Colour by**에는 von Mises 응력과 주기 성분의 |u|, 또는 |열류|와 온도의 주기 성분이 있습니다. 거울 복사한 셀에서는 문서가 그린 8분의 1을 그리며, 텐서는 셀 전체의 값입니다.
- **Keep as material**은 실행을 재료로 둡니다. 항목과 거부 문장은 `simcase material`과 같습니다. 부품 문서를 열고 아래처럼 **Materials**에서 넣습니다. 파일에서 읽은 실행은 먼저 다시 계산해야 합니다.
- **기록.** `mechanics-homogenization3d-run-v1`과 `thermal-homogenization3d-run-v1`은 모든 하중의 표면 장을 담고, `values.result_sha256`에 결과 배열마다 SHA-256이 있습니다.

HS1–HS11 기준은 구현 전인 2026-12-23에 정했고 Linux, Python 3.12에서 모두 충족했습니다. 결과 배열은 `simcase.run`과 SHA-256이 같고, 표는 요약의 수를 여섯 자리로 적은 것입니다. 재료와 그것을 넣은 문서는 실행에서 얻든 두 파일에서 얻든 명령줄과 글자까지 같습니다. 거부 문장, 실행 취소와 다시 실행, 믿을 수 없는 압축 파일의 거부, 취소 2초 안에 풀이 프로세스가 사라지는 것도 확인했습니다. Chromium 두 크기에서 영어와 한국어로, 키보드만으로 셀을 돌려 재료로 두고 부품에 넣어 실행했으며 반력이 명령줄과 비트까지 같습니다. 일부러 넣은 오류 여섯은 모두 잡힙니다. 다른 브라우저, Windows, macOS에서는 돌리지 않았습니다.

검사: `tests/simcase/test_studio_homogenization3d.py`, `studio_model3d_cell.cjs`, 다음 절의 파일들.

### 주기 셀에서 온 재료

**Materials**(재료)에 **주기 셀에서** 구역이 있습니다. [3D 균질화 문서](homogenization.md#결과를-재료로-쓰기)의 결과 폴더에서 `summary.json`과 `fields.npz`를 고르면 `simcase material`이 출력하는 것과 같은 항목이 됩니다. 명령줄이 거부하는 셀은 여기서도 같은 문장으로 거부합니다. 폴더 이름 자리에는 "the result"가 나옵니다. 항목에서, 또는 값을 하나만 읽는 문서에 넣으면서 열전도도가 빠지면 이유를 보여 줍니다.

- 재료는 실행에서 둔 것과 합쳐 이 탭에 여덟 개까지 남으며 다른 문서를 열어도 그대로입니다. 프로젝트나 세션에는 저장하지 않습니다. **JSON으로 내려받기**로 항목을 파일로 받을 수 있습니다.
- **이 문서에 넣기**는 적은 이름으로 재료를 더합니다. 편집 하나이므로 실행 취소로 되돌립니다. 이미 있는 이름은 거부하고 문서는 그대로 둡니다. 피처에 그 이름을 적기 전에는 어느 지역도 이 재료를 쓰지 않습니다.
- `POST /api/model3d/material/files`는 `{"summary_bytes": n}` 한 줄, 요약, 압축 파일을 차례로 받으며 합쳐서 128 MB까지입니다. `POST /api/model3d/material/add`는 `{doc, name, material}`을 받아 `{doc, omitted}`를 돌려줍니다. 압축 파일은 믿지 않습니다. 목록의 크기를 먼저 검사한 뒤 열고, 텐서만 풀며, 디스크에는 아무것도 쓰지 않습니다.

검사: `tests/simcase/test_studio_homogenized_material.py`(항목과 문서를 명령줄과 글자까지 비교, 거부, 다른 파일과 지나치게 큰 파일), `studio_model3d_material.cjs`, `tools/studio_browser/homogenized_material_browser.mjs`(로컬 브라우저 검사: 넣은 재료를 쓴 부품의 반력이 명령줄과 비트까지 같음. Chromium 두 크기, 영어와 한국어).

### 열전 소자

3D 실행은 `thermoelectric.steady3d`와 `thermoelectric.transient3d` 문서도 받습니다([키와 부호](thermoelectric3d.md)).
**열기…**로 문서를 엽니다. 새로 만드는 양식은 없습니다.

- **풀이.** 두 종류 모두 `simcase.solve_thermoelectric3d`로 자식 프로세스에서 풀므로, 취소하면 풀이가 끝납니다. 그 프로세스를
  띄우는 데 실행마다 약 1 s가 듭니다(측정 0.9~1.3 s). 명령줄 실행에는 없는 시간입니다.
- **값.** 실행의 값은 엔진의 요약에서 `timing`만 뺀 것이고, `diagnostics`도 들어 있습니다.
- **장.** 절점마다 온도와 전위. 정상 실행에는 사면체마다 값이 하나인 |J|와 |q|도 있습니다. 과도 실행의 전위는 구간의 값이며
  그 구간이 끝나는 study 시각으로 부르므로, 첫 시각에는 전위가 없습니다.
- **접촉.** [접촉](thermoelectric3d.md#접촉-저항)에서 온도와 전위는 값이 둘입니다. 접촉 면은 양쪽 값으로 하나씩 두 번 담고, 두 값을
  섞은 삼각형은 없습니다. 한 영역을 숨기면 반대쪽이 보입니다.
- **기록.** `thermoelectric-steady3d-run-v1`은 표면의 네 장을 모두 남깁니다. `thermoelectric-transient3d-run-v1`은 처음과 마지막
  시각의 온도 지도와 요약의 숫자 전부를 남깁니다. 다른 시각의 지도와 전위는 서버에 실행이 있어야 하며, 없으면 **다시 계산**을
  권합니다.
- **거부.** 메시 전이든 풀이 중이든 엔진 자신의 말, 코드, 경로로 거부합니다.

#### 화면에서(열전 소자)

- **수정.** 네 종류의 값을 그 자리에서 고칩니다: 상수 단자 전류, 고정 전위, 고정 온도, 접촉의 두 전도도. 숫자를 단위와 함께
  적으면 문서에 그 단위가 그대로 남고, 한 번의 수정이 실행 취소 한 단계입니다. 계단 전류, 저항, 열유속, 대류, 재료, 표, 시각은
  보여 주기만 하며 파일에서 고칩니다.
- **실행 페이지.** 단자(전위, 들어오는 전류), 전기 입력, 저항의 소비 전력, 경계마다 나가는 열량, 접촉의 양쪽, 에너지 수지의 오차.
  표 아래에 부호의 뜻을 적습니다. 시간 실행에는 시각 막대와 최고 온도·열량 그래프가 있습니다.
- **성능.** 열이 들어오는 쪽을 고르면 수치와 정의를 함께 보여 줍니다. 성능 계수(COP) = 그쪽으로 들어온 열 ÷ 전기 입력,
  효율 = 외부 저항의 소비 전력 ÷ 그쪽으로 들어온 열. 어느 쪽인지는 파일에 없으므로 고르기 전에는 계산하지 않고, 수치는 저장하지
  않습니다. 그쪽으로 들어오는 열이 없을 때, 전력이 그 열의 1e-9배 이하일 때, 외부 저항 없이 전력을 내보낼 때, 그리고 시간
  실행에서는 숫자 대신 까닭을 적습니다.
- **낱말.** 한국어 페이지에서 이 화면은 한국어입니다. 엔진의 거부 문구는 영어로 남습니다.
- **경고와 알림.** 실행의 경고는 페이지 맨 위에 있습니다. 알림(예: 아무것도 주지 않아 단열·절연인 면)은 개수와 함께 표 아래에 접어
  둡니다. 자세한 문장은 엔진의 것이며 영어로 남습니다.
- **아직 받지 않는 것:** 비교와 VTU 내보내기.

검사: `tests/simcase/test_studio_thermoelectric3d.py`(일곱 문서의 값이 `simcase.run`과 비트까지 같음, 표면·단면·점 값과 푼 배열의
비교, 접촉의 양쪽, 취소하면 2 s 안에 자식이 끝남, 거부, 경고, 기록), `studio_model3d_thermoelectric.cjs`(페이지, 두 언어, 수정, 세션),
그리고 손으로 돌리는 `tools/studio_browser/model3d_thermoelectric_browser.mjs`(페이지의 숫자와 명령줄의 비교, 취소, 거부, 경고, 수정,
한국어 페이지). 이들은 화면까지의 전달을 확인하며, 물리는 [따로 확인합니다](thermoelectric3d.md#검증).

### 도는 구성 요소

3D 실행은 `mechanics.rotating_modes3d`([도는 구성 요소의 진동](mechanics_rotating_modes3d.md))도 받습니다. **File › Open**으로
문서를 엽니다. 화면에서 회전수, 회전축과 축 위의 한 점, 모드와 임계 회전수의 개수, 모드 모양을 볼 회전수, 정적 변형의 방식,
`axisymmetric_rotor`, 지지, 재료를 고칩니다. 정적 하중과 `prestress_supports`,
성분별 지지(`prescribed_displacement`, `prestress_displacement`)는 파일에 적힌 대로 보이며 파일에서 고칩니다.

- **두 좌표계.** 진동수는 먼저 물체와 함께 도는 좌표계의 값으로 보입니다. **정지 좌표계**는 문서가 `axisymmetric_rotor`를
  밝힌 때만 고를 수 있습니다. 거기서 값이 하나로 정해지는 모드만 보이고, 그리지 않은 점의 개수를 적습니다.
- **선도.** 회전수마다 모드를 표식으로 그립니다. 위쪽 삼각형은 회전과 같은 방향의 선회, 아래쪽 삼각형은 반대 방향, 동그라미는
  원 선회가 아닌 모드, 가위표는 불안정한 모드입니다. 정적 변형 방식의 범위를 벗어난 회전수는 바탕을 칠합니다. 점은 잇지 않으며,
  그 까닭을 선도 옆에 적습니다. 회전수마다 따로 정렬하므로 번호가 같아도 같은 모드가 아닐 수 있습니다.
- **모드 모양.** 10절점 실행의 점 조회는 요소 자신의 이차 값을 답하고, 표면과 단면은 꼭짓점 사이를 선형으로 이어 그립니다.
  모양은 `mode_shape_speed`에서만 저장됩니다. 다른 회전수에서는 그렇다고 알리고 모양을 그리지 않습니다. 모드와
  위상(0°–345°, 15° 간격)을 고르며, 위상을 늘리면 모드의 선회 방향으로 돕니다. 모양은 길이가 아닌 상대값이고, 그린 배율을
  적습니다. 정적 변위는 실제 크기로 그립니다. 모양이 없는 실행은 쉬고 있는 물체를 그립니다.
- **확인할 것.** 불안정한 회전수가 있거나 정적 상태가 범위를 벗어났거나 좌굴한 실행은 «완료»가 아니라 «해석 1 끝남 — 확인할
  것 1개»로 끝나고, 문서가 받아들인 경고까지 하나씩 적습니다. 안정한지는 준 회전수에서만 압니다.
- **풀이.** `thermal.steady3d`처럼 메시를 만들고, 따로 띄운 프로세스에서 `simcase.solve_rotating_modes3d`로 풉니다.
  **Cancel**이 그 프로세스를 끝냅니다. 값은 `simcase run`과 비트까지 같습니다.
- **Studio의 한도.** 메시를 만든 뒤, 5분이나 4 GB를 넘을 것으로 추정한 실행은 풀기 전에 거부합니다. 거부 문장은 추정값을
  적고, 엔진의 더 큰 한도만 있는 명령줄을 안내합니다. 절점 수가 같아도 뭉툭한 물체가 가는 물체보다 훨씬 많이 들므로 메시에서
  추정합니다. 추정은 넉넉합니다. 78–311초로 추정한 실행이 45–127초, 1.4–2.2 GB가 0.9–1.6 GB였습니다(Linux, BLAS 스레드
  하나). 느린 컴퓨터에서는 추정보다 오래 걸립니다.
- **기록과 파일.** `mechanics-rotating-modes3d-run-v1`은 모든 회전수의 값과 표면의 모든 모드의 복소 모양을 담으므로, 연
  세션은 다시 풀지 않고 모두 보입니다. 이전 Studio는 이런 세션을 거부합니다. 내보내기는 `campbell.csv`,
  `critical_speeds.csv`, 표면의 모드 모양 CSV입니다.

없는 것: 움직이는 그림, 회전수 사이에서 모드 잇기, 여러 회전수의 모양, 멈춰 있는 베어링, 불평형 응답.

검사: `tests/simcase/test_studio_rotating_modes3d.py`(두 예제와 `simcase.run`의 비교, 거부, 경고, 취소, 한도),
`studio_model3d_rotating.cjs`(화면의 함수). 손으로 돌리는 `tools/studio_browser/model3d_rotating_browser.mjs`는 Chromium의 세 창
크기에서 문서를 열고, 고치고, 풀고, 키보드로 읽고, 저장하고 다시 엽니다. 보이는 값을 `simcase run`과 비교하고, 거부된
실행·취소한 실행·불안정한 실행과 한국어 화면도 봅니다(검사 11개, 약 90초).

## 원통과 구

원통이나 구가 meshloom의 builder 모양(C4 판을 관통하는 비아, C5 상자 안의 구, C1 구, C11 동심 구;
[builder 모양](geometry_engine3d.md#builder-모양의-원통과-구슬라이스-3)) 가운데 하나인 `3d` 구성 요소에는
정확한 복합체가 없습니다. 보기는 이를 `simcase.display_shapes3d`([표시 모양](geometry_engine3d.md#표시-모양))로
그립니다. 면의 이름 집합이 메시의 출처 이름이어서 고르면 메시의 이름을 주며, 면은 따로 정한 표시 규칙으로
그립니다(평면은 정확, 원통의 고리와 양 끝의 원판·고리는 내접 n각형 n = min(256, max(48, ⌈2πr/ℓ⌉)), 구는 정이십면체
측지 격자 f = min(64, max(8, ⌈1.05 r/ℓ⌉)), ℓ = 영역 대각선 / 200). 곡면을 고르면 **Names**에 "Shape drawn for
display; the mesh follows it to within its size"가 붙고, 곡면은 꼭짓점 법선으로 음영을 넣습니다.

- 표시, 단면, 검사 응답은 파싱한 모델의 피처 종류로 갈립니다. 원통이나 구를 가진 구성 요소는
  `display_shapes3d`로 가고, 다른 구성 요소는 복합체의 응답을 그대로 둡니다. builder 모양이 아닌 원통이나 구를
  가진 구성 요소(5단계 슬라이스 5)는 정확한 구성에서 그립니다([일반 원통과 구](geometry_engine3d.md#일반-원통과-구의-표시슬라이스-5-display)).
  메시와 실행은 meshloom 경로를 거치며, 메시의 면 id가 표시의 면 id입니다.
- 표시 응답은 모든 필드를 유지합니다. 면마다 `shape`(`plane`, `cylinder`, `sphere`)와 `segments`(n 또는 f,
  직사각형은 0)가 붙고, 곡면은 `axis`와 `at`이 null이며, 응답에 `display_note`가 붙습니다. 단면은 정확합니다.
  원통을 z로 자르면 n각형, x나 y로 자르면 ±√(r² − d²)의 두 선, 구를 d < r에서 자르면 ρ = √(r² − d²)의 원입니다.
- 검사(`check_view_shapes`)는 정확한 부피로 피처의 덮임(비아는 `full`, C11에서는 가장 안쪽을 뺀 구가
  `partial`, 안쪽 구들에 "covered in part by"; 일반 구성 요소에서는 상자와 층을 포함한 모든 피처가 정확한 몸체와 그
  피처가 지니는 정확한 부피를 a + bπ로 비교해 아래 상자의 규칙을 받음. 이때 원기둥이나 구는 경계 상자가 다른 피처와
  부피를 공유하는 곳에서 부피를 공유하는 것으로 셈), 정확한 부피의 영역, 빈 선택, `mesh` 아래 슬라이스 3의 추정(경로
  `builder`), 그리고 상자와 층처럼 `run`(아래)을 답합니다: 카드 2에서는 `{"ok": true}`, `via.side`에 고정 온도를 주면
  *Fixed temperature needs an outer face; via.side is inside.*(E-CONTRACT).
- **Mesh**와 **Run**이 이 구성 요소를 받습니다. 메시 작업의 자식 프로세스는 builder 메시의 경계·경계면
  삼각형마다, 그 삼각형을 가진 출처 이름 집합과 이름 집합이 같은 표시 면을 붙입니다(`route: "builder"`).

카드 `model3d-via-slab-3d.json`(`/model3d-assets/`)은 5단계의 E2입니다. k_s = 1 W/(m·K)인 판
[−1, 1]² × [0, 1] m, (0, 0)에 있는 r = 0.3 m, k_v = 100 W/(m·K)의 비아, z0에 300 K와 z1에 301 K, 옆면 단열,
`mesh.element_size` 0.1 m. 기대 열유량은 Q = ΔT/L · (k_v πr² + k_s (A − πr²)) = 31.99159 W입니다.

## 보내는 것과 응답

- `POST /api/model3d/display`는 `{"doc": <문서>, "component": <이름 또는 null>}`을
  받습니다(이름이 없으면 첫 `3d` 구성 요소). `GET /api/model3d/display`는 카드 문서를
  답합니다. 응답은 `{"ok": true, ...}` 또는 `{"ok": false, "refused": <메시지>}`이고,
  요청은 다른 실험실 경로와 같이 읽습니다([형상 실험실](geometry_lab.md#보내는-것과-받는-것)). 본문을 읽는
  3D 경로(display, section, check, selection, mesh/estimate, mesh, run, 실행의 cut과 probe)는 모두
  `application/json`만(아니면 415) 1 MiB까지 받고, 더 큰 본문은 읽기 전에 413 "Studio request
  bodies are limited to 1048576 bytes."로 답합니다. 두 취소 경로는 본문을 읽지 않습니다.
- 표시용 삼각형은 메시가 아니라 정확한 복합체로 서버에서 만듭니다. 모서리가 모두 두 축을
  따르는 면은 pm 정수로 자기 꼭짓점 좌표 격자의 직사각형으로 정확히 나누고, 기운 모서리가 있는
  trapezoid나 polygon extrude의 면은 정확한 사다리꼴(꼭짓점 좌표마다 자른 띠)로 나누며, 기운
  옆면은 수직 사각형입니다. 직사각형, 사다리꼴, 사각형마다 삼각형 두 개(사다리꼴이 한 점으로
  끝나면 하나)를 만듭니다. 모든 삼각형은 자기 면의 평면 위, 다각형 안에 있고 그 면의 id를
  가집니다.
- 배열은 little-endian base64입니다. `positions`(float32, 영역 중심 `origin_m`에서의
  미터, 각각 정확한 pm 값에서 변환), `indices`(uint32, 삼각형마다 세 개),
  `triangle_faces`(uint32, 삼각형마다 면 id), 면 윤곽 `edges`(float32 선분 끝점)와
  `edge_faces`.
- `faces`는 면마다 `id`, `axis`와 `at`(평면, 구성 요소의 길이 단위. trapezoid나 polygon
  extrude의 기운 옆면, 곧 수직 사각형에서는 둘 다 null), `names`(정렬한
  출처), `minus`·`plus` 쪽 영역, `exterior`, `tag`, 정확한 `area`, 삼각형 범위를 줍니다.
  `regions`는 이름, 재료, `void`, 정확한 `volume`, 면을 주고, `selections`와 `tags`는
  엔진을 따르며, `summary`는 텍스트 목록입니다.
- `POST /api/model3d/section`은 같은 봉투에 `"axis"`(`x`, `y`, `z`)와 `"at"`(구성
  요소 길이 단위의 수, pm으로 한 번 반올림)을 더해 받습니다. 평면이 닫힌 면과 만나는
  선분(`segments`, float32, 선분마다 끝점 두 개, 같은 좌표계, `segment_faces`), 잘린
  면, 만나는 영역을 답합니다. 평면이 면과 길이가 양수인 선분을 함께 가질 때 그 면이 잘린 것이며(평면에
  놓인 면의 모서리는 셈에 들고, 한 점은 들지 않습니다), 그래서 모든 선분의 길이는 양수입니다. 평면에
  놓인 면은 나열하지 않습니다. 프리즘 경로에서는 평면과 영역이 만나는 넓이가 양수일 때 그 영역을 나열합니다.
  층 경계에 놓인 평면은 양쪽 층을 모두 나열합니다. 프로필의 대각선을 지나는 수직 평면은 윤곽과
  꼭짓점에서만 만나도 압출을 나열합니다. 모서리에만 닿을 때는 넓이가 0입니다. 영역 밖의 평면은 이름을 들어 거부합니다.
- 응답은 결정적입니다(W15). 순서 없는 것은 응답에 들어가지 않습니다. 면마다 `alone`에
  그 면만 고르는 이름을 나열합니다.
- `POST /api/model3d/check`는 3D 빌더의 검사입니다(같은 봉투). `{"ok": true, ...}`로
  답합니다.
  - `features`: 기능마다 `index`, `id`, `type`, 영역 안의 `volume`과 자기 셀이 남긴
    부피(`owned`, 둘 다 구성 요소 길이 단위의 세제곱), `coverage`; 상자는 계산된 `size`(구성 요소 길이 단위의 x, y, z,
    매개변수와 식을 계산한 값)도, 층 기능은 `layers`(아래부터 각 층의 계산된 `[z0, z1]`, 같은 단위)도 가집니다. coverage는 `full`,
    `partial`("covered in part by N (id)"), `none`("covered by N (id); adds no region"),
    `outside`("outside the domain; adds no region")입니다. N은 영역 안에서 그 모양과
    부피를 함께 차지하고 자기 부피가 남은 뒤쪽 기능 번호(1부터)입니다. L자 extrude의 오목한 곳에
    놓인 상자는 둘의 경계 상자가 겹쳐도 그 extrude를 덮지 않고, 영역 밖에서만 겹치는 기능도 덮지
    않습니다. 함께 차지하는 부피를 더 뒤쪽 기능이 가려도 그 뒤쪽 기능은 여전히 나열됩니다. 영역 안 부피는 바닥 모양(상자,
    슬래브 층, rect·trapezoid·polygon extrude의 단면)을 영역으로 자른 넓이에 영역으로 자른 z
    길이를 곱한 값이고, 정확한 유리수로 계산합니다. `owned`는 복합체에서 그 기능의 셀을 더한
    값입니다. 모두 단위로 쓰기 전까지 pm 단위에서 정확합니다.
  - `parameters`: SI 값, 단위, 적은 값, 그 파라미터 이름을 쓰는 구성 요소 필드
    `used_by`.
  - `regions`, `selections`, 그리고 `display` 아래의 표시 응답.
  - `mesh`: 구성 요소를 메시할 때의 추정, `{"ok": true, "estimate": ..., "key": ...}`
    (`/api/model3d/mesh/estimate`와 같은 말, `simcase.estimate_mesh3d`, 메시 작업의 재사용
    키), 또는 메시를 막는 거부(아래와 같은 형식): 요소 수 한도를 넘는 E-MESH-ESTIMATE,
    허용 오차 아래의 E-CONTRACT, 한 좌표로 반올림되는 두 값(`features[i]`의
    E-3D-COMBINATION). E-MESH-ESTIMATE 거부에는 Studio의 조언도 붙습니다: `tetrahedra`, `limit`,
    `suggested_size`(한도가 받는 가장 작은 크기), `suggested_minute`(추정 시간이 45 s 이하인 가장 작은 크기),
    그리고 각각의 추정(`suggested_tetrahedra`, `suggested_seconds`, `minute_tetrahedra`, `minute_seconds`; 엔진의 추정이며
    잰 시간이 아님). 어느 쪽이든 형상은 만들어지므로 응답은 `"ok": true`로 남습니다.
    카드에서는 검사의 8 ms에 약 7 ms를 더합니다.
  - `route`: 실행이 구성 요소에 쓰는 메시 경로(`simcase.thermal3d_mesh_route`: `extrude`, `builder`, `meshloom`; 메시 추정의
    `route`와 같음). builder 모양의 원기둥과 구는 `builder`, 일반 원기둥과 구는 `meshloom`이며, 그때 `boundary_keys`는 실행처럼 키마다
    태그와 부분 이름으로 표시 면에서 풀고, 이름 있는 선택은 *a component with cylinders or spheres takes no selections yet*로 답합니다.
  - `selections_taken`: 구성 요소가 이름 있는 선택(과 경계 태그)을 받는지: 원기둥이나 구가 있으면 builder 모양이든 아니든 `false`이며,
    실행이 그곳에서 그것들을 거부하는 것과 같습니다(`simcase.thermal3d_takes_selections`). 이 응답의 칸일 뿐 저장되는 문서의 키가 아닙니다. 형성된
    구성 요소의 모든 응답에 있고, `mesh`가 크기를 거부할 때도 있습니다.
  - `domain`: 구성 요소의 길이 단위로 된 영역, 매개변수와 식을 계산한 수. 작업 공간의 Domain 행, 크기 범위, Add feature의
    기본값에 씁니다.
  - `run`: Run이 문서를 받을지 여부. `POST /api/model3d/run`이 무엇이든 시작하기 전에 읽는 대로
    읽습니다(`thermal.steady3d` physics 항목 하나, 그다음 종류의 reader): `{"ok": true}` 또는
    `{"ok": false, "refused": <reader의 말>, "code"}`, 예를 들어 *Fixed temperature needs an outer
    face; via.z1 is inside.*(`E-CONTRACT`). 실행, 메시 작업, 프로세스를 시작하지 않습니다(카드에서 약
    10 ms). 고정 온도가 없는 연결된 영역 묶음은 메시에서만 찾을 수 있으므로, 그 거부는 실행에서 옵니다.
- 형상을 만드는 중의 거부는 `{"ok": false, "refused": <엔진 메시지 그대로>, "code", "path",
  "feature_index"}`입니다. index는 경로가 가리키는 `features[i]`이거나 null이며, 빌더는
  그 기능을 표시합니다.
- `POST /api/model3d/selection`은 봉투에 `"face"`(면 id)와 `"name"`을 더해 받습니다.
  `selections[name] = {"boundary": <이름>}`을 넣은 문서로 답하며, `<이름>`은 그 면만
  고르는 이름 가운데 정렬해 첫 번째입니다("Use for → New selection"). 한 이름으로 고를
  수 없는 면, 이미 있는 이름, 기능 id는 이름을 밝혀 거부합니다.

메시 작업:

- `POST /api/model3d/mesh/estimate`는 표시와 같은 봉투를 받아 `{"ok": true,
  "estimate": {"code": "I-MESH-ESTIMATE", "message", "component", "tetrahedra", "limit",
  "seconds"}, "key"}` 또는 `{"ok": false, "refused", "code"}`로 답합니다.
- `POST /api/model3d/mesh`도 같은 봉투를 받습니다. 추정의 거부는 400, 실행 중인 작업이
  있으면 429로 답하고, 아니면 `{"job", "status", "reused", "estimate", "key"}`로
  답합니다. 보관한 메시의 키가 같으면 `status`는 `"done"`, `reused`는 `true`이고, 아니면
  `"running"`입니다.
- `GET /api/model3d/jobs/{job}`은 `status`(`running`, `done`, `error`, `cancelled`),
  `step`(`forming`, `meshing`, `checking`, `ready`), `elapsed_s`, `expected_s`,
  `longer_than_estimate`, `error`, `has_result`를 답합니다.
  `POST /api/model3d/jobs/{job}/cancel`은 자식을 끝내고(terminate, 1초 뒤 kill) 그
  디렉터리를 지웁니다. `GET /api/model3d/jobs/{job}/result`는 메시를 답합니다(작업이
  끝나기 전에는 409). 작업 id는 서버가 만듭니다(`m3d-`와 16진 12자리). 다른 id는 404입니다.
- 자식은 모든 플랫폼에서 `multiprocessing`의 `spawn` 문맥으로 시작합니다. 서버가 만든
  임시 디렉터리(`tempfile.mkdtemp`)에 정해진 이름으로 NumPy 배열을 쓰고, 서버는 그것을
  읽은 뒤 작업이 끝났다고 알리기 전에, 그리고 취소·실패 뒤와 서버가 끝날 때 디렉터리를
  지웁니다. 요청에서 온 경로는 쓰지 않습니다.
- 메시 응답에는 표시 응답의 좌표계, `faces`(면마다 메시 삼각형 범위), `regions`,
  `selections`, `tags`가 있고, 표시 삼각형 대신 메시의 겉면만 담습니다: `positions`
  (float32), `indices`, `triangle_faces`(복합체 면 id), `triangle_regions`(int32,
  `region_names`의 위치: plus 쪽 영역, 없으면 minus 쪽), `edge_indices`(uint32 쌍)와
  `edge_faces`, `stats`. 사면체는 서버에 남습니다.

페이지는 three.js 0.186.1을 Studio 자신에게서 읽고
([브라우저로 보내는 파일](../../third-party.md#브라우저로-보내는-파일)), 보기 모듈은
`/model3d-assets/`에서 읽습니다. 페이지 정책은 그대로 `script-src 'self'`입니다.

### 카메라

처음 카메라는 등각 카메라이고, 면 고르기(W3)를 이것으로 확인합니다.

- 좌표계는 영역 중심에서의 미터이고, R은 영역 대각선의 절반입니다.
- 직교 카메라가 target + 4 R e에서 target을 봅니다. e = (1, 1, 1)/√3, 위 방향 +z이고,
  축은 z = e, x = normalize(up × z), y = z × x(three.js `lookAt`)입니다.
- **Fit**은 반지름 1.1 R인 구를 담습니다. W × H 캔버스에서 W ≥ H이면 반높이 1.1 R, 반너비
  1.1 R W/H, 아니면 반너비 1.1 R, 반높이 1.1 R H/W입니다(확대 배율로 나눔).
- CSS 픽셀 캔버스 점 (px, py)는 ndc (2 px/W − 1, 1 − 2 py/H)에 있습니다.
- 축 보기는 ±x, ±y(위 +z)와 ±z(위 +y)를 따라 봅니다.

면 고르기는 표시용 삼각형(float32)에 대한 CPU 광선 투사로, 보이는 면 가운데 가장
가까운 교점을 단면의 남는 쪽에서 고릅니다.

## 검사

사전 등록(측정 전에 정하고 완화하지 않음):

| 검사 | 내용 | 기준 | 측정 | 위치 |
|---|---|---|---|---|
| W1 | E1, 카드, 시드 G1 집합 50개에서 모든 표시 삼각형이 정확한 표면의 출처를 가짐: (a) 면 id가 없거나 이름 집합이 면과 다름, (b) 꼭짓점이 면의 평면 밖이거나 다각형 밖, 또는 무게중심이 안에 있지 않음(float32 이전 pm 값으로 정확히) | (a) 0, (b) 0 | 0, 0(문서 52개, 면 1458개, 삼각형 3066개) | `tests/simcase/test_studio_model3d.py` |
| W2 | 면마다 float32 삼각형 넓이와 정확한 면 넓이 | 상대 1e-6 이하 | 최대 9.5e-8(G1 시드 0, 면 7) | 같음 |
| W3 | 1440 × 900 창, 등각 카메라, 카드에서 고정된 40개 점의 면 id와 첫 이름을, 보기보다 먼저 정확한 복합체로 쓴 독립 광선 투사(`tests/simcase/model3d_pick_oracle.py`, `studio_model3d_pick_points.json`, 모서리 3 px 안의 격자점 26개 제외)와 비교 | 40/40 | 40/40 | `tools/studio_browser/model3d_view_browser.mjs` |
| W12 | 1440 × 900과 390 × 844 첫 화면: 콘솔 오류 없음, CSP 위반 없음, 캔버스가 보이고 비어 있지 않음, 390에서 가로 스크롤 없음, Tab으로 면 목록에 닿음, 화면 저장 | 모두 성립 | 모두 성립(면 목록까지 Tab 17번, **Mesh** 버튼이 생긴 뒤 18번, 2026-11-27 재실행) | 같음 |
| W13 | 키보드만으로 회전, 축 보기, 면 목록에서 `via.z1` 고르기, 포인터 이벤트 없음 | 완료 | 완료, 포인터 이벤트 0 | 같음 |
| W15 | 새 서버 프로세스 3개에서 표시 응답의 SHA-256 | 같음 | 같음 | `tests/simcase/test_studio_model3d.py` |
| W8 | 취소: 실제 서버 프로세스에서 추정 60초 이상, 사면체 250,000개 이상인 메시 작업(카드를 0.21 µm로: 사면체 272,109개, 약 73초; 2026-11-29 시간 추정 전에는 0.28 µm)을 시작 3초 뒤 취소 | 취소 2초 뒤 자식 프로세스가 끝남, 결과를 남기지 않음, 서버 RSS가 전과 50 MB 안 | 모두 성립 | 모두 성립, 3번 중 3번(RSS +0.2 MB, 남은 파일 없음) | `tests/simcase/test_studio_mesh3d_job.py`, CI job `studio-mesh3d-w8`(main push와 수동 dispatch) |
| W9 | 추정: 한도의 0.5배, 0.99배, 1.5배인 카드 | 메시 전에 `I-MESH-ESTIMATE`로 답함, 1.5배 문서는 프로세스 시작 전에 거부 | 3/3 | 3/3 | `tests/simcase/test_studio_mesh3d_job.py` |
| W12(메시 보기) | 1440 × 900과 390 × 844에서 카드의 첫 메시 보기: 콘솔 오류 없음, CSP 위반 없음, 메시 캔버스가 보이고 비어 있지 않음, 390에서 가로 스크롤 없음, Tab으로 면 목록에 닿음, 화면 저장 | 모두 성립 | 모두 성립(면 목록까지 Tab 5번) | `tools/studio_browser/model3d_mesh_browser.mjs` |
| W6-E1 | E1(판 층 셋, 압출 경로)을 `POST /api/model3d/run`으로 푼 것과 `meshine.extrude` + `galerkin.solve_steady_heat_3d`를 직접 부른 것: 노드, 사면체, 온도, 반작용 열유량의 SHA-256 | 같음 | 같음 | `tests/simcase/test_studio_heat3d_run.py` |
| W6-card | `layer-stack-3d` 카드(meshloom 경로, 비아 열원)를 경로로 푼 것과 `build_mesh3d` + `solve_steady_heat_3d`를 직접 부른 것: 같은 SHA-256 | 같음 | 같음 | 같은 곳 |
| W7 | 경로로 푼 E1과 `refsol.thermal3d.layered_slab`(P1에서 정확): 노드 최대 \|T_h − T\|; 윗면 열유량(`heat_rate_by_selection.z1`)의 상대 오차 | ≤ 1e-10; ≤ 1e-9 | 1.4e-12 K; 2.5e-11 | 같은 곳 |
| W17 | E1의 단면과 유리수 산술(`fractions.Fraction`)로 계산한 정확한 P1 절단: 같은 점, 최대 \|T − T_exact\|; 평면 여섯(1 mm 경계면의 z, z = 1.2345 mm, x = 3.3, y = 7.1, 면 x = 0과 z = 2.5 mm), 압출·meshloom 경로, 경로를 거친 z = 1.2345 mm의 `cut.csv` | ≤ 1e-12 K | 최악 2.8e-14 K(노드 평면에서 0) | `tests/simcase/test_studio_heat3d_slice.py`, `test_studio_heat3d_run.py` |
| W8-run | 실행의 mesh 단계에서 Cancel: 8.4 µm의 열 카드(사면체 260,510개, 약 70초; 2026-11-29 시간 추정 전에는 11 µm)를 실제 서버 프로세스에서 실행 시작 3초 뒤 취소 | Cancel 2초 뒤 자식 종료; 실행은 취소, 남긴 것 없음; 파일 없음 | 모두 만족 | `tests/simcase/test_studio_heat3d_run.py`, CI 작업 `studio-mesh3d-w8` |
| TH1 | `thermal.transient3d`인 E1(extrude)과 카드 1(meshloom)을 `POST /api/model3d/run`으로, 입력을 직접 적어 `build_thermal3d_mesh`와 galerkin의 `solve_transient_heat_3d`를 부른 것과 비교; 경로의 기록을 직접 쓴 기록과 비교(실행 id 제외) | 노드, 사면체, T(S × N), 저장 열의 SHA-256 같음; 기록 같음 | 2/2 같음; 2/2 같음 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH2 | 카드 1, 모든 면 단열, 영역마다 Q = 4 K/s × C를 0.25–1초에, 시각 0, 0.25, 0.75, 1, 1.5, 2초, 경로로 | max \|T − T_exact\| ≤ 1e-10 K; 저장 열 증가분 상대 1e-9 이하 | 6.764e-12 K; 성립 | 같은 곳 |
| TH4 | 40 µm의 카드 1, 열원 항상 켜짐, 10초까지 기하 간격 200 시각, 같은 보관 메시에서 `thermal.steady3d` 경로와 비교 | max \|T(10 s) − T_steady\| ≤ 1e-6 K | 3.297e-12 K | 같은 곳 |
| TH5 | 경로의 값에서 구간마다 에너지 장부: 열유속, 대류, 창이 있는 카드 1; TH3 막대(구간 112개) | 상대 1e-9 이하, 모든 구간 | 8.862e-13; 5.454e-12 | 같은 곳 |
| TH6 | 프레임 2와 5에서 단면(z = 550 µm, x = 123.4 µm)과 탐침(점 6개)을 유리수 P1 절단(W17 방법)과 P1 보간에 비교; 탐침 계열 | ≤ 1e-12 K; 첫 표본이 초기 온도와 정확히 같음 | 2.841e-14 K, 3.477e-14 K; 탐침 5.124e-14 K; 정확히 같음 | 같은 곳 |
| TH7 | 211초로 잰 풀이(h = 2.1 mm의 TH3 막대, 노드 105,633개, 시각 150개)를 실제 서버 프로세스에서 3초 뒤 Cancel | Cancel 2초 뒤 풀이 자식 종료; 남긴 것 없음; RSS 50 MB 안 | 모두 성립(RSS +7.0 MB, 남은 파일 없음) | `tests/simcase/test_studio_heat3d_transient_cancel.py`, CI 작업 `studio-mesh3d-w8` |
| TH8 | Studio 문구의 거부: 초기 ≠ 고정, 연구 시각이 아닌 창 끝, 빠진 열용량, 증가하지 않는 시각, 보관 메시의 크기(시각 200 × 노드 105,633) | 적힌 문구; 프로세스 시작 없음 | 5 / 5 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH9 | 실행의 시간 슬라이더, 6 상태: 처음, 마지막, 가운데, Save와 Open 뒤, Recompute 뒤, 편집 뒤 | 값 표의 행이 그 번호의 `/values`(또는 기록의 값)와 같음; 오래되었거나 보관하지 않은 프레임이면 회색 | 6 / 6 | `tools/studio_browser/model3d_transient_browser.mjs` |
| PX1 | Mesh 뒤 한 기하의 정상 실행과 과도 실행 | 첫 번째 뒤 메시 자식 프로세스: 0 | 0(풀이 자식: 정상 0, 과도 1) | `tests/simcase/test_studio_heat3d_transient.py` |
| PX3 | 두 카드의 정상 기록과 실행 픽스처의 버전 1 세션을 main 1749b6ed와 비교 | 바이트까지 같음; 정상만 있는 모델은 버전 1로 씀 | 같음(기록 2/2, 세션 3/3) | `tests/simcase/studio_model3d_session_v2.cjs`(비교는 pull request에서 한 번) |
| PX4 | 새 기록마다 버전 2 세션: Save와 Open; T1 이전 Studio가 그것을 열기 | 다이제스트 같음; 자기 문구로 거부, 탭 그대로 | 같음; *This model3d session is version 2, newer than this Studio reads (version 1). Open it in a newer Studio.*, 그대로 | 같은 곳과 브라우저 스크립트 |
| PX5 | 40 µm의 카드 1, 시각 200개(비아 메시 제어 전) | 실행 시간, RSS, 기록 크기 기록; 탭 JS 힙 300 MB 이하 | 6.57초, 노드 1,551개, 서버 RSS 119 → 131 MB(풀이 자식 최고 163 MB), 기록 213,765바이트, 보관 2.74 MB; 힙 8.1 MB | 브라우저 스크립트 |
| PX6 | Study, Heat capacity, 실행 페이지의 W12(1440 × 900과 390 × 844)와 W13(키보드만) | W12, W13과 같음 | 모두 성립; 포인터 사건 0 | 같은 곳 |
| TH10 | 한 걸음의 에너지 균형 줄: 페이지 문구를 페이지의 형식 함수를 거친 서버 값과 비교; `largest_gross_heat_rate` 이전에 쓴 기록 | *<imbalance> W (<key> of <D> W, the largest gross heat rate of the run)*, 보인 D = sig(`largest_gross_heat_rate`) 정확히; 옛 기록은 *of the summed heat rates* 그대로 | 적은 대로 | `tests/simcase/studio_model3d_transient.cjs` |
| TH11 | 카드 1의 `record?frames=1,3`: 보관한 겉면 값마다 그 인덱스의 풀이 float64 절점 온도와 비교 | 그것의 float32와 정확히 같아 상대 2⁻²⁴ 이내; `frames` 순증가 | 같음; 최악 5.716e-08(2⁻²⁴ = 5.960e-08); 프레임 0, 1, 3, 4 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH12 | 2D 열 경로(정상·과도의 validate와 run)에 보낸 `thermal.transient3d` 문서 | 그곳에서 거부(`unsupported_physics`); 작업 시작 없음 | 4 / 4 | 같은 곳 |
| TH13 | 상수를 바꾼 크기 거부, 200 시각 가드, 열용량과 초기 온도 범위 | 수가 가드의 상수를 따름 | 적은 대로 | 같은 곳 |
| JH1 | `joule.steady3d`인 카드 2(z0과 z1 사이 1 V)를 `POST /api/model3d/run`으로, galerkin의 `solve_steady_electric_3d` + `solve_steady_heat_3d` 직접 호출과 비교; 경로의 기록을 직접 쓴 기록과 비교 | V, J·E, T, 반작용의 SHA-256 같음; 기록 같음 | 같음; 같음 | `tests/simcase/test_studio_joule3d.py` |
| JH2 | σ = 1, 0.01, 0.5 S/m 세 층, z0–z1에 1 V, extrude 경로, 경로로 | 조각 선형에 대해 V ≤ 1e-10 V; I 상대 1e-9 이하 | 2.887e-15 V; 9.194e-16 | 같은 곳 |
| JH3 | 카드 2(σ_v = 100, σ_s = 1 S/m, 1 V): (a) 같은 보관 메시에서 k = σ, ΔT = 1 K인 정상 열 실행과 비교; (b) 병렬 공식 | (a) 상대 1e-10 이하; (b) h = 0.1에서 e_I ≤ 1e-2 | (a) V 2.842e-14, Q에 대한 I 0; (b) 7.506e-3 | 같은 곳 |
| JH4 | 전원이 걸린 막대(2 V, σ = 10, k = 2, z0 300 K, z1 h = 20 대류), h = 0.02, 0.01, 0.005 m, 경로로 | I와 P 상대 1e-9 이하; 가장 고운 크기에서 온도 상승 2 % 이하, 감소 | 성립; 2.000e-3, 5.930e-4, 1.819e-4(엔진의 수와 같음: 경로가 비트까지 같음) | 같은 곳 |
| JH5 | 경로의 값에서 전력 균형: Σ V_k I_k, 줄 전력, 생성 열, 바깥으로 나간 열 | 상대 1e-9 이하 | 1.541e-13 이하(막대), 6.042e-15(카드 2) | 같은 곳 |
| JH6 | 초안 문구의 네 거부와 트리 표시: 확인에서 빠진 전도도와 내부 면(경로와 함께), 실행 뒤 노드를 나누는 단자와 고정 전위가 없는 묶음 | 적힌 문구; 표시; 4 / 4 | 4 / 4(PR과 브라우저) | 같은 곳, `tools/studio_browser/model3d_joule_browser.mjs` |
| PX1(J1) | Mesh 뒤 한 기하의 정상 열 실행과 줄 실행 | 첫 번째 뒤 메시 자식 프로세스: 0 | 0 | `tests/simcase/test_studio_joule3d.py` |
| PX6(J1) | Electric currents와 전도도 페이지, 양마다의 줄 실행 페이지의 W12(1440 × 900과 390 × 844); W13 키보드만 | W12, W13과 같음 | 모두 성립; 포인터 사건 0 | 브라우저 스크립트 |
| PX7 | 줄 실행 짝과 섞인 짝의 Compare | 칸이 `/values`에 대한 짝 도우미와 같음; 섞인 짝의 문구 | 같음(줄 전력, R, 전류); *Compare takes two runs of one kind; Run 3 is heat transfer, Run 2 is Joule heating.* | 같은 곳 |
| TS1 (S1) | 고체 역학(재료마다 E, ν, α, z0 고정, 300 K에서 응력 없음)을 더한 카드 1(`layer-stack-3d`, 40 µm, 사면체 6774개)을 `POST /api/model3d/run`으로, 경로의 보관 메시에서 `simcase.solve_thermoelastic3d`와 `simcase.run`에 비교; 경로의 기록을 직접 쓴 기록과 비교; 3D 보기 카드(`via-stack`, 사면체 1132개)도 | u, σ, 반력의 SHA-256 같음; 기록 같음 | 같음(3f0bb4f8…; 5a5c8afd…); 같음 | `tests/simcase/test_studio_stress3d.py` |
| TS2 (S1) | 재료 하나, 균일 350 K, 300 K에서 응력 없음, 세 면에 roller, extrude·meshloom·builder 경로, 경로로 실행 | \|u − αΔT(x − x₀)\| ≤ 1e-10 상대; \|σ\| ≤ 1e-6 EαΔT | ≤ 2.0e-15; ≤ 7.4e-15 | 같은 곳 |
| TS3 (S1) | 엔진의 가열 막대를 50, 25, 12.5 mm에서 경로로 실행 | 가장 고운 크기에서 σ ≤ 15 %, u ≤ 5 %, 끝 힘 ≤ 3 %, 각각 엄격히 감소; 절반마다 사면체 ≥ 4배; u, σ, 반력이 엔진과 같음 | 6.198 %, 0.1801 %, 0.1944 %, 감소; 48, 384, 3072; 같음 | 같은 곳 |
| TS4 (S1) | 운동을 풀어 두는 엔진의 지지 네 가지를 보관 메시의 검사 경로와 실행 경로로; 빠진 재료 상수와 ν = 0.5, −1, 0.7, −1.5 | Studio 문구로 거절, 풀이 호출 없음; 4/4 | 4/4(*Supports leave Component 1 free to move or turn in 3 independent ways; fix one face, or add rollers on three faces, normal to x, y and z.*, 방법 수 3, 1, 1, 3); 6/6; 풀이 호출 0 | 같은 곳 |
| PX1 (S1) | Mesh 뒤 한 형상의 정상·시간 의존·줄·응력 실행 | 첫 뒤 메시 자식 프로세스: 0 | 0 | 같은 곳 |
| TS5 (S1, 연구) | 엔진의 세 층 띠(TS5)를 경로로 0.4, 0.2, 0.1 mm에서 | 기록만, 게이트 없음; u가 엔진과 비트까지 같음 | 곡률 오차 20.07 %, 9.14 %, 3.13 %, 기울기 1.339(엔진과 같음); 같음 | `test_studio_stress3d_study.py` |
| 크기 (S1) | 고체 역학을 더한 카드 1을 경로로 10 µm와 8 µm에서 | 10 µm는 풀림; 8 µm는 크기 경계를 그 미지수보다 하나 작게 두면 엔진 문구로 거절(`E-MESH-COUNT`), 풀이 없음 | 풀림; 거절, 풀이 호출 0 | `test_studio_stress3d.py` |
| 상한 (S1) | 9.5 µm의 카드 1과 경계의 정육면체(meshloom 0.32 mm, extrude 0.37 mm), 각각 Studio가 돌리는 그대로와 반복을 끈 채, 경로로 새 프로세스 하나에서(2026-12-06 재기 전 등록) | 최대 메모리 ≤ 4,096 MiB, 실행 시간 ≤ 1,800초 | 6 / 6; 가장 큰 값 3,958.1 MiB, 277.13초(반복을 끈 extrude 정육면체) | `test_studio_stress3d_caps.py`(main 전용 job `studio-stress3d-caps`) |
| PX3 (S1) | 열응력이 없는 main과 있는 트리에서 카드 1의 정상 `/record`(실행 id 뺌) | 같은 바이트 | SHA-256 f0de2ff1…, 98,270바이트, 둘 다 | 커밋 본문 |
| PX4 (S1) | 응력 실행이 있는 프로젝트의 Save와 Open; 열응력이 없는 Studio가 그 파일을 엶 | 버전 2, 다이제스트·문서·값 같음; 그 Studio의 문구로 거절, 탭 그대로 | 2, 같음; *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does not run; …*, 그대로 | `model3d_stress_browser.mjs` |
| PX5 (S1, 브라우저) | 고체 역학을 더한 카드 1을 40 µm와 10 µm에서, 실행과 모든 색 선택 | 탭 JS 힙 300 MB 이하; 시간과 기록 크기 기록 | 7.3 MB, 0.62초, 131,502 B; 11.3 MB, 34.3초, 995,020 B | 같은 곳 |
| PX6 (S1) | 1440 × 900과 390 × 844에서 고체 역학, 탄성 재료, Fixed, Roller, Free, 열팽창, 12가지 양마다의 실행 페이지와 프로브의 W12; 키보드만의 W13 | 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음; 포인터 이벤트 0 | 두 크기 모두 통과; 0 | 같은 곳 |
| PX7 (S1) | Compare: 응력 실행 둘(응력 없는 온도 300 K와 310 K); 정상 실행과 응력 실행 | 칸이 `/values`의 쌍 도우미와 같음; 섞인 쌍은 가드 문구로 거절 | 같음; *Compare takes two runs of one kind; Run 3 is heat transfer, Run 2 is thermal stress.* | 같은 곳 |
| E1 (구조) | 카드 1(`physics.solid`로도), E2 막대, 게이지 압력과 체적력을 더한 카드 1을 경로로 | u, σ, 반력의 SHA-256이 보관 메시의 `solve_elasticity3d` 및 `simcase.run`과 같음; 기록이 직접 결과로 쓴 것과 같음 | 4/4 같음; 기록 같음 | `tests/simcase/test_studio_structure3d.py` |
| E2 (구조) | 막대 100 × 10 × 10 mm, E 200 GPa, ν 0.3, 롤러 x0, y0, z0, x1에 표면력 10 MPa, 2.5 mm | u, von Mises 응력, Σ R_x가 닫힌 꼴과 1e-6 안 | 4.07e-14, 1.02e-13, 4.72e-14 (사면체 4,760) | 같음 |
| M1 (고유진동수) | 모드 6의 카드 1(`physics.solid`로도)과 M2 막대를 경로로 | 진동수·모양·잔차의 SHA-256이 보관 메시의 `solve_modes3d` 및 `simcase.run`과 같음; 기록은 E1처럼 | 3/3 같음; 기록 같음 | 같음 |
| N1 (비선형) | 소성(`physics.solid`로도), 대변형(요소 차수 2와 1), 강체 구 접촉 예제, 강체 평면 위 블록, 틈을 둔 두 물체를 경로로 | 결과의 모든 배열을 보관 메시의 `solve_<kind>` 및 `simcase.run`과; CLI의 `fields.npz`(3건); 기록을 직접 결과로 쓴 기록과: 각 배열 최대 성분의 1e-9 이하; 기록 같음 | 7/7, 3/3, 3/3; OpenBLAS Haswell·SkylakeX, 스레드 1에서 0(비트 단위) | `tests/simcase/test_studio_nonlinear3d.py` |
| P2 (소성) | 막대 40 × 10 × 10 mm, σy 250 MPa, H 10 GPa, x1을 0.2 mm 당김, 하중 계수 0.2, 0.6, 1, 0.5 | 모든 단계에서 이선형 단축 법칙과: 등가 소성 변형률, u_x, x0 반력, von Mises 응력: 상대 1e-6 이하(1단계: 1e-12 이하) | 모든 단계에서 성립 | 같음 |
| H2 (대변형) | 블록 20 × 10 × 10 mm, E 3 MPa, ν 0.45, 10단계로 λ = 1.5까지 늘림 | 신장비, J, x0 반력, 단계별 u_x를 균질 신장(brentq)과: 상대 1e-6 이하 | J 1.0350413322 대 1.0350413537(float32 표면); 반력 −107.584305576 N 대 −107.584305576 N | 같음 |
| C3 (접촉) | 강체 평면 위 블록; 틈을 둔 직렬 두 물체, 닫힘과 열림 | 종속 절점 접촉 압력을 E δ / L 및 (d − g0)/(h/E1 + h/E2)와, 그 밖은 0; 틈이 열려 있으면 접촉 없음: 상대 1e-6 이하; 정확히 0 | 정확히 1.0 MPa; 1.3333334e9 Pa(float32) 대 1.3333333e9 Pa; 열림: 모두 0 | 같음 |
| S1–S3, C1, R1–R5 | 하중 단계, 종류의 필드, 공유 보관 메시, 거부 | 단계별 표면이 이력 행과 같음; 끝에만 있는 필드는 다른 단계에서 거부; 삼각형 필드는 사면체 값; 네 실행에 메시 하나; 말·코드·경로: 같음; 적힌 대로 | 모두 성립 | 같음 |
| N1f (기록) | 비선형 기록 fixture 셋을 새 경로 기록과, 각각 저장한 메시에서 풀어(메시 작업의 파일, Linux에서 한 번 만듦; 3D 메셔는 macOS arm64에서 다른 사면체를 만듦) | 풀이 결과 외에는 정확히; float64는 규모의 1e-9 안; float32 배열은 최대 성분의 1e-6 안: 적힌 대로 | OpenBLAS SkylakeX, Haswell, Sandybridge, Nehalem, Prescott에서 3/3(최대 float64 차이 2.8e-14) | `tests/simcase/test_studio_nonlinear3d_fixtures.py` |
| K1–K9 (비선형 화면) | 비선형 모듈, 세션, 복구, 비교를 기록 fixture 셋으로 | 추가 뒤 제거가 문서를 되돌림; 설정 함수가 엔진의 키를 쓰고 이름 있는 말로 거부; 버전 2 다이제스트 같고 이전 Studio가 거부; 표면이 기록의 것; 영어·한국어 말 | 8/8 | `studio_model3d_nonlinear.cjs` |
| B1–B4 (비선형, 브라우저) | 세 예제를 1440 × 900과 390 × 844에서: 모든 양과 모든 하중 단계, 탐침; 거부; 저장과 열기 | 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음, 막대의 단위(Pa, 1 (dimensionless)); 화면의 거부 말; 힙 300 MB 이하; 버전 2와 같은 다이제스트, 이전 Studio가 거부 | Linux Chromium에서 15/15; 실행 1.5–2.7 s; 최대 힙 7.5 MB; 프로젝트 13,682–60,807 B | `tools/studio_browser/model3d_nonlinear_browser.mjs`(로컬) |
| I2–I4 (마찰, 모형) | 마찰 예제, 쌍 μ가 있는 같은 예제, 무니–리블린과 오그던(요소 차수 1로도)을 경로로 | 모든 배열을 보관 메시의 `solve_<kind>` 및 `simcase.run`과; CLI; 기록의 문서와 값: 각 배열 최대 성분의 1e-9 이하 | 6/6, 2/2, 4/4; OpenBLAS Haswell·SkylakeX, 스레드 1에서 0(비트 단위) | `tests/simcase/test_studio_friction_model3d.py` |
| A1–A3 (마찰, 모형) | 강체 평면 위 전단 블록, 고착(문턱의 0.99)과 미끄럼(1.01, 30°), 두 하중 계수; μ 0과 마찰 없음; 무니–리블린과 오그던 1.5 신장 | 상태, 압력, \|t_t\|, \|s\|, u_x를 균일 상태와; 주 신장 법칙: 상대 1e-6 이하 | 성립(float32 표면 답; 고착의 미끄럼 4.5e-21 m 이하) | 같음 |
| F1 (기록) | 마찰, 무니–리블린, 오그던 기록 fixture를 저장 메시에서 | 구조 fixture의 규칙 | OpenBLAS SkylakeX, Haswell, Sandybridge, Nehalem, Prescott에서 3/3(최대 float64 차이 5.2e-14) | `tests/simcase/test_studio_friction_model3d_fixtures.py` |
| K1–K6 (마찰·모형 화면) | 설정 함수, 세션, 그리기를 문서·기록 fixture로 | 제거가 문서를 되돌림; 설정 함수만으로 경로 시험의 문서 넷을 씀(정규 JSON); 이름 있는 말로 거부; 버전 2 다이제스트 같고 저장한 문서가 되읽히며, 이전 Studio가 마찰 기록을 거부하고 모형 기록은 읽음; 기록의 접촉 압력과 상태를 그림 | 6/6 | `studio_model3d_friction_model.cjs` |
| B1–B4 (마찰·모형, 브라우저) | 마찰 예제와 화면에서 정한 무니–리블린·오그던 문서를 1440 × 900과 390 × 844에서: 모든 양과 단계, 탐침; 거부 둘; 저장과 열기 | 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음, 막대의 단위; 저장한 문서가 경로 시험의 것; 힙 300 MB 이하; 버전 2, 같은 다이제스트, 이전 Studio가 마찰 파일을 거부 | Linux Chromium에서 14/14; 실행 0.9–2.6 s; 최대 힙 8.1 MB | `tools/studio_browser/model3d_friction_model_browser.mjs`(로컬) |
| M2 (고유진동수) | 축 막대 100 × 5 × 5 mm, ν 0, ρ 7850 kg/m³, x0 고정, 옆면 롤러, 2.5 mm, 모드 2 | f1은 (2n − 1)c/4L과 5e-3 안, f2는 1e-2 안; 두 모드 모두 축 방향(x 몫 ≥ 0.99); 질량 1e-12 안; 잔차 ≤ 1e-6 | 2.24e-5, 2.01e-4; 1.0, 1.0; 2.2e-16; 6.4e-13, 7.7e-14 (사면체 1,934) | 같음 |
| C1, R1–R11 (구조, 고유진동수) | 구조와 모드 실행의 한 메시; 두 종류의 모든 거부 | 메시 재사용; 거부마다 그 말·코드·경로, 메시 단계 전에는 아무것도 시작 안 함, 그 뒤에는 풀이 없음 | 충족; `mode_count` "six"의 엔진 코드는 등록한 `E-DOMAIN`·`E-CONTRACT`가 아닌 `E-UNIT-UNKNOWN` | 같음 |
| K1–K9 (화면) | 구조·고유진동수 모듈, 세션, 복구, 비교를 경로의 기록으로 | 추가·제거와 전환이 문서를 지킴; 버전 2 다이제스트 같고 이전 Studio는 거부; 표면은 기록의 것; 영어·한국어 말 | 15/15 | `studio_model3d_structure.cjs`, `studio_model3d_modes.cjs` |
| 고정본 (구조, 고유진동수) | 두 기록 고정본을 경로의 기록과, OpenBLAS SkylakeX·Haswell·Sandybridge·Nehalem·Prescott 커널에서 | 키·문자열·정수·문서·메시·메시 배열은 정확히; 풀이 결과는 그 크기의 1e-9 안; float32 풀이 배열은 최대 원소의 1e-6 안(사후, CI 커널이 달랐던 뒤) | 커널 5/5; 최대 9.2e-13, 1.5e-8 | `tests/simcase/test_studio_structure3d_fixtures.py` |
| B1–B4 (화면, 브라우저) | 두 종류의 W12(1440 × 900, 390 × 844)와 W13 키보드만; 카드 1 실행, 모든 색과 모드; Save와 Open; 이전 Studio | 콘솔 오류·CSP 위반 없음, 그려진 캔버스, 가로 스크롤 없음; 포인터 없음; 힙 ≤ 300 MB; 버전 2 같음, 이전 Studio가 거부 | 9/9; 힙 최대 7.4 MB, 7.8 MB; 실행 2.7 s, 0.6 s | `model3d_structure_browser.mjs` |
| W1(a) 모양 | C1, C4, C5, C11과 E2 카드: 메시의 경계·경계면 삼각형마다 표시 면 id가 있고, 그 면의 이름 집합이 같은 h에서 meshloom의 builder 메시에 슬라이스 3의 태그 표를 적용한 독립 표와 같음 | 불일치 0 | 0(삼각형 720, 1614, 1662, 1220, 5658개) | `tests/simcase/test_studio_model3d_shapes_mesh.py` |
| W1(b) 모양 | 같은 다섯: 평면 표시 면마다 float32 이전 pm에서 `vertices[:, axis] == coord`가 정확히 성립 | 평면 밖 꼭짓점 0 | 0(평면 면 8, 6, 0, 0, 8개) | `tests/simcase/test_geometry_display3d.py` |
| W2 모양 | 정확한 넓이에 대한 표시 넓이, s(x) = sin x / x: 직사각형 상대 오차, 원판 (A − A_h)/A ≤ 1 − s(2π/n), 고리 0 ≤ A_h − A ≤ πr²(1 − s(2π/n)), 원통 옆면 (A − A_h)/A ≤ 1 − s(π/n), 구 0 ≤ (A − A_h)/A ≤ max_f (ρ_f/R)²(각각 + 1e-12) | 직사각형 ≤ 1e-6, 각 한계 | 직사각형 0, 원판 4.14e-4, 고리 A의 3.15e-5, 옆면 1.04e-4(n = 126, 한계에 닿음), 구 1.18e-4~4.56e-4(한계 2.24e-4~8.63e-4) | 같은 곳 |
| W18 | h = 0.1에서 `POST /api/model3d/run`으로 푼 E2 카드: e_Q = \|Q_h − Q\|/Q(Q_h는 z1의 반작용), 그리고 Q_h, 노드 T, 반작용을 `build_mesh3d` + `galerkin.solve_steady_heat_3d` 직접 호출과 SHA-256으로 비교 | ≤ 1e-2, 같음 | 7.51e-3(Q_h = 31.75147 W, Q = 31.99159 W, 사면체 23,427개), 같음 | `tests/simcase/test_studio_model3d_shapes_mesh.py` |
| W14(실행) | 서버 쪽 겉면 지도와 z 단면의 시간과 크기 | 기록 | 아래 | `tests/simcase/test_studio_heat3d_run.py`(가장 큰 것은 `OPENPHYSICS_STUDIO_W14=1`) |
| W14 | 사면체 약 48,000개인 카드와 겉면 삼각형 150,000개에서 성능: 메시 응답 시간, 메시 보기 프레임 시간(120 프레임 중앙값), 탭 JS 힙 | 기록, 하드웨어 GL Chromium에서 관문: 힙 300 MB 이하, 프레임 중앙값 33 ms 이하 | 아래 기록, 관문은 **돌리지 않음**(소프트웨어 GL만) | 같음 |

W14는 2026-11-27에 Linux의 headless Chromium 158(Xeon 2.1 GHz, CPU 4개, GPU 없음)에서
기록했습니다. 렌더러가 SwiftShader 위의 ANGLE이었으므로 하드웨어 GL 관문은 돌리지 않았고
통과했다고 하지 않습니다. 삼각형 150,000개 경우는 스크립트가 카드의 표시 삼각형을
개수에 닿을 때까지 넷으로 나누어 만든 메시 응답을 서버 응답 대신 페이지에 주어, 그
크기에서 보기를 잽니다.

| 경우 | 메시 응답 | 클릭부터 메시가 그려질 때까지 | 프레임 중앙값(120) | JS 힙 + 배열 저장소 |
|---|---|---|---|---|
| 카드, 0.375 µm: 사면체 47,047개, 겉면 삼각형 12,411개 | 10 ms, 0.73 MB | 11.5초(메시 포함) | 53 ms | 10.1 MB |
| 겉면 삼각형 150,002개 | 197 ms, 8.9 MB | 1.0초 | 392 ms | 41.1 MB |

작업 자체의 시험은 그 밖에 429 응답, 취소한 작업이 아무것도 남기지 않음(메시, 디렉터리
없음, 결과는 409), 재사용 키가 형상이나 메시 블록이 바뀌면 바뀌고 다른 블록이나 키
순서에는 바뀌지 않음, meshloom이 끝나지 않는 작업(얇은 띠 문서)이 추정의 두 배를 훨씬
넘어서도 메시 중이고 취소 2초 안에 끝남, 작업 중에 끝나는 서버가 자식도 디렉터리도
남기지 않음, 메시 응답(모든 면이 자기 평면에서 메시되고 면과 이름이 표시 응답과 같음)을
확인합니다. platform-install 워크플로가 이 가운데 프로세스 수준 시험(`tests/simcase/test_studio_mesh3d_process.py`, HTTP 클라이언트 없음)을 Linux, macOS, Windows에서 돌립니다.

그 밖의 시험: 단면 윤곽이 평면 위에 있고 면마다 정확한 잘린 길이를 가짐(카드의 평면
네 개, 하나는 via 구멍의 모서리를 따름), 거부 메시지가 엔진의 문구 그대로임, 자원
경로가 자기 파일만 보냄, 순수 도우미(`tests/simcase/studio_model3d.cjs`: 카메라 계약,
조작, 면 고르기, 보이기).

브라우저 검사는 로컬에서 돌립니다(Playwright와 실행 가능한 Chromium 필요, CI 밖). 다만
`model3d_faces_browser.mjs`는 CI가 job `studio-3d-faces-browser`에서 돌립니다([CI가 돌리는 것](../../development.md#ci가-돌리는-것)).
실행 중인 Studio에 대고 돌립니다.

```sh
python -m simcase.studio --no-browser --port 8765 &
node tools/studio_browser/model3d_view_browser.mjs http://127.0.0.1:8765 out-dir
node tools/studio_browser/model3d_mesh_browser.mjs http://127.0.0.1:8765 out-dir-mesh
node tools/studio_browser/model3d_transient_browser.mjs http://127.0.0.1:8765 out-dir-transient [http://127.0.0.1:8766]
node tools/studio_browser/model3d_joule_browser.mjs http://127.0.0.1:8765 out-dir-joule
node tools/studio_browser/model3d_thermoelectric_browser.mjs http://127.0.0.1:8765 out-dir-thermoelectric
node tools/studio_browser/model3d_late_answers_browser.mjs http://127.0.0.1:8765 out-dir-late
```

W14(실행), 2026-11-28 Linux(Xeon 2.1 GHz, CPU 4개)에서 TestClient로 기록:

| 경우 | 실행(메시와 풀이) | 겉면 지도 | z = 505 µm 단면 |
|---|---|---|---|
| 열 카드, 비아 메시 제어 전 40 µm: 사면체 6,774 | 2.1초 | 3 ms, 0.10 MB | 24 ms, 0.05 MB |
| 열 카드, 6.4 µm(추정 586,395, 한도 아래 가장 큼): 사면체 468,472 | 126초 | 13 ms, 1.77 MB | 123 ms, 0.30 MB |

실행 테스트는 프로세스 전 거부(종류가 아님, 읽기의 거부, 추정 한도), 429, 프로세스 없는 보관 메시 재사용(E1의
**Mesh** 뒤에도), 영역 이름으로 거부하는 고정 온도 없는 묶음, 정확한 판과 비교한 탐침(1e-10 K)과 영역 밖 탐침,
값, 내보내기 머리 줄, 기록도 확인합니다. `tests/simcase/test_studio_heat3d_process.py`(platform-install, Linux,
macOS, Windows)는 HTTP 없이 mesh 단계의 실행을 취소합니다.

보관 메시 자체의 확인(`tests/simcase/test_studio_mesh3d_kept.py`, HTTP 없음, 변경 전에 등록): MC8, `t_ox`가
10 µm와 5 µm인 카드 1의 두 문서(둘 다 `stack3d`)를 차례로 메시한 뒤 각각의 Run이 메시 자식 프로세스를 0개
시작함(예전의 이름만 쓰는 키에서는 첫 문서의 Run이 1개 시작); MC9, 구성 요소 이름 두 개 아래의 메시 다섯 개
중 가장 오래전에 쓴 것을 버리고 나머지 네 개의 **Mesh**는 자식 프로세스를 0개, 버린 것은 1개 시작함; MC10,
버린 메시 작업의 결과는 410으로 답함.

## 한계

- 브라우저 복구는 3D 모델의 마지막 사본과 이전 사본 셋까지를 이 브라우저에 보관하며, Library › Continue where you left off에서 제안합니다
  ([브라우저 복구의 3D 모델](workspace.md#브라우저-복구의-3d-모델저장소와-캡처)). 간직할 파일이 필요하면 프로젝트나
  세션을 저장하십시오. **Open in a new tab**으로 연 탭(`/workspace?card=…&fresh=1`)은 브라우저
  복구를 제안하지 않고 쓰지도 않으므로, 그 탭을 연 탭의 복구 기록은 그대로입니다.
- 상자, 슬래브 층, rect·trapezoid·polygon extrude(5단계 slice 1과 2)와 아래 builder 모양만,
  읽기 전용(3D에서 기능 편집 없음). 작업 공간 빌더의 **Add feature**에서 Box, Layers, Extrude, Cylinder, Sphere를 추가할 수 있습니다.
- Studio의 3D 경로(check, display, section, selection, 메시 추정, mesh, run)는 조각이 256개를 넘는 3d
  구성 요소를 읽기 전에 거부합니다. 상자는 1, 슬래브 층은 하나마다 1, 점 n개 polygon의 extrude는 n − 2,
  rect나 trapezoid의 extrude는 2로 셉니다. 원통과 구는 세지 않습니다. geometry 블록은 reader가 버전 1로
  받는 한 셉니다(1과 같은 `version`: `1`, `1.0`, `true`). 거부는
  `geometry.components.<이름>.features`의 `E-DOMAIN`이며, 예를 들면 *component 'c': 257 pieces (boxes,
  slab layers, and extrude profile points minus 2 each); Studio's 3D view takes at most 256 per
  component.*입니다. Python과 명령줄에는 이 한계가 없습니다. 한계 아래에서도 몇 분이 걸릴 수 있습니다:
  슬래브 층이 많고 상자가 많은 구성 요소, 그리고 서로 가로지르는 상자나 extrude(조각마다 다른 여러 조각과
  교차)는 검사에 몇 분이 걸리고, 가로지르는 extrude는 단면 자르기에도 그렇습니다. 2026년 12월 1일 관찰(Intel
  Xeon 2.10 GHz, vCPU 4개, 요청마다 프로세스 하나, 영역 100 × 100 × 5 µm, 요소 크기 1 µm), check / display /
  section 초. 가로지르는 두 열은 같은 날 유휴 머신의 프로세스 하나(FastAPI TestClient)에서 쟀습니다:

  | 조각 | 별 하나 | 나선 하나 | 18점 별 여러 개 | 상자 | 층 32개 + 상자 | 같은 상자 | 같은 별 | 가로지르는 띠 | 가로지르는 막대 |
  |---|---|---|---|---|---|---|---|---|---|
  | 256 | 4.1 / 0.78 / 0.77 | 5.5 / 0.51 / 0.34 | 8.5 / 0.97 / 0.66 | 31.0 / 3.62 / 5.42 | 600 넘음 / 6.59 / 53.9 | 0.45 / 0.21 / 0.21 | 0.22 / 0.10 / 0.09 | check: 528초 뒤에도 답 없음 | — |
  | 128 | 1.06 / 0.25 / 0.22 | 1.50 / 0.19 / 0.14 | 2.22 / 0.30 / 0.25 | 8.22 / 1.36 / 1.52 | 286 / 2.39 / 14.9 | 0.30 / 0.13 / 0.12 | 0.14 / 0.07 / 0.06 | 111.8 / 6.0 / 304.4 | — |
  | 64 | 0.33 / 0.10 / 0.10 | 0.46 / 0.12 / 0.07 | 0.71 / 0.17 / 0.14 | 2.64 / 0.53 / 0.59 | 47.8 / 0.61 / 1.64 | 0.22 / 0.12 / 0.11 | 0.11 / 0.05 / 0.05 | 10.8 / 1.3 / 9.2 | check 398.8 |

  *가로지르는 띠*: 기울어진 점 4개 polygon extrude(각 2조각), 절반은 한 기울기, 절반은 다른 기울기이며 각각이
  다른 기울기의 모든 띠와 교차하고 z 범위는 엇갈립니다. 128조각에서 단면의 302.6초는 셀 142,560개의 구간
  훑기입니다. *가로지르는 막대*: x 방향 상자 32개와 y 방향 32개, 각각이 다른 방향의 모든 막대와 교차.

  층과 상자 묶음에는 extrude가 없고 한계가 없어도 같은 시간이 걸립니다(한계 전 코드에서 64조각 검사
  49.2초, 상자 256개는 그곳에서 28.2초, 여기서 31.0초). 그 시간은 엔진의 메시 추정이며 층 수와 바닥
  모양의 곱으로 늘어납니다. 조각은 그것을 세지 않으므로 이 한계는 그 경우를 막지 않습니다. 가로지르는 막대는 상자뿐이며
  extrude 경로 전 코드에서도 같은 시간이 걸립니다(그곳에서 check 386.4초, 여기서 398.8초). 가로지르는 띠는
  extrude이고 3D 보기는 이번 릴리스부터 extrude를 받으므로, extrude 문서는 이번 릴리스부터 단면의 셀 훑기에
  이릅니다.
- 메시는 meshloom의 것(실험적)이고 품질도 meshloom의 것입니다. 추정은 엔진의 T이며
  실제 개수와 다릅니다(카드: 추정 20,160개, 실제 23,652개). 단계는 Studio가 아는
  것이고, meshloom 안의 진행은 보여 줄 수 없습니다.
- 보관한 메시는 서버 메모리에 있고 서버와 함께 사라집니다. 모델 작업 공간은 아직 메시를
  보여 주지 않습니다.
- 정상 실행의 풀이는 중단할 수 없습니다. 풀이 중 Cancel은 풀이가 돌아오면 결과를 버립니다. 시간 의존 실행과
  [열전](#열전-소자) 실행의 풀이는 Cancel이 끝내는 자식 프로세스입니다. 서버는 최근 성공한 실행 열 개의 메시, 해, 응답을 메모리에 두며,
  이 열 개는 서버의 모든 탭을 합해 셉니다. 시간 의존 실행은 모두 합해 512 MiB 안에서 둡니다. 다른 탭의 실행이
  어떤 기록의 실행을 밀어내면, 그 기록을 보일 때나 그 기록의 단면·탐침이 거부될 때 그렇다고 말하고, 단면, 탐침,
  CSV 내보내기 대신 Recompute를 내놓습니다: *Run 1 is no longer on the server (the server keeps the newest 10
  runs); recompute it to cut, probe or export.* 실행이 밀려날 때 이미 페이지에 있던 Surface (CSV) 링크는 여전히
  404(*no such 3D heat run*)로 답하며, 기록을 다시 보이면 바뀝니다.
- 시간 의존 실행(T1): 실행 하나에 연구 시각 200개, 온도 값 20,000,000개까지; 열원 전체에 창 하나; 연구 시각
  사이의 시각은 없음; Compare는 정상 실행만 받습니다. 보관 바이트 상한 512 MiB는 PX5에서 정했습니다: 카드 실행
  하나가 2.74 MB를, 값 상한의 실행 하나가 약 170 MB를 차지하므로 상한은 끝난 카드 실행 열 개를 모두 또는 값
  상한의 가장 새 실행 세 개를 남깁니다. Study 순서 줄은 연구를 따르지만 카드의 상태 줄은 아직
  *3D steady heat*로 읽힙니다.
- meshloom builder 모양(원통, 구)의 구성 요소는 정확한 복합체가 아니라 표시 모양으로 그립니다. 그린 고리와
  구는 정확한 곡면에서 표시 규칙의 한계(W2) 안에 있고, 메시는 자기 크기 안에서 이를 따릅니다. 곡면 모양 면에서는
  아직 선택을 만들 수 없습니다("Use for → New selection"은 엔진의 문구로 거부하며, builder 경로는 선택이나 경계
  태그를 받지 않음). 경계 이름은 물리 필드에서 씁니다(예: `z0`, `z1`, `via.bottom`의 `prescribed_temperature`).
- `layers` 기능 하나만 가진 구성 요소(E1)는 (Mesh와 Run 모두) `meshine.extrude`로 메시하고
  `evaluate3d`는 거부합니다. 보기는 공개 함수 `simcase.display_complex3d`에서 복합체를
  받으며, 이 함수는 그런 구성 요소에 meshloom 경로가 만들 복합체를 만듭니다.
- 요청마다 서버에서 구성 요소 전체를 평가하고, CPU 면 고르기는 보이는 삼각형을 모두
  봅니다(이 문서들의 수백 개에는 충분함).
- 단면은 한쪽을 지우고 윤곽을 그리며, 잘린 영역은 메우지 않습니다.
- 캔버스는 창 너비 1300 px부터 720 × 504 CSS px, 그보다 좁으면 열 너비에 10:7입니다.
  브라우저 검사는 Linux의 headless Chromium에서 소프트웨어 GL로만 돌렸습니다. 하드웨어
  GL에서 메시 보기의 프레임 시간은 여기서 재지 않았습니다.
