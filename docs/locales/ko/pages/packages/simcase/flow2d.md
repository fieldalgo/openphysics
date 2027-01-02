# 정상 2D 유동 문서(`flow.stokes2d`, `flow.navier_stokes2d`)

[English original](../../../../../packages/simcase/flow2d.md)

`flow.stokes2d`는 버전 1 구성 요소 하나의 재료 영역에서 비압축성 점성 유체의 정상 크리핑(Stokes) 유동을 풉니다.
구성 요소는 `2d`(깊이 1 m당, 구성 요소의 `depth`에 대한 합계 포함) 또는 `axisymmetric`((r, z), 선회 없음, 회전
전체 합계)입니다. 풀이는 Taylor–Hood 삼각형(2차(P2) 속도, 1차(P1) 압력)에서 galerkin의
[`solve_stokes`](../galerkin/stokes.md)입니다. 관성이 없으므로 레이놀즈 수가 1보다 훨씬 작을 때 맞는 모형입니다.
재료에 밀도가 있으면 [관성이 중요한 곳에서](#느린-흐름이-빼는-관성) 실행이 알립니다.

```json
{
  "openphysics": "0.3",
  "name": "Creeping flow past a post in a channel",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "mm", "depth": "40 mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4},
    "background": {"material": "glycerol"},
    "features": [{"name": "post", "type": "circle", "cx": 6, "cy": 2, "r": 0.6, "material": null}]}}},
  "materials": {"glycerol": {"dynamic_viscosity": "1.41 Pa s"}},
  "physics": {"flow": {
    "type": "flow.stokes2d",
    "prescribed_velocity": {
      "bottom": ["0 mm/s", "0 mm/s"], "top": ["0 mm/s", "0 mm/s"], "outer": ["0 mm/s", "0 mm/s"],
      "left": ["1 mm/s", "0 mm/s"]},
    "traction": {"right": ["0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/flow_channel_post.json`이며, `examples/simcase/flow_pipe_axisymmetric.json`은 축대칭 구성 요소의
원통관입니다.

## Navier–Stokes(`flow.navier_stokes2d`)

`flow.navier_stokes2d`는 같은 문서에 `"type": "flow.navier_stokes2d"`와 유체 재료마다 `mass_density`(kg/m³, > 0)를
받아 관성이 있는 정상 유동을 galerkin의 [`solve_navier_stokes`](../galerkin/navier_stokes.md)로 풉니다. Stokes 유동에서
Picard 단계로 시작해 정규화 잔차 1e-10까지 Newton 단계를 밟습니다. 요약에 `newton_residuals`(모든 단계, Picard 먼저)와
`iteration_count`가 더해집니다. 수렴하지 않는 반복은 단계 수와 마지막 잔차를 밝혀 `physics.<n>`의 `E-DOMAIN`으로
거부하며, 레이놀즈 수를 낮추세요. 문서 안에서 낮은 레이놀즈 수부터 이어 푸는 기능은 없습니다.
수렴한 결과는 정상 층류 해입니다. 난류 모형이 없고, 실제 유동이 비정상이거나 난류인 곳에서도 풀이가 수렴할 수
있습니다. 관과 채널에서는 [결과가 레이놀즈 수를 적고 경고합니다](#관과-채널의-레이놀즈-수). 다른 형상에서는
Re = ρUL/μ를 직접 확인하세요.
`examples/simcase/flow_lid_cavity.json`은 Re = ρUL/μ = 100의 뚜껑 구동 공동입니다(요소 L/32, 6단계, 마지막 잔차
7.7e-15). `flow.stokes2d` 문서는 `mass_density`를 쓰지 않는 속성으로 알립니다(`I-UNUSED-PROPERTY`).

## 관과 채널의 레이놀즈 수

곧은 관로를 흐르는 한 유체의 `flow.navier_stokes2d` 결과는 요약에 `duct_flow`를, 로그에 한 줄을 적습니다.

| `shape` | 영역 | 수력 지름 D_h |
|---|---|---|
| `pipe` | r = 0부터인 축대칭, `right`가 벽 | 2 R |
| `annulus` | 축대칭, `left`와 `right`가 벽 | 2 (R_o − R_i) |
| `plane channel` | `2d`, 마주 보는 두 변이 벽 | 2 H |

`pressure_loss`는 유체가 들어오는 끝의 평균 압력에서 다른 끝의 것을 뺀 값이며, 입구 손실이 들어 있습니다. `flow.stokes2d` 문서는
풀이가 밀도를 읽지 않아 `duct_flow`가 없지만, 재료에 `mass_density`가 있으면 같은 경고를 받습니다.

벽은 변 전체가 [0, 0]으로 고정된 변입니다. `mean_speed`는 풀린 유량을 유동 단면적으로 나눈 값이고, `reynolds_number`는
ρ v D_h / μ입니다. **`laminar_limit`인 2300을 넘으면 `simcase validate`와 실행이 `W-LAMINAR-LIMIT`으로 경고합니다.** 한쪽 끝에 고른 속도를 주었으면 풀기 전에 나옵니다. 층류 답이 실제 압력 손실이
아닐 수 있다는 뜻입니다. 아무것도 거부하지 않으며, 경고가 있든 없든 답은 같습니다. 풀이 뒤에 검사 자체가 실패해도 답은 그대로 돌려주고, Reynolds 수 대신 물리 항목의 `W-CHECK-FAILED`가 그렇다고 알립니다. 이 검사를 하는 모든 종류가 그렇고, 잘못 적은 문서는 여전히 풀이 전에 거부합니다. 2300은 Dou(2005,
arXiv:nlin/0501049)가 모은 관의 천이 값(평균 속도와 지름 기준 1760–2300)의 위 끝이며, 뚜렷한 경계가 아닙니다. Patel과
Head(1969, *J. Fluid Mech.* 38, 181–201)는 관에서 2000, 평판 채널에서 1350에서 천이를 보았습니다. 뒤의 것은 평균 속도와
채널의 전폭 2h 기준입니다(Dou의 정의 Re = ρ U L / μ, L = 2h). 수력 지름 4h 기준으로는 2700이므로 평판 채널에서 2300은 조금
일찍 경고합니다. 값은 모든 꼴에 그대로 씁니다. 입구가 흐트러지면 이 값들 아래에서도 난류가 되고, 아주 매끄러우면 훨씬
위에서도 층류로 남습니다.

그 밖의 영역(void 피처, 움직이는 벽, 벽이 없는 변, 서로 다른 두 유체)과 축대칭 구성 요소의 두 판 사이 유동에는 숫자도 경고도
없습니다. `flow.stokes2d` 실행은 풀이가 밀도를 읽지 않아 `duct_flow`가 없습니다. 재료에 `mass_density`가 있으면 문서를 읽을 때
끝에 준 고른 속도로 경고하고, 실행은 아래의 느린 흐름의 관성으로 판정합니다. [3D 유동 문서](flow3d.md#곧은-덕트의-레이놀즈-수)는
원형이나 직사각형 덕트를 살핍니다.

### 층류 한계가 판정하지 않는 것

층류를 푸는 모든 종류는 곧은 관, 환형, 평판 채널이나 3D 덕트이고 안에 다른 것이 없을 때만 이 한계로 판정합니다:
`flow.stokes2d`, `flow.navier_stokes2d`, `flow.stokes3d`, `flow.navier_stokes3d`, 과도 유동, 공액 열전달 종류, 유체–구조 종류,
[`species.transport2d`](species_transport2d.md)의 `flow` 블록, [`flow.particles3d`](tracing3d.md)의 유동입니다. 판정하지 않고
아무 말도 없는 것:

- **안에 무엇이 있는 덕트**(식힐 블록, 계단, 기둥): Reynolds 수가 얼마든 곧은 덕트가 아닙니다.
- **물체 둘레의 흐름**(원기둥, 날개, 바깥 흐름): 덕트가 없습니다. Reynolds 100–200에서 와류를 흘리는 물체 둘레의 과도 흐름은 맞는
  층류이므로, 과도 흐름은 곧은 덕트일 때만 판정합니다.
- **평판 채널의 `flow.mhd2d`**: 자기장이 2300보다 훨씬 위에서도 흐름을 층류로 둘 수 있습니다. 그것은 [덕트 종류](mhd2d.md)만
  Reynolds 수와 Hartmann 수의 비로 판정합니다. 그 범위를 넘는 `flow.mhd2d` 실행은 수렴하지 않고 멈추며, 그 거절 문구는
  Reynolds 수를 적지 않습니다.

판정하지 않는 흐름은 쓰기 전에 마찰계수 식이나 발표된 상관식과 견주거나, 판정되는 덕트로 문제를 좁히십시오.

## 느린 흐름이 빼는 관성

`flow.stokes2d`와 [`flow.stokes3d`](flow3d.md)는 느린 흐름을 풉니다. 무엇을 얼마나 놓치는지는 레이놀즈 수보다 모양에 더 달려 있습니다. 같은 메시의 Navier–Stokes와 비교한 압력 강하의
오차이며, 레이놀즈 수는 입구의 것입니다.

| 모양 | Re 10 | Re 30 | Re 100 |
|---|---|---|---|
| 계단, 갑자기 넓어지는 관 | 6–10 % | 19–27 % | 85–133 % |
| 오리피스, 절반으로 좁아지는 관 | 7–9 % | 19–29 % | 44–62 % |
| 굽은 관, 턱, 기둥 | 1 % 이하 | 2–5 % | 7–25 % |
| 곧은 채널, 고른 입구, 간격의 10배 길이 | 1 % | 4 % | 11 % |
| 곧은 채널, 발달한 입구, 간격의 10배 길이 | 0.1 % | 0.4 % | 0.8 % |

**재료에 `mass_density`가 있으면 실행이 풀린 장에서 이것을 판단해 `W-CREEPING-INERTIA`로 경고합니다.** 다시 푸는 것은 없고 결과도 바뀌지 않습니다. 경고가 나오면 압력 강하가 약 1 % 넘게
틀렸을 가능성이 크고, 속도가 커질수록 더 틀립니다. 양 끝에 응력을 준 흐름에서는 유량이 그렇습니다. 같은 `mass_density`를 읽는 `flow.navier_stokes2d`나 `flow.navier_stokes3d`를 쓰십시오. 레이놀즈 수가
높으면 그 정상 층류 해가 수렴하지 않거나 실제 흐름이 아닐 수 있습니다.

요약의 `inertia_check`에 `number`와 그 `limit` 0.0447, 그리고 둘 중 큰 쪽이 쓰이는 두 부분이 있습니다.

- `first_order`: 입구에서 출구까지 흐름이 얻는 운동 에너지를 마찰로 나눈 값. 견인력을 준 면으로 유체가 들어오면, 고른 분포에서부터 끌어올리는 에너지도 셉니다.
- `second_order`: 흐름 전체의 관성을 마찰로 나눈 값의 제곱. 양 끝이 같은 굽은 관이나 기둥 뒤에서는 이것만 남습니다.

응력 없는 출구 바로 앞은 벽이 곧으면 셈에서 뺍니다. 느린 흐름은 그런 끝에서 분포가 바뀌지만 실제 흐름은 바뀌지 않기 때문입니다.

**한계를 시험한 범위.** 모양 17가지로 한계를 정한 뒤 2D, 축대칭, 3D의 다른 모양 12가지, 흐름 183개를 Navier–Stokes와 비교했습니다. 5 % 넘게 틀린 것 가운데 조용한 것은 없었고, 1 % 미만으로 틀린 것에
경고한 것도 없었습니다. 그 사이 38개 중에서는 10개에 경고했습니다. 간격의 두 배쯤보다 짧은 덕트에서는 1 % 아래에서도 경고할 수 있습니다.
부호가 반대인 두 오차가 우연히 상쇄되는 곳에서도 경고할 수 있습니다.

**판단하지 않는 경우.** 까닭을 `inertia_check`(`"judged": false`)와 로그에 적습니다. 관성이 작다는 뜻이 아닙니다.

- 재료에 `mass_density`가 없거나 유체가 둘 이상일 때
- 평평한 면 하나씩인 입구 하나와 출구 하나가 아닌 흐름: 움직이는 뚜껑이나 벽, 여러 출구, 열린 변
- 개구부의 일부에만 속도를 지정했을 때, 체적력이 있을 때

이런 까닭이 아니라 검사 자체의 오류로 실패해도 판단하지 않으며, `W-CHECK-FAILED`가 그렇다고 알립니다. 결과는 그대로입니다.

최고 속도는 판단하지 않습니다. 시험한 숫자 가운데 그 오차를 가려낸 것이 없었습니다. [`species.transport2d`](species_transport2d.md)의
`flow` 블록과 [`flow.particles3d`](tracing3d.md)의 `"stokes"` 유동도 같은 방식으로 판단합니다. 느린 흐름을 쓸 수 있는
`thermal.conjugate2d`, `thermal.conjugate3d`에는 이 검사가 없습니다.

## 공유 모서리: `prescribed_velocity`의 순서가 정함

이 규칙은 점 하나를 공유할 때의 것입니다. 옆변과 그 위의 선택처럼 메시 변 전체를 공유하는 두 이름은 그 변에 같은 속도를 주어야 하며, 다르면
거부합니다. 속도를 지정한 변의 견인력은 효과가 없으므로 역시 거부합니다.

**두 `prescribed_velocity` 이름이 함께 갖는 점은 문서에 먼저 적힌 이름의 값을 받습니다.** 입구가 벽과 만나는
모서리, 움직이는 뚜껑의 위 두 모서리가 그런 점입니다. galerkin은 한 점의 두 값을 거부하므로, 이 규칙이 없으면 벽 옆
입구를 쓸 수 없습니다. 벽을 먼저 적으세요.

```json
"prescribed_velocity": {
  "left": ["0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0 m/s"],
  "top": ["1 mm/s", "0 mm/s"]
}
```

이 경우 뚜껑의 두 모서리는 멈춰 있고(`[0, 0]`) 나머지 뚜껑은 1 mm/s로 움직입니다. `top`을 먼저 적으면 모서리도
뚜껑과 함께 움직입니다. 요약의 `corner_points_taken_from`은 이름마다 다른 이름의 값을 받은 점 수를 적습니다
(`{"top": {"left": 1, "right": 1}}`). simcase가 JSON 객체를 읽고 쓸 때(`model.json` 포함) 키 순서는 유지됩니다.

**벽 옆의 입구도 적은 유량을 그대로 흘립니다.** 모서리 점이 멈춰 있어 이차 속도가 입구의 마지막 요소를 지나며 0으로
떨어지고, 그것만으로 관은 유량의 h/(3R), 채널은 벽마다 h/(6H)를 잃습니다(h는 그 요소의 변 길이. 지름 10 mm 관의
0.8 mm 요소에서 4.2 %). 그래서 그 변이 v A 가운데 자기 몫을 흘리도록 변 중점의 속도를 법선 방향으로만 올립니다. 평면
구성 요소에서는 1.25 v, 2πr 측도에서는 조금 더 큽니다. 장에도 그 값이 보입니다. 모서리에서 지정한 법선 속도가 이미 벽의
것과 같으면 아무것도 바꾸지 않으며, 뚜껑 구동 유동의 답은 비트까지 전과 같습니다.

요약의 `prescribed_flow`는 속도에 알짜 유량이 있는 이름마다 바깥 방향의 요청 유량(`requested`)과 실제 유량(`actual`), 바꾼 점의
수(`corrected_points`)를 적습니다. 변 하나가 입구 전체이거나 바꿀 양이 지정한 속도의 절반을 넘으면 적은 값을 그대로
둡니다(`uncorrected_points`). 그래서 실제 유량이 1 % 넘게 다르면 실행이 `W-PRESCRIBED-FLOW` 경고를 더합니다. `mesh.element_size`를
줄이세요.

벽으로 새는 유량은 `prescribed_flow`에 나오지 않습니다. 입구를 벽보다 먼저 적고 속도가 벽과 나란하지 않으면, 벽의 모서리 점이
입구와 함께 움직여 그곳에서 유체가 벽을 지나갑니다. 높이 4 mm 채널의 0.8 mm 요소에서 속도가 (1, 0.5) mm/s이면 벽마다 입구
유량의 1.6 %입니다. 가장 큰 지정 유량의 1 %를 넘게 새면 그 벽에
`W-PRESCRIBED-FLOW` 경고를 더합니다. 벽을 먼저 적으세요.

[3D 유동 문서](flow3d.md)는 대신 입구 전체에 비율 하나를 곱합니다.

## 입력

- **형상**: 버전 1 구성 요소 하나, `2d` 또는 `axisymmetric`, 배경 재료(유체) 필수. 빈 공간 피처(`material: null`)는
  장애물이고 그 경계 이름은 `outer`입니다. 메시는 열 문서의 영역 메시입니다(`mesh.element_size`, `minimum_angle`,
  `controls`).
- **재료**: 영역마다 `dynamic_viscosity`(Pa s, > 0).
- **`prescribed_velocity`**(이름 하나 이상): `{경계: 벡터}`, 상수 `[x, y]`(축대칭 구성 요소에서는 `[r, z]`), 역학
  벡터 꼴 `["1 mm/s", "0 mm/s"]` 또는 `{"unit": "mm/s", "values": [1, 0]}`. 벽은 `[0, 0]`입니다. 입구에는 상수 대신
  [속도 분포](#속도-분포)를 줄 수 있습니다.
- **`traction`**: `{경계: 벡터}`, Pa, 바깥 법선 `n`에 대한 `sigma n`, 상수. 곧은 경계의 압력 출구는 `-p n`을 성분으로
  적습니다(`right`에서 `p = 2 Pa`이면 `["-2 Pa", "0 Pa"]`). 옆변과 그 위의 선택처럼 메시 변을 공유하는 경계에 함께 줄 수 없습니다.
  압력만 준 끝 옆에서는 발달한(푸아죄유) 흐름이 되지 않습니다. 발달한 흐름은 그 끝에 점성 전단 응력 μ ∂u/∂n도
  있는데, 끝을 가로질러 달라지므로 상수 견인으로 적을 수 없습니다. 그런 끝 근처에서는 흐름이 휘니, 관심 영역을
  끝에서 떨어뜨리려면 채널을 길게 하세요.
- **`body_force_density`**: 상수 벡터, N/m³.
- 경계 이름은 영역의 변, `boundary_tags` 태그, `outer`, 바깥 경계 선택입니다. 어느 키에도 없는 경계는 **응력 없음**
  (견인 0)이라 유체가 통과할 수 있으며, 각각 `physics.<n>.traction.<경계>`의 `I-DEFAULT-BOUNDARY`로 알립니다. 장애물
  경계는 벽으로 적으세요.
- 축대칭 구성 요소의 대칭축은 경계가 아닙니다. galerkin이 그곳에 `u_r = 0`을 두며, 이름 `axis`는 거부합니다.
- 축을 뺀 모든 바깥 경계에 속도가 지정되면 압력 평균이 0입니다(축대칭은 2πr 측도). 아니면 응력 없음·견인 경계가
  압력을 정합니다. 요약의 `pressure_gauge`가 어느 쪽인지 말합니다.

## 속도 분포

`prescribed_velocity`의 이름은 상수 벡터 대신 경계를 따라 바뀌는 분포를 가질 수 있습니다. 받는 문서는 `flow.stokes2d`,
`flow.navier_stokes2d`, [`flow.transient_navier_stokes2d`](transient_flow.md), [`fsi.steady2d`와 `fsi.transient2d`](fsi2d.md),
그리고 [`thermal.conjugate2d`](conjugate_heat.md), [`thermal.buoyant2d`](buoyant_flow.md),
[`thermal.transient_buoyant2d`](transient_buoyant_flow.md)(시간에 대해 일정), [`species.transport2d`](species_transport2d.md)의 `flow` 블록입니다. 3D 문서는 상수만 받습니다.

```json
"left": {"profile": "fully_developed", "mean_velocity": ["0.2 m/s", "0 m/s"]}
```

```json
"left": {"profile": "table",
         "position": [["0 m", "0 m"], ["0 m", "0.1 m"], ["0 m", "0.41 m"]],
         "values": [["0 m/s", "0 m/s"], ["0.2 m/s", "0 m/s"], ["0 m/s", "0 m/s"]]}
```

- **`fully_developed`**는 두 벽 사이에서 다 발달한 층류입니다. `mean_velocity`는 단면 평균이며 최댓값이 아닙니다.

  | 단면 | 속도 | 최댓값 |
  |---|---|---|
  | 평면 채널 | 6 V s (1 − s), s는 가로질러 0에서 1 | 1.5 V |
  | 관(축대칭, 축에 닿음) | 2 V (1 − (r/R)²) | 2 V |
  | 고리(축대칭) | 정확한 로그 분포 | 약 1.5 V |

  과도 문서에서는 `mean_velocity`도 다른 속도처럼 시간표를 가질 수 있습니다. 분포의 모양은 그대로입니다.
- **`table`**은 경계 위 점의 속도이며, 점 사이는 직선이고 시간에 따라 바뀌지 않습니다. 점은 경계의 양 끝을 포함하고 한
  방향으로 늘어서야 합니다. 어느 방향이든 됩니다.
- **경계는 유체의 끊기지 않은 곧은 한 토막**이어야 합니다. 꺾이거나 끊긴 입구는 토막마다 이름을 주세요.
- **발달한 분포의 끝은 벽입니다.** 두 끝은 속도가 `[0, 0]`인 경계, 고체, 대칭축 가운데 하나에 있어야 합니다. 열린 경계,
  움직이는 벽, 다른 입구에서 끝나면 거부합니다. 발달한 분포는 거기서 0이지만 실제 유동은 0이 아니기 때문입니다. 그런
  입구는 표로 적으세요. 비스듬한 유입도 표로 적습니다. `mean_velocity`는 경계에 수직이어야 합니다. 평면 문서에는 대칭 변이나 미끄럼 벽이 없으므로 채널의 절반도 이 분포로 적을 수 없습니다.
- **유량:** `flow`와 `fsi` 문서의 요약에서 `prescribed_flow`의 `requested`는 분포의 정확한 유량입니다. 채널과 관의 분포는 어떤 메시에서도 정확히
  흐릅니다. 고리와 표는 메시의 점 사이를 보간하며, 1 % 넘게 다르면 `W-PRESCRIBED-FLOW`를 더합니다.
- 벽에서 0인 분포는 이름의 순서와 무관합니다. 벽에서 0이 아닌 표는
  [공유 모서리의 규칙](#공유-모서리-prescribed_velocity의-순서가-정함)을 따릅니다.
- 수식, 시간에 따라 바뀌는 표, 굽은 입구는 제공하지 않습니다. [Studio](workspace.md#2d-물리)는 이런 문서를 열고 보이고
  실행하지만, 분포를 고치는 입력란은 없습니다.

측정 결과(2026-12-23, 코드보다 먼저 등록. `tests/simcase/test_velocity_profile.py`):

| 점검 | 기준 | 측정 |
|---|---|---|
| 양 끝이 발달한 평면 채널과 관, Stokes와 Re 100, 고른 메시와 고르지 않은 메시 | 속도가 최댓값의 1e-9 안, 압력 기울기가 12 μV/H², 8 μV/R²과 1e-8 안 | 충족(채널에서 3e-15) |
| 고리, 반지름 0.5와 1, 메시 셋 | L2 차수 2.7 이상, 셋째에서 1e-4 이하, 기울기 1e-3 안 | 충족: 3.10과 2.96, 1.2e-5 |
| 유량: `requested`와 적분, `actual`과 `requested` | 1e-12, 1e-9(고리 1e-4) | 충족 |
| 발달한 분포를 입구의 점마다 적은 표, 두 방향 | 발달한 분포의 답과 1e-12 안, 같은 바이트 | 충족 |
| 시간에 따라 바뀌는 평균, 일정하게 둔 평균 | 모든 시각의 유량 1e-9 안, 정상 답 1e-6 안 | 충족 |
| FSI1을 [문서로](fsi2d.md#검증) | 공개값의 기준 안 | 충족 |
| 다른 단위, 레이놀즈 수가 같은 상사 채널 | 같은 바이트, 1e-12 | 충족 |
| 여덟 종류의 예제 문서 | 전과 같은 바이트 | 충족 |
| `thermal.conjugate2d`, 중력 없는 `thermal.buoyant2d`, `species.transport2d`의 유동 | `flow.navier_stokes2d`와 1e-9 안 | 충족 |
| 농도가 다른 벽 옆의 화학종 입구 | 유입 c V H와 균형이 1e-9 안, 순서를 바꿔도 같은 바이트 | 충족 |
| 넣은 결함 다섯 | 저마다 시험 하나를 실패시킴 | 처음에는 넷. 표를 가장 가까운 점으로 읽는 결함이 지나가 시험을 더함(사후) |

## 예제: 관의 압력 손실

```json
{
  "openphysics": "0.3",
  "name": "Water in a 10 mm pipe, 0.05 m/s",
  "geometry": {"version": 1, "components": {"pipe": {
    "dimension": "axisymmetric", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 500},
    "background": {"material": "water"}}}},
  "materials": {"water": {"dynamic_viscosity": "1.002e-3 Pa s", "mass_density": "998 kg/m^3"}},
  "physics": {"flow": {
    "type": "flow.navier_stokes2d",
    "prescribed_velocity": {"right": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0.05 m/s"]},
    "traction": {"top": ["0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.8 mm"}
}
```

이것은 `examples/simcase/flow_pipe_pressure_loss.json`입니다. `python -m simcase example flow_pipe_pressure_loss -o pipe.json`과
`python -m simcase run pipe.json`을 실행하면 `pressure loss between the ends of the pipe: 9.63301 Pa`가 찍히고, 관을 따라 발달하는 유동이 나옵니다. 1 m당 손실은
양 끝에서 떨어진 곳의 압력에서 구하고, Hagen–Poiseuille 식 128 μ Q / (π D⁴)과 비교합니다.

```python
import json, math
import numpy as np
f = np.load("pipe_results/fields.npz")
summary = json.load(open("pipe_results/summary.json"))
z, p = f["node_coordinates"][:, 1], f["pressure"]
mean = lambda at: p[abs(z - at) < 1e-3].mean()                       # the pressure is uniform across a developed pipe
slope = (mean(0.35) - mean(0.45)) / 0.10                             # Pa/m, away from both ends
flow = summary["volumetric_flow_rate"]["top"]["value"]               # m^3/s
print("pressure loss", slope, "Pa/m; Hagen-Poiseuille", 128 * 1.002e-3 * flow / (math.pi * 0.010**4), "Pa/m")
print("flow over the inlet's v A", flow / (0.05 * math.pi * 0.005**2))
```

```text
pressure loss 16.098789173331333 Pa/m; Hagen-Poiseuille 16.032000000000004 Pa/m
flow over the inlet's v A 1.0
```

- **유량은 v A입니다.** 입구의 모서리 점은 벽이 멈춰 두지만 유량은 그대로입니다. [공유
  모서리](#공유-모서리-prescribed_velocity의-순서가-정함)를 보세요. 두 수의 마지막 자리는 컴퓨터에 따라 다를 수 있습니다.
- **기울기가 Hagen–Poiseuille보다 0.4 % 큽니다.** 그곳에서 유동이 아직 조금 발달하는 중이기 때문입니다. 층류 분포가
  발달하는 데는 약 0.06 Re D, 여기서는 0.3 m가 필요합니다.
- **전체 압력 강하**(여기서는 9.63 Pa)**는** 기울기 곱하기 길이보다 입구 손실만큼 큽니다. 입구에서는 속도 분포가 발달하기 때문입니다.
  입구 모서리의 메시를 줄이면 0.4 mm에서 9.70 Pa, 0.25 mm에서 9.75 Pa로 조금 오릅니다.
- **층류에만 맞습니다.** 요약이 풀린 유동의 Re = ρ v D / μ를 적습니다(`duct_flow`, 여기서는 498). 약 2300을
  넘으면 실제 관 유동은 난류지만, 풀이는 층류로 수렴하고 `W-LAMINAR-LIMIT` 경고를 더합니다. 1 m/s(Re 9960)에서
  길이 1 m인 이 관은 두 끝의 평균 압력 사이에서 750 Pa를 잃는데, Blasius 마찰 계수로는 1580 Pa입니다.
  그 범위에서는 마찰 계수 식을 쓰세요. [Spalart–Allmaras 풀이](../galerkin/rans.md)는 실험 단계이고 평면 전용입니다.

## 얕은 통로: 2D에는 바닥과 천장이 없습니다

**`depth`는 합계에 곱하기만 합니다.** 위에서 본 통로에는 옆벽만 있고 바닥과 천장이 없어서, `depth`가 아무리 작아도 그 마찰은
들어가지 않습니다. 폭 200 µm, 깊이 50 µm, 길이 20 mm인 미세 통로에 물을 1분에 10 µL 보내려면 1,899 Pa가 듭니다(직사각형 관의 정확한
급수). 위에서 보고 그려 `"depth": "50 um"`을 적으면 유량은 맞고 압력은 103 Pa로 나옵니다.

바닥과 천장이 압력 손실을 10 % 넘게 키울 때 `W-SHALLOW-DEPTH`가 알립니다. 곧은 통로라면 깊이가 폭의 약 7배 이하일 때입니다.
몇 배인지도 말하며, 여기서는 19배입니다. 이렇게 하십시오.

- **위아래가 막힌 통로**: 3D로 푸십시오. [`flow_duct_stokes3d.json`](../../../../../../examples/simcase/flow_duct_stokes3d.json)에서
  `length_unit`을 `um`으로, 단면을 200 × 50으로, 길이와 층의 `thickness`를 400으로, 입구 속도를 16.667 mm/s(유량 ÷ 넓이)로,
  `element_size`를 16 µm로 바꿉니다. 0.14–0.35 mm 사이에서 압력이 1 mm마다 95 Pa, 20 mm이면 1,900 Pa 떨어집니다. 가장 큰 압력과 실행의 `pressure_loss`에는 입구가 들어 있으니 이 기울기를 읽으십시오.
- **깊이보다 훨씬 넓은 통로**: 옆에서 본 모습을 그려 2D의 폭이 틈이 되게 하십시오. 이 통로에서는 1,600 Pa로, 16 % 낮습니다.
- **위아래가 트였거나 긴 것의 한 단면**: `"depth": null`로 쓰십시오.

배수는 풀린 2D 유동에서 구합니다. 그 속도가 이 깊이의 틈에서 받을 마찰을 유동 자신의 마찰과 견준 것입니다. 길고 곧은 통로에서는 정확합니다. 기둥, 좁은 목,
꺾임, 갈라짐, 막다른 홈이 있는 통로 10가지(대부분 두 깊이)에서 3D 값(점성 소산의 비)의 0.99–1.13배였습니다. 느린 유동에서만 견준 값입니다. 마찰만 견주므로, 관성이 압력의 일부를
차지하는 빠른 유동에서는 실제보다 크게 말할 수 있습니다. 물체 둘레나 판 하나 위의 트인 유동에는 알리지 않습니다.

## 모서리 삼각형은 나눕니다

세 꼭짓점이 모두 속도 지정 경계 위인 삼각형에서는 Taylor–Hood가 inf-sup 안정성을 잃으므로 galerkin이 그 삼각형을
거부합니다. 메시기는 두 지정 경계가 만나는 곳(입구와 벽)과 요소 한 층 두께의 채널에서 그런 삼각형을 만듭니다. 이
단계가 없을 때, 배포 문서를 1 mm에서 0.2 mm까지 요소 크기 10가지로 풀면 원통관 10개 중 6개, 채널 10개 중 9개를
풀이기가 거부했습니다. 그래서 풀기 전에 그런 삼각형을 무게중심에서 셋으로 나눕니다. 새 절점은 내부이며 속도 지정이
없고, 삼각형은 영역을 유지하며, 경계는 바뀌지 않습니다. **저장된 메시(`node_coordinates`, `triangles`,
`triangle_regions`)는 나눈 메시입니다.** 요약의 `split_corner_triangles`가 개수입니다(배포 문서에서 0–2). 나눔은
결정적이며 이 풀이에서만 씁니다. 다른 종류가 읽는 문서의 영역 메시는 바뀌지 않습니다.

## 거부

풀이 전: `prescribed_velocity` 없음(`E-KEY-MISSING`), 모르는 경계 이름(`E-SELECTION-UNKNOWN`), 대칭축, 성분이 정확히
둘이 아닌 벡터(`E-VALUE-FORM`), 두 키에 함께 있는 이름, 0 이하(`E-DOMAIN`)이거나 없는(`E-PROPERTY-MISSING`) 점성,
배경 재료 없음, 평면 형상 블록, `{"type": "single"}`이 아닌 연구, `results.plots`. 메시 뒤: galerkin 자체 거부를
`physics.<n>`의 `E-CONTRACT`로 그 문장 그대로(모든 곳이 지정된 경계의 0 아닌 알짜 유량, 끊긴 메시).
[속도 분포](#속도-분포)의 빠지거나 모르거나 개수가 다른 값은 풀이 전에 그 키에서 거부합니다. 경계가 꺾이거나 끊긴 분포, 끝이 벽이
아닌 분포, 경계를 가로지르지 않는 분포, 점이 경계를 벗어난 분포는 메시 뒤에 그 이름에서 거부합니다(`E-CONTRACT`).

## 한 번 메시하고 그 위에서 풀기(Python)

`simcase.flow2d_mesh(doc)`는 `run`이 만드는 영역 메시(모서리 분할 전)와 `{영역: 재료}`를 `(mesh, {region: material})`로
돌려주고, `simcase.solve_flow2d(doc, meshed)`는 그 위에서 풉니다: 모서리 분할, galerkin 풀이, 결과가 `run`의 배열과
비트 단위로 같습니다(`tests/simcase/test_flow2d_exports.py`). 메시 변이 없는 경계 이름은 `run`처럼 둘 다 거부합니다.

## 결과

`result_format` `flow.stokes2d-result-v1` 또는 `flow.navier_stokes2d-result-v1`, `field_layout` `flow2d-taylor-hood-p2p1-v1`(평면) 또는
`flow-axisymmetric-taylor-hood-p2p1-v1`. `fields.npz`:

| 배열 | 모양 | 단위 / 뜻 |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y) 또는 (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | 연결; 영역 색인(요약의 `region_names`) |
| `edges` | (E, 2) | P2 변 중점의 절점 쌍 |
| `velocity` | (N + E, 2) | m/s, 절점 다음 `edges`의 중점 |
| `pressure` | (N,) | Pa, 절점 |
| `pressure_error_estimate` | (N,) | Pa, `pressure`의 추정 오차([압력의 오차](../galerkin/stokes.md#압력의-오차)). 아래 경고가 있을 때만 저장 |

요약에는 `pressure_gauge`, `corner_points_taken_from`, `split_corner_triangles`, `prescribed_flow`, 최소·최대 압력, `maximum_pressure_error_estimate`(Pa. 어느 영역이나 반력에 견주어 너무 크면 실행이 `W-PRESSURE-UNCERTAIN`을 더함), 경계 태그마다 바깥
체적 유량(`volumetric_flow_rate_per_depth` m²/s와 깊이에 대한 `volumetric_flow_rate`; 축대칭은 회전 전체 m³/s),
속도 지정 이름마다 벽 전단 응력의 최소·최대(`wall_shear_stress_range`, Pa. 벽을 옆면으로 부르든 선택으로 부르든 부호가 같습니다.
2026-12-23에 바로잡기 전에는 선택으로 부른 벽의 부호가 변마다 다를 수 있었습니다), 점성 소산, [관과 채널](#관과-채널의-레이놀즈-수)의
`duct_flow`, 축대칭이면 지정 이름별 축 방향 `reaction_force`가 더해집니다. Studio는 이 문서를
[2D 물리](workspace.md#2d-물리) 화면에서 실행합니다(고치기, 실행, 취소, 장 지도, 화살표, 유선, 경계 유량과 힘). `export_fields`는 배치를 이름으로 거부합니다.

**`I-CORNER-MAXIMA`: 최대 압력과 벽 전단 응력이 메시와 함께 커집니다.** 벽 옆의 입구나 움직이는 덮개처럼 서로 다른 속도를 준 두 경계가 만나는 모서리에서는
정확한 응력이 모서리까지 거리의 역수로 커지고 한계가 없습니다. 그래서 요약의 최대·최소 압력과 벽 전단 응력은 마지막 요소의 값이고, 메시를 줄일 때마다
커집니다. `flow_channel_post`의 최대 압력은 요소 0.5, 0.25, 0.125 mm에서 60, 75, 126 Pa입니다. 긴 채널에서는 채널 자체의 압력 손실이 최대 압력의 대부분이라 덜 커집니다(검토에서 길이가 높이의 60배일 때 절반마다 7~10 %). 그 모서리에서 만나는 벽이 받는 힘과 점성 소산도 요소를 절반으로
줄일 때마다 몇 %씩 커집니다. 유량이나, 모서리에서 떨어진 곳의 압력과 전단 응력을 읽으십시오. 안내는 모서리의 이름을 말하며,
[`flow.stokes3d`와 `flow.navier_stokes3d`](flow3d.md), [과도 종류](transient_flow.md)(어느 출력 시각에든 속도가 다를 때), `flow.particles3d`, [`flow.mhd2d`](mhd2d.md), [`species.transport2d`](species_transport2d.md)의 `flow` 블록에서도 나옵니다.
극값이 메시에 달린 모서리가 둘 더 있지만 거기서는 이 안내가 없습니다. 벽과 열린 끝이 만나는 곳, 그리고 계단의 끝처럼 유동 쪽으로 튀어나온 벽 모서리입니다
(검토에서 잰 계단 채널의 최소 압력은 0.25 mm에서 0.031 mm로 줄일 때 -0.010에서 -0.161 Pa로 바뀌었습니다).

## 검증(2026-12-15)

구현 전에 등록했고 모서리 나눔은 덧붙임으로 등록했습니다. `tests/simcase/test_flow2d_stokes.py`.

| 검사 | 결과 |
|---|---|
| F1: `run`과, `run`이 넘긴 메시에서 시험 자체 인자·모서리 콜백으로 galerkin을 직접 부른 결과; 속도·압력 SHA-256 | 같음: 채널, 원통관(2026-12-23부터 시험 자체 인자에 입구 보정이 들어감) |
| F2: P2–P1이 정확히 담는 닫힌 해, 각 척도의 1e-10: 양끝 견인 ±μU/H인 평면 Couette(속도, 압력, 유량 UH/2, 벽 전단 μU/H); 정수압 상자, 평면·축대칭(평균 0 압력 −ρg(y − ȳ)); 축대칭 강체 이동; 움직이는 뚜껑에서 키 순서 | 충족 |
| F3: 위 거부 각각(풀이 전 것은 엔진 호출 없음); 닫힌 경계의 0 아닌 알짜 유량, 실제 입력 | 충족 |
| F4: Studio 경로와 VTU 내보내기가 위처럼 거부 | 충족(2026-12-15; 2026-12-22부터 Studio는 2D 물리 화면에서 이 문서를 실행) |
| F5: 배포 문서 둘 × 크기 10가지 모두 풀림; 개수가 시험 자체 셈과 같음; 남은 것 없음; 영역 면적 1e-12 유지; 나눈 삼각형 16개인 메시에서 Couette 정확 | 충족; 개수 채널 2, 1, 2, 0, 2, 2, 2, 2, 2, 2, 원통관 0, 1, 1, 0, 1, 1, 1, 0, 0, 1(1 mm → 0.2 mm) |

Navier–Stokes 형식(`tests/simcase/test_flow2d_navier_stokes.py`): 기둥 기준 Re 12의 물 채널 F1 비트 일치(충족);
Re 100 평면 Couette 1e-10 정확(충족); `mass_density` 없음·0·음수 거부, 대역 엔진의 미수렴 반복을 `physics.<n>`에서
거부(충족). 기록(실행 전 기대): R1 Re 100 뚜껑 공동, 수직 중심선의 u/U 최솟값 −0.21404(y/L = 0.458), Ghia, Ghia & Shin
(1982) −0.21090(0.4531)과 1.5 %(기대 2 % 안); R2 공동·채널 모두 비선형 6단계, 마지막 잔차 7.7e-15, 6.6e-15.

입구 유량 보정(2026-12-23, 구현 전에 등록. `tests/simcase/test_flow2d_prescribed_flow.py`):

| 검사 | 결과 |
|---|---|
| Q1: 풀린 유량이 v A와 1e-12 안에서 같음. 관과 채널, 요소 크기 셋, 두 형식 | 충족 |
| Q2: Stokes 유동에서 입구로부터 지름의 3배 넘게 떨어진 곳의 압력 기울기가 v A의 Poiseuille 값과 1e-4 안에서 같음, 요소 크기 셋 | **등록, 미충족**(첫 측정): 채널 1.6 mm에서 1.2e-4, 나머지는 모두 충족. 구간이 출구 1 H 앞에서 끝났고, 응력 없는 출구가 그 근처의 흐름을 휘게 합니다. 사후 측정으로 채널을 늘려 구간을 출구 2 H 앞에서 끝내면 1.5e-8입니다 |
| Q3: 발달하는 Navier–Stokes 채널의 하류 기울기 변화가 요소를 반으로 줄일 때마다 절반 이하, 마지막 변화 1 % 미만 | 첫 단계에서 **등록, 미충족**. 메시 생성기가 다듬는 동안에도 삼각형을 Delaunay로 유지하게 된 뒤의 값입니다: 1, 0.5, 0.25, 0.125 mm에서 21.452, 21.327, 21.140, 21.081 Pa/m, 변화 0.125, 0.187, 0.059. 1 mm 메시가 전보다 극한값에 가까워 그 변화가 작습니다. 0.5 mm부터는 기준이 성립합니다. 전의 메시에서는 충족했습니다: 21.804, 21.329, 21.139, 21.080 Pa/m |
| Q4: 뚜껑 구동 유동은 어느 이름이 먼저든 모서리 규칙만 쓴 답과 비트까지 같음 | 충족 |
| Q5: 벽에서 이미 0인 포물선은 정확히 0만큼 바뀜(함수 `boundary_values`) | 충족 |
| Q6: 입구가 요소 하나이거나 바꿀 양이 절반을 넘으면 적은 값을 그대로 두고, 1 %를 넘으면 경고 | 충족 |

함께 확인: JSON 왕복(`model.json` 포함)이 키 순서, 모서리 수, 결과를 비트까지 유지; 나눔이 영역 메시를 나누지 않은
채로 둠; 두 번 실행해도 같은 나눈 메시.

## 한계

- 정상 유동만([과도](transient_flow.md) 유동은 따로 있음). 경계를 따라 바뀔 수 있는 것은 속도뿐([분포](#속도-분포))이고 견인과
  체적력은 상수. 출구 역류 처리 없음.
- 곧은 변 삼각형의 P2 속도: 곡선 경계는 다각형입니다.
- 벽 전단은 변 중점의 galerkin 값이며, 요약은 힘이 아니라 범위를 줍니다.
- 다중물리 문서, 형상 미분, VTU 내보내기에서는 쓰지 않습니다. Studio는 [2D 물리](workspace.md#2d-물리) 화면에서
  실행합니다.
