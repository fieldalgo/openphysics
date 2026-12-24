# 판과 쉘(`mechanics.plate2d`, `mechanics.shell3d`)

[English](../../../../../packages/simcase/mechanics_shell.md) | **한국어**

[문서 홈](../../index.md)

두 문서 형식이 직사각형 문서(기하 형식 `rect`, `mesh.subdivision_count` [nx, ny] 칸의 구조 격자)에서 정적인 판과
쉘을 풉니다.

- `mechanics.plate2d`: 직사각형이 판의 중립면입니다. `layers`가 없으면 등방 [Reissner–Mindlin 판](../galerkin/mindlin_plate.md)
  (`galerkin.mindlin_plate.solve_mindlin_plate`), `layers`가 있으면 [적층판](../galerkin/laminated_plate.md)
  (`galerkin.laminated_plate.solve_laminated_plate`)입니다.
- `mechanics.shell3d`: 직사각형이 `surface`(평면, 원통, 구면)의 매개변수 영역이며, 칸 대각선을 번갈아 놓는
  `galerkin.mesh.parametric_shell_mesh`로 메시합니다. `layers`가 없으면 등방 [쉘](../galerkin/shell.md)
  (`galerkin.shell.solve_shell`), `layers`와 `material_axis`가 있으면 적층 쉘(`galerkin.shell.solve_laminated_shell`)입니다.

Studio는 [판과 셸](workspace.md#판과-셸) 화면에서 두 형식을 실행합니다(고치기, 실행, 변형된 면, 플라이 적층). Studio 없이는
다른 문서처럼 헤드리스로 실행합니다. 직사각형의 변은 `left`, `right`, `bottom`, `top`입니다.

```json
{
  "openphysics": "0.3",
  "name": "Scordelis-Lo roof under self-weight",
  "geometry": {"length_unit": "m", "depth": null,
               "domain": {"xmin": 0, "xmax": 25, "ymin": 0, "ymax": 17.453292519943}},
  "materials": {},
  "mesh": {"subdivision_count": [32, 32]},
  "physics": {"roof": {"type": "mechanics.shell3d", "surface": {"type": "cylinder", "radius": "25 m"},
    "youngs_modulus": "432 MPa", "poisson_ratio": 0, "thickness": "0.25 m",
    "traction": ["0 Pa", "0 Pa", "-90 Pa"],
    "held": {"left": ["uy", "uz"], "right": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"]},
    "accept": {"W-SMALL-STRAIN": "a linear benchmark: its deflection is 1.2 thicknesses, and a finite-deformation model gives 0.843 of it"}}}
}
```

`examples/simcase/shell_scordelis_lo_roof.json`입니다: Scordelis–Lo 지붕의 4분의 1(반지름 25 m, 반길이 25 m, 40°의
호를 그 길이 R θ로 적음)이며, 끝(`left`)에 강체 격벽, 가운데(`right`)와 마루(`bottom`)에 대칭 조건을 두고 `top` 변은
자유입니다. 이 예제는 선형 벤치마크입니다. 처짐이 두께의 1.2배여서 큰 변형 이론의 처짐은 그 0.84배이고, 실행이 이를
[`W-SMALL-STRAIN`](mechanics_elasticity3d.md#작은-변형률-이론)으로 알리며, 문서가 그 경고를 인정합니다. 다른 예제는 `plate_mindlin_square.json`(등방 고정판), `plate_angle_ply_clamped.json`(고정된 [45/−45]
적층), `shell_cross_ply_panel.json`(재료 축이 원통 축과 다른 고정 [0/90] 원통 패널)입니다. 이름 붙인 적층과 파손 기준을
쓰는 세 예제는 [적층](mechanics_laminate.md) 페이지에 있습니다.

```python
from simcase import Document, run
roof = run(Document.load("shell_scordelis_lo_roof.json"))
roof.solved.displacement          # (N + E, 3) m, 꼭짓점 다음 모서리 중점, 전역 축(galerkin의 ShellResult)
roof.arrays()["moment_per_width"] # (T, 3) N m/m 삼각형마다, 그 좌표계(frame_transform)에서
roof.summary()["strain_energy"]
```

## 선반: 받침이 답을 정합니다

`plate_mindlin_square.json`은 틀에 용접한 덮개처럼 판의 네 변을 모두 단단히 잡습니다. **선반은 그렇게 잡혀 있지 않습니다.**
`supports`에는 실제로 잡힌 변만 적으십시오. 적지 않은 변은 자유롭습니다. 예제
[`plate_shelf_two_supports.json`](../../../../../../examples/simcase/plate_shelf_two_supports.json)은 짧은 두 끝이 얹힌
800 × 250 × 18 mm 소나무 판에 20 kg을 고르게 올린 것입니다(20 kg × 9.81 N/kg을 0.8 m × 0.25 m로 나누면 981 Pa).

```sh
python -m simcase example plate_shelf_two_supports -o shelf.json
python -m simcase run shelf.json
```

**변의 이름은 위에서 내려다본 그림의 이름입니다.** `left`와 `right`는 짧은 두 끝이고, `bottom`과 `top`은 긴 앞변과 뒷변입니다.
`bottom`은 밑면이 아닙니다. 판을 앞뒤 변에 얹으면 처짐이 0.012 mm로, 백 배 작게 나옵니다. 실행은 두 쌍의 길이와 하중을 찍습니다:
`gauge_pressure 981 Pa over 0.2 m^2 = 196.2 N, the weight of 20.01 kg`. 크기를 바꾸면 압력도 다시 구하십시오.

같은 판의 받침을 바꾸면 이렇게 됩니다. w는 길이 1 m당 하중입니다.

| 잡은 방법 | `supports` | 처짐 | 손 계산 | 가장 큰 응력 | 손 계산 |
|---|---|---:|---|---:|---|
| 까치발이나 각목 둘에 얹힘 | `{"left": "simply_supported", "right": "simply_supported"}` | 1.21 mm | 5 w L⁴ / (384 E I) = 1.20 mm | 1.46 MPa | 1.45 MPa |
| 두 끝이 벽에 박힘 | `{"left": "clamped", "right": "clamped"}` | 0.24 mm | w L⁴ / (384 E I) = 0.24 mm | 0.88 MPa | 0.97 MPa |
| 한 끝만 박히고 다른 끝은 허공 | `{"left": "clamped"}` | 11.1 mm | w L⁴ / (8 E I) = 11.5 mm | 5.8 MPa | 5.8 MPa |
| 두 끝과 뒤쪽 긴 변을 잡음 | 첫째에 `"top": "simply_supported"`를 더함 | 0.31 mm | | 0.60 MPa | |
| 네 변이 모두 단단히 잡힘 | 넷 모두 `"clamped"` | 0.002 mm | | 0.08 MPa | |

- **`simply_supported`**는 변을 받치되 돌아가게 두고, **`clamped`**는 돌아가지도 못하게 합니다. 얇은 까치발에 나사로 조인 것은
  회전을 거의 막지 못합니다. 모르겠으면 처짐이 더 크게 나오는 `simply_supported`를 쓰십시오.
- 실행은 처짐의 크기만 찍고 방향은 말하지 않습니다. 0보다 큰 압력은 아래로 밉니다.
- **받친 변은 들리지도 못합니다.** 뒤쪽까지 잡으면 뒤쪽 두 구석이 나사로 잡은 것처럼 눌려 있습니다. 그냥 얹기만 한 판은
  그 구석이 들리고 더 처집니다.
- 잡은 변 사이 길이의 절반보다 판이 두꺼우면 `W-PLATE-THICK`이 나며, 대개 두께나 직사각형의 단위를 잘못 적은 것입니다.
  100배나 1000배의 실수는 잡고, cm를 mm로 적은 것 같은 10배의 실수는 잡지 못합니다. 쉘과 `mechanics.plate_modes2d`는 검사하지 않습니다.
- **한 재료로 된 두꺼운 판은 얼마나 틀릴까.** 문턱 0.5와 허용 차이 10 %는 재기 전에 정했고, 허용 차이는 등록, 미충족입니다. 네 변을 얹고 사인
  하중을 준 문턱 아래의 무작위 판 200개 가운데 하나가 3D 탄성론의 정확한 해와 16 % 달랐습니다(두께가 받친 길이의 0.486배,
  포아송비 0.446). 나머지 199개는 10 % 안입니다. 독립된 다른 표본에서는 문턱 아래 299개 가운데 셋이 가운데 면의 처짐에서 10.6–11.5 % 더
  처졌습니다(두께가 받친 길이의 0.44–0.46배, 포아송비 0.42–0.49). 두께가 받친 길이 이상이면 200개가 모두 18 % 이상 틀렸고, 그 사이의
  0.5–0.6배에서는 13 %까지 틀렸습니다. 두꺼운 판에서는 어느 면의 처짐인지도 중요합니다. 0.4–0.5배에서 밑면은 7–38 % 달랐습니다.
  문턱에 가까운 판은 `mechanics.elasticity3d`로, 덩어리로 푸십시오.

### 샌드위치판: 전단 계수를 직접 주십시오

**단단한 겉판 사이에 무른 심이 있으면, 판이 아무리 얇아도 처짐이 몇 배 작게 나옵니다.** `shear_correction_factor`의
기본값 5/6은 심이 받는 전단을 겉판이 받는 것으로 칩니다. 실행은 어떤 겹판에서든 `W-LAYER-SHEAR`를 내며
[적을 계수를 말합니다](mechanics_laminate.md#무른-심-층의-전단-강성). 손으로 셈하면 이렇습니다.

k = G_c d² / t_c ÷ (모든 층의 G t의 합)

G는 층의 E / (2 (1 + ν)), t는 층의 두께, G_c와 t_c는 심의 값, d는 두 겉판의 가운데 사이 거리입니다. 1 m × 1 m 판, 30 mm 폼의
양쪽에 1 mm 알루미늄, 네 변 단순 지지, 1 kPa에서는 이렇습니다.

| 심 | k | k를 준 처짐 | 기본값 5/6 |
|---|---:|---:|---:|
| 70 MPa 폼 | 0.0161 | 0.193 mm | 0.109 mm |
| 20 MPa 폼 | 0.00466 | 0.406 mm | 0.109 mm |

3D의 정확한 해는 0.192 mm와 0.406 mm입니다. 이 식은 겉판 하나하나의 굽힘을 빼므로, 아주 무른 심에 두꺼운 겉판이면 처짐이 너무 크게
나옵니다. a × b 판에서 겉판의 E_f와 t_f로 구한 2 E_f t_f³ / (12 (1 − ν²)) · (π²/a² + π²/b²)가 0.04 G_c d² / t_c보다 작으면 5 % 안팎으로 맞습니다. 탄소 섬유처럼 강성이 비슷한 층으로 된 적층에는 필요 없습니다.

## 키

| 키 | 형식 | 뜻 |
|---|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness` | 둘 다 | 등방 단면, 물리 항목에(`layers` 없이) |
| `layers` | 둘 다 | `[{"material": m, "thickness": t, "rotation": θ}]`, 아래에서 위로; θ(없으면 0)는 x(판) 또는 투영한 `material_axis`(쉘)에서 잼 |
| `shear_correction_factor` | 둘 다 | k, 없으면 5/6. 두께 방향으로 한 재료일 때 맞는 값이며, 무른 심이 있는 판에는 [따로 줄 것](#샌드위치판-전단-계수를-직접-주십시오) |
| `gauge_pressure` | 둘 다 | Pa, 균일. 판: 윗면에, 하중 −p(z 방향). 쉘: 면 법선이 향하지 않는 쪽에, 하중 −p n |
| `point_forces` | 둘 다 | `[{"position": [x, y], "force": Fz}]`(판, z 방향 N) 또는 `[{"position": [x, y, z], "force": [Fx, Fy, Fz]}]`(쉘); 위치는 메시 꼭짓점이어야 함 |
| `temperature_change`, `temperature_gradient` | 둘 다, 층만 | 중립면의 K와 두께 방향 K/m, 균일. 모든 층 재료에 `linear_expansion_coefficient`가 있어야 합니다(팽창하지 않는 층은 0) |
| `supports` | 판, 필수 | `{변: "clamped" \| "simply_supported" \| "simply_supported_soft"}` |
| `membrane_supports` | 판, 층만 | `{변: "fixed" \| "normal" \| "tangential"}`: 면내 변위 |
| `surface` | 쉘, 필수 | `{"type": "plane"}`, `{"type": "cylinder", "radius": R}`, `{"type": "sphere", "radius": R}`. 뒤의 둘은 `"closed": true`를 받음(아래) |
| `material_axis` | 쉘, 층만(그때 필수) | `[x, y, z]`, 전역: 각 면에 투영하면 섬유 각 0 |
| `traction` | 쉘 | `[x, y, z]` 중립면 단위 면적당 Pa, 전역(자중, 눈) |
| `held` | 쉘, 필수 | `{변: ["clamped"] 또는 성분}`, 성분은 ux, uy, uz, rx, ry, rz(전역 축)이며 그 변의 모든 꼭짓점과 모서리 중점에서 0으로 고정. 값을 주려면 객체 `{"ux": "0.1 mm", "ry": "0.5 deg"}`로 쓰며, 쓰지 않은 성분은 자유. **값을 준 실행은 0.3 rad를 넘는 회전은 알리지만, 처짐이 지나치게 큰지는 알리지 않습니다.** 선형 이론이므로 회전은 약 0.1 rad(6도), 처짐은 두께의 절반쯤보다 작게 두십시오 |
| `accept` | 둘 다 | `{"W-SMALL-STRAIN": "이유"}`: [작은 변형률 이론](mechanics_elasticity3d.md#작은-변형률-이론)의 경고를 인정함 |
| `laminate`, `failure` | 둘 다 | `materials`에 이름 붙인 적층과 파손 기준: [적층](mechanics_laminate.md) |
| `mesh.cell_diagonals` | 판 | `"one_direction"`(없을 때) 또는 `"alternating"`: 격자 칸을 삼각형으로 자르는 방식, [판의 격자](#판의-격자) |
| `materials.<m>` | 층 | 등방 층(`youngs_modulus`, `poisson_ratio`, 선택 `linear_expansion_coefficient`) 또는 `orthotropic` |
| `materials.<m>.orthotropic` | 층 | `{"youngs_modulus": [E1, E2], "poisson_ratio": ν12, "shear_modulus": [G12, G13, G23], "linear_expansion_coefficient": [α1, α2]}`(마지막은 선택) |

곡면은 매개변수(x 방향 u, y 방향 v, 둘 다 길이)를 공간으로 옮깁니다: 평면 (u, v, 0); x축 원통
(u, R sin(v/R), R cos(v/R)), v는 +z에서 잰 호의 길이; 구면은 θ = u/R가 여위도, φ = v/R가 경도이며
(R sin θ cos φ, R sin θ sin φ, R cos θ)입니다. 등방 단면은 `materials`를 받지 않습니다(재료를 물리 항목에 적는
모든 직사각형 문서와 같음). 적층의 재료는 그 층들입니다. `orthotropic`은 판과 쉘 형식이 위의 개수로 읽고, [3D 고체](mechanics_thermoelastic3d.md#직교이방성-재료)가
물성마다 세 값으로 읽습니다. 다른 물리는 이름으로 거부합니다.

**닫힌 원통이나 구면**은 `surface`에 `"closed": true`를 주고 `ymin`, `ymax`를 −πR, πR쯤으로 적습니다. 끝마다 πR의 1 %까지
어긋나도 되며(R = 1 m이면 3.14로 충분함), 정확한 ±πR로 보고 이음매를 붙입니다.

```json
"geometry": {"length_unit": "m", "domain": {"xmin": 0, "xmax": 2, "ymin": -3.14, "ymax": 3.14}},
"surface": {"type": "cylinder", "radius": "1 m", "closed": true}
```

`closed`가 없으면 두 끝이 피코미터 자리나 열두 자리까지 ±πR이어야 합니다(±3.14159265359 m, ±3141.59265359 mm). 자릿수를 덜 적으면 틈이 남아
갈라진 관으로 풀리므로, 둘레의 1/1000보다 작은 틈은 거부합니다. 갈라진 관을 풀려면 틈을 더 넓게 두십시오. 이음매가 붙으면
요약에 `mesh.closed`가 `true`로 나오고, 아니면 이 키가 없습니다. 닫힌 곡면의 `bottom`이나 `top`에 준 `held`는 이음매 선을 고정합니다.

**구면의 극**은 `xmin` = 0과 `xmax` = πR이며 피코미터 자리나 열두 자리까지 적습니다. `closed`는 이음매에만 해당합니다. 극에 못 미치면
그 자리에 구멍이 남고, 적은 그대로 풉니다. 반지름이 R/1000보다 작은 구멍은 거부하고, 극에 닿는 수를 알려 줍니다. 구멍이 작을수록
삼각형이 가늘어져서, 1e-8 R보다 작으면 정적 답이 반올림에 무너지고, 1e-5 R쯤보다 작으면
[진동·좌굴 형식](mechanics_shell_modes.md)의 고유값 풀이가 멈추기 때문입니다. 한계는 거기서 100배 여유를 둔 것입니다.

풀이 전에 거부(오류 진단은 하나씩):
- 단면: `thickness`, `youngs_modulus`, `poisson_ratio`와 함께 쓴 `layers`, 빈 `layers`; 단면 없음; 재료를 모르거나,
  등방 성질도 `orthotropic`도 없거나, 둘 다 있는 층; 개수가 틀리거나 galerkin `OrthotropicPly`가 거부하는(그
  메시지, 예: ν12² E2/E1 ≥ 1) 직교 이방 기록;
- 하중과 지지: 층 없는 온도나 `membrane_supports`; 재료에 `linear_expansion_coefficient`가 없는 층에 준
  0이 아닌 온도(`E-PROPERTY-MISSING`, 팽창하지 않는 층에는 0을 적음); 모르는 변이나 성분; 성분을 반복하거나 `"clamped"`와 성분을
  섞은 `held`, 빈 객체, 공통 모서리에서 한 성분에 다른 값을 주는 두 변; 메시 꼭짓점(영역 크기의 1e-9 안)에 있지 않거나 한 꼭짓점에 둘인 점하중; 반지름 없는 곡면, 반지름 있는
  평면, 곡면을 넘는 매개변수 범위(원통 v가 ±πR 밖, 구면 u가 [0, πR] 밖)와 거의 닫힌 범위; 등방 쉘의 `material_axis`, 그것이 없는
  적층 쉘;
- 다른 키: 다른 형식의 키(쉘의 `supports`, 판의 `held`·`traction`·`surface`), `element_order`,
  `prescribed_displacement`, `body_force_density`, `frequency`; `subdivision_count`(판은 `cell_diagonals`도) 밖의 메시 키.

강체 운동을 남기는 지지는 엔진이 거부하고, 그 메시지가 물리 항목의 `E-CONTRACT`로 돌아옵니다.

## 판의 격자

`mechanics.plate2d`는 격자 칸마다 삼각형 둘로 자르며, 기본값에서는 모두 같은 방향의 대각선으로 자릅니다.
`"mesh": {"subdivision_count": [16, 16], "cell_diagonals": "alternating"}`이면 이웃한 칸이 반대 대각선을 씁니다. 쉘과
[진동·좌굴 형식](mechanics_shell_modes.md)의 격자는 언제나 이렇게 자르며, 이 키를 거부합니다.

- **달라지는 것:** 칸 수가 짝수이면 거울처럼 뒤집은 하중이 뒤집은 답을 줍니다. 한 방향에서는 조금 어긋납니다.
- **달라지지 않는 것:** 대체로 더 정확해지는 것은 아닙니다. 아래에서 등방 판의 오차는 서로 7 % 안에서 같고, [45/−45] 적층판에서는 번갈아 놓은
  쪽이 덜 정확합니다.

기본값은 그대로이므로 이 키가 없는 문서의 결과는 비트까지 같습니다. 표의 경우는 값을 하나도 계산하기 전에 정했습니다(2026-12-23). 한 변
8, 16, 32, 64칸의 상대 오차입니다.

| 경우 | 기준값 | 한 방향 | 번갈아 |
|---|---|---|---|
| T1 단순 지지, 균일 압력, h/a = 0.01, 중심 | Mindlin Navier 급수 | 2.0e-2, 5.2e-3, 1.3e-3, 3.3e-4 | 2.0e-2, 5.3e-3, 1.3e-3, 3.3e-4 |
| T2 고정, 균일 압력, h/a = 0.1, 중심 | Legendre Ritz 해 | 1.02e-1, 2.9e-2, 7.8e-3, 2.0e-3 | 9.7e-2, 2.9e-2, 7.8e-3, 2.0e-3 |
| T3 고정 [45/−45], 균일 압력, 처짐 | 저장된 scikit-fem 값 | 4.9e-2, 1.5e-2, 4.2e-3, 1.1e-3 | 5.7e-2, 2.0e-2, 5.9e-3, 1.6e-3 |
| T3, 면내 변위 | 같음 | 5.7e-2, 1.2e-2, 3.0e-3, 7.6e-4 | 1.1e-1, 1.5e-2, 3.2e-3, 7.8e-4 |
| T4 단순 지지, (1/4, 1/4)나 (3/4, 1/4)의 점하중 | 서로의 거울상 | 3.4e-2, 9.7e-3, 2.6e-3, 6.5e-4 | ≤ 5e-14 |

## 결과

`mechanics.plate2d-result-v1`(배치 `plate2d-p2-tri-v1`)과 `mechanics.shell3d-result-v1`(배치
`shell3d-p2-facet-v1`)이며, `summary.json`, `fields.npz`, `model.json`, `log.txt`로 저장합니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `edges` | (N, 2 또는 3), (T, 3), (E, 2) | m | 메시(쉘: 옮긴 꼭짓점); `edges`가 중점의 순서 |
| `deflection` | (N,) | m | 판 |
| `rotation`, `displacement` | (N + E, 2 또는 3) | rad, m | 꼭짓점 다음 모서리 중점; 등방 판은 면내 변위를 풀지 않음 |
| `curvature`, `strain` | (T, 3) | 1/m, 1 | 판, 삼각형 무게중심, [xx, yy, xy](`strain`은 적층만) |
| `membrane_force_per_width`, `moment_per_width`, `shear_force_per_width`, `transverse_shear_strain` | (T, 3), (T, 3), (T, 2), (T, 2) | N/m, N m/m, N/m, 1 | 삼각형마다(쉘: 각 면 좌표계, `transverse_shear_strain` 없음) |
| `frame_transform` | (T, 3, 3) | — | 쉘: 각 면의 좌표계, 행 e₁, e₂, n |
| `applied_force`, `reaction_force` | (N,) 또는 (N, 3) | N | 꼭짓점에서 |

`reaction_force_total`은 지지가 가하는 힘의 합입니다. 쉘의 요약에는 고정한 변마다 힘과 원점 기준 모멘트를 주는 `supports`도 있습니다.
배열 `reaction_force`에는 꼭짓점만 있으므로 쉘에서 그 합은 [이보다 작습니다](../galerkin/shell.md#결과). 지지와 하중이 그 크기의 1e-6보다
더 어긋나면 `W-FORCE-BALANCE`로 경고합니다.

요약은 엔진 함수, 메시 개수, 변형 에너지, 가장 큰 변위, 등방성 단면이면 `maximum_von_mises_stress`(두 면, 삼각형 중심에서의 값이라 변의 실제 최댓값보다 작음. `plate_mindlin_square`에서는 32 × 32칸에서 8 %, 128 × 128칸에서 2 %), 반력 합, `rounding_error_estimate`(반올림이 처짐과 회전에 아직 남긴 만큼의
비, [판](../galerkin/mindlin_plate.md#풀이와-반올림))와, 적층이면 층과 적층의 A, B, D, A_s
(`galerkin.laminated_plate.laminate_stiffness`)를 더합니다.

## 메시가 충분히 고운가

### 판: 실행할 때마다 추정

판의 답은 거친 메시에서 너무 무르게 나오고, 칸이 너비보다 훨씬 길면 가장 심합니다. 칸의 길이가 너비의 14배인 띠는 41 % 더 처졌습니다.
`mechanics.plate2d`는 다시 풀지 않고 풀이에서 그 오차를 추정해, 처짐이나 모멘트의 3 %를 넘으면 `W-PLATE-MESH`를 냅니다. 메시지는 어느 값이 얼마나
틀렸는지와 충분한 `mesh.subdivision_count`를 말합니다. 그 수를 찾으려고 더 고운 메시를 푸는 것은 경고할 때뿐입니다. 결과는 바뀌지 않고, `--strict`는
이 경고에서 멈추며, `accept`로 받으면 지나갑니다.

- **무엇을 추정하나:** 이 요소는 전단 변형률을 회전의 변 평균에서 얻고, 처짐을 삼각형 안에서 일차로 둡니다. 이 둘이 빠뜨린 것에 전단력과 하중을
  곱한 것이 하중이 한 일의 오차입니다. 두꺼운 판의 자유 변을 따라 생기고 메시가 담지 못한 층이 한 항 더 있습니다. 가장 큰 처짐에는 봉우리가
  꼭짓점 사이로 얼마나 비켜 있는지를, 모멘트에는 무게중심의 값이 잃는 몫을 더합니다.
- **무엇을 뜻하나:** 가장 큰 처짐과, 판 전체의 굽힘 모멘트(제곱을 적분한 것의 제곱근)입니다. 모서리나 점하중 아래의 최대 모멘트(메시를 줄일수록
  커짐)와 큰 처짐에 대해서는 말하지 않습니다.
- **얼마나 맞나:** 규칙을 정하는 데 쓰지 않은 무작위 판에서, 5 % 넘게 틀린 102개는 모두 경고했고 1 % 안에서 맞은 160개는 하나도 경고하지 않았습니다. 경고 없이
  남은 가장 큰 오차는 3.4 %입니다. 말한 분할로 다시 풀면 판 143개 가운데 하나를 빼고 모두 2 % 안에서 맞고 경고가 없습니다. 그 하나는 처짐이 2.2 % 틀립니다.
  앞선 묶음에서는 봉우리가 자유 변의 얇은 층 곁에 있는 판 하나가 3.3 % 틀린 채 남았습니다. 자유 변이 있는 두꺼운 판은 더 고운 메시로 한 번 더 보십시오.
- **등록 기준 미충족:** 재기 전에 정한 기준은 5 % 넘는 오차의 놓침 0, 헛경고 2 % 이하, 말한 분할로 2 % 안입니다. 첫 규칙은 지지가 섞인 판 66개에서 1개를
  놓쳤고, 맞은 판 22개 가운데 2개에 경고했으며, 85개 가운데 2개에 모자란 분할을 말했습니다. 이것을 본 뒤 규칙을 바꾸었고, 새 판에서 다시 모자라(55개에서
  1개를 놓치고 72개 가운데 3개에 모자란 분할) 한 번 더 고쳤습니다. 위의 숫자는 마지막 규칙을 또 다른 새 판에서 잰 것이고, 거기서도 말한 분할이 한 번
  모자랐습니다. 참값이 자리 잡지 않은 판 29개는 뺐습니다.
- **온도가 있을 때:** 하중이 만든 처짐과 온도가 만든 처짐이 서로 지워질 수 있어 추정이 덜 확실합니다. 온도 변화나 구배가 있고 5 % 넘게 틀린 적층판 43개 가운데 5개를 놓쳤고(많게는
  13 %), 1 % 안에서 맞은 3개 가운데 2개에 경고했으며, 말한 분할로 40개 가운데 3개가 2.0–3.1 % 틀린 채 남았습니다. 여기서는 등록 기준 미충족입니다. 이런 판은 칸을
  두 배로 하여 다시 푸십시오.
- **굽은 셸에는 쓰지 않습니다.** 그 오차는 평면 조각과 가장자리 층에서 오고 이 추정은 그것을 보지 못합니다. 5 % 넘게 틀린 셸 40개 가운데 27개를 놓쳤습니다.
  굽은 셸에는 아래의 검사를 쓰십시오.

### 두 번째 격자: `results.mesh_check`

굽은 셸은 메시 하나로는 알 수 없습니다. 얇은 곡면 쉘의 성긴 메시에서는 변위가 수십 % 틀리면서도 매끄러워 보일 수 있습니다.
`"results": {"mesh_check": true}`는 문서를 다른 격자에서 한 번 더 풀어 변위가 얼마나 **달라졌는지** 알려 줍니다. 기본값은
꺼짐이며, 이것 없이 실행한 곡면 쉘은 요약과 로그에 그 사실을 적습니다. 아래 경우들에서 성긴 격자를 찾아내지만 **5 % 한도는
검증되지 않았습니다**. 이를 위해 등록한 기준은 경우가 너무 적어 판정하지 못했습니다.

```json
"results": {"mesh_check": true}
```

> between 8 x 8 and 16 x 16 cells the displacement changed by 2.11 % of its largest value after the closest rigid motion is taken
> out, and by 0.918 % with it left in (the 5 % limit is for the larger): that speaks for the displacement on the 16 x 16 grid; the
> largest von Mises stress changed by 11.7 % and is not judged

- **두 번째 격자**는 칸 수가 절반입니다. 두 칸 수가 짝수이고, 모든 점하중이 절반 격자의 꼭짓점에 있고, 변마다 2칸(닫힌 곡면의
  둘레는 4칸) 이상 남아야 합니다. 아니면 삼각형 200,000개 한도 안에서 두 배의 칸을 쓰고 요약에 이유를 적습니다. 둘 다 안 되면
  문서를 `results.mesh_check`에서 거부합니다.
- **결과는 바뀌지 않습니다.** 문서 자신의 격자에서 푼 결과이며 비트까지 같습니다. `failure`나 층 감쇠 연구가 있으면 선형 풀이만
  되풀이합니다.
- **두 가지 변화량.** `displacement_change_with_rigid_motion`은 두 격자가 공유하는 꼭짓점에서의 최대 차이를 최대 변위로 나눈
  값입니다. `displacement_change`는 각 장에서 가장 가까운 강체 운동을 뺀 뒤의 같은 값이며, 큰 강체 운동이 변형의 변화를 가리지
  않게 합니다. 뒤의 값이 훨씬 클 수 있습니다. 16 x 16칸의 외팔 판은 1.4 %와 10.6 %이고 변위의 오차는 0.5 %입니다. 5 % 한도는 둘 중
  큰 값에 씁니다.

| `verdict` | 언제 | 뜻 |
|---|---|---|
| `speaks_for_displacement` | 5 % 이하 | 문서 격자의 *변위*를 뒷받침하며, 다른 것은 뒷받침하지 않음 |
| `not_shown` | 5 % 초과 15 % 이하 | 격자가 *옳다고 확인되지 않음*, `W-MESH-CHANGE`. 절반 격자에서는 변화의 대부분이 성긴 격자의 오차이므로 문서의 격자는 그래도 충분할 수 있음 |
| `too_coarse` | 15 % 초과 | 같은 경고. 격자가 너무 성겨 판단할 수 없음: 더 곱게 하고 다시 검사 |
| `rounding` | 최대 변위가 하중이 줄 변위의 1e-10보다 작음 | 비교할 변위가 없음. 예: 면 안에서 고정하고 고르게 가열한 평평한 적층. 경고 없음 |

- 경고는 다음에 시도할 격자를 예상 시간, 메모리와 함께 알려 줍니다.
- **응력은 판정하지 않습니다.** `von_mises_stress_change`는 facet 무게중심의 최대 von Mises 응력의 변화이며 등방 단면에만 있습니다.
  응력은 변위보다 늦게 자리 잡고, 점하중 아래에서는 끝내 자리 잡지 않습니다. 가운데에 힘을 받는 고정 판은 32 x 32칸에서 변위가
  4.3 %, 응력이 21 % 변합니다. 적층의 응력과 여유 계수는 비교하지 않습니다.
- **변화량은 오차가 아닙니다.** 훨씬 작을 수 있습니다. 모든 칸의 대각선이 한 방향인 구면 조각에서 8칸과 16칸 사이의 변화는
  9.9 %였는데 8칸의 오차는 101 %였습니다. 쉘 문서는 그런 메시를 만들지 않지만, `galerkin.shell`에 직접 준 메시는 그럴 수
  있습니다.
- **비용:** 절반 격자는 쉘 풀이에 12–24 %, 판 풀이에 16–34 %를 더합니다(한 변 16–64칸).
- Studio는 아직 이 검사를 보여 주지 않으며, 이를 요청하는 문서를 거부합니다.

### 검사의 검증

기준은 코드보다 먼저 등록했습니다(2026-12-23). e₁과 e₂는 한 쌍의 성긴 격자와 고운 격자의 최대 변위 오차이며, 닫힌 해나 같은
경우의 64칸 해와 비교합니다. 64칸 해는 48칸 해와 0.5 % 안에서 같아야 합니다. 경우는 고정 원통과 절반만 누른 원통, 자유 변의
선하중, 집힌 반구, 쌍곡 포물면, 지붕, 고정·단순 지지 판, 적층 둘이며, 8 → 16칸과 16 → 32칸, R/h = 25, 100, 400입니다.

| | 기준 | 결과 |
|---|---|---|
| G1 | e₁ > 10 %인 쌍의 95 % 이상이 5 % 넘게 변함, e₁ > 20 %는 모두 | 10 중 10, 4 중 4. **판정하지 않음**: 등록한 20쌍보다 적음 |
| G2 | e₁ < 5 %인 쌍 가운데 5 % 넘게 변하는 것은 10 % 이하 | 18 중 0. G1처럼 **판정하지 않음** |
| G3 | 변화가 5 % 이하인 쌍에 e₂ > 10 %가 없고 95 % 이상이 e₂ < 5 % | 없음, 19 중 19, 가장 큰 e₂ 2.5 %. G1처럼 **판정하지 않음** |
| 보고 | 48칸과 64칸이 0.5–4.4 % 달라 뺀 여덟 조합(16쌍)까지 셈 | G1 25 중 25, 16 중 16; G2와 G3은 그대로 |
| G4, G5 | 변형의 1000배인 강체 운동, 회전·이동·mm: 변화량이 1e-6 안에서 같음 | 충족 |
| G6 | 판과 쉘 예제 일곱의 배열을 이전 버전과 SHA-256으로 비교, 검사를 켠 것과 끈 것도 비교 | 같음. 요약은 곡면 쉘의 한 줄만 다름 |
| G7 | 보고한 변화량을 따로 실행한 두 문서의 변화량과 비교 | 1e-12 안 |
| G8 | 두 번째 격자의 선택과 거부 | 충족 |
| 보고 | 독립 검토 뒤: 두 변화량 중 큰 값으로 내린 판단, 48쌍 전체 | G1–G3은 위와 같고, 모든 쌍에서 `displacement_change`가 큰 쪽임. 가장 큰 e₂는 변화 5 % 이하에서 2.5 %, 5–15 %에서 8.6 %. 15 % 초과(17쌍)에서는 e₂가 1.0 %부터이므로, 옳은 고운 격자도 너무 성기다고 할 수 있음 |

5 % 한도는 앞서 잰 60쌍에서 나왔습니다. 오차가 10 %를 넘으면 늘 8.1 % 이상 변했고, 5 % 미만이면 3.1 %보다 많이 변하지
않았습니다. 시험: `tests/simcase/test_mechanics_mesh_check.py`, 약 23초. G1–G3의 쌍은 손으로 실행했습니다.

## 검증

기준은 구현 전(2026-12-22, 같은 날 결과 전에 수정)에 등록했습니다. 시험: `tests/simcase/test_mechanics_shell.py`(55개,
스레드 하나로 약 70초).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제마다(Mindlin 판, 적층판, 쉘, 적층 쉘), 시험이 자기 메시·곡면 사상·층·지지·하중으로 부른 엔진과 비교 | 모든 결과 배열의 SHA-256 같음 | 넷 다 같음 |
| V1 | 32 × 32 Scordelis–Lo 지붕: 자유 변 중점의 수직 변위를 0.3024(T. Belytschko 외, *Comput. Methods Appl. Mech. Engrg.* 51 (1985) 221–258)와 비교 | ≤ 2e-2 | 0.30139, 3.3e-3 |
| V1(보고) | 각도를 매개변수로 만든 같은 지붕(엔진 시험처럼) | 단언하지 않음 | 꼭짓점 2.3e-13 m 안, 중점 변위 4.5e-11 m 안 |
| V2 | [45/−45], E2 = 1 MPa, E1 = 25 E2, h = 0.1, 고정·면내 고정, 1 Pa, 64 × 64, 독립 scikit-fem 모델의 저장값과 비교(엔진 [시험](../galerkin/laminated_plate.md#검증)) | 가장 큰 저장값의 w ≤ 5e-3, u ≤ 1e-2 | w 1.1e-3, u 7.6e-4 |
| V3 | 요약의 [0/90] 흑연/에폭시 A, B, D를 D. Roylance의 인쇄 값(*Laminated Composite Plates*, MIT 3.11 노트, 2000)과 비교 | 마지막 인쇄 자리의 반 단위 | 그 0.97 안 |
| I2 | 등방 판과 적층 패널을 모두 m로 쓴 문서와 모두 mm로 쓴 문서 비교(기하, 판 두께, 층 두께, 반지름) | ≤ 1e-10 | 0(동일) |
| 사후 | 온도 기울기가 있는 등방 단일 층 적층(mm)을 엔진 직접 호출과 비교(등방 층 경로에 넣은 오류가 잡히지 않은 뒤 더함: 등방 층을 쓰는 예제가 없었음) | SHA-256 같음 | 같음 |
| P9 | 고정한 변의 값과 엔진 호출의 비교, 도와 라디안의 비교 | SHA-256 같음, 1e-9 | 충족 |
| R | 위의 거부(풀이 전), 격자 밖 점하중과 지지 없는 판 | 오류 하나씩, 그 코드와 경로 | 충족 |
| S | `simcase fix`가 `"0.25mm"`를 `"0.25 mm"`로; `simcase explain`이 층, 곡면 반지름, 직교 이방 기록, 재료 축을 SI로 나열; 저장 배열이 결과와 같음 | | 충족 |
| K1, K2 | `"closed": true`에 3.14, 3.1416, 3.142, 3.14159265359. 원통과 구면(원통은 [진동·좌굴 형식](mechanics_shell_modes.md)도). 정확한 둘레와, 그것으로 부른 엔진과 비교 | SHA-256 같음 | 같음 |
| K3 | R = 1 nm, 1 mm, 1 km를 1 m와 비교 | ≤ 1e-9 | 충족 |
| K5 | 평면의 `closed`, 1 % 넘게 어긋난 끝, 한쪽만 닫힌 끝, 거의 닫힌 `"closed": false` | 코드와 경로로 거부 | 충족 |
| 사후, 극 | 극에서 1e-9 m~0.9 mm 못 미치거나 극을 지나친 구면(R = 1 m); 열두 자리로 반올림한 둘레, R = 1 nm~1 km, 관과 구면 | 적을 수를 알려 주며 거부; 붙음 | 충족 |
| 사후, 이음매 | R = 1 nm부터 1 m까지 피코미터 자리로 적은 둘레를, 정확히 닫힌 원통으로 부른 엔진과 비교 | 붙음; 1e-9 | 충족 |
| D1 | `cell_diagonals`가 없는 판과 `"one_direction"`인 판 | SHA-256 같음, 한 방향 격자로 부른 엔진과도 같음 | 같음 |
| D2 | `"alternating"`과, 시험이 만든 번갈은 격자로 부른 엔진 | SHA-256 같음 | 같음 |
| D3 | [표](#판의-격자)의 T1과 T2, 번갈아 | 64칸에서 5e-3, 차수 ≥ 1.8 | 3.3e-4와 2.0e-3; T1 1.94~2.00; T2는 16칸부터 1.89, 1.95. **등록, 미충족: T2의 8칸에서 16칸 사이 차수 1.75.** 가장 거친 격자가 아직 점근 영역에 들지 않습니다. 차수는 메시를 줄일 때마다 오르고, 기본 격자도 같습니다(1.80, 1.91, 1.95) |
| D4 | T3, 64칸, 번갈아 | w ≤ 5e-3, u ≤ 1e-2 | 1.6e-3, 7.8e-4 |
| D5 | T4, 번갈아, 짝수 칸 | ≤ 1e-9 | ≤ 5e-14 |
| D7 | 모르는 값, 다른 형식에 쓴 이 키 | 코드와 경로로 거부 | 충족 |

D1~D7: `tests/simcase/test_plate_cell_diagonals.py`, 약 14초. T3의 32·64칸과 T4의 64칸은 `OPENPHYSICS_PLATE_SHELL_FULL=1`일 때만
돕니다(CI에서는 돌지 않음. 마지막 실행은 2026-12-23, Linux, 수동).

2026-12-23 전에는 거의 닫힌 곡면을 아무 말 없이 갈라진 것으로 풀었습니다. 한쪽을 고정한 원통(R = 1 m, 길이 2 m, 두께 20 mm,
12 × 32칸)을 ±3.14159265 m로 적으면 닫힌 원통보다 옆 방향 표면력에서 75배, 압력에서 917배 크게 변형했고, 구면은 같은 표면력에서
13배였습니다. `xmax`를 3.1415926535 m로 적은 구면은 맞는 값의 730배까지 변형했습니다.

같은 시험이 Haswell과 SkylakeX OpenBLAS 커널(스레드 하나)에서도 통과합니다.

## 한계

- 직사각형만: 판은 그 직사각형, 쉘은 그 직사각형을 평면·x축 원통·구면에 옮긴 상입니다. 직사각형이 아닌 판, 3D
  기하에서 나온 쉘, 갈라지는 쉘은 문서가 아닙니다.
- 균일한 압력·표면력·온도, 격자 꼭짓점의 점하중. 쉘의 고정한 변에 주는 값은
  균일하며, Studio는 그런 문서를 열지 않습니다. 판에는 줄 수 없습니다. 균일하지 않은(호출 가능) 하중, 기하 비선형은 없습니다. 고유진동수와 선형 좌굴은 [별도 형식](mechanics_shell_modes.md)입니다. 층 응력은 저장하지 않으며, `failure`가 [파손 여유 배수와 층과 모드](mechanics_laminate.md)를 줍니다.
- 판이나 쉘 전체에 단면 하나.
- 얇은 곡면 쉘의 성긴 격자는 경고 없이 수십 % 틀릴 수 있습니다. `subdivision_count`를 두 방향 모두 두 배로 해 다시 실행하고
  비교하십시오([잰 오차](../galerkin/shell.md#facet-오차가-얼마나-클-수-있나)).
- 기본값에서 판의 격자는 칸의 대각선이 모두 한 방향이라([판의 격자](#판의-격자)), 거친 메시에서는 거울처럼 뒤집은 하중이 정확히 뒤집은 결과를 주지 않습니다.
  메시를 줄이면 작아집니다. 전단에서 가장 큽니다: 16 × 16칸에서 엔진의 두 부호의 전단
  [좌굴 하중](../galerkin/plate_shell_buckling.md#한계)이 12~15 % 다릅니다. 평면 위의 쉘은 대각선이 번갈아 놓입니다.
- 엔진의 한계가 그대로입니다: 평면 면은 굽힘 경계층에서 면 각이 작아야 하고, 아주 얇은 굽힘 지배 쉘의 거친 메시는
  잠기며, 반올림은 (폭/두께)²처럼 커집니다([쉘](../galerkin/shell.md#한계), [적층판](../galerkin/laminated_plate.md#한계)).
