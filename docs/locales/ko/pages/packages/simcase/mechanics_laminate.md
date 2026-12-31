# 적층: 이름 붙인 적층, 강도, 파손

[English](../../../../../packages/simcase/mechanics_laminate.md) | **한국어**

[문서 홈](../../index.md)

[판과 쉘 문서](mechanics_shell.md)(`mechanics.plate2d`, `mechanics.shell3d`)는 적층을 이름으로 받고, 층의 강도와 파손
기준을 받습니다. 그러면 결과가 삼각형마다 하중을 몇 배로 키우면 어느 층이 기준에 이르는지, 그 층·높이·모드가
무엇인지 알려 줍니다. 쉘에서는 파손된 층의 강성을 낮추며 첫 층 파손 뒤의 하중까지 따라가는 스터디도 쓸 수 있습니다.
역학은 [`galerkin.laminate_failure`](../galerkin/laminate_failure.md)입니다.

```json
{
  "openphysics": "0.3",
  "name": "Clamped [0/90] sheet under pressure: first ply to collapse",
  "geometry": {"length_unit": "mm", "depth": null, "domain": {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50}},
  "materials": {
    "graphite_epoxy": {
      "orthotropic": {"youngs_modulus": ["181 GPa", "10.3 GPa"], "poisson_ratio": 0.28,
                      "shear_modulus": ["7.17 GPa", "7.17 GPa", "3 GPa"]},
      "strength": {"longitudinal_tensile_strength": "1500 MPa", "longitudinal_compressive_strength": "1500 MPa",
                   "transverse_tensile_strength": "40 MPa", "transverse_compressive_strength": "246 MPa",
                   "in_plane_shear_strength": "68 MPa"}},
    "sheet": {"laminate": {"symmetry": "symmetric", "plies": [
      {"material": "graphite_epoxy", "thickness": "0.5 mm", "rotation": "0 deg"},
      {"material": "graphite_epoxy", "thickness": "0.5 mm", "rotation": "90 deg"}]}}},
  "mesh": {"subdivision_count": [8, 8]},
  "physics": {"sheet": {"type": "mechanics.shell3d", "surface": {"type": "plane"},
    "laminate": "sheet", "material_axis": [1, 0, 0], "failure": {"criterion": "maximum_stress"},
    "gauge_pressure": "1 MPa",
    "held": {"left": ["clamped"], "right": ["clamped"], "bottom": ["clamped"], "top": ["clamped"]}}},
  "study": {"type": "ply_discount", "matrix_stiffness_retention": 0.3, "fiber_stiffness_retention": 0.001,
            "load_factor_window": 0.02}
}
```

`examples/simcase/shell_ply_discount_panel.json`입니다(여기서는 결과에 영향이 없는 팽창 계수를 뺐습니다). 다른 두 예제는
스터디 없이 실행합니다. `plate_laminate_reserve.json`은 100 K 식힌 뒤 하중을 받는 [0/45/−45/90]s 판이고,
`shell_laminate_cylinder.json`은 내압을 받는 [0/90]s 원통 패널입니다. 예제의 강도는 설명을 위한 값입니다. OpenPhysics는
강도 값을 제공하지 않으니, 쓰는 재료에서 잰 값을 넣으십시오.

```python
from simcase import Document, run
r = run(Document.load("shell_ply_discount_panel.json"))
r.arrays()["mechanical_reserve_factor"]       # 삼각형마다, 문서의 하중에서
r.summary()["failure"]["lowest"]              # 배수, 삼각형, 위치, 층, 재료, 각도, 높이, 모드
r.summary()["failure"]["ply_discount"]        # first_ply_load_factor, ultimate_load_factor, end, steps
r.failure.points, r.failure.path              # galerkin의 PlyFailure와 ProgressiveShellFailure
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.laminate.plies` | `[{"material": m, "thickness": t, "rotation": θ}]`, 아래에서 위로; θ(없으면 0)에는 `"45 deg"`처럼 단위가 필요하며, 단위 없는 수는 거부 |
| `materials.<m>.laminate.symmetry` | `"none"`(기본값): 적은 층이 적층 전체; `"symmetric"`: 적은 층이 아래 절반이고 거울처럼 뒤집어 쌓음; `"symmetric_middle_ply"`: 마지막 층을 중심으로 뒤집으며 그 층은 반복하지 않음 |
| `physics.<p>.laminate` | 그런 재료의 이름. 같은 목록을 그 자리에 적는 `layers`도 그대로 쓸 수 있으며, 둘 중 하나만 적음 |
| `materials.<m>.strength` | 층 재료의 강도: 위 예제의 다섯 값이며 항상 양수. `hashin`에는 `transverse_shear_strength`, `puck`에는 `shear_inclination_tension`과 `shear_inclination_compression`이 필요하고, `tsai_wu_interaction`은 선택(없으면 −1/2) |
| `physics.<p>.failure.criterion` | `"maximum_stress"`, `"tsai_hill"`, `"tsai_wu"`, `"hashin"`, `"puck"` |
| `study` | `{"type": "single"}`(기본값) 또는 쉘에서 `{"type": "ply_discount", ...}` |
| `study.matrix_stiffness_retention`, `study.fiber_stiffness_retention` | 기지 파손 또는 섬유 파손 뒤 층에 남는 강성의 비율, (0, 1]; 모든 재료에 맞는 값이 없어 기본값도 없음 |
| `study.discount` | `"mode"`(기본값): 파손 종류에 따라; `"ply"`: 어떤 파손이든 층 전체를 `fiber_stiffness_retention`으로 낮춤 |
| `study.load_factor_window` | [0, 1), 기본값 0: 지금 하중보다 이 비율만큼 높은 곳까지의 파손을 한 단계로 묶음 |
| `study.step_limit` | 단계 수의 상한, 기본값 1000 |

`simcase explain`은 층, 강도, 남는 강성 비율을 모두 SI로 나열합니다.

풀이 전에 이름과 경로를 밝혀 거부합니다: `materials`에 없는 적층이나 적층 자리에 쓴 층 재료; `layers`와 함께 쓴
`laminate`; 적층으로 만든 층; 자기 물성을 따로 가진 적층; 어느 층도 쓰지 않는 강도; 빠진 강도(필요로 하는 기준도
밝힘); 하나만 적은 Puck 기울기; 적층 없는 `failure`; 판에 쓴 `ply_discount`, 그리고 `failure`나 남는 강성 비율이나 하중이
없는 `ply_discount`. 평평한 판도 곡면이 `{"type": "plane"}`인 `mechanics.shell3d`로 쓰면 이 스터디를 실행할 수 있습니다.

한 바퀴를 닫는 원통이나 구면에서는 `bottom`과 `top`이 같은 변입니다. 둘에 서로 다른 성분을 고정하면 두 이름을 모두
밝혀 거부합니다. 모서리에서는 두 변의 고정 성분이 그냥 합쳐집니다.

## 결과

`failure`가 있으면 [판과 쉘](mechanics_shell.md#결과)의 배열에 더해 삼각형마다 다음 배열이 있습니다.

| 배열 | 뜻 |
|---|---|
| `mechanical_reserve_factor` | 첫 층이 기준에 이르는, 압력·표면력·점하중과 고정한 변의 값의 배수. 온도와 그 반력은 고정함. 어떤 배수로도 이르지 않으면 무한대이며, 온도만 있으면 모든 곳이 그렇다. 요약에는 `null`로 적음 |
| `failure_index` | 문서의 하중에서, 지배 지점의 기준 값; 1이면 파손 |
| `governing_ply`, `governing_height` | 전체 적층의 맨 아래를 0으로 센 층 번호, 그리고 그 층의 0 아래, 1 가운데, 2 위 |
| `failure_mode` | 번호; `summary()["failure"]["failure_mode_numbers"]`가 이름을 알려 줌 |
| `matrix_failed`, `fiber_failed` | (삼각형, 층), 경로 끝에 파손된 곳이 1; 스터디에만 있음 |

응력은 각 삼각형 무게중심의 값입니다. 온도가 있으면 하중과 온도를 따로 풉니다. 팽창을 구속하는 지지에는 온도의 반력이
생기는데, 이 반력은 하중과 함께 커지면 안 되기 때문입니다
([이유](../galerkin/laminate_failure.md#열팽창이-구속될-때의-여유-계수)). `summary()["failure"]`에는 가장 낮은 배수와 그 위치가 있고(온도만 있을 때처럼 배수가 같으면 지수가 가장 큰 곳), 스터디라면 첫 층 파손
하중 배수, 모든 단계, 경로가 어떻게 끝났는지도 있습니다. 단계 수 상한에서 멈춘 경로의 마지막 하중은 파손 하중이
아니므로 `ultimate_load_factor`가 아니라 `last_load_factor`로 적습니다.

엔진의 모든 경고는 요약, 저장 파일, 출력 글에 진단으로 남습니다.

| 코드 | 언제 |
|---|---|
| `W-ULTIMATE-LOAD-MESH` | 층이 파손된 모든 `ply_discount` 실행: 최종 하중이 메시에 따라 달라짐 |
| `W-DEFLECTION-LARGE` | 마지막 하중 배수의 변위가 적층 두께를 넘음. [`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md)는 이를 따라가지만 층 파손은 보지 않음 |
| `W-STRENGTH-LOW` | 강도가 너무 낮아 단위가 틀렸을 가능성이 큼 |
| `W-LAMINATE-ENGINE` | 그 밖의 엔진 경고, 그 문구 그대로. 예: 층의 탄성 계수보다 큰 강도 |

`simcase run --strict`는 이 경고마다 종료 코드 3으로 멈추며, 결과는 저장됩니다. 받아들이려면 물리 항목의 `accept`에 코드와 까닭을
적으십시오: `"accept": {"W-ULTIMATE-LOAD-MESH": "메시 셋을 비교함"}`.

**최종 하중은 수렴한 값이 아닙니다.** 층 강성 저감에는 길이 척도가 없어 파손이 삼각형 한 줄에 몰리고, 메시를 나눌수록
하중이 떨어집니다. 위 예제의 값은 다음과 같습니다.

| 칸 | 첫 층 파손 하중 배수 | 최종 하중 배수 |
|---|---|---|
| 4 × 4 | 2.736 | 8.781 |
| 8 × 8(예제 그대로) | 1.644 | 5.934 |
| 16 × 16 | 1.387 | 4.929 |

비슷한 판에서 엔진의 최종 하중은 한 변 16칸에서 32칸으로 나눌 때도 9 % 떨어졌습니다
([측정](../galerkin/laminate_failure.md#쉘-전체)). 이 스터디는 같은 메시에서 설계를 비교하고 파손이 퍼지는 모습을 보는 데
쓰고, 강도를 예측하는 데는 쓰지 마십시오. 여기서는 첫 층 파손 배수도 떨어집니다. 굽힘 응력은 고정된 변에서 가장 큰데
응력을 읽는 무게중심이 메시를 나눌수록 그 변에 가까워지기 때문입니다.

## 무른 심: 층의 전단 강성

`shear_correction_factor`가 없으면 층이 있는 문서는 전단 강성을 [층의 평형](../galerkin/laminated_plate.md#겹의-평형에서-얻는-전단-강성)에서 얻습니다. 정적, 진동수, 좌굴, 큰 변위, 겹 감소가 모두
그렇습니다. **이 기본값은 0.0.2판 뒤에 바뀌었고, 층이 있는 문서의 답도 함께 바뀌었습니다.** 전에는 층의 강성을 더한 값의 5/6이었습니다. 샌드위치판에서는 단단한 겉판이 그 합의 대부분이고 전단은 무른 심이
받으므로, 폼(70 MPa) 30 mm의 양쪽에 알루미늄 1 mm를 댄 1 m × 1 m 패널이 단순 지지하고 1 kPa를 줄 때 0.192 mm가 아니라 0.109 mm 처졌습니다. 두께 방향으로 한 재료이면 5/6 그대로이고 답이 비트까지
같습니다. 앞의 답이 필요하면 `"shear_correction_factor": 0.8333333333333334`를 적으십시오.

| 배포 예제 | 전(5/6) | 지금 |
|---|---|---|
| `plate_angle_ply_clamped`, 처짐 | 6.991 µm | 6.941 µm (−0.7 %) |
| `plate_laminate_reserve`, 처짐; 여유 배수 | 407.2 µm; 1.7586 | 408.2 µm (+0.3 %); 1.7573 (−0.1 %) |
| `shell_cross_ply_panel`, 처짐 | 11.476 µm | 11.475 µm (−0.01 %) |
| `shell_laminate_cylinder`, 처짐; 여유 배수 | 35.629 µm; 10.744 | 35.630 µm (+0.003 %); 10.765 (+0.2 %) |
| `shell_ply_discount_panel`, 1 MPa의 처짐; 첫 층 파손; 최종 | 224.3 µm; 1.689; 5.859 | 234.8 µm (+4.7 %); 1.644 (−2.6 %); 5.934 (+1.3 %) |
| `plate_shear_buckling`, 하중 배율 | 11.092 | 11.078 (−0.1 %) |
| `shell_modes_panel`, 첫째 진동수 | 1164.49 Hz | 1164.46 Hz (−0.003 %) |

- **얼마나 맞나:** 처음 쓰는 무작위 적층 1200개(심이 겉판의 1e-5까지 무른 샌드위치, 비대칭 적층, 직교와 사교 탄소 적층, 벌집 심)를 단순 지지하고 두께를 폭의 0.2까지 두어 3D 탄성과 견주었습니다. 처짐의 절반이
  0.2 % 안, 열 가운데 아홉이 4 % 안입니다. 5/6에서는 절반이 0.9 % 안이고, 열에 하나는 참값의 7분의 1도 되지 않았습니다.
  잡은 변, 얹은 변, 자유 변이 섞인 샌드위치와 직교 적층 판 60개에서는 메시가 충분히 고우면 5/6보다 나빠진 것이 없었습니다.
- **등록, 미충족: 5/6일 때보다 나빠지는 문서가 없을 것.** 1200개 가운데 25개가 나빠집니다. 19개는 두께가 폭의 0.09–0.19배인 두꺼운 판이고 대부분 사교 적층입니다. 5/6이 1.7 % 안에서 맞던 곳에서 많게는
  4.9 % 틀립니다. 나머지 6개는 심이 너무 물러 어느 쪽으로도 판 이론이 맞지 않는 판입니다. 5/6이 처짐을 0.02–0.82배로 주던 곳에서 1.35–49배로 나옵니다. `W-LAYER-SHEAR`가 이 6개를 모두
  3D 문서로 보내고, 심이 무른 판 가운데 처짐이 10 % 넘게 틀린 93개도 모두 보냅니다.
- **단순 지지가 아니면 이 경고가 나지 않을 때가 있습니다.** 잡은 변, 얹은 변, 자유 변이 섞인 독립 검토에서, 처짐이 10 % 넘게 틀린 판 22개 가운데 4개와 셸 5개 가운데 1개(30 % 틀림), 그리고 좌굴 하중 19개 가운데
  10 %와 18 % 높은 2개를 말하지 않았습니다. 심이 무르고 지지가 그러하면 3D 문서와 견주십시오.

`W-LAYER-SHEAR`는 정적, 진동수, 좌굴 문서의 풀이 뒤에 납니다. 답은 바뀌지 않습니다.

- **«plate theory is off by ..., Solve it as a body»:** 심이 너무 물러 겉판이 저마다 굽습니다. 어떤 계수로도 고칠 수 없으니
  [`mechanics.elasticity3d`](mechanics_elasticity3d.md), `mechanics.modes3d`, `mechanics.buckling3d`로 푸십시오.
- **«plate theory gives too low a load»:** 심이 너무 쉽게 전단 변형해, 이론의 좌굴 하중이 점점 짧은 파장에서 전단 강성까지 내려옵니다. 실제 판은 더 긴
  파장으로 휘며 더 견디며, 그 차이는 조금일 때도 있고 수십 %일 때도 있습니다. 면내 힘이 전단 강성의 95 %에 이르면 말합니다. 오차는 안전한 쪽입니다.
  거기서는 하중이 빽빽이 몰려 있어, 한 변 28칸쯤부터는 가장 낮은 것을 찾는 데 1분이 넘을 수 있습니다.
- **그것이 얼마나 맞나:** 자유 변, 잡은 변, 얹은 변이 있고 심이 무른 판 120개를 3D 탄성과 견주었습니다(독립 검토의 표본이며 60개는 규칙이 처음 보는 것). 하중이 10 % 넘게
  낮은 51개는 모두 말했습니다.
- **등록, 미충족:** 많아야 2.5 % 낮은 판 가운데 많아야 5 %에만 «너무 낮다»고 하기로 했는데, 54개 가운데 4개(7.4 %)였습니다. 이 판들의 하중도 전단 강성에
  닿아 있고, 거기서는 조금 낮은 판과 많이 낮은 판을 가를 수 없습니다.
- **«with the shear_correction_factor ... of the document»:** 적은 계수는 5/6이라도 그대로 씁니다. 문제가 될 만하면 계수 없이 한 번 더 풀어, 가장 큰 처짐이나 진동수, 하중 배율이 5 % 넘게 다르면 말합니다.
  계수를 빼십시오. 이 층들에서 잰 값이면 그대로 두십시오.
  구한 모드가 모두 면내로 움직이는 진동수 문서는 다시 풀지 않으므로, 거기서는 계수가 틀려도 말하지 않습니다.
- **검사하지 않는 것:** 큰 변위, [`mechanics.laminate_damage2d`](mechanics_laminate_damage2d.md)의 손상 경로. 겹 감소 연구에서는 손상 전의 셸만 봅니다.
- **층이 파손되면** 겹 감소 연구의 전단 강성은 깨지지 않은 층의 평형에서 얻은 값을, 층마다 지니던 전단 에너지의 몫만큼 줄인 것입니다([까닭](../galerkin/laminate_failure.md#손상된-층의-전단-강성)).

## 겉판의 주름

무른 심 위의 얇고 단단한 겉판은 저 혼자, 겉판 두께의 몇 배에서 몇십 배쯤 되는 파장으로 좌굴할 수 있습니다. 판 이론에는 그런 파장이 없습니다. 그래서 좌굴 하중이
패널이 실제로 견디는 것보다 훨씬 높게 나올 수 있고, 정적 답은 아무 말도 하지 않습니다. `W-FACE-WRINKLING`은 이럴 때 납니다.

- **좌굴** 문서: 겉판이 판 이론 하중의 95 % 아래에서 좌굴할 때. 그때의 하중 배율을 말합니다.
- **정적** 판이나 셸: 하중이, 가장 눌린 겉판이 좌굴하는 하중의 55 %를 넘을 때. 실제 겉판은 완전히 평평하지 않아 설계식은 이론 응력의 그만큼만
  씁니다(Hoff와 Mautner의 식에서 0.91 대신 0.5).

이 하중은 판의 답이 준 응력(면내 힘, 굽힘, 온도) 아래에서 층 전체에 서는 짧은 파동의 것으로, 두께 방향 3D 탄성으로 모든 파장과 방향에서 구합니다. 깊은 심 위의
얇은 겉판이고 각각 한 재료이면 겉판의 응력으로 0.855 (E_f E_c G_c)^(1/3)입니다. 확실히 하려면 메시지에 적힌 파장을 담는 칸으로 `mechanics.buckling3d`를 푸십시오.
패널 전체를 그런 칸으로 채우면 수백만 개가 될 수 있으니, 파장 몇 개 길이의 조각이면 됩니다.

- **문서가 주지 않는 것:** 직교이방 층의 두께 방향 탄성 계수. G₁₃과 G₂₃ 가운데 작은 것에 2 (1 + ν₁₂)를 곱해 쓰고 메시지에 적습니다. 참값이 이보다 크면(벌집은 대부분 그렇습니다)
  말한 하중이 너무 낮아 경고가 이르게 나고, 참값이 작으면 하중이 너무 높아 경고를 놓칠 수 있습니다.
- **얼마나 맞나:** 단순 지지하고 누른 무작위 판 460개를 3D 탄성과 견주었습니다. 하중이 판 이론보다 10 % 넘게 낮은 122개 가운데 121개를 말했고, 무른 층이 없는
  적층 60개에서는 하나도 말하지 않았습니다. 놓친 하나는 10.4 % 낮았습니다. 말한 하중은 등방 층에서 1 % 안에서 맞았고, 두께 방향 계수가 G₂₃의 2–6배인 벌집 위의 탄소
  겉판에서는 참값의 0.66–1.11배였습니다.
- **등록, 미충족:** 판 이론과 2.5 % 안에서 맞는 판 가운데 많아야 5 %에만 경고하기로 했습니다. 등방 층에서는 96개 가운데 1개였지만 벌집에서는 104개 가운데 11개였습니다.
  가정한 계수 탓입니다. 또 문서의 95 %에서 검사가 더 쓰는 시간이 1초나 실행의 절반을 넘지 않게 하려고 했는데, 두 번 재어 120개 가운데 111개와 117개였고 가장 긴 것이 1.6초입니다.
- **삼각형의 가운데에서 읽습니다.** 거친 메시에서는 잡은 변의 봉우리가 낮게 읽힙니다. 72 × 72칸에 견주어 12 × 12칸에서 17 %, 48 × 48칸에서 2 %입니다.
- **검사하지 않는 것:** 고유 진동수, 첫 하중 뒤의 손상과 겹 감소, 한 재료로만 된 적층.

## 검증

기준은 첫 실행 전(2026-12-23)에 등록했고 바꾸지 않았습니다. 시험: `tests/simcase/test_mechanics_laminate.py`(57개, 스레드
하나로 약 45초). Haswell과 SkylakeX OpenBLAS 커널에서 모두 통과합니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| D1 | 세 예제를 시험에 직접 적은 엔진 호출과 비교 | 배열과 경로가 비트까지 같음 | 같음 |
| D2 | 대칭 표기마다 전체 적층과 비교 | 같음 | 같음 |
| D3 | 새 키가 없는 문서 | 더해지는 것이 없음 | 충족 |
| D4 | 같은 문서를 m, Pa, rad와 mm, MPa, deg로 | 배수 1e-10 이내; 층·모드·단계 같음 | 충족 |
| D5 | 출판된 첫 층 파손 하중(아래) | 0.5 % | 0.04 % 이내 |
| D5 | 같은 사례의 Ex, Ey, Gxy, νxy | 인쇄된 넷째 자리의 한 단위 | **등록했으나 미충족**: Ex 4.156(인쇄 4.157 Msi), νxy 0.4985(인쇄 0.4989) |
| D6 | 내압을 받는 닫힌 원통, 끝에서 먼 곳의 후프 응력: 파손 여유 배수를 N = pR의 값과 비교 | 1 %, 메시를 나누면 감소 | 0.076 %, 다음 0.038 % |
| D7 | 위의 거부 | 코드와 경로 | 충족 |
| D8 | 경고 | 요약, 파일, 출력 글에 있음 | 충족 |
| D9 | `explain`; 저장 뒤의 배열 | SI 값; 같음 | 충족 |
| 사후 | 강도가 다른 두 층 재료(강도를 뒤섞어 넣은 오류가 잡히지 않은 뒤 더함) | 배열이 엔진과 같음 | 같음 |
| 사후 | 예제의 판을 60 K 데웠을 때 파손 여유 배수와 스터디의 첫 층 파손 하중 배수(엔진 검토 뒤 더함: 한 번만 풀면 온도의 반력에도 배수가 곱해짐) | 1e-9 | 충족; 판 예제의 가장 낮은 배수가 1.640에서 1.759로 바뀜 |

D5는 A. K. Kaw, *Mechanics of Composite Materials*(2판, 2006) 문제 5.15의 답입니다. 유리/에폭시, 0.005 in 층 셋, 하중은
lb/in입니다. 출처가 파손 이론을 밝히지 않아, 인쇄된 강도만 필요한 세 이론 가운데 표의 첫 값에 가장 가까운 것을 고른
다음 나머지 일곱 값으로 판정했습니다.

| 적층, 방향 | 인쇄 값 | Tsai–Wu(선택) | 최대 응력 | Tsai–Hill |
|---|---|---|---|---|
| [0/90̄]s, x(이론을 고른 값) | 235.2 | 235.22 | 237.51 | 237.39 |
| [0/90̄]s, y | 151.1 | 151.07 | 151.54 | 151.52 |
| [0/90̄]s, ±xy | 156.6 | 156.64 | 156.64 | 156.64 |
| [45/−45̄]s, x와 y | 198.3 | 198.37 | 277.01 | 207.29 |
| [45/−45̄]s, +xy | 235.1 | 235.11 | 336.90 | 291.21 |
| [45/−45̄]s, −xy | 148.9 | 148.93 | 167.28 | 164.03 |

탄성 값 둘의 차이는 탄성 계수를 책에서 반올림한 값(5.60, 1.20, 0.60 Msi)으로 넣으면 사라집니다. 판정한 뒤에 찾은 것이라
표의 판정은 그대로 둡니다.

## 한계

- 작은 변위: 굽은 판이 늘어나기 시작하면 더 뻣뻣해지는데, 이를 다루지 않습니다. 이것이 문제가 될 때
  `W-DEFLECTION-LARGE`가 알려 줍니다.
- 최종 하중은 메시에 따라 달라집니다(위). 층간 박리와 횡전단 파손은 없습니다.
- `ply_discount`는 `mechanics.shell3d`에서만, 쉘 전체에 적층 하나로 씁니다. 하중이 커지는 동안 온도는 온전한 값에 머뭅니다.
- Studio는 아직 이름 붙인 적층과 파손을 보여 주지 않습니다. 판과 셸 화면은 그런 문서를 이름을 밝혀 거부하고 파일은
  그대로 둡니다.
- 엔진의 [한계](../galerkin/laminate_failure.md#한계)가 그대로입니다.
