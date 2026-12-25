# 3D 구성 요소의 대변형 J2 소성(`mechanics.finite_strain_plasticity3d`)

[English](../../../../../packages/simcase/mechanics_finite_plasticity3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.finite_strain_plasticity3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나를 큰 변형에서 하중계수 경로를
따라 풉니다(인장, 압축, 제하). 끝에서의 영구 변형, Cauchy 응력, 소성 계량을 냅니다. 운동학은 곱셈 분해
(F = Fe Fp)이고, 탄성 법칙은 Hencky(로그 탄성 변형률)이며, 항복 함수는 선형 등방 경화를 더한 von Mises입니다.
풀이는 [`galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d`](../galerkin/finite_strain_plasticity3d.md)입니다.
종류 `mechanics_nonlinear3d`의 한 형식으로, 미소 변형 짝인 [`mechanics.plasticity3d`](mechanics_plasticity3d.md)
옆에 있습니다. 형상, 메시 경로, 경계 이름, 지지, 지정 변위는 `mechanics.plasticity3d`와 같고, 하중은
[`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md)와 같습니다(사하중, 공칭). Studio는 이 형식을
힘–변위 곡선과 함께 실행합니다: [Studio 3D](studio_3d.md#대변형-소성과-하중-경로-곡선).

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Steel bar stretched to 1.5 times its length and partly unloaded",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "steel", "thickness": 10, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                          "isotropic_hardening_modulus": "10 GPa"}},
  "physics": {"stretch": {"type": "mechanics.finite_strain_plasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "20 mm"}},
    "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.99]}}},
  "mesh": {"element_size": "5 mm"}
}
```

이것이 `examples/simcase/finite_plasticity_bar_stretch.json`입니다. 봉을 길이의 1.5배로 늘린 뒤 늘린 양의 1 %만큼
풉니다. `examples/simcase/finite_plasticity_cavity_block.json`은 중심에 반지름 8 mm의 구형 공동이 있는 40 mm 강철
정육면체를 2 mm 당기며, 공동의 면은 곡면입니다.

```python
from simcase import Document, run
result = run(Document.load("finite_plasticity_bar_stretch.json"))
arrays = result.arrays()
arrays["stress"], arrays["volume_ratio"]           # 끝에서의 Cauchy 응력 (T, 3, 3) Pa와 det F (T,)
arrays["equivalent_plastic_strain"]                # (K, T): 수렴한 모든 하중계수
result.table()                                     # force_displacement.csv의 행
result.summary()["steps"]                          # 계수별: Newton 갱신, 최대 ep, 최소 det F
result.save("out/")                                # summary.json, fields.npz, model.json, log.txt, force_displacement.csv
```

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | Hencky 탄성 |
| `materials.<m>.yield_stress` | 필수, > 0: 초기 항복 응력 σ_y(Kirchhoff) |
| `materials.<m>.isotropic_hardening_modulus` | ≥ 0, 없으면 0: 등가 소성 변형률에 대한 항복 응력의 기울기 |
| `physics.<name>.supports`, `prescribed_displacement` | `mechanics.plasticity3d`와 같음 |
| `physics.<name>.traction` | `{boundary: [Px, Py, Pz]}`: 사하중 공칭 견인력, **기준** 면적당 Pa(제1 Piola–Kirchhoff) |
| `physics.<name>.body_force_density` | `[x, y, z]` 기준 부피당 N/m³ |
| `physics.<name>.load_factors` | 필수: 유한한 수 1~200개; 줄거나 부호가 바뀌어도 됨 |
| `physics.<name>.element_order` | `2`(기본: 10절점 사면체) 또는 `1` |
| `physics.<name>.mean_dilatation` | `true`(기본) 또는 `false`: 평균 팽창 요소, F̄ = (J̄/J)^(1/3) F; 차수 1에서는 사면체마다 J가 상수라 효과가 없음 |
| `physics.<name>.curved_faces` | `true` 또는 `false`; 없으면 차수 2이고 구성 요소에 구형 공동이 있을 때 `true` |
| `physics.<name>.load_step_check` | `false`(기본) 또는 `true`: 모든 하중 단계를 반으로 나눠 경로를 다시 풀고(시간은 두세 배) 끝이 얼마나 움직이는지 알림([아래](#하중-단계-경고)); `load_factors`는 100개까지 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`는 [P1 경고](#p1-경고)를, `W-MEAN-DILATATION-SOFT`는 [너무 무른 요소의 경고](#너무-무른-요소의-경고)를, `W-LOAD-STEPS`는 [하중 단계 경고](#하중-단계-경고)를 인정함 |
| `mesh.element_size` | 필수 |

**`element_order`의 기본값은 여기서 2이고 `mechanics.plasticity3d`에서는 1입니다.** 선형 사면체는 부피가 보존되는
소성 흐름에서 잠깁니다. 엔진은 팽창하는 두꺼운 구의 내압을 세 세분 단계에서 선형 사면체로 232 %, 72 %, 20 %
틀리게, 평균 팽창 10절점 요소로 0.54 %, 0.11 %, 0.066 % 틀리게 측정했습니다. 큰 변형에서 조용히 잠기는 기본값은
잘못된 기본값입니다.

모든 하중과 지정 변위에 하중계수를 곱합니다. 견인력은 기준 면적당 방향과 크기가 고정이며, 변형되는 면을 따라가지
않습니다.

이름으로 거부:
- `materials.<m>.kinematic_hardening_modulus`: "mechanics.finite_strain_plasticity3d has no kinematic hardening
  (its finite-strain form is not unique); remove it, or use mechanics.plasticity3d";
- `gauge_pressure`: 압력은 변형되는 면을 따라가는데 이 형식은 그것을 모델링하지 않으므로 공칭 견인력을 줍니다;
- 물리 항목의 E, ν, σ_y와 경화 계수("… takes it from materials.<m>");
- 차수 1에서, 또는 구형 공동이 없을 때의 `curved_faces: true`("… curves only spherical cavities; this component
  has none").

`simcase.finite_strain_plasticity3d_supports(doc, mesh)`는 각 이름이 잡는 성분을 줍니다.
`simcase.check_finite_strain_plasticity3d(doc, mesh)`는 풀이 전에 `run`처럼 거부합니다.
`simcase.solve_finite_strain_plasticity3d(doc, mesh)`는 `build_thermal3d_mesh`의 메시나 그 `mesh3d_from_arrays`
재읽기에서 풀고 `run`의 결과를 비트 단위로 같게 돌려줍니다.

## 곡면 공동

`3d` 구성 요소에서 구형 외부 면은 구형 공동뿐입니다. 재료가 `null`인 `sphere` 피처가 블록 안에 엄격히 들어
있는 경우입니다. 차수 2에서 실행은 공동 면을 구마다 하나의 태그(`cavity.<피처 이름>`)로 나눕니다. 각 면의
꼭짓점이 놓인 구로(반지름의 1e-8까지) 가르며, 각 태그를 피처의 중심과 반지름과 함께 엔진의 `curved_faces`로
넘깁니다. 저장되는 `node_coordinates`는 곡면 형상 절점입니다. 공동 면의 절점은 그 구 위에 놓입니다(예제의
8 mm 구에서 1.7e-18 m로 측정). 재료가 있는 구는 외부 면이 아니라 계면이라 직선 면으로 남으며, 원기둥도 그렇습니다.

## 멈추는 경로

완전 소성 몸체의 한계 하중을 넘으면 엔진은 증분이 아무리 작아도 수렴하지 못합니다. 그러면 실행은
`physics.<name>.load_factors`의 오류 `E-PATH-STOPPED`로 `DocumentError`를 **냅니다**. 마지막으로 수렴한 계수,
향하던 계수, 엔진의 이유를 밝힙니다. 오류는 수렴한 부분의 결과인 **`partial`**을 가집니다:
- 요약에 `complete: false`와 `stopped`(`at_load_factor`, `target`, `reason`)가 있습니다. 완결된 결과는
  `complete: true`이고 `stopped`가 없습니다;
- 배열은 수렴한 계수들의 것으로, 그 계수들을 따라 실행한 결과와 비트 단위로 같습니다;
- `save()`는 모든 파일을 씁니다.

멈춤은 오류이므로 인정할 수 없습니다. 이 오류(`simcase.mechanics_nonlinear3d.PathStoppedError`, `DocumentError`의 하위 클래스)는 프로세스 경계를 넘을 때처럼 pickle해도 메시지, 코드, 경로, 진단을 유지합니다. 그때 `partial`은 버려져 None이 됩니다. `simcase run`은 부분 결과를 출력 디렉터리에 쓰고
"stopped at load factor x (target y); the converged part is in <dir>"을 출력한 뒤 종료 코드 2를 냅니다. 저장된
부분 결과에 대한 `simcase derive`는 첫 줄에 "stopped at load factor x of y"를 출력합니다(`--json`에서는 표준
오류로). 값은 저장된 수렴 상태에서 계산합니다. `simcase optimize`는 그런 평가를 실패(`run_failed`)로 기록합니다.
계수 0.5, 1에서 1.2 σ_y의 공칭 견인력을 받는 봉(한계 5/6)은 0.83170228079에서 멈춥니다.

경로를 끝내는 다른 규칙 두 가지:
- 이 종류의 **경로 안전장치**: 자유 잔차가 힘 척도의 10⁻⁶을 넘는 수렴 단계에서 경로가 멈춥니다. 같은 오류를 내고,
  그 앞의 계수들을 따라 다시 푼 부분 결과를 가집니다;
- 요소를 뒤집는 증분은 엔진이 반으로 줄이며, 반감 횟수가 다하면 경로가 멈춥니다.

## P1 경고

`element_order: 1`에서는 다음 두 경우에 풀이 뒤 `W-P1-LOCKING`(경고, `physics.<name>.element_order`)이 납니다.

- **힘이 틀린 경우.** [경로를 따른 추정](../galerkin/plastic_locking.md#문서에서)이 선형 사면체가 지나치게 뻣뻣하다고 봅니다. 이때는 잠김이
  소성 변형률을 작게 묶어 두 번째 규칙이 알아보지 못합니다.
- **힘은 맞아도 국부 값이 틀릴 수 있는 경우.** 어떤 사면체의 등가 소성 변형률이 그 재료의 10 σ_y/E(항복 변형률의 10배)를 넘고, 상태가
  고르지 않습니다. 곧 그런 사면체의 평균 응력이 이웃의 평균과 σ_y의 5 %보다 크게 다릅니다. 하나만 있어도
  되므로 긴 물체의 작은 결함도 셉니다. 개수와 비율을 줍니다: "61 of 1185
  tetrahedra (5 %) exceed 10 yield strains of equivalent plastic strain (largest 0.01436, tetrahedron 320, material steel) …; use
  element_order 2". `finite_plasticity_cavity_block.json`의 공동 둘레에서 차수 1의 힘은 2 %만 틀리지만 가장 큰 평균 응력은
  2.80 σ_y가 아니라 4.55 σ_y로 나옵니다.

**항복 변형률의 10배 아래에서는 국부 평균 응력이 틀려도 경고가 없을 수 있습니다.** 양 끝을 고정한 40 × 10 × 2 mm 막대를 1 % 당기면 차수 1에서
1.37 σ_y, 차수 2에서 0.65 σ_y입니다. 국부 응력은 차수 2로 읽으십시오.

롤러 사이에서 당긴 막대처럼 고른 상태는 잠기지 않으므로 알리지 않습니다. 두 규칙 모두 차수 2에서는 나지 않습니다. `accept`로
인정하며, 인정하지 않으면 `simcase run --strict`가 종료 코드 3을 냅니다. 요약의 `p1_locking`에 수치가 있고, 메시가 너무 커서 추정하지
못했으면 `checked: false`가 있습니다.

## 너무 무른 요소의 경고

차수 2에서 기본값 `mean_dilatation: true`는 **거친 메시의 굽힘에서 너무 무릅니다.** 이 요소는 요소 안에서 달라지는 체적 변화에 저항하지
않는데, 굽힘에서는 그것이 체적 변화의 대부분입니다. 어느 하중 계수에서든 그 몫이 변형률의 6 %(제곱으로 셈)를 넘으면 풀이 뒤
`W-MEAN-DILATATION-SOFT`(경고, `physics.<name>.mean_dilatation`)가 납니다
([`discarded_volume_change`](../galerkin/finite_strain_plasticity3d.md#굽힘에서-거친-메시)).

두께의 8배 길이, 정사각형 단면 외팔보의 끝 처짐을 보 이론으로 나눈 값입니다. 열은 두께당 요소 수이고 첫 항복 전입니다. 항복 하중의
1.2배에서도 비는 0.02 안에서 같습니다.

| ν | 기본, 1 | 2 | 3 | 4 | `false`, 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.48 | 1.07 | 1.02 | 1.02 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.3 | 1.35 | 1.04 | 1.00 | 1.00 | 0.98 | 0.99 | 0.99 | 0.99 |
| 0.45 | 1.27 | 1.02 | 0.99 | 0.99 | 0.94 | 0.97 | 0.97 | 0.98 |
| 0.49 | 1.24 | 1.01 | 0.98 | 0.98 | 0.92 | 0.95 | 0.97 | 0.97 |
| 0.499 | 1.24 | 1.01 | 0.98 | 0.98 | 0.91 | 0.94 | 0.96 | 0.97 |

다른 비율에서는 요소 하나로 2.7까지 나왔습니다. **두께에 요소를 3개 이상 두십시오.** 경고가 난 모델 72개를 그렇게 다시 풀면 모두 2.9 % 안이었습니다.
`mean_dilatation: false`는 가늘고 긴 굽힘에서 ν 0.3까지는 맞지만, ν가 0.5에 가까우면 10 %까지, 거친 판 사이에서 전단한 블록에서는 4~38 % 너무
뻣뻣하고, 큰 소성 흐름에서는 잠깁니다(엔진의 표).

**크게 늘어난 물체의 작은 굽힘은 놓칩니다.** 몫을 변형률 전체에 대해 재기 때문입니다. 항복 변형률의 0.6배로 당기고 약한 옆 하중을 건
6 × 1.5 × 1 mm 막대는 1.6~2.2배 처졌는데 경고가 없었습니다. 그런 곳에서는 요소 수를 직접 세십시오.

이 경고는 결과가 너무 무른 경우만 다룹니다. 높이에 요소 하나를 두고 거친 판 사이에서 누른 블록은 기본값에서 6~11 % 너무 뻣뻣했는데 경고가
없었습니다. 고른 상태는 알리지 않습니다. `accept`로
인정하며, 인정하지 않으면 `simcase run --strict`가 종료 코드 3을 냅니다. 요약의 `mean_dilatation_softness`에 수치가 있습니다.

## 하중 단계 경고

**하중 단계가 크면 경화가 있어도 경로의 끝이 틀릴 수 있고, 숫자만 보아서는 알 수 없습니다.** 오차는 항복하면서 도는 점에서 생깁니다
([까닭](../galerkin/finite_strain_plasticity3d.md#하중-계수가-너무-적을-때)). 그런 점이 한 단계에 5도 넘게, 풀이가 증분을 반으로 나눈 경로에서는 2도 넘게 돌면 풀이 뒤 `W-LOAD-STEPS`(경고, `physics.<name>.load_factors`)가
납니다. 경로가 틀릴 **수 있다**는 뜻입니다. 확인하는 길은 둘입니다.

- `load_step_check: true`를 넣습니다. 모든 단계를 반으로 나눠 경로를 다시 풉니다. 끝의 변위와 반력이 바뀐 양의 두 배가 추정한 오차입니다. 5 %를 넘으면 경고가 그 값과 쓸 하중
  계수의 수를 알리고, 아니면 경고가 없습니다. 저장되는 배열은 준 단계의 것 그대로이며 비트까지 같습니다.
- 또는 `load_factors`를 직접 두 배로 늘려 견줍니다.

항복이 대부분 한 하중에서 일어나면 단계를 반으로 나눠도 그것이 나뉘지 않아, 둘 다 틀렸는데도 답이 같습니다. 이 확인은 단계 안의 회전이 4분의 1 넘게 줄지 않았음을
보고 경고를 거두지 않습니다. `accept`로 인정합니다. 요약의 `load_step_error`에는 `checked`, 추정한 오차 `displacement`와 `reaction`(확인하지 않았으면 null), 라디안으로
쓴 `largest_step_rotation`, 그 `limit`과 `load_factor`가 있습니다.

아래 표본을 풀기 전인 2026-12-24에 등록했습니다. 새 무작위 문서 600개입니다. 누르고 당기고 전단하고 굽히고 비튼 블록과 막대 300개, 누른 블록 300개이고, 선형과 10절점 사면체, 하중 계수
1~20개, 경화 계수 0~0.1 E입니다. 참값은 같은 경로를 8배, 적어도 80단계로 푼 것이고, 오차는 끝의 변위와 반력 가운데 더 틀린 쪽입니다. 50개는 풀이가 거부했고, 2개는 한계 하중 옆에서 20분 안에 끝나지
않았으며(도는 중에, 판정하기 전에 정한 제한), 더 잘게 푼 경로가 멈춘 5개 가운데 4개에 경고가 났습니다. 나머지 543개 가운데 358개는 변형률이 고르지 않았습니다.

| | 기준 | 측정 |
|---|---|---|
| G1 | 10 % 넘게 틀림: 95 % 이상에 경고 | 62개 중 60개(97 %) |
| G2 | 5 % 넘게 틀림: 90 % 이상에 경고 | 125개 중 116개(93 %) |
| G3 | 2 % 안으로 맞음: 경고가 20 % 이하 | 158개 중 22개(14 %) |
| G4 | 변형률이 고름(매끄러운 판): 경고 없음 | 185개 중 0개 |
| G5 | `load_step_check`를 켬: 10 % 넘게 틀린 것의 95 % 이상, 5 % 넘게 틀린 것의 85 % 이상에 경고 | 62개 중 61개(98 %), 125개 중 123개(98 %) |
| G6 | 켰을 때 2 % 안으로 맞음: 경고가 2 % 이하 | 158개 중 1개(0.6 %) |
| G7 | 경고를 셈하는 시간, 가운데 값: 풀이의 5 % 이하 | 0.3 % |
| G8 | 저장되는 배열이 그대로(확인을 켜도) | 비트까지 같음 |

**이것은 두 번째 규칙입니다.** 모든 경로에 5도를 쓴 첫 규칙은 다른 문서 600개에서 같은 기준으로 판정했고, 10 % 넘게 틀린 58개 중 54개(93 %)만 알렸습니다. 놓친 넷은 46~125 % 틀렸고 모두
증분이 반으로 나뉜 경로였습니다. 그런 경로의 2도는 그때 등록해 위의 새 문서로 판정했습니다.

- **경고가 놓칠 수 있는 것.** 10 % 넘게 틀린 둘은 힘으로 누른 블록으로, 회전이 1도와 0.5도인데 10 %와 13 % 틀렸습니다. 검토에서는 3단계로 비튼 막대가 3.3도에서 22 %, 2단계로 굽힌 막대가
  3.9도에서 11 % 틀렸습니다. **비틀거나 굽히거나 힘으로 누른 물체를 적은 단계로 풀 때는 `load_step_check`를 켜십시오.**
- **확인이 놓칠 수 있는 것.** 항복이 한 하중에 몰린 경우와, 단계를 늘리면 다른 모양으로 가는 물체입니다. 첫 표본의 누른 블록 하나는 7단계와 14단계가 1.6 % 다른데 90 % 틀렸습니다.
- 고른 변형률이 스스로 고르지 않게 될 수도 있습니다. 경화 계수 0.002 E인 막대를 매끄러운 판 사이에서 64 % 당기자 단계를 잘게 했을 때 목이 생겼습니다. 경고는 보지 못했고 확인은 보았습니다.
- **하중을 풀었다가 다시 거는 경로는 판정하지 않았습니다.** 표본의 문서에서는 모두 하중이 커지기만 했습니다. 하중이 줄었다가 다시 커지는 경로에서는 `load_step_check`를 켜십시오.

배포하는 예제에는 경고가 없고, 그것이 맞습니다. 봉은 회전이 0이고 단계를 두 배로 해도 1e-11 아래로만 바뀝니다. 공동 블록은 회전이 0.8도이고, 단계를 두 배로 하면 변위가 0.15 %,
반력이 0.13 % 바뀝니다.

## 갈림의 경고

`W-PLASTIC-BIFURCATION`(`physics.<name>`): 물체가 다른 모양을 가질 수 있는 하중을 경로가 지났습니다. 계산한 모양은 균형이지만, 완전하지 않은 실제 물체는 이 하중 가까이에서 휘거나 주름지거나 잘록해질 수
있습니다. 먼저 하중 계수를 두 배로 늘려 풀고, 답이 그대로면 휠 쪽으로 작은 하중을 주고 다시 푸십시오([뜻, 한계, 확인](../galerkin/finite_strain_plasticity3d.md#갈림점을-지난-경로)). 마지막 하중 계수만 봅니다. 요약의 `plastic_bifurcation`은
`possible`(가능), `not found`(찾지 못함), `not checked`(보지 않음)이며, 마지막이면 `plastic_bifurcation_unknown`과 로그가 까닭을 말합니다. `element_order: 1`에서는 `not found`여도 안전하다는 뜻이 아닙니다. 선형 사면체는 늦게 벗어납니다. `accept`로 경고를 인정합니다.

## 결과

`mechanics.finite_strain_plasticity3d-result-v1`, 배치는 `finite-strain-plasticity3d-p2-node-tet-regions-v1`(모든
10절점 자유도의 절점 배열, `tetrahedra` (T, 10)) 또는 `finite-strain-plasticity3d-p1-node-tet-regions-v1`입니다.
`simcase export`는 이 배치를 변환하지 않으며(지원 배치가 아님) 거부할 때 배치 이름을 밝힙니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 수렴한 모든 계수, 반감 증분 포함 |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | 수렴한 모든 계수에서; 마지막 행이 끝 |
| `equivalent_plastic_strain` | (K, T) | 1 | 수렴한 모든 계수에서 |
| `deformation_gradient` | (T, 3, 3) | 1 | 끝에서의 F(F̄가 아님) |
| `volume_ratio` | (T,) | 1 | det F |
| `stress` | (T, 3, 3) | Pa | Cauchy 응력; 평균 팽창에서는 τ(F̄)/J̄ |
| `first_piola_kirchhoff_stress` | (T, 3, 3) | Pa | τ(F̄) F̄⁻ᵀ |
| `von_mises_stress` | (T,) | Pa | Cauchy 응력의 것 |
| `inverse_plastic_right_cauchy_green` | (T, 3, 3) | 1 | Cp⁻¹ |
| `residual_force`, `applied_force` | (N, 3) | N | 끝에서; 계수 1에서의 하중 |
| `prescribed_node_ids`, `prescribed_components` | | | 잡힌 (절점, 성분) 쌍 |

사면체별 값은 엔진의 요소 평균입니다(곡면 요소에서는 |det J| 가중). Kirchhoff 응력은 `stress`의 J̄배이고, 탄성
좌 Cauchy–Green 텐서는 F와 Cp⁻¹에서 나옵니다(be = F Cp⁻¹ Fᵀ). 둘 다 저장하지 않습니다. 요약에는 `complete`(와
`stopped`), `load_factors`, `element_order`, `mean_dilatation`, `curved_cavities`, `hardening_taken_as_zero`, 사면체와
영역을 갖춘 `maximum_equivalent_plastic_strain`, 사면체를 갖춘 `minimum_volume_ratio`, `maximum_volume_ratio`,
`yielded_tetrahedra`, 끝에서의 `reaction_force_by_support`, 경고가 났을 때의 `p1_locking`이나 `mean_dilatation_softness`, `W-LOAD-STEPS`나 `load_step_check`가 있을 때의 `load_step_error`, 그리고 `steps`(수렴한
계수마다 값, Newton 갱신, 최대 등가 소성 변형률, 최소 det F, 이름별 반력)가 더해집니다. 고정한 볼트 구멍의 반력은 볼트의 힘이 아닙니다. [받침을 잡는 볼트의 힘](mechanics_connections3d.md#받침을-잡는-볼트의-힘)을 보십시오.

**`force_displacement.csv`**: 머리 행 다음에 수렴한 계수마다 한 행: 하중계수, 그리고 지지와 지정 이름마다
`<name>.mean_node_displacement_<x|y|z> (m)`와 `<name>.reaction_force_<x|y|z> (N)`. 변위는 그 이름의 절점(차수 2에서는
모든 10절점 자유도)에 대한 산술 평균입니다. 절점 간격이 고르지 않은 면에서는 면적 평균이 아니고, 견인력이 지정된
곳에서는 일 공액 변위가 아니며, 지정된 면에서는 지정 값과 정확히 같습니다. 반력은 요약의 것입니다.

봉 예제: 절점 745개(10절점), 사면체 384개, 계수 5개에 각 3~5회 Newton 갱신, 스레드 하나로 3.6 s. 등가 소성
변형률은 0.385, det F는 1.00689에 이르고, 늘림 1.5에서 `right`의 반력은 273.3 kN입니다. 공동 예제: 절점 2,237개,
사면체 1,185개, 18 s. 모든 사면체가 항복하며 ep는 0.0746에 이르고 det F는 0.99847과 1.00416 사이에 있습니다.

## 검증

기준은 구현 전에 등록했습니다(2026-12-22, 코드 전에 수정안 하나). 테스트:
`tests/simcase/test_mechanics_finite_plasticity3d.py`(테스트 50개, 스레드 하나로 약 90 s).

| | 확인 | 기준 | 측정 |
|---|---|---|---|
| I1 | 봉(평균 팽창 있고 없는 P2, P1), 공동 블록(곡면 P2), 멈추는 봉을 테스트가 자기 인수로 부른 엔진과 비교; `mesh3d_from_arrays` 재읽기에서도 | 저장된 모든 배열의 SHA-256이 같음 | 같음 |
| I2 | mm와 m로 쓴 봉 | ≤ 1e-10 | 충족 |
| V1 | 단축 응력, 늘림 1 → 1.5 → 탄성 제하와 1 → 0.7, H = 10 GPa, P1과 P2(평균 팽창 두 설정), 주 로그 변형률의 닫힌 해와 비교 | 변위, Cauchy 응력, ep, Cp⁻¹, 반력 ≤ 1e-10 | 충족 |
| V2 | 0.7까지의 평면 변형 압축, P2, 자유 측면 변형률을 근 찾기로 구한 주 로그 변형률 귀환 사상과 비교 | ≤ 1e-10 | 충족 |
| V3 | 400 MPa의 공칭 끝 견인력, P1과 P2, 늘림에 대해 푼 닫힌 해와 비교 | ≤ 1e-10 | 충족 |
| T1, S1 | 표와 요약을 저장된 배열과 비교 | 비트 단위; 지정된 평균 변위는 1e-15 | 충족 |
| W1 | P1 경고: 개수와 함께 나고, 항복 변형률 10배 아래나 차수 2에서는 나지 않음; `accept`; `--strict` | 적힌 대로 | 충족 |
| X1, X1b | 멈춘 경로: 오류, 엔진의 것과 같은 부분 결과, 저장된 파일, CLI의 종료 코드 2; 수렴한 앞부분이 그 계수들을 따른 실행과 비트 단위로 같음 | 적힌 대로 | 충족 |
| C1 | 곡면 공동 절점이 구 위에 놓임; 공동 둘이면 태그 둘; `curved_faces: false`나 차수 1에서는 직선 면 | 반지름의 ≤ 1e-12 | 충족 |
| R | 풀이 전 거부(엔진을 부르면 실패하는 함수로 바꿈) | 코드와 경로 | 충족 |

완전 소성은 V1에서 뺐습니다. 엔진은 완전 소성 평균 팽창 상태의 Cauchy 응력을 한 BLAS 커널에서 2.0e-10으로
기록했으며(K ln J̄의 반올림), 이 층은 거기에 산술을 더하지 않습니다. 균질 상태는 어떤 메시에서도 정확하며, 균일하지
않은 장에는 엔진의 두꺼운 구 수렴 연구가 기준으로 남습니다.

## 한계

- 엔진의 한계가 적용됩니다([대변형 J2 소성](../galerkin/finite_strain_plasticity3d.md)): 선형 등방 경화만 있고
  이동 경화, 속도·온도 의존성이 없습니다. 결과는 하중 경로를 나누는 방식에 따르고 완전 소성에서
  가장 큽니다([하중 단계 경고](#하중-단계-경고)).
- 크기: `mechanics.plasticity3d`의 메시 한도(차수 1에서 변위 미지수 100,000개, 차수 2에서 76,000개)와 이력 한도,
  하중계수 수 × (6 × 절점 + 2 × 사면체) ≤ 5 × 10⁷ 값(`physics.<name>.load_factors`의 `E-MESH-COUNT`). 차수 1의
  미지수 100,000개(절점 33,333개, 사면체 약 200,000개)에서는 하중계수 83개이고, 차수 2에서는 계수 200개 한도가
  먼저 걸립니다. 반감 증분이 더하는 행은 이 한도가 세지 않습니다.
- 추종 하중이 없습니다. 견인력은 기준 값을 유지하고, 게이지 압력은 거부합니다.
- 곡면은 구형 공동뿐입니다. 두꺼운 구 사례는 문서로 쓸 수 없으므로(simcase 형상은 영역에 닿는 구를 거부해 8분의
  1 구가 없음), 문서는 균질 닫힌 해로 확인하고 I1로 엔진에 묶습니다.
