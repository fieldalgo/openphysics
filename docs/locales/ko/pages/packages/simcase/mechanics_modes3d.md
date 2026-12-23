# 지지된 3D 구성 요소의 고유진동수(`mechanics.modes3d`)

[English](../../../../../packages/simcase/mechanics_modes3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.modes3d`는 버전 1 형상 블록의 지지된 `3d` 구성 요소 하나에서 가장 낮은 비감쇠 고유진동수와 질량 정규화
모드 형상을 구합니다: 선형 사면체 위의 소변형률 등방 탄성과 일관 질량 행렬로 K φ = (2πf)² M φ를 풉니다. 종류
`mechanics3d`의 두 번째 형식이며 [`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 나란히 있습니다. 형상, 메시
경로, 경계 이름, 지지는 같습니다. 풀이는 `galerkin.structural_modes3d.solve_structural_modes_3d`(0에서의
shift-invert Lanczos)입니다. Studio의
[3D 모델](studio_3d.md#구조와-고유진동수)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, modes",
  "geometry": {"version": 1, "components": {"stack3d": {
    "dimension": "3d", "length_unit": "um",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "substrate", "thickness": 2, "material": "silicon"},
        {"name": "oxide", "thickness": 1, "material": "silicon_dioxide"},
        {"name": "top", "thickness": 1, "material": "silicon"}]},
      {"name": "via", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 2, "zmax": 3,
       "material": "copper"}]}}},
  "materials": {
    "silicon": {"youngs_modulus": "170 GPa", "poisson_ratio": 0.28, "mass_density": "2330 kg/m^3"},
    "silicon_dioxide": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.17, "mass_density": "2200 kg/m^3"},
    "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "mass_density": "8960 kg/m^3"}},
  "physics": {"modes": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": 6}},
  "mesh": {"element_size": "40 um"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_modes.json"))
result.frequency                        # (6,) Hz, 오름차순
result.mass_normalized_displacement     # (6, N, 3), 1/kg^(1/2)
result.summary()["modes"]               # [{"index": 1, "frequency": {"value": ..., "unit": "Hz"}, ...}, ...]
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `materials.<m>.mass_density` | ρ > 0, 예: `"7850 kg/m^3"` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`. 이 키나 `prescribed_displacement` 가운데 하나는 필수 |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: [성분별로](#성분별로-붙잡기) 0에 붙잡음 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`: [경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)를 인정함 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 모드 몇 개, 1–100의 정수 |
| `physics.<name>.connections` | [링크, 스프링, 점 질량](mechanics_connections3d.md) |
| `mesh.element_size` | 필수 |
| `mesh.element_type`, `physics.<name>.element_order` | `"hexahedron"`과 1 또는 2: [육면체](mechanics_elasticity3d.md#육면체) 격자. 휘는 물체에 훨씬 낫습니다. 사면체는 차수 1만 |

밀도가 없는 재료는 거부합니다: "copper gives no mass density; mechanics.modes3d needs mass_density for every
material"(`E-PROPERTY-MISSING`). 1보다 작거나 100보다 큰 `mode_count`는 그 경로에서 `E-DOMAIN`입니다. 메시의 자유
변위 성분보다 많은 모드도 풀이 전에 `E-DOMAIN`입니다: "physics.s.mode_count: 100 modes asked; the mesh has 24 free
displacement components". 하중 `traction`, `gauge_pressure`, `body_force_density`, `force`,
`gravitational_acceleration`은 이름으로 거부합니다: "mechanics.modes3d takes no loads;
an eigenfrequency study does not use them and does not model prestress". physics 항목의 E, ν, ρ와 모든 열 키는
`mechanics.elasticity3d`처럼 거부합니다.

## 지지와 실행

지지, 그 거부, 강체 운동 규칙은 [`mechanics.elasticity3d`](mechanics_elasticity3d.md#지지)와 같습니다. 물체는 여섯
강체 운동 모두에 대해 붙잡혀야 하며, 자유-자유 모드는 없습니다. 지지가 없는 바깥 면은 자유이며
`I-DEFAULT-BOUNDARY`로 한 번 알립니다.

풀이 전에 실행기는 크기 한도(변위 미지수 100,000, `E-MESH-COUNT`), 지지, 강체 운동 규칙, 모드 수를 적용합니다.
그다음 영역별 E, ν, ρ와 `prescribed_displacement = {(node, component): 0.0}`로 엔진을 부릅니다. 실행과 이 직접
호출은 바이트 단위로 같은 배열을 냅니다. `simcase.solve_modes3d(doc, mesh)`는 이미 있는 메시나 그 재읽기에서 풀고,
`simcase.modes3d_supports`와 `simcase.check_modes3d`는 탄성 도우미와 같은 일을 합니다. 엔진은 상대 잔차가 1e-6을
넘는 고유쌍을 거부하며, 이 거부는 `physics.<name>`의 `E-CONTRACT`로 자기 문장과 함께 `run`에 닿습니다("… the eigen
solve failed: …").

### 성분별로 붙잡기

`prescribed_displacement`는 면의 고른 성분만 붙잡습니다. 값은 0만 받습니다.

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

`mechanics.modes3d`, `mechanics.harmonic3d`, `mechanics.random_vibration3d`, `mechanics.response_spectrum3d`가
받습니다. [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md)와
[`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md#성분별-지지)도 받습니다. 성분은 전역 축의 성분이므로 면이 평면이 아니어도 됩니다. `"fixed"`는 세 성분을 모두 적은 것과, `"roller"`는
법선 성분 하나를 적은 것과 같으며 해가 비트까지 같습니다.

- 0이 아닌 값은 거부합니다(`E-DOMAIN`). 이 지지는 스스로 움직이지 않습니다. 밑면을 흔드는 두 유형에서는 밑면과 함께
  움직입니다.
- 한 경계를 `supports`와 `prescribed_displacement` 양쪽에 적으면 거부합니다(`E-CONTRACT`). 서로 다른 성분을 잡아도
  마찬가지입니다. 그 경계의 성분은 한 곳에 모아 적으세요.
- 맞닿은 두 경계는 공유하는 모서리의 같은 성분을 함께 잡아도 됩니다. 한 번만 잡히며 이름의 순서는 결과에 영향이
  없습니다.
- 지지가 풀어 둔 운동은 풀이 전에 이름을 들어 거부합니다. 보의 양 끝에 `{"y", "z"}`만 주면 "… in 1 independent way
  (translation along x); hold one face along x. …"입니다. 법선 방향으로 잡은 면은 돌지 못하므로, 끝이 돌아야 하면 절반만
  모델링하라는 말도 덧붙습니다(다음 문단). 경로는 `physics.<name>.supports`이고, 문서에 `prescribed_displacement`만 있으면
  `physics.<name>.prescribed_displacement`입니다.

**단순지지 보.** 끝면에서 y와 z를 잡으면 그 면은 여전히 돌 수 있습니다. 축 방향 운동을 막으려고 같은 면에 x를 더하지
마세요. 면 전체의 x를 잡으면 회전도 막혀 고정단이 됩니다. 운동이 가운데에 대해 대칭이면 위의 항목처럼 보의 절반만
만들고 가운데 면의 x를 잡으세요. 그러면 가운데에 대해 반대칭인 모드는 나오지 않습니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| S2 | 단순지지 보와 공개된 두 보의 축소 모델을 네 유형으로, 절점을 위치로 골라 직접 부른 엔진과 비교 | 비트까지 같음 | 같음 |
| S4 | 단순지지 보(길이/높이 20)의 첫 진동수. 높이에 2, 4, 8칸, 외삽값을 Timoshenko 보와 비교 | 1 %, 변화가 줄어듦 | +0.27 % |
| S5 | 평평한 스펙트럼에서 첫 모드의 가운데 변위. 외삽값을 (4/π) S_a / ω²와 비교 | 2 % | −1.63 % |
| S6 | 평평한 밀도에서 첫 모드의 RMS 변위를 같은 메시의 진동수로 Miles 식과 비교 | 1 % | −0.013 % |
| S7 | 첫 공진의 진폭. 외삽값을 (4/π) a / (α ω)와 비교 | 3 % | −0.79 % |
| S11 | mm로 쓴 문서와 m로 쓴 문서 | 1e-9 | 통과 |

`tests/simcase/test_mechanics_component_supports3d.py`에 있으며, 문턱은 코드보다 먼저 적었습니다. 이 가운데 가장 고운
메시(높이에 8칸)에서도 진동수 자체는 아직 3.3 % 높습니다. 선형 사면체는 굽힘에 뻣뻣합니다.

## 결과

결과 형식은 `mechanics.modes3d-result-v1`, 배치는 `modes3d-p1-node-regions-v1`입니다. `fields.npz`에는 메시,
`frequency`(modes,), `mass_normalized_displacement`(modes, nodes, 3), `relative_residual`(modes,), 붙잡힌 성분이
있습니다. 형상은 일반화 질량이 1(φᵀMφ = 1)이고 부호에는 뜻이 없습니다. `summary.json`에는 3D 역학 종류의 봉투, 필드
맵, 경로, 영역, 재료, 메시, 되돌려 적은 지지와 다음 값이 있습니다:

| 요약 키 | 뜻 |
|---|---|
| `mode_count` | 요청한 수 |
| `modes` | `[{"index": 1, "frequency": {"value": …, "unit": "Hz"}, "relative_residual": …}, …]`, 오름차순 |
| `maximum_relative_residual` | 가장 큰 고유 잔차 |
| `mass_total` | `{"value": …, "unit": "kg"}`, ρV의 합 |
| `close_pairs` | 진동수가 높은 쪽의 1e-4 안에서 같은 이웃 모드의 1부터 센 번호 쌍 |

다른 형식으로 내보내기는 이 배치를 지원하지 않는다고 거부하므로 `fields.npz`를 읽습니다.

## 검증

`tests/simcase/test_mechanics_modes3d.py`에 구현 전에 정한 검사가 있습니다(2026-12-04). Linux에서 2026-12-04에
측정했습니다:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| FE1 | 위 문서를 `simcase.run`으로 실행해 직접 호출한 `solve_structural_modes_3d`와 비교, `mesh3d_from_arrays` 재읽기도 | 진동수, 형상, 잔차의 SHA-256 동일 | 동일 |
| FE2 모드 1 | 외팔보 0.12 × 0.018 × 0.012 m(E 70 GPa, ρ 2700 kg/m³, ν 0), 왼쪽 끝 고정, 두께/3, /6, /9(extrude 경로), Euler–Bernoulli f = β²/(2πL²) √(EI/(ρA)), β = 1.8751과 비교 | 감소, 가장 고운 크기에서 < 2.5 %, 잔차 < 1e-7, z 방향 굽힘 | 15.5, 3.66, 1.17 %, 잔차 ≤ 1.1e-9 |
| FE3 | z 방향 막대 0.1 × 0.1 × 0.4 m(E 200 GPa, ρ 7850 kg/m³, ν 0), z0 고정, 네 옆면 롤러, 50, 25, 12.5 mm, 이 3D 문제의 정확해 f_n = (2n − 1)/(4L) √(E/ρ)와 첫 두 축 모드(형상으로 고름) 비교 | 반감마다 차수 ≥ 1.8, 모든 크기에서 f_h > f, 사면체 ≥ 4배와 z 수준 ≥ 2배 | 차수 1.96, 1.99와 1.95, 1.98, 오차 1.5e-3 → 9.97e-5와 1.4e-2 → 9.0e-4, 모든 크기에서 f보다 위 |
| FE4 | 25 mm 막대에서 E × 4, ρ × 4, mm로 쓴 같은 막대 | f × 2, f / 2, f를 1e-12, 1e-12, 1e-10 안으로 | 정확(0) |
| FE5 | 상자와 카드의 `mass_total` | ρV와 1e-12 안 | 통과 |
| FE6 | 만든 진동수에서 `close_pairs`: 1e-4 안은 나열, 2e-4는 아님, 셋 묶음은 연속 쌍 | 정확 | 통과 |
| FE7–FE10 | 풀이 전 문장 거부, 크기 한도, 도우미, 저장 파일 | 정확 | 모두 |

판정되는 수렴 근거는 FE3입니다. 참조가 같은 3D 문제의 정확해이고, 적합한 일관 질량 이산화는 모든 진동수를 위에서
막으므로 오차가 0이 되지 않습니다.

**독립 참조.** 같은 메시에서 scikit-fem 자신의 강성과 일관 질량이 같은 여섯 진동수를 5.8e-14 안으로(기준 1e-9),
같은 모드 부분 공간을 냅니다: [3D 구조 모드](../../reference-comparisons.md#3d-구조-모드). 엔진 자체의 검사는
`tests/galerkin/test_crosscheck_skfem_structural_modes3d.py`입니다.

**스터디, 기록만 하고 판정 없음.** `tests/simcase/test_mechanics_modes3d_study.py`:

- 두 경로에서 FE2의 둘째 모드, Euler–Bernoulli 대비 부호 있는 오차와 /6에서 /9로 둘째 모드 진동수 자체의 변화
  (meshloom 경로의 외팔보는 x0을 고정한 상자 형상 요소):

  | 경로 | /3 | /6 | /9 | /6 → /9 변화 |
  |---|---|---|---|---|
  | extrude | +1.17 % | −0.72 % | −1.13 % | −0.41 % |
  | meshloom | +3.24 % | −0.09 % | −0.81 % | −0.72 % |

  meshloom의 모드 1: +10.0, +2.49, +0.83 %.
- 2 mm 정사각 외팔보의 굽힘 쌍: extrude 경로 690.94와 709.54 Hz(2.6 % 차이), meshloom 701.37과 702.00 Hz(9.0e-4).
- FE11, 크기 한도에서의 시간과 메모리: z0을 고정한 1 m 강철 정육면체를 31.5 mm로 메시해 변위 미지수 94,683개,
  모드 수마다 새 프로세스에서 실행(Linux, 4코어 Intel Xeon 2.30 GHz, 15 GB, 2026-12-04):

  | 모드 | 실행 | 풀이 | 최대 상주 메모리 |
  |---|---|---|---|
  | 12 | 347 s | 327 s | 3.81 GB |
  | 100 | 319 s | 300 s | 3.82 GB |

  최대 메모리는 모드 수가 아니라 분해에서 옵니다. 100,000 미지수 한도로 선형 환산하면 약 4.0 GB입니다. 등록한
  4 GB 중단에는 닿지 않았지만 여유가 작습니다. 한도 가까운 조밀한 물체에는 4 GB 넘게 남은 기계가 필요합니다.

## 한계

- **선형 사면체는 굽힘에 뻣뻣해서** 굽힘 진동수가 높게 나옵니다. FE2의 첫 모드는 두께를 셋, 여섯, 아홉 요소로 나눌 때
  Euler–Bernoulli보다 15.5, 3.66, 1.17 % 높습니다. 얇은 판은 더 나쁩니다. 두께에 요소가 하나면 한쪽을 고정한 판의 첫 진동수가 93 %까지
  높습니다. 실행이 경고합니다([`W-P1-LOCKING`](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고), 놓치는 물체도 거기에 있습니다). 굽힘 진동수를 믿기 전에 두께 방향으로 세분합니다.
- **FE2의 둘째 모드는 판정하지 않고 기록합니다**(측정 뒤 사후 변경). 두께/9에서 감소하고 1 % 미만이라고 등록했습니다.
  extrude 경로에서 보와 비교한 오차는 +1.17, −0.72, −1.13 %로 0을 가로지릅니다. 고체는 보보다 낮고(L/w = 6.7에서
  전단과 회전 관성), 그 차이가 /6의 이산화 오차만 하므로 보로는 거기서 수렴을 보일 수 없습니다. 진동수는 /6에서
  /9로 여전히 0.41 % 내려갑니다.
- **반복 진동수는 메시가 가릅니다**(측정 뒤 사후 변경). 정사각 외팔보의 두 굽힘 모드는 정확한 문제에서 같습니다.
  2 mm에서 extrude 경로는 2.6 %, meshloom은 9.0e-4만큼 떨어지므로 `close_pairs`는 정확하거나 거의 정확한
  반복(1e-4 안)만 표시합니다. 나열된 쌍 안의 형상은 그 평면의 한 기저입니다.
- **크기 한도 가까이의 메모리.** FE11은 정육면체 94,683 미지수에서 모드 수와 관계없이 최대 3.81 GB(한도로 환산하면
  약 4.0 GB)를 측정했습니다.
- 지지된 물체만, 자유-자유 모드 없음. 가장 낮은 모드만. 감쇠, 예응력, 모달 질량, 참여 계수 없음. 모든 경계면은 붙어
  있고, 소변형률이며, 재료는 상수이고 등방입니다.
- 크기 한도는 변위 미지수 100,000개로, 다른 3D 역학 형식이 분해해도 되는 개수와 같습니다. 고유값 풀이는 그 한도가
  가정하는 대로 강성을 한 번 분해합니다. 정적 형식은 반복만으로 1,500,000개까지 가지만 이 형식은 그러지 않습니다.
- `run`의 결과는 다른 형식으로
  내보내지 않습니다.
