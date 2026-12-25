# 3D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture3d`)

[English](../../../../../packages/simcase/mechanics_phase_field_fracture3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.phase_field_fracture3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나에서 하중계수 경로를 따라 취성 균열을
따라갑니다. 균열 경로는 주지 않습니다. 손상장 d(0은 온전, 1은 부서짐)가 정규화된 Griffith 에너지가 정하는 곳에서
자랍니다. 풀이는 [`galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d`](../galerkin/phase_field_fracture3d.md)이며
선형 사면체를 씁니다. 종류 이름은 `phase_field_fracture3d`이고
[`mechanics.phase_field_fracture2d`](mechanics_phase_field_fracture2d.md)의 3D판이며, 뜻이 같은 곳에서는 그 키 이름을
그대로 씁니다. 형상, 3D 메시 경로, 경계 이름, `supports`, `prescribed_displacement`, `traction`은 3D 역학 종류
([`mechanics.elasticity3d`](mechanics_elasticity3d.md)와 [`mechanics.plasticity3d`](mechanics_plasticity3d.md))와 같습니다.
풀이 전에 저장할 결과의 크기와 실행 비용을 추정합니다. Studio는 이 종류를 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Edge-cracked glass slab pulled below its crack's onset",
  "geometry": {"version": 1, "components": {"slab": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 0.1},
    "background": {"material": null},
    "features": [{"name": "slab", "type": "layers", "z0": 0,
                  "layers": [{"name": "glass", "thickness": 0.1, "material": "glass"}]}]}}},
  "materials": {"glass": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.22,
                          "critical_energy_release_rate": "8 N/m"}},
  "physics": {"crack": {"type": "mechanics.phase_field_fracture3d",
    "crack_density": "AT2", "split": "volumetric-deviatoric", "length_scale": "0.2 mm",
    "supports": {"bottom": "fixed", "z0": "roller", "z1": "roller"},
    "prescribed_displacement": {"top": {"y": "20 nm"}},
    "initial_cracks": [{"polygon": [["0 mm", "0 mm", "0 mm"], ["0.3 mm", "0 mm", "0 mm"],
                                    ["0.3 mm", "0 mm", "0.1 mm"], ["0 mm", "0 mm", "0.1 mm"]]}],
    "load_factors": {"values": [0.5, 1.0]},
    "save_history": "damage"}},
  "mesh": {"element_size": "0.07 mm"}
}
```

이것이 `examples/simcase/phase_field_edge_crack3d.json`입니다. 두께를 관통하는 길이 0.3 mm의 모서리 균열이 있는
1 × 2 × 0.1 mm 유리 판을 아래 면에서 잡고 양쪽 면에서 z를 묶은 채(평면 변형) 위쪽을 두 단계로 올립니다. 두 단계 모두
균열이 달리는 하중보다 훨씬 아래입니다(날카로운 노치의 Griffith 변위는 0.68 µm). 판은 돌출 경로(`layers` 특징 하나)를
타며, 사면체 12,288개, 절점 3,219개의 고른 메시이고 가장 긴 변이 0.40 l이라 실행은 경고를 내지 않습니다. 엇갈림 반복
3회와 2회, 한 스레드에서 약 10초가 걸립니다.

```python
from simcase import Document, run
result = run(Document.load("phase_field_edge_crack3d.json"))
result.damage, result.displacement                          # 경로 끝: (N,), (N, 3) m
result.solid.damage_history                                 # (K, N): 하중계수마다
result.reaction_by_boundary()["top"]                        # (K, 3) N: 반력 곡선
result.summary()["steps"]                                   # 계수마다 반복 수, 풀이기, 반력, 에너지
result.storage, result.cost                                 # 풀이 전에 낸 추정
result.save("out/")                                         # summary.json, fields.npz, model.json, log.txt
```

`simcase.check_phase_field_fracture3d(document, mesh)`는 실행이 풀이 전에 하는 확인을 모두 하고 풀지 않은 채 추정과
진단을 돌려줍니다. `simcase.solve_phase_field_fracture3d(document, mesh)`는 있는 메시에서 풉니다
(`simcase.mechanics_fracture3d.fracture3d_mesh(document)`가 그 메시를 만듭니다).

## 키

정규화 키에는 기본값이 없습니다. 길이 척도, 균열 밀도, 분할, 인성이 답을 정하므로 문서가 밝힙니다.

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | 3D 역학 종류와 같음 |
| `materials.<m>.critical_energy_release_rate` | 필수, > 0: Griffith 인성 Gc(`N/m`, `kN/m` 또는 `kJ/m^2`) |
| `physics.<name>.crack_density` | 필수: `"AT1"`(탄성 구간 뒤 손상) 또는 `"AT2"`(첫 하중부터 손상) |
| `physics.<name>.split` | 필수: `"none"`, `"volumetric-deviatoric"`, `"spectral"`. 실행은 이 경로에서 경고함: 균열이 눌려 닫히거나 전단되고 `"none"`이나 `"volumetric-deviatoric"`이 부서진 띠에서 3 l 안의 변형 에너지의 1 % 이상을 잃은 접촉으로 버리면 `W-CRACK-CLOSING`(눌려 닫힌 곳의 반력이 너무 작음: 엔진 문서의 눌린 모서리 균열에서 온전한 반력의 0.67과 0.73, spectral은 0.97; `"none"`에서는 띠가 미끄러질 때, 즉 제 면을 따라 전단된 평평한 모서리 균열, 열고 미끄러뜨린 균열, 제 면을 따라 미끄러진 관통 균열에서도 나오며 그때 반력은 맞을 수 있음); 어떤 분할이든 띠가 마찰 없는 균열이 견딜 수 없는 견인력을 그 에너지의 1 % 이상 지니면 `W-BAND-LOCKING`(반력이 너무 큼: 100 nm 전단하고 1 nm 누른 관통 균열에서 spectral이 온전한 법선력의 12.3배), 또 닫힌 균열이 없는 곳에서 `"volumetric-deviatoric"`이나 `"spectral"`의 주어진 하중에서의 에너지가 같은 손상의 분할 `"none"`과 5 % 넘게 다를 때(D = (Π_s − Π_n) / max(E_s, E_n), Π는 변형 에너지에서 하중의 일을 뺀 것; 5 % 근처에서 이는 힘 비교와 다를 수 있음; 예제 판에서 l = 0.36 mm일 때 spectral 1.6 %로 조용; 당겨 연 관통 균열은 조용, 엔진 문서 참조) |
| `physics.<name>.length_scale` | 필수, > 0: 정규화 길이 l, 손상 띠의 폭 |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`, 3D 역학 종류의 규칙 |
| `physics.<name>.prescribed_displacement` | 하중계수 1에서의 `{boundary: {"x"?: L, "y"?: L, "z"?: L}}`, `mechanics.plasticity3d`와 같음; 지지와 지정 변위가 함께 모든 강체 운동을 묶어야 함 |
| `physics.<name>.traction` | 하중계수 1에서의 `{boundary: [tx, ty, tz]}`, 고정된 전역 벡터 |
| `physics.<name>.load_factors` | 필수: 유한한 수 1~500개; 모든 지정 변위와 견인력에 차례로 곱함(줄어들 수 있음: 제하) |
| `physics.<name>.initial_cracks` | 꼭짓점 3~16개의 평면 볼록 다각형 0~20개 `{"polygon": [[x, y, z], ...]}`(단위 붙은 길이) |
| `physics.<name>.residual_stiffness` | [0, 0.01]의 k, 없으면 1e-6 |
| `physics.<name>.damage_tolerance`, `energy_tolerance` | 엇갈림 반복의 정지 규칙, 없으면 1e-4와 1e-8(3D 엔진의 기본값) |
| `physics.<name>.staggered_iteration_limit` | 1 이상, 없으면 2000: 한 하중 단계의 반복 수 |
| `physics.<name>.linear_solver` | `"auto"`(없을 때: 자유 변위 미지수 60,000개까지 SuperLU, 그 위는 AMG-CG), `"direct"` 또는 `"amg-cg"`(PyAMG 필요, `galerkin[amg]`) |
| `physics.<name>.save_history` | `"damage"`(없을 때), `"all"` 또는 `"none"`: `fields.npz`가 담는 단계별 필드 |
| `physics.<name>.maximum_saved_bytes` | 1 이상, 없으면 1 GiB: `fields.npz`(압축 전)의 최대 크기 |
| `physics.<name>.accept` | `{code: reason}`: `--strict`를 위해 경고를 확인함. `--strict`는 실행이 더한 경고를 모두 거부함(`W-RESOLUTION`, `W-LENGTH-SCALE`, `W-LOAD-STEP`, `W-CRACK-CLOSING`, `W-BAND-LOCKING`, `W-STRENGTH`, `W-POISSON`, `W-PHASE-FIELD-STORAGE`, `W-PHASE-FIELD-COST`; `W-PHASE-FIELD-ENGINE`은 `{클래스나 글: 이유}`로). 모든 physics 항목이 받음 |
| `mesh.element_size`, `mesh.controls` | 3D 경로; 균열이 달릴 수 있는 곳을 세분(같은 재료의 상자 특징과 그 자신의 `element_size`) |

구성 요소의 재료는 하나입니다(빈 공간 특징은 구멍). 두 번째 재료, `plane`, `gauge_pressure`, 체적력, 중력, 열 키,
`element_order`, `staggered_scheme`(3D 엔진은 교대 최소화만 있음), 물리 항목 위의 재료 상수는 이름으로 거부합니다. 빠진
선택 키는 `defaults_applied`에 나옵니다.

## 초기 균열

다각형은 묶인 손상이 됩니다. 메시 전에 다각형마다 확인합니다: 꼭짓점 3~16개가 영역 상자 안에 있고, 넓이가 있고,
꼭짓점이 크기의 1e-9 이내로 한 평면에 있고, 주어진 순서로 볼록해야 합니다(`physics.<name>.initial_cracks[i].polygon`에서
`E-DOMAIN`). 메시 뒤에는 다각형의 평면으로 자른 단면이 다각형과 양의 넓이로 겹치는 사면체를 모두 찾고 그 가장 긴 변 r
(지나는 사면체 전체의 최댓값)을 잡습니다. 묶음은 다각형에서 r만큼 더 나가므로, 물체 안에 있는 변을 먼저 균열 평면 안에서
r만큼 안으로 옮깁니다: 묶인 균열은 쓴 만큼 큽니다. 물체 경계 위의 변은 그대로 두고, 다른 초기 균열 위의 변(이음: 두
조각으로 쓴 균열은 한 조각처럼 묶임)도 그대로 둡니다. 첫 하중계수부터 그 다각형에서 r 이내의 모든 절점에서 손상을 1로
묶으므로, 묶인 부분이 지나는 사면체는 모든 절점에서 부서집니다. 그 부분과 쓴 변 사이의 사면체는 그렇지 않습니다. 옮긴
변이 넓이를 남기지 않는 다각형은 거부합니다(`physics.<name>.initial_cracks[i]`에서 `E-DOMAIN`; 메시지는 필요한 크기,
옮기는 변마다 안쪽으로 r보다 큼을 밝힘). 메시한 물체를 벗어나는 다각형(빈 공간을 지나거나 밖으로 나감)도 거부합니다.
다각형의 변은 경계 위에 있어도 됩니다.

띠는 다각형 양쪽으로 요소 하나에서 둘 폭입니다. 그 에너지는 숨기지 않고 보고합니다: 요약은 균열마다 `hold_radius`,
`held_nodes`, `crossed_tetrahedra`, `inner_edges_moved`와 `held_band_toughness`를 냅니다. 마지막은 반폭 r의 띠와 그 밖의 최적 분포가 갖는
넓이당 표면 에너지 Gc (1 + 2 r / (c_w l))입니다(AT2는 c_w = 2, AT1은 8/3). 예제에서 r = 0.080 mm이고 띠의 인성은
Gc = 8 N/m에 대해 11.2 N/m(1.40배)입니다. `fields.npz`는 `initial_damage`(묶인 절점에서 1)를 담습니다.

## 풀이 전의 크기와 비용

실행은 한 번 메시하고(모든 3D 종류처럼 3D 메시 추정 `E-MESH-ESTIMATE`(`mesh.element_count_limit`)가 먼저), 풀이 전에:

- 사면체 200,000개 초과 메시를 거부합니다(`mesh.element_size`에서 `E-DOMAIN`). 엔진 API
  `galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d`는 직접 부르는 사람에게 사면체 600,000개(그 `MAX_TETS`)까지
  받습니다;
- 엔진의 `MAX_FREE_DOFS`(300,000)를 넘는 자유 변위 미지수(`mesh`에서 `E-DOMAIN`)와 엔진의 `DIRECT_FORCED_LIMIT`(120,000)을
  넘는 강제 `"direct"`(`physics.<name>.linear_solver`에서 `E-DOMAIN`)를 거부합니다;
- 지지와 지정 변위를 만들고 강체 운동과 하중, 묶인 손상을 확인합니다;
- 저장 크기를 추정합니다: `physics.<name>.save_history`의 `I-PHASE-FIELD-STORAGE`가 `save_history`마다 `fields.npz`의
  바이트 수(압축 전: 절점 좌표, 사면체, 영역, 마지막 변위·손상·응력, 초기 손상, `save_history`가 고른 이력은 정확히 세고,
  요약 메타데이터는 추정), 절점과 단계 수, 엔진의 메모리 내 이력(하중계수 수 × 절점 수 × 7 × 8바이트)을 냅니다.
  `maximum_saved_bytes`의 4분의 1을 넘으면 `W-PHASE-FIELD-STORAGE`로 경고하고, 넘으면 `E-PHASE-FIELD-STORAGE`가 줄이는 세
  방법(더 적은 `load_factors`, `save_history` `"damage"` 또는 `"none"`, 더 거친 `mesh.element_size`)과 올릴 키를
  밝힙니다. 엔진의 `HISTORY_LIMIT_BYTES`(메모리 2 GiB)를 넘는 이력은 `physics.<name>.load_factors`에서 엔진의 수치와 함께
  `E-PHASE-FIELD-STORAGE`입니다;
- 비용을 추정합니다: `mesh`의 `I-PHASE-FIELD-COST`가 사면체 수, 자유 미지수, `"auto"`가 고를 풀이기, 엇갈림 반복당 초,
  균열 개시 아래 단계(반복 10회)와 균열이 시작되는 단계(반복 한도 2,000회까지), 이력을 포함한 최대 메모리를 내고, 작은
  메시(사면체 약 10,000개 미만)에서는 추정이 하한이라고 덧붙입니다(요약의 `estimates`도 `lower_bound`와 함께 그렇게 말함).
  사면체 50,000개 초과(엔진 문서의 현실적인 크기)나 개시 단계가 1시간을 넘을 것으로 추정되면 `W-PHASE-FIELD-COST`로
  경고합니다. 시간으로는 거부하지 않습니다;
- 가장 긴 사면체 변이 l/2를 넘으면 `mesh`에서 비율과 함께 `W-RESOLUTION`을 경고합니다.

비용 추정은 엔진 문서의 측정표([비용과 현실적인 크기](../galerkin/phase_field_fracture3d.md#비용과-현실적인-크기),
한 스레드)를 보간합니다: 엇갈림 반복당 초는 직접 풀이가 사면체 48,000개에서 10.1 s, 196,608개에서 178.8 s, AMG-CG가
196,608개에서 19.0 s, 511,104개에서 120 s이며, 풀이기의 두 점 사이는 로그-로그에서 직선이고 그 밖은 그 선분을 늘립니다.
`"none"`이 아닌 분할은 표의 스펙트럼 비율 30.2 / 19.0을 곱합니다(두 분할 모두 Newton 반복마다 강성을 조립합니다).
메모리는 직접 범위에서 0.8 GB × 사면체 수 / 48,000, AMG-CG 범위에서 2.1 GB × 사면체 수 / 196,608에 이력을 더합니다. 추정
시간은 모두 엔진 비용표를 측정한 기계 기준입니다. 약속이 아니라 길잡이이며, 로그는 측정한 반복당 시간을 옆에 적습니다.

## 실행

실행기는 E, ν, Gc, l, 모델과 분할, 하중계수 1에서의 지정 변위와 견인력, 하중계수, 묶인 손상, `linear_solver`, 선택 키로
`solve_phase_field_fracture_3d`를 부릅니다. 문서 실행과 이 직접 호출은 바이트 단위로 같은 배열을 냅니다.

엔진이 내는 경고는 모두 진단이 되며, 코드와 하중 단계마다 하나입니다:
- `PhaseFieldResolutionWarning`(손상된 사면체나 손상 구동력이 가장 큰 사면체를 l/2보다 길게 남기는 단계; 엔진은 경로가
  멈출 때도 실행마다 한 번, `step_indices`와 `load_factors`를 담아 냄) → `physics.<name>.load_factors`의 `W-RESOLUTION`,
  밝힌 단계(0부터 셈)마다 하나;
- `PhaseFieldLoadStepWarning`(하중을 10 % 넘게 올리면서 균열을 (2 l)²보다 넓게 키운 단계; 실행마다 한 번, 그 단계와
  함께) → `physics.<name>.load_factors`에서 단계를 밝힌 `W-LOAD-STEP` 하나,
  [`mechanics.phase_field_fracture2d`](mechanics_phase_field_fracture2d.md)와 같음;
- `PhaseFieldCrackClosureWarning`(평면 엔진의 클래스; `"none"`이나 `"volumetric-deviatoric"`에서 눌려 닫히거나 전단된 균열, 실행마다
  한 번) → `physics.<name>.split`에서 단계를 밝힌 `W-CRACK-CLOSING` 하나;
- `PhaseFieldBandLockingWarning`(평면 엔진의 클래스; 마찰 없는 균열이 견딜 수 없는 견인력을 지니는 띠, 모든 분할, 실행마다
  한 번) → `physics.<name>.split`에서 단계를 밝힌 `W-BAND-LOCKING` 하나; 상수와 측정한 반력은
  [엔진 문서](../galerkin/phase_field_fracture3d.md#한계)에 있음;
- 길이 척도 경고(l이 물체의 중간 치수의 4분의 1 초과) → `physics.<name>.length_scale`의 `W-LENGTH-SCALE`;
- `PhaseFieldStrengthWarning`(손상되지 않은 사면체의 평균 최대 주응력이 균일 강도의 0.8 초과) →
  `physics.<name>.length_scale`의 `W-STRENGTH`, 비율과 함께;
- 비압축성 근처 경고(ν가 0.49 초과) → `materials.<m>.poisson_ratio`의 `W-POISSON`;
- 그 밖의 경고 → `physics.<name>`의 `W-PHASE-FIELD-ENGINE`: 그 클래스, 이어서 엔진의 메시지. `W-ENGINE`처럼
  그 `accept`는 경고마다 그 클래스나 글의 일부로 이름을 댐:
  `{"W-PHASE-FIELD-ENGINE": {"<클래스나 글>": "<이유>"}}`.

풀이의 거부:
- 엔진의 거친 메시 거부(가장 긴 변이 l/2 이하인 사면체 없음) → `physics.<name>.length_scale`에서 `E-DOMAIN`;
- 수렴하지 않는 하중 단계(galerkin의 `PhaseFieldConvergenceError`) → `physics.<name>.load_factors`에서
  **`E-PATH-STOPPED`**, 2D 종류의 조언과 함께: 엇갈림 반복 한도에서는 "raise staggered_iteration_limit or lower the load
  step"; 하위 문제 안의 실패(활성 집합 순환, KKT 잔차, 변위 Newton 한도, 받아들여지지 않은 AMG-CG 풀이)에서는 한도를
  올려도 도움이 되지 않는다고 말하고, 물체가 견인력 아래서 분리되면 변위를 지정하라고 합니다. 수렴한 단계는 오류의
  `partial` 결과로 남고(다시 풀어서: 같은 산술이라 같은 배열), `simcase run`은 `complete: false`, `stopped`와 함께 저장합니다.
  첫 계수에서 멈춘 경로는 아무것도 남기지 않습니다;
- PyAMG 없이 `"amg-cg"`(또는 자유 미지수 60,000개 초과의 `"auto"`) → `physics.<name>.linear_solver`에서 `galerkin[amg]`를
  밝힌 `E-CONTRACT`;
- 유한하지 않은 결과 → `E-DOMAIN`; 엔진의 다른 `ValueError` → `physics.<name>`에서 `E-CONTRACT`.

## 결과

`mechanics.phase_field_fracture3d-result-v1`, 배치 `phase-field-fracture3d-p1-node-tet-regions-v1`.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | 메시 |
| `load_factor` | (K,) | 1 | 수렴한 계수 |
| `displacement`, `damage` | (N, 3), (N,) | m, 1 | 마지막 계수에서 |
| `stress` | (T, 3, 3) | Pa | 마지막 계수에서: 열화 응력 g(d) σ⁺ + σ⁻ |
| `initial_damage` | (N,) | 1 | 초기 균열이 묶는 절점에서 1, 나머지 0 |
| `damage_history` | (K, N) | 1 | 계수마다; `save_history` `"damage"`(단계당 8 N바이트) 또는 `"all"` |
| `displacement_history` | (K, N, 3) | m | 계수마다; `save_history` `"all"`(손상과 함께 단계당 32 N바이트) |

요약은 정규화(`crack_density`, `split`, `length_scale`, 선택 키), `linear_solver`(준 것과 쓴 것), `save_history`,
`uniform_strength`, `estimates`(저장·메모리 바이트 수, 추정과 측정한 엇갈림 반복당 초, 추정한 단계 시간), `initial_cracks`,
`load_factors`, `complete`, `steps`를 더합니다. `steps`는 수렴한 계수마다 그 값, 엇갈림 반복 수, 마지막 손상 변화, 최대
손상, 선형 풀이기와 그 켤레 기울기 반복 수, 지지와 지정 변위마다의 반력(`reaction_force`, N; 두 이름이 묶는 (절점, 성분)은
3D 역학 종류처럼 일관된 경계 견인력으로 나눔), 변형 에너지, 파괴 에너지, 외부 일(J)을 담습니다.

## 검증

기준은 구현 전에 등록했습니다(2026-12-23). 테스트: `tests/simcase/test_mechanics_phase_field_fracture3d.py`.

| | 확인 | 기준 | 측정 |
|---|---|---|---|
| S1 | 예제 대 테스트가 자기 인수로 부른 `solve_phase_field_fracture_3d`: 묶인 절점을 다른 방법(다각형 바로 위아래의 점 2,562개 격자를 담는 사면체와 직사각형 자체의 거리 공식)으로 찾고, 지지와 하중은 경계 태그로 줌; `fields.npz`에서 다시 읽은 메시에서도 | 모든 배열의 SHA-256 같음 | 같음; 묶인 부분이 지나는 사면체는 모든 단계에서 d = 1 |
| S2 | 같은 물체를 mm와 m로(사면체 3,072개, 계수 하나) | 상대 1e-10 이하(손상은 절대) | 사면체 동일; 절점, 변위, 손상, 반력이 1e-10 이내 |
| S3 | 엔진 T2의 균일 봉을 문서로(AT1과 AT2, ν = 0, k = 0, 세 면에 롤러), 제하·재부하를 포함한 계수 70개: `right` 반력에서 얻은 응력 | 상대 1e-8 이하(응력 0 근처는 엔진의 바닥값) | 충족; `W-LENGTH-SCALE`과 `W-STRENGTH`를 보고(봉이 4 l보다 작고 강도를 넘음) |
| S4 | 모서리 균열 판(1 × 2 × 0.1 mm, a = 0.3 mm, l = 0.06 mm, l/a = 0.2, 양쪽 면 uz = 0; meshloom 경로, 균열 선을 따라 높이 0.12 mm 상자에서 0.02 mm, 나머지 0.1 mm: 사면체 16,178개)을 한 단계에 2D 단면의 날카로운 노치의 Griffith 변위 U_c = U √(Gc / J(U))(`galerkin.fracture.crack_tip_integrals`, 100 × 200 격자, U_c = 0.6845 µm)의 0.8배와 1.3배로, 분할 `"none"`; 앞 = 묶인 띠 밖에서 d ≥ 0.9인 절점의 최대 x | 0.8배에서 전진 < 2 l, 1.3배에서 ≥ 2 l, 두 모델 | AT2: 0.8배에서 −4.68 l(그런 절점은 균열 입구의 하나: x = 0.019 mm, y = 0.042 mm, z = 0 면), 1.3배에서 11.67 l(리가먼트 관통); AT1: 0.8배에서 0(그런 절점 없음), 1.3배에서 11.67 l; 모두 296초(느린 표시) |
| S5 | 거부와 경고의 코드와 경로, 등록대로 풀이 전(호출되면 실패하는 함수로 엔진을 바꿔서); 사면체 200,000개 거부(245,760개)와 비용 경고(98,304개)를 풀지 않고 `check_phase_field_fracture3d`로; `maximum_saved_bytes`로 일으킨 저장 경고와 거부; 엔진의 한계; 엔진 경고마다 그 진단, 코드와 단계마다 한 번; 멈춘 경로; 스펙트럼 분할의 구속 압축 정육면체 | 등록대로 | 충족; 정육면체의 손상은 스펙트럼 분할에서 0, `"none"`에서 1e-6 이상 |
| S6 | 파일 넷, 결과 형식, 저장한 모든 필드의 단위(등록부에서); 경계별 반력의 합 = 엔진의 반력; `save_history`마다 압축 전 `fields.npz` 대 `I-PHASE-FIELD-STORAGE`(12단계, 사면체 3,072개) | 정확; 반력의 1e-12 이하; 1 % + 64 kB 이내 | 충족: 595,444바이트 대 추정 559,264(`"damage"`), 919,396 대 882,400(`"all"`), 487,136 대 451,552(`"none"`); 배열은 정확히 세고 남는 36~37 kB는 요약 메타데이터 |
| S6 | 비용 추정 대 측정한 엇갈림 반복당 시간 | 3배 이내 | 예제(사면체 12,288개, 체적–편차) 추정의 1.9~2.2배; S4 판(16,178개, `"none"`) 1.7~2.6배: 충족. 다른 테스트가 푸는 작은 메시: 사면체 3,072개(0.1 mm 메시) 한 단계에서 4.8배(12단계에서 2.8배; 기본 실행의 두 단계에서 3.60배로 3배를 넘음: 기록한 측정이며 등록한 사례가 아님), 768개 5.6~7.9배, 사면체 192개 봉 25배: 이것들은 **등록, 미충족**. 테스트 사례가 아님: 스펙트럼 분할의 예제 8.3배 |
| S7 | 슬롯 표와 등록부 테스트, 단위 검사, `test_conventions.py`, `test_layers.py`, API 검사, 문서 형식 확인 | 통과; 새 종류의 이름 밖으로 허용 목록이 늘지 않음 | 충족: 테스트 2,196개 통과(등록부, 슬롯, 제공자, 결과 형식, Studio 단위, physmat 단위와 API 검사, galerkin API 단위 검사, `test_conventions.py`, `test_layers.py`, 읽기와 예제 표, simcase-galerkin 가져오기 규칙); `python tools/check_rules.py` 통과; 허용 목록은 이 종류의 이름(등록부 행, 슬롯 표, 기능 표 행)만 늘어남 |

결함 주입(모듈에 넣었다가 되돌림, 테스트 파일의 풀 요청 선택으로): (I1) l을 구성 요소 단위로 변환 없이 읽기: 테스트 7개
실패(S1, S2, S3, 거친 메시 거부, 멈춘 경로); (I2) 묶는 반지름을 반으로: 1개(엔진과 비교한 S1; 묶인 부분이 지나는 사면체가 모두 d = 1인지
보는 직접 확인은 예제의 구조 메시에서 여전히 통과; 검토 A 수정 전에 잰 것); (I3) 하중계수를 두 번 곱하기: 5개(S1, S3, 엔진 경고 단계, 멈춘 경로);
(I4) 수렴 오류 삼키기: 1개(멈춘 경로); (I5) 이력 바이트를 한 단계로만 셈: 3개(`"damage"`와 `"all"`의 S6, 표 확인); (I6)
분할 무시: 2개(S1과 구속 정육면체); (I7) 비용 경고 문턱을 500,000으로: 1개(사면체 50,000개 경고).
이 개수는 아래의 slow 이동 전 선택에서 잰 것입니다.

**기본 선택과 slow 선택(2026-12-24).** 배포 예제의 풀이(약 11 s, 그 시험들이 나눠 씀)와 더 긴 문서 실행은 slow로 표시하고
`tools/shards/added/simcase-phase-field-fracture3d.json`에 올려, 기본 선택(`-m "not slow"`)과 풀 요청 단계에서 빠지고 `main`의
전체 실행에서 돕니다. slow: 0.07 mm 배포 예제의 모든 시험(엔진과 비교한 S1, 지나는 사면체가 모두 부서짐, 다시 읽은 메시, 경고 없는
예제, S6의 파일·반력·비용, 검토 A의 묶음), S4, S5의 멈춘 경로와 거의 비압축성 재료, S6의 저장 크기 셋, 검토 A의 두 메시 반력. 기본
선택은 S2의 0.1 mm 메시(l = 0.3 mm)에서 S1(엔진과 모든 배열의 SHA-256이 같음, 두 단계, 묶인 부분이 지나는 모든 사면체가 모든 단계에서
부서짐)과 S6의 파일·반력을, 배포 메시에서는 풀이 없이
`crack_hold`로 검토 A의 묶음(쓴 앞날 너머에 묶인 절점 없음, 묶음이 앞날까지 닿음, 모서리 하나 옮김)을 검사합니다. 엔진 시험과 함께
3D 상장 시험의 기본 선택은 스레드 하나에서 48~53 s(시험 132개, slow 39개)이며, 전에는 129 s였습니다.

**S6의 비용 행은 기록한 측정입니다(2026-12-24).** 엇갈림 반복당 시간은 기계에 따라 다릅니다. 여기서는 3배 기준을 충족했지만(표의 비율),
같은 시험을 더 느린 실행에서 재면 3.5배였습니다. 그래서 시험은 더 이상 시간을 단언하지 않고, 어느 기계에서나 성립하는, 추정이 기대는
개수를 단언합니다: 추정의 사면체 수는 메시의 것이고, 자유 변위 미지수는 3 N에서 시험 자체의 지지가 묶는 성분을 뺀 것이며, 솔버는
엔진이 고른 것(direct)이고, 반복당 시간은 그 개수에서 읽은 엔진 문서의 표 값이며, 실행의 어느 단계도 추정이 균열 개시 전 단계에 주는
엇갈림 반복(10회; 예제는 3회와 2회)보다 많이 돌지 않습니다. 이를 배포 예제(slow)와 0.1 mm 메시(기본)에서 확인하고, 잰 비율은
출력합니다(예제 2.66배; 0.1 mm 메시 3.60배로 3배를 넘음. 기록한 측정이며 등록한 사례가 아님: 기준은 배포 예제에
등록했음). 기준과 표에 기록한 비율은 바뀌지 않습니다.

비용이 빗나간 곳은 표의 가장 작은 점(사면체 48,000개) 아래로 늘린 선이 맞지 않는 곳입니다. 사면체 수천 개에서는 반복당
시간을 선형 풀이 밖의 반복당 일이 정하며 표는 그것을 재지 않으므로 추정이 작습니다. 완전히 부서진 띠가 있는 스펙트럼
분할은 표의 균열 없는 사례보다 엇갈림 반복당 Newton 풀이가 많습니다(예제에서 엇갈림 반복 5회에 선형 풀이 69회, 체적–편차
분할 18회, `"none"` 7회). 표는 엔진 문서의 것이므로 추정을 그대로 보고하고 이 메시에 맞추지 않습니다. 추정은 경고가 다루는
메시, 사면체 50,000개 초과를 위한 것입니다.

### 검토 A: 쓴 만큼 크게 묶는 초기 균열

이 수정 전에는 쓴 다각형에서 r 이내의 모든 절점을 묶어, 묶인 균열이 물체 안의 변을 r만큼 넘었습니다. 출하 예제를
`"none"` 분할로, 윗면을 한 단계에 2 nm 올려 검토가 잰 값(쓴 앞면 0.3 mm):

| 요소 크기 | 묶인 x 끝, 전 → 후 | 윗면 반력, 전 → 후 | 후 / 앞면 너머 묶지 않음(검토) |
|---|---|---|---|
| 0.09 mm(사면체 6,144개) | 0.375 → 0.298 mm | 4.15 → 4.82 mN | 4.82 / 4.82 mN |
| 0.07 mm(12,288개, 출하) | 0.344 → 0.289 mm | 4.37 → 4.85 mN | 4.85 / 4.85 mN |
| 0.05 mm(24,576개) | 0.344 → 0.289 mm | 4.41 → 4.88 mN | 4.88 / 4.80 mN |

반력은 14, 10, 8 % 낮았고, 이제 거친 메시와 출하 메시가 0.5 % 안에서 맞습니다(전에는 5 %). 기준(거친 메시가 출하
메시의 2 % 이내)은 검토의 측정 뒤에 정했으며(사후) 충족합니다(`test_a_the_reaction_of_the_held_crack_agrees_on_two_meshes`).
또 확인: 쓴 앞면 너머에 묶인 절점이 없고 앞면에서 r 이내에 묶인 절점이 있음; 두 조각(x = 0~0.15 mm와 0.15~0.3 mm)으로
쓴 균열은 한 조각과 같은 절점을 묶고 이음 변은 옮기지 않음; 출하 메시에서 0.05 mm 길이의 균열은 필요한 크기를 밝히며
거부함.

이로 바뀌는 기록 값(전 → 후): S4 판의 개시 단계 엇갈림 반복 55 → 61회(AT2, 1.3)와 46 → 50회(AT1, 1.3)이므로 현실적
크기 메모의 "46~55회"는 이제 "50~61회"; 묶인 절점 454 → 398개; 예제의 묶인 절점 90 → 75개. S4의 앞면(AT2 0.8에서 −4.68 l, 1.3에서 11.67 l;
AT1 0과 11.67 l), 예제의 r = 0.080 mm와 띠 인성 11.2 N/m, 그 메시, S6 크기와 비용 비율(예제 2.0, 판 1.7~2.1)은 그대로입니다.

## 한계

- 엔진의 한계가 그대로 적용됩니다([3D 상장 파괴](../galerkin/phase_field_fracture3d.md)): 준정적, 미소 변형, P1 사면체,
  교대 최소화만(과완화 방식 없음), 적응 세분 없음; 그 검증의 열린 항목(T1, T5, T7(b))은 여기서도 열려 있습니다.
- 문서 하나에 사면체 200,000개까지. 균열이 시작되는 단계는 엇갈림 반복 수백~수천 회가 걸릴 수 있어(엔진 문서; S4 판은
  50~61회), 사면체 50,000~200,000개에서는 한 스레드로 몇 시간이 걸릴 수 있습니다.
- 구성 요소당 재료 하나; 평면 볼록 초기 균열만(원판은 꼭짓점 16개까지의 다각형으로; 굽거나 갈라진 균열 없음); 하중계수
  하나에 비례하는 하중(움직이는 경계장 없음); 이력장 비가역성 없음.
- 메시에 묶은 균열 띠는 양쪽으로 요소 하나에서 둘 폭이라 초기 균열 에너지가 Gc × 넓이보다 큽니다(예제에서 1.40배).
  균열이 놓인 곳을 세분하십시오.
- `refine near initial_cracks` 메시 키는 없습니다: 예상 경로를 따라 같은 재료의 상자 특징과 그 자신의 `element_size`로
  세분하거나(meshloom 경로), 돌출 경로에서는 더 고운 `mesh.element_size`를 씁니다.
- 비용 추정은 엔진 문서의 표입니다. 작은 메시는 표를 늘린 선보다 사면체당 느리고(검증 참조), 묶인 띠가 있는 스펙트럼
  분할은 반복당 Newton 풀이가 더 많습니다.
- Studio에 없음.
