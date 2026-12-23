# 상자 안 균열의 응력 확대 계수(`mechanics.crack3d`)

[English](../../../../../packages/simcase/mechanics_crack3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.crack3d`는 등방 재료 하나로 된 상자 안의 평면 균열 하나에서 앞면을 따라 J 적분과 응력 확대 계수 K_I, K_II, K_III를 구합니다. 상자, 균열의 모양과 크기, 지지, 하중을 적으면 됩니다. 메시는 실행이 만들므로 메셔도, 슬릿이 있는 메시도 필요 없습니다. 10절점 사면체로 선형 탄성을 풀고 [`galerkin.fracture3d.crack_front_integrals`](../galerkin/fracture3d.md)로 값을 냅니다. Python과 명령줄에서 실행하며 Studio에서는 열리지 않습니다.

예제 [`surface_crack_plate.json`](../../../../../../examples/simcase/surface_crack_plate.json)은 60 × 10 × 60 mm 강판의 절반입니다. 깊이 3 mm, 길이 10 mm인 표면 균열이 있고 100 MPa로 당깁니다. 최대 K_I은 가장 깊은 점의 8.44 MPa·m^(1/2)이고 공개된 식과 2.1 % 안에서 맞습니다. 스레드 하나로 약 25초 걸립니다.

```sh
python -m simcase run examples/simcase/surface_crack_plate.json
```

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/surface_crack_plate.json"))
result.front.position                                # (P, 3) m, the vertices of the crack front in order
result.front.opening_stress_intensity_factor[0]      # (P,) N/m^(3/2), the first integration tube; nan at a free surface
```

## 균열

형상은 `3d` 구성 요소 하나이고 `domain`과 `background` 재료만 있으며 피처는 없습니다. 균열은 `physics.<n>.crack`에 적습니다. 균열면은 `normal`(`"x"`, `"y"`, `"z"`)에 수직이고 상자 안에 있어야 합니다.

| `shape` | 키 | 균열 |
|---|---|---|
| `"elliptical"` | `position`(중심), `semi_axes`(균열면의 두 축마다 길이) | 중심이 상자 안이면 **묻힌 균열**, 한 면 위이면 **표면 균열** |
| `"through"` | `mouth_face`, `mouth_position`(그 면 위에 있는 균열의 한 점), `length` | 한 면에서 안으로, 곧은 앞면으로 폭 전체를 지남 |

**대칭면.** 면에 `"roller"`를 주면 대칭면이 됩니다. 타원 균열의 중심을 그런 면 위에 두면 절반만, 그런 두 면의 모서리에 두면 1/4만 모형화합니다. 예제는 `x0`에서 이렇게 합니다. 롤러 없이 중심이 모서리에 있으면 모서리 균열이 되므로 거부합니다.

`integration_annulus_radii`는 선택입니다. 앞면 둘레 관의 반지름 [안, 밖] 쌍입니다. 기본은 관 둘입니다. 큰 관의 바깥 반지름은 r = min(작은 반축이나 길이의 0.6, 앞면의 가장 작은 곡률 반지름의 0.85, 가장 가까운 면까지 거리의 0.9)이고, 두 관은 (r/2, r)과 (r/2, 0.75 r)입니다. 한 쌍만 주면 실행이 두께가 절반인 관과 견줍니다. 어느 쪽이든 K가 0.5 %보다 많이 다르면 경고합니다. 이 경고를 가볍게 보지 마십시오. 거친 메시에서 납작한 타원의 끝은 K가 몇 % 틀렸고, 0이어야 하는 K_II가 K_I 5.2 MPa·m^(1/2)인 자리에서 2.0이었습니다.

## 메시, 지지, 하중

- **`mesh.element_size`**(필수)는 균열 앞면에서의 크기입니다. 멀어질수록 요소가 커집니다. 첫 층이 관 안에 들어가야 하므로 약 r/2.9를 넘을 수 없습니다. 넘으면 쓸 수 있는 가장 큰 크기를 알려 주고 거부합니다.
- **`supports`**: `x0`–`z1` 면에 `{면: "fixed" | "roller"}`. 하중이 균형을 이루는 방향의 움직임은 막지 않아도 됩니다. 그때는 실행이 상자의 꼭짓점을 잡으며 그 반력은 0입니다. 양 끝을 당기는 판에는 이것이 맞는 모형입니다. 끝을 고정하면 판이 가늘어지지 못해 K가 달라집니다(균열 반지름의 5배 거리에서 5 %).
- **`traction`**, **`gauge_pressure`**를 면마다 줍니다. 나머지 면과 균열면은 자유입니다. 체적력, 균열면 하중, 강제 변위, 열은 거부합니다.

변위 미지수는 360,000개까지입니다. 140,000개를 넘으면 반복법으로만 풀며, 얇은 상자는 거부될 수 있습니다(`E-MESH-COUNT`). 정육면체에 가까운 상자에서 350,000개는 13분, 1.4 GB에 풀렸고 760,000개는 풀리지 않았습니다. 균열 앞에 남은 두께가 얇으면 훨씬 일찍 실패할 수 있습니다. 두께의 0.8까지 깊은 균열에서는 237,000개가 풀리지 않았습니다.

**표면 균열이 열린 면에는 하중을 줄 수 없습니다.** 그러면 앞면의 끝에서 K를 구할 수 없으므로 거부합니다. 폭 전체를 지나는 균열은 그런 면에 하중이 있어도 됩니다.

## 결과

`fields.npz`에는 메시, `displacement`, `stress`, 절점 힘과 앞면을 따른 다음 배열이 있습니다.

| 배열 | 뜻 |
|---|---|
| `front_position`, `front_arc_length`, `front_node_ids` | 순서대로 앞면의 꼭짓점 P개 |
| `opening_`, `sliding_`, `tearing_stress_intensity_factor` | K_I, K_II, K_III. 관마다 한 행 |
| `j_integral`, `energy_release_rate` | J와, K로 구한 같은 값 |
| `front_end_condition` | 0 끝이 아님, 1 `symmetry_plane`(대칭면), 2 `free_surface`(자유 표면), 3 `loaded_face`(하중을 받는 면), 4 `unevenly_held_face`(고르지 않게 잡힌 면) |

`summary.json`에는 각각의 최댓값과 자리, 끝마다의 조건 `front_ends`, `published_comparison`, `rounding`(`checked`와, 반올림이 변위와 변형률을 아직 얼마나 움직였을 수 있는지: [가늘고 긴 물체의 반올림](../galerkin/elasticity3d.md#가늘고-긴-물체의-반올림)), `warnings`가 있습니다.

**자유 표면에서 K는 뜻이 없습니다.** 앞면이 자유 표면과 만나는 곳의 특이성은 제곱근 꼴이 아닙니다. 그 꼭짓점의 값은 nan이고, 끝은 `free_surface`로 표시하며, 로그와 요약에 최대 K가 그 끝을 뺀 값이라고 적습니다. 바로 옆 꼭짓점에는 값이 있지만 다른 곳보다 요소 크기에 더 좌우됩니다. 하중을 받는 면의 끝도 같습니다.

**꼭짓점 하나의 값입니다.** `galerkin.fracture3d`가 기본으로 주는 평균이 아닙니다. 여기서는 요소가 앞면을 따라 되풀이되어 이웃 꼭짓점 사이에 흔들림이 없고(아래 표면 균열에서 최대 0.55 %), 평균하면 앞면을 따라 변하는 K가 무뎌집니다(꼭짓점 16개인 원형 균열의 전단에서 4.3 %).

**공개된 식과의 비교.** 표면 균열이면 `published_comparison`이 꼭짓점마다 Newman–Raju 식(NASA TM-83200, 1981)의 K_I과 가장 큰 차이를 줍니다. 저자들은 자기 유한요소 결과와 약 5 %라고 적었습니다. 식의 적용 범위 안에서만 줍니다.

- 균열면과 나란한 두 면에 같은 인장, 다른 하중 없음, 대칭면 말고는 지지 없음
- 균열이 폭의 가운데, a ≤ c, a/c > 0.2, c/b < 0.5, 하중을 받는 면까지 b 이상(a 깊이, c 표면 길이의 절반, b 폭의 절반)

아니면 `available`이 false이고 `reason`에 까닭이 있습니다. 저자들의 범위는 더 넓어 a > c와 a/c ≤ 0.2도 다루지만 여기에는 넣지 않았습니다.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

2026-12-23에 구현하기 전에 등록했습니다. 시험은 `tests/simcase/test_mechanics_crack3d.py`, ν = 0.3, h는 `element_size`, Linux, Python 3.12입니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| C1 | 실행과, 시험이 직접 부른 `solve_elasticity_3d`·`crack_front_integrals` | 같음 | 같음 |
| C2 | 표면 균열과 Newman–Raju 식, h = a/10, 표면에서 π/8부터 π/2까지: a/c, a/t = 1, 0.2; 0.6, 0.4; 0.4, 0.6 | 5 % | 1.05, 2.05, 4.04 % |
| C3 | 원형 균열, 1/4 모형, 인장, 반지름 16배의 상자, 닫힌 식, h = a/5와 a/10 | a/10에서 2 % | 0.45, 0.47 % |
| C3 | 같음, h를 줄이면 줄어듦 | 줄어듦 | **등록, 미충족**: 0.45 % 다음 0.47 % |
| C4 | 폭 전체 균열, a/b = 0.5, 평면 변형률, Tada 식, h = a/20 | 1.5 % | 1.41 % |
| C5 | 1/4과 온 원형 균열, 온 메시는 1/4의 거울상을 이은 것 | 3e-4 | 1.3e-4 |
| C6 | 길이 1e-9–1e3 m, x와 y를 향하도록 돌린 상자 | 1e-9 | 충족 |
| C7 | 코드와 경로를 갖춘 거부 | 모두 | 모두 |
| C8 | 기본 관 둘의 K | 0.5 % | 충족. 더 크면 경고 |
| C9 | 식이 범위 바로 안에서는 답하고 바로 밖에서는 답하지 않음 | 모두 | 모두 |
| C10 | 끝을 자유 표면과 대칭면으로 표시 | 모두 | 모두 |

**C3.** h를 줄여도 오차가 줄지 않으며, 까닭은 일부만 압니다. 무한체와 비교하므로 사후에 확인을 하나 정했습니다. 유한한 상자 탓이라면 상자를 두 배로 키웠을 때 h = a/10의 오차가 절반 아래로 줄어야 합니다. 0.47 %에서 0.29 %로 줄었을 뿐 절반 아래가 아니므로, 상자는 일부만 설명합니다. 그 큰 상자에서는 h를 줄이면 오차가 0.50 %에서 0.29 %로 줄어듭니다. 가장 큰 차이는 앞면의 끝, 대칭면 위에 있습니다. 실행이 온 균열에 만드는 메시에는 대칭면이 없는데도 튐이 있습니다. 작은 상자에서 앞면 꼭짓점의 번호가 시작하고 끝나는 꼭짓점과 양옆은 5.29–5.51 %, 나머지는 모두 5.38–5.41 %입니다. 판정은 그대로입니다.

**C5**는 첫 실행의 두 메시가 거울상이 아니어서 다시 등록했습니다. 실행이 1/4과 온 균열에 스스로 만드는 메시끼리는 K가 0.58 % 안에서 맞습니다.

일부러 넣은 다음 결함은 각각 시험 하나 이상을 실패시킵니다. 균열면 태그를 바꿈, 반축을 바꿈, 크기 검사를 뺌, 대칭면 표시를 뺌, 롤러를 풀어 둠, 식을 범위 밖에서 씀, 압력의 부호, 균형이 맞지 않는 하중을 받아들임.

## 한계

- 단순한 상자 안의 평면 균열 하나, 등방 선형 탄성 재료 하나만 다룹니다. 모서리 균열, 구멍, 필렛, 균열면의 접촉은 없습니다(겹치면 경고합니다).
- [피로 수명](crack_life.md)은 폭 전체 균열, 상자 안에 묻힌 원형 균열, 표면 균열에서 요청하면 구합니다(`results.crack_growth`). 다른 균열은 여러 실행의 K를 [`galerkin.crack_growth`](../galerkin/crack_growth.md)에 넣습니다.
- 독립 코드와 비교하지 않았습니다. macOS와 Windows에서 돌리지 않았습니다.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_mechanics_crack3d.py     # about a minute
python -m pytest -q -s -m slow tests/simcase/test_mechanics_crack3d.py        # about 7 minutes
```
