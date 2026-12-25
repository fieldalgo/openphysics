# 판과 쉘의 고유진동수와 좌굴(`mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`)

[English](../../../../../packages/simcase/mechanics_shell_modes.md) | **한국어**

[문서 홈](../../index.md)

[정적인 판과 쉘](mechanics_shell.md)의 직사각형을 쓰는 네 문서 형식입니다. 단면, 층, 곡면, 지지, 하중은 그 문서와 똑같이
적고 똑같이 검사합니다.

| 형식 | 답하는 것 | 엔진 |
|---|---|---|
| `mechanics.plate_modes2d`, `mechanics.shell_modes3d` | 하중 없는 구조의 가장 낮은 고유진동수 | [`galerkin.plate_shell_modes`](../galerkin/plate_shell_modes.md) |
| `mechanics.plate_buckling2d` | 균일한 면내 힘이 몇 배가 되면 판이 좌굴하는가 | [`galerkin.plate_shell_buckling`](../galerkin/plate_shell_buckling.md) |
| `mechanics.shell_buckling3d` | 하중이 몇 배가 되면 쉘이 좌굴하는가 | 같음 |

화면 없이 실행합니다(`simcase run`, `simcase.run`). Studio에는 이 형식의 화면이 없습니다.

**여기의 좌굴은 완전한 형상의 좌굴입니다. 첫 좌굴 이후는 풀지 않으며**, 실제 쉘은 초기 결함 때문에 훨씬 낮은 하중에서 좌굴할 수
있습니다. 설계 기준이 정한 저감 계수와 함께 쓰십시오.

```json
{
  "openphysics": "0.3",
  "name": "Axial buckling of a closed aluminium cylinder",
  "geometry": {"length_unit": "mm", "depth": null,
               "domain": {"xmin": 0, "xmax": 200, "ymin": -314.159265359, "ymax": 314.159265359}},
  "materials": {},
  "mesh": {"subdivision_count": [8, 32]},
  "physics": {"tube": {"type": "mechanics.shell_buckling3d", "surface": {"type": "cylinder", "radius": "100 mm"},
    "youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "thickness": "5 mm",
    "held": {"left": ["ux", "uy", "uz"], "right": ["uy", "uz"]},
    "line_force_density": {"right": ["-1000 kN/m", "0 kN/m", "0 kN/m"]},
    "mode_count": 3}}
}
```

`examples/simcase/shell_cylinder_buckling.json`이며, 몇 초 안에 끝나는 격자입니다. 임계 하중계수
9.25는 16 × 64칸의 9.41보다 1.7 %, 32 × 128칸의 값보다 3.4 % 낮습니다. 다른 예제는
`plate_modes_square.json`(알루미늄 판), `plate_shear_buckling.json`(전단을 받는 탄소 섬유 판. 전단을 뒤집으면 3분의 1
하중에서 좌굴함), `shell_modes_panel.json`(고정된 직교 적층 패널)입니다.

```python
from simcase import Document, run
tube = run(Document.load("shell_cylinder_buckling.json"))
tube.summary()["critical_load_factor"]     # {"value": ..., "unit": "1"}: 문서에 적은 하중의 몇 배
tube.arrays()["buckling_displacement"]     # (모드, N + E, 3), 가장 큰 성분이 1
```

## 키

판은 [`mechanics.plate2d`](mechanics_shell.md#키)의 키(`supports`, `membrane_supports`), 쉘은 `mechanics.shell3d`의
키(`surface`, `material_axis`, `held`)를 쓰고, 여기에 다음을 더합니다.

| 키 | 형식 | 뜻 |
|---|---|---|
| `mode_count` | 모두, 필수 | 1부터 100까지 |
| `mass_density` | 진동, 필수 | 등방 단면은 물리 항목에, 적층은 모든 층의 `materials.<m>`에. 층마다 제 밀도를 씀 |
| `membrane_force_per_width` | 판 좌굴, 필수 | [N_xx, N_yy, N_xy], N/m, **인장이 양수**, 균일. 평형은 검사하지 않음 |
| `gauge_pressure`, `traction`, `point_forces` | 쉘 좌굴 | `mechanics.shell3d`와 같음 |
| `line_force_density` | 쉘 좌굴 | `{변: [x, y, z]}`, 그 변 1 m당 N, 전역 축. 축 압축에 씀 |
| `pressure_load` | 쉘 좌굴, `gauge_pressure`가 있으면 필수 | `"fixed_direction"`만: 압력이 방향을 유지함. 표면을 따라 도는 압력은 쉘을 더 일찍 좌굴시킬 수 있으며, 긴 원통은 여기서 구한 계수의 3/4에서 좌굴함 |
| `prestress_held` | 쉘 좌굴 | 막력을 구하는 정적 해의 지지. `held`처럼 적고, 없으면 `held`와 같음. 좌굴 지지가 초기 응력을 막을 때, 예를 들어 끝이 아직 팽창할 수 있을 때 적음 |
| `accept` | 쉘 좌굴 | `{"W-PRESTRESS-SUPPORT-RELEASED": "이유"}`나 `W-LOAD-ON-SUPPORT`: 아래 경고를 인정함 |

쉘 좌굴 문서에는 하중이 하나 이상 있어야 합니다.

쉘 좌굴 문서에는 경고가 둘 있습니다. `simcase validate`에서도 나옵니다. 닫힌 곡면의 `bottom`과 `top`은 한 변, 곧 이음매로 봅니다.

- `W-PRESTRESS-SUPPORT-RELEASED`: `held`가 잡지 않는 성분을 `prestress_held`가 잡습니다. 정적 해에는 그 자리에 반력이 생기며,
  지지를 놓을 때 그 반력이 일정한 하중으로 남을 때만 답이 맞습니다.
- `W-LOAD-ON-SUPPORT`: 정적 해가 잡은 성분에 `line_force_density`가 있습니다. 그 힘은 지지로 바로 가서 아무것도 누르지 않습니다.
  좌굴할 때 잡히는 변에 하중을 주려면 `prestress_held`를 그 성분 없이 적으십시오. 잡힌 꼭짓점의 점하중도 마찬가지이며, 이것은
  알리지 않습니다.

풀기 전에 거부하며, 오류는 그 경로에 하나씩 나옵니다: 진동 문서의 하중(진동수는 하중 없는 구조의 것), 판 좌굴 문서의 압력이나
점하중, 좌굴 문서의 밀도, 온도, 쉘의 `membrane_force_per_width`, 그리고 정적 형식의 다른 거부. 0이거나 압축되는 곳이 없는
초기 응력, 너무 많은 모드, 강체 운동을 남기는 지지는 엔진이 거부하고, 그 문장이 해당 키로 돌아옵니다.

**격자.** 판은 칸의 대각선을 번갈아 놓습니다. `mechanics.plate2d`의 격자는 모두 한 방향입니다. 그래서 등방 판에서는 두 부호의
전단이 같은 계수를 줍니다. 대신 칸 수가 같아도 두 형식의 삼각형은 다릅니다. 닫힌 원통은 [정적 형식](mechanics_shell.md#키)처럼
`surface`에 `"closed": true`를 적습니다.

**크기.** 구조 전체를 분해하므로 한도가 정적 형식보다 낮습니다: 판은 삼각형 65,000개, 쉘은 20,000개입니다. 스레드 하나로 삼각형
64,800개인 판의 진동수에 143초와 3.9 GB, 18,432개인 쉘의 진동수에 227초와 5.2 GB, 같은 쉘의 좌굴에
469초와 6.5 GB가 들었습니다.

## 요약

진동: `frequency`(Hz, 오름차순), `modal_mass`(kg, 가장 큰 변위 성분이 1일 때).

좌굴, `plate_shear_buckling.json`의 예:

```json
"critical_load_factor": {"value": 11.092, "unit": "1"},
"load_factor": {"unit": "1", "values": [11.092, 12.311]},
"load_factor_scope": "each load factor multiplies every load of the document together",
"reversed_load_factor": {"value": -3.701, "unit": "1"},
"reversed_load_note": "the same loads reversed buckle the structure at 3.70097 times their size, ...",
"buckling_scope": "linear buckling of the perfect shape: nothing after the first buckling is solved, ..."
```

- `critical_load_factor`는 `load_factor`의 첫 값입니다. 1보다 작으면 문서에 적은 하중이 이미 좌굴 하중을 넘은 것이며, 로그에
  그렇게 나옵니다.
- **`reversed_load_factor`**는 음수이고, 같은 하중을 뒤집었을 때 원래 하중보다 늦지 않게 좌굴할 때만 값이 있습니다. 하중이 양쪽으로
  작용할 수 있으면 크기가 작은 쪽을 쓰십시오. `null`은 뒤집은 하중이 임계 하중계수 전에는 구조를 좌굴시키지 않는다는
  뜻입니다. 그 계수 자체는 계산하지 않았으므로, 뒤집은 하중에 좌굴하지 않는다는 뜻이 아닙니다. 어느 경우인지는
  `reversed_load_note`가 말해 줍니다.
- **더 높은 하중계수는 나중에 일어날 일이 아닙니다.** 좌굴하기 전 형상에 대한 같은 선형 문제의 다른 해입니다. 모든 요약과 로그의
  `buckling_scope`에 이 말이 나옵니다.
- 압력이 있으면 `pressure_load`와 `pressure_load_note`가 방향이 고정된 압력임을 다시 알려 줍니다.

모든 요약에 `rounding_error_estimate`와 `maximum_relative_residual`, 메시 개수가 있습니다. 앞의 것은 진동수의 제곱이나 하중계수에 반올림이
남긴 가장 큰 상대 오차이고(메시의 오차가 아님), 뒤의 것은 가장 큰 고유값 잔차로, [아주 얇은 구조](../galerkin/plate_shell_modes.md#아주-얇은-구조)에서는 값이
맞아도 클 수 있습니다. 닫힌 원통과 구면에는 `mesh.closed: true`, 적층에는 층과
강성이 있습니다.

## 결과

`<형식>-result-v1`이고, 배치는 `plate-modes2d-p2-tri-v1`, `plate-buckling2d-p2-tri-v1`, `shell-modes3d-p2-facet-v1`,
`shell-buckling3d-p2-facet-v1`입니다. `summary.json`, `fields.npz`, `model.json`, `log.txt`로 저장합니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `edges` | (N, 2 또는 3), (T, 3), (E, 2) | m | 메시. `edges`가 중점의 순서 |
| `frequency`, `modal_mass` | (모드,) | Hz, kg | 진동 |
| `load_factor` | (모드,) | 1 | 좌굴 |
| `mode_displacement`, `buckling_displacement` | (모드, N + E, 3) | — | [u_x, u_y, w] 또는 전역 축, 가장 큰 성분 +1. 크기에는 뜻이 없음 |
| `mode_rotation`, `buckling_rotation` | (모드, N + E, 2 또는 3) | 1/m | 같은 눈금 |
| `membrane_force_per_width` | (T, 3) | N/m | 좌굴: 하중계수 1의 초기 응력. 쉘은 각 면의 `frame_transform` 축 |
| `relative_residual` | (모드,) | 1 | |

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

기준은 구현 전(2026-12-23)에 등록했습니다. *봄*은 시제품에서 값을 미리 본 경우입니다. 시험:
`tests/simcase/test_mechanics_shell_modes.py`, 스레드 하나로 약 30초. V5의 32 × 32는 `OPENPHYSICS_PLATE_SHELL_FULL=1`일 때만
돕니다(CI에서는 돌지 않음. 마지막 실행은 2026-12-23, Linux, 수동). Navier 해는 엔진 시험의 것이며 엔진 코드를 쓰지 않습니다.
엔진의 물리는 엔진의 [검증](../galerkin/plate_shell_buckling.md#검증)에 있습니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 엔진 함수 여덟(네 형식, 등방과 적층)을 시험에 적은 입력으로 직접 부른 것과 비교. 하나는 모든 하중과 `prestress_held` 포함 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 예제를 다른 단위(mm와 m, GPa와 Pa, g/cm³, N/mm)로 쓴 것 | ≤ 1e-10 | 충족 |
| I3 | 밀도가 다른 두 층을 뒤집음 | 진동수 같음, 1e-10. 한 밀도로 한 것과는 다름 | 충족 |
| V1(첫 진동수 봄) | 단순 지지 판, h/a = 0.01, 32 × 32, 처음 세 진동수, Mindlin Navier 해 | ≤ 5e-3 | 8.2e-5, 2.4e-4, 2.4e-4 |
| V2 | [0/90/90/0] 판, h/a = 0.1, 32 × 32, 첫 진동수, 1차 전단 Navier 해 | ≤ 1.2e-2 | −2.9e-3 |
| V3(봄) | V1의 판을 x로 압축 | ≤ 5e-3 | −2.2e-3 |
| V4 | 두 부호의 전단, 16 × 16: 계수가 같고 `reversed_load_factor` = −(첫 값) | ≤ 1e-9 | 1e-12 |
| V5 | 끝에 격막이 있는 원통의 1/8, L/R = 2, h/R = 0.05, Navier 해: 진동수; `line_force_density`와 `prestress_held`로 준 축 압축 좌굴 | 16 × 16에서 4e-2, 32 × 32에서 1e-2 | 7.3e-3, 1.7e-3; −1.8e-2, −4.9e-3 |
| V6 | V1과 V3를 16, 32, 64로 | 차수 ≥ 1.8 | ≥ 1.97 |
| C1 | 닫힌 원통의 꼭짓점 수와 `mesh.closed`; 314.159265359 mm 대신 314.159 mm | 붙음; 거부 | 충족 |
| S1 | 계수가 있을 때, `null`일 때, 1보다 작을 때, 압력이 있을 때의 요약 문장. 저장한 JSON에 NaN 없음 | 정확히 | 충족 |
| U | 판과 닫힌 관, 1 nm와 1 km를 1 m와 비교 | ≤ 1e-9 | 충족 |
| R | 거부의 코드와 경로 | 정확히 | 충족 |
| 사후 | 두 경고. 독립 검토가 고정했던 끝을 놓은 관을 풀어 아무 말 없이 43.24를 얻은 뒤 더함 | 한 번 나오고 `accept`로 인정됨 | 충족 |

일부러 넣은 오류(첫 층의 밀도를 모두에 씀, `prestress_held` 무시, 막력의 부호, 뒤집은 계수를 늘 `null`로, 점하중 버림, 한 방향
대각선)는 저마다 시험을 하나 이상 실패하게 합니다.

## 한계

- 초기 결함, 좌굴 이후 경로, 소성, 좌굴 전의 큰 처짐은 없습니다.
- **대칭 지지로 일부만 푼 모델은 대칭을 깨는 모드를 빠뜨리므로** 좌굴 하중을 높게 보거나 가장 낮은 진동수를 놓칠 수
  있습니다. V5의 1/8은 같은 대칭을 가진 기준값과의 비교이지 설계용 모델이 아닙니다.
- 방향이 고정된 압력만 됩니다. 열좌굴, 하중을 받는 구조의 진동수, 감쇠는 없습니다.
- 판의 면내 힘은 균일합니다. 면내 힘이 변하는 판은 변에 하중을 준 `plane` 쉘로 풀 수 있습니다.
- 한 점만 잡는 지지는 없습니다. 변의 `held`는 진동에서도 그 변을 잡습니다. 성분의 목록만 받으며, `mechanics.shell3d`처럼
  변에 값을 주면 거부합니다.
- 답이 멈출 때까지 메시를 줄이십시오. 파장 하나에 약 11칸이면 1 %이고, 얇은 쉘은 거친 격자에서 너무 강하게 나옵니다. 굽은 셸이면 `W-SHELL-MESH`가 두 번째 풀이로 [알려 줍니다](mechanics_shell.md#굽은-셸-칸이-길면-한-번-더-풉니다)
  ([메시 고르기](../galerkin/plate_shell_modes.md#메시-고르기)).
- [정적 형식](mechanics_shell.md#한계)처럼 직사각형만, 단면 하나만 됩니다.
