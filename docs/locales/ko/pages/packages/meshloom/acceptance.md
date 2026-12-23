# meshloom 수용 기록

[English](../../../../../packages/meshloom/acceptance.md) | **한국어**

[문서 홈](../../index.md) · [meshloom 개요](overview.md) · [3D 검증 계획](../meshine/validation3d.md)

이 페이지는 meshloom을 [사전 등록한 3D 검증 계획](../meshine/validation3d.md)에 행마다 대어 판정합니다. 계획은 범위 안에서
"yes"로 판정하는 행이 모두 충족되면 메셔를 수용합니다. "report" 행은 보고하고 "benchmark" 행은 시간을 잴 뿐, 둘 다 수용을 정하지
않습니다. 문턱값은 계획 그대로입니다.

**판정한 코드:** openphysics main `42233693`(그 커밋의 meshloom 커널, builder, Python 패키지. 커널은
`maturin build --release`로 빌드, SHA-256 `628c8f6f1ffe…`). 기록은 main `0250f06ee`에서 처음 만들었습니다. 세분화 커밋 네 개
(`bc619c68`, `8cf2816b`, `01314849`, `64825e9e`)가 들어온 뒤 2026-12-21에 `42233693`에서 다시 판정했습니다. 따로 적지 않으면
Linux x86-64, Python 3.12.3, 스레드 하나입니다.
- **메시:** 측정값이 나온 모든 메시의 정규 SHA-256이 두 커널에서 같습니다. C1–C9, C11, graded C2의 메시 28개이고, 계획의
  크기를 포함합니다. 그래서 V5, V6, V8, V9, V11, V12, V21, V24, V25, V31의 값은 그대로 이어집니다. V14 자체 메시를 다시
  만들면 사면체 1,005,617개로 전과 같습니다.
- **시험:** 아래에 적은 시험은 `42233693`에서 돌렸습니다(slow 시험 포함).
- **시간:** V14는 `42233693`에서 다시 쟀습니다.

V5, V6, V8, V21, V24, V25에 적은 값은 개요에 기록된 측정값이고, 그 시험이 문턱값을 다시 확인했습니다. V9, V11, V12, V15,
V31의 값은 `0250f06ee`에서 쟀고, 메시가 같아서 `42233693`에서도 성립합니다.

계획의 2026-12-21 수정은 기준값과 행을 바꾸지 않고 meshloom의 수용을 입력 범위로 나눕니다.
- **meshloom 버전 1**(다각형 입력과 `meshloom.builder`의 입력): V20과 V34–V37을 뺀 모든 "yes" 행으로 판정합니다.
- **삼각형 표면 import**(STL 파일 같은 닫힌 삼각형 표면): C14 게이트를 돌릴 때 V20과 V34–V37로 판정합니다.

**버전 1 판정: 수용함.** 판정한 코드에서 버전 1의 "yes" 행은 모두 충족입니다. V30은 `meshloom wheels` 워크플로의 실행
50873450340(main `42233693`)으로 판정했습니다. `42233693` 뒤의 meshloom 변경은 여기서 판정하지 않았습니다.

**import 판정: 평가하지 않음.** C14 게이트 실행은 CDT 경로의 사전 점검이 고정 기계에서 통과할 때까지 미뤄 두었습니다.
닫힌 삼각형 표면은 실험적으로 남습니다([개요](overview.md#한계) 참고).

상태:
- `met`: 행이 말하는 모든 사례에서 문턱값이 지켜집니다.
- `failed`: 문턱값이 지켜지지 않습니다. 수치를 함께 적습니다.
- `not evaluated`: 이 커밋에서 돌리지 않았습니다.
- `reported`: 보고 행이며 수치를 적습니다.
- `not applicable`: 다른 메셔를 판정하는 행입니다.

## meshloom 버전 1(다각형·builder 입력)

| ID | 판정 | 상태 | 근거 |
|---|---|---|---|
| V1 | yes | `met` | `tests/meshloom`(메시 시험이 출력 사면체마다 방향을 정확히 확인) |
| V2 | yes | `met` | `tests/meshloom`, `tests/meshine/test_mesh3d.py`(메시 계약) |
| V3 | yes | `met` | `test_facet.py`, `test_recovery_numbering.py`, `test_adversarial.py`, `test_repair.py` |
| V4 | yes | `met` | `test_regions.py`, `test_adversarial.py`, `test_repair.py`, `test_small_angle_mesh.py` |
| V5 | yes | `met` | C1, C4, C5, C11: 2.5e-16 이하(`test_builder.py`) |
| V6 | yes | `met` | 기울기 1.87, e(0.05) = 1.15e-3(`test_quality_sphere.py`) |
| V7 | yes | `met` | 보장 모드의 C2, C3, C9(`test_refine.py`) |
| V8 | yes | `met` | C1, C2, 다이를 h/2로 한 C3; 등급 C2: 변의 97.1 %가 띠 안(`test_quality_sphere.py`, `test_quality_v10.py`, `test_quality_v8.py`) |
| V9 | yes | `met` | C1의 0.2 / 0.1 / 0.05: 최소 각 25.2 / 21.1 / 19.0°, 최소 q 0.501 / 0.440 / 0.434(`test_quality_sphere.py`) |
| V10 | yes | `met` | 15쌍 중 15쌍(`test_quality_v10.py`) |
| V11 | report | `reported` | 계획 크기의 C1–C6: 경계·경계면 꼭짓점이 없는 사면체의 최소 이면각 16.9–37.8°, 최대 118.2–148.4°로 18개 메시 모두 목표(≥ 15°, ≤ 150°) 안 |
| V12 | report | `reported` | C1: "Netgen 최적화 Gmsh와 맞먹음"은 h = 0.2에서만 성립합니다(0.1에서는 최소 q 0.440과 각 21.1°가 0.4439와 23.64°보다 작고, 0.05에서는 각 19.0°가 20.98°보다 작음). C2–C6: 계획이 기준선의 최소 q를 저장하지 않아 그 주장을 하지 않습니다 |
| V13 | report | `not evaluated` | Gmsh 변형, Netgen, pytetwild를 나란히 돌려야 합니다 |
| V14 | benchmark | `failed` | 등급 1M 정육면체, 사면체 1,005,617개, 새 프로세스 5회, 스레드 하나: peak RSS 0.81 GiB(≤ 1 GiB 지킴), 중앙값 `42233693`에서 112.1 s(`0250f06ee`에서 109.7 s)라서 ≤ 60 s 한도는 미충족입니다. 원인: 시간의 대부분이 개선 단계(flip과 smoothing)에 있습니다. 다음 조치: 계획한 것 없음, 한도는 그대로입니다. Gmsh 대비 시간 비율(i)은 이 커밋에서 재지 않았습니다 |
| V15 | yes | `met` | 경계 복원(CI, `test_v15_counters.py`): C3 정확 단계 호출 8.1, 걷기 1.8, 출력 꼭짓점당 삽입 1.0, Steiner 점 0; C1 대용 16.9, 6.9, 1.0, 0으로 처음 값과 같음. 10⁶ 점의 Delaunay 커널(시드 0, 1, 2의 중앙값): 꼭짓점당 정확 호출 3e-6, 걷기 6.40, 공동 사면체 20.3, 한도 6e-6, 12.8, 40.6 |
| V16 | yes | `met` | `cargo test`(59 통과), `test_predicates.py`, `test_mixed.py` |
| V17 | yes | `met` | `test_delaunay.py` |
| V18 | yes | `met` | `test_refine.py`, `test_adversarial.py` |
| V19 | yes | `met` | `test_fuzz.py` |
| V21 | yes | `met` | C2 L2 2.08, H1 1.05; C1 L2 2.06(`test_quality_sphere.py`, `test_generate3d.py`) |
| V22 | yes | `met` | `test_generate3d.py` |
| V23 | yes | `met` | `tests/galerkin/test_cavity_modes.py` |
| V24 | yes | `met` | C11 기울기 2.20(`test_quality_v24.py`) |
| V25 | report | `reported` | C1 PEC 구 공동: TM11 차수 1.89, TE11 차수 1.78, 가장 고운 크기 오차 6.73e-4와 2.82e-4 |
| V26 | yes | `met` | h = 0.1의 C1–C9, C3 포함(`MESHLOOM_V26_FULL=1`), 새 프로세스 3번과 한 프로세스 안 2번: 사례마다 SHA-256 하나(`test_determinism.py`) |
| V27 | yes | `met` | `test_determinism.py` |
| V28 | yes | `met` | `test_determinism.py` |
| V29 | report | `not evaluated` | 모든 휠 플랫폼이 필요합니다 |
| V30 | yes | `met` | 실행 50873450340(`meshloom-wheels.yml`, main `42233693`), job 20개 통과. meshloom 0.0.2 휠 다섯 개(manylinux_2_17 x86_64·aarch64, macosx_11_0 x86_64·arm64, win_amd64)를 각자 러너에서 Python 3.12와 3.15로, sdist를 Linux, macOS, Windows에서 빌드해 모두 `--only-binary=:all:`로 설치했고(sdist는 meshloom만) `SHA256SUMS`와 일치했습니다. 설치 13개가 각각 시험 1,640개(`tests/meshloom`, `tests/meshine`, slow 제외)를 통과했고 `tests/meshloom`에서는 skip이 없었습니다. `tests/meshine`에서 같은 5개가 skip되었는데, `gmshio`와 Gmsh 실행 파일이 필요한 `test_meshine_msh_names.py`의 Gmsh 왕복입니다. 커널을 뺀 설치는 2D 메셔와 extruder가 그대로 돌았고 `generate3d`는 `KernelUnavailable`을 냈습니다(`tools/check_meshloom_wheels.py`) |
| V31 | yes | `met` | 0.12와 0.06의 C2, 0.8과 0.4의 C3: `write_msh` → `gmshio.read_msh` → `gmshio.to_fem3d`가 영역 이름, 절점(비트 단위), (사면체, 영역) 쌍, 경계 면을 그대로 유지(`test_msh_round_trip.py`) |
| V32 | yes | `met` | `tests/galerkin/test_cavity_modes.py`, `tests/galerkin/test_interop.py` |
| V33 | benchmark | `not applicable` | 층 압출기(`meshine.extrude`)의 행 |

## 삼각형 표면 import

| ID | 판정 | 상태 | 근거 |
|---|---|---|---|
| V20 | yes | `not evaluated` | C14 import 게이트, 미뤄 둠 |
| V34 | yes | `not evaluated` | C14, 미뤄 둠 |
| V35 | yes | `not evaluated` | C14, 미뤄 둠 |
| V36 | yes | `not evaluated` | C14, 미뤄 둠 |
| V37 | yes | `not evaluated` | C14, 미뤄 둠 |

판정한 코드와 이 페이지의 시험으로 돌린 합계:
- `tests/meshloom`과 `tests/meshine`, slow 시험과 C3를 넣은 V26 포함: 1655 통과.
- `tests/galerkin/test_cavity_modes.py`와 `test_interop.py`, slow 시험 포함: 20 통과.

`tests/meshloom/test_acceptance_record.py`가 이 페이지와 영어 페이지를 계획과 맞춰 둡니다. V1–V37이 한 번씩 계획의 판정과
허용된 상태로 나오는지, 두 언어에서 상태가 같은지, V20과 V34–V37만 import 범위에 있는지 확인합니다.
