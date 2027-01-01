# 개발과 검증

[English](../../../development.md) | **한국어**

개발 환경을 만들고, CI가 돌리는 검사를 직접 실행하고, CI 결과를 읽는 방법입니다.
브랜치·리뷰·릴리스 흐름은 [기여 안내](contributing.md)에 있습니다. 기능별 수용 기준과
근거는 각 기능의 계약·검증 문서에 있으며 [문서 색인](index.md)에서 찾을 수 있습니다.

## 환경

CI는 Ubuntu 24.04에서 Python 3.12.14와 Node.js 24.19.0을 고정해 사용합니다. 저장소
루트에서 Python 3.12 가상환경을 켠 상태로:

```bash
rustup toolchain install 1.97.0 --profile minimal --component rust-src
python -m pip install -r tools/requirements-py312-linux.txt
python -m pip install --no-deps --no-build-isolation \
  -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine \
  -e packages/meshloom \
  -e packages/gmshio -e packages/physmat -e packages/simcase -e packages/sipi
python -m pip check
```

컴파일된 코드를 가진 패키지는 `meshloom` 하나입니다. editable 설치는 요구 사항 파일에 고정한
maturin과 `packages/meshloom/rust-toolchain.toml`의 도구 모음으로 Rust 커널을 빌드하고, 시험이
import하는 소스 옆에 확장 모듈을 둡니다. 빌드하지 않으면 `tests/meshloom`은 건너뜁니다. 그 확장 모듈은
다음 editable 빌드까지 그 자리에 남습니다. 저장소 루트에서 같은 프로세스로 도는 시험은 더 새 wheel이 설치돼
있어도 그것을 import하므로, `rust/`를 바꾼 뒤에는 다시 빌드하세요(`python -I` 스크립트는 설치된 것을 씁니다).
자식 프로세스에서 메시를 만드는 `tests/meshloom` 시험은 시험 실행의 meshloom을 자식의 `PYTHONPATH` 맨 앞에
넣습니다. 그래도 자식이 다른 meshloom(다른 패키지 폴더, 커널 파일, 커널 SHA-256)을 읽으면 둘을 함께 밝히며
실패합니다. 이 실패는 메셔 결함이 아닙니다.
`Cargo.lock`이나 도구 모음을 바꾸면 `python tools/build_meshloom_notices.py`로 라이선스 고지를 다시
만드세요. CI는 `--check`로 확인합니다.

`tools/requirements-py312-linux.txt`는 검증 도구와 그 하위 의존성을 고정한 것이며,
패키지의 실행 의존성이 아닙니다. 고정 버전은 리뷰를 거친 변경에서 의도적으로 바꾸고,
소스 검사와 배포 검사를 다시 실행합니다. 패키지 메타데이터는 Python >=3.12를
선언하고 분류자는 3.12, 3.13, 3.14를 적습니다. 필수 CI는 Python 3.12를 시험하고, 주 1회 보고 전용
워크플로가 slow가 아닌 시험을 3.13과 3.14에서 돌립니다([새 Python 버전](#새-python-버전보고-전용)). 시험 전체는
Linux x86_64에서 두 버전 모두 한 번 통과했습니다([새 Python에서 전체 시험](#새-python에서-전체-시험수동)). macOS와 Windows는
3.13과 3.14에서 시험하지 않았습니다.
하한 numpy 1.26, scipy 1.11.2, shapely 2.0.2,
matplotlib 3.8은 Python 3.12 휠이 있는 첫 릴리스입니다. 정확히 그 버전들로 slow가 아닌
시험 전체를 손으로 한 번 통과시켰고(2026-10-21, Linux, Python 3.12), CI는 고정 버전만
시험합니다. SciPy 1.17 이상에서 galerkin과 simcase는 ARPACK 재시작 벡터에 고정 생성기
(`rng=np.random.default_rng(0)`, 시그니처로 한 번 확인)를 넘깁니다. 1.17 미만의 eigs와 eigsh에는
`rng`가 없으므로, 거기서는 겹친 무리에 닿는 탐색이 실행마다 다를 수 있습니다.

`galerkin[jax]`와 `galerkin[torch]`용 선택 배열 라이브러리는 따로 고정합니다. PyPI의 Linux torch
휠은 CUDA 패키지를 끌어오므로 CI는 torch CPU 빌드를 먼저 설치합니다.

```bash
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.14.1+cpu
python -m pip install -r tools/requirements-py312-linux-backends.txt
```

이것이 없으면 백엔드 시험의 JAX·PyTorch 경우가 skip됩니다. Linux CI 작업은 전체 시험 전에 둘 다
import되는지 확인하고, 설치 휠 실행은 skip이 하나라도 있으면 실패합니다. array-api-compat 하한
1.15는 `tests/galerkin/test_core_backend.py`로 손으로 한 번 확인했습니다(2026-10-26, Linux,
NumPy·JAX).

항상 저장소 루트에서 실행합니다. `packages/`나 `tests/` 안에서 Python을 실행하면 같은 이름의
디렉터리가 설치된 모듈을 가릴 수 있습니다.

선택 도구와 데이터:

- **Gmsh**: 메시 생성에는 Gmsh가 필요합니다. `GMSH_EXECUTABLE`, PATH의 `gmsh`, 또는
  실행 중인 Python에 설치된 요구 사항의 `gmsh` 휠이면 되며, 휠은 환경의 `bin`/`Scripts`가
  PATH에 없어도 gmshio가 그 인터프리터로 실행합니다(Linux는 워크플로가 설치하는 시스템
  라이브러리도 필요). 별도 프로세스이며 배포물에 포함하지 않습니다. `tests/meshine`,
  `tests/galerkin`에서 Gmsh를 직접 시작하는 시험과 `studies/geometry3d_slice6_reference_values.py`도
  `gmshio.gmsh_command()`로 실행하므로, 여기서도 휠에 PATH 항목이 필요 없습니다. PATH의
  `gmsh`는 휠보다 먼저 쓰이며, 휠의 런처이면 gmshio가 PATH의 `python` 대신 그 옆의 Python으로
  (없으면 실행 중인 Python의 휠로) 실행합니다.
  [gmshio](packages/gmshio/overview.md#설치)를 보십시오.
- **refractiveindex.info 데이터베이스**: `tools/rii-revision.txt`가
  [polyanskiy/refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database)의
  전체 커밋 ID를 고정합니다. `python tools/fetch_rii.py <dir>`는 정확히 그 커밋을 받고,
  수정됐거나 다른 커밋인 캐시는 거부합니다. `PHYSMAT_RII_PATH=<dir>/database`를
  설정합니다. 명시적으로 설정한 경로가 잘못되면 두 데이터베이스 시험은 건너뛰지 않고
  실패합니다. 데이터는 CC0 1.0이며 소스 트리 밖에 두고 배포하지 않습니다. 인용:
  M. N. Polyanskiy, *Refractiveindex.info database of optical constants*,
  Scientific Data **11**, 94 (2024), https://doi.org/10.1038/s41597-023-02898-2.
- **Chrome 또는 Chromium**: 설치 Studio 브라우저 검사는 이미 설치된 브라우저를
  사용합니다. 찾지 못하면 검사가 실패하며, 건너뛰지 않습니다. workspace, multiphysics,
  multiphysics session, project 스크립트는 `tools/studio_browser/browser_launch.mjs`로 브라우저를 띄웁니다. DevTools
  엔드포인트가 페이지를 나열하기까지 최대 60초, 그 빈 페이지가 첫 명령들에 답하기까지 다시 최대 60초 기다리고, 어느 쪽이든 응답이 없으면 그 브라우저를 멈추고 새 포트와 새
  프로필 디렉터리로 한 번 더 띄웁니다. 실패한 시도는 모두 `report.json`(`browserLaunch`: 명령줄, 종료 코드나
  신호, stderr 마지막 4000자)에 기록되며, 두 번째 실패는 검사를 실패시킵니다. 다시 시도하는 것은 실행
  단계뿐이고 Studio 단계는 다시 하지 않습니다. `tests/simcase/studio_browser_launch.cjs`가 가짜 브라우저로
  이를 확인합니다. 네 스크립트는 끝에서 자기가 띄운 프로세스를 멈추고(SIGTERM, 10초 뒤 SIGKILL) 마지막 줄을
  찍은 뒤 자기 상태로 끝납니다. 그래서 스크립트보다 오래 남거나 출력 파이프를 쥔 브라우저 프로세스가 끝난
  검사를 계속 돌게 하지 못합니다(2026-11-24 macOS에서 project 스크립트가 통과한 뒤 작업 한도까지 돌았습니다).
  같은 시험이 SIGTERM을 무시하는 자식과 파이프를 열어 둔 자식으로 이를 확인합니다.
  네 스크립트는 먼저 자기가 띄우는 checkout을 찍습니다(`[served] <python>: simcase from <path> (git <revision>)`,
  `tools/studio_browser/served_origin.mjs`). 스크립트는 Python을 `-I`로 띄우므로 `PYTHONPATH`를 무시하고, 시험할
  코드는 그 인터프리터 자신의 site-packages가 정합니다. `--python`에는 시험하려는 checkout의 simcase를 가진 환경을
  주세요.

소스 Studio Node 단계는 실험적 작업공간을 포함한 `tests/simcase/*.cjs` 계약을
모두 실행합니다. 배포 검증은 `studio_workspace_*.cjs` 시험도 복사하여 검증된
설치 정적 파일에 대해 실행합니다.

## 저장소 구성

`packages/<name>/`에는 배포판 `<name>`이 싣는 것만 있습니다. `pyproject.toml`,
`setup.py`, `README.md`, `LICENSE`, `NOTICE`, 그리고 src 구성을 따르는 import 패키지
`packages/<name>/src/<import 이름>/`입니다. 시험·예제·패키지 문서·도구는 저장소 루트에
두므로, 이들이 쓰는 것은 배포물에 들어갈 수 없습니다.

| 패키지 | 코드 | 시험 | 예제 |
|---|---|---|---|
| `packages/galerkin` | `src/galerkin/` | `tests/galerkin/` | `examples/galerkin/` |
| `packages/galerkin-refsol` | `src/refsol/` | `tests/refsol/` | `examples/galerkin-refsol/` |
| `packages/meshine` | `src/meshine/` | `tests/meshine/` | `examples/meshine/` |
| `packages/meshloom` | `src/meshloom/`(Python), `rust/`(커널) | `tests/meshloom/` | — |
| `packages/gmshio` | `src/gmshio/` | `tests/gmshio/`. `.geo`/`.msh` fixture는 `tests/gmshio/data/` | `examples/gmshio/` |
| `packages/physmat` | `src/physmat/` | `tests/physmat/` | `examples/physmat/` |
| `packages/sipi` | `src/sipi/` | `tests/sipi/` | `examples/sipi/` |
| `packages/simcase` | `src/simcase/`. Studio 정적 파일은 `src/simcase/studio/static/` | `tests/simcase/`. Studio JavaScript 검사(`*.cjs`) 포함 | `examples/simcase/`(JSON 문서와 `docs/gallery/`를 그리는 `gallery.py`) |

패키지마다의 문서(계약과 검증 보고서)는 `docs/packages/<name>/`에, 한국어 문서는
`docs/locales/ko/pages/packages/<name>/`에 있습니다. `tools/`에는 저장소 검사, 고정한 검증
환경, 검토한 라이선스 목록, 관리용 스크립트가 있습니다. 예를 들어 `tools/build_physmat_tables.py`는
physmat의 내장 표를 다시 만듭니다. 그중 필수 CI가 무엇을 돌리는지는 [tools/README.md](../../../../tools/README.md)에
있습니다. `physmat/unit_tables.json`은 `python -m physmat.units --write`로
`physmat/quantities.json`에서 생성합니다(`--check`는 비교). 생성기가 패키지 안에 들어 있어
`tests/physmat/test_units.py`(R3)가 설치한 휠에서도 이 파일을 검사합니다. [benchmarks/](../../../../benchmarks/README.md)에는 시간 측정 벤치마크가,
[studies/](../../../../studies/README.md)에는 진단 스크립트가 있습니다. 사람이 돌리며 필수 CI는 돌리지
않습니다. `openphysics` 메타 배포판에는 코드·시험·예제가 없고, 일곱 패키지(`studio`·`export` extra를 포함한 `simcase`, `rii`를 포함한 `physmat`)를 요구하며 Studio를 여는 `openphysics` 명령을 제공합니다. 루트에서 `python -m pytest`를
실행하면 루트 `pyproject.toml`의 `testpaths`에 따라 `tests/`와 도구의 시험인 `tools/tests/`를 모읍니다. `slow`
표시도 이 파일에서 선언합니다. 루트 `conftest.py`는 각 패키지의 `src/` 폴더를 import 경로
맨 앞에 두므로, 시험은 이 checkout의 코드를 사용합니다.

패키지 하나의 시험만 돌리려면 저장소 루트에서:

```bash
python -m pytest -q tests/galerkin                 # 패키지 하나
python -m pytest -q tests/galerkin -m "not slow"   # 수렴 연구 제외
python -m pytest -q tests/gmshio/test_msh.py       # 파일 하나
node --test tests/simcase/*.cjs                    # Studio JavaScript 검사
```

**API 단위 검사.** `tests/galerkin`, `tests/refsol`, `tests/physmat`은 각각
`test_api_units_scan_<package>.py`를 돌려, 공개 API(공개 모듈의 `__all__`)의 모든 매개변수를
단위 규칙에 비추어 봅니다. 매개변수는 `api` 자리가 있는 `physmat.units` 등록부 이름이면서
키워드 전용이고 차원 있는 기본값이 없거나, 구조 이름이어야 하며, 어떤 이름도 단위 토큰으로 끝나지
않아야 합니다. 공개 메서드에는 `__call__`도 들어가며, solver가 돌려주는 결과 클래스의 생성자는
검사하지 않습니다. 공통 논리와 데이터는 `tests/_support/`에 있습니다. `api_scan.py`, 공개·내부
모듈 목록, 닫힌 구조 이름 목록과 결과 클래스 목록, 제거된 이름 목록입니다. 그 밖의 모듈은 모두 내부 모듈이며
docstring에 "Internal module, consistent units"라고 적습니다. 패키지마다의
`api_units_allowlist.json`은 비어 있고 늘어날 수 없습니다. 새 위반은 실패합니다. 그래서 모든 공개 모듈이
깨끗합니다. 제거된 이름 목록의 모든 이름이 없는지 확인하고, 공개 물리량 매개변수에 `str`을 주면
반드시 `TypeError`가 나야 합니다. 범위(scope)와 그 까닭을 적은 메모가 붙은 제거된 이름은 그 모듈에서만 없는지
확인합니다. `refsol.bent_slab`은 더는 `radius`를 받지 않고(이제 `bend_radius`), `refsol.fiber`는 등록부 이름
`radius`를 받습니다. `galerkin.kernels`와 `physmat.kernels`는 simcase와 sipi를 위해 일관 단위의
커널을 다시 내보내는 내부 이름공간입니다. 어떤 공개 이름도 그 이름과 같지 않고, 그 객체도 아닙니다. 목록을 닫은 뒤 더한 구조 이름에는 검토 메모가 붙고, "deferred to the
materials step" 범주(`datum_temperature` 같은 physmat 레코드 인수)는 그 항목을 끝낼 조건도 적습니다.
`galerkin.panel_electrostatics`는 내부 경계·코너 패널 모듈(`galerkin.laplace_*`)의 공개 SI 창구이며,
내부 모듈은 내부인 채로 바뀌지 않습니다. 그 결과는 내부 모듈의 결과와 비트 단위로 같습니다
([패널 정전기](packages/galerkin/panel_electrostatics.md)).

**복소 규약.** galerkin과 refsol의 공개 복소 값은 exp(−iωt)를 따릅니다. exp(+iωt)로 계산하는 커널은
패키지의 비공개 모듈 `_conventions`의 `to_kernel`과 `to_public`으로만 변환합니다.
`tests/galerkin/test_conventions.py`는 galerkin, refsol, simcase의 패키지 코드를 읽고(sipi와 시험은
읽지 않음) 켤레(`conj`, `conjugate`, 또는 `0.0 - x.imag`와 `-x.imag`)를 거기와 simcase의 경계 함수,
수학적 켤레의 닫힌 목록 `tests/galerkin/conventions_allowlist.json`에서만 허용합니다. 목록 항목마다
함수, 원본 줄, 이유를 적으며, 더는 맞지 않는 항목도 실패합니다. 이 시험은 변환된 출력마다(지금은
정전기) 수동 매질의 부호를 확인하고, JAX와 PyTorch 기울기가 변환을 지나는지도 확인합니다.

## 검사 실행

```bash
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m pytest -q -ra                    # 전체 소스 시험
node --test tests/simcase/*.cjs            # Studio JavaScript 검사
python tools/check_distributions.py        # 모든 패키지 빌드·검사·설치
python tools/run_installed_tests.py        # 설치된 wheel로 tests/의 Python 시험 전체 실행
python tools/check_rules.py                # 저장소의 규칙, 30초쯤. push 전에 돌리십시오
python tools/preflight_tests.py origin/main..HEAD   # 범위가 더한 시험 파일의 빠른 검사
python tools/check_licenses.py             # 설치된 라이선스를 검토 목록과 대조
python tools/check_markdown_links.py       # 모든 Markdown 파일의 상대 링크와 #앵커
python tools/check_release_version.py      # 배포판 아홉 개의 버전이 하나인지
python tools/changelog.py --check          # changelog.d/의 변경 기록 조각
(cd tools/pyodide_smoke && npm ci && node run.mjs)   # Pyodide(32비트 색인 형식)에서 meshine과 galerkin
```

빠르게 반복할 때는 바꾼 부분과 관련된 시험만 돌리고 전체 시험은 CI에 맡깁니다.
`slow` 표시 시험(메시 수렴 연구)은 전체 실행에 포함되며, 로컬에서는
`-m "not slow"`로 뺄 수 있습니다. 일부만 통과한 결과가 CI를 대신하지는 않습니다. 코너
장(harmonic·linear) 패널 수렴 연구는 예외입니다. 하나가 CI 시험 분할 하나보다 길어서
`OPENPHYSICS_PANEL_STUDIES=1`도 필요하고 validate.yml의 수동 실행 전용 작업 `panel-studies`(`panel_studies=true`)에서
돌며, 일반 시험은 다른 시험이 푸는 해상도의 기록값을 확인합니다(`tests/_support/panel_studies.py`).

시험 파일을 더하거나 이름을 바꾼 가지를 push하기 전에 `tools/preflight_tests.py BASE..HEAD`로,
설치 시험과 소스 시험 분할이 전체 실행 뒤에야 찾을 문제를 1분 남짓에 확인합니다. 범위가 더하거나
복사하거나 이름을 바꾼 `test_*.py`마다, basename이 추적되는 시험 파일 사이에서 유일한지, 기본
실행(`OPENPHYSICS_*` 변수 없음)에서 시험이 하나 이상 수집되는지, 환경 변수에 기대는 `skipif`가
없는지(설치 시험은 건너뜀 하나에도 실패하므로 옵트인 행은 변수가 있을 때만 정의합니다), 패키지
파일을 `packages/<이름>/src`가 아니라 가져온 패키지(`importlib.resources.files(pkg)`,
`Path(pkg.__file__)`)로 읽는지 봅니다. 그다음 `tests`와 `tools/tests`를 수집하고(수집 오류 0)
`tests/galerkin/test_layers.py`와 `tests/galerkin/test_conventions.py`를 돌립니다. `--no-run`이면
파일 검사만 합니다. 깨끗한 `HEAD`에서 끝나지 않는 범위는 마지막 커밋의 임시 worktree에서 검사합니다.
설치 시험이나 CI를 대신하지 않습니다. PR #714의 머리에서는 그 CI가 보고한 다섯 문제를 찾았고,
대체한 머리(PR #715)에서는 하나도 찾지 않았습니다.

CI 스크립트의 출력 디렉터리는 새것이거나 비어 있어야 하므로, 이전 실행의 결과가
섞이지 않습니다. `--output`으로 다른 디렉터리를 주지 않으면 `check_distributions.py`는
`.validation/dist/`에, `run_installed_tests.py`는 `.validation/installed/`에 씁니다.

설치 패키지 검사는 깨끗한 Python 3.12 환경이면 어느 OS에서나 실행됩니다.

```bash
python -m pip install -r tools/requirements-py312-windows-thermal.txt
python -X utf8 tools/check_platform_install.py
```

`--shard`는 공통 준비(빌드, 설치, 감사는 늘 실행) 뒤의 검사 일부를 실행합니다. `workspace`는 설치된
Studio 세션의 서버 재시작과 복구, 광학 및 줄 발열 계산, 파일 조작, 열린 경계 해석을 확인합니다. `optical-contexts`는
나머지 광학 시나리오를 각각 독립된 브라우저 컨텍스트에서 돌립니다. `consumers`는 다른 설치 검사를 돌리고
기본값 `all`은 세 그룹의 검사를 모두 실행합니다. 작업 공간 점검을 포함한 Studio 브라우저 점검에는 `PATH`에 Node 22 이상과 미리 설치된
Chrome, Chromium 또는 Edge가 필요합니다(흔한 위치에서 찾거나 `CHROME_PATH`로 지정). 없으면
건너뛰지 않고 실패합니다.

requirements 파일 이름은 예전 이름이며 Windows 전용이라는 뜻이 아닙니다.

## CI가 돌리는 것

`Validate packages` 워크플로(`.github/workflows/validate.yml`)는 main push, Ready PR,
수동 실행에서 돕니다. 브랜치 push와 draft PR에서는 돌지 않습니다. job들이 병렬로
실행됩니다.

| Job | 플랫폼 | 검사 내용 |
|---|---|---|
| `repository-rules` | Ubuntu 24.04 | 저장소의 규칙을 1~2분 안에 가장 먼저 확인(`python tools/check_rules.py`, 아래) |
| `linux-py312` | Ubuntu 24.04, job 세 개: `checks`, `distributions`, `studio` | 라이선스·release 버전·변경 기록 조각·meshloom 커널·Markdown 링크 검사; 빠른 사전 검사 묶음; 배포물 아홉 개; Studio Node 검사; 정상·과도·영역 Studio 자원 관측 각 1회 |
| `linux-py312-tests` | Ubuntu 24.04, job 서른여섯 개, pull request에서는 서른 개 | 고정 RII 데이터베이스로 소스 시험을, CAD 작업기를 돌리는 시험 파일만 빼고, 시간이 고르게 나뉜 그 수만큼의 부분으로 동시에 실행. main push와 수동 실행에서는 모든 시험, pull request에서는 30초 이상 걸리는 시험을 뺀 빠른 시험(아래) |
| `linux-py312-cad-tests` | Ubuntu 24.04, job 네 개, pull request에서는 여섯 개 | 소스 시험의 나머지, 곧 CAD 작업기를 돌리는 시험 파일을 같은 방식으로 실행. 이 job들은 `cad-worker`를 기다림 |
| `installed-tests` | Ubuntu 24.04, job 열여섯 개; main push와 수동 실행에서만 | sdist에서 빌드한 wheel 아홉 개를 모든 extra(CAD 작업기가 필요한 `openphysics[cad]`는 뺌)와 함께 checkout 밖에 설치하고 `tests/`의 Python 시험을 느린 시험(`tools/shards/slow_tests.json`)만 빼고 시간이 고르게 나뉜 열여섯 부분으로 동시에 실행 |
| `blas-kernels` | Ubuntu 24.04, job 두 개 | 수치에 민감한 추적·고유공간·재료 공진기(복소 조밀·희소 고유값 풀이)·음향 독립 조립·광섬유 기준·길이 단위 독립성·반도체 drift-diffusion 시험을 OpenBLAS 커널 두 개로 강제해 실행. pull request에서는 Haswell job이 바뀐 곳에 가장 가까운 빠른 시험도 실행 |
| `installed-platforms` | Ubuntu 24.04, macOS 15, Windows 2022, 각 작업 세 개; main push와 수동 실행에서만 | 패키지 여덟 개를 sdist에서 wheel로 빌드해 checkout 밖 새 환경에서 시험. OS마다 작업 공간 세션, 독립된 광학 브라우저 시나리오, 나머지 소비자 검사를 병렬 실행. Windows와 macOS 소비자 작업은 이어서 고정된 `gmsh` 휠을 설치하고(`--gmsh`, 검사 `installed-gmsh`) 라이선스를 다시 감사한 뒤, 휠이 PATH에 없고 임시 폴더(`%TEMP%`, `TMPDIR`)가 ASCII가 아닌 폴더 이름 아래에 있는 상태에서 gmshio의 Gmsh 사례를 실제 Gmsh로 실행. skip이 하나라도 있으면 실패 |
| `pyodide-smoke` | Ubuntu 24.04; `tests`가 요구하지 않음 | 작은 meshine·galerkin 사례 하나를 Node의 Pyodide(wasm32용 CPython, NumPy 색인 형식이 32비트)에서 돌리고, 같은 사례를 job의 Python으로 돌린 결과와 비교(아래 브라우저 런타임 스모크 검사) |
| `studio-3d-faces-browser` | Ubuntu 24.04 | Studio 3D 페이지의 고정 온도 면과 이름 붙은 선택을, 고정된 Playwright로 Chromium에서 로컬 Studio에 대고 확인(`tools/studio_browser/model3d_faces_browser.mjs`)하고, 이어서 3D 모델 빌더, 열, 브라우저 복구 검사(`model3d_builder_browser.mjs`, `model3d_heat_browser.mjs`, `model3d_recovery_browser.mjs`)를 각각 자기 Studio에 대고 실행(아래 Studio 3D 면 브라우저 검사) |
| `meshloom-v26-wheel`, `meshloom-v26`, `meshloom-v26-compare` | Ubuntu 24.04, job 네 개; main push와 수동 dispatch에서만 | meshloom V26 전체: C3를 포함한 C1–C9를 h = 0.1로, abi3 wheel 하나를 Python 3.12와 3.15에서 돌리고 두 Python의 다이제스트를 비교 |
| `geometry3d-full-*`(`main-only.yml`의 job 열다섯 개: `g1-boxes`, `g1p-prisms-1`, `g1p-prisms-2`, `footprint`, `curved-builders`, `g1c-curved`, `rings-gaps`, `rings-reproduction`, `surface-spheres`, `surface-hold-out`, `surface-rest`, `cavity`, `estimate`, `grading`, `count-transient`) | Ubuntu 24.04, job 열다섯 개를 동시에; main push와 수동 dispatch에서만 | 5단계 형상 검사 G1과 G1-P 전체: `OPENPHYSICS_GEOMETRY3D_FULL=1`로 `tests/simcase/test_geometry_engine3d.py`와 `tests/simcase/test_geometry_engine3d_extrude.py`를 실행(시드 고정 상자 집합 200개와 프리즘 집합 200개 모두, 프리즘 집합은 시드별로 `g1p-prisms-1`과 `-2`에 나뉨, pull request에서는 소스 부분이 각각 25개 실행), `tests/simcase/test_geometry_cavity3d.py`의 공동 연구 P4와 P5, `tests/simcase/test_cavity3d_mesh_route_main.py`의 QE3, QE4, QE-M([요소 크기로 메시한 공동](packages/simcase/cavity3d.md#meshelement_size를-쓰는-3d-구성-요소), 이 job에서만 정의), `tests/simcase/test_mesh3d_count_limit.py`의 사면체 수 거부 A1도 실행(pull request에서는 건너뜀), `tests/simcase/test_thermal_transient3d_main.py`의 3D 과도 열 검사 TH3와 TH3t도 실행([3D 구성 요소의 과도 열](packages/simcase/thermal_transient3d.md#검증)), `tests/galerkin/test_thermal3d_p2_order.py`의 이차 3D 열 풀이 Q4의 쌍 8→16도 실행(`count-transient`에서; pull request는 파일의 나머지), `tests/simcase/test_geometry_curved3d.py`의 곡면 특징 G1c 200개 전체와 P6, X1(`g1c-curved`), `tests/simcase/test_studio_model3d_curved_agreement.py`의 D1′ 문서 일곱 개(`curved-builders`에서), `tests/simcase/test_geometry_engine3d_footprint.py`의 footprint 층 G1-L 200개 전체(`footprint`; pull request는 각각 25개), `tests/simcase/test_geometry_curved3d_rings.py`의 중첩 표본 표면을 job 두 개에서, `tests/simcase/test_geometry_curved3d_surface_estimate.py`의 표면 추정 band를 job 세 개에서(가장 긴 행은 따로), `tests/simcase/test_geometry_display3d_fixes.py`의 표시 수정 N1, N2, 먼 문서 전체(`curved-builders`에서), 거리 등급의 `tests/simcase/test_mesh3d_estimate_grading.py`, `test_mesh3d_estimate_work.py`, `test_mesh3d_grading_visibility.py`와 `tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`의 scikit-fem 대조 X3(`grading`), `tests/simcase/test_reference_geometry3d_slice6.py`의 슬라이스 6 저장 참조 사다리도 실행(`curved-builders`에서; pull request는 h = 0.2 m 등급만), `meshloom-v26-wheel`의 abi3 wheel로([3D 상자와 판 층](packages/simcase/geometry_engine3d.md#검증)) |
| `heat3d-solver-gates`, `heat3d-solver-hard` | Ubuntu 24.04, job 두 개를 동시에; main push와 수동 dispatch에서만 | 자유 미지수 10,000개를 넘는 `thermal.steady3d`의 반복 풀이: `OPENPHYSICS_HEAT3D_SOLVER_GATES=1`로 `tests/simcase/test_thermal_steady3d_solver_gates.py`를 실행, `heat3d-solver-gates`에서 아홉 사례를 G1–G5에 대고, `heat3d-solver-hard`에서 어려운 사례 H1–H5를(로컬 한 프로세스에서 970.5초, 2026-12-02, 그래서 둘로 나눔), `meshloom-v26-wheel`의 abi3 wheel로([3D 열](packages/galerkin/thermal3d.md)) |
| `elastic3d-solver-gates` | Ubuntu 24.04; main push와 수동 dispatch에서만 | 더 큰 계에서 3D 탄성의 반복 풀이: `OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1`로 `tests/galerkin/test_elasticity3d_iterative_solve.py`의 큰 사례 다섯 개(미지수 26,460~79,380개)와 T11의 나머지 하중 두 가지(`-k "large or other_loads"`; 로컬 250.5초, 최대 3.0 GiB); pull request는 파일의 다른 시험을 실행([3D 탄성](packages/galerkin/elasticity3d.md)) |
| `elastic3d-amg-gates` | Ubuntu 24.04; main push와 수동 dispatch에서만 | 더 큰 계에서 3D 탄성 반복의 AMG 전처리: `OPENPHYSICS_ELASTIC3D_AMG_GATES=1`로 `tests/galerkin/test_elasticity3d_amg.py`의 main 등급(`-k test_main_`: 16^3~48^3 격자 약한 확장성 정육면체, 미지수 345,744개까지, 24^3 Kelvin, Lamé 원통의 차수; 로컬 749초); pull request는 파일의 다른 시험을 실행([3D 탄성](packages/galerkin/elasticity3d.md#선택-amg-전처리)) |
| `electrostatics3d-gates` | Ubuntu 24.04; main push와 수동 dispatch에서만 | 세분화에 따른 면 근사 구의 3D 정전기: `OPENPHYSICS_ELECTROSTATICS3D_GATES=1`로 `tests/galerkin/test_electrostatics3d_main.py`의 EC3와 EC4(b), meshloom 중첩 구를 h = 0.1~0.035 m로(노드 최대 72,258개; 로컬 단일 스레드 207초, 최대 1.91 GiB); pull request는 `tests/galerkin/test_electrostatics3d.py`를 실행([3D 정전기](packages/galerkin/electrostatics_3d.md#검증)) |
| `studio-mesh3d-w8` | Ubuntu 24.04; main push와 수동 dispatch에서만 | Studio 3D 메시 작업의 검사 W8: `OPENPHYSICS_STUDIO_W8=1`로 `tests/simcase/test_studio_mesh3d_job.py`를 실제 Studio 서버에 대고 실행(추정 약 73초, 사면체 272,109개인 작업을 시작 3초 뒤 취소, 취소 2초 뒤 자식이 없고 남긴 것이 없으며 서버 RSS가 50 MB 안), W8-run, T1의 TH7(`tests/simcase/test_studio_heat3d_transient_cancel.py`: 풀이 3초 만에 취소하는 3D 과도 실행), `meshloom-v26-wheel`의 abi3 wheel로([3D 보기, 검사](packages/simcase/studio_3d.md#검사)) |
| `studio-stress3d-caps` | Ubuntu 24.04; main push와 수동 dispatch에서만 | 엔진 한도 안의 Studio 열응력 실행의 절대 상한 S1: `OPENPHYSICS_STUDIO_STRESS_CAPS=1`로 `tests/simcase/test_studio_stress3d_caps.py`를 경우마다 새 프로세스 하나에서 `POST /api/model3d/run`으로 실행(9.5 µm의 카드 1과 경계의 정육면체(meshloom 경로 0.32 mm, extrude 경로 0.37 mm), 각각 Studio가 돌리는 그대로와 반복을 끈 채; 각각 최대 메모리 4,096 MiB 이하, 1,800초 안, 2026-12-06 재기 전 등록; pull request는 경우 목록만 확인), `meshloom-v26-wheel`의 abi3 wheel로([3D 보기, 고체 역학](packages/simcase/studio_3d.md#고체-역학열응력)) |
| `galerkin-order-gates` | Ubuntu 24.04; main push와 수동 dispatch에서만; 한도 180분 | pull request 부분에 넣기엔 긴 galerkin 등록 차수 시험. 각각 스위치가 있을 때만 정의됨: 2D 과도 Navier–Stokes의 공간 차수, `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1`로 `tests/galerkin/test_transient_navier_stokes_solver.py`의 `test_spatial_orders_with_dt_tied_to_h`(`n = 8 ... 64`, 8~181 단계; 로컬 한 코어 약 7분, 거의 전부 `n = 64`); 그리고 `k(T)`와 복사를 함께 쓰는 과도 3D 열의 등록 재시도 B2′ 전 단계 행, `OPENPHYSICS_RADIATION3D_KT_GATES=1`로 `tests/galerkin/test_thermal_radiation3d_transient_conductivity_model.py`의 `test_b2_prime_uniform_refinement_all_levels`(가장 고운 단계 로컬 한 코어 약 460 s); 그리고 3D 과도 Navier–Stokes의 쌍 `4 → 8` 공간·벽 힘 차수, `OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES=1`로 `tests/galerkin/test_transient_navier_stokes3d.py`의 `test_w1_w7_orders_on_the_pair_4_to_8`(로컬 한 코어 264 s); 그리고 적응 2D 탄성의 등록된 수렴 속도, `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`로 `tests/galerkin/test_adaptive_elasticity_rates.py`의 큰 시험 여섯(합쳐서 10분). 넷씩 함께 돕니다. meshloom 없이 checkout에서 실행하고, 단계가 `NODES`에 node id를 적고 정확히 그것들이 돌았는지 확인. pull request는 소스·설치 부분에서 파일들의 다른 시험을 실행([2D 과도 Navier–Stokes](packages/galerkin/transient_navier_stokes.md#검증), [열복사](packages/galerkin/thermal_radiation.md#열전도율-모델과-함께-쓰는-과도-3d)) |
| `Validate main-only` (`validate-main-only.yml`) | Ubuntu 24.04; 수동 실행에서만 | 브랜치에 대해 `main-only.yml`의 job을 `validate.yml`의 나머지 없이 돌리고 gate `main-only-gate`; 같은 head SHA의 green pull request 실행과 함께일 때에만 증거(아래 참조) |

필수 검사는 **`tests`** 하나입니다. 여섯 부분이(나뉜 부분의 모든 job, 설치 플랫폼 job 아홉 개, Studio 3D 면 브라우저 검사 모두 포함) 모두 성공해야 통과하며, 하나라도
실패·취소·건너뜀이면 실패합니다. main push와 수동 dispatch에서는 job `main-only`도 성공해야 합니다. 이 job은
`.github/workflows/main-only.yml`(meshloom V26 job 세 개, `geometry3d-full-*` job 열다섯 개, 풀이 관문 job 다섯 개 `heat3d-solver-gates`, `heat3d-solver-hard`, `elastic3d-solver-gates`, `elastic3d-amg-gates`, `electrostatics3d-gates`, `studio-mesh3d-w8`, `studio-stress3d-caps`, `galerkin-order-gates`)을 부르며,
그 파일의 gate job은 그중 하나라도 성공하지 않으면 실패합니다. pull request에서는 `main-only`, `installed-tests`, `installed-platforms`가 돌지 않으므로
`tests`는 셋 다 건너뜀이기를 요구합니다. 문서만 바꾼 변경도 이 검사가 필요합니다. `pyodide-smoke`는
`tests`가 요구하는 job이 아닙니다. 결과는 pull request에 보이지만 병합을 막지 않습니다.

**CAD 작업기를 기다리는 부분.** `tools/shards/cad_worker_files.json`에 적힌 시험 파일만 작업기를 돌리므로,
`linux-py312-cad-tests`의 부분만 그 빌드를 기다립니다. 그 시험 가운데 많은 것이 작업기가 없으면 건너뛰기 때문에, 다른 부분에 작업기가
그냥 없으면 안 됩니다. 거기서는 `--cad-worker=without`이 그 자리에 대역을 둡니다. 시험은 대역을 작업기처럼 찾고, 대역은
불릴 때마다 기록하고 실패합니다. 호출이 하나라도 있으면 그 부분이 실패하고 시험 파일의 이름을 알려 줍니다. 또 가져오는 모듈을 거쳐
작업기에 닿을 수 있는 시험 파일은 모두 «돌린다» 또는 «이름만 나온다»로 적혀 있어야 한다는 시험이 있습니다. 새 파일을 분류하려면:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --cad-worker=without tests/simcase/test_new.py
```

**`main`에서 채우는 캐시.** `warm-caches.yml`은 `main` push가 CAD 작업기나 meshloom의 소스(또는 캐시 키)를 바꾸면 곧바로
CAD 작업기, 그 SolidCraft 빌드, meshloom 커널을 빌드해 둡니다. 전체 실행의 대기열과는 따로 돕니다. pull request는 `main`이
쓴 캐시와 자기 캐시만 읽으므로, 전체 실행이 앞 실행을 기다리는 동안에는 새 pull request마다 작업기를 다시 컴파일했습니다. 키와
경로는 `.github/actions/`의 action에 한 번만 적고, 이 워크플로와 `validate.yml`이 함께 씁니다. 필수 검사가 아닙니다. 이것이
실패하거나 캐시가 지워졌으면 `validate.yml`이 없는 것을 빌드합니다.

**Studio 3D 면 브라우저 검사** (`studio-3d-faces-browser`). 이 job은
`tools/studio_browser/model3d_faces_browser.mjs`를 Chromium에서, job이 띄운 Studio 서버에 대고 돌립니다.
Studio 3D 페이지의 호출 지점 여섯 곳을 지키는 유일한 검사입니다. 그곳의 변이 여섯 개는 다른 검사를 모두
통과하고 이 스크립트에서만 실패합니다. Playwright는 `tools/studio_browser/package-lock.json`에 고정되어
있으며(1.63.0, Apache-2.0; CI 도구이며 배포판에 들어가지 않음), job은 그 버전이 쓰는 Chromium을
내려받습니다. 이 job을 더한 pull request와 그 뒤 main push 다섯 번이 모두 green이어서 2026-12-02부터
`tests`가 이 job을 요구합니다. 그 기간에는 gate 밖에 있었습니다. 2026-12-03부터 이 job은 면 검사 결과와
상관없이 그 뒤에 `tools/studio_browser/model3d_builder_browser.mjs`(작업 공간의 3D 모델: 검사 15개, 클라우드
컨테이너에서 30~31초)와 `model3d_heat_browser.mjs`(그 열, 실행, 결과: 검사 11개와 기록되는 W14 시간,
34~35초)도 돌립니다. 전에는 어떤 job도 이 둘을 돌리지 않았고, 서버의 응답이 바뀐 것을 아무도 보지 못했습니다.
2026-12-04부터는 `model3d_recovery_browser.mjs`(브라우저 복구의 3D 모델: RC6, RC7, RC9, RC10; 22~23초)도 돌립니다.
2026-12-23부터는 `open_document_browser.mjs`(File › Open으로 연 JSON 문서와 그 실행, 모든 화면에서 모든 종류의 파일 열기, 검사 15개, 52초)도 돌립니다.
2026-12-24부터는 `typing_browser.mjs`(서버의 답이 곧바로, 늦게, 오류로 오거나 실행이 끝나는 동안 칸에 친 값, 적용하지 않은 값, 모든 화면, 검사 37개),
`page_files_browser.mjs`(따로 된 화면의 저장과 내보내기, 검사 15개, 20초),
`unsaved_browser.mjs`(그 화면들에서 치거나 고친 것이 말없이 없어지지 않음: 다른 줄과 탭, 다른 문서, 새로 고침, 검사 20개)도 돌립니다. 마지막 단계는
같은 서버에 대고 `open_asks_browser.mjs`(프로젝트의 모델에서 같은 것, 새로 고친 뒤 되살아나는 것, 3D 모델 화면에 적고 적용하지 않은 글, 검사 34개, 75초)도 이어서 돌립니다.
여덟 단계는 각각 자기 포트(8765~8772)에 자기 Studio 서버를 띄우며, 서버를 띄우기 전에 그 포트가 이미
응답하거나 기다리는 동안 서버가 끝나면 실패하고, 끝날 때 자기 서버를 멈추고 기다립니다. 그래서 어떤 서버도
다른 단계 대신 응답할 수 없습니다. job의 artifact에는 출력 폴더 여덟 개가 들어 있습니다. 로컬에서 돌리려면 저장소 루트에서
`(cd tools/studio_browser && npm ci && npx playwright install chromium)` 다음
`python -m simcase.studio --no-browser --port 8765 &`와
`node tools/studio_browser/model3d_faces_browser.mjs http://127.0.0.1:8765 out-dir`(또는 새 서버에 대고
`model3d_builder_browser.mjs`, `model3d_heat_browser.mjs`, `model3d_recovery_browser.mjs`, `open_document_browser.mjs`, `typing_browser.mjs`, `page_files_browser.mjs`, `unsaved_browser.mjs`)를 실행합니다.

CI에 없는 것: `leave_page_browser.mjs`(다른 모델을 열며 화면을 떠날 때 잃는 것이 없음, 1분)와 `apply_browser.mjs`,
`apply_documents.py`(모든 종류의 문서를 다른 단위로, 또 이유를 적어 받아들인 값으로 써서, 고치지 않고 적용하기와 숫자 하나씩
바꾸기, 문서 363개), `workspace_inputs_browser.mjs`(광학, 열 평판, 줄 가열 작업 공간에서 같은 일, 1분), `evidence_browser.mjs`(3D 결과의 "이 답을 어디까지 믿어도 되나?" 칸, 1분). 화면의 칸이나
화면을 열고 떠나는 방식을 고친 뒤에 돌리세요.

**main 전용 job, 정의는 하나.** main push와 수동 실행이 돌리고 pull request는 돌리지 않는 job은
`.github/workflows/main-only.yml`(`on: workflow_call`)에만 적혀 있습니다. `validate.yml`은 이것을 job `main-only`로
부르고, 그 검사는 `main-only / <job>`으로 보입니다. 2026-11-29까지 형상 검사는 job 하나 `geometry3d-full`(패키지
문서와 시험 파일이 아직 쓰는 이름)이었고, 30분 한도를 넘어섰습니다(수동 실행 46246819995: G1과 G1-P 단계만
22분 21초, job은 30분에 취소). 이제 검사 묶음마다 job 하나씩, 열다섯 job이 동시에 돌며, 각 job은
`OPENPHYSICS_GEOMETRY3D_FULL=1`, 같은 pytest 줄, "돌았는지 확인" JUnit 단언 중 자기 몫, 자기 artifact
`geometry3d-full-<family>`를 가집니다. GitHub는 불린 job이 건너뛰어졌을 때 부르는 job의 결과를 문서화하지 않으므로,
파일 자체의 `gate` job(`if: always()`)이 다른 job을 모두 기다리고 하나라도 성공하지 않으면 실패합니다.
G1-P는 시드별로 `geometry3d-full-g1p-prisms-1`과 `-2`에 나뉩니다(2026-12-01). job 하나일 때 main push에서
18:08까지 걸려(run 46667367153; main 실행 열세 번에서 10:40~18:08, 러너 CPU가 좌우) 20분 규칙에 가까웠습니다.
`OPENPHYSICS_GEOMETRY3D_G1P_PART=k/n`(`OPENPHYSICS_GEOMETRY3D_FULL=1`일 때에만 읽음)은 seed % n == k % n인
시드만 남깁니다. 부분 1은 홀수 시드 100개와 `tests/simcase/test_geometry_engine3d_extrude.py`의 나머지(그 실행의
시험 1027.6초 중 563초), 부분 2는 짝수 시드 100개만(`-k`, 464초) 돌립니다. 각 부분의 JUnit 검사는 자기 시드를
정확히 적으며, 시험은 두 시드 집합이 겹치지 않고 합쳐 모든 시드인지 확인합니다. 두 번째 작업은
꼭짓점에서 닿는 셀도 검사합니다. 슬래브 400개, 공유 꼭짓점이 가장 가까운 집합 300개, 격자 집합
300개를 실행하며, JUnit 보고서에 세 시험이 각각 사용한 시드 수를 기록합니다.
`tools/tests/test_main_only_split.py`가 확인하는 것: 여섯 묶음이 합쳐 `geometry3d-full`이 돌리던 것을 정확히
돌리는지(시험 파일마다 한 번, 같은 플래그, 단언 줄마다 한 묶음), gate가 다른 job을 모두 기다리는지, 하나가 건너뜀·취소·실패면
필수 `tests`가 실패하는지(gate를 bash로 실행), `validate.yml`이 이 job을 직접 정의하지 않는지.

**main 전용 묶음에 검사 더하기.** pull request는 건너뛰고 main이 전부 돌리는 검사는 `validate.yml`이 아니라
`main-only.yml`의 job에 넣으며, 자기 커밋 하나로 넣습니다.

1. **묶음.** 검사가 import하는 시험 파일이나 주제가 같은 묶음에 넣습니다. 맞는 묶음이 없으면 새 묶음을
   만듭니다(5단계).
2. **pytest 줄.** `env: OPENPHYSICS_GEOMETRY3D_FULL: "1"`(검사 자체의 스위치가 있으면 그것도)을 가진 run 단계에
   넣습니다. 그 단계는 실행할 파일을 `$RUNNER_TEMP/g3d`에 복사하고, 그 디렉터리로 옮겨, 파일을 명시적으로
   적고(디렉터리는 적지 않으므로 보조 모듈이 수집되지 않음) `--junitxml="$RUNNER_TEMP/g3d-out/<name>.xml"`을
   씁니다. 체크아웃 밖에서 도는 이유는, 루트 `conftest.py`가 meshloom을 컴파일된 커널 없이 소스에서 import해
   시험을 건너뛰게 하기 때문입니다.
3. **돌았는지 확인.** 같은 단계가 이어서 그 JUnit 보고서를 읽습니다. 첫 단언은 수 줄
   `assert counts == {"skipped": 0, "failures": 0, "errors": 0}, counts`이고, 다음 단언은 새 시험을 정확한
   이름이나 정확한 개수로 적으며, 단계는 `<n> tests; <what> ran`을 출력합니다. pytest에서 건너뛴 시험은
   통과로 세므로, 이 줄이 없으면 건너뛴 검사가 green으로 보입니다.
4. **준비 단계.** 묶음의 "Prepare the copy outside the checkout" 단계는 실행 파일이 import하거나 읽지만
   실행하지 않는 모듈과 데이터 파일(`test_geometry_engine3d.py`, 저장된 참조값 JSON 등)을 run 단계보다 먼저
   모두 복사합니다.
5. **새 묶음.** `geometry3d-full-cavity`를 새 id `geometry3d-full-<family>`로 복사하고, artifact 이름은 id와
   같게, `needs: meshloom-v26-wheel`과 `timeout-minutes: 30`으로 둡니다. id를 gate의 `needs`, `RESULTS`, job
   개수에 적습니다. 한 묶음은 지금까지 본 가장 느린 runner에서 job 시작부터 끝까지 20분 이하여야 하며, 실제
   실행에서 20분을 넘으면 명시적 k/n 분할과 모든 시드가 정확히 한 번 도는지 보는 시험으로 시드별로 나눕니다.
6. **시험.** `tools/tests/test_main_only_split.py`에서 실행 파일과 pytest 플래그를 `BEFORE_FILES`에, 새 단언
   줄을 `BEFORE_ASSERTIONS`에, 복사만 하는 파일을 그 묶음의 `HELPERS`에, 새 묶음을 `FAMILIES`에, 시드별로 여러 묶음에 나뉘는 파일(G1-P처럼)을 `PARTITIONS`에 더합니다. 이
   목록들은 묶음들이 합쳐 돌리는 것을 고정하며, 항목을 지우려면 커밋 메시지에 이유를 적어야 합니다. 시험은
   이 규칙을 `FAMILY_SWITCH`의 job id 접두사(`geometry3d-full-`, `heat3d-solver-`, `elastic3d-solver-`)에, 각각
   pytest 단계가 1로 두는 스위치와 함께 적용합니다. 새 접두사로 job을 더하는 커밋은 같은 커밋에서 그 접두사와 스위치를 거기에 더합니다.
7. **병합 전.** 브랜치를 한 번 수동 실행합니다(`gh workflow run validate-main-only.yml --ref <branch>`). run
   id, green `main-only-gate`, 같은 head SHA의 green pull request 실행, 새 검사의 job 시간(분)을 pull request에
   적습니다. rebase한 뒤에는 다시 수동 실행합니다.

**Validate main-only.** `.github/workflows/validate-main-only.yml`은 같은 파일을 브랜치에 대해 수동 실행에서만
돌립니다(`gh workflow run validate-main-only.yml --ref <branch>`). `validate.yml`의 나머지는 돌리지 않습니다. job은
`dispatch-main-only / <job>`으로 보이고 gate는 `tests`가 아니라 `main-only-gate`입니다. `main-only-gate`가 green이라는
것은 그 SHA에서 main 전용 job이 통과했다는 뜻일 뿐이며, 같은 head SHA의 pull request 실행이 green일 때에만 main 전용
단계의 증거가 됩니다. `workflow_dispatch` 실행의 검사는 pull request의 필수 검사에 결코 세지 않습니다. GitHub가 거기서
평가하지 않습니다([필수 상태 검사 문제 해결](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/collaborating-on-repositories-with-code-quality-features/troubleshooting-required-status-checks)).
pull request의 head SHA에서 `validate.yml`을 전체 수동 실행하면 `tests` 검사도 올라가지만, pull request의 필수 `tests`를
채우지도 늦추지도 않습니다(PR #463: 수동 실행의 `tests`가 06:58 UTC에 통과했고, PR은 pull request 실행의 `tests` 3초
뒤인 08:42에 병합).

**gate는 건너뛰지 않습니다.** `if`로 건너뛴 job은 필수 검사에서 통과로 세고, GitHub는 head 커밋에서
워크플로마다 가장 새 check suite만 평가합니다. 그래서 `tests`는 모든 이벤트에서 돕니다(`if: always()`).
payload가 draft인 pull request 이벤트에서는 다른 job이 모두 건너뛰어지고 `tests`가 "This run was
triggered while the pull request was a draft; mark it ready for review to validate."라는 말과 함께 바로
실패합니다. draft의 빨간 `tests`는 정상이며, pull request를 ready for review로 바꾸면 실제 실행이
시작됩니다. draft payload 실행은 자기 concurrency group(접미사 `-draft`)을 써서 실제 실행을 취소할 수
없습니다. push, 수동 실행, draft가 아닌 pull request의 group은 그대로입니다. 남는 경우가 하나 있습니다.
GitHub가 같은 head의 ready 실행보다 draft payload 실행을 나중에 만들면(2026-11-29 #490의 `opened`
이벤트가 `ready_for_review` 실행보다 84초 늦게 실행을 만들었습니다), 그 빨간 실행이 가장 새 suite가 되어
실제 실행이 통과해도 pull request는 draft로 돌렸다가 다시 ready로 바꿀 때까지 막혀 있습니다. 이전에는
그 순서가 실제 실행을 취소하고 `tests`를 건너뜀으로 남겨, 통과로 셌습니다.
`tools/tests/test_validate_gate.py`가 gate의 `if`, draft 단계, 이벤트마다 gate의 판정(bash로 실행),
다른 job의 draft 건너뜀, concurrency group을 고정합니다.

**meshloom V26 job.** 소스 시험 부분은 모든 pull request에서 V26(validation3d.md)을 C3 h = 0.1 없이 Python 하나로 돌립니다.
C3의 h = 0.1은 사면체가 약 127만 개라(코어 하나로 한 번에 513 s, 2.1 GiB) 시험의 다섯 번 실행이 한 부분에 들어가지 않습니다.
`meshloom-v26-wheel`은 고정한 maturin으로 abi3 wheel을 빌드합니다. `meshloom-v26`은 그 wheel을 Python 3.12와 3.15에 설치합니다.
그리고 checkout 밖으로 복사한 `tests/meshloom`에서 `MESHLOOM_V26_FULL=1`로 시험을 돌립니다(루트 `conftest.py`가 커널 없는
meshloom 소스를 import해 시험을 건너뛰게 하기 때문입니다). 이어서 JUnit 보고서로 시험이 실제로 돌고 통과했는지 확인합니다.
`meshloom-v26-compare`는 두 Python에서 사례마다 SHA-256이 같기를 요구합니다. pull request는 이 job들에 러너를 쓰지 않습니다.

**Linux job.** 라이선스 검사 뒤 `tools/check_release_version.py`가 배포판 아홉 개의 버전이
하나인지 확인하고([배포](#배포pypi) 참고) `tools/changelog.py --check`가 [변경 기록 조각](#변경-기록-조각)을 확인한 뒤, Markdown 링크 검사가 돕니다. 저장소에서 추적하는 Markdown 파일의 모든 상대
링크와 `#앵커`가 풀려야 합니다(외부 URL은 가져오지 않습니다. 조각의 링크는 조각 검사가 풉니다). 사전 검사 묶음(정상 경계, 과도 문서, 정상·과도 Studio, 과도 열-역학)을
이어서 돌려서 계약이 깨지면 몇 분 안에 실패합니다. 그 뒤 배포 검사, Studio Node 검사,
자원 관측이 돕니다. 소스 시험을 뺀 이 job은 2026-11-20에 8~11분 걸렸습니다. 45분 제한은
멈춘 실행을 끊기 위한 것이며, 호스트 러너 속도가 실행마다 다르기 때문에 여유를 둡니다.

**저장소 규칙 먼저** (`repository-rules`). 패키지 안과 사이의 계층과 비공개 이름, SciPy SuperLU의 한 입구(`galerkin.core.solve`), 부호와 단위 규약, 저장된 기준값,
Markdown 링크, 등록부, 변경 기록 조각, release 버전, 워크플로를 `tools/check_rules.py`가 저장소의 파일만 읽어 확인합니다. 이 job은
다른 job을 기다리지 않고 CAD 작업기와 meshloom 커널도 필요 없으므로, 어긴 규칙이 소스 부분의 끝이 아니라 1~2분 안에
드러납니다. 먼저 알려 줄 뿐 대신하지는 않습니다. 소스 부분과 `checks` 부분이 같은 검사를 다시 돌립니다. 저장소의 파일만
읽는 새 시험은 그 도구의 목록에 넣으십시오.

**소스 시험** (`linux-py312-tests`). 루트 설정의 `python -m pytest` 전체(`tests/`와
`tools/tests/`의 모든 시험)를 job 마흔 개(그중 넷은 `linux-py312-cad-tests`)에서 동시에 돌립니다. 각 job은 이름으로 찾은 시험 파일 중
`tools/shards/openphysics_shard.py`가 자기 부분에 배정한 것만 읽습니다(모두 읽을 때는 부분마다 1분쯤 걸렸습니다). 파일은 통째로(큰 파일은 아래처럼 시험별로),
큰 것부터, 그때까지 시간이 가장 적은 부분에 배정하며, 시간은
`tools/shards/durations.json`의 파일별 초를 씁니다(표에 없는 파일은 중앙값으로 셉니다).
모든 부분이 같은 파일에서 같은 배정을 계산하므로, 부분을 합치면 모든 시험을
빠짐없이 정확히 한 번씩 돌립니다. 이름으로 고르는 시험은 없습니다. 각 로그 끝에 그 부분의
파일 수, 시험 수, 예상 시간이 나옵니다. job 하나로 돌리던 때 전체 시험은 2026-11-20에 러너
CPU에 따라 44~70분, 네 부분으로는 2026-11-21에 10~21분 걸렸습니다. PR #349의 실행
45409971229(2026-11-24, 수집한 모든 파일이 들어 있음)의 표 기준으로 여덟 부분의 한 부분은 시험 약 21.5분과
준비 약 3분이었습니다. 경계·코너 패널 시험이 들어온 뒤(2026-11-25) 표 합계가 약 378분이고, 고르게 나눈 열두 부분도
러너 속도 차이로 시험 21~42분이 걸려 CI는 표 기준 약 24분씩 열여섯 부분으로 돌렸고, 2026-12-02부터는 소스 시험과 설치 시험 모두 표 기준 21.7분씩 열여덟 부분으로 돌립니다(아래). EPYC 7763 러너에서는
코너 harmonic 풀이가 약 2.3배 느려 시험 job 제한은 60분이었고, 2026-12-10부터는 90분입니다. 등록된 MINRES 반복·메모리 시험(`tests/galerkin/test_stokes3d_minres.py`)이 로컬 한 스레드에서 40분 걸렸고, 이 시험이 든 설치 부분이 러너에서 60분 안에 끝나지 않았기 때문입니다(run 48649842429, 7부분). 이 제한은 멈춘 실행을 끊기 위한 것입니다. 거기서 끊긴 job은 로그를 잃을 수 있으므로, 설치 부분은 75분에 스스로 시험을 멈추고 프로세스마다 돌던 시험과 멈춘 위치를 찍습니다. 표에 없는 파일은 얼마나 오래 걸리든
중앙값(몇 초)으로 세므로, 파일을 더하면 완전한 실행의 `source-tests-*.xml`로 표를 다시 만드십시오(CI에서 약 3분 걸리는
`test_studio_closed_target.py`가 표에 없이 더해진 뒤 main의 실행 45415835896에서 느린 러너의 5번째 부분이 제한에
닿았습니다). 2026-12-03부터 표는 2026-12-01~03의 main 완전 실행 여덟 번과, 그 마지막 다섯 실행에 처음 들어오거나 바뀐 파일을 위한
pull request 실행 한 번씩(각 실행의 소스 부분과 설치 부분, 2026-12-03 전에는 열여섯 개씩, 그 뒤에는 열여덟 개씩, 아래 분할로 옮긴 시험은 같은
JUnit 시간으로 새 파일에 대응)에서 파일마다 가장 느린 시간을 남깁니다(아래 `--slowest`). 시험 파일 616개,
393.8분, 표 기준 열여덟 부분마다 21.9분입니다. 2026-12-10에는 run 48649842429의 JUnit 시간으로 배치가 더하거나 바꾼 파일을 넣었고 파일마다 가장 긴 시간을 남겼습니다. 다른 파일의 시간은 그대로입니다(시험 파일 786개, 670.9분, 부분마다 37.3분). 그 run에서 어느 부분도 끝내지 못한 `tests/galerkin/test_stokes3d_minres.py`는 완전한 run이 잴 때까지 로컬 한 스레드 시간으로 둡니다. 2026-12-14에는 PR #715의 배치가 더하거나 바꾼 시험 파일 58개(표에 없던 것 45개)를 같은 방식으로 그 run 49256841755에서 넣었고, 파일마다 표·소스 부분·설치 부분 중 가장 긴 시간을 남겼습니다(시험 파일 849개, 743.8분, 열여덟 부분마다 41.3분). 그 파일들을 중앙값으로 센 그 run의 부분은 21.7분에서 61.3분 걸렸습니다. 2026-12-15에는 PR #719의 run 49319240089에서 그 PR이 더하거나 바꾼 시험 파일 12개와, 그 run이 잰 다른 시험 파일 중 표에 없던 것을 모두 같은 방식으로 넣었습니다. 모두 92개(새로 83개)이고 시험 파일 932개, 815.2분, 열여덟 부분마다 45.3분입니다. 그 run의 소스 부분 10은 79.8분(시험 76.2분) 걸렸는데, 그중 20.8분이 표가 중앙값 3초로 센 `tests/simcase/test_em_tm0_axisymmetric_document.py`였습니다. 그 run의 파일별 소스 시간으로 다시 계산하면 옛 표가 나누는 부분은 19.5분에서 78.7분, 새 표의 부분은 30.3분에서 59.9분입니다. 그 run이 모으지 않은 시험 파일(그 뒤 main에 들어온 CAD 파일)은 여전히 중앙값으로 셉니다. 2026-12-15 배치는 표에 없던 자기 시험 파일 열 개를 CI run이 잴 때까지 로컬 한 스레드 시간으로 넣었습니다(시험 파일 942개, 832.7분, 가장 긴 것은 720초인 `tests/galerkin/test_magnetostatics3d_derivatives.py`: 소스 부분이 설치하는 JAX와 PyTorch가 있으면 약 12분). 평면 접촉 시험 파일 여섯 개(각 1초 미만)도 같은 방식으로 넣었습니다(시험 파일 1002개). 축대칭 TM0 스윕 시험 파일 세 개도 다른 부하가 없는 기계의 로컬 한 스레드 시간으로 같은 방식으로 넣었습니다(27.3, 46.9, 79.8초; 시험 파일 1011개, 856.7분). 2026-12-15h 배치가 더하는 다른 시험 파일 18개도 같은 방식으로 넣었습니다(0.5~70.5초; 시험 파일 1035개, 865.1분). `tests/galerkin/test_transient_heat3d_factorizations.py`는 픽스처가
분해마다 쓰레기 수집을 하지 않게 된 뒤의 네 실행에서만 가져옵니다(30.8초; 그 전 두 실행에서는 같은 부분에서 앞서 돈
시험들의 객체만큼 수집이 늘어 1464.8초). 그 전에는 두 계열의 파일이 없어 중앙값으로 계산되었고, main에서 한
소스 부분이 30.7분(`tests/galerkin/test_transient_heat3d_factorizations.py`만 485.6초), 그다음 26.6분
(`tests/simcase/test_geometry_curved3d_region_points.py`, 282.1초) 걸렸습니다.
처음 세 실행에서 이전
표(2026-11-27/28의 열한 벌, 약 398분)는 수집된 파일 100개가 없었고 가장 긴 부분이 25.4~26.1분 걸렸습니다.
코너 조화 파일들은 시험 파일이 그대로인데 그 실행들에서 이전 표보다 약 다섯 배 빨리
돌았습니다(`tests/galerkin/test_laplace_corner_harmonic_guard_field.py`: 그때 1280.0초, 지금 167.9~236.6초).
러너와 라이브러리 중 무엇이 차이를 만들었는지는 밝혀지지 않았으며, 이전 시간이라면 한 부분이 약 52분
걸릴 수 있어 60분 제한 안입니다. 파일을 통째로 배정하므로 가장 큰 파일이 한 부분의
바닥입니다(`tests/galerkin/test_laplace_corner_linear_field.py`는 지금까지 본 가장 느린 러너에서 23.4분, 2026-12-01의
main 실행 세 번에서 시험 전체의 16분의 1보다 긴 23.3분이어서, 그중 18.3분인 형상 1의 시험을
`tests/galerkin/test_laplace_corner_linear_field_unequal_pair.py`로 옮겼습니다).
같은 이유로 5.5분짜리 M3 판 세밀화 연구는 자기 파일(`tests/galerkin/test_cavity_mesh_slab_refinement.py`)에
둡니다. corner-field 모듈은 밀집 풀이 하나를 캐시로 여러 시험이 함께 쓰므로, 시험 하나씩이 아니라 시험들이
함께 쓰는 캐시된 풀이별로 나눕니다. 시험 하나씩 나누면 그 풀이를 다른 부분에서 다시 돌리게 됩니다.
로컬에서 한 부분만 돌리려면:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --shard 2/28
```

각 부분은 `packages/meshloom/`의 모든 파일을 해시한 키의 캐시에서 meshloom의 컴파일된 커널을 다시 씁니다. 파일이 하나라도
바뀌었으면 부분마다 컴파일합니다(1분쯤).

**설치 부분은 2026-12-24부터 느린 시험을 뺍니다.** 그 러너는 소스 부분이 씁니다. 설치 시험은 거의 모두 소스 부분에서도 돌고,
느린 시험 582개가 설치 쪽 시간의 70 %였습니다. 실행 51516920760에서 시험마다 여는 파일을 기록하니, 나머지 시험
41,000여 개가 wheel의 파일 923개를 모두 열었습니다. 느린 시험만 여는 파일, 진입점, 다른 배포판은 없었습니다. 잃는 것은 느린
시험의 답을 설치한 패키지로 확인하는 일입니다. `node`가 스스로 여는 파일은 기록하지 못했습니다. 저장소 변수
`INSTALLED_SLOW_TESTS=run`은 모든 실행에, 수동 실행의 입력 `installed_slow_tests`는 그 실행에 이 시험들을 되돌립니다. 그때는 부분의
수도 전처럼 소스 25, CAD 3, 설치 28입니다.

2026-12-23부터 2026-12-24까지 main에서는 두 시험 모두 스물여덟 부분으로 돌았습니다(소스 시험은 25부분과 CAD 3부분). 열여덟 부분일 때 전체 실행 두 번이 79분과 87분
걸렸고, 거의 전부가 가장 긴 부분의 시간이었습니다. 릴리스가 이 실행을 기다립니다. 더 늘리지 않은 까닭은 이틀 동안의
실행에서 저장소의 job이 동시에 180개를 넘지 못했기 때문입니다. 그때 시작한 job은 중앙값 2분, 길게는 10분을 기다렸고,
180개 아래에서는 중앙값이 2초였습니다. 이제 main 실행은 동시에 많아야 90개쯤의 job을 쓰므로
job 44개짜리 pull request 실행 둘이 함께 돌 자리가 남습니다.

**Ubuntu 패키지.** Gmsh를 불러오는 job들은 `.github/actions/apt-packages`를 부르는 `.github/actions/gmsh-libraries`로 시스템
라이브러리를 갖춥니다. 러너에 없는 것은 보통 작은 패키지 둘(185 kB)인데, 전에는 job마다 패키지 목록 15 MB를 받았고,
2026-12-23에는 느린 미러가 150초 안에 다 보내지 못해 실행 하나가 실패했습니다. 이제는 러너 이미지별로 키를 둔 Actions
캐시의 패키지 파일로 설치합니다. 캐시가 없으면 이미지에 이미 있는 목록으로 apt를 쓰고, 그다음 러너의 미러에서, 그다음 Ubuntu의
서버에서 `noble` main의 목록만 받습니다. 시도마다 시간 제한이 있고, 끝내 패키지가 없으면 job이 그 이름을 알리며 실패합니다.
브라우저 검사도 Playwright의 dry run이 없다고 알린 패키지(대부분 글꼴)를 같은 방법으로 설치합니다. 워크플로가 직접
`apt-get`을 부르지 않습니다.

**pull request의 빠른 시험.** pull request에서 소스 시험은 설치 부분이 비운 러너까지 써서 서른여섯 부분으로, `--fast`로 돌며, `tools/shards/slow_tests.json`에
적힌 시험을 뺍니다. main 실행 세 번의 평균이나 빠른 시험 실행에서의 시간이 30초 이상인 시험과, 그 시험과 느린 풀이를 함께 쓰는
시험입니다(약 32,000개 중 434개). 아주 빼는 것은 아닙니다. 병합 뒤의 main push 실행이 모든 시험과 Linux 설치 부분, Linux·macOS·Windows
설치 패키지 검사, `main-only` job을 돌립니다. 목록에 없는 시험은 돌기 때문에 새 시험은 언제나 돕니다. pull request가 바꾼 시험 파일의 시험도
모두 돕니다(`--changed-files=PATH`). 패키지 코드만 바꾸거나 여러 시험이 함께 쓰는
파일(`*_cases.py`, `conftest.py`, 저장된 기준값)만 바꾼 경우에는 그것을 쓰는 느린 시험이 돌지 않으므로, 해당하는
시험을 로컬에서 돌리고 pull request에 적으십시오. 느린 시험이나 설치한 패키지에서만 드러나는 실패는 `main`에서
나타납니다. 그 상태를 배포하기 전에 고치거나 되돌리십시오. `Release` 워크플로는 전체 실행(main push나
수동 실행)이 통과한 커밋만 올립니다. 빠른 시험을 로컬에서 돌리거나, 브랜치에서 모든 시험을 CI로 돌리려면:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --fast
gh workflow run validate.yml --ref <branch>
```

**큰 파일은 시험별로 나눕니다.** 한 실행에서 5분이 넘는 시험 파일은 이제 통째로 한 부분에 가지 않습니다. 그 파일의 시험 중
`slow_tests.json`에 적힌 것은 하나씩 따로, 나머지는 함께 배정합니다. 그래서 그런 파일을 바꾼 pull request가 한 부분이 그
파일을 다 돌릴 때까지 기다리지 않습니다. 모든 시험은 전처럼 정확히 한 부분에서 돕니다. 설치 부분도 2026-12-24부터 같은 파일을 나눕니다.
통째로 두면 시간표로 부분마다 24분인데 가장 긴 파일이 29분이었습니다. 설치 부분은 나눈 파일에서 자기 몫의 시험만 정확히 결과를 냈는지도 확인합니다. 시험들이 일을 함께 쓰는 파일(여러
시험이 쓰는 module·session fixture, 캐시, 함수가 채우는 모듈 수준 컨테이너. 불러오는 시험 모듈의 것도 포함)은 부분마다 그 일을
되풀이하게 되므로 통째로 둡니다. `tools/shards/split_files.json`에는 사람이 살펴본 파일을 적습니다. 나눌지, 어느 시험이나 시험의 어느 사례를 함께
둘지, 그 이유입니다. 목록에 없는 시험도 `"rest": 3`처럼 나눌 수 있습니다. 시험마다 이름에 따라 세 덩어리 중 하나로
가며, 짧은 사례 150개가 합쳐 8분인 `test_cad_part_runner.py`가 그렇습니다. 플러그인이 이런 공유를 스스로 찾으므로, 어느 항목의 `shares`에도 없는 새 fixture나 캐시가 생기면 그
파일은 통째로 남고 모든 로그 끝에 이름이 나옵니다(`kept whole, … min`). 12분 이상 걸리는 파일에 아무도 살펴보지 않은 공유가
있으면 시험이 실패합니다.

**같은 풀이를 쓰는 파일은 한 프로세스에서 돕니다.** 어떤 파일들은 같은 경우를 풀고, 엔진은 그 풀이를 프로세스 안에 지켜 둡니다.
원과 비교하는 세 파일은 같은 다각형의 모서리 조화 조립을 쓰며, 한 프로세스가 돌리면 첫 파일이 627초, 나머지가 21초씩입니다
(로컬, 2026-12-24). `split_files.json`이나 변경의 조각에 있는 `same_process`가 그런 묶음과 이유를 적습니다. 묶음은 모두의 시간을
가진 파일 하나처럼 배정합니다. 나뉘는 파일과 3 GB 이상이 필요한 파일은 대신 자기 규칙을 따릅니다.

**부분마다 프로세스 둘.** 러너에는 가상 CPU가 네 개 있고 시험은 대부분 하나만 씁니다. 그래서 소스, CAD, 설치 부분마다
pytest 프로세스 둘을 함께 돌립니다(`.github/actions/source-tests/run.sh`, `tools/run_installed_tests.py --processes 2`).
러너의 메모리는 16 GB이고 어떤 파일은 그 대부분을 씁니다. 그래서 한 러너의 시험을 세 몫으로 나눕니다. 첫 몫이 혼자 돌고,
그다음 나머지 두 몫이 함께 돕니다. `tools/shards/memory_files.json`에 3 GB 이상 쓰는 파일과 잰 최댓값이 있습니다. 7 GB
이상인 파일은 첫 몫에서, 나머지는 둘째 몫에서만 돕니다. 그래서 pull request 하나가 여러 개를 함께 바꿔도 둘이 나란히 돌지
않습니다. 목록에 있어도 바뀌지 않은 파일은 빠른 시험만 돌므로 혼자 돌 필요가 없습니다. 배정은 전처럼 시험이 시작되기 전에
정해지고 모든 시험은 한 번씩 돕니다. 소스 부분은 시험마다 잰 최댓값을 artifact의 `source-tests-memory-of-<몫>.jsonl`에
남깁니다. 새 시험이 3 GB 이상 쓰면 그 파일만 따로 재서 자기 조각의 `memory_files`, `peak_mb`에 넣으십시오(아래). 프로세스는 앞 시험의 메모리를 쥐고 있기 때문입니다.

```bash
PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --memory-record=peak.jsonl tests/galerkin/test_x.py
```

무거운 파일의 자리를 따로 두기 전인 2026-12-23에 두 번 재니 8.2분과 10.7분이었고, 프로세스 하나일 때는 12.8~13.8분이었습니다. 시험 하나의 시간은
중앙값으로 그대로였고, 메모리는 가장 적을 때 6.8 GB가 남았습니다(부분마다 artifact의 `source-tests-memory-<k>.txt`).

목록은 완전한 main 실행들과 빠른 시험 실행들로 다시 만듭니다. 실행마다 소스 JUnit 파일을 자기 폴더에 풉니다.

```bash
python tools/shards/openphysics_shard.py --slow-tests run-1 run-2 run-3 --fast-runs fast-1 fast-2 --limit 30 --source "<runs>"
```

빠른 시험 실행이 필요한 까닭은, 시험 하나를 빼면 다른 시험이 느려질 수 있기 때문입니다. 풀이 하나를 함께 쓰는
시험들(모듈 fixture나 캐시)은 그중 먼저 도는 시험이 풀이 시간을 모두 떠안습니다. 첫 pull request 실행에서는 뺀 평판
풀이가 다음 시험에서 583초 걸렸고, 그 시험까지 빼자 그다음 시험에서 1,075초 걸렸습니다. 그래서 파일은 세 묶음을
적습니다. `tests`는 시험과 시간, `slow_only_in_the_fast_tier`는 빠른 시험 실행에서만 느린 시험,
`sharing_a_fixture_with_those`는 열 배 이상 느려진 시험과 같은 모듈·세션 fixture를 쓰는 빠른 시험입니다. 마지막 묶음은
풀이가 하나씩 옮겨 가지 않도록 한꺼번에 뺍니다. 캐시로 함께 쓰는 풀이는 실행마다 시험 하나씩 옮겨 가므로, 바뀐
파일을 `--fast`로 다시 돌려 30초 걸리는 시험이 없을 때까지 되풀이합니다.

**변경은 표에 줄을 더하지 않고 조각을 더합니다.** `durations.json`이나 `slow_tests.json`에 저마다 줄을 더하던 변경들은
`main`이 움직일 때마다 충돌했습니다. 이제 시험을 더하거나 이름을 바꾸거나 없애는 변경은 자기 파일 하나,
`tools/shards/added/<topic>.json`을 씁니다. 이름은 가지 이름을 따르고, 어느 표든 필요한 항목만 적습니다.

```json
{"durations": {"seconds": {"tests/x/test_new.py": 40.0}},
 "slow_tests": {"tests": {"tests/x/test_new.py::test_long": 90.0},
                "other_tests_seconds": {"tests/x/test_new.py": 5.0},
                "removed": {"tests": ["tests/x/test_new.py::test_old_name"]}}}
```

각 부분은 표와 모든 조각을 합쳐 읽습니다. 조각이 표보다 앞서고, 두 조각이 겹치면 더 큰 시간이나 메모리를 씁니다. 한 파일을
나누는 법을 두 조각이 다르게 적었거나 모르는 칸, 시간이 아닌 값을 적었으면 그 조각의 이름을 대고 멈춥니다. 없어진 시험 파일의 항목은 무시합니다. 시험을 더하는
pull request의 실행이 끝나면, 그 시험이 있는 checkout에서 실행 결과를 조각에 쓰고, 읽은 뒤 커밋합니다.

```bash
python tools/shards/refresh_from_runs.py <run id> --piece <topic>
```

첫 실행 전에 짐작으로 적은 시간은 느린 시험을 가립니다. 새 풀이의 조각이 파일의 시간만 적고 시험 이름은 하나도 적지 않아,
38,000초의 시험이 pull request마다 돈 일이 있습니다. 그래서 조각이 30초 넘는 시간을 적은 파일에 목록에 오른 시험이 하나도 없으면
저장소 규칙이 실패합니다. 위의 명령이 실행 결과로 이를 풉니다. 느린 시험을 목록에 올리거나, 모두 짧으면(45초 미만) 가장 긴
시험의 시간을 `seconds` 옆의 `longest_test`에 적습니다.

`--piece` 없이 돌리면 모든 조각을 표로 옮기고 표에 씁니다. 이것은 관리 작업이므로 최신 `main` 위의 커밋 하나로 따로 하고, 숫자가
어느 실행에서 왔는지 커밋 메시지에 적습니다.

목록에 있는 시험과 module·session fixture나 캐시를 함께 쓰면서 pull request에 남는 시험은 거기서 그 일을 직접 합니다.
혼자 남은 새 시험 하나가 그 파일의 기둥을 다시 풀어 198초 걸린 일이 있습니다. 그래서 `slow_tests.json`에 이런 시험과 그
시간을 적고(`left_sharing_work`), 저장소 규칙에 든 `tools/tests/test_slow_list_sharing.py`가 빠진 것이 있으면 실패합니다.
그때는 같은 명령을 실행 번호 없이 돌립니다(`python tools/shards/refresh_from_runs.py --piece <topic>`). 함께 쓰는 일을 혼자 하게 될
시험은 목록에 들어가고, 나머지는 기록되어 다음 갱신 때 시간이 채워집니다. 시간을 손으로 적지 않습니다.

시간표가 맞아야 부분들의 길이가 고릅니다. 가끔, 또는 pull request의 한 부분이 다른 부분보다 훨씬 오래 돌 때, 최근
실행들로 시간을 다시 정하십시오. 러너의 CPU가 서로 다르므로 다섯 실행 이상이 필요합니다.

```bash
python tools/shards/refresh_from_runs.py --times <run id> <run id> <run id> <run id> <run id>
```

목록의 시험은 `main`에서만 돕니다. 그래서 그 시험과 파일 전체의 시간은 `main`의 전체 실행으로 고칩니다. 거기서는 모든 시험이
소스 부분에서 돌고, 대부분은 다른 러너의 설치 부분에서도 돕니다. 러너는 최대 1.7배 차이가 나므로, 스크립트가 함께 돈 시험들로
러너마다 얼마나 느렸는지 추정해 그만큼을 뺍니다. 실행을 여러 개 주십시오. 평균을 내며, 시간이 절반 넘게 달라진 시험은 그 뒤의
실행만 셉니다. 값이 없거나 10 % 넘게 틀린 것을 바꿉니다.

```bash
python tools/shards/refresh_from_runs.py --main <main의 run id들>
```

이런 실행을 `--main` 없이 주지 마십시오. 거기서는 같은 파일의 시험들이 함께 쓰는 일을 목록의 시험이 대신합니다.

기준보다 짧은 시험도 pull request에서 뺄 수 있습니다. 한 파일의 짧은 시험 여럿이 쌓이는 경우입니다. 조각의 `tests`에 시간을,
`listed_below_the_limit`에 까닭을 적으십시오. 목록을 다시 만들어도 이 항목은 남습니다.

45초 이상인 시험을 더합니다(한 실행이 느린 러너에서 돌았을 수 있어 기준의 1.5배로 봅니다). 풀이를 함께 쓰는 시험은 그
풀이가 300초 이상일 때만 한꺼번에 뺍니다. 그 전까지 새 시험은 아무리 느려도 모든 pull request에서 돕니다.
그런 시험을 돌린 부분은 실행 요약에 그 이름과, 실행이 끝난 뒤 돌릴 명령을 적습니다. 한 파일의 그런 시험이 모두 10분 이상일 때만 검사가 실패합니다.
그 시험을 들여오는 pull request에도 알리므로 병합 전에 목록에 넣으십시오. 그러지 않으면 그때부터 다른 모든 pull request가 그 시험을 돌립니다.

2026-12-04에는 main 실행 47311713729와 47315648180의 소스 18개와 설치 18개 부분에서 파일별 시간을
갱신했습니다. 두 번째 소스 실행의 680개 파일 중 64개에는 그전까지 중앙값을 사용했습니다.
그중 역학 연구 시험 하나는 첫 실행에서 7.6분 걸렸습니다. 첫 실행까지만 반영한 가중치로
두 번째 실행의 시험 시간을 재배분하면 가장 긴 소스 부분은 21.0분에서 19.1분, 설치 부분은
22.2분에서 20.4분으로 줄어듭니다. 준비 시간과 러너 대기 시간은 제외한 값입니다.

시험 시간의 균형이 어긋나면, 한 번의 완전한 실행에서 나온 JUnit 파일(artifact
`source-tests-*`를 모두 한 폴더에 푼 것)로 저장소 루트에서 표를 다시 만듭니다.

```bash
python tools/shards/openphysics_shard.py --update source-tests-*.xml --source "Validate packages run <id> (main <sha>)"
```

한 부분은 러너 하나에서 돌고, 한 실행의 시간은 빠른 러너와 느린 러너가 섞인 것이라서 그 시간으로
나눈 부분이 느린 러너에서는 계획보다 훨씬 오래 걸릴 수 있습니다. `--slowest`는 대신 모든 부분
전체를 여러 벌(각각 자기 폴더에 푼 한 실행의 `source-tests-*` artifact, 또는 그 실행의
`installed-test-results-<k>-of-28`; 2026-12-23 전에는 `-of-18`) 받아 파일마다 가장 긴 시간을 남기며, 그러면 부분들이 지금까지 본
가장 느린 러너 기준으로 나뉩니다.

```bash
python tools/shards/openphysics_shard.py --slowest run-1-source run-1-installed run-2-source --source "<runs>"
```

**배포 검사** (`tools/check_distributions.py`). 패키지 아홉 개(`openphysics` 메타
배포판 포함)를 고정 빌드 도구로 빌드하며, 각 wheel은 자기 sdist에서 빌드합니다.
`twine check --strict`로 메타데이터를 확인합니다. 배포물에는 패키지 코드만 들어갑니다.
sdist에는 `src/` 아래의 import 패키지, `README.md`, `LICENSE`, `NOTICE`, 빌드 파일(`pyproject.toml`,
`setup.py`, 빌드가 만드는 `PKG-INFO`, `setup.cfg`, egg-info)만 있고,
wheel에는 최상위에 둔 import 패키지와 dist-info만 있으며 `LICENSE`와 `NOTICE`는
`.dist-info/licenses/`에 들어갑니다. 시험·문서·예제·도구는 `packages/` 밖에 있으므로
어느 패키지도 `MANIFEST.in`이 필요 없습니다. 들어가야 할 내용은 손으로 적은 목록이
아니라 `packages/<name>/`에서 Git이 추적하는 파일로 정합니다. `src/` 아래의 추적 파일 전부(sdist에서는 `src/<import 이름>/…`,
wheel에서는 `<import 이름>/…`)와, sdist에서는 위에 적은 최상위 파일 중 Git이 추적하는 것이
모두 있어야 하고 checkout과 바이트가 같아야 합니다(`LICENSE`, `NOTICE` 포함). 그 밖의
파일이 압축본에 있거나, `packages/<name>/`에 그 밖의 파일이나 폴더(위 파일과 `src/` 말고는
`.gitignore`만 허용. 예: `tests/`나 `docs/` 폴더) 또는 `src/` 안에 import 패키지가 아닌 것을
Git이 추적하고 있으면 실패합니다.

이어서 wheel을 checkout 밖 새 환경에 설치합니다. 배포된 모든 모듈(`__main__` 제외)과
Studio 정적 파일은 그 환경에서 checkout과 같은 바이트로 로드돼야 합니다. 이 검사는
`tests/`의 pytest 시험을 돌리지 않으며, 그 시험은 `installed-tests`가 돌립니다. 이 검사는
공개 API·CLI·저장 파일을 확인하는 wheel 전용 소비자(`tools/wheel_consumers/test_*_wheel.py`),
고른 galerkin과 simcase 예제, 독립 수용 소비자를 돌립니다. 이들은 checkout이 추적하는 파일을 checkout 밖
임시 디렉터리로 복사해(해시는 `consumer-file-hashes.json`에 기록) 설치된 wheel을 대상으로
`python -I`로 실행하므로 checkout이 섞이지 않습니다. 설치된 환경은
`tools/check_licenses.py`를 통과해야 합니다. Studio Node 검사는 설치된 Studio 파일로 돌고,
Studio 브라우저 검사는 Chrome에서 작은 실제 모델을 돌립니다. 정상·과도 직사각형 문서에 이어 배포 정상·과도 영역 예제(영역 색, 범례, 영역 표, 커서 표시)를 확인합니다. 마지막으로
`tools/audit_distribution_artifacts.py`가 보관된 압축본의 체크섬과 sdist·wheel의 정확한
내용을 다시 확인합니다.

**설치 시험** (`tools/run_installed_tests.py`). 모든 패키지를 빌드하고(각 wheel은 자기
sdist에서), 압축본을 배포 검사와 같은 규칙으로 확인합니다. wheel 아홉 개를 각 metadata가
선언한 모든 extra와 함께 checkout 밖 임시 디렉터리의 새 환경에 설치하고(이 실행이 빌드하지 않는 우리 배포판을 요구하는
extra는 뺍니다. CAD 작업기를 요구하는 `openphysics[cad]` 하나뿐이며, 그 설치는 릴리스의 전체 설치가 확인합니다. 로그에 이름이
남고, 다른 extra가 빠지면 도구 시험이 실패합니다), 시험에만 필요해 어느
패키지도 선언하지 않은 배포판(스크립트의 `TEST_ONLY`)도 고정 버전으로 함께 설치합니다. 그 옆에는
`tests/`, `examples/`, `docs/` 아래의 추적 파일, 단위 배치의 고정 문서(`tools/units_batch/fixtures/`,
시험이 읽는 JSON 데이터)와 루트 `pyproject.toml`만 복사하고 `packages/` 아래와 `tools/`의 다른
파일은 복사하지 않습니다. 복사한 파일의 해시는
`suite-file-hashes.json`에 기록합니다. 이어서 `tests/`의 Python 시험 전체를 `python -I -m pytest`로
실행하며, 이름으로 고르는 시험은 없습니다. 시험이 실패하는 경우 말고도, 이 저장소 패키지의
모듈이 설치된 환경에서 로드되지 않거나, 건너뛰거나 xfail된 시험이 하나라도 있거나, 결과가
없는 시험 파일(`test_*.py`, `*_test.py`)이 있으면 실패합니다. 설치된 환경은 `tools/check_licenses.py`도
통과해야 합니다. 이 job은 고정 requirements, Gmsh, 고정 RII 데이터베이스, 필수 레퍼런스
교차 검사(`OPENPHYSICS_REQUIRE_CROSSCHECK=1`)를 사용합니다. 로컬에서 돌리려면 Gmsh와
`PHYSMAT_RII_PATH`가 필요합니다. 없으면 그 시험이 건너뛰어지고, 건너뛴 시험이 있으면
실패하기 때문입니다. Linux에서만 확인했습니다. 소스 시험은 `linux-py312-tests`에서 돕니다.

CI에서는 이 job을 `--shard K/16 --without-slow-tests`로 열여섯 부분, `installed-tests (1/16)`~`(16/16)`로 돌립니다.
각 부분은 자기 wheel을 빌드·설치하고(컴파일에 1분이 드는 meshloom의 것은 그 파일과 빌드 도구가 그대로인 동안 Actions 캐시에서 가져옵니다), 복사한 시험 파일 전체에서
`tools/shards/openphysics_shard.py`가 소스 시험과 같은 표로 자기에게 배정한 시험 파일을 pytest에
넘깁니다. 결과 검사는 그 파일마다 결과가 있는지 확인합니다. 부분을 합치면 모든 시험 파일을
한 번씩 돌리며, 각 부분은 자기 파일과 예상 시간을 `shard.json`에 남깁니다. job 하나로 돌리던 때는
2026-11-20에 러너 CPU에 따라 39~71분 걸렸고, 63분 실행을 여덟으로 나누면 부분마다 7.1~10.9분이며
가장 긴 부분은 M3 판 세밀화 연구 하나입니다.
90분 제한(2026-12-10부터, 소스 시험 부분과 같음)은 멈춘 실행을 끊기 위한 것입니다. 로컬처럼 `--shard` 없이 실행하면 모든 시험 파일을
돌립니다.

**라이선스** (`tools/check_licenses.py`). 시험 전에 고정 검증 환경을, 이후 새로 설치한
환경마다 `tools/third_party_licenses.json`의 검토 목록과 대조합니다. 선언된 라이선스와, 제3자 휠이
설치한 공유 라이브러리를 OS마다 파일 하나하나 확인합니다. 정책과 전체 목록은
[제3자 소프트웨어](third-party.md)에 있습니다.

**설치 플랫폼** (`tools/check_platform_install.py`). OS마다 설치된 라이선스, 패키지 바이트, 설치된
모듈 위치, 포함 자산, 공개 API·CLI·저장 간단 시험, 열 저장/I-O 견고성 시험(부분 실패
정리, 동시 저장, 기존 대상 보호), source 대상 보호 fixture 두 개와 export extra를 설치한
영역 VTU/PVD 소비자 시험(`tests/simcase/test_export_regions.py`)을 확인합니다.
복사해 실행하는 wheel 소비자는 `test_thermal_simcase_wheel.py`,
`test_electric_joule_wheel.py`, `test_transient_thermomechanical_wheel.py`,
`test_cavity_wheel.py`(Studio 검사는 `check_distributions.py`에서 돌리므로 제외),
`test_sipi_wheel.py`(스트립라인·마이크로스트립·JSON 문서·DC 평면을
거친 메시에서 Cohn, Hammerstad–Jensen, 정확한 저항과 명시한 허용치로 비교)와
`test_vector_modes_wheel.py`(완전 벡터 슬래브 모드를 `refsol.slab`과, PML 누설 슬래브를
외향 근 분산식과 비교하고, `vector_slab` 예제를 PML 유무로 `simcase` CLI에서 실행)입니다.
나머지 `test_*_wheel.py` 소비자는 배포 검사에서 Linux에서만 돕니다. 2026-11-02에 추가한
소비자 세 개는 Linux에서 확인했으며, macOS와 Windows의 첫 실행은 CI 작업 자체입니다.
설치 수용 검사이며 macOS나 Windows 전체 회귀 시험은 아닙니다.
2026-11-24 main에서 플랫폼마다 28–30분이 걸렸습니다. 60분 제한은 멈춘 실행을 끊기 위한 것이며,
호스트 러너 속도가 실행마다 다르기 때문에 여유를 둡니다.
Studio extra의 고정 버전(`tools/requirements-py312-studio.txt`, 리눅스와 같은 버전)도 설치하고,
러너의 브라우저에서 설치된 작업 공간을 점검합니다(`tools/studio_browser/studio_workspace_browser.mjs`):
설계 두 개, Compare, Save session, 페이지를 연 채 서버 재시작, 시작 화면에서 복구, 설계 두 개를 더 만든
Compare의 모드 짝짓기(500 → 450 nm: 두 모드가 겹침 0.95 이상으로 짝지어지고 선택 목록이 짝지어진 쌍을 나열), 모드 수(Optical
modes와 Study의 Modes to find가 0, 9, 2.5를 거부하며 Run을 막고 1과 8을 받음, 8을 요청한 템플릿이 *Found 3 of 8 modes above
n = 1.45*와 세 행을 보임, 모드 8개인 2000 × 400 nm 코어 두 개가 쌍마다 짝지어지고 템플릿과 비교하면 *no match*, 선택 목록이
모든 쌍을 나열하며 1440 × 900과 390 × 844에 들어맞음, 엔진 값을 가진 버전 9 세션 저장과 열기, 모드 8개 실행 일곱 개(모든 장을 담으면
약 26 MB)가 장을 16.8 MB 안에서 보관하고 File › Export와 File › Save가 묻지 않고 바로 쓰며 그 파일이 장 없는 실행을 값으로
엶), 그다음 Joule 가열
애플리케이션: 기본 띠를 Picard와 Newton으로(반복 횟수, 수지, 온도·전위 범위, 두 방법의 1e-6 K 이내 일치. 영역
메시가 macOS arm64와 다른 플랫폼에서 달라서 메시에 따라 달라지는 값은 이산화 오차 안에서 확인),
수렴하지 않는 Newton 실행의 거부 문장 표시, 상수 재료(`joule.steady2d`, 균일한 띠의 정확한 전력 20 W/m).
잡히지 않은 페이지 예외와 `console.error` 호출이 있으면 검사가 실패합니다(그 밖의 브라우저 로그 항목은 모으지 않습니다).
또 모델 빌더를 키보드만으로 쓰는 ARIA 트리로 확인하고(하나뿐인 탭 정지로 Tab, Up, Down, Home, End, Enter,
Space, Left, Right), 광학과 Joule 가열 트리의 모든 노드를 브라우저 접근성 트리에서 역할과 접근 가능한 이름으로 찾으며,
Compare의 손실 열(24차부터 *Loss (dB/cm)* 아래 *absorption only (closed window)*), 1440 × 900과 1280 × 800에서 코어에 맞춰진 그림과 그 아래의 probe 줄, Compare에서 누른 실행이
Compare에 남고 **Open in Results**를 제안함, 고른 것으로 보이는 실행 카드 하나, 페이지·실행·모드를 골라도 복구 뒤에도
이름이 남는 세션 파일, 보이던 페이지를 여는 복구를 확인합니다. 11차부터는 Results나 Compare에서 고른 트리 노드가 없고
포인터가 올라간 노드도 일반 배경을 유지함, 짧은 *(other inputs)*가 Results와 Compare에서만 제목에 붙음, 묻지 않는
**Use this run's inputs**와 그것을 되돌리는 Undo, 다음 실행의 입력을 밝히고 파장을 고치는 Study 설정(1300 nm는
Optical modes에서처럼 거부), 파일 저장 시각을 밝히는 복구 카드도 확인합니다. 모델과 함께 저장되는 study
설정도 확인합니다: Modes to find 변경, 군굴절률 상자 변경, 모드 수와 상자가 다른 실행의 **Use this run's
inputs**에 대한 Undo와 Redo, 모드 2개에 상자가 꺼져 있으면 **File › Export › Model file…**(`optical-waveguide.json`)이 버전 7을 쓰고(설정 키를
뺀 버전 8 파일과 같은 바이트. 템플릿의 파일은 `tests/simcase/studio_project_study.cjs`가
`tests/simcase/studio_session_fixtures/inputs-v7-optical.json`과 비교) `modeCount` 4나
`groupIndex` true이면 버전 8을 쓰며 각 파일을 다시 열면 그 설정이 되는지, 버전 8 입력의 세션이 버전 9로
저장되는지(안정된 실행 번호부터는 그 앞에서 한도가 실행을 내보내 탭의 실행 번호가 자리와 달라졌으므로 버전 12) 확인합니다. 12차부터는 *Pages*라는 탭 목록인 페이지 탭(Library가 처음, 선택된 탭과 Tab 정지점은
하나, 오른쪽·왼쪽 화살표와 Home, End가 다음·이전·처음·마지막 페이지를 엶. 13차부터는 모든 탭이 제어하고 키마다 고른 탭의
이름을 따르는 `role=tabpanel` 페이지 패널 하나), 1440 × 900과 390 × 844에서 Compare 표의
두 머리글 줄(짧은 이름, 이어서 A | B), 표 위 줄의 실행 이름, 접근 가능한 이름이 전체 짝인 *1 ↔ 1* 행 머리글, 나머지 열이
표 상자 안에서 스크롤되는 동안 고정된 첫 열, 그 안에서 닿는 모든 열과 한 줄인 머리글·행 머리글, 그리고 군굴절률 상자의
쉬운 설명, Physics › Optical modes에도 있어 Study와 양쪽으로, Undo로도 맞춰지는 같은 상자, 켜고 끌 때마다의
Messages 줄, 다음 실행 입력의 *· group index on*, 보이는 실행이 n_g를 계산하지 않았을 때의
*Off · turn on in Study or Optical modes* 안내(15차부터는 Compare처럼 모드 표 위 줄에 있고 n_g 머리글은 *n_g*뿐)도
확인합니다. 13차부터는 Compare 표가 1440 × 900에 들어가는지
확인합니다(사전 등록): 500 → 450 nm 표와 8모드 표 두 개에서, Settings 창이 열린 채로(Compare는 모델 트리를
숨김) 상자의 clientWidth가 표 너비보다 24 px 이상 크고(Linux에서 42–44 px 측정) scrollWidth를 넘지 않으며,
잘리거나 칸 밖으로 나간 머리글·칸 글자가 없고, 모든 칸이 상자 안에 있으며, Polarization 칸은 두 줄이고 n_g
안내는 표 위 줄에 있습니다. 390 × 844에서는 표가 상자 안에서 스크롤되며 *Scroll sideways for all 14 columns ›*
줄과 오른쪽 끝에 닿으면 사라지는 오른쪽 가장자리 그림자가 나옵니다.
슬라이스 P2부터는 별도의 브라우저 컨텍스트에서 광학 열린 경계를 확인합니다(OB 단계): Outer boundary 라디오,
Search near n_eff, PML 점검 상자, *Close this edge* 스위치를 역할과 이름으로 찾고, 그림의 PML 띠, PML 점검을 켠
모든 변 열린 템플릿 실행(찾은 개수 줄, *< 0.01 dB/cm* 칸, 다른 후보 30개, 두 모드 모두 *no leakage resolved*. 25차 A6부터 계산하는 동안 1440 × 900과 390 × 844에서 작업 문구를 Messages만 알리고, 바닥글 상태 줄 셋이 각각 라이브 노드 하나이며, 두 라이브 노드에 같은 문구가 없고, **Stop waiting**을 이름으로 찾음. 25차 A5부터 작업 패널이 *solve 1 of 3 · search 1 of 2*와 뒤의 군굴절률 풀이를 두 크기 모두에서 가로 스크롤 없이 다 보이고 스크린숏 `job-progress-*.png`를 남기며, Messages는 시작, 단계, 무응답, 끝마다 많아야 한 번 쓰이고 시간은 담지 않음), 작업 공간 세션이 버전 10인 프로젝트 파일, 닫힌 실행과의
Compare(짝짓기 꺼짐, 쪽마다의 손실 머리글과 안내, 1440 × 900에서 24 px 여유), Geometry에서 만든 누설 사례(문서가
P1의 기판 위 스트립과 같고 *29.15 dB/cm*와 *1006 dB/cm*, 모드별 점검에서 둘 다 손실 변화 2 % 미만으로 PML에 무관, 25차 A4부터(사전 등록) 모드 1의 안내가 *Mode 1 is the core mode: N % of |E|² in the window (PML excluded) is in Core, which does not touch the window edge.*(N ≥ 51)이고 안내 행마다 저장된 파일이 담은 실행에서 페이지 모듈이 계산한 안내와 같음, 그 프로젝트 파일을 저장·열기·다시 저장하면 V-P1 (a)와 (b)를 따르고 실행이 같게 읽힘, Search near n_eff 1.600에서 클래딩 굴절률 근처 모드)를
확인하며, 1440 × 900과 390 × 844에서 가로 넘침이 없는지 봅니다
([열린 경계](packages/simcase/workspace.md#광학-작업-공간의-열린-경계)).
File 메뉴가 생긴 뒤로는 접근성 트리에서 역할과 이름으로, 그리고 키보드로(Export와 Browser copy 하위
메뉴와 Edit 메뉴를 지나는 Enter, Up, Down, Home, End, Right, Left, 한 단계씩 닫고 초점을 돌려주는
Escape) 메뉴를 확인하고, 보이는 단축키와 `aria-keyshortcuts`, 1440 × 900과 390 × 844에서 페이지 안에
들어가는 열린 메뉴, 두 크기에서 복구 제안이 있든 없든 Library 맨 위 한 곳의 **Open session file…**도
확인합니다. 헤드리스 실행에서는 브라우저의 실제 저장 대화상자에 답할 수 없으므로 스크립트는 문서 시작 시
`window.showSaveFilePicker`를 지우고, Save는 Studio의 이름 대화상자를 거칩니다(Download는 제안 이름을
유지하므로 파일 이름과 바이트를 전처럼 확인). 이어서 Chromium처럼 닫을 때만 파일이 바뀌는 대역(stub)을 그
경계에 넣어 Save As(대화상자 옵션: 제안 이름, JSON 형식 하나, `id` `openphysics-project`, 파일을 고르기
전에는 `startIn` 없음, 그다음엔 현재 파일), 같은 상태의 다운로드와 같은 바이트, 대화상자를 다시 부르지 않고 같은
파일에 쓰는 Save, 아무것도 쓰지 않는 취소, 중단되어 이전 내용이 온전한 실패한 쓰기, `NotAllowedError`를
던지는 대화상자에서 이름 대화상자로 넘어가는 것을 확인합니다. 헤드리스 브라우저는 `navigator.webdriver`를 알리며, 이때 Studio는 저장 대화상자를 부르지 않습니다
(부르면 예외를 던질 대역이 불리지 않고 Save As가 입력한 이름으로 내려받음). 대화상자 점검은 그 경계에서
`navigator.webdriver`를 false로 둡니다. 이름 대화상자에 입력한 이름은 정리됩니다
(`my run/<x>?`은 `my runx.json`으로 내려받음). 13차부터는 다운로드 경로에서 모델의 현재 파일 이름도
확인합니다: Save As *design-a-ng*, Width 편집 뒤 Save와 Ctrl+S가 이름 대화상자 없이 `design-a-ng.json`으로
다시 내려받음(바이트에 새 폭, Messages에 “ (1)” 안내와 함께 *Downloaded design-a-ng.json again*. 25차 A2부터(사전 등록)
각각 먼저 *Download design-a-ng.json again? This browser cannot replace the earlier file and may name the new one design-a-ng
(1).json.*와 **Download again**, **Save As…**, **Cancel**을 묻고, Cancel은 아무것도 내려받지 않고 *Save cancelled; nothing was
written.*을 보이며, Download again은 파일 하나를 내려받고, Save As…는 `design-a-ng.json`을 채운 Save As 이름 대화상자를 엶), 파일
이름을 밝히는 헤더(14차부터 *design-a-ng.json · downloaded …*와 *· changed since downloaded*, 그리고 picker
경로에는 없는 title 텍스트 *Your browser may have added “ (1)” to the file name.*, Save As 대화상자의 줄
*Later saves download again under this name; your browser may add “ (1)”.*), 그 이름으로 채워진
Save As, 그 파일을 **File › Open…**으로 열면 이름이 그 파일이 됨(*Opened design-a-ng.json*, 이어서
*· changed since opened*, Save가 이름을 유지), **Reset design**이 이름을 버려 Save가 모델 기반 이름으로
묻는 것, 그리고 **File › Open…**으로 연 64 KiB 넘는 모델 파일이 *Model file exceeds 64 KiB*로 거부되는
것입니다. 다른 흐름에서도 연 파일 뒤의 저장은 그 이름을 유지합니다. 데스크톱 Chrome의 실제 저장 대화상자는 어떤 점검도
조작하지 않습니다.
14차부터는 도크 제목과 상태 표시줄이 두 기하를 모두 밝히는지(*Run 1 · design A 600 × 300 nm · current inputs
700 × 300 nm*), **Use this run's inputs**의 변경 목록이 실행 패널의 버튼 자리에 남는지(Messages와 같은 문구,
페이지를 바꿔도 남고 다음 입력 편집에서 사라짐), 현재 입력의 실행이 없을 때 저장 알림이 *Current inputs
(650 × 400 nm) have no run yet.*이라고 하는지(실행이 있으면 말하지 않음)도 확인합니다. 500, 450 nm 실행에서
실행 배너도 확인합니다(사전 등록): 1440 × 900과 390 × 844에서 트리, 설정 창, 작업 영역의 상자가 배너 전,
배너가 보이는 동안(실행 중과 *Optical run complete…*), 편집으로 배너가 사라진 뒤 모두 정확히 같고, 배너가
보이는 동안 모든 탭, 리본 버튼, File 메뉴 버튼, 트리의 첫 항목이 그 중심점의 요소이며, 배너 밖의 보이는
컨트롤이 배너와 겹치지 않고 배너의 버튼은 누를 수 있습니다. Compare에서 실행 목록의 *Compare A*, *Compare B*는
레이블 뒤의 테두리 있는 배지이고, 버튼의 접근 가능한 이름은 여전히 *· Compare A*, *· Compare B*로 끝납니다.
15차부터(사전 등록) 배너는 보기 제목 줄의 일부입니다: 두 크기에서 실행 중과 완료 때 배너를 화면 안으로 스크롤한
상태로, 배너가 어떤 패널 제목(보기 제목과 설명, 창 제목, 보기와 설정의 제목과 표 캡션)과도 겹치지 않고, 각 제목이
그 중심점의 요소이며, 보기 제목이 보이고, 제목 줄, 보기 제목, 보기의 상자가 배너가 있을 때와 없을 때 같은지
확인합니다. 입력이 없으면 완료 배너는 나타난 뒤 5.9–6.6초에 사라지고(1440 × 900, 페이지 안에서 측정), 실제 마우스
누름이 있으면 300 ms 안에 사라집니다(390 × 844).
15차부터 hybrid Polarization 문구(*hybrid · x % TE / y % TM*)도 확인합니다.
15차부터 재료 분산에 대한 군굴절률 설명과 Optical modes의 *Material data*도 확인합니다.
15차부터 단계 막대의 파장이 접근성 트리에서 *Wavelength 1550 nm, edit*라는 이름의 버튼인지도 확인하고, 다중물리
검사는 트리 경고 배지가 *Modes 1: Temperature input has no source: …*라는 이름의 이미지인지, 세션 검사는 Library
카드마다의 *Open model*(16차부터, 이전에는 *Open (runs stay in this tab)*), *Runs stay in this tab when you switch models; this browser can bring completed runs back after you close it.*로
끝나는 카드 설명(28차 G4; 그 전에는 *Runs stay in this tab until you close it.*)과 1440 × 900, 390 × 844에서 온전한 카드, (26~30차 이후 Library 복구 변경부터) *Start new (no runs)*가 있던 자리의 카드 줄 *Kept in this browser · N runs · Restore at the top of the page*를 읽습니다.
16차부터 Save As 안내 *This browser cannot write to the file, so later saves download again under this name and may add
“ (1)”.*(15차는 *Chrome and Edge save to the same file.*을 확인했으며 이제 사용 안내에만 있음), 파일 이름에서 온 프로젝트
이름이 Save As를 따라가는지(*chosen*, 그다음 *design-a-ng*), 누설 사례의 기판을 T16 순서(Left x −1500, Bottom y −1200,
Width 3000, Height 700)로 한 글자씩 입력하면 (−1500, −1200)에 놓인 3000 × 700 nm 사각형이 되고 *Width set to 3000 nm.
Left x kept at −1500 nm: centred, the shape would leave the window.*가 나오는지도 확인합니다.
17차부터(사전 등록) 자체 브라우저 컨텍스트의 단계로 끝납니다: 작업 공간 안내와 닫힌 Study 패널이 바깥 경계는 *Physics ›
Optical modes*에서 고른다고 말하는지, 선택을 켜면 Run study 옆에 군굴절률이 나오고(*Closed window · group index on (3 solves) · …*, 18차의 말) 끄면 빠지는지,
템플릿 실행 일곱 개(코어 메시 30~42 nm)가 Run 7부터 Run 2로 나열되고 *Run 1 (500 × 220 nm · 2 modes) was dropped: up to
20 runs are kept; pin a run to keep it.*가 나오며 상태 표시줄이 Run 7인지, Run 5와 Run 6에 이름을 붙여 비교한 뒤 여덟 번째
실행이 Run 2를 내보내고 *Run 8 is newer than this pair · Compare Run 8 with B*가 나오는지, Compare 선택 목록이 접근성
트리에서 *Run A*, *Run B*이고 전체 이름을 제목으로 가지며 1440 × 900과 390 × 844에서 실행 번호와 이름이 보이는 너비에
들어가는지(31차 K3부터 두 크기 모두 보이는 이름표가 한 줄의 *Run A*, *Run B*로 화면 안에 있는지), 닫힌 창에서 T18 기판((−1500, −1200)의 3000 × 700 nm)으로 모드 1과 2 아래에 안내 행(*Mode 1 is mostly in
Substrate (… % of |E|²), which touches the window edge; …*, 50 % 초과)이 나오는지, 파장 편집 뒤 상태 표시줄이 *Run 9 ·
Core 500 × 220 + Substrate 3000 × 700 nm …*인지, 템플릿 코어와 기판 실행을 Compare에서 비교하면 B의 안내, 짝이 없는 행마다
*best x (< 0.8, not matched)*, 1440 × 900에서 O2의 24 px가 나오는지 봅니다.
18차부터(사전 등록) 자체 브라우저 컨텍스트의 단계가 하나 더 Run study 옆 상자를 확인합니다: 실행 전 *Closed window · 2 modes*(28차 G2 문구; 20차부터 *Closed window*; 19차에는 *no timed run in this tab yet*, 그 전에는 *no earlier
run*), *… · group index on (3 solves)*와 *Open boundary · 2 modes · 2 searches · group index on (3 solves)*, 그때
Messages에 자기 색으로 나오는 경고 *Group index is on: open-boundary runs with it take about three times as long.*, 실행 뒤
*last such run m:ss*; 모든 문구와 내보냄 줄에서 1440 × 900과 390 × 844의 Compute 그룹 높이, Run study 상자, 상자 크기가
0.5 px 안에서 같은지; Search near n_eff 도움말이 *(n_core + 1.444)/2.*로 끝나는지; 편집으로 Run 1의 입력에 돌아오면
**Show Run 1**과 함께 *No need to run: Run 1 already has these results. …*가 나오고(Run study는 그대로 켜짐) 실행 목록이
*Run 1 · closed · 500 × 220 nm …*인지; Run 2 뒤 Run 1을 보면 상태 표시줄이 *… · current inputs from Run 2*인지; 실행 여섯 개에서
*If you run: drops Run 1 (500 × 220 nm · 2 modes) · pin it to keep it*(20차 문구)와 **Pin Run 1**이 나오고 누르면 고정되며 줄이 Run 2로
옮겨 가는지(22차부터 Messages는 *Run 1 pinned. If you run: drops Run 2 (500 × 220 nm · 2 modes) · pin it to keep it*); 기판 실행의 안내 아래 **Use Open boundary**와 **Set search near 2.46 · 4 modes**(22차; C2에서는 *Search near 2.46 · 4 modes*, C0에서는 *Set Modes to find to 4*, 그 전에는 *Find 4 modes*)가 각각 입력을 정하고 아무것도 실행하지 않는지;
Compare의 선택 목록과 제목이 *closed*를 담고 O2의 24 px가 나오는지; 두 크기 모두 가로 넘침이 없는지 봅니다.
19차부터(사전 등록) 자체 브라우저 컨텍스트의 단계가 하나 더 확인합니다: 형상 속성의 *Name*과 *Material* 칸이 그 낱말 하나뿐인
레이블을 하나씩 가지는지(감싸지 않고 `for`로); 실행 여섯 개 뒤(21차부터, 사전 등록; 19차와 20차는 이것이 대신한 내보내기 질문을
확인함) 입력이 Run 6과 같은 동안 내보내기 줄이 숨고(Messages *No need to run: Run 6 already has these results.*) 입력이 다르면
*If you run: drops Run 1 (500 × 220 nm · 2 modes) · pin it to keep it*로 돌아오는지; Run study가 대화 상자 없이 바로 시작하고,
작업 상태 응답을 페이지 안에서 풀어 줄 때까지 붙잡은 채 *When this run finishes, Run 1 (500 × 220 nm · 2 modes) is dropped*와
**Pin Run 1**을 보이며 1440 × 900과 390 × 844에서 가로 넘침이 없는지; 실행 중 Pin이 줄을 Run 2로 옮기는지; 결과 Run 7이 Run 2를
내보내고 Messages가 *… Run 2 (500 × 220 nm · 2 modes) was dropped*와 **Keep Run 2, drop Run 3 (500 × 220 nm · 2 modes)
instead**를 보이며, 그 버튼이 Run 2를 되돌리고 Run 3를 내보내는지(*Run 2 (…) is back; Run 3 (…) was dropped instead.*, 버튼은
더 없음, 실행 보관부터 *Runs · 20 of 20 · 15 pinned*); 이전 결과의 교환 버튼을 다음 실행 뒤에 눌러도 아무것도 바뀌지 않는지; 실행 하나의 두 번째 세션 뒤 Library 상자가 *Restore newest from this browser:
Optical waveguide · 1 run · Run 1*로 시작하고 그 아래 *Kept in this browser … · not saved to a file*(카드 줄이 세는 기록)이며,
오래된 세션은 닫힌 *Earlier copies in this browser (N)* 아래에 *Older copy · kept in this browser … · not saved to a file*로 접혀
있는지(29차 L2에서는 *… · older · kept …*, 그 전에는 *saved*);
그 오래된 세션을 복원하면 상자가 숨고, 더 새 세션은 곧바로 마지막 세션으로, 이 탭의 기록이 쓰인 뒤에는 Workspace tools의
이전 세션으로 제안되며, 복원한 세션은 다시 나오지 않는지. Library의 첫 화면 검사는 이제 카드 위 상자의 가장 새 제안을 보며,
21차부터 실행 여섯 개를 넘기는 단계는 더는 대화 상자에 답하지 않습니다. 20차부터(사전 등록) 자체 브라우저 컨텍스트의 단계가 하나 더 실행 전 *Closed window*, 어느 경계에서든 범위 안내의 *3 × 2.4 µm window, closed (PEC
edges) or with an open boundary (PML 1 µm outside the open edges, PEC on the closed ones)*를 확인하고, 실행 둘(Modes to find
2와 3), 새로고침, 복원 뒤 Modes to find를 2로, 그다음 3으로 바꾸면 **Show Run 2**와 함께 *Modes to find set to 3. No need to
run: Run 2 already has these results. Run study adds a copy with the same values.*, 상태 표시줄 *Run 2 · recovered from this
browser, not recomputed · has the results of the current inputs*가 나오고, 어떤 실행에도 없는 4는 *… Run explicitly to
compute new results.*를 그대로 두는지; 1440 × 900과 390 × 844에서 가로 넘침이 없는지 봅니다.
C2부터(사전 등록) 브라우저 컨텍스트 하나를 더 쓰는 단계(CW)가 닫힌 창의 Search near n_eff를 봅니다: 22차부터 라디오 *Highest
n_eff above 1.45*(선택됨)와 *Nearest to n_eff*, 쓸 수 있는 필드 *n_eff to search near*를 역할과 이름으로(그 전에는 상자 *Search
near n_eff*와 쓸 수 없는 필드), 도움말, Nearest를 고른 뒤의 *Closed window · near n_eff 2.46*; 모드 4개의 템플릿이
*Found 3 of 4 modes near n_eff 2.46, above n = 1.45.*와 행 셋, *1 mode at or below n = 1.45 was left out.*, 표시 *closed near
2.46*을 보이고, 작업 공간 세션이 버전 11(`optical-shapes-v10`, `search_target` 2.46, 모드 4개 중 3개)인 프로젝트로 저장되는지;
기판 위 스트립의 가장자리 안내에 **Use Open boundary**와 **Set search near 2.46 · 4 modes**가 있고 바로 가기가 두 입력을 정하며
아무것도 실행하지 않는지(*… Press Run study to compute.*); 모드 4개에서는 3번째, 2개에서는 2번째 모드의 코어 모드 안내(*Mode 2 is the core mode: 64 % of |E|² is
in Core, which does not touch the window edge.*); 바꾼 목표(2.47)는 실행을 제안하지 않고 같은 목표는 *No need to run: Run 4
already has these results.*와 **Show Run 4**를 보이는지; Run 4에서 **Use this run's inputs**가 2.460으로 Nearest to n_eff를
고르는지(*Modes to return highest n_eff → nearest to 2.46*, 22차부터 *Modes to return is set and is not part of Undo.*로
끝남); 1440 × 900과 390 × 844에서 가로 넘침이 없는지 봅니다.
22차부터(사전 등록 P1–P6) 브라우저 컨텍스트 하나를 더 쓰는 단계(R22)가 확인합니다: Modes to return의 라디오 둘과 필드를
역할과 이름으로, 필드가 쓸 수 있는지, 필드를 떠나기 전 2.5를 입력하면 *Nearest to n_eff*가 선택되는지(*Modes to return:
nearest to n_eff 2.500 in the closed window. …*, 계획 *Closed window · near n_eff 2.5*); 코어만 있는 템플릿과 창을 가로지르는
실리카 슬랩에는 슬랩 경고가 없는지; T18 형상(3000 × 700 nm 실리콘 Substrate 위 Core 500 × 220 nm)에서 실행 전 계획 줄의 행과
Optical modes에 *Substrate touches the window edge and its index is as high as Core's: in a closed window its slab modes
come first.*가 각각 **Set search near 2.46 · 4 modes**, **Use Open boundary**와 함께 나오고, Nearest to n_eff나 Open
boundary로 사라졌다가 Highest나 Closed window로 돌아오는지; 경고의 바로 가기가 Nearest 2.46과 Modes to find 4를 *… Press Run
study to compute.*와 함께 정하고 실행을 시작하지 않는지; T18 닫힌(Highest) 실행과 T18 열린 실행의 Compare가 *No matched
modes*와 *… A · Run 1: its modes are mostly in Substrate, which touches the window edge; the core mode was not found. Open
Run 1 in Results.*로 읽히고 링크가 Run 1을 Results에 보이는지; 짝지어지는 템플릿 실행 둘에는 그 줄이 없는지; 실행 여섯 개에서
내보내기 줄의 **Pin Run 1**부터 **Pin Run 5**가 각각 *Run N pinned. If you run: drops Run N+1 (…) · pin it to keep it*로
읽히고 마지막 고정되지 않은 실행에는 Pin이 없는지; 다음 결과가 Run 6을 내보내며 *… Run 6 (500 × 220 nm · 2 modes) was
dropped; every other earlier run is pinned, so no other run can be dropped instead*를 보이고 교환 버튼이 없는지;
1440 × 900과 390 × 844에서 가로 넘침이 없는지. 23차부터 R22 단계는 슬랩 경고의 짧은 행(*Substrate touches the window edge:
in a closed window its slab modes come first.*, Optical modes에는 전체 문장)과 실행 목록의 부분을 쓰는 내보내기 문구(*Run 6
(closed · 500 × 220 nm) was dropped; …*)를 기대합니다.
23차부터(사전 등록 P1–P4와 P6; P5는 프로젝트 스크립트의 K5 단계) 브라우저 컨텍스트 하나를 더 쓰는 단계(R23)가 T18 형상에서
확인합니다: 계획 줄의 행이 짧은 문장 전체를 두 버튼과 함께 Run study 옆 상자 안과 화면 안에 보이고, 말줄임표·줄 제한·잘림이
없는지, 1440 × 900과 390 × 844에서, 그리고 Optical modes에는 전체 문장이 있는지(P1); 실행 전 군굴절률을 켜면 *Closed window ·
group index on (3 solves)*와 **Turn off group index**, 군굴절률 없는 모드 4개 닫힌 실행 뒤에는 *… · about N s*(그 시간의 3배),
버튼이 선택을 끄는지(*Closed window · last such run m:ss*, 확인란 해제, *Group index off: …*), n_g 닫힌 실행 뒤에는 그 실행의
시간인지(P3); 모드 4개 또는 2개 실행 다섯(모든 장을 텍스트로 담으면 약 19 MB)이 압축 필드부터 내보내는 필드도, Messages 문장도
없이(round 27, D1. 실행 보관에서는 *… Run 1 (…) keeps its values; its fields were not
kept (16.8 MB limit).*) Messages가 넘침 없이 줄바꿈되고, 크기 줄은 없으며, 헤더가 뒤에 아무것도 없는 *… · kept for
recovery in this browser*이고, IndexedDB 기록(버전 14)이 16.8 MB 안에서 실행 목록이 보이는 대로 모든 실행의 장을 담는지, 값만 있는 실행 열네 개와 여섯 번째 실제 실행(Run 20) 뒤에도 기록이 예산
안에서 Run 20의 장을 담고 탭과 같은지(P2); 실행 20개에서 내보내기 줄, **Pin Run 1**–**Pin Run
3**, 내보낸 문구, 교환 버튼이 n_g 닫힌 실행(*Run 2 (closed · 4 modes · n_g · Core 500 × 220 + Substrate 3000 × 700 nm)*), 열린
실행(*Run 3 (open (PML 1 µm) · …)*), closed-near 실행(*Run 4 (closed near 2.46 · 4 modes · …)*)을 각각 재료 앞까지의 실행 목록
라벨과 같게 부르는지(P4); 열린 실행과 n_g 실행 아래 줄이 경계, 탐색, Modes to find, n_g를 밝히고 나머지는 *unchanged:*에 두는지(P6);
1440 × 900과 390 × 844에서 가로 넘침이 없는지.
24차부터(사전 등록 P3와 P4; P1은 프로젝트 스크립트의 R24 단계, P2는 R23 단계의 메시지, P5는 위의 손실 머리글) 브라우저
컨텍스트 하나를 더 쓰는 단계(R24)가 광학 템플릿으로 확인합니다: Run 1과 Run 2에 이름을 붙이고 더 새 실행 둘이 생기면 *Run 4 is
newer than this pair · Compare the two newest: Run 3 and Run 4*가 나오고 그 버튼이 Run 3과 Run 4를 보이는지, 그다음 직접 고른
Run 1과 Run 2가 다섯 번째 실행 뒤에도 *Run 5 is newer than this pair · Compare Run 5 with B*와 함께 남는지(P3); 군굴절률을 켠
열린 실행 앞의 계획 줄이, 열린 실행이 세션 파일(P2의 `optical-v10-open-f8ece10.json`)에서 연 것뿐이면 어림값 없이(*Open
boundary · … · group index on (3 solves)*), 탭에서 열린 실행 뒤에는 *… · about N s*(또는 *min*), `optical-v10-open-full-083e151.json`
에서 더 새 열린 실행을 더한 뒤에도 같은 말(시간이 없어 건너뜀; 그 파일의 이름 없는 프로젝트는 바뀐 뒤 *Untitled project ·
changed since optical-v10-open-f8ece10.json, not saved · …*, P1), 새로고침, **Restore newest from this browser**, 군굴절률 켜기 뒤에도
같은 *about* 말로 읽히는지(P4: 광학 세션 버전 16부터 복구 기록이 잰 열린 실행의 시간을 담음; 전에는 어림값이 없었음). 이어서 T18-G1(설계
*Session versions 16 and 17*, S1)은 Run 5가 군굴절률 없는 열린 실행이고 시간 d5를 담은 `optical-v16-times.json`을 열어, File › Open
뒤와 Restore 뒤 모두 *Open boundary · 2 modes · 2 searches · group index on (3 solves) · about N min*(N은 `aboutText(3·d5)`,
fixture의 61.6 s에서는 *about 3 min*)으로, 선택을 끄면 *… · last such run 1:02*로 읽히는지 확인합니다. 1440 × 900과 390 × 844에서 가로 넘침이 없는지도 확인합니다.
31차(K2)부터 브라우저 컨텍스트 하나를 더 쓰는 단계(R31 K2)가 광학 템플릿으로 확인합니다: Run 1은 군굴절률을 켠 닫힌 실행(앞선
실행이 없어 묻지 않음); 그다음 Open boundary에서 *Group index is still on*을 묻는지(그 이름의 모달 대화상자 하나, 문구로 설명됨,
초점은 **Run with group index**, 슬래브 질문은 닫힘, 시간이 있는 열린 실행이 없으면 *… about three times as long (3 solves).*,
1440 × 900과 390 × 844에서 넘침 없음); Escape와 Cancel이 실행 목록, 확인란, 계획 줄, 다음 실행 줄을 그대로 두고 아무것도 보내지
않는지; **Turn off group index and run**이 Run 2(열린 경계, n_g 없음, 확인란 꺼짐)를 주는지; 확인란을 다시 켠 닫힌 Run 3은 묻지
않는지; 다시 열린 경계에서 계획 줄의 *about N*으로 묻는지와 Cancel; 확인란을 끄고 Run study를 누르면 묻지 않고 Run 4가 되는지.
Run 2와 Run 4는 `/api/run`에 같은 문서를 보내고 job, 번호, 완료 시각, digest, 잰 시간(`duration`, `timings`) 말고는
같은 기록을 담습니다. 군굴절률이 이어진 채 열린 경계로
실행하는 앞선 단계들은 **Run with group index**로 답해 전과 같이 실행하고, 보고서는 슬래브 질문처럼 그런 질문을 모두
(`groupCarryQuestions`) 남깁니다. 프로젝트와 세션 스크립트도 같습니다.
광학 트리의 Results 그룹(사전 등록)은 실행 둘에서 역할과 이름으로(*Results · run 1*은 수준 1, 고른 *Runs · 2 of 6*과
실행 보관(설계 *Keeping more runs*)부터 광학 모델은 실행 20개를 보관하므로, 실행 여섯 개 한도에 닿던 모든 단계(U2, X3, R21,
R22 P4, R23 P4, 프로젝트 스크립트의 K4)는 한도에 닿는 실행 바로 앞에서 Add runs from file로
`tests/simcase/studio_session_fixtures/optical-values-only-14.json`을 더합니다: 어느 단계도 계산하지 않는 설계의, 장 없는 고정
실행 열네 개(`values_only_sessions.mjs`가 씀)입니다. 그보다 오래된 실행은 모두 그 단계 자신의 것이므로 20개 한도의 내보내기,
Pin, 교환은 전과 같은 실제 실행을 고릅니다. 단계의 이후 실행 번호는 위 번호보다 14 크고(Run 7은 Run 21), 문구는 *up to 20
runs*입니다. 자체 브라우저 컨텍스트의 단계 하나(RT, 실행 보관, 사전 등록 K10)는 템플릿 실행 여덟 개와 T18 실행 네 개(닫힌 모드 2개와
4개, closed near 2.46, n_g가 있는 열린 실행)를 실행합니다: 결과마다 IndexedDB 기록이 16 MiB 안이고 File › Export의 텍스트와
바이트 그대로 같으며(질문 없음), 그 장이 목록에서 *values only*로 표시되지 않은 실행과 정확히 같은지; 장 없는 실행이 Results
블록을 보이고, 장 내보내기가 *Recompute Run N's fields first*로 기다리며, Compare가 그 모드를 번호 순으로 나열하고, 각각
1440 × 900과 390 × 844에서 잘리지 않고 줄바꿈되는지 봅니다. 압축 필드(설계 *Compact field encoding*)부터는 장 열두 개가 모두
들어갑니다: 장을 모두 텍스트로 담을 수 없게 되는 결과에서 변환 문장이 한 번 나오고, 그 뒤 파일은 버전 14이며, *values only*인
실행은 없고, Results에 *Field at single precision (float32). The values above are the engine's.*(두 크기에서 잘리지 않음)가,
실행 목록 안내에 덧붙는 문장이 보입니다. 같은 단계가 F7과 F12를 잽니다: 닫힌 T18 실행 셋의 장 보기(1440 × 900에서 모든 성분,
모드 1과 마지막 모드; 390 × 844에서 모드 1의 크기), 단면, Export field PNG가 변환 전후에 채널마다 최대 한 단계, 픽셀의 0.1 %
이하에서만 다르고; 페이지 안에서 T19 크기 장의 인코딩·디코딩과 탭 자신의 세션(변환 전 기록을 다시 읽음)의 변환 시간을 재며,
변환은 500 ms 안입니다. M4-e(1550 nm 템플릿의 넓은 모드 8개 실행)는 탭에서 장을 내보내는 경우의 브라우저 검사입니다: 변환
뒤 장이 하나 빠질 때까지 넓은 실행을 더하고(넓은 실행 아홉 개), 내보냄 문구, *values only* 표시, 장 없는 실행이 Results 블록을
보이는(1440 × 900과 390 × 844에서 잘리지 않고 줄바꿈, 장 내보내기는 *Recompute Run N's fields first*로 기다림; 25차 A1부터 그
블록과 실행 목록 안내는 *… When a result or a recompute arrives, Studio keeps the selected run's fields first, then pinned runs',
then the newest. Selecting a run does not bring its fields back; Recompute does.*이고 안내 뒤에 압축 문장이 붙음) 버전 14 파일,
연 뒤의 4.1 줄과 번호순 Compare를 확인한 뒤, RT에서 옮겨 온 **Recompute Run N's fields**가 작업 패널에 *Recomputing Run N's
fields*를 보이고, 일치하며, 장을 같은 실행에 단정밀도로 붙이고(실행이 늘지 않음), 장 보기가 다시 그려지는지 봅니다.
K1(T18 혼합 실행 20개의 크기)과 K5(다시 계산한 장이 원래와 같음) 측정은 서버 자신의 작업으로 T18과 T16 문서를 푸는
`tools/studio_run_retention.mjs`(`engine`, 그다음 `k1`과 `k5`)입니다.
광학 트리의 Results 그룹(사전 등록)은 실행 둘에서 역할과 이름으로(*Results · run 1*은 수준 1, 고른 *Runs · 2 of 20*과
*Compare*는 수준 2, 탭 정지는 Runs), 키보드로(Up으로 그룹, End로 Compare, Enter로 Compare 열기, Runs에서 Enter로
보이는 실행의 Results 열기) 확인하며, 11차의 표시 검사는 이제 Results에서 Runs만, Compare에서 Compare만 고른 것으로 봅니다.
이어서 두 번째 스크립트(`tools/studio_browser/studio_multiphysics_browser.mjs`)가 다중물리 모델을
조작합니다. Heated silicon waveguide 템플릿, 포트 선택기로 결합을 지웠다 다시 추가하기, 재료 문제와
한 번에 고치기, 결합된 n_eff가 같은 문서의 엔진 실행과 정확히 같아야 하는 Run, 결합 검사, 실행과 함께 푼 히터 없는
열과 엔진 두 실행의 차이와 같은 Δn_eff, 편집으로 out of date가 되고 내용이 같으면 다시 현재가 되는
실행(두 번째 실행에서도 열이 유효), 결합만 지웠을 때 광 단계만 out of date가 됨, 템플릿의 두 모드(TE-like, 이어서 TM 비율을
밝히는 TM-like 칸), 지운 결합의 경고와 Undo, 1440 × 900과 390 px 폭에서 가로 넘침이 없음, 키보드만으로 쓰고 역할과 이름으로 찾는
다중물리 모델 트리, Results에서 트리가 결과 페이지를 표시함을 확인합니다. 11차부터는 새 템플릿의 *New model · not
saved*, 온도 입력을 위해 추가하는 결합의 From 목록에 온도만 있음, *No need to run: Run 1 already has these
results*도 확인합니다.
세 번째 스크립트(`tools/studio_browser/studio_multiphysics_session_browser.mjs`)는 다중물리 세션 파일(버전 8)을
확인합니다. 모든 모델의 Save session과 Open session 하나씩, 템플릿·0.12 µm 메시·실행 두 개 세션을 저장하고 열고 다시
저장(두 번째 파일은 바이트 단위로 같고, 저장된 모든 배열은 따로 받은 서버 응답과 Float64 비트까지 같음), 0.08 µm 메시
실행 여섯 개로 실행 보관의 16.8 MB 예산(H1부터, 사전 등록 HK10, 기댓값은 결과 뒤에 다시 등록: 실행당 맵이 약 3.7 MB라
넷이 들어감. 다섯 번째 결과가 Run 1의, 여섯 번째가 Run 2의 맵을 놓고 각각 **Recompute Run N's maps**와 함께 그렇게 말하며,
개수는 측정한 맵 바이트로도 계산함. 파일은 질문 없이 쓰이고, Recompute Run 1's maps가 맵을 되돌리며 Run 3의 맵을 놓음.
H1 전에는 16 MiB 한도의 질문과 거부. 압축 맵부터(설계 *Session versions 16 and 17*, 설계에 따른 재등록, HQ 결정
2026-11-26-openphysics-studio-hk10-compact): 맵을 모두 텍스트로 담을 수 없게 되는 결과에서 맵이 압축되어 실행당 약 1.3 MB가
되므로, 단계는 첫 맵을 놓을 때까지와 결과 하나를 더 실행하고, 변환하는 결과, 첫 맵을 놓는 결과와 그다음 결과가 놓는 실행,
재계산이 놓는 실행은 도착 때의 순서 규칙으로 계산하며(크기가 플랫폼마다 달라 스크립트에 실행 이름을 적지 않음, 코디네이터
결정 2026-11-26), Messages는 그 실행을 정확히 **Recompute Run N's maps** 하나씩과 함께 말함. 이 값들은 스크립트 자신의
`f32-offset-base64-v1` 인코더로 쓴 파일의 기록에서 계산하며, 모든 압축 배열을 Node와 Python에서
HQ1로 비교함. 같은 순서열에서 HQ: 변환 때 Messages 문장 없음, 두 안내, 변환 전후 Run 1의 열·코어 온도·굴절률 맵을
삼각형마다 중심 픽셀에서 읽어 삼각형의 0.1 %(코어 온도 5 %) 이하에서 색 한 단계 이내, 고른 실행의 캔버스가 Save, Open,
다시 Save, Restore 뒤에도 비트 단위로 같음), 실행 20개와 21번째 실행의 내보내기(H1 전에는 여섯 개와 일곱 번째), 손상되거나 더 새로운 파일의 거부, 다시 읽기 뒤 브라우저 복구, 이전 세션 세 개,
두 탭의 충돌, 그리고 다시 켜기입니다: 광학 실행 두 개, 그 위로 가열 세션 파일 열기, 새로고침, 같은 파일 다시 열기. 그 뒤
제목은 탭을 눌러도 *Opened …*를 유지하고, 복구 목록은 세션마다 한 번씩만 보여 주며, 상자가 광학
실행을 제안하고(Optical waveguide 카드는 보관 중이라고만 밝힘) 그 실행은 같은 n_eff로 돌아옵니다. 또 도크와 하단의 이름 붙은 실행(*Run 1 · Heater 2e14 · …*)과,
가열 세션의 저장 메시지가 그 파일에 없는 광학 실행을 밝히는지 확인합니다. 11차부터는 새로고침 뒤 가열 모델의
가장 새 기록이 복원되고(30차까지는 그 카드로, 이제는 상자의 가장 새 제안으로, 그 줄은 *Kept in this browser … · same as …json, saved …*),
복원된 제목이 *same as file …*인지, Workspace tools가 *Restore earlier session from this browser*라고 하는지 확인합니다. 13차부터는 Save As 이름
뒤의 Save가 이름 대화상자 없이(25차부터 **Download again** 뒤에) 그 이름으로 다시 내려받는지(*Downloaded heated-design.json again*, 바닥글
“ (1)” title 텍스트와 함께 *heated-design.json · downloaded …*), 연 모델 파일이나 세션 파일 뒤의 Save가 그 파일 이름을
유지하는지도 확인합니다. 14차부터 두 스크립트는 제목이 *same as file X*인 복원이 X를 현재 파일로 삼는지(Save As가
X를 제안함) 확인하고, workspace 스크립트는 입력 편집 뒤와 실행 이름을 바꾼 뒤 *X · changed since restored*를 확인하며, session 스크립트는 파일에서 연 실행이 *Loaded from file, not
recomputed. Results match the file's checksum.*으로 표시되고 출처 주의 문구가 그 문장의 title 텍스트인지 확인합니다.
네 번째 스크립트(`tools/studio_browser/studio_project_browser.mjs`)는 [프로젝트
파일](packages/simcase/workspace.md#프로젝트-파일)을 확인합니다. 1440 × 900과 390 × 844에서, 역할과 접근 가능한
이름으로, 어느 단계에서도 가로 넘침 없이: 광학 실행 두 번(하나는 Modes to find 4)과 히터 없는 결과가 있는 가열
실행, 프로젝트 이름 *Heater study*와 제안 이름 `heater-study.json`으로 Save As, 기억한 이름으로 다시 Save(25차 A2부터 질문 *Download heater-study.json again? …*, Cancel은 아무것도 내려받지 않고, 그다음 **Download again**), 그다음 서버 재시작과 새 브라우저 프로필, File ›
Open, 두 모델이 실행 없이 같은 값 문자열을 다시 읽음. 저장, 열기, 다시 저장(저장 시각과 광학 실행의 출처 말고는
같고, 그다음은 저장 시각 말고는 바이트까지 같음), 손상되거나 더 새로운 파일을 탭 그대로 거부, 경계에서 바꾼
`window.showSaveFilePicker`로 Save As, Save, 취소, 실패한 쓰기. `--old-python <python>`을 주면 이전 Studio에서
파일을 여는 것도 봅니다(손으로만, CI는 주지 않음). 16차부터(사전 등록) 이어서 새 프로필에서 1440 × 900으로 그 파일을
엽니다: Library › Heated silicon waveguide는 그 Results로, Library › Optical waveguide는 마지막으로 본 실행의 Results로
돌아가고, *Design A*, *Design B*로 이름 붙인 Run 1과 Run 2는 세 번째 실행이 생겨도 Compare에 남으며(*Run 3 is newer than
this pair · Compare the two newest: Run 2 and Run 3*, 24차부터: 직접 고르지 않은 이름 붙은 쌍), `design-ab.json`으로 Save As해도 이름 *Heater study*와 그 쌍이 유지되고, 새로고침 뒤
두 카드 제안 모두 *same as file design-ab.json*을 말하며(저장할 때 가열 모델은 보이지 않았음), 광학 제안을 복원하면
헤더가 *Heater study · design-ab.json · saved …*이고 Save As가 `design-ab.json`을 제안하며, 다시 연 파일은 Design A와
Design B를 비교합니다. 17차부터(사전 등록) Compare에 두고 떠난 광학 모델은 실행 하나가 눌린 Results로 돌아오고, 바꿔 연
모델은 스크롤해 두었어도 페이지 맨 위(scrollTop 0)에서 시작하고, 25차부터(A3, 사전 등록) 파일을 연 뒤 실행 하나를 더하면
*Run 4 is newer than this pair · Compare the two newest: Run 3 and Run 4*가 나오며(파일에서 읽은 이름 붙은 쌍은 직접 고른 쌍이
아니라 이름 때문에 유지됨), 새 프로필에서 광학 모델만으로 내려받아 저장한 프로젝트에
가열 모델을 더하면 **Save**가 `u8-optical.json`을 채운 Save As 대화상자와 *This project now holds Optical waveguide and
Heated silicon waveguide; u8-optical.json holds Optical waveguide. Save under this name or another.*를 보이고, Cancel은
아무것도 내려받지 않으며, 두 모델로 저장한 뒤의 Save는 (25차부터 **Download again** 뒤에) 내려받습니다. 18차부터(사전 등록) 같은 프로필에서 Save As 줄
*The file will hold Optical waveguide (no runs).*와 Save가 물을 때의 *… and Heated silicon waveguide (no runs).*, 가열
모델이 합류한 뒤 상태 표시줄 *Heated silicon waveguide · in project u8-optical.json · not saved since it joined · …*와 두
모델로 저장한 뒤의 *… · downloaded …*(제목 표시줄의 말과 함께), 두 카드의 *Return to Optical waveguide*와 *Return to Heated silicon waveguide*(20차 문구)를 확인합니다. 16차의 다시 불러오기
단계에서는 상자가 design-ab.json의 두 모델을 버튼 하나로 제안하고 그 아래 *same as design-ab.json, saved …*가 있습니다(30차까지는 두
카드의 제안이 다른 모델을 *· also in this project: … (restored separately)*로 밝혔음). 19차부터(사전 등록)
새 프로필이 `heater-study.json`을 열고 광 모델을 다시 실행한 뒤 새로고침하여 복원하면 헤더가 *Heater study · recovered from this
browser · not saved to a file · …*(세션 버전 12부터 기록이 프로젝트 이름을 담음; 19차는 *Untitled project · recovered from a copy of
heater-study.json · …*였고, 이름 없는 기록은 지금도 그렇게 읽힘)이고 상태 표시줄은 *Recovered from this browser (opened from
heater-study.json; changed since)*인지, `r19-saved.json`으로 저장하고 다시 실행해 복원하면 *Heater study · r19-saved.json · changed
since saved …*(복원한 이름은 사용자가 정한 것이라 저장이 유지함; 19차는 *r19-saved · …*)인지 봅니다. session 스크립트는 히터 없는 풀이 레이블을 마우스 이벤트로(글자에, 그다음 *(about 1 s more)*에) 눌러 상자가 꺼졌다
켜지는지 보고 가열 실행 여섯 개를 만듭니다. 21차부터(사전 등록) 모델이 실행과 같은 동안 Run study 옆 가열 줄이 숨고 편집 뒤에는
*If you run: drops Run 1 (run at …) · pin it to keep it*로 읽히는지; Run study가 바로 시작하고 작업 응답을 붙잡은 채 *When this
run finishes, Run 1 (run at …) is dropped*와 **Pin Run 1**을 보이는지(두 크기 모두 넘침 없음); Pin이 줄을 Run 2로 옮기는지;
Run 7이 Run 2를 내보내고 Messages가 **Keep Run 2, drop Run 3 (run at …) instead**를 두며, 그 버튼 뒤 Run 7, 6, 5, 4, 2, 1이
남는지 봅니다. 22차부터(사전 등록 P4) 이어서 편집하면 *If you run: drops Run 2 (run at …)*가 나오고, **Pin Run 2**, 4, 5,
6이 각각 Messages에 *Run N pinned. If you run: drops Run M (run at …) · pin it to keep it*를 보이며 Run 7에는 Pin이 없고,
Run 8이 Run 7을 내보내며 *… was dropped; every other earlier run is pinned, so no other run can be dropped instead*를 보이고
교환 버튼 없이 Run 8, 6, 5, 4, 2, 1이 남는지 봅니다. 가열 모델의 실행 보관(H1, 사전 등록 HK10 c)부터 이 단계는 가열 실행을
20개 만듭니다. 문구는 같고 실행 번호가 14 큽니다(Run 21이 Run 2를 내보내고, 교환 뒤 Run 21~4, 2, 1이 남으며, 고정은 Run 2와
4~20, Run 22가 Run 21을 내보냄). P3부터 **File › Save**가 프로젝트 파일을 쓰므로 workspace와
session 스크립트는 세션을 **File › Export › Model with runs (session file)…**로 저장합니다. 20차부터(사전 등록) project
스크립트는 새 프로필에서 `heater-study.json`을 열고 두 모델을 보인 뒤 가열 기록이 쓰이고 1분 뒤 `r20-both.json`으로 저장하고
새로고침합니다: 상자가 *Restore newest from this browser: Optical waveguide (2 runs) and Heated silicon waveguide (1 run)*로 시작하고
그 아래 *Kept in this browser … · same as r20-both.json, saved …*가 있는지(30차까지는 이름표에
파일과 시각이 있었고 가열 카드가 같은 시각을 밝혔음); 한 번의
클릭이 둘 다 복원하여 *Restored Optical waveguide (2 runs) and Heated silicon waveguide (1 run) from this browser, not
recomputed. …*, 헤더 *Heater study · r20-both.json · saved …*, 광 모델의 Results가 나오고, Library에는 복원 제안이 남지 않으며
*Return to Optical waveguide (2 runs)*와 *Return to Heated silicon waveguide (1 run)*로 읽히는지; 1440 × 900과 390 × 844에서
가로 넘침이 없는지 봅니다. 그 복원에서 서버의 모델 확인은 2초 뒤에 답하고(DevTools Fetch 가로채기, 느린 컴퓨터처럼), 그 뒤의 편집(Modes to
find 3)이 *Browser recovery updated …*로 쓰이고 헤더나 상태 표시줄에 *changed in another tab*이 없으며 새로고침 뒤에도 돌아오는지
봅니다. 21차부터(사전 등록) 그 제안 옆에 상자가 가열 항목을 나열하지 않는지(26~30차 이후로는 둘째 버튼으로도 오래된
사본으로도), 복원과 그 편집 뒤 Modes to find 4의 실행이 실행 목록과 Compare 선택 목록에서 *· closed · 4 modes ·*로 읽히고
그 태그가 1440과 390 px에서 선택 목록 안에 들어가는지 봅니다.
[세션 버전 12](packages/simcase/workspace.md#광학-세션-파일버전-12)(안정된 실행 번호, 사전 등록 K4·K5)부터 새
프로필 하나가 `heater-study.json`을 열고 프로젝트 이름을 *both-models*로 바꾼 뒤 광학 모델을 네 번 더 실행하고, 값만 있는
실행 열네 개를 더한 뒤 한 번 더 실행하고(실행 21개이므로 Run 1이 빠짐) `both-models.json`으로 저장합니다. 브라우저를 닫고 같은 프로필로 다시 시작해
Open project를 하면 실행 목록, 내보내기 줄과 **Pin Run 2**, *No need to run: Run 5*, Compare 선택 목록이 전과 같은
번호를 읽고, 번호 문장은 없으며, 다음 실행은 Run 22입니다. 브라우저를 다시 닫고 **Restore newest from this browser**로
두 모델을 복원하면 광학과 가열 번호가 같고, *Restored Optical waveguide (20 runs) and Heated silicon waveguide (1 run)
from this browser, not recomputed. Optical waveguide: current inputs are Run 5's.*(33차 M1: 현재 입력을 밝히는 문장; 입력은 560 nm인 Run 5의 것;
34차 M2: 두 모델 줄은 광학 모델을 먼저 밝힘),
헤더 *both-models · recovered from this browser · changed since both-models.json, not
saved · kept for recovery in this browser*(23차 E5; 전에는 *… · not saved to a file · …*, 복구가 복원한 세션을 보존한 뒤
읽음)입니다. 다음 변경 뒤에는 *both-models · changed since both-models.json, not saved · kept for recovery in this browser*
(24차 B2; 전에는 *both-models · not saved to a file · …*), 그다음(R24, 사전 등록 P1) 더 촘촘한 실행이 필드 예산을 채워 결과의 장을 모두 텍스트로 담을 수 없게 되면(선택한 실행의 장이 압축되며
Messages 문장은 없음: round 27, D1; 압축 필드부터, 실행 보관에서는 다른 실행의 필드를 내보냄) Results에 *Field at single
precision (float32). The values above are the engine's.*가 보이고, *values only*는 값만 있는 가져온 실행 열네 개뿐이며, 헤더는 *both-models · changed since both-models.json, not
saved · kept for recovery in this browser*입니다(실행 보관 전에는 *… without the fields of Run N*). 연 프로젝트를 다음 실행 전에 바꾸면 *both-models · both-models.json · changed since opened · kept for recovery in this
browser*입니다. 1440 × 900과 390 × 844에서 가로 넘침은 없습니다. 연 파일의 round 19 복원은 이제
프로젝트 이름을 밝히고(23차부터 *Heater study · recovered from this browser · changed since heater-study.json, not saved ·
…*), workspace 스크립트에서 실행이 빠진 뒤의
실행 20개 세션은 버전 13(실행 보관 전에는 버전 12)이며, 그 round 19 복원은 실행 번호를 유지하고 번호에 대해 말하지 않습니다. 형식
fixture는 `tests/simcase/studio_session_fixtures/optical-v12-numbers.json`(이 Studio가 `numbered_sessions.mjs
write`로 씀)과 `refusals-v12-fc654fe.json`(main fc654fe가 읽는 결과, 그 커밋의 static 폴더로 임시 worktree에서
`numbered_sessions.mjs read`로 씀)입니다. session 스크립트의 파일에서 연 실행의 상태 표시줄은 *… · has the results of the current model*, 그 카드는 *Return to Heated silicon waveguide (2 runs)*입니다.

26~30차 이후 Library 복구 변경부터 workspace, session, project 스크립트는 `tools/studio_browser/library_restore_checks.mjs`로
Library를 읽습니다. 복원 버튼은 `checkVisibility()`가 참일 때만 셉니다. Chromium에서는 닫힌 `<details>`의 내용도 상자를
가지기 때문입니다. Workspace tools 바닥글은 세지 않습니다. 모든 상태에서 스크립트는 카드 복원 버튼(`#resume-optical`,
`#resume-heated-waveguide`와 그 *Start new*)이 없는지, **Open file…**이 하나인지, *(restored separately)*가 없는지, 탭에
없는 보관 기록이 있는 모델에만 카드 줄이 있는지 확인합니다. 상태는 다음과 같습니다:

- 기록 없음: 버튼 0개
- 기록 하나: 버튼 1개와 그 설명 줄
- 두 모델의 기록이 모두 프로젝트 파일과 같음: 버튼 1개, *same as …, saved …*
- 브라우저 사본이 파일 이후로 바뀜: 버튼 1개, *newer than …*, 오래된 사본은 닫혀 있음
- 탭이 실행을 가짐: 버튼 0개

1280 × 800과 390 × 844에서 `#resume-newest`와 `#resume-newest-detail`의 아래 끝은 Library 창(`#canvas`)의 보이는 아래
끝과 뷰포트의 아래 끝보다 위에 있어야 합니다. `#resume-newest`의 접근성 설명(`Accessibility.getPartialAXTree`)은 그 설명
줄과 같아야 합니다. **Not now**는 상자를 제목만 남기고 닫아야 하며, 그 제목은 첫 화면에 남고 보이는 복원 버튼은 없어야
합니다. 제목을 다시 열면 같은 버튼이 다시 보여야 합니다.

**자원 관측.** Linux 실행이 통과하면 정상·과도 Studio 서버와 열전도 영역 문서를 받는 Studio를
고정 작업량으로 한 번 측정합니다. 관측값이며 성능 기준이 아닙니다. 영역 관측은 작업의 결과
코드가 정해 둔 것과 다르거나 단계가 실패할 때만 실패합니다. 관측 도구는
`tools/studio_resources/`에 있고, 과도 관측 도구는 [과도 자원 관측 안내](transient_resource_probe.md)가,
영역 관측은 [영역 자원 관측](region_resource_probe.md)이 설명합니다. 솔버 시간 측정과 프로파일링 명령은
[벡터](benchmark_vector.md)·[공동](benchmark_cavity.md)·[열전도](benchmark_thermal.md)·
[탄성](benchmark_elasticity.md)·[전기](benchmark_electric.md)·[미분](benchmark_derivatives.md)
벤치마크 안내에 있습니다.

**단위 배치 동등성(수동 실행 전용).** `units-batch-equivalence` job은
`OPENPHYSICS_BATCH_BASELINE`을 `main`과의 merge base로, `OPENPHYSICS_BATCH_PHASE`를 `3`으로 두고
`tests/simcase/test_units_batch_equivalence.py`를 Ubuntu 24.04, macOS 15, Windows 2022에서
한 플랫폼씩 실행합니다. `examples/simcase`의 모든 문서와 고정 fixture를 같은 문서 그대로 기준
커밋과 실행한 커밋에서 각각 기록해, 저장 바이트가 같은지, 그리고 solver·mesher 입력이
[단위 배치 비교 도구](../../../../tools/units_batch/README.md#phase-3-the-galerkin-step)의 규칙
항목 아래에서 매개변수 이름별로 같은지 봅니다(galerkin 단계의 점검 P3-1). 비교 도구의 phase 2,
즉 단위 배치 자체의 점검은 그 배치의 기준 커밋이 필요하므로 로컬에서 실행합니다. 수동
실행(`gh workflow run validate.yml --ref <branch>`)에서만 돌고 push와 pull request에서는
건너뜁니다. `tests`에 들어 있지 않으므로 플랫폼마다 결과를 따로, 주장하는 커밋의 실행에서
읽습니다.

**브라우저 런타임 스모크 검사** (`pyodide-smoke`, `tools/pyodide_smoke/`). 패키지는 브라우저에서도
돕니다. 그 런타임인 Pyodide(wasm32로 컴파일한 CPython)에서는 NumPy의 색인 형식 `intp`가 32비트입니다.
다른 job은 모두 `intp`가 `int64`인 곳에서 돌아서, 64비트 배열을 거부하는 호출을 볼 수 없습니다.
meshine의 `refine`이 `int64` 반복 횟수를 `np.repeat`에 넘겨 브라우저에서 "Cannot cast array data from
dtype('int64') to dtype('int32') according to the rule 'safe'"로 멈췄을 때 여기의 검사는 모두
통과했고, 이 검사를 처음 돌렸을 때 galerkin의 메시 검증(`galerkin.core.triangles`)에서 같은 호출 두
곳이 더 나왔습니다. 이 job은 사례 하나(`tools/pyodide_smoke/smoke_case.py`)를 Node의 Pyodide와 job의
Python에서 돌려 두 출력을 비교합니다.

- 접지면 위 스트립(기판 위의 얇은 도체)에 대한 `meshine.generate`(세분이 10개 라운드에서 선분을
  118번 나눠 노드 539개, 삼각형 982개)와, 그 바닥면을 하위 층 한 개·두 개인 두 층으로 올리는
  `meshine.extrude`(사면체 8838개, `meshine.check`로 검사)
- 그 메시에서 `galerkin.capacitance_matrix`와 `solve_electrostatics`, 그리고
  `galerkin.kernels.assemble_stiffness` 결과의 자유 블록에 SciPy의 `connected_components`와 `spsolve`
- 메시 검사의 변 표 `galerkin.core.triangles.edge_table`을 노드 번호가 50,000 근처인 삼각형 세 개로
  호출합니다. 그 키 `low*nodes+high`는 노드 46,340개를 넘으면 2^31을 넘는데, 사례 크기의 메시는 거기에
  닿지 않습니다. 32비트 키는 거기서 경고 없이 감싸집니다. 작업 트리에서 64비트 키를 삼각형 배열의
  형식으로 되돌리면 Pyodide 실행이 (-35903, 32702) 같은 변을 돌려주고 검사가 실패합니다.
- Pyodide 쪽 `intp`는 32비트여야 하고, 사례는 선분을 한 번 이상 나눠야 합니다.

개수, 삼각형·영역·사면체 배열의 SHA-256, 행렬 항목 수는 같아야 하고, 넓이·부피·좌표 합·정전
용량·저장 에너지·스트립 전하는 상대 1e-11 안에서 맞아야 합니다. 두 쪽의 NumPy와 SciPy 빌드가
달라서 풀이 값에 비트 동일을 요구하지는 않습니다. 이 한계는 풀이에서 나옵니다. 강성 행렬 자유
블록의 조건수가 916이므로 반올림이 해를 상대 916 x 2.2e-16 = 2e-13쯤 움직일 수 있고, 1e-11은 그
50배입니다. 2026-11-30 측정(Pyodide 314.0.8의 Python 3.14.2, NumPy 2.4.6, SciPy 1.18.0과 Python 3.12의
NumPy 2.5.4, SciPy 1.18.1)에서 노드 좌표는 비트까지 같았고 가장 큰 차이는 9.5e-16(에너지)이었습니다.
작업 트리에서 `refine`이나 `extrude`의 반복 횟수를 `int64`로 되돌리면, 이 검사는 그 `np.repeat`
호출에서 위의 변환 오류로 실패합니다.

런타임은 npm 패키지 `pyodide`이고, `tools/pyodide_smoke/package-lock.json`이 무결성 해시와 함께
고정합니다(314.0.8, MPL-2.0. CI 도구이며 어떤 배포판에도 들어가지 않습니다.
[서드파티 소프트웨어](third-party.md#외부-프로그램) 참고). `run.mjs`는 Pyodide의 NumPy·SciPy 빌드를
`cdn.jsdelivr.net`에서(패키지 자신의 `pyodide-lock.json`이 적은 파일과 SHA-256),
`tools/pyodide_smoke/pins.json`이 고정한 순수 Python `array-api-compat` wheel을
`files.pythonhosted.org`에서 받아, 쓰기 전에 SHA-256을 확인하고 `tools/pyodide_smoke/.cache/`(17 MB)에
둡니다. 그래서 다음 실행은 네트워크가 필요 없습니다. CI에서 이 job은 `registry.npmjs.org`(`npm ci`)와
PyPI(`pip`)에도 접속하고, npm 내려받기와 그 폴더를 lock 파일과 `pins.json`을 키로 캐시합니다.
meshine과 galerkin은 체크아웃의 `src/` 트리에서 런타임의 메모리 파일 시스템으로 복사합니다. wheel은
빌드하지 않습니다. 둘 다 순수 Python이라 wheel에 같은 파일이 들어 있고, wheel 자체는 배포판 job과
설치 시험 job이 검사합니다. 로컬에서는 Node 22 이상과 numpy, scipy, array-api-compat이 있는 Python으로
실행합니다.

```bash
cd tools/pyodide_smoke
npm ci
node run.mjs                 # --python <exe>로 네이티브 Python 지정(기본: python 또는 $PYTHON)
```

2026-11-30 클라우드 컨테이너(4코어)에서 파일이 캐시된 실행은 8.2~8.5초(런타임을 띄우고 NumPy와
SciPy를 올리는 데 4.6초, Pyodide에서 사례 3.1초, 네이티브 0.6초), 캐시가 빈 실행은 9.0초(내려받기
0.8초)였고, `npm ci`는 0.4~0.6초, `pip` 단계는 2.8초였습니다. 호스팅 러너에서는 아직 돌리지
않았습니다. `tools/tests/test_pyodide_smoke.py`가 소스 시험에서 이 사례를 네이티브로 돌리고 고정값과
job 정의를 검사합니다. 이것은 패키지마다 경로 하나를 보는 스모크 검사이지 브라우저 런타임의 검증이
아닙니다. simcase, 3D 풀이, 고유값 풀이는 여기서 돌지 않습니다. 또 32비트 기본 정수는 색인
산술에서 소리 없이 넘치는데(`int32` 배열에 크기를 곱하면 경고 없이 감싸짐), 이 사례보다 훨씬 큰
메시에서만 그렇습니다. 그런 식은 변 표처럼 여기에 작은 탐침을 따로 둬야 합니다. 다른 Pyodide 릴리스로
옮기려면 `package.json`의 버전을 바꾸고 그 폴더에서 `npm install`을 실행한 뒤, 실행 첫 줄에서 새
NumPy와 SciPy 버전을 읽습니다.

**대기열.** main 실행은 동시성 그룹 하나를 공유합니다. 새 push는 돌고 있는 실행을 취소하지 않고,
기다리던 실행만 대체합니다(`queue: single`). 그래서 전체 검증이 언제나 가장 새 커밋으로 이어서 돌고,
`main`이 자주 움직여도 밀리지 않습니다. 실행이 대체된 커밋은 취소로 보이며, 다음 완전한 실행이 그 커밋까지
검증합니다. 그 실행이 실패하면 원인은 마지막 완전한 실행 뒤의 커밋 중에 있습니다. 커밋 하나를 전부
검증하려면(무엇보다 릴리스할 때) 그 태그나 브랜치로 워크플로를 수동 실행하세요
(`gh workflow run validate.yml --ref <tag>`). 이 실행은 자기 그룹을 씁니다. 다른 ref에서는 새 push가 이전
실행을 취소합니다.

### 최신 의존성 카나리

`Latest dependencies` 워크플로(`.github/workflows/latest-deps.yml`)는 하루 한 번(21:47 UTC)과
수동 실행에서 돕니다. 필수 검사 `tests`에 **들어가지 않으며** PR이나 `main`을 막지 않습니다.
고정 환경이 제공하는 extra(`galerkin[test,figures,jax,torch,amg,crosscheck]`, `galerkin-refsol[test]`,
`meshine[test,plot]`, `meshloom[test]`, `gmshio[test,gmsh,plot]`, `physmat[test,rii,plot]`,
`simcase[test,studio,export,mcp]`, `sipi[test]`)와 함께 패키지 여덟 개를 고정 requirements 없이,
`--no-deps` 없이 editable로 설치하므로 pip이 `pyproject.toml` 범위 안에서 가장 새 버전을
고릅니다. PyTorch CPU 인덱스는 버전 고정 없이 추가 인덱스로 쓰며, 설치된 torch가 `+cpu`
빌드인지 확인합니다. meshloom은 pyproject가 허용하는 가장 새 maturin으로 빌드하되 Rust
crate는 `Cargo.lock`에 고정합니다(`--locked`). 이어서 `python -m pip check`, 라이선스 검사(검토
목록에 없는 새 전이 의존성이 있으면 실패하며, 그것이 이 검사의 목적 중 하나입니다), Linux
job과 같은 사전 검사 묶음, 고정 RII 데이터베이스와 필수 레퍼런스 교차 검사를 포함한
non-slow 시험, `blas-kernels` 파일 목록을 강제 OpenBLAS 커널 두 개로 돌립니다. 이 일은
여덟 부분으로 나뉘어 동시에 돕니다. 각 부분은 같은 방식으로 설치하고, 소스 시험처럼
`tools/shards/openphysics_shard.py`가 나눠 준 non-slow 파일 몫을 돌리며(`-m "not slow"
--shard k/8`), 1번 부분은 라이선스 검사, 사전 검사 묶음, 강제 커널 파일도 돌립니다.
경계 패널 시험(2026-11-26)이 non-slow 시험을 세 배 넘게 늘리기 전까지는 한 job이 모두
돌렸고, 그 뒤 2026-11-27부터 2026-11-29까지의 예약 실행은 10–19 %만 마친 채 90분 제한에
걸려 멈췄습니다. 각 부분은 Validate 시험 부분처럼 90분에 멈춥니다. 60분일 때
`galerkin[amg]`를 설치한 첫 실행(2026-12-18, AMD EPYC 7763)의 7번 부분이 시험의 80 %를 마친
채 멈췄습니다. 설치가
성공하면 앞 단계가 실패해도 각 검사는 그대로 돌아서 한 실패가 다른 실패를 가리지
않습니다. `pip freeze`는 step summary에 적고, JUnit 파일(1번 부분은 라이선스 보고서도)과 함께
`latest-deps-results-<k>-of-8` 아티팩트로 올립니다. 돌리지 않는 것: Studio Node 검사(Node는 워크플로가
고정하고 pip이 고르지 않으므로 여기서 바뀔 수 없음), 배포물 빌드, meshloom의 Cargo 시험과
notices, slow 연구.

예약 실행이나 수동 실행이 실패하면 **Latest dependencies canary failed** 이슈를 열고, 이미
열려 있으면 그 이슈에 댓글을 남깁니다. 본문에는 실행 URL과 주요 패키지의 해석된 버전을
고정 버전과 나란히 적습니다. 통과한 실행은 그 이슈를 닫습니다. 취소된 실행(한 부분이
90분 제한에 걸려 멈춘 실행 포함)은 보고하지 않으며 Actions 목록에만 보입니다. 카나리는 미리 알리는 신호이지 커밋에 대한
판정이 아닙니다. `tools/requirements-py312-linux*.txt`의 고정 버전은 여전히 소스·배포 검사를
다시 돌리는 검토된 변경에서 의도적으로 올립니다.

### 플랫폼 시험(보고 전용)

`Platform tests (report only)` 워크플로(`.github/workflows/platform-tests.yml`)는 non-slow 소스
시험(`-m "not slow"`)을 `macos-15`와 `windows-2022`에서 일주일에 한 번(토요일 18:23 UTC)과
수동 실행에서 돌립니다. 필수 검사 `tests`에 **들어가지 않습니다**. push나 PR로는 실행되지
않고, PR이나 `main`을 막지 않으며, 자체 동시성 그룹(`platform-tests`, 취소 없음)을 써서 main
검증을 취소하지도 기다리지도 않습니다. Linux 소스 job과 같은 고정 버전
(`tools/requirements-py312-linux.txt`, 백엔드 고정 버전, CPU 빌드 torch: Windows는 PyTorch CPU
인덱스, macOS는 PyPI)을 Python 3.12.10(`platform-install.yml`이 그 두 플랫폼에서 쓰는 버전)으로
설치하고, 고정 Rust 도구 모음으로 meshloom 커널을 빌드하며, 고정 RII 데이터베이스를 받고 레퍼런스
도구 비교를 필수로 돌립니다. 플랫폼마다 여덟 부분이 동시에 돌고, 카나리처럼
`tools/shards/openphysics_shard.py`가 몫을 나누며(`--shard k/8`), 각 부분은 150분에 멈춥니다(끝난 부분은 Windows에서 시험에 74분까지 걸림). 각
부분의 JUnit 파일은 `platform-tests-<os>-<k>-of-8` 아티팩트로, `pip freeze`는 step summary로
갑니다. 이슈는 열지 않습니다. 실패는 읽을 보고이지 커밋에 대한 판정이 아닙니다.
부분들이 끝나면 `summary` job(`tools/platform_known_failures.py`)이 플랫폼마다 «new failures n / already recorded m»(새 실패
n개 / 이미 적힌 것 m개)을 이름과 함께 step summary에 씁니다. 기준은 [macOS와 Windows 시험 결과](validation/platform-tests.md)에
적힌 시험이며, 적힌 시험 가운데 통과한 것과 JUnit 파일이 없는 부분(그 시험은 세지 않음)도 씁니다. 나누기만 합니다. 적힌 실패도
그 부분을 실패시키고, 새 실패가 있거나 결과 없는 부분이 있으면 이 job이 실패합니다.
수동 실행은 `tests`에 공백으로 나뉘는 pytest 인자(노드 id, `-k`, `-s`)를 줄 수 있습니다. 그러면 플랫폼마다 그 시험(non-slow)만 도는 job 하나가
몫 나누기와 아래의 두 단계 없이 돌고, JUnit 파일은 `platform-tests-dispatched.xml`입니다. 플랫폼 실패의 고침을 전체
묶음 없이 확인하는 데 씁니다.

플랫폼마다 1번 부분은 보고 전용 단계 둘을 더 돌립니다(실패는 job이 아니라 그 단계에 표시). 첫째는 simcase MCP 서버 시험
(`tests/simcase/test_mcp_server.py`)만 따로 돌리고 JUnit 파일을 `mcp-server.xml`에 둡니다. 고정 버전에 MCP SDK가 있고,
Windows에서는 `pywin32`와 `pywin32-ctypes`도 있습니다(`sys_platform == "win32"`로 고정하므로 Linux와 macOS는 전과
똑같이 설치합니다). 둘째는 이 환경에 `tools/check_licenses.py`를 돌립니다. `pywin32`와 `pywin32-ctypes`를 검사하는 곳은
여기뿐입니다. `tools/license_report_summary.py`가 오류를 step summary에 두 묶음으로 씁니다. macOS·Windows용으로 검토하지
않은 torch, jaxlib, ml-dtypes, pandas의 네이티브 파일은 «known, not reviewed off Linux (pending decision)»(Linux 밖
미검토, 결정 대기)로, 다른 오류는 모두 새 오류로 씁니다.

이 워크플로의 실행 결과를 읽기 전까지 macOS와 Windows의 전체 시험은 **검증되지 않은
상태**입니다. 그 두 플랫폼에서 검증된 것은 `platform-install.yml`의 설치 수용뿐입니다. slow 연구,
사전 검사 묶음, 배포물 빌드, Studio Node 검사는 이 워크플로에서 돌지 않습니다.

`meshloom wheels` 워크플로(`.github/workflows/meshloom-wheels.yml`)는 [3D 계획](packages/meshine/validation3d.md)의
V30을 판정합니다. 수동 실행으로만 돕니다. `release.yml`의 `build` job을 그대로 옮긴 것(gate job만 기다리지 않음)과
이 워크플로에만 있는 `kernel`, `assemble` job으로 파일을 만듭니다. 두 job은 meshloom의 wheel을 그 sdist에서 플랫폼마다(manylinux
2.17 x86_64·aarch64, macOS 11 x86_64·arm64, Windows x64) 빌드하고, `check_distributions.py --assemble`이 로컬 wheel을 이것들로
바꾼 뒤 `SHA256SUMS`를 다시 씁니다. `release.yml`은 같은 `kernel` job과 이 `assemble` 단계(CAD 작업기 휠과 릴리스 고르기를
더함)를 돌립니다. `build`나 `kernel`이 `release.yml`과 달라지거나 워크플로에 배포 수단이 생기면
`tools/tests/test_meshloom_wheels_workflow.py`가 실패합니다. 그다음 `tools/check_meshloom_wheels.py`가 meshloom
파일을 그것이 빌드된 플랫폼에서 확인합니다.
- 플랫폼 휠 다섯 개를 각자 플랫폼의 러너(`ubuntu-24.04`, `ubuntu-24.04-arm`, `macos-15-intel`, `macos-15`,
  `windows-2022`)에서 Python 3.12와 3.15로;
- Linux, macOS, Windows에서 sdist로 빌드한 meshloom.

설치마다 체크아웃 밖의 새 venv에 `--only-binary=:all:`로 넣습니다(sdist job은 meshloom만 직접 빌드). meshloom 파일은
`SHA256SUMS`와 맞아야 합니다. meshloom과 meshine은 venv에서 import되어야 하고, 커널은 패키지 버전으로 빌드된 것이어야
합니다. `tests/meshloom`과 `tests/meshine`(`-m "not slow"`)이 통과하고 `tests/meshloom`에는 skip이 없어야 합니다. 커널
파일을 지운 두 번째 설치에서도 `meshine`의 2D 메셔와 압출기가 돌아야 하고, `generate3d`는 `KernelUnavailable`을 내야
합니다. 아무것도 올리거나 태그하거나 릴리스하지 않으며, 필수 검사가 아닙니다. 지원하는 가장 낮은 버전 3.12와 의존성이 휠을 내는
최신 CPython 3.15에 설치하며, 3.13과 3.14에는 설치하지 않습니다.

`CAD worker wheels` 워크플로(`.github/workflows/cad-worker-wheels.yml`)는 CAD 작업자의 플랫폼 휠을 확인합니다.
수동 실행으로만 돌고, 아무것도 배포하지 않으며, 필수 검사가 아닙니다.
- `build`는 고정 리비전의 SolidCraft로 `tools/studio_cad/build_wheel.py`를 실행해 플랫폼마다
  `openphysics-cad-worker` 휠 하나를 만듭니다. Linux 휠(`manylinux_2_17` x86_64와 aarch64)은 manylinux2014
  이미지 안에서 `docker run`으로 빌드하므로 액션 자체는 호스트에서 돕니다. 나머지는 `macosx_11_0` arm64와
  x86_64, `win_amd64`입니다.
- `sums`는 모든 휠을 `check_distributions.check_cad_worker_wheel`로 확인하고 `SHA256SUMS`를 씁니다. 이 검사는
  패키지·실행 파일·고지·SBOM만 정확히 들어 있고 체크아웃과 바이트가 같으며, 릴리스 플랫폼 태그가 하나이고,
  태그보다 새 glibc를 요구하지 않을 것을 요구합니다. SBOM은 고지의 구성 요소를 같은 라이선스로 정확히 나열해야
  합니다(`check_cad_worker_sbom`).
- `install`은 각 플랫폼의 러너에서 Python 3.12와 3.15로 `tools/check_cad_worker_wheels.py`를 실행합니다.
  체크아웃 밖의 새 venv에 그 플랫폼의 휠은 빌드한 파일로만, 다른 패키지는 이 커밋의 소스로 설치합니다(meshloom
  커널을 컴파일하므로 job이 meshloom의 Rust 도구 모음을 먼저 설치하고 걸린 시간을 단계 요약에 적습니다).
  `OPENPHYSICS_CAD_WORKER`를 지우고 PATH에 다른 작업자가 없을 때 simcase가 휠의 실행 파일을 찾아야 하고, 추적
  중인 시험 사본에서 CAD 작업자 휠과 Studio CAD 시험(`TEST_FILES`)이 skip 없이 통과해야 합니다.
- `distributions`, `kernel`, `assemble`은 `meshloom wheels` 워크플로의 job을 그대로 복사한 것입니다(도구 시험이
  둘을 같게 유지합니다). 이 커밋의 릴리스 배포물 여덟 개, meshloom의 플랫폼 휠, 그리고 로컬 휠 대신 그 휠들을
  넣은 릴리스 묶음을 만듭니다.
- `full-install`은 각 플랫폼의 러너에서 Python 3.12와 3.15로 `tools/check_cad_wheel_install.py`를 실행합니다.
  아무것도 빌드하지 않는 사용자의 경로입니다. 체크아웃 밖의 새 venv에 OpenPhysics 배포물은 모두 이 한 실행의
  휠로만(파일 URL로 `pip install --only-binary=:all:`), 제3자 의존성은 PyPI에서 설치합니다. `pip check`가
  통과해야 하고, 각 배포물은 빌드한 파일의 버전과 URL을 보고해야 합니다. `OPENPHYSICS_CAD_WORKER`를 지우고
  PATH에 다른 작업자가 없을 때 `tools/wheel_consumers/cad_studio_run.py`가 설치된 `openphysics` 명령을 띄우고
  `tests/simcase/data/cad_step/box_mm.step`(20 × 10 × 5 mm)으로 Studio의 HTTP 경로를 지납니다. 휠에서 찾은
  작업자, STEP 목록과 재생(1000 mm³, 면 여섯), h 2 mm 메시(부피 1000 mm³), 전도 해석(k 10 W/(m·K), 5 mm
  떨어진 두 면에 300 K와 320 K: 각 면으로 8 W, 상대 1e-8, 저장된 에너지 균형 검사 포함), 구조 해석(대칭면
  셋과 10 × 5 mm 면의 축방향 10 kN 힘을 균일 봉의 장과 말뭉치 허용오차로 비교: 끝 평균 변위 0.02 mm, von
  Mises 200 MPa, 반력 −10 kN, 하중 일 0.2 J)입니다. 이어서 다른 커널이 벽을 회전면으로 쓴
  `truck_quarter_tube.step`을 목록, 재생, h 0.5 mm 메시를 거쳐 구멍 면 100 MPa 압력 해석까지 가져가 저장소 시험의
  한계(구멍 면 평균이 0.0145 mm의 0.301 % 안, 모든 절점이 0.623 % 안)로 Lamé 해와 비교합니다. 열여섯 단계가 모두
  통과해야 하며, 건너뛰거나 빠진 단계는 실패입니다. 보고서와 Studio 로그는 artifact로 올립니다.

`tools/check_licenses.py`는 설치된 휠을 실행 파일을 담은 유일한 자체 배포판으로 다루고,
`tools/check_release_version.py`는 그 버전을 lockstep으로 맞추며, `check_distributions.py --assemble`과
`tools/audit_distribution_artifacts.py`는 그 휠을 다른 배포물과 함께 받습니다(하나라도 있으면 다섯 플랫폼 모두).
`release.yml`은 이 워크플로의 `build` job을 (`worker` job으로) 써서 그것을 빌드하고, 같은 전체 설치를 `openphysics[cad]`로
돌립니다. 전체 설치 경로는 이 워크플로의 artifact를 쓰며, 릴리스 뒤에는 `verify`가 PyPI에서 돌립니다. Python 3.15에서는 `simcase[studio]`가 PyAMG를 빼므로([제3자](third-party.md)) 같은 단계가
그 설치도 확인합니다. 커밋 b4aefb94eb에서 돈 워크플로 실행 52547971433은 모든 job이 통과했습니다. `full-install`은
Linux x86_64와 aarch64, macOS arm64와 x86_64, Windows x86_64에서 각각 Python 3.12.10과 3.15로 열여섯 단계를 모두
통과했고(곡면 관 포함, 작업기 SBOM을 담은 휠), `install`도 같은 열 곳에서 통과했습니다. 이 검사는 상자와 사분 관(사면체
약 46,000개)만 엽니다. 큰 부품이나 조립체를 휠 설치본에서 풀어 본 적은 아직 없습니다.

#### Linux 해시로 고정한 시험

어떤 시험은 메시나 그림을 Linux가 만든 배열의 SHA-256으로 고정합니다. Linux(`sys.platform ==
"linux"`)에서는 그런 고정을 모두 등록한 그대로 둡니다. macOS와 Windows에서는 같은 생성기가 다른
메시(Gmsh)나 마지막 비트만 다른 같은 메시(libm, NumPy SIMD 루프)를 줄 수 있어서, 그 시험들은 고정
하나만 플랫폼 결과를 보기 전에 정한 비교로 바꿉니다. 그 뒤의 값 관문은 문턱을 모두 그대로 두고,
건너뛰는 시험은 없습니다(`tests/_support/platform_values.py`).

- **저장한 메시.** 같은 이산화 비교나 한 메시에서 판정한 계산기 대 계산기 관문은 등록한 메시 자체가
  있어야 합니다. 등록한 Gmsh 메시는 `tests/galerkin/platform_values/*.npz`에 있고, 거기의
  `generate_platform_meshes.py`가 Linux에서 시험이 고정한 SHA-256을 그대로 재현한 뒤에만 썼습니다.
  macOS와 Windows에서 시험은 저장 파일이 같은 고정값으로 해시되는지 확인하고 그 메시에서 풉니다. 즉
  그 플랫폼에서는 Linux 메시로 계산기를 시험하며, 그 플랫폼의 Gmsh 경로를 시험하는 것은 **아닙니다**.
  그 플랫폼이 만든 메시도 여전히 만들어 절점·사면체 수를 JUnit 속성에 기록하되 단언하지 않습니다.
  Linux에서는 생성한 메시가 저장 파일과 같은지도 단언합니다. 대상 시험: 비선형 토로이드 코어와
  자석 구의 scikit-fem 교차 검증, `test_eddy_current3d_hx_judged::test_wire_three_skin_depths`,
  `test_magnetostatics3d_hx_floor::test_h2_solenoid_without_walls_s1`,
  `test_eddy_current3d_stranded::test_registered_meshes`(적힌 높이는 그 플랫폼 메시에서 그대로 단언).

- **지문.** 생성기가 결정적이고 부동소수점만 다를 수 있는 곳(libm 원, NumPy SIMD 루프, meshine
  canonical 순서)에서는 그 플랫폼의 객체가 반올림 수준에서 등록한 객체와 같은지 확인한 뒤 그대로인
  관문을 돌립니다. 저장한 지문은 정수 배열과 이름을 모두 정확히(SHA-256) 담고, 실수 배열마다 가중합
  넷을 담습니다. 각 가중합은 정확한 합을 올바르게 반올림한 값이라(두 곱 분할과 `math.fsum`) 더하는
  순서나 FMA가 플랫폼마다 달라질 수 없습니다. 가중합은 sum(|w|)·δ + ulp 안에서 같아야 하며, δ는 그
  객체 척도(좌표는 대각선)의 1e-12입니다. 반올림 차이는 대각선의 1e-14 정도 이하로 추정하고, 다른
  메시는 절점을 요소 크기 정도 옮깁니다. 파일: `tests/galerkin/platform_values/*.json`(거기의
  `generate_platform_fingerprints.py`가 씀)과 `tests/simcase/geometry3d_display_fingerprints.json`
  (`tests/simcase/platform_values/generate_display_fingerprints.py`가 씀). 둘 다 객체가 Linux에서
  기록된 해시를 재현한 뒤에만 썼습니다. 대상 시험: scikit-fem 파괴·곡선 P2 교차 검증,
  `test_eddy_current_p2::test_holdout_h1`, 표시 시험 D6과 N2(i).

- **새 파일이 필요 없는 고정 둘.** 축대칭 Stokes A4 교차 검증은 메시의 (r, z) 키를 기록에 이미 있는
  키와 1e-12 안에서 비교합니다. 이는 기록 자체의 반올림 격자 한 칸입니다.
  `test_mesh_controls_empty_select::test_a_select_that_names_something_is_graded_as_before`의 주장은
  선택이 자기 대상을 세분한다는 것입니다. 그 플랫폼에서는 제어가 없을 때의 절점 수에 대한 절점 수의
  비(둘 다 그 플랫폼에서 메시 생성)가 시험이 배제하는 결과(제어 무시, 다른 대상 세분)보다 Linux 비에
  log상 더 가까운지를 단언합니다. Delaunay 세분의 정확한 절점 수는 플랫폼 사이에서 지켜지는 성질이
  아니기 때문입니다.

### 새 Python 버전(보고 전용)

`Newer Python versions (report only)` 워크플로(`.github/workflows/python-versions.yml`)는
non-slow 소스 시험(`-m "not slow"`)을 Ubuntu 24.04에서 CPython 3.13.18과 3.14.6으로 일주일에 한
번(수요일 19:41 UTC)과 수동 실행에서 돌립니다. 필수 검사 `tests`에 **들어가지 않습니다**. push나
PR로는 실행되지 않고, PR이나 `main`을 막지 않으며, 자체 동시성 그룹(`python-versions`, 취소 없음)을
써서 main 검증을 취소하지도 기다리지도 않습니다. Linux 소스 부분과 같은 고정 버전
(`tools/requirements-py312-linux.txt`, torch 2.14.1+cpu, 백엔드 고정 버전, 편집 가능 설치 패키지
여덟 개. 고정 버전마다 두 Python 버전용 휠이 있습니다)을 설치하고, 고정 Rust 도구 모음으로 meshloom
커널을 빌드하며, 고정 RII 데이터베이스를 받고 레퍼런스 도구 비교를 필수로 돌립니다. CAD 작업기는
빌드하지 않으므로 그것이 필요한 시험은 건너뜁니다. 버전마다 여덟 부분이 동시에 돌고, 카나리처럼
`tools/shards/openphysics_shard.py`가 몫을 나누며(`--shard k/8`), 각 부분은 90분에 멈춥니다. 각
부분의 JUnit 파일은 `python-versions-<python>-<k>-of-8` 아티팩트로, `pip freeze`는 step summary로
갑니다. 실패한 실행은 이슈 **Newer Python versions failed**를 열거나, 이미 열려 있으면 댓글을 답니다.
통과한 실행은 그 이슈를 닫고, 취소된 실행은 보고하지 않습니다. 비용을 반으로 줄이려고 slow 연구는
뺍니다.

slow 연구를 포함한 시험 전체를 2026-12-19부터 2026-12-21까지 커밋 `00e6ab9b6`에서 Linux
x86_64(CPU 4개, 메모리 15 GB)로, 필수 Linux 부분과 같은 고정 버전과 환경으로, CI의 18개 부분을
하나씩 손으로 돌렸습니다. CPython 3.13.18(그 기계에 이미 있던 빌드)과 3.14.6(uv로 설치한
python-build-standalone 빌드)에서 돌렸고, 3.12.13(같은 출처)을 대조군으로 썼습니다. Python 버전
때문에 실패한 시험은 없었고 제품 코드는 바꾸지 않았습니다. 시험 27,741개 가운데 3.13에서
26,932개, 3.14에서 26,934개가 통과했고, 두 버전 모두 801개를 건너뛰었습니다. 798개는 CAD 작업기가
필요하고, units-batch 비교 3개는 기준 커밋이 필요해 3.12에서도 건너뜁니다. 나머지는 그 기계에서
끝나지 않았습니다. 한 부분의 프로세스가 약 14 GB까지 커져 강제 종료(exit -9)되었습니다. 그렇게
3.13에서 세 시험, 3.14에서 한 시험이 실패했고, 강제 종료된 부분을 다시 돌릴 때 다섯 시험을
더 뺐습니다. 그 시험마다 세 버전에서 하나씩 따로 돌렸습니다(최대 상주 메모리는 GNU time 값,
GB = 10^6 kB):

| 시험 | 3.12 / 3.13 / 3.14에서 따로 | 최대 메모리(GB) |
|---|---|---|
| `galerkin/test_stokes3d_minres.py::test_large_agreement` | 세 버전 모두 통과 | 9.00 / 9.00 / 9.01 |
| `galerkin/test_stokes3d_minres_exact.py::test_exact_scalar_factor` | 세 버전 모두 통과 | 3.36 / 3.36 / 3.37 |
| `galerkin/test_elasticity3d_refsol_mixed.py::test_mixed_slow[2-B1]` | 세 버전 모두 통과 | 6.61 / 6.61 / 6.61 |
| `simcase/test_open_boundary_mode_identity.py::test_v9_film_te_fraction_converges_to_one` | 세 버전 모두 통과 | 12.57 / 12.55 / 12.57 |
| `simcase/test_open_boundary_group_index.py::test_v11_group_index_of_the_leaky_film` | 세 버전 모두 통과 | 12.89 / 13.01 / 12.87 |
| `simcase/test_open_boundary_slab.py::test_v1_v2_leaky_slab_converges_to_the_analytic_pole[TE-2.85]` | 세 버전 모두 통과 | 12.53 / 12.54 / 12.56 |
| `simcase/test_open_boundary_slab.py::test_v1_v2_leaky_slab_converges_to_the_analytic_pole[TM-2.06]` | 세 버전 모두 통과 | 12.59 / 12.56 / 12.60 |
| `simcase/test_flow3d.py::test_f3_stokes_duct_converges_at_h_eighth_mm` | 3.12를 포함한 세 버전 모두 강제 종료 | 종료 시 13.94 |

그래서 3.13과 3.14의 전체 시험은 통과로 기록하지 않습니다. slow 연구 하나가 15 GB 기계에서는 어느
버전으로도 끝나지 않았습니다. 두 버전 모두 제품 코드에서 나온 DeprecationWarning은 없었습니다.
분류자는 두 버전에서 전체 시험이 통과할 때까지 3.12만 두었습니다([아래](#새-python에서-전체-시험수동)). Linux·macOS·Windows에 cp313 / cp314
휠이 있는 첫 릴리스는 numpy 2.1.0 / 2.3.2, scipy 1.14.1 / 1.16.1, shapely 2.0.6 / 2.1.2, matplotlib
3.9.2 / 3.10.5, pyamg 5.2.1 / 5.4.0, PyYAML 6.0.2 / 6.0.3입니다. Linux 고정 목록의 모든 버전에 두 휠이
다 있고(PyTorch CPU 인덱스의 torch 2.14.1+cpu 포함), meshloom 커널은 3.12 이상용 abi3 휠 하나입니다.

### 새 Python에서 전체 시험(수동)

`Full suite on newer Pythons (manual)` 워크플로(`.github/workflows/python-full-suite.yml`)는
slow 연구를 포함한 소스 시험 전체를, 필수 job이 3.12에서 돌리는 방식 그대로 CPython 3.13.18과
3.14.6에서 돌립니다. 18개 부분(`--shard k/18`)을 표준 `ubuntu-24.04` 러너마다 한 부분씩 돌리고,
같은 고정 버전과 고정 RII 데이터베이스를 쓰며 레퍼런스 도구 비교를 필수로 돌립니다. 필수 3.12
job이 같은 부분을 같은 종류의 러너에서 돌리므로 부분마다 필요한 메모리가 거기에 들어갑니다. 위의
컨테이너에는 그만한 메모리가 없었습니다.

수동 실행에서만 돌아갑니다. 일정도, push나 PR 트리거도 없고, 자체 동시성 그룹
(`python-full-suite`, 취소 없음)을 씁니다. 필수 검사 `tests`에 들어가지 않습니다. `control` 입력
(기본값 켜짐)은 필수 job의 버전인 Python 3.12.14도 함께 돌려, 3.13이나 3.14의 실패를 러너나
커밋 때문에 3.12에서도 나는 실패와 구별하게 합니다. CAD 작업기는 빌드하지 않으므로 그것이 필요한
시험은 건너뜁니다. 이름으로 고르거나 빼는 시험은 없습니다. 각 부분은 120분에 멈춥니다.

부분마다 `python-full-<python>-<k>-of-18` 아티팩트에 담기는 것:
- JUnit 파일;
- 전체 로그. 버퍼 없이 써서 강제 종료된 부분의 로그는 실행 중이던 시험에서 끝납니다;
- 기계 정보(`lscpu`, `nproc --all`, `/proc/meminfo`, `uname -a`, `tools/report_numeric_runtime.py`);
- `pip freeze`.

step summary에는 CPU, 메모리, pytest 집계가 나옵니다.

기록한 실행. 둘 다 전체 선택(slow 연구 포함)이며 3.12 대조를 함께 돌렸습니다.

| 실행 | 커밋 | 3.12.14 | 3.13.18 | 3.14.6 | 판정 |
|---|---|---|---|---|---|
| 50966776324 | `6d1eb8ba3` | 28,575 통과, 0 실패, 814 건너뜀 | 28,571 통과, 4 실패, 814 건너뜀 | 28,571 통과, 4 실패, 814 건너뜀 | 3.13과 3.14에서 **등록, 미충족** |
| 51015263265 (2026-12-22) | `3884e2ac4` | 29,004 통과, 0 실패, 814 건너뜀 | 29,004 통과, 0 실패, 814 건너뜀 | 29,004 통과, 0 실패, 814 건너뜀 | 두 버전 모두 충족 |

첫 실행에서 새 버전마다 난 네 실패는 AppendedData 구역이 있는 VTU 파일을 meshio로 직접 읽은 값이었습니다. CPython
3.13.13과 3.14.4부터 meshio 5.3.5는 그 파일을 읽지 못하며(gh-145264), 3.12에서는 통과합니다. 그 판독값을 CPython 3.12에서
만든 저장값으로 바꿨고([simcase 개요](packages/simcase/overview.md)), 두 번째 실행은 통과했습니다. 두 실행 모두 814개 건너뜀은
세 버전에서 같은 시험, 같은 이유이며, CAD 작업기가 필요한 시험이 여기에 들어갑니다. 강제 종료되거나 제한에 걸린 부분은
없었고, 가장 긴 부분은 82분이었습니다(4 CPU, 16 GB 메모리의 표준 `ubuntu-24.04` 러너). DeprecationWarning은 scikit-fem에서만
나왔고 3.12에서도 같습니다. 이 기록에 따라 아홉 배포판이 3.13과 3.14 분류자를 적습니다. 확인한 것은 Linux x86_64의 시험
전체이며, macOS와 Windows의 3.13과 3.14는 시험하지 않았습니다.

### macOS·Windows의 CAD

`CAD on macOS and Windows` 워크플로(`.github/workflows/cad-platforms.yml`)는
`macos-15`(arm64)와 `windows-2022`에서 고정된 SolidCraft 커밋으로
`tools/studio_cad/build.py`를 실행해 선택 기능인 Studio CAD 작업기를 빌드하고, 그 OS에서 CAD
시험 221개를 돌립니다. 그 가운데는 정상 열 실행과 저장 후 다시 열기(4단계 `H2`·`B4`), 정상 줄 열
실행(6a단계 `EJ2`), 탄성·열탄성 실행(6b단계 `EL1`·`TE2`), STEP 왕복과 문서 저장(5a단계
`R2`·`V2`), 전기 훑기와 MSH 내보내기(6c단계 `SW8`·`EX1`), replay 시간 사례 `X3t`(NIST CTC-05를 h 8 mm로 메시용 replay해 절대 16.75 s 안,
7c단계)와 `LM5`(F = 400 모델), 7c단계 접촉 사례
`test_cad_stage7c_contacts.py`(RC1–RC13b, 시험 21개), 납작한 사면체 제거 `test_studio_cad_flat.py`(시험 18개, 하나는 비트 단위 비교), 7d단계 전달 사례 `test_cad_transfer_runner.py`의
`TR1`·`TR3a`·`TR6`·`TR7`·`TR8`(보간, 보존 투영, 한도 안에서 원천 메시 밖에 있는 절점, `CAD_TRANSFER` 거부, 버전 14
기록과 비트 단위로 같음), `test_studio_cad_broken_files.py`의 깨진 STEP·IGES 파일 172개(시험 4개, Linux에서
기록한 답과 비교), 가져오기의 단위와 크기 시험(`test_studio_cad_step_units.py` 18개,
`test_studio_cad_import_extent.py` 5개), CAD 실행과 취소(`test_studio_cad_runs.py` 33개, 메셔와 각 풀이가 바로 끝나고
다음 실행이 시작됨), 크기를 준 면까지의 가지치기한 거리(`test_studio_cad_near.py` 16개, 비트 단위 비교), 실행의
`stiff_cells`(`test_studio_cad_stiff_cells.py` 7개), 그리고 `studio_cad_worker_v8.cjs`가 있습니다. 사례가 건너뛰어지거나 없으면 작업이
실패합니다. 수동 실행과, 작업기·Studio 서버·meshloom·CAD 사례를 바꾸는 `main` 푸시에서
돕니다. 카나리처럼 필수 `tests` 검사에 들어가지 **않고** 동시성 그룹도 없어 main 검증
대기열은 그대로입니다. `validate.yml`은 여전히 Ubuntu에서만 작업기를 빌드하고 CAD 사례를
돌립니다. 두 워크플로 모두 작업기 바로 뒤에 작업기의 Rust 단위 시험(`build.py --test`)을 빌드해
돌립니다. `validate.yml`에서는 캐시 키가 같은 소스를 덮으므로 작업기를 다시 빌드할 때만 돌립니다. 그때는
고정된 SolidCraft checkout과 그 빌드를, `tools/studio_cad/build.py`가 부르는 cargo 명령(리비전, 잠금 파일, 인자, 도구 판)을
키로 하는 둘째 캐시에서 다시 쓰므로, 그 명령이 바뀌지 않았으면 작업기 자신의 소스만 컴파일합니다.

## 결과 읽기

각 job은 실패해도 artifact를 올립니다.

- Linux: 부분 `checks`, `distributions`, `studio`마다 `distributions-and-test-results-<part>`. 사전 검사 묶음별 JUnit XML, 배포물 체크섬과 보고서,
  `numeric-runtime.json`이 든 `.validation/` 디렉터리입니다.
- 소스 시험: 부분마다 `source-tests-<k>-of-25`와 `source-tests-cad-<k>-of-3`(pull request에서는 `-of-30`과 `-of-6`). `source-tests-<k>.xml`(pull request에서는 둘씩, 60과 12까지 번호를 매김), 가장 적게 남은 메모리, 교차 검사 기록,
  `numeric-runtime.json`이 든 `.validation/` 디렉터리입니다.
- 설치 시험: 부분마다 `installed-test-results-<k>-of-28`. 빌드한 배포물, `installed-tests.xml`,
  `shard.json`, `installed-origins.json`, `suite-file-hashes.json`, 라이선스 보고서, 교차 검사
  기록이 든 `.validation/` 디렉터리입니다.
- 설치 플랫폼: OS와 shard(`workspace`, `optical-contexts`, `consumers`)마다 `installed-packages-<os>-<shard>-<run_id>`. 모든 명령의 종료 코드와 로그,
  환경 정보, 체크섬, 설치 위치, JUnit XML, `numeric-runtime.json`이 들어 있습니다.
- 단위 배치 동등성(수동 실행 전용): `units-batch-equivalence-<os>-<run_id>`. 비교
  보고서(문서와 배열마다의 SHA-256 표와 적용한 규칙 항목), 문서 목록, 양쪽 기록의 manifest가
  들어 있습니다.

일부 단계는 통과한 시험의 stdout도 JUnit `system-out`에 남깁니다
(`-o junit_logging=all -o junit_log_passing_tests=true`). 통과한 시험이 출력한 수치
진단을 보존하기 위해서입니다.

설정되어 있다는 것은 근거가 아닙니다. 어떤 커밋이 통과했다고 말하기 전에 그 커밋
자신의 실행, 개수, 건너뜀, artifact를 확인합니다. 한 OS의 결과는 다른 OS에 대해 아무것도
말해 주지 않습니다.

## 수치 재현성

호스트 러너는 매번 새로 만든 가상 머신이라 실행마다 CPU 기종이 바뀝니다. numpy에
포함된 OpenBLAS는 CPU를 보고 커널을 고르므로, 같은 커밋·고정 버전·시드에 스레드를
하나로 해도 마지막 비트가 달라질 수 있습니다.

- `tools/report_numeric_runtime.py`가 job마다 CPU 기종, OpenBLAS 커널,
  `numpy.show_runtime()`을 기록합니다(`numeric-runtime.json`). macOS arm64는
  Accelerate를 쓰므로 OpenBLAS 커널이 표시되지 않습니다.
- `blas-kernels`는 `OPENBLAS_CORETYPE=Haswell`(AVX2, AMD Zen에서도 쓰는 커널)과
  `Sandybridge`(AVX)를 강제합니다. 먼저 강제한 커널이 실제로 쓰이는지 확인하므로,
  다른 커널로 넘어가 조용히 통과할 수 없습니다. 이 job은 `OPENBLAS_L2_SIZE=2048`도
  설정합니다. 그러지 않으면 OpenBLAS 0.3.34가 AVX-512 AMD 러너(Zen 4/5)에서 커널을
  강제해도 GEMM 블로킹을 키워 Haswell 커널이 죽습니다
  ([OpenMathLib/OpenBLAS#6021](https://github.com/OpenMathLib/OpenBLAS/issues/6021)).
  pull request에서는 Haswell job이 빠른 시험을 4분쯤 더 돌립니다. `tools/shards/kernel_tests.py`가
  바뀐 시험 파일을 먼저, 그다음 바뀐 모듈과 이름이 맞거나 그것을 import하는 파일을 빨리 끝나는
  것부터 고릅니다. 새 시험 파일은 시간표에 없어서 고를 때 짐작한 것보다 오래 걸릴 수 있습니다. 그래서 7분이
  지나면 거기서는 시험을 새로 시작하지 않습니다(`--stop-after`). 남긴 파일은 로그가 알려 주며, 소스 조각들이
  모두 돌립니다. 2026-12-23의 실행 여덟 개에서 시험 job의 26 %가 Haswell을, 나머지가 SkylakeX를
  받았으므로 시험이 어느 쪽을 만나는지는 우연입니다.
  고정한 numpy에 수정된 OpenBLAS가 들어오면 L2 설정을 지웁니다
  ([#78](https://github.com/fieldalgo/openphysics/issues/78)). 로컬 재현:

  ```bash
  OPENBLAS_CORETYPE=Sandybridge python -m pytest -q -m "not slow" <test files>
  ```

시험은 마지막 비트 반올림에 기대지 않게 씁니다. 반올림 오차보다 충분히 큰 명시적
허용치로 비교하고, 반올림이 닿을 수 있는 경계에서 정확히 비교하지 않습니다.
정확한 비교는 한 기계에서 같은 코드에 같은 입력이 들어간다는 데서 나올 때만 타당합니다.
`tests/simcase/test_length_canonical.py`(nm, um, m 문서가 메시 생성기에 같은 입력을 줌)가
그 예이며, 근거를 시험에 적습니다.

## 배포(PyPI)

`Release` 워크플로(`.github/workflows/release.yml`)는 GitHub 릴리스가 게시되면 배포판 열 개를 PyPI에 올립니다.
`packages/` 아래 아홉 개와 Studio CAD 작업기(`openphysics-cad-worker`, 휠만)입니다. `pip install openphysics`는 그중 여덟
개를 설치하고, `pip install "openphysics[cad]"`가 3D 메셔 `meshloom`과 CAD 작업기를 더합니다. 태그만 push해서는 아무것도
올라가지 않고, 검증 워크플로가 이 워크플로를 시작하지도 않습니다. 작업은 순서대로 돕니다.

1. **gate**: 릴리스 커밋에서 main push나 수동 실행의 `validate.yml`이 이미 성공했는지 봅니다. pull request
   실행은 시험을 빼고 돌므로 세지 않습니다. 시험을 다시 돌리지는
   않습니다. 그 전에 릴리스를 게시하면 여기서 실패하고 아무것도 올리지 않습니다. 검증이
   성공한 뒤 워크플로를 다시 실행하세요.
2. **build**: `tools/check_release_version.py --tag <tag>`, 이어서
   `OPENPHYSICS_DOCS_REF`를 그 태그로 두고 `tools/check_distributions.py --build-only`(워크플로가 모든 job에 이 값을
   두므로 CAD 작업기의 `Repository` URL도 태그를 가리킵니다).
   **kernel**과 **worker**: meshloom의 플랫폼 휠 다섯을 그 sdist에서, CAD 작업기의 다섯을 `tools/studio_cad/build.py`가
   고정한 리비전의 SolidCraft에서 만듭니다(manylinux 2.17 x86_64·aarch64, macOS 11 arm64·x86_64, Windows x64).
   `meshloom-wheels.yml`의 `kernel` job과 `cad-worker-wheels.yml`의 `build` job을 그대로 씁니다(달라지면
   `tools/tests/test_release_selection.py`가 실패합니다).
   **assemble**: `check_distributions.py --assemble`이 로컬 meshloom 휠을 플랫폼 휠로 바꿉니다. meshloom 휠은
   `check_wheel`, 작업기 휠은 `check_cad_worker_wheel`을 모두 통과해야 합니다. 고지·라이선스·SBOM이 체크아웃과 바이트가
   같고, SBOM은 고지의 구성 요소(Rust 표준 라이브러리 포함)를 같은 라이선스로 정확히 나열해야 합니다. twine으로도
   검사하고, `--select-release`는 릴리스 하나를 정확히 요구합니다. sdist 9, 순수 휠 8, meshloom과 작업기의 플랫폼 휠
   각각 5로 `SHA256SUMS`에 파일 27개입니다. 올리는 파일이 바로 이것입니다.
3. **install**: Linux x86_64·aarch64, macOS arm64·x86_64, Windows x86_64에서 Python 3.12와 3.15로 돌며, 제3자 의존성은
   PyPI에서 해석하고 컴파일러가 없는 컴퓨터에서처럼 휠로만 받습니다.
   - `tools/check_release_install.py --wheels`: 빌드한 휠로 `pip install openphysics`. 설치된 패키지의 smoke 검사이며
     시험 전체가 아닙니다. `meshloom`과 작업기가 설치되지 않았고, 메시가 필요할 때 simcase가 meshloom의 이름을
     밝히는지 확인합니다.
   - `tools/check_cad_wheel_install.py --wheels`: `pip install "openphysics[cad]"`. extra가 두 프로그램을 빌드한 휠에서
     가져오고, 이어서 Studio가 STEP 파일에서 열과 구조 결과까지 열여섯 단계를 거칩니다(위 CAD worker wheels 워크플로 참고).
4. **publish**: `v*` 태그만 받는 GitHub 환경 `pypi`에서 PyPI trusted publishing(OIDC, 저장한 토큰 없음)으로 올립니다.
   토큰을 요청할 수 있는 job은 이것뿐입니다. CAD 작업기를 맨 먼저 따로 올립니다. 그 프로젝트에 publisher가 없으면 PyPI가
   거부하고, 그때는 아무것도 올라가지 않은 상태입니다. 그다음 의존 대상을 먼저 올립니다. galerkin, galerkin-refsol,
   meshine, gmshio, physmat, meshloom(`openphysics[cad]`만 요구함), 다음 simcase와 sipi, 마지막으로
   `openphysics`이며, 그 전에 올린 파일을 PyPI가 모두 빌드한 SHA-256으로 내줄 때만 올립니다. 각 PyPI 프로젝트에는
   owner `fieldalgo`, repository `openphysics`, workflow `release.yml`, environment `pypi`로 publisher가 등록돼 있어야
   합니다.
5. **verify**: PyPI가 파일 27개를 빌드한 SHA-256으로, 다른 파일 없이 내줘야 하고, PyPI에서 `openphysics`와
   `openphysics[cad]`를 설치해도 같은 플랫폼에서 3단계를 다시 통과해야 합니다.
   dry run은 이 단계까지 가지 않습니다. 이미 게시한 릴리스를 다시 확인하려면 `verify_run`에 그 릴리스의 Release 실행
   ID를 넣고 손으로 실행합니다. 그 실행의 파일로 `verify`만 돌고, 아무것도 빌드하거나 올리지 않습니다. 그 실행의
   artifact가 남아 있어야 합니다(GitHub 기본 보관 기간은 90일).

**CAD 작업기를 처음 담는 릴리스 전에**: PyPI에 `openphysics-cad-worker` 프로젝트가 없으므로, 소유자가 pending publisher
(owner `fieldalgo`, repository `openphysics`, workflow `release.yml`, environment `pypi`)를 등록해 첫 업로드가 프로젝트를
만들게 해야 합니다. 나머지 아홉 프로젝트에는 publisher가 이미 등록돼 있습니다.

**릴리스가 중간에 멈췄을 때**(일부 파일이 PyPI에 올라간 뒤 업로드가 실패): 같은 실행의 실패한 job을 다시 돌려 마칩니다
(Actions → 그 실행 → Re-run failed jobs). 그 실행의 `release-distributions` artifact는 같은 바이트이고, 업로드는 PyPI에 이미
있는 파일을 건너뜁니다. 로그에 "Skipping <file> because it appears to already exist"가 남습니다. PyPI의 파일이 빌드와
다르면 `openphysics` 앞의 검사가 업로드를 멈추고 `verify`가 실패합니다. 새 실행은 파일을 다시 빌드하므로 바이트가 같다는
보장이 없어, 릴리스를 마치는 데 쓰지 않습니다.

두 프로그램의 휠이 없는 플랫폼(musllinux, Windows ARM64, 다른 아키텍처의 Linux)이나 Python 3.12 미만에서는, 의존성에
휠이 있는 한 `pip install openphysics`는 그대로 되고 `openphysics[cad]`는 실패합니다. 작업기에는 sdist가 없고("No
matching distribution found"), meshloom의 sdist는 Rust 도구 모음이 필요합니다.

손으로 실행하면(Actions → Release → Run workflow) dry run입니다. 고른 브랜치의 커밋에서
1–3단계만 돌고, 설명의 링크는 그 커밋을 가리키며, 아무것도 올리지 않습니다. 릴리스 순서:
버전 변경을 반영하고, 그 `main` 커밋의 검증을 기다리고, `main`에서 dry run을 돌린 뒤, 그
커밋에 `vX.Y.Z` 태그를 달고 그 태그로 GitHub 릴리스를 게시합니다.

각 패키지는 `packages/<name>`에서 빌드합니다. 저장소 루트는 배포물이 아니며,
`packages/openphysics`는 나머지 여덟 개 중 일곱 개를 (Studio·export·RII extra와 함께) 요구하고 `openphysics` 명령을 제공하는 메타 배포판입니다. 그 `cad` extra가 `meshloom`(같은 마이너 계열)과 CAD 작업기를 더하며, 작업기와 simcase를 정확한 버전(`openphysics-cad-worker==0.0.2`, `simcase==0.0.2`)으로 고정합니다. 다른 프로토콜로 답하는 작업기의 CAD 요청은 Studio가 모두 거부하고(`CAD_VERSION`), 프로토콜은 릴리스마다 바뀌기 때문입니다. `tools/check_release_version.py`가 두 고정을 모두 요구합니다. 패키지 하나만 빌드해
확인하려면:

```bash
python -m build --no-isolation --outdir .validation/simcase packages/simcase
python -m twine check --strict .validation/simcase/*
```

배포판 아홉 개와 CAD 작업기는 버전 하나를 함께 씁니다. 버전을 바꿀 때는 모든
`packages/<name>/pyproject.toml`과 각 import 패키지의 `__version__`, meshloom의 `Cargo.toml`을 바꾸고, 우리 배포판
사이의 의존성은 그 마이너 계열 안(0.0.2라면 `>=0.0.2,<0.1`, 0.1.x라면 `>=0.1.0,<0.2`)으로 두되 `simcase`는 내부
`physmat.kernels`와 `galerkin.kernels`를 부르므로 `physmat`과 `galerkin`을, `sipi`는 내부 `galerkin.kernels`를
부르므로 `galerkin`을 정확한 버전(`physmat==0.0.2`, `galerkin==0.0.2`)으로 고정하고,
`python tools/changelog.py --assemble`로 [변경 기록 조각](#변경-기록-조각)을 합친 뒤
[변경 기록](changelog.md)의 `[Unreleased]` 절을 `[X.Y.Z] - YYYY-MM-DD`로 바꿉니다.
릴리스에서는 `python tools/check_release_version.py --tag vX.Y.Z`가 이것을 모두 확인합니다
(`changelog.d/`에 조각이 남아 있으면 태그를 거부합니다).
또 저장소 첫 화면의 README, 패키지 README와 문서 페이지(변경 기록 제외)에 릴리스가 PyPI에 올라가지 않았다는 문구가 남아 있으면
거부합니다. 패키지 README가 그대로 PyPI 설명이 되기 때문입니다. 필수 CI처럼 `--tag` 없이
돌리면 `[Unreleased]` 절과 그 문구를 받아들입니다.
버전 변경 PR에서는 `python tools/first_release_numbers.py`를 돌려 [소개글](first-release.md)의 수를 다시 세고,
도구가 알려 주는 문장을 고칩니다. CI는 이 수를 비교하지 않습니다. 0.x에서 안정적으로
유지하는 것도 변경 기록에 있습니다.

README는 PyPI 설명으로도 쓰이지만, 링크가 패키지 디렉터리 기준 상대 경로라 PyPI에서는
깨집니다. 그래서 각 패키지의 `setup.py`는 링크를 한 리비전에 고정한 GitHub 주소로 바꾼
README 사본을 메타데이터에 저장합니다(링크는 `blob/<ref>/…`, 이미지는 raw 파일).
`README.md` 자체는 바뀌지 않습니다. 리비전은 `OPENPHYSICS_DOCS_REF`가 있으면 그 값,
없으면 checkout의 커밋입니다. 릴리스 때는 push할 태그로 빌드해야 설명이 릴리스된 파일을
가리킵니다.

```bash
OPENPHYSICS_DOCS_REF=v0.2.0 python -m build --no-isolation --outdir .validation/simcase packages/simcase
```

풀어 놓은 sdist에서 만드는 wheel은 sdist의 설명을 그대로 씁니다.
`tools/tests/test_readme_links.py`는 여덟 `setup.py`가 같은지, 패키지 설명에 상대 링크가 남지
않았는지 검사합니다. `meshloom`은 `setup.py`를 실행하지 않는 maturin으로 빌드하므로 README에
절대 링크만 쓰며, 같은 시험이 이를 확인합니다.

### 변경 기록 조각

변경은 `CHANGELOG.md`를 직접 고치지 않습니다. 커밋마다 변경 기록 항목을 조각 하나,
`changelog.d/<slug>.md`로 담아서 동시에 열린 PR이 `[Unreleased]` 맨 위에서 충돌하지 않게 합니다.
slug는 영문 소문자·숫자·하이픈으로 된 짧은 이름입니다(PR 번호는 필요 없습니다). `#` 제목은
Keep a Changelog 분류 하나(`Added`, `Changed`, `Deprecated`, `Removed`, `Fixed`, `Security`)이고,
두 절에는 [영어 변경 기록](../../../../CHANGELOG.md)과 [한국어 변경 기록](changelog.md)에 들어갈
그대로의 영어·한국어 항목을 쓰며, 링크는 그 페이지 기준 상대 경로입니다:

```markdown
# Fixed

## English

- `galerkin`: what changed and why, with the checks. [Shape derivatives](docs/packages/galerkin/shape_derivative.md).

## 한국어

- `galerkin`: 바뀐 내용과 이유, 검사. [형상 미분](packages/galerkin/shape_derivative.md).
```

`python tools/changelog.py --check`(CI에서 실행)가 이름, 분류, 두 절, 링크를 확인합니다.
버전 변경 PR은 `python tools/changelog.py --assemble`을 돌립니다. 이 명령은 분류마다 항목을
slug 순서로 두 페이지 `[Unreleased]`의 해당 `###` 하위 절 맨 위에 넣고(하위 절이 없으면 만들고)
조각을 지웁니다. `[Unreleased]`에 이미 있는 줄은 첫 `###` 하위 절 위에 분류 없이 놓인 항목을
포함해 그 자리에 그대로 둡니다. `changelog.d/`에는 조각만 둡니다.

## 저장값 시험 지원

`tests/_support/`는 배포하지 않는 모듈만 담습니다(하위 폴더 없음). 루트 pytest `pythonpath`로
[저장값 로더](stored-reference-values.md)를 찾으며 `tests/conftest.py`는 만들지 않습니다.
설치 시험은 루트 설정과 지원 모듈을 함께 복사하므로 도구 설치 없이 동일하게 검증합니다.

<a id="reference-import-checks"></a>

## 레퍼런스 import 검사

`tools/check_reference_zones.py`는 `git ls-files -z` 경로만 검사합니다. 새 파일은
검사 전에 stage해야 하며 추적하지 않는 가상환경은 제외됩니다. 모든 추적 `.py`는
packages·examples·tools·tests·studies·benchmarks 중 하나에 속해야 합니다.
모든 conftest와 시험 도우미는 항상 불러오는 구역이며 `test_*.py`/`*_test.py`만
시험 모듈입니다. 저장값 생성기는 `tests/<import>/reference_values/<tool>/generate_*.py`입니다.

import 문, 리터럴 `__import__`·`importlib.import_module`·`pytest.importorskip`·
`require_tool` 및 import 별칭을 인식합니다. 모듈 수준 try/if/class, 함수 기본값과
데코레이터는 즉시 실행입니다. 함수 본문과 정확한 `if __name__ == "__main__":` 본문은
늦은 실행으로 봅니다. 기본 로드 파일은 비허용형 도구를 즉시 불러오는 모듈을
즉시 import할 수 없습니다(저장소 루트·호출 파일 폴더에서 한 단계 해석).
각 레퍼런스 사용 파일은 목록의 `reference.imported_by` glob과 일치해야 합니다.

예를 들어 등록된 시험은 fixture 안에서 `require_tool("scikit-fem")`을 호출할 수
있습니다. 향후 제한 도구도 같은 늦은 호출을 따라야 하며 공용 fixture 모듈 또는
모듈 수준 try에 import를 넣으면 실패합니다. 검사기가 새 도구를 설치하지는 않습니다.
리터럴 구문 검사이므로 동적 이름 생성·별칭 재대입·함수 호출 실행·한 단계보다 긴
간접 연결은 해석하지 않으며 수동 검토가 필요합니다. 설치된 솔버 소스는 읽지 않습니다.

비시험 의존성·extra는 자사 패키지 의존 경로를 통해 시험 extra나 레퍼런스 도구에
도달할 수 없습니다. 비허용형 레퍼런스는 시험 extra를 포함한 모든 배포 의존성에서
금지됩니다. 환경 marker는 지원 환경 중 하나에서 도달 가능하다고 보수적으로 봅니다.
제3자 전이 의존 라이선스는 설치 메타데이터 검사로 계속 확인합니다. 메타 배포판은
Gmsh에 도달할 수 없습니다. 이 정적 검사는 Linux 소스 CI에서 필수이며 플랫폼 설치
job의 기존 라이선스 스캔 실행 조건은 유지됩니다.

이는 소스 정책 API이며 물리 솔버 API가 아니므로 물리 단위·경계조건은 없습니다.
저장 수치 단위와 비교 경계는 [저장 레퍼런스 값](stored-reference-values.md)을 따릅니다.
