# Python·JSON/CLI·Studio 실행 경로 선택

[English](../../../../guide/execution-paths.md) | **한국어**

[문서 홈](../index.md)

먼저 물리 문제와 필요한 제어 항목을 정합니다. OpenPhysics 인터페이스는 엔진을
공유하지만 노출하는 기능이 같지는 않습니다.

| 경로 | 선택할 상황 | 범위 |
|---|---|---|
| Python 패키지 API 직접 호출 | 역학·명시적 열 → 역학 연성·세부 수치 제어가 필요할 때 | 지원되는 메시·계수·경계 객체를 직접 조합 |
| Python `Document` + `run` | 지원되는 simcase 모델을 Python으로 자동화할 때 | JSON/CLI와 같은 문서 계약 사용 |
| JSON/CLI | 재현 가능한 모델 검증·일괄 실행·결과 저장이 필요할 때 | 문서당 지원되는 물리 항목 하나이며, 임의 다중물리 그래프는 아님 |
| 기존 Studio `/` | 2D 광학 또는 직사각형이거나 재료 영역이 있는 정상/과도 열 모델을 브라우저에서 편집할 때 | 공동·전기/Joule·역학 편집기 없음; 재료 영역이 있는 열 문서는 Studio 영역 한도 안에서만 |
| 실험적 workspace `/workspace` | 제한된 광학 워크플로와 세션 노트북을 사용할 때, 또는 JSON 없이 정상 열전도 판을 풀 때 | 고정 광학 어댑터; 결과가 탭 안에만 남는 균질 직사각형 열 판 하나; 열 → 광 모드 결합 모델(Run 한 번, 결과는 탭에) |

## 물리 문제에 맞는 경로 찾기

[지원 문서 표](../packages/simcase/overview.md#지원하는-문서)에서 JSON/CLI의
도파로·직사각형 공동·영역별 재료를 포함한 직사각형 정상/과도 열·지원되는 전기/Joule
모델을 확인합니다. 경계조건·study·계수 제한은 각 모델 계약에 정의되어 있습니다.
Python 엔진에 기능이 있다고 JSON 필드나 Studio 제어 항목이 자동으로 생기지는 않습니다.

열 → 열탄성에는 [Python 역학 직접 호출](../packages/galerkin/thermal_mechanical_workflow.md)을
사용합니다. 명시적 비선형 제어는
[온도 의존 Joule 튜토리얼](../packages/galerkin/temperature_joule_tutorial.md)을 따릅니다.
다중 재료 열 모델을 headless로 실행하려면
[두 재료 벽](../packages/simcase/layered_wall_tutorial.md)부터 시작하세요.

## 문서 검증과 실행

[simcase 설치](../packages/simcase/overview.md) 후 저장소 루트에서 제공된 벽 모델을
실행합니다.

```sh
python -m simcase validate examples/simcase/layered_wall.json
python -m simcase run examples/simcase/layered_wall.json -o out/wall-cli
```

새 디렉터리나 빈 출력 디렉터리를 사용하세요. 문서 검증은 문서 규칙을 검사하며,
메시 수렴·보존·물리적 타당성을 입증하지는 않습니다.
[저장 결과](../results/saved-results.md)를 확인하고 해당
[수렴 검사](../validation/convergence.md)를 수행합니다.

## BLAS 스레드 수

`simcase`와 `simcase-run` 명령, `python -m simcase`, Studio(`simcase-studio`,
`python -m simcase.studio`, `openphysics`)는 BLAS 스레드 하나로 시작합니다. 이들이
띄우는 프로세스와 MCP 서버의 실행도 같습니다. 다른 작업으로 바쁜 컴퓨터에서는 희소
행렬 직접 풀이의 스레드들이 서로를 기다리기 때문입니다. 직접 쓴 Python 프로그램에서
`import simcase`를 하면 아무것도 바뀌지 않습니다. 거기서도 하나로 정하려면 NumPy를
읽기 전에 `simcase.limit_blas_threads()`를 부릅니다.

4코어 Linux 컴퓨터 한 대에서, 한가할 때와 다른 계산 셋이 함께 돌 때 세 번씩 쟀습니다.
다른 운영체제와 코어가 더 많은 컴퓨터에서는 재지 않았습니다.

| 문제 | 한가함, 1스레드 | 한가함, 4스레드 | 바쁨, 1스레드 | 바쁨, 4스레드 |
|---|---|---|---|---|
| 전자기 구동, 직접 풀이 | 13~17초 | 17~18초 | 20~46초 | 300초 초과(한 번) |
| 판 두 장의 탄성, 직접 풀이 | 7~8초 | 10초 | 24~26초 | 161~215초 |
| 3D 덕트 유동, 직접 풀이 | 54~58초 | 59~61초 | 120~158초 | 112~152초 |
| 받침대의 진동 모드 | 4~5초 | 5초 | 10~12초 | 12~13초 |
| 공동 모드 | 10~11초 | 11초 | 12~25초 | 28~39초 |

**손해.** 한가한 컴퓨터에서 크기 한도에 가까운 직접 풀이는 스레드 하나일 때 20~40 %
느립니다. 전자기 구동 모델 하나가 61~63초 걸렸고, 스레드 둘로는 44~52초였습니다.
이런 모델에서는 스레드 수를 직접 정합니다.

```sh
OPENBLAS_NUM_THREADS=4 python -m simcase run model.json -o out/model
```

PowerShell에서는 먼저 `$env:OPENBLAS_NUM_THREADS = "4"`를 실행합니다. 환경에
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`,
`VECLIB_MAXIMUM_THREADS` 가운데 하나라도 있으면 OpenPhysics는 아무것도 바꾸지
않습니다. 스레드 수가 다르면 결과의 마지막 자릿수가 다를 수 있습니다. 주파수가 같은
모드들은 같은 모드들의 다른 조합으로 나올 수 있습니다.

## 브라우저 워크플로 구분하기

기존 Studio와 실험적 workspace는 `simcase-studio`가 제공하지만 저장 파일의 계약이
다릅니다. 기존 편집기는 지원되는 simcase 모델 문서를 사용합니다. Workspace의
입력/세션 JSON은 별도 형식이며, 결과가 담길 수 있는 세션 파일은 headless solver
문서가 아닙니다. 고정 창, 파장·재료 범위, 열 판, 내보내기·복원 제한은
[workspace 가이드](../packages/simcase/workspace.md)를 따릅니다.

workspace의 Heated silicon waveguide는 한 메시에서 정상 열 → 광 모드를 실행합니다. 다른 결합과 다중물리 스윕은 그곳에서 실행하지 않습니다. 어댑터
범위 밖의 제어가 필요하면 지원되는 문서나 Python 워크플로를 사용하세요. 내보낸
이미지와 함께 모델·실행 설정을 보관합니다. 이미지만으로는 계산을 재현할 수 없습니다.
