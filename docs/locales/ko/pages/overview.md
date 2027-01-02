# OpenPhysics

[English](../../../overview.md) | **한국어**

OpenPhysics는 열전도, 전기 전도와 줄 가열, 전자기, 구조, 음향, 압전, 유체, 전기화학을 2D,
축대칭, 3D에서 다루는 Python 유한요소 도구 모음입니다. 해석기, 메시 생성, 재료 데이터와 독립
참조 해를 한 저장소에서 제공합니다. Python API를 직접 부르거나, JSON 문서를 명령줄에서 실행하거나,
로컬 브라우저 Studio를 쓸 수 있습니다. Studio는 문서의 일부와, 열·전기·줄·구조 study를 갖는 치수 CAD
부품과 조립체를 실행합니다. 어느 기능을 어디서 쓸 수 있는지는 [해석할 수 있는 문제](#해석할-수-있는-문제)에 있습니다.

현재 개발 중인 프로젝트입니다. 기능마다 입력·출력 계약과 검증 범위를 명시하며,
이름이 범용 다중물리 완전 연성 해석기의 지원을 뜻하지는 않습니다.

## 여기서 시작: 내 도파관 해석하기

[도파관 튜토리얼](packages/simcase/waveguide_tutorial.md)
([English](../../../packages/simcase/waveguide_tutorial.md))은 제공 예제의
실리콘 strip에서 시작해 내 strip·rib·다각형 단면까지 갑니다. 유효 굴절률, 모드장,
군굴절률을 얻고, 그 값을 믿어도 되는지 알려 주는 창·메시·slab 모드 점검을 함께
익힙니다.

## 해석할 수 있는 문제

<!-- capability-summary:begin -->
- [기능 표](capabilities.md)의 **기능 152개**: 열, 전기 전도와 줄 가열, 전자기, 구조, 음향, 압전, 유체, 화학, 그리고 사용자 정의 약형식.
- Python이나 명령줄에서 실행하는 **JSON 문서 유형 128개**가 그중 118개를 다루고, 나머지 34개는 Python 엔진으로만 씁니다.
- **Studio**는 문서 유형 128개 중 69개를 실행합니다(기능 50개는 전부). CAD 작업 공간의 study는 따로 실행합니다.
- 각 행은 차원, 시간 거동, 선형성을 적고 검증이 실린 문서로 연결합니다.
- **3D 형상과 meshloom.** 구성 요소가 평평한 층 한 벌(`layers` 피처 하나)인 3D 문서에는 추가 메셔가 필요 없습니다. `layers` 없이 쓴 단순한 상자를 포함해 그 밖의 3D 형상에는 [meshloom](packages/meshloom/overview.md)이 필요하며, `pip install "openphysics[cad]"`가 함께 설치합니다. [meshloom이 필요한 예제](capabilities.md#meshloom이-필요한-3d-형상).
<!-- capability-summary:end -->

표는 코드에서 생성합니다. 등록된 문서 유형, galerkin의 공개 모듈이나 Studio 경로가
표에 없거나 검증 링크가 깨지면 CI의 `python tools/capability_table.py --check`가
실패합니다. 저장소에서 설치해 첫 열전도 모델을 돌리려면 [처음 15분](getting-started/first-15-minutes.md)을 보세요.

### 잘 되는 것

- **단위와 입력 점검.** 문서의 양은 단위와 함께 적고(길이는 `geometry.length_unit`으로) 하나의
  [단위 등록부](packages/physmat/units.md)가 SI로 바꿉니다. 문서는 풀기 전에 점검하며, 거절할 때마다 [경로와 코드](packages/simcase/overview.md#문서)를 밝힙니다.
- **기능마다의 검증.** 표의 각 행은 그 점검으로 연결됩니다. 닫힌 형태의 해, 메시 세분 연구,
  그리고 일부 3D 사례에서는 같은 메시에서 독립 해석기가 낸 같은 이산해와의 상대 차이 1e-9
  ([참조 도구 비교](reference-comparisons.md))입니다. 기능이 지키지 못한 기준은 수치와 함께
  [등록부](validation/registered-not-met.md)에 남깁니다.
- **2D와 3D의 열전도와 줄 가열**: 정상과 과도, k(T), σ(T), 대류, 표면 복사
  ([3D 정상 열전도 검증](packages/simcase/thermal_steady3d.md#검증)).
- **광 도파로 모드**: 스칼라와 전체 벡터 모드, PML과 누설 모드, 모드 추적을 하는 파장 스윕
  ([도파로 튜토리얼](packages/simcase/waveguide_tutorial.md)).
- **같은 엔진에 들어가는 세 경로**: Python, 명령줄에서 실행하는 JSON 문서, 로컬 브라우저 Studio.
  어느 기능을 어디서 쓸 수 있는지는 [표](capabilities.md)에 있습니다.

선택 extra `simcase[export]`로 저장한 결과를 ParaView용 VTU 파일로 쓸 수 있습니다
([ParaView에서 보기](packages/simcase/overview.md#paraview로-보기)).

### 현재 한계

상용 유한요소 도구와 비교하면 다음과 같습니다.

- **문제 크기.** 해석은 한 기계의 Python 프로세스 하나에서 SciPy 희소 분해와 Krylov 반복으로
  돕니다([3D 선형 풀이](packages/galerkin/elasticity3d.md#선형-풀이),
  [선택 AMG 전처리기](packages/galerkin/elasticity3d.md#선택-amg-전처리)).
  문서는 정해진 상한을 넘는 모델을 거절합니다. 예를 들어 3D 열응력은 변위 미지수 1,500,000개가
  상한입니다([한계](packages/simcase/mechanics_thermoelastic3d.md#한계)).
- **요소.** 1차 또는 2차의 삼각형과 사면체(일부 Python 풀이와 유형의 굽은 면 말고는 직선 변), 그리고 상자 격자의 육면체입니다. 1차 사면체는 굽힘과 얇은 층에서
  지나치게 뻣뻣합니다([한계](packages/simcase/mechanics_thermoelastic3d.md#한계)).
- **CAD와 메시 생성.** STEP 가져오기는 0.001 mm까지의 틈만 고치고 그 밖의 잘못된 솔리드는
  거절합니다([STEP 파일](packages/simcase/cad_support.md#step-파일)). 일부 스케치, 로프트,
  스윕 사례는 실패합니다([알려진 실패 사례](packages/simcase/cad_support.md#알려진-안-되는-경우)).
  내장 사면체 메시 생성기의 버전 1은 main `42233693`에서 판정한 대로 수용되었습니다. 그 뒤의 변경은 판정하지 않았고, 닫힌 삼각형
  표면 import는 평가하지 않았습니다([수용 기록](packages/meshloom/acceptance.md)). 그 밖의 메시 생성은 따로 설치하는 Gmsh를 씁니다.
- **재료 데이터.** physmat에는 출처가 있는 소수의 기록만 있습니다. [광학](packages/physmat/overview.md#내장-재료),
  [293.15 K의 열과 기계 물성](packages/physmat/overview.md#열기계-물성-레코드-출처-있음-29315-k),
  몇 개의 [온도 표](packages/physmat/overview.md#온도-표-출처-있음-선형-외삽-없음),
  [전기 기록](packages/physmat/overview.md#전기유전-레코드-출처-있음-상온)입니다.
  다른 재료는 값으로 입력합니다.
- **연성.** σ(T)가 있는 줄 가열, 압전, 진동음향, 다공탄성처럼 정해진 쌍은 함께 풉니다. 문서 유형에서는
  열에서 기계로 한 방향으로 차례대로 풉니다([과도 열전도→기계](packages/galerkin/transient_thermal_mechanical.md)).
  변형을 열 풀이로 되돌리는 길은 둘입니다. Python workflow의
  [간극 연성](packages/galerkin/thermal_mechanical_workflow.md#양방향-간극-연성)과 Studio CAD 연구의 연성
  열탄성([CAD 문서 14판](packages/simcase/cad_document_v14.md))입니다.
  [다중물리 문서](packages/simcase/multiphysics_document.md)는 2D 문서 유형 다섯을, 또는 3D 성분 하나의 유형 다섯을 한 메시에서 잇습니다.
  범용 연성 다중물리 해석기는 없습니다.
- **적용 범위.** 많은 기능이 JSON 문서나 Studio 화면 없이 Python 엔진으로만 있습니다.
  [표](capabilities.md)는 이를 "Python만"으로 표시합니다.
- **근거.** 검증은 닫힌 형태의 해, 다른 해석기, 메시 수렴에 대한 것입니다([검증 색인](validation/index.md)).
  예외는 [측정과 비교한 몇 건](validation/index.md#측정과-비교한-사례)이며, [실리콘 띠의 휨](packages/galerkin/public_benchmarks.md#측정-사례-20-µm-구리막을-올린-실리콘-띠의-휨)이
  그 하나입니다. 낱낱의 사례이고 체계적인 실험 검증은 아닙니다.
- **성숙도.** 패키지는 0.0.2 버전이고 Alpha로 분류됩니다([galerkin 메타데이터](../../../../packages/galerkin/pyproject.toml)).
  PyPI에서 설치하거나(`pip install openphysics`) [소스에서 설치](#소스에서-설치)합니다.

## 패키지 구성

모든 구현 소스와 문서를 이 저장소에서 제공합니다. 패키지별로 배포 이름, 버전,
의존성과 라이선스 고지를 관리합니다.

| 패키지 | 역할 |
|---|---|
| [galerkin](packages/galerkin/overview.md) | 유한요소 해석기와 장 후처리 |
| [galerkin-refsol](packages/galerkin-refsol/overview.md) | 독립 해석해와 출판된 benchmark. Python에서는 `refsol`로 import |
| [meshine](packages/meshine/overview.md) | 재료 영역의 2D 삼각형 메시와 적층 사면체 메시 |
| [meshloom](packages/meshloom/overview.md) | 정확 산술 컴파일 커널을 가진 사면체 메셔: 다면체 입력과 builder의 곡면 primitive는 main `42233693`에서 판정한 대로 수용됨(그 뒤의 변경은 판정하지 않음). 닫힌 삼각형 표면(STL 같은 입력) import는 experimental |
| [gmshio](packages/gmshio/overview.md) | 선택적 Gmsh 실행파일 연동, MSH reader와 메시 adapter |
| [physmat](packages/physmat/overview.md) | 재료 물성, 광학 분산과 Drude–Lorentz fitting |
| [simcase](packages/simcase/overview.md) | JSON 문서, 헤드리스 실행기와 선택적 로컬 Studio |
| [sipi](packages/sipi/overview.md) | 신호·전원 무결성: 준정적 PCB 전송선 단면 |

아홉 번째 배포인 [openphysics](packages/openphysics/overview.md)는 0.0.2부터 완제품입니다.
위 패키지들을 Studio와 함께 설치하고, Studio를 여는 `openphysics` 명령을 제공합니다.
`pip install openphysics`로 설치하며, [작업 공간 빠른 시작](packages/simcase/workspace_quickstart.md)이 한 단계씩
보여 줍니다. 모든 이름의 `0.0.1`은 빈 이름 예약이었습니다. 저장소 루트 자체는 설치 가능한 배포가 아닙니다.
**코드를 고치거나 이 문서들의 예제를 돌리려면 아래 소스 설치 방법을 쓰세요.**

## 소스에서 설치

CI는 Ubuntu 24.04의 CPython 3.12에서 전체 회귀 시험을 돌립니다. Linux checkout에서는
다음과 같이 설치합니다.

```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio,test]" -e packages/sipi
```

`meshloom`은 컴파일되는 Rust 커널을 빌드합니다. Rust 도구 모음(`rustup`, 버전은
`packages/meshloom/rust-toolchain.toml`에 고정)과 `maturin`이 있는 상태에서 설치하세요.
예: `python -m pip install maturin -e packages/meshloom`.

명령은 저장소 루트에서 실행하세요. `packages/` 내부에서 Python을 실행하면
같은 이름의 디렉터리가 설치된 모듈을 가릴 수 있습니다.

Gmsh는 선택 도구로 별도 설치합니다. 메시 생성에는 PATH의 `gmsh` 또는
`GMSH_EXECUTABLE`이 필요하지만, 기존 MSH 파일을 읽는 데에는 필요하지 않습니다.
내장 광학 재료는 전체 refractiveindex.info 데이터베이스를 내려받지 않아도 동작합니다.
고정된 의존성·데이터베이스 버전은 [개발 안내](development.md)를 따르세요.

## 예제 실행

제공하는 슬래브 도파로 문서를 검사하고 실행합니다.

```bash
python -m simcase validate examples/simcase/slab_te_check.json
python -m simcase run examples/simcase/slab_te_check.json -o slab_results
```

Studio에서 2D 광학 모델과 열전도 문서를 살펴볼 수 있습니다.

```bash
python -m simcase.studio --no-browser
```

`http://127.0.0.1:8765`에 접속하세요. Studio는 로컬 도구이며 인증된 다중 사용자
서비스가 아닙니다. 신뢰할 수 없는 네트워크에 노출하지 마세요. CLI 진입점은
`simcase`, `simcase-run`, `simcase-studio`이고, 문서는 형식 `"openphysics": "0.3"`이며
([문서 형식 0.3](packages/simcase/document_format.md)) 형식 0.2 문서는 이름을 밝혀 거부합니다.
명령과 Studio는 [BLAS 스레드 하나](guide/execution-paths.md#blas-스레드-수)로 시작합니다.

헤드리스 열전도 문서나 독립 Python 예제를 실행할 수도 있습니다.

```bash
python -m simcase run examples/simcase/thermal_slab.json -o thermal_results
python examples/galerkin/thermal_steady2d.py
python examples/galerkin/elasticity_traction.py
python examples/galerkin/thermoelastic_traction.py
```

다른 문서는 [`examples/simcase`](../../../../examples/simcase),
다른 스크립트는 [`examples/galerkin`](../../../../examples/galerkin)에 있습니다.

저장하는 실행마다 새 출력 디렉터리를 사용하고 저장·정리가 끝날 때까지 독점적으로
관리하세요. 적대적 파일시스템 경쟁과 원자적 rollback은 수용 범위 밖입니다.
단위는 각 계약을 따릅니다. 열전도 API는 Kelvin, 깊이당 열량은 W/m,
깊이당 기계 하중은 N/m, 깊이당 물리 탄성에너지는 J/m입니다.

## 검증과 플랫폼 지원

물리 기능은 독립 해석해, 보존 관계, 음성 대조와 메시 수렴 시험으로 확인합니다.
기능별 기준과 한계는 [문서 색인](index.md)에 연결된 각 계약·검증 문서에 있습니다.
저장소 루트에서 전체 소스 시험을 실행하세요.

```bash
python -m pytest -q
```

| 범위 | 플랫폼 | 확인하는 것 |
|---|---|---|
| 전체 소스 회귀 | Linux, Python 3.12 | 전체 소스 시험, Studio JavaScript 검사, 아홉 배포의 build·설치, 강제한 두 BLAS kernel에서 수치에 민감한 시험 |
| 설치 패키지 수용 | Linux·macOS·Windows, Python 3.12 | Linux: sdist에서 만든 아홉 wheel을 extra와 함께 checkout 밖에 설치하고 Python 시험 전체를 실행. 각 OS: 여덟 구현 sdist를 wheel로 만들어 새 환경에서 패키지 바이트, 포함 자산, 공개 API·CLI·저장 동작, 열 저장/I-O 견고성 시험 |

설치 수용 검사는 macOS나 Windows 전체 회귀 시험이 아닙니다. 패키지 metadata는
Python 3.12 이상을 요구하고 필수 CI는 Python 3.12만 시험합니다(주 1회 보고 전용 실행이 slow가 아닌 시험을
3.13과 3.14에서 돌리며, 시험 전체는 Linux x86_64에서 두 버전 모두 한 번 통과했습니다. macOS와 Windows는 두 버전에서 시험하지
않았습니다). `OS Independent` 분류와
`py3-none-any` wheel은 metadata이며 검증된 플랫폼 목록이 아닙니다. meshloom의 컴파일
wheel은 manylinux 2.17 x86_64·aarch64, macOS 11 x86_64·arm64, Windows x64용으로 만들며, CI는 자기
러너에 맞는 것만 설치해 시험합니다. 커밋별 결과는
GitHub Actions의 필수 검사 `tests`에서 확인하세요. 검사와 명령은
[개발 안내](development.md)에 있습니다.

## 문서

| 문서 | 내용 |
|---|---|
| [문서 색인](index.md) | 모든 기능 계약과 검증 보고, 영어·한국어 |
| [구조도](architecture.md) | 패키지 관계와 진입점 |
| [개발 안내](development.md) | 개발 환경, 저장소 구성, 검사, CI와 결과 |
| [자산 출처](assets.md) | 포함된 그림, fixture와 데이터의 출처 |

## 기여와 보안

변경, 버그 보고와 질문은 [기여 안내](contributing.md), 비공개 취약점 신고는
[보안 안내](security.md)를 따르세요. 기본 브랜치 `main`에는 검토한 변경을 반영하며,
기능 브랜치에는 검증하지 않은 작업이 있을 수 있습니다.

## 라이선스

자체 코드와 문서는 **[Apache-2.0](../../../../LICENSE)**입니다.
[NOTICE](../../../../NOTICE)와 각 패키지 고지에 제3자 조건을 보존합니다. 포함된
refractiveindex.info 광학 데이터는 CC0 1.0이고 Gmsh는 자체 라이선스로 별도 설치합니다.
이 저장소의 라이선스가 의존성의 라이선스를 대체하지 않습니다.

모든 의존성, 외부 프로그램, 데이터, 출판 자료의 라이선스와 쓰는 방식은
[제3자 소프트웨어](third-party.md)에 있습니다.

[2D 정상 전기전도 Python API](packages/galerkin/electric_steady2d.md)는 영역별 전기전도도, 전압·전류·절연 경계, Neumann 기준 전위, V/E/J와 요소별 Joule 발열을 지원합니다. 균질 직사각형의 [JSON/CLI](packages/simcase/electric_joule.md)를 지원하며 Studio는 제외합니다.

[온도 의존 양방향 Joule heating API](packages/galerkin/temperature_joule_heating.md)

전기전도·상수/온도 의존 Joule heating: [JSON/CLI 계약·예제](packages/simcase/electric_joule.md).
