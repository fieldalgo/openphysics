# OpenPhysics

[English](../../../overview.md) | **한국어**

OpenPhysics는 전자기장, 열전도와 고체역학을 위한 Python 시뮬레이션 도구 모음입니다.
유한요소 해석기, 메시 생성, 재료 모델과 독립 해석해를 한 저장소에서 제공합니다.
Python API를 직접 호출하거나, 지원하는 모델을 JSON으로 실행하거나, 로컬 브라우저 Studio를
쓸 수 있습니다. Studio는 2D 광학·열전도·Joule 문서, 열전도·Joule heating·열응력을 실행하는 3D 모델,
그리고 열·전기·Joule·구조 study를 갖는 치수 CAD 부품과 조립체를 다룹니다.

현재 개발 중인 프로젝트입니다. 기능마다 입력·출력 계약과 검증 범위를 명시하며,
이름이 범용 다중물리 완전 연성 해석기의 지원을 뜻하지는 않습니다.

## 여기서 시작: 내 도파관 해석하기

[도파관 튜토리얼](packages/simcase/waveguide_tutorial.md)
([English](../../../packages/simcase/waveguide_tutorial.md))은 제공 예제의
실리콘 strip에서 시작해 내 strip·rib·다각형 단면까지 갑니다. 유효 굴절률, 모드장,
군굴절률을 얻고, 그 값을 믿어도 되는지 알려 주는 창·메시·slab 모드 점검을 함께
익힙니다.

## 해석할 수 있는 문제

| 분야 | 구현 범위 | 안내 |
|---|---|---|
| 전자기 | 2D 스칼라·전체 벡터 도파 모드, 복소 장과 모드 추적을 유지하는 분리 가능한 모드의 파장 sweep | [모델 실행기](packages/simcase/overview.md), [벡터 신뢰성](packages/galerkin/eigenspace_reliability.md) |
| 정전기와 산란 | Python API를 통한 2D 정전 퍼텐셜과 주파수 영역 Helmholtz 산란, 1차 흡수 경계 또는 원통 PML | [galerkin](packages/galerkin/overview.md), [마일스톤 검증](packages/galerkin/milestone_validation.md) |
| 3D 공동 | Python API 또는 단일 JSON study를 통한 직육면체 공동 고유모드: 진공 PEC, 또는 손실 직육면체 재료와 도체 벽(복소 주파수와 Q) | [공동 API](packages/galerkin/cavity_solver.md), [재료 공동](packages/galerkin/material_cavity.md), [JSON 계약](packages/simcase/cavity3d.md) |
| 열전도 | 정상·등방 2D 열전도, Dirichlet·처방 열유속·Robin 경계, 변별 상수 경계 데이터를 받는 직사각형 헤드리스 JSON 경로와 전용 Studio 화면 | [열전도 API](packages/galerkin/thermal_steady2d.md), [열유속·Robin](packages/galerkin/thermal_flux_robin.md), [열전도 JSON](packages/simcase/thermal_steady2d.md), [경계조건 JSON](packages/simcase/thermal_steady_boundary2d.md), [Studio](packages/simcase/thermal_studio.md) |
| 과도 열전도 | 2D Python 엔진과 직사각형 headless JSON/API/CLI/save, 고정 P1·일관 질량·후진 Euler, 상수 등방 물성·명시 시간·표본 Dirichlet/단열, 전용 Studio 시간·장·이력 화면 | [과도 열전도](packages/galerkin/transient_heat.md), [문서](packages/simcase/thermal_transient2d.md), [검증](packages/galerkin/transient_heat_validation.md), [Studio](packages/simcase/thermal_transient_studio.md) |
| 재료 영역 | Python에서 정상·과도 열전도, 탄성, 열팽창, 두 열전도→기계 workflow에 쓰는 2D 메시 이름 영역별 상수·등방 재료, 배경 위에 도형을 놓는 정상·과도 열전도 JSON 문서 | [영역 재료](packages/galerkin/multimaterial.md), [영역 문서](packages/simcase/thermal_regions2d.md) |
| 고체역학 | 정적 2D 선형탄성, 평면응력·평면변형률, 전역 Cartesian 경계 표면하중; 변별 변위 성분·변 표면하중·상수 체적력을 쓰는 headless 직사각형 JSON 문서 | [탄성](packages/galerkin/elasticity2d.md), [표면하중](packages/galerkin/elasticity_traction.md), [JSON 계약](packages/simcase/mechanics2d.md) |
| 열팽창 | 처방 절점 온도장의 기계해석, 선택적 전체 표면하중, 명시적인 동일 메시 정상 열전도→기계 workflow; 정상 열전도 후 열응력을 푸는 headless 직사각형 JSON 문서 | [처방 온도](packages/galerkin/prescribed_temperature_thermoelasticity.md), [전체 표면하중](packages/galerkin/thermoelastic_traction.md), [workflow](packages/galerkin/thermal_mechanical_workflow.md), [JSON 계약](packages/simcase/mechanics2d.md) |
| Joule heating | 온도독립 또는 온도의존 전기전도도, 요소별 발열 전달과 열 에너지 수지를 검증하는 같은 메시의 명시적 정상 전기→열 Python workflow | [Joule workflow](packages/galerkin/joule_heating.md) |
| 과도 열응력 | 같은 고정 메시에서 저장된 과도 열전도 시간 중 고른 시간마다 준정적 선형 미소변형 기계해석, 명시적인 두 번째 Python 호출 | [과도 열전도→기계](packages/galerkin/transient_thermal_mechanical.md) |

### 기능별 사용 경로

| 기능 | Python API | JSON / CLI | Studio |
|---|---|---|---|
| 2D 도파 모드와 sweep | 지원 | `em.modes2d`(수동 흡수 지원) | 지원 |
| 2D 정전기와 산란 | 지원 | 정전기: `2d` 또는 `axisymmetric` 구성 요소의 `em.electrostatics2d`; 산란: 미지원 | 미지원 |
| 3D 공동: 진공 PEC, 손실 재료와 도체 벽 | 지원 | `em.cavity3d` | 미지원 |
| 정상 전기전도 | 지원 | `electric.steady2d`: 균질 직사각형 또는 재료 영역 | 미지원 |
| 정상 열전도 | 지원 | 직사각형 `thermal.steady2d` | 전용 화면; workspace 열 판 |
| 과도 열전도 | 지원 | 직사각형 `thermal.transient2d` | 전용 화면 |
| 재료 영역이 있는 열전도 | 지원 | 도형이 있는 `thermal.steady2d`, `thermal.transient2d` | 영역 한도 안에서 전용 화면 |
| 3D 정상 열전도 | 지원 | `3d` 구성 요소의 `thermal.steady3d` | 실험적 3D 보기; workspace 3D 모델 |
| 3D 과도 열전도 | 지원 | `3d` 구성 요소의 `thermal.transient3d` | 실험적 3D 보기 |
| 3D 정상 Joule heating | 지원 | `3d` 구성 요소의 `joule.steady3d`, 상수 σ | 실험적 3D 보기 |
| 3D 정상 열전도→열응력 | `simcase.run`, `simcase.solve_thermoelastic3d`; 솔버 [`galerkin.solve_thermoelasticity_3d`](packages/galerkin/thermoelasticity3d.md) | `3d` 구성 요소의 `mechanics.thermoelastic3d`: 고정·롤러 지지, 하중 없음, 크기 제한 직접 풀이 | 실험적 3D 보기 |
| 3D 정적 탄성·지정 온도 열탄성 및 선택적 완전 접합 | [사면체 고체](packages/galerkin/elasticity3d.md)와 [열응력](packages/galerkin/thermoelasticity3d.md) | [`mechanics.elasticity3d`](packages/simcase/mechanics_elasticity3d.md): 지지와 하중, 열 없음 | 미지원 |
| 구속된 고체의 3D 고유진동 | [주파수와 모드 형상](packages/galerkin/structural_modes3d.md) | [`mechanics.modes3d`](packages/simcase/mechanics_modes3d.md) | 미지원 |
| 3D 고체 사이의 불완전 접촉을 통한 열전달 | [정상 상태](packages/galerkin/thermal3d.md#고체-사이의-유한한-열접촉) · [히터 펄스](packages/galerkin/transient_heat3d.md#히터-펄스-동안의-열접촉) | 미지원 | 미지원 |
| 구속된 3D 고체의 강제진동 | [복소 변위·응력](packages/galerkin/structural_harmonic3d.md) | [`mechanics.harmonic3d`](packages/simcase/mechanics_harmonic3d.md) | 미지원 |
| 구속된 3D 고체의 랜덤 기저 진동 | [응답 PSD·RMS·유효 질량](packages/galerkin/random_vibration3d.md) | 미지원 | 미지원 |
| 구속된 3D 고체의 응답 스펙트럼(지진·충격) | [모드 최대 응답, SRSS와 CQC](packages/galerkin/response_spectrum3d.md) | 미지원 | 미지원 |
| 응력·소성 변형률 이력의 피로 손상(후처리) | [rainflow 세기와 Miner 손상](packages/galerkin/fatigue.md) | 미지원 | 미지원 |
| 주어진 3D 장 속 전하 입자와 항력 입자 | [입자 추적](packages/galerkin/particle_tracing.md) | 미지원 | 미지원 |
| 굴절률이 주어진 3D 영역 속 기하광학 광선 | [광선 추적](packages/galerkin/ray_tracing.md) | 미지원 | 미지원 |
| 3D 과도 열전도와 준정적 열응력 | [히터 가열·냉각](packages/galerkin/transient_heater_3d.md) | [`mechanics.transient_thermoelastic3d`](packages/simcase/mechanics_transient_thermoelastic3d.md) | 미지원 |
| 온도 의존 비저항을 적용한 3D 정전압 히터 | [과도 연성 예제](packages/galerkin/temperature_dependent_heater_3d.md) | [`joule.transient3d`](packages/simcase/joule_transient3d.md) | 미지원 |
| 선형탄성 | 지원 | `mechanics.elasticity2d`: 균질 직사각형 또는 재료 영역 | 미지원 |
| 정상 열전도→열응력 | 지원 | `mechanics.thermoelastic2d`: 균질 직사각형 또는 재료 영역 | 미지원 |
| 처방 온도·과도 열전도→기계 | 지원 | 미지원 | 미지원 |
| 정상 Joule heating | 지원 | `joule.steady2d`, `joule.temperature2d`: 균질 직사각형 또는 재료 영역, 상수/σ(T) | Joule 경로의 영역 문서; workspace Joule 응용 |
| 3D 정전기와 정전용량 | `simcase.run` | [`em.electrostatics3d`](packages/simcase/em_electrostatics3d.md) | 미지원 |
| 2D·축대칭 정자기 | `simcase.run` | [`em.magnetostatics2d`](packages/simcase/em_magnetostatics2d.md) | 미지원 |
| 축대칭 와전류와 TM0 포트 | `simcase.run` | [`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`](packages/simcase/em_axisymmetric.md) | 미지원 |
| TE10 포트가 있는 3D 구동 도파관 | `simcase.run` | [`em.driven3d`](packages/simcase/em_driven3d.md) | 미지원 |
| Stokes·Navier–Stokes 유동 | `simcase.run` | [`flow.stokes2d`, `flow.navier_stokes2d`](packages/simcase/flow2d.md); [`flow.stokes3d`, `flow.navier_stokes3d`](packages/simcase/flow3d.md) | 미지원 |
| 3D 음향과 진동음향 | `simcase.run` | [`acoustics.pressure3d`, `acoustics.modes3d`](packages/simcase/acoustics3d.md); [`mechanics.vibroacoustic3d`](packages/simcase/mechanics_vibroacoustic3d.md) | 미지원 |
| 3D 선형 좌굴과 과도 구조 응답 | `simcase.run` | [`mechanics.buckling3d`](packages/simcase/mechanics_buckling3d.md); [`mechanics.transient3d`](packages/simcase/mechanics_transient3d.md) | 미지원 |
| 3D 압전: 정적, 고유진동수, 조화 응답 | [정적·모드·조화](packages/galerkin/piezoelectric3d.md) | 정적만: [`piezoelectric.static3d`](packages/simcase/piezoelectric_static3d.md) | 미지원 |
| 치수 CAD 부품과 조립체 | 미지원 | 미지원 | [workspace CAD](packages/simcase/cad_support.md): 정상·과도 열, 전기, Joule, 구조·열-구조 study, 매개변수 sweep |

Python 전용 기능이 JSON이나 Studio에도 자동으로 제공되는 것은 아닙니다. 모든 JSON physics
종류와 예제는 [simcase가 지원하는 문서](packages/simcase/overview.md#지원하는-문서)에 있습니다.

선택 extra `simcase[export]`를 설치하면 저장된 결과를 ParaView용 VTU 파일로 쓸 수 있습니다.
대상은 Dirichlet·단열 변만 쓰는 직사각형 정상 열전도, 직사각형 과도 열전도,
재료 영역이 있는 정상·과도 열전도, 전기전도·Joule heating, 선형탄성·열응력, 공동(진공 PEC, 또는
재료·손실 벽)입니다. 과도 열전도는
한 시각 또는 저장된 모든 시각을 `.pvd` 시계열로 내보냅니다.
[ParaView로 보기](packages/simcase/overview.md#paraview로-보기)를 참고하세요.

### 현재 한계

- 열전도→기계 연성은 단방향입니다. 열로 되먹임이 없는 명시적인 두 번째 Python 호출이며,
  열역학적 완전 피드백 연성은 지원하지 않습니다.
- 2D 과도 열전도는 restart·시간에 따라 바뀌는 열유속이나 대류·자동 연성을 제공하지 않습니다.
- 정상 열전도→기계 workflow는 별도 Robin·열유속·표면하중 확장을 아직 받지 않습니다.
- 2D 처방 온도·과도 열전도→기계와 2D 산란은 Python 전용입니다. 2D 기계해석 문서는 변마다
  상수인 데이터를 쓰는 균질 직사각형, 또는 이름 붙은 경계가 있는 재료 영역(등온 탄성, 또는 정상
  열전도 후 열응력)을 다룹니다.
- 2D 열전도와 기계해석은 단위 깊이당 평면 모델입니다. 직사각형 JSON 열전도 문서는 바깥 네 변에
  경계조건을 주며, 영역 문서는 geometry 블록의 경계에도 이름을 붙일 수 있습니다.
- `em.modes2d`는 수동 흡수와 [PML·누설·일정 반경 모드](packages/simcase/pml_modes.md)를
  지원합니다. 후보는 별도 PML/메시 수렴 확인이 필요합니다. 가변 곡률·비선형 역학·형상 sweep은
  지원하지 않습니다.
- Studio의 3D 보기는 `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d`,
  `mechanics.thermoelastic3d` 문서를 실행하고 그 밖의 3D 종류는 거절합니다. 2D 경로는 기계해석·공동·축대칭
  문서를 거절하고, 재료 영역이 있는 열전도 문서는 영역 한도 안에서만 받습니다. CAD study는 workspace에서만 실행됩니다.
- VTU 내보내기는 도파 모드를 거절합니다. 정상 열전도·Joule 문서의 flux/Robin 하중 배열은
  내보내며, 복소 공동 장은 `_real`/`_imag` 쌍으로, 탄성·열탄성 변형률·응력은 이름 붙은 스칼라 성분으로 씁니다.

## 패키지 구성

모든 구현 소스와 문서를 이 저장소에서 제공합니다. 패키지별로 배포 이름, 버전,
의존성과 라이선스 고지를 관리합니다.

| 패키지 | 역할 |
|---|---|
| [galerkin](packages/galerkin/overview.md) | 유한요소 해석기와 장 후처리 |
| [galerkin-refsol](packages/galerkin-refsol/overview.md) | 독립 해석해와 출판된 benchmark. Python에서는 `refsol`로 import |
| [meshine](packages/meshine/overview.md) | 재료 영역의 2D 삼각형 메시와 적층 사면체 메시 |
| [meshloom](packages/meshloom/overview.md) | 정확 산술 컴파일 커널을 가진 사면체 메셔: 다면체 입력과 builder의 곡면 primitive, 아직 합격 전. 닫힌 삼각형 표면(STL 같은 입력) import는 experimental |
| [gmshio](packages/gmshio/overview.md) | 선택적 Gmsh 실행파일 연동, MSH reader와 메시 adapter |
| [physmat](packages/physmat/overview.md) | 재료 물성, 광학 분산과 Drude–Lorentz fitting |
| [simcase](packages/simcase/overview.md) | JSON 문서, 헤드리스 실행기와 선택적 로컬 Studio |
| [sipi](packages/sipi/overview.md) | 신호·전원 무결성: 준정적 PCB 전송선 단면 |

아홉 번째 배포인 [openphysics](packages/openphysics/overview.md)는 0.0.2부터 완제품입니다.
위 패키지들을 Studio와 함께 설치하고, Studio를 여는 `openphysics` 명령을 제공합니다.
0.0.2는 아직 PyPI에 없고 PyPI에는 빈 `0.0.1` 이름 예약만 있으므로, PyPI에서
`pip install openphysics`를 해도 도구 모음이 설치되지 않습니다. 저장소 루트 자체도
설치 가능한 배포가 아닙니다. **아래 소스 설치 방법을 쓰거나,
[작업 공간 빠른 시작](packages/simcase/workspace_quickstart.md)처럼 wheelhouse에서 0.0.2를 설치하세요.**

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
3.13과 3.14에서 돌립니다). `OS Independent` 분류와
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
