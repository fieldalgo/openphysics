# OpenPhysics 구조

[English](../../../architecture.md) | **한국어**

OpenPhysics는 저장소이자 전체 도구 모음입니다. **`galerkin`은 그 안의 유한요소
해석 엔진**이며, `packages/` 아래 여덟 구현 패키지 중 하나입니다. 각 패키지는
별도의 배포 단위를 가지며 의존성을 충족하면 독립적으로 사용할 수 있습니다.
[설치 안내](overview.md)를 참고하세요.

## 패키지 구조도

```mermaid
flowchart TB
    Input["JSON / CLI / Studio"]
    Python["직접 사용하는 Python API"]

    subgraph OP["OpenPhysics — 공개 저장소"]
        Sim["simcase<br/>모델 문서 · 실행 관리 · 결과<br/>선택적 Studio"]
        Gal["galerkin<br/>유한요소 해석 엔진<br/>전자기 · 열 · 고체역학"]
        Mesh["meshine<br/>2D 삼각형 메시 생성"]
        Mat["physmat<br/>재료 물성 · 광학 분산"]
        GIO["gmshio<br/>Gmsh 연동 · 메시 파일 읽기"]
        Ref["galerkin-refsol<br/>독립 해석해와 기준값"]
        SIPI["sipi<br/>SI/PI · 전송선 단면"]

        Sim -->|사용| Gal
        Sim -->|사용| Mesh
        Sim -->|사용| Mat
        Mesh -.->|from_mesher 어댑터| Gal
        GIO -.->|from_mesher 어댑터| Gal
        Ref -.->|시험에서 기대 해와 비교| Gal
        SIPI -->|사용| Gal
        SIPI -->|사용| Mesh
    end

    Input --> Sim
    Python --> Gal
    GIO -.->|선택적 별도 프로세스| Gmsh["외부 Gmsh 실행파일"]
```

실선은 진입점과 실행 관리 계층의 의존 관계를 나타냅니다. 점선은 선택적 메시
연동, 독립 검증 또는 외부 실행파일 관계입니다. 이 그림은 패키지 관계도이며
모든 해석이 반드시 같은 호출 순서를 따른다는 뜻은 아닙니다. 각 study는 필요한
구성요소를 사용합니다. 다른 패키지도 Python에서 직접 사용할 수 있으며,
그림에서는 해석 엔진 진입점을 강조했습니다.

| 패키지 | 역할 |
|---|---|
| [simcase](packages/simcase/overview.md) | JSON 모델 스키마, study 분기, 결과와 출력 저장, 선택적 브라우저 Studio. |
| [galerkin](packages/galerkin/overview.md) | 구현된 전자기·열·기계 모델의 유한요소 조립, 해석과 장 후처리. |
| [meshine](packages/meshine/overview.md) | 재료 영역을 위한 2D 삼각형 메시 생성. |
| [physmat](packages/physmat/overview.md) | 재료 모델과 물성, 광학 분산, refractiveindex.info 접근과 fitting. |
| [gmshio](packages/gmshio/overview.md) | 선택적 Gmsh 실행파일 연동과 메시 파일 읽기. 기존 메시 파일은 Gmsh를 실행하지 않고 읽을 수 있습니다. |
| [sipi](packages/sipi/overview.md) | 신호·전원 무결성: 층 구조 PCB 단면의 준정적 C/L/G 행렬, 임피던스, 결합선 모드. galerkin과 meshine 위에 있습니다. |
| [galerkin-refsol](packages/galerkin-refsol/overview.md) | 독립 해석해와 출판된 benchmark. `refsol`로 import합니다. 시험에서 해석기 결과를 기준해와 비교하며, 기준해 패키지는 평가 대상 해석기를 import하지 않습니다. |

`galerkin.from_mesher`는 지원하는 메시 객체나 배열 사전을 엔진의 메시 타입으로
변환합니다. 이 어댑터가 두 메시 생성기를 엔진의 필수 실행 의존성으로 만드는
것은 아닙니다. Gmsh는 별도로 설치하며 자체 라이선스를 유지합니다.
[NOTICE](../../../../NOTICE)를 참고하세요.

아홉 번째 배포인 [`openphysics`](packages/openphysics/overview.md)는
코드 없이 구현 패키지 여섯 개와 Studio 웹 서버, VTU 내보내기, refractiveindex.info 읽기, `sipi`를 의존성으로 요구하고 Studio를 여는 `openphysics` 명령을 주는 메타 배포판입니다. **`pip install openphysics`**로
설치합니다. 이 이름의 0.0.1은 빈 예약이었습니다. 여덟 구현 패키지는 이미 이 공개 저장소에 포함돼 있으므로,
사용하기 위해 통합 전의 개별 패키지 저장소가 필요하지 않습니다.

## 진입점과 현재 지원 범위

- **Python:** 가장 넓은 API 범위를 제공합니다. 독립 전자기·정상 및 과도 열전도·탄성·
  처방 온도 열탄성 모델, 문서화된 정상 열전도→기계 workflow와 과도 열전도→기계 호출을 포함합니다.
- **`simcase`의 JSON / CLI:** 수동 흡수 `em.modes2d`, `em.cavity3d`와 문서화된
  `thermal.steady2d`·`thermal.transient2d` 부분집합과
  [재료 영역 열 문서](packages/simcase/thermal_regions2d.md)를 지원합니다.
  [전기·Joule 문서](packages/simcase/electric_joule.md)는 균질 직사각형의
  `electric.steady2d`·`joule.steady2d`·`joule.temperature2d`와 재료 영역의
  `electric.steady2d`·`joule.steady2d`를,
  [기계해석 문서](packages/simcase/mechanics2d.md)는 `mechanics.elasticity2d`와
  `mechanics.thermoelastic2d`(정상 열전도 후 열응력)를 제공합니다. Python 전용 확장이 자동으로
  문서 입력 기능에 연결되지는 않습니다. [정상 경계조건 계약](packages/simcase/thermal_steady_boundary2d.md)은
  변별 상수 외향 열유속·대류와 v2 raw 필드를 추가하며, 새 키 두 개를 모두
  생략한 기존 문서는 v1을 유지합니다.
- **Studio:** 2D 광학 모델과, 직사각형 문서 및 (Studio 영역 한도 안의) 재료 영역 문서용
  전용 정상·과도 열전도 화면을 제공하는 로컬 브라우저 도구입니다. Generic 광학 route는 열/3D guard를 유지합니다. 구조 폼,
  3D 모델과 범용 열전도 폼 editor는 범위 밖입니다.
  [정상](packages/simcase/thermal_studio.md)·[과도](packages/simcase/thermal_transient_studio.md)
  Studio 가이드를 참고하세요.

이 계층 구성이 범용 완전 연성 다중물리 해석기를 뜻하지는 않습니다.
현재 한계는 [도구 개요](overview.md#현재-한계)에 있고, 정확한 사용 계약과 검증 한계는
[문서 색인](index.md)에 연결돼 있습니다.

## galerkin 안: core, physics, coupling

galerkin은 배포판 하나이고, 안이 여러 층으로 나뉩니다. import는 아래쪽으로만 향합니다.
물리 모듈은 coupling, core, 공개 조립 모듈을 쓰고, coupling은 core를 씁니다. 공개 조립 모듈(`assembly`,
`assembly3d`, `edge`, `edge3d`, `solver`)은 호출자를 위해 이름을 유지하며 core 위에 있습니다. core는 메시
형식(`mesh`, `mesh3d`)만 쓰고, 메시 형식은 galerkin의 다른 모듈을 import하지 않습니다. 어떤 모듈도 다른 모듈의 비공개(밑줄) 이름을 import하거나 속성으로 읽지 않으며, 클래스의 밑줄 멤버는 그 클래스의 메서드만 읽습니다.
여러 모듈이 함께 쓰는 것은 core, 패키지 비공개 모듈 `_thermal_mechanical_common`(열→역학 workflow), `_cavity_common`(두 상자 공진기), `_electrostatics_common`(2D와 3D 정전기 솔버의 도체·기준·유전율 입력), `_p2_geometry`(모든 2D P2 풀이가 함께 쓰는 P2 삼각형 공간과 직선·곡선 기하), `_electrostatics_p2`(2D 정전기·정자기·와전류·Stokes 솔버의 P2 기저와 요소 적분), `_p2_boundary`(2D P2 열·탄성 풀이의 변 규칙과 필수 자료), `_heat_p2`(P2 정상 열 본체), `_elasticity_p2`(P2 평면 탄성 본체), `_magnetostatics_common`(2D 정자기와 와전류 솔버의 투자율·도체·자속 벽 입력), `_applied_field`(2D·축대칭 시간 조화 와전류 솔버의 균일 외부 자기장), `_bh_laws`(2D와 3D 정자기 풀이가 읽는 `FrohlichBH`와 `BHCurve`의 B-H 법칙), `_magnetostatics3d_common`(3D 정자기와 와전류 솔버의 Whitney 적분과 curl, 자속 벽, tree-cotree 게이지, 투자율과 전류 하중), `_stokes_common`(Stokes와 Navier–Stokes 솔버가 함께 쓰는 평면·축대칭 Taylor–Hood Stokes 계, 입력 검사와 경계 요약), `_navier_stokes_common`(그 위의 Navier–Stokes 계: 밀도, 대류와 그 Newton 부분, 잔차), `_stokes3d_common`(`stokes3d` 뒤의 3D Taylor–Hood Stokes 계, 입력 검사와 경계 요약), `_navier_stokes3d_common`(그 위의 3D Navier–Stokes 계: 대류와 그 Newton 부분, 선형 풀이, 잔차, 밀도 입력), `_flow_coordinates`(그 두 솔버의 `coordinate_system` 인자), `_buoyant_flow_common`(정상·과도 2D 부력 유동 엔진이 함께 쓰는 입력 검사, 유체 부분, 시간 단계 훅이 있는 (u, p, T) 연성 계와 경고), `_heat_kernels`(열 솔버의 경계 계, 3D 열원 하중과 면 맵), `_mechanics_kernels`(탄성·열탄성 helper와 온도 스냅숏 hash), `_moving`(`motion=` 뒤의 이동 메시 풀이), `_public`(공개 API의 문자열 거부, 내향 자료, 결과 표면), `_conventions`(`to_kernel`과 `to_public`, 복소 값이 공개 exp(−iωt)와 커널의 exp(+iωt) 사이를 오가는 유일한 곳), `_waveguide_kernels`(모드 풀이 `solve_modes`와 그 pencil `assemble_mode_system`; `galerkin.kernels`가 다시 내보냄), `_creep`(Garofalo 크리프 재료점; `_anand`와 `_creep3d`가 그 검사·상수·반환 사상·일괄 갱신을 다시 씀), `_history3d`(3D 크리프와 점탄성 이력 해법의 변형률 연산자와 구속 번호 매기기), 또는 그것을 가진 모듈의 공개 이름(thermoelasticity는 elasticity의 것을 쓰고, Joule 가열과 workflow는 `galerkin.thermal.solve_steady_heat_outward`를, 온도 의존 Joule 반복은 `galerkin.electric.solve_steady_electric_outward`와 `galerkin.joule_heating.solve_steady_joule_heat_outward`를 부릅니다. 모두 `__all__` 밖 내부의 바깥 방향 형식 본체입니다. 온도 의존 정상 3D Joule 풀이는 `galerkin.temperature_joule_heating`의 Newton 부품 `COMPLEX_STEP`, `HALVINGS`, `conductivity_difference`, `merit_norm`을 씁니다. 이것도 `__all__` 밖입니다. 축대칭 와전류 풀이는 `galerkin.magnetostatics`의 P1 연산자(`MagnetostaticSystem`, `triangle_gradients`, `assemble_local`, `current_load`, `mesh_snapshot`, `__all__` 밖) 위에 섭니다)에 둡니다. 공진기 함수는 같은 모듈의 private 본체(`galerkin.cavity._solve_cavity_box`, `_solve_cavity`, `galerkin.material_cavity._solve_material_cavity_box`, `_solve_material_cavity`) 위의 얇은 공개 층이며, `galerkin.kernels`는 그 본체를 내보내지 않습니다.
재료 조회는 core에 있고(`galerkin.materials`는 공개 이름을 그대로 둡니다), 물리 모듈은 메시에 묶인
자기 컨테이너를 검사를 마친 값으로 바꿔 core에 넘깁니다(`core.loads.ElementSource`).
메시 형식, core, 공개 조립 모듈, coupling 중 하나가 위쪽 모듈을 import하거나, 어떤 모듈이 다른 모듈의 비공개 이름을 쓰면 `tests/galerkin/test_layers.py`가 실패합니다.

```mermaid
flowchart TB
    Sim["simcase<br/>물리 등록표"]
    subgraph G["galerkin"]
        Phys["물리 모듈<br/>thermal · electric · transient_heat · elasticity · thermoelasticity<br/>waveguide · cavity · material_cavity<br/>Joule·열→역학 workflow"]
        Coup["coupling<br/>Field · MeshSignature · transfer · OneWayChain"]
        Core["core<br/>checks · triangles · spaces · boundary · loads · constraints · quadrature<br/>backend · kernels · forms · sparse · solve · eigen"]
        Pub["공개 조립<br/>assembly · assembly3d · edge · edge3d · solver"]
        Base["메시 형식<br/>mesh · mesh3d"]
    end
    Sim -->|디스패치| Phys
    Phys --> Coup
    Phys --> Core
    Phys --> Pub
    Coup --> Core
    Pub --> Core
    Core --> Base
```

| 층 | 패키지 경로 | 담는 것 |
|---|---|---|
| core | [`galerkin.core`](../../../../packages/galerkin/src/galerkin/core/__init__.py) | 입력 검사, 메시·요소 데이터, Nédélec 공간의 변 번호(`spaces`), 경계 샘플링, 하중, 구속 조건, 적분 규칙. 요소 커널(`kernels`), 희소 행렬로의 조립(`forms`, `sparse`), 손으로 쓴 adjoint를 갖춘 희소 풀이와 고유쌍 보정(`solve`, `eigen`). NumPy·JAX·PyTorch 분기는 한곳(`backend`)에서 합니다. |
| physics | `galerkin.thermal`, `electric`, `transient_heat`, `elasticity`, `thermoelasticity`, `waveguide`, `cavity` 등 | 정식화 하나씩: 입력과 단위, 계약의 검사, 조립(core 커널을 직접 또는 공개 함수를 거쳐), 풀이, 결과 dataclass. |
| coupling | [`galerkin.coupling`](../../../../packages/galerkin/src/galerkin/coupling/__init__.py) | 한 메시 위의 절점·요소 `Field`(SI 단위), 같은 메시 `transfer`, `OneWayChain` 드라이버. 드라이버는 넘겨받은 단계를 실행할 뿐 물리 모듈을 import하지 않습니다. Joule와 열→역학 workflow가 이 층 위에서 돕니다. [커널 인터페이스](packages/galerkin/coupling.md)는 다른 solver가 결과를 받아 쓰려면 한 solver가 무엇을 내놓아야 하는지 정합니다. |

요소 공식은 `core.kernels`의 닫힌 식 커널로 한 벌만 있습니다. 조립 함수(`assemble_stiffness`,
`assemble_curlcurl_3d` 등)는 이 커널을 `core.forms`로 조립해 SciPy 행렬을 돌려줍니다. NumPy 값을 받고
JAX·PyTorch 값은 거부합니다. 이 조립 함수, Dirichlet 풀이, 물리 모듈의 도우미, 전자기 커널(모드 풀이와
좌표, 모드 중첩, 반경 PML)은 `galerkin.kernels`로 씁니다. 이것은 모든 층 위에 있는 내부 이름공간(일관 단위,
공개 API 아님)으로, galerkin 모듈, simcase, sipi를 위해 다시 내보내기만 합니다. 미분하는 물리 모듈은 같은 커널을 입력이 속한 배열 라이브러리에서 조립하며,
이 경로로 solver 일곱 개가 JAX와 PyTorch에서 미분됩니다([미분](packages/galerkin/differentiation.md)).
커널은 모든 계수 형태에서 정확한 적분과 비교합니다([요소 정의](reference-comparisons.md#요소-정의)).

아직 미분하지 않는 것도 있습니다. `material_cavity`, `mode_coordinates`는 공개 함수를 거쳐서만
조립하고 JAX·PyTorch 값을 거부합니다(`pml`은 계수만 계산하고 조립하지 않습니다). coupling 층의 공개 API는 필드를 한 방향으로만 넘깁니다. 그 안에서 도는 반복들은 부르던 쪽에서 옮긴 내부
모듈입니다([실행 선](#실행-선)). 일반 고정점 드라이버는 세 번째 연성
쌍이 생길 때, 격자↔메시 투영은 둘째 엔진이 붙을 때 다룹니다([한계](packages/galerkin/coupling.md#한계)).

### 실행 선

연성 물리는 한 층, `galerkin.coupling`을 거쳐 풀도록 할 계획입니다. 지금 그 층에서 도는 반복은
넷입니다. [다중물리 문서](packages/simcase/multiphysics_document.md#풀이-순서와-반복)의
반복(`galerkin.coupling.fixed_point`)과 Studio CAD 연구의 반복 셋, 곧 정상과 과도의 전도·열, 그리고
열·구조입니다([CAD 문서 14판](packages/simcase/cad_document_v14.md), `galerkin.coupling.picard`). 모두 쓰인
그대로 옮긴 것입니다. 하나가 아니라 별개의 알고리즘이며(전도·열 반복 둘은 멈춤 판정이 같고 나머지 둘은
저마다 다릅니다), 풀이는 여전히 부르는 쪽이 넘기고 수렴하지 못했을 때의 오류도 부르는 쪽의 것입니다. 다중물리 문서와 CAD 연구가 한 문제를 같은 반복으로 풀지는 아직
않습니다. [온도 의존 Joule 가열](packages/galerkin/temperature_joule_heating.md) 같은 galerkin의 쌍별
workflow는 아직 자기 반복을 돕니다. 이것들을 공유 층으로 옮기고 있으며, 3D의 전기 전도·열·구조 한 줄부터
시작합니다. 이제 둘 다 그 한 줄을 한 방향으로 이 층을 거쳐 풉니다. 다중물리 문서는
[3D 성분의 같은 사슬](packages/simcase/multiphysics_document.md#3d-성분의-같은-사슬)로 풀고, CAD 연구는 한
방향 실행의 잇닿은 두 풀이가 1차 요소 메시 하나에서 필드를 `simcase.carry_field3d`로 넘깁니다. joule 연구의
전기 풀이에서 열 풀이로 줄 발열을, thermo_structural 연구의 열 풀이에서 탄성 풀이로 온도를 넘깁니다(바디를
나열한 연구는 이 함수를 거치지 않고 자기 노드에서 온도를 읽습니다). 되먹임이 있는 같은 한 줄, 곧
온도를 따르는 전도도는 위의 반복들에서 돕니다. 다중물리 문서의 것은 `fixed_point`에서, CAD 연구의 것은 `picard`에서 돌고,
같은 메시에서 둘은 같은 상태를 냅니다([검사](packages/simcase/multiphysics_document.md#검사)). 따로 정할 때까지
[`tests/simcase/test_execution_line.py`](../../../../tests/simcase/test_execution_line.py)가 다음을 계속 지금
수로 붙잡아 둡니다.

- 내장 종류와 문서 유형, 그리고 한 유형이 두 물리를 함께 푸는 유형
- Studio의 HTML 페이지와 문서가 열리는 페이지
- 실행 기록 형식의 이름
- CAD 문서의 연구 종류, 연구의 `coupling` 키, 문서 판
- `galerkin.coupling` 밖에서 반복값을 스스로 완화하는 함수

이 목록은 줄어들기만 합니다. 항목을 꼭 더해야 하는 변경은 목록을 고치면서 이유를 적습니다. 새 물리
쌍은 새 유형이 아니라 두 문서 유형 사이의 결합으로 만듭니다. 2026-12-31의 유지보수자 결정은 CAD
부품의 고유 진동수, 접촉, 좌굴, 소성을 열고 그 밖의 것은 열지 않습니다. 이 결정에 따라 CAD 연구 종류
`modes`와 `buckling`, 그 기록 `cad-modes-v1`과 `cad-buckling-v1`을 더했으며, 각각 한 물리이고 결합도
연성 반복도 없습니다([CAD 문서 버전 17](packages/simcase/cad_document_v17.md)).

마지막 항목은 «자기만의 연성 반복»을 대신 세는 지표입니다. `relaxation`이나 `relaxation_factor`라는 값을
곱하는 함수, 또는 반복 안에서 `x = x + w (y - x)`로 갱신하는 함수를 찾습니다. 완화 없이 번갈아 푸는
반복, 다른 이름의 계수, 한 Newton 계로 여러 장을 함께 푸는 풀이, JavaScript는 찾지 못합니다.

## 새 물리 추가하기

1. **galerkin의 정식화.** 모듈 하나를 더합니다. 요소 행렬은 `core.kernels`로 만들거나, 같은 모양의
   커널(`(T, i, j)` 배열, 셀 루프 없음)을 씁니다. 조립은 `core.forms`로 하되, 모양만 검사하므로 커널마다
   그 메시나 공간의 DOF 표를 넘깁니다([표](packages/galerkin/differentiation.md#core-커널을-직접-조립하기)).
   풀이는 `core.solve`로 합니다.
   입력 검사는 `core.checks`로 하고, 다른 물리 모듈의 도우미를 복사하지 않습니다.
   검증 근거는 [기여 안내](contributing.md#변경하기)가 정합니다: 독립 해석 기준과 메시 수렴
   검사입니다. 이를 `docs/packages/galerkin/` 아래 계약 문서와 검증 문서에 기록합니다.
2. **다른 물리에 넘길 결과.** [커널 인터페이스](packages/galerkin/coupling.md)에 따라, 푼 메시 위의
   SI 단위 절점·요소 값을 `galerkin.coupling.Field`가 담을 수 있는 형태로 돌려줍니다. 한 방향
   workflow는 기존 단계를 `OneWayChain`으로 잇습니다.
3. **미분(선택).** 입력부터 풀이까지 값을 살려 두려면 `core.backend`와, 계수가 JAX·PyTorch 배열일 수
   있는 커널을 씁니다. NumPy와 살아 있는 입력에 본문은 하나만 둡니다. 정상 열·전기·탄성 solver처럼
   연립방정식은 `core.solve`로 한 번 풀어 그 adjoint로 미분을 얻고, 모든 검사는 숫자 사본으로
   합니다(고유쌍은 `core.eigen`). 그때까지는 미분을 조용히 끊지 말고 `core.checks.refuse_live`로 살아 있는
   값을 거부합니다([방식과 한계](packages/galerkin/differentiation.md)).
   해를 반복으로 찾는 solver는 잔차의 음함수 미분을 붙이며, 반복을 한 번 더 돌린 미분을 붙이지
   않습니다([반복 solver](packages/galerkin/differentiation.md#반복-solver)).
4. **문서(선택).** [`simcase.registry`](../../../../packages/simcase/src/simcase/registry.py)에 계약 검증,
   실행기, 요약, 결과 형식을 담은 `PhysicsKind`를 등록합니다. 실행기와 스키마는 등록표로
   디스패치하므로 고치지 않습니다. 명령행은 `em.modes2d` subspace sweep의 출력 폴더 검사와 온도
   의존 Joule workflow의 실패 증거, 두 경우를 이름으로 다룹니다
   ([`simcase/cli.py`](../../../../packages/simcase/src/simcase/cli.py)). 실패에 구조화된 증거가
   있는 종류는 그곳에 더합니다. 등록하기 전까지 Python 전용 물리는 문서 기능이 되지 않습니다.
   다른 배포판의 종류는 공급자로 들어옵니다. entry point 그룹 `openphysics.providers`에 등록한
   공급자가 종류와 데이터만 담은 manifest를 돌려줍니다([물리 공급자](packages/simcase/providers.md),
   0.x 동안 불안정).

영어와 한국어 문서는 함께 고치고, 수치 기준은 검증한 대로 유지합니다([기여 안내](contributing.md)).

## 실제 코드와의 연결

이 구조도는 [`simcase` 의존성](../../../../packages/simcase/pyproject.toml),
[실행기](../../../../packages/simcase/src/simcase/runner.py),
[재료 연결](../../../../packages/simcase/src/simcase/materials.py),
[메시 어댑터](../../../../packages/galerkin/src/galerkin/interop.py),
[Gmsh 연동 설명](../../../../packages/galerkin/src/galerkin/gmsh.py)을 기준으로 합니다.
`simcase`는 [물리 등록표](../../../../packages/simcase/src/simcase/registry.py)로 문서를 물리
타입별로 나눠 보냅니다. 물리마다 계약 검증·실행기·요약·결과 형식을 그곳에 등록하므로, 새 물리를
더할 때 실행기나 스키마를 고치지 않습니다([새 물리 추가하기](#새-물리-추가하기)).
등록표의 종류는 [공급자](packages/simcase/providers.md)에서 옵니다. simcase 자신의 종류는 먼저
불러오는 내장 공급자 `openphysics-fem`입니다.
이 문서 추가가 새 구현이나 수치 검증 결과를 의미하지는 않습니다.
