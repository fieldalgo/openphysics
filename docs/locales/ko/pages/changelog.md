# 변경 기록

[English](../../../../CHANGELOG.md) | **한국어**

OpenPhysics 배포판 열 개(`galerkin`, `galerkin-refsol`, `meshine`, `meshloom`,
`gmshio`, `physmat`, `simcase`, `sipi`, Studio의 CAD 작업기 `openphysics-cad-worker`, 그리고
`openphysics` 메타 배포판)는 버전 번호 하나를 함께 씁니다. 릴리스는 열 개를 모두 PyPI에 올립니다. 이 문서는 릴리스마다 바뀐 점을 기록합니다. 형식은
[Keep a Changelog](https://keepachangelog.com/ko/1.1.0/)를 따릅니다. 기준 문서는 영어판
`CHANGELOG.md`입니다.

## 0.x의 안정성

0.x 릴리스는 알파입니다.

- 모든 패키지의 Python API는 마이너 릴리스(0.1에서 0.2)마다 바뀔 수 있습니다. 패치
  릴리스(0.1.x)는 버그를 고치며 API를 바꾸려는 것이 아닙니다.
- 0.x 동안 바뀌지 않는 것은 Python API가 단위와 이름을 나타내는 방식입니다. physmat,
  galerkin, refsol의 공개 함수·클래스·결과는 physmat 레지스트리 이름(`physmat.units`)으로 SI
  값을 받고 돌려줍니다. 물리량은 차원 있는 기본값이 없는 키워드 인수이고, 숫자 대신 텍스트를
  넘기면 `TypeError`가 납니다. 복소수 값은 exp(-i omega t)를 따릅니다. 수동 손실의 허수부는 음수가
  아닙니다. `galerkin.kernels`, `physmat.kernels`와 밑줄로 시작하는 모든 모듈·이름은
  내부용입니다. 자기 단위를 따로 쓰고 simcase와 sipi가 부를 수 있지만, 아무것도 약속하지 않으며
  어떤 릴리스에서든 바뀔 수 있습니다. 단위·이름 배치가 없앤 이름에는 별칭이 없습니다. 그 이름을
  담은 릴리스가 없었기 때문입니다.
- JSON 모델 문서 형식 `"openphysics": "0.3"`은 계약입니다. 이 형식으로 유효한 문서는 계속
  유효하고 뜻도 그대로입니다. 이를 깨는 변경에는 새 형식 버전을 붙입니다. 형식 0.2 문서는 읽지
  않습니다. 모든 읽기가 무엇을 대신 써야 하는지와 함께 이름을 밝혀 거부합니다(`openphysics`에서
  `E-FORMAT`).
- 저장 결과의 형식·필드 layout 식별자(예: `thermal.steady2d-result-v3`,
  `cavity3d-edge-v2`)는 계약입니다. 어떤 식별자가 붙은 파일은 그 layout을 유지합니다.
  layout이 바뀌면 새 식별자를 붙입니다.
- 단위·이름 배치 이전에 결과, Studio 페이로드, 어댑터가 달던 식별자는 모두 은퇴했습니다. 은퇴한
  식별자는 다른 layout에 다시 쓰지 않으며, `simcase.export`는 은퇴한 필드 layout을 단 파일을 이름을
  밝혀 거부합니다(`simcase.export.RETIRED_LAYOUTS`가 각각을 대신한 layout을 적습니다).
  - 결과 형식: `thermal.steady2d-result-v1`, `thermal.steady2d-result-v2`,
    `thermal.transient2d-result-v1`, `thermal.transient2d-result-v2`,
    `thermal.steady2d-regions-result-v1`, `thermal.transient2d-regions-result-v1`,
    `thermal.axisymmetric-regions-result-v1`,
    `thermal.axisymmetric-transient-regions-result-v1`, `electric.steady2d-result-v1`,
    `joule.steady2d-result-v1`, `joule.temperature2d-result-v1`,
    `electric.steady2d-regions-result-v1`, `joule.steady2d-regions-result-v1`,
    `mechanics.elasticity2d-result-v1`, `mechanics.thermoelastic2d-result-v1`,
    `mechanics.elasticity2d-regions-result-v1`, `mechanics.thermoelastic2d-regions-result-v1`
  - 필드 layout: `thermal2d-p1-node-cell-v1`, `thermal2d-p1-node-cell-boundary-v2`,
    `thermal2d-transient-p1-node-cell-v1`, `thermal2d-transient-p1-node-cell-boundary-v1`,
    `thermal2d-p1-node-cell-regions-v1`, `thermal2d-transient-p1-node-cell-regions-v1`,
    `thermal-axisymmetric-p1-node-cell-regions-v1`,
    `thermal-axisymmetric-transient-p1-node-cell-regions-v1`, `electric-joule2d-p1-v1`,
    `electric2d-p1-node-cell-regions-v1`, `electric-joule2d-p1-node-cell-regions-v1`,
    `mechanics2d-p1-v1`, `thermoelastic2d-p1-v1`, `mechanics2d-p1-regions-v1`,
    `thermoelastic2d-p1-regions-v1`, `em-modes2d-p1-node-centroid-v1`,
    `em-modes2d-subspace-raw-v1`, `cavity3d-edge-v1`, `cavity3d-edge-complex-v1`
  - 결과 스키마와 필드 표현: `openphysics.modes2d/2`, `openphysics.pml-candidates/1`,
    `vector-edge-nodal-v1`, `vector-subspace-edge-nodal-v1`, `pml-scalar-nodal-v1`,
    `pml-vector-edge-nodal-v1`
  - Studio 페이로드와 어댑터: `studio-thermal-steady-v1`, `studio-thermal-steady-regions-v1`,
    `studio-thermal-transient-v1`, `studio-thermal-transient-regions-v1`,
    `studio-thermal-transient-frame-v1`, `studio-thermal-transient-history-v1`,
    `optical-fixed-v1`, `optical-rectangle-v2`, `optical-rectangle-v3`, `optical-shapes-v4`,
    `optical-shapes-v5`

- `simcase.providers`의 물리 공급자 프로토콜(프로토콜 버전 1, entry point 그룹
  `openphysics.providers`): 기록된 표면(`simcase/provider_protocol_1.json`과 계약 시험이 고정하는
  동작, [프로토콜 1이 고정하는 것](packages/simcase/providers.md#프로토콜-1이-고정하는-것))은 0.x 동안
  새 프로토콜 버전으로만 깨지고, simcase는 프로토콜 2를 더한 릴리스 뒤에도 최소 한 마이너 릴리스
  동안 프로토콜 1을 읽습니다. 프로토콜의 나머지는 0.x 동안 불안정하며 마이너 릴리스마다 바뀔 수
  있습니다. 공급자는 자신이 구현한 프로토콜 버전을 밝히며, simcase는 다른 버전의 공급자를 이름을
  밝혀 쓸 수 없음으로 표시합니다.

각 패키지가 구현하는 범위와 한계는 [개요](overview.md)에 있습니다.

## [Unreleased]

## [0.0.2] - 2026-12-31

OpenPhysics 패키지의 첫 PyPI 릴리스입니다. 무엇을 풀 수 있고 답을 어떻게 확인했으며 한계가 무엇인지는
[첫 릴리스 소개](first-release.md)에 있습니다.

- `pip install openphysics`로 아래 두 프로그램을 뺀 제품을 설치합니다. Python 3.12 이상이 필요합니다. 패키지마다 따로 설치할 수도 있습니다.
- `pip install "openphysics[cad]"`는 3D 메셔 `meshloom`과, STEP 파일을 여는 Studio의 CAD 작업기를 더합니다. 둘은 컴파일된 프로그램이며 Linux(x86-64, ARM), macOS(Apple 실리콘, Intel), Windows(x86-64)용으로 냅니다.
- Python 3.15에서는 아직 3.15용 휠이 없는 PyAMG를 빼고 설치합니다. 큰 3D 모델은 더 오래 걸리고, Studio는 2차 요소를 쓰는 큰 CAD 모델 일부를 거부합니다.
- 모든 이름의 0.0.1은 빈 이름 예약이었습니다.

이 릴리스 전의 기록은 [첫 릴리스 전의 변경](../../../../CHANGELOG-before-first-release.ko.md)에 있습니다.
