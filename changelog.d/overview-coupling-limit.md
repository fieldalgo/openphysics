# Fixed

## English

- Documentation: **the coupling limit on the front pages matches the code.** The README and the overview said
  that heat to mechanics is one-way and sequential. That holds for the document types; the
  [gap coupling](docs/packages/galerkin/thermal_mechanical_workflow.md#two-way-gap-coupling) of the Python
  workflow and the coupled thermo-elasticity of Studio's CAD studies
  ([CAD document version 14](docs/packages/simcase/cad_document_v14.md)) feed the deformation back into the heat
  solve, and a [multiphysics document](docs/packages/simcase/multiphysics_document.md) connects four 2D document
  types on one mesh. The pages now say so. No behaviour changes.

## 한국어

- 문서: **첫 화면의 연성 한계를 코드와 맞췄습니다.** README와 개요가 열에서 기계로는 한 방향으로 차례대로
  푼다고 적었습니다. 이는 문서 유형에서만 맞습니다. Python workflow의
  [간극 연성](packages/galerkin/thermal_mechanical_workflow.md#양방향-간극-연성)과 Studio CAD 연구의 연성
  열탄성([CAD 문서 14판](packages/simcase/cad_document_v14.md))은 변형을 열 풀이로 되돌리고,
  [다중물리 문서](packages/simcase/multiphysics_document.md)는 2D 문서 유형 넷을 한 메시에서 잇습니다. 이제 두
  페이지가 그렇게 적습니다. 동작은 바뀌지 않습니다.
