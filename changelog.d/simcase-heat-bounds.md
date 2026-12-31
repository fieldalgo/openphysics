# Added

## English

- `simcase`: **galerkin's temperature bound warning has its own code, `W-HEAT-BOUNDS`, in the heat documents.** It is reported with the engine's text where no simcase heat check answers for the same finding, and left out where one warned about the same finding on that document: `W-CONVECTION-CORNER` on that convective tag, `W-TRANSIENT-OVERSHOOT` on a transient heat document. A check that stayed silent does not stand in for it. The hexahedral heat documents and the heat member of a 3D multiphysics chain report it too. `run --strict` counts it and the physics entry's `accept` acknowledges it; before, it was a `W-ENGINE`. [Document format](docs/packages/simcase/document_format.md).
- `galerkin`: the heat solves' record says the cell number is about 1 or less where it is, instead of the warning words. [Strong convection on coarse meshes](docs/packages/galerkin/thermal_flux_robin.md).

## 한국어

- `simcase`: **열 문서에서 galerkin의 온도 범위 경고가 자기 코드 `W-HEAT-BOUNDS`를 가집니다.** 같은 발견을 다루는 simcase 열 검사가 없는 곳에서는 해석기의 문구로 알리고, 그 문서에서 그런 검사가 같은 발견을 경고한 곳에서는 뺍니다(그 대류 태그의 `W-CONVECTION-CORNER`, 과도 열 문서의 `W-TRANSIENT-OVERSHOOT`). 조용했던 검사는 이 경고를 대신하지 않습니다. 육면체 열 문서와 3D 다중물리 사슬의 열 구성원도 이 경고를 냅니다. `run --strict`가 세고 물리 항목의 `accept`로 확인합니다. 전에는 `W-ENGINE`이었습니다. [문서 형식](packages/simcase/document_format.md).
- `galerkin`: 열 풀이의 기록은 칸 수가 1 안팎이나 그 아래이면 경고 문구 대신 그렇다고 말합니다. [거친 망에서의 강한 대류](packages/galerkin/thermal_flux_robin.md).
