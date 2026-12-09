# Changed

## English

- `galerkin`: **internal only:** what 3D magnetostatics and 3D eddy currents share (the tetrahedron edge numbering, Whitney integrals and curls, flux-wall faces, the tree-cotree gauge and `MagnetostaticGauge`, region masks, the permeability input and the current load) moved unchanged to the new package-private `_magnetostatics3d_common`; `galerkin.magnetostatics3d` still provides `MagnetostaticGauge`. Results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** 3D 정자기와 3D 와전류가 함께 쓰는 것(사면체 변 번호, Whitney 적분과 curl, 자속 벽 면, tree-cotree 게이지와 `MagnetostaticGauge`, 영역 마스크, 투자율 입력, 전류 하중)을 새 패키지 비공개 `_magnetostatics3d_common`으로 그대로 옮겼습니다. `galerkin.magnetostatics3d`는 계속 `MagnetostaticGauge`를 제공합니다. 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
