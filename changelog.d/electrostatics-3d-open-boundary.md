# Added

## English

- Three-dimensional electrostatic solves and capacitance matrices can now extend to infinity: the mesh ends on a sphere and the space outside it is represented exactly by a Kelvin-transformed ball, so no grounded box is needed and the truncation error of a finite domain disappears. Charges at infinity are reported. [Usage](docs/packages/galerkin/electrostatics_3d_open.md).

## 한국어

- 3D 정전 해석과 정전용량 행렬을 무한 공간으로 확장할 수 있습니다. 메시를 구면에서 끝내면 바깥 공간은 Kelvin 변환한 공으로 정확히 표현되므로 접지 상자가 필요 없고 유한 영역의 절단 오차가 사라집니다. 무한원의 전하도 함께 보고합니다. [사용법](packages/galerkin/electrostatics_3d_open.md).
