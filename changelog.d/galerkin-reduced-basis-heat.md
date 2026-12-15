# Added

## English

- Steady heat conduction can now be swept over the thermal conductivity of chosen regions with a reduced model: after a few full solves, each new set of conductivities is answered in a fraction of a millisecond, with a guaranteed bound on its error and a way to check it against the full solve. Planar and 3D meshes; fixed temperatures and a volumetric heat source. [Usage](docs/packages/galerkin/reduced_basis.md).

## 한국어

- 정상 열전도에서 고른 영역들의 열전도도를 바꿔 가며 축소 모델로 빠르게 풀 수 있습니다. 전체 풀이 몇 번 뒤에는 새 전도도 조합마다 1밀리초 미만으로 답하며, 오차의 보장된 한계와 전체 풀이로 확인하는 방법을 함께 제공합니다. 평면·3D 메시, 지정 온도와 체적 열원을 받습니다. [사용법](packages/galerkin/reduced_basis.md).
