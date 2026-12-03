# Fixed

## English

- `galerkin`'s tetrahedral solvers refuse by name, before they assemble, a mesh with a tetrahedron volume below the smallest normal float, 2.2250738585072014e-308 m³ (a regular tetrahedron of edge 5.7e-103 m), with a `ValueError` that gives the count and the smallest volume: steady heat on its direct and iterative path, transient heat, the steady electric and transient Joule solves, elasticity and thermoelasticity on linear and ten-node tetrahedra, and the structural modes, harmonic and transient solves. Such a volume has lost significant digits, and no residual or balance check saw it: a 756-tetrahedron box scaled to 1e-105 m was solved 6.1e-7 K from the same model at 1 m, and at 1e-106 m 5.3e-4 K, and accepted. Volumes rounded to zero keep each solver's own refusal; meshes above the limit are solved as before. [Smallest element volume](docs/packages/galerkin/mesh3d_format.md#smallest-element-volume).

## 한국어

- `galerkin`의 사면체 솔버가 가장 작은 정규 부동소수점 수 2.2250738585072014e-308 m³(변 5.7e-103 m인 정사면체)보다 작은 사면체 부피가 있는 메시를 조립하기 전에 개수와 가장 작은 부피를 밝힌 `ValueError`로 거부합니다. 대상은 직접·반복 풀이 경로의 정상 열전도, 과도 열전도, 정상 전기와 과도 줄 발열 풀이, 선형 및 10절점 사면체의 탄성과 열탄성, 구조 고유모드·조화·과도 풀이입니다. 그런 부피는 유효 자릿수를 잃었는데도 잔차나 수지 검사가 이를 보지 못했습니다. 사면체 756개의 상자를 1e-105 m로 줄이면 1 m인 같은 모델에서 6.1e-7 K, 1e-106 m에서는 5.3e-4 K 벗어난 답이 받아들여졌습니다. 0으로 반올림된 부피는 각 솔버의 기존 거부를 그대로 받고, 한계 위의 메시는 이전과 같이 풉니다. [가장 작은 요소 부피](packages/galerkin/mesh3d_format.md#가장-작은-요소-부피).
