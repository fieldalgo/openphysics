# Fixed

## English

- `galerkin`: a thin gap that is not aligned with the axes is no longer refused by the charge check of a 2D electrostatic solve with linear elements, nor by the energy route of `capacitance_matrix`. The checks took the triangle areas from another formula than the stiffness, up to 5e-9 apart in a gap below about 3e-8 of the element length; the answers were right. With quadratic elements in the plane the checks integrate at three points instead of six ([details](docs/packages/galerkin/electrostatics.md)).

## 한국어

- `galerkin`: 축에 나란하지 않은 얇은 틈을 선형 요소로 풀 때 2D 정전기의 전하 검사와 `capacitance_matrix`의 에너지 경로가 맞는 답을 거부하지 않습니다. 검사가 강성과 다른 식의 삼각형 넓이를 써서, 틈이 요소 길이의 약 3e-8배보다 얇으면 5e-9까지 달랐습니다. 답은 맞았습니다. 평면의 이차 요소에서는 검사가 여섯 점 대신 세 점에서 적분합니다([자세히](packages/galerkin/electrostatics.md)).
