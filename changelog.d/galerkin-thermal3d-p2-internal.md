# Added

## English

- `galerkin`: an internal ten-node (quadratic) tetrahedral solve for 3D steady heat, `galerkin._thermal3d_p2`, on `QuadraticMesh3D`'s space: prescribed temperatures by face tag or by node of the quadratic space, sources, inward flux and convection, with the linear solver's residual and heat-balance checks. It is not yet reachable from a document or the public API; `solve_steady_heat_3d` is unchanged.

## 한국어

- `galerkin`: 3D 정상 열을 위한 내부용 10절점(2차) 사면체 풀이 `galerkin._thermal3d_p2`를 더했습니다. `QuadraticMesh3D`의 공간 위에서 면 태그나 2차 공간의 절점으로 준 온도, 열원, 유입 열유속, 대류를 받고, 선형 풀이와 같은 잔차 검사와 열 균형 검사를 합니다. 아직 문서나 공개 API에서는 쓸 수 없으며 `solve_steady_heat_3d`는 그대로입니다.
