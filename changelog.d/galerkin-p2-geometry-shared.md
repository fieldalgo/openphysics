# Changed

## English

- `galerkin`: **internal only:** the P2 space and its straight-sided or curved (isoparametric) triangle geometry (the edge unknowns, the circle-bisector midpoints, the quadratic map and its Jacobian check) moved unchanged from `_electrostatics_p2` to the new package-private `_p2_geometry`, so that the 2D heat and elasticity P2 solves share one code path with electrostatics and magnetostatics. Electrostatics, magnetostatics and eddy-current P2 results are unchanged bit for bit. [Architecture](docs/packages/galerkin/overview.md#layout).

## 한국어

- `galerkin`: **내부 정리만:** P2 공간과 직선·곡선(등매개) 삼각형 기하(변 미지수, 원 이등분 중점, 2차 사상과 Jacobian 확인)를 `_electrostatics_p2`에서 새 패키지 비공개 `_p2_geometry`로 그대로 옮겼습니다. 2D 열·탄성 P2 풀이가 정전·정자기와 같은 코드 경로를 쓰게 하려는 것입니다. 정전·정자기·와전류 P2 결과는 비트까지 같습니다. [구조](packages/galerkin/overview.md#구성).
