# Added

## English

- simcase: **periodic unit-cell documents** — `mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d` and `thermal.homogenization3d` give the effective stiffness or thermal conductivity of a cell of material regions through `galerkin.homogenization`, without Python. The required key `cell` says whether the drawing is the whole cell or is mirrored from its lower quarter (2D) or octant (3D). A cell that is not filled, or whose opposite sides do not match (nodes, and in 3D boundary triangles), is refused before the solve. Three examples. Not in Studio. [Homogenization documents](docs/packages/simcase/homogenization.md).

## 한국어

- simcase: **주기 단위 셀 문서** — `mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d`가 재료 영역으로 된 셀의 유효 강성이나 열전도도를 Python 없이 `galerkin.homogenization`으로 구합니다. 필수 키 `cell`은 그림이 전체 셀인지, 아래쪽 1/4(2D)이나 1/8(3D)을 거울 복사하는지 정합니다. 채워지지 않은 셀이나 마주 보는 변이 맞지 않는 셀(절점, 3D에서는 경계 삼각형도)은 풀이 전에 거부합니다. 예제 셋. Studio에는 없습니다. [균질화 문서](packages/simcase/homogenization.md).
