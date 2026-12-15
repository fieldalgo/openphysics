# Added

## English

- `galerkin`: **`galerkin.shell`, shells in space.** `solve_shell` bends and stretches a thin isotropic shell meshed by flat triangles in 3D (cylinders, spheres, roofs, folded plates) under pressure, surface traction and point forces, with components held on tagged edges and vertices, symmetry planes included; `galerkin.mesh.parametric_shell_mesh` maps a parameter grid to a surface and `planar_shell_mesh` places a 2D mesh in space. The Mindlin plate's locking-free bending element, a P2 membrane and a Hughes–Brezzi drilling rotation per facet. A flat shell reproduces `galerkin.mindlin_plate`; the Scordelis–Lo roof, the pinched cylinder and the pinched hemisphere fall within 3.3e-3, 3.5e-2 and 5.5e-3 of their benchmark values (the original papers were not checked). The patch test's interior midpoints, the boundary layer of a clamped thin cylinder under pressure and the pressurized sphere miss their registered bounds, as stated in the document with the flat-facet diagnosis. [Shells in space](docs/packages/galerkin/shell.md).

## 한국어

- `galerkin`: **공간 쉘 `galerkin.shell`.** `solve_shell`은 3D 평면 삼각형으로 메시한 얇은 등방 쉘(원통, 구, 지붕, 접힌 판)을 압력, 표면 견인력, 집중하중 아래 굽히고 늘이며, 태그 변과 꼭짓점의 성분 고정(대칭면 포함)을 받습니다. `galerkin.mesh.parametric_shell_mesh`는 매개변수 격자를 곡면으로 옮기고 `planar_shell_mesh`는 2D 메시를 공간에 놓습니다. facet마다 Mindlin 판의 잠김 없는 굽힘 요소, P2 막, Hughes–Brezzi drilling 회전을 씁니다. 평면 쉘은 `galerkin.mindlin_plate`를 재현하고, Scordelis–Lo 지붕, 핀치 실린더, 핀치 반구는 기준값과 3.3e-3, 3.5e-2, 5.5e-3 이내입니다(원문은 확인하지 못함). 패치 시험의 내부 중점, 내압 받는 clamped 얇은 원통의 경계층, 압력 받는 구는 등록 한계에 못 미치며, 평면 facet 진단과 함께 문서에 적었습니다. [공간 쉘](packages/galerkin/shell.md).
