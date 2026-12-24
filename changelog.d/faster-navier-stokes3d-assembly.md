# Changed

## English

- `galerkin`, `simcase`: the convection terms of 3D Navier–Stokes flow (steady and transient, also in 3D fluid–structure and magnetohydrodynamic runs) are assembled about ten times faster, from integrals tabulated once on the reference tetrahedron. A laminar flow around a cylinder with 18,907 unknowns takes a third of the time. Answers change by rounding. [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md).

## 한국어

- `galerkin`, `simcase`: 3D Navier–Stokes 흐름(정상과 과도, 3D 유체–구조와 자기유체 안의 것도)의 대류 항을 기준 사면체에서 한 번 만든 적분표로 조립해 열 배쯤 빨라졌습니다. 미지수 18,907개의 원기둥 둘레 층류가 3분의 1의 시간에 끝납니다. 답은 반올림만큼 달라집니다. [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md).
