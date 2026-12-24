# Added

## English

- `simcase`: **`mechanics.cyclic_modes3d` documents: the natural frequencies of a wheel from one sector.** The sector is a 2D footprint extruded in layers of its own materials and voids; its two cut faces are found from the geometry and meshed alike. Frequencies come by harmonic index, at rest or at up to 100 speeds, under loads and a temperature rise that repeat in every sector, and equal those of the whole wheel. The summary gives the number of nodal diameters of each mode, which the index is not, and how much the Coriolis force, which is left out, would change each frequency. New warnings: `W-CORIOLIS-LEFT-OUT`, `W-NEAR-BUCKLING`, `W-SPEED-REFUSED` and `W-OPEN-CUT`. Curved cuts, twisted blades and CAD sectors need Python; the page shows how with Gmsh. Studio does not open this type. [A wheel from one sector](docs/packages/simcase/mechanics_cyclic3d.md)
- `galerkin`: `nodal_diameters()` of the modes of `solve_cyclic_modes_3d` gives the number of nodal diameters that dominates each shape, with its share.

## 한국어

- `simcase`: **`mechanics.cyclic_modes3d` 문서: 바퀴의 고유진동수를 한 조각으로 구합니다.** 조각은 층마다 재료와 빈 곳이 다른 2D 밑그림을 밀어 올린 것이며, 두 절단면은 기하에서 찾아 똑같이 메시로 나눕니다. 멈춘 상태나 회전수 100개까지, 모든 조각에 똑같은 하중과 온도 상승 아래에서 조화 지수별 진동수를 주며, 바퀴 전체의 값과 같습니다. 요약에는 지수와는 다른 값인 모드마다의 절직경 수와, 넣지 않은 코리올리 힘이 각 진동수를 얼마나 바꿀지가 나옵니다. 새 경고는 `W-CORIOLIS-LEFT-OUT`, `W-NEAR-BUCKLING`, `W-SPEED-REFUSED`, `W-OPEN-CUT`입니다. 굽은 절단면, 비틀린 날개, CAD 조각은 Python으로 풀며, Gmsh로 하는 법이 문서에 있습니다. Studio는 이 유형을 열지 않습니다. [한 조각으로 푸는 바퀴](packages/simcase/mechanics_cyclic3d.md)
- `galerkin`: `solve_cyclic_modes_3d`가 구한 모드의 `nodal_diameters()`가 각 형상을 지배하는 절직경 수와 그 몫을 줍니다.
