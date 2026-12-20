# Added

## English

- `galerkin`: **three more published benchmarks: NAFEMS LE11, Schäfer–Turek 3D-1Z and the lid-driven cavity at Re = 1000.** Each target, tolerance and mesh-convergence check was registered before any value was computed. LE11 (3D thermal stress, ten-node tetrahedra): σ_zz at A is −104.89 MPa against −105 MPa (0.10 %; Richardson −105.58 MPa); the point A on the x axis gives −104.65 MPa. 3D-1Z (Taylor–Hood tetrahedra): c_D 6.1485 and ΔP 0.17359 lie inside the published intervals. The cavity: the centre-line velocities agree with Erturk, Corke and Gökçöl (2005) to 9.0e-4. **Registered, not met:** the 3D-1Z lift c_L = 0.0167 lies above the interval [0.008, 0.010]; it falls under refinement (0.091, 0.030, 0.017). NAFEMS T3 was not added, because the only readable source contradicts itself. No engine code changed. [Public benchmarks](docs/packages/galerkin/public_benchmarks.md#published-values-nafems-le11-schäferturek-3d-1z-and-the-lid-driven-cavity-at-re--1000).

## 한국어

- `galerkin`: **공개 벤치마크 셋을 더했습니다: NAFEMS LE11, Schäfer–Turek 3D-1Z, Re = 1000 덮개 구동 공동.** 목표값, 허용 오차, 메시 수렴 확인은 어느 값도 계산하기 전에 등록했습니다. LE11(3D 열응력, 10절점 사면체): A의 σ_zz는 −105 MPa 대비 −104.89 MPa입니다(0.10 %, Richardson −105.58 MPa). x축 위의 A'에서는 −104.65 MPa입니다. 3D-1Z(Taylor–Hood 사면체): c_D 6.1485와 ΔP 0.17359가 공개 구간 안에 있습니다. 공동: 중심선 속도가 Erturk, Corke, Gökçöl(2005)과 9.0e-4 안에서 일치합니다. **등록, 미충족:** 3D-1Z 양력 c_L = 0.0167은 구간 [0.008, 0.010]보다 큽니다. 세분화에 따라 줄어듭니다(0.091, 0.030, 0.017). NAFEMS T3는 읽을 수 있는 유일한 출처가 서로 어긋나 넣지 않았습니다. 엔진 코드는 바뀌지 않았습니다. [공개 벤치마크](packages/galerkin/public_benchmarks.md#공개-값-nafems-le11-schäferturek-3d-1z-re--1000-덮개-구동-공동).
