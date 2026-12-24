# Changed

## English

- `galerkin`: two criteria recorded as "registered, not met" now hold, and their tests assert the registered bounds: the buoyant flow without buoyancy against `navier_stokes` (B7: 1e-10, now 2.6e-15) and the reactions of a thin plate under a point force (1e-10, now 8.1e-12). A change of the stopping test of `navier_stokes` closed the first; what closed the second was not traced. No threshold and no solver changed here. [Buoyant flow](docs/packages/galerkin/buoyant_flow.md), [Mindlin plate](docs/packages/galerkin/mindlin_plate.md).
- `galerkin`: the semiconductor page said that a meshine mesh is refused. Its final mesh has been Delaunay since an earlier change, and the solver takes it: gates G5 and G6 hold on meshine meshes. The page and the 2D semiconductor document type's page say so now. [Semiconductor](docs/packages/galerkin/semiconductor.md).
- `galerkin`: RANS with another mass unit or density (U1, U4) agrees within the registered 1e-8, now at most 4.3e-13, since the step control and linear solves work in the units of each block. The page's table still said "registered, not met", and the slow tests asserted 1e-7; they assert 1e-8 now. [RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: «등록, 미충족»으로 적혀 있던 기준 둘이 이제 충족하고, 시험이 등록한 한계를 단언합니다. 부력을 끈 부력 유동과 `navier_stokes`의 비교(B7: 1e-10, 지금 2.6e-15), 점하중을 받는 얇은 판의 반력 합(1e-10, 지금 8.1e-12)입니다. 첫째는 `navier_stokes`의 멈춤 판정이 바뀌면서 풀렸고, 둘째가 무엇으로 풀렸는지는 찾지 않았습니다. 여기서는 문턱도 풀이도 바꾸지 않았습니다. [부력 유동](packages/galerkin/buoyant_flow.md), [Mindlin 판](packages/galerkin/mindlin_plate.md).
- `galerkin`: 반도체 페이지에는 meshine 메시가 거부된다고 적혀 있었습니다. 앞선 변경 뒤로 meshine의 최종 메시는 Delaunay 조건을 지키고 풀이가 이를 받으므로, 기준 G5와 G6이 meshine 메시에서도 충족합니다. 이 페이지와 2D 반도체 문서 종류의 페이지를 고쳤습니다. [반도체](packages/galerkin/semiconductor.md).
- `galerkin`: 질량 단위나 밀도를 바꾼 RANS(U1, U4)는 등록한 1e-8 안에서 같습니다(지금 최대 4.3e-13). 단계 제어와 선형 풀이가 블록마다 제 단위로 계산한 뒤로 그렇습니다. 페이지의 표에는 아직 «등록, 미충족»으로 적혀 있었고 slow 시험은 1e-7을 확인했는데, 이제 1e-8을 확인합니다. [RANS](packages/galerkin/rans.md).
