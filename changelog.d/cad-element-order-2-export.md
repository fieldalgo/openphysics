# Added

## English

- `simcase`: **a CAD run record at `element_order` 2 exports ten-node tetrahedra.** `export_cad_record` (the server's VTU export) and `export_cad_xdmf` now write a record that holds `field.quadratic_edges` (CAD document version 16 section 15.5) in a different form. The points are the record's vertices, then the midpoint of each edge. The cells are `tetra10` (VTK type 24), and each edge node is found by its vertex pair, in VTK's edge order, which is galerkin's. So the displacement and temperature of every node are point data on their own nodes. The stresses stay cell data per tetrahedron. A record without the key is written as before. The Gmsh mesh export keeps the linear mesh.

## 한국어

- `simcase`: **`element_order` 2 CAD 실행 기록을 10절점 사면체로 내보냅니다.** `field.quadratic_edges`가 있는 기록(CAD 문서 버전 16 15.5절)은 이제 `export_cad_record`(서버의 VTU 내보내기)와 `export_cad_xdmf`가 다른 형태로 씁니다. 점은 기록의 꼭짓점 다음에 각 변의 중점이 옵니다. 셀은 `tetra10`(VTK 형식 24)입니다. 각 변 절점은 꼭짓점 쌍으로 찾고, galerkin의 변 순서와 같은 VTK의 변 순서를 따릅니다. 그래서 모든 절점의 변위와 온도가 제 절점의 점 데이터가 됩니다. 응력은 사면체마다 셀 데이터로 남습니다. 이 키가 없는 기록은 전과 같이 씁니다. Gmsh 메시 내보내기는 선형 메시를 그대로 씁니다.
