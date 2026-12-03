# Fixed

## English

- The private quadratic steady 3D heat entry, `galerkin._thermal3d_p2.solve_steady_heat`, takes the linear solver's regional reference temperatures: a dof takes the largest conductivity of its tetrahedra, the terms between regions enter the right-hand side, and a region without a prescribed dof is re-estimated from a refused first solve. Two solids of k = 1 and 1e8, 300 K and 340 K on the ends, were refused at the heat balance with 2 and 4 elements per edge; the face reactions are now within 6e-15 of the series heat rate. The gates (1e-10) are unchanged and a hidden heat sink is still refused.

## 한국어

- 비공개 2차 3D 정상 열 진입점 `galerkin._thermal3d_p2.solve_steady_heat`가 선형 솔버의 영역별 기준 온도를 씁니다. 자유도는 자기 사면체 중 가장 큰 열전도율을 따르고, 영역 사이 항은 우변에 들어가며, 고정 자유도가 없는 영역은 거부된 첫 풀이에서 다시 추정합니다. k = 1과 1e8인 두 고체(양 끝 300 K·340 K)는 변당 요소 2개와 4개에서 열수지 검사에서 거부되었고, 이제 면 반력이 직렬 열류와 6e-15 이내입니다. 검사 문턱(1e-10)은 그대로이고 숨은 흡열은 여전히 거부합니다.
