# Fixed

## English

- `meshloom`: **thin layers between parts mesh at sizes that were refused for flat tetrahedra.** Where recovery must put a point on a locked triangle's edge, the point is moved into the domain. Beside a flat tetrahedron, common in a layer with the same lattice on both faces, it was left within rounding of the edge (1e-16 to 1e-13 mm), and the flat tetrahedra on it could not be removed later. A larger space, a collapse onto a neighbour and the other points' moves are now tried first. A chip package with a 0.1 mm layer meshes at 34 of 35 sizes from 0.6 to 3 mm instead of 27. Meshes where every moved point left the surface are unchanged.

## 한국어

- `meshloom`: **부품 사이의 얇은 층이 납작한 사면체 때문에 거부되던 크기에서도 메시됩니다.** 복원이 잠긴 삼각형의 변 위에 점을 넣어야 할 때, 그 점을 영역 안으로 옮깁니다. 위아래 면의 격자가 같은 층에 흔한 납작한 사면체 옆에서는, 이 점이 변에서 반올림 오차만큼(1e-16~1e-13 mm)만 떨어진 채 남았고 거기 달린 납작한 사면체는 나중에 없앨 수 없었습니다. 이제 더 넓은 공간, 이웃 점으로 접기, 다른 점들의 이동을 먼저 해 봅니다. 0.1 mm 층이 있는 칩 패키지는 0.6~3 mm의 크기 35개 가운데 27개 대신 34개에서 메시됩니다. 옮긴 점이 모두 표면을 떠났던 메시는 그대로입니다.
