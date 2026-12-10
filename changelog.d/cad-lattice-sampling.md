# Changed

## English

- Studio CAD: the worker samples faces on a cylinder, and planar faces on planes not normal to an axis that cannot stay one exactly coplanar facet, on a staggered equilateral lattice of the size, joined to their edges by a constrained Delaunay triangulation, instead of refining the kernel's triangles. The ring of case N1 meshes into 6,572 tetrahedra at 1 mm and 37,209 at 0.5 mm, down from 20,906 and 80,217, with the same accuracy. A box on a skew plane, refused as `surface` before, now meshes with its exact volume, and the `--plc` reply gives each sampled face's triangle count. Faces on cones, spheres and tori keep the earlier sampling, and the version 7 contract now limits its lattice to planar and cylinder faces, with cones, spheres and tori an open item. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD: 작업기가 원통 위의 면과, 축에 수직이 아닌 평면 위에서 정확히 같은 평면의 패싯 하나로 남을 수 없는 평면 면을 커널 삼각형을 다듬는 대신 크기만 한 엇갈린 정삼각형 격자로 표본하고, 제약 들로네 삼각분할로 모서리에 잇습니다. N1 사례의 고리는 1 mm에서 사면체 20,906개 대신 6,572개, 0.5 mm에서 80,217개 대신 37,209개로 메시되고 정확도는 같습니다. 전에 `surface`로 거부되던 기운 평면 위의 상자는 이제 정확한 부피로 메시되며, `--plc` 응답은 표본한 면마다 삼각형 수를 줍니다. 원뿔·구·토러스 위의 면은 이전 표본을 그대로 쓰며, 버전 7 계약은 격자를 평면 면과 원통 면으로 좁히고 원뿔·구·토러스는 열린 항목으로 둡니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
