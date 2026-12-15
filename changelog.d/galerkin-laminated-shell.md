# Added

## English

- `galerkin`: **`galerkin.shell.solve_laminated_shell`, laminated shells and temperature loads.** Stacks of isotropic or orthotropic plies (the laminated plate's `IsotropicPly` and `OrthotropicPly`) on flat-facet shells in space, with extension–bending coupling, ply angles measured from a `material_axis` projected on each facet, and a temperature change and through-thickness gradient (scalars or callables of position). A free bimetal on a plane, flat or rotated in space, reproduces `galerkin.laminated_plate` within 5.7e-10; one isotropic ply reproduces `solve_shell` on curved shells within 1.1e-11; unsymmetric laminates keep exactly six rigid modes. The flat cross-ply plate under simple support differs from the laminated plate by the drilling penalty (8.8e-4 at n = 16, vanishing with refinement), and the exact free-expansion and cross-ply cylinder checks miss their registered bounds by rounding and facet geometry, as stated in the document; the laminated plate used as a reference is by the same author. [Shells in space](docs/packages/galerkin/shell.md#laminated-shells).

## 한국어

- `galerkin`: **적층 쉘과 온도 하중 `galerkin.shell.solve_laminated_shell`.** 공간의 평면 facet 쉘에 등방·직교 이방 층 적층(적층 판의 `IsotropicPly`, `OrthotropicPly`)을 얹습니다. 신장–굽힘 결합, 각 facet에 투영한 `material_axis`에서 재는 층 각도, 온도 변화와 두께 방향 기울기(스칼라 또는 위치의 callable)를 받습니다. 평면(z = 0이나 공간에서 돌린 것) 위 자유 바이메탈은 `galerkin.laminated_plate`를 5.7e-10 이내로 재현하고, 등방 단층은 곡면에서 `solve_shell`을 1.1e-11 이내로 재현하며, 비대칭 적층도 강체 모드가 정확히 여섯입니다. 단순지지 평면 직교 적층은 drilling 벌칙만큼 적층 판과 다르고(n = 16에서 8.8e-4, 세분하면 사라짐), 정확한 자유 팽창과 직교 적층 원통 검사는 반올림과 facet 기하 때문에 등록 한계에 못 미치며 문서에 적었습니다. 기준으로 쓴 적층 판은 같은 저자의 것입니다. [공간 쉘](packages/galerkin/shell.md#적층-쉘).
