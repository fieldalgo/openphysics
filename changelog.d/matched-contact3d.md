# Added

## English

- `galerkin.matched_contact3d.solve_matched_contact_3d` solves frictionless contact between first-order tetrahedral bodies whose contact faces match node for node, as a CAD mesh of touching parts split along their contact has. A body needs no supports of its own where its contacts hold it. Before the solve the supports and contacts of all the bodies together must leave no rigid motion free, and pressures must be able to balance the load; after it, the pressing and touching vertices must leave no body loose. A failed check raises `ContactHoldingError` with the free motions by body. The caller may give the true normal of a curved face per point: `fitted_normals` fits a plane, cylinder, cone, sphere or torus to the face's points (exact to rounding) and `patch_normals` gives a free-form face's normals from its quadratic triangles. A curved face solved at first order warns that its vertex pressures are rough. Every test value is closed, and bodies held by their own supports give the answer of `solve_frictionless_contact_3d` within 1e-8. See [contact on matched faces](docs/packages/galerkin/matched_contact3d.md).

## 한국어

- `galerkin.matched_contact3d.solve_matched_contact_3d`가 접촉면이 절점까지 맞물린 1차 사면체 물체 사이의 마찰 없는 접촉을 풉니다. 맞닿은 부품의 CAD 메시를 접촉면을 따라 나누면 이런 면이 됩니다. 접촉이 잡아 주는 곳에서는 물체에 자기 지지가 없어도 됩니다. 풀기 전에는 모든 물체의 지지와 접촉이 함께 어떤 강체 운동도 자유로 두지 않아야 하고, 압력으로 하중과 평형을 이룰 수 있어야 합니다. 푼 뒤에는 누르는 꼭짓점과 닿은 꼭짓점이 어떤 물체도 풀어 두지 않아야 합니다. 검사에 걸리면 물체별 자유 운동을 담아 `ContactHoldingError`를 냅니다. 호출자가 곡면의 참 법선을 점마다 줄 수 있습니다. `fitted_normals`는 면의 점에 평면·원기둥·원뿔·구·원환면을 맞추고(반올림까지 정확), `patch_normals`는 자유 곡면의 법선을 2차 삼각형에서 줍니다. 1차로 푼 곡면은 꼭짓점 압력이 거칠다고 경고합니다. 시험 값은 모두 닫힌 값이고, 자기 지지로 잡힌 물체는 `solve_frictionless_contact_3d`의 답과 1e-8 안에서 같습니다. [맞물린 면의 접촉](packages/galerkin/matched_contact3d.md)을 보십시오.
