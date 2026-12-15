# Added

## English

- `galerkin`: **a prototype of field transfer between two tetrahedral meshes of the same bodies (CAD stage 7d).** The internal module `galerkin.coupling.transfer3d` locates each target node among the source tetrahedra of its own body, through a uniform grid of tetrahedron bounding boxes. A node on a shared face or edge takes the deepest holder, with depths within 1e-12 counting as equal, then the lowest index. A node on an interface between bodies takes the first body. It interpolates nodal P1 temperatures, which reproduces linear fields to rounding. It moves a density that is constant per source tetrahedron (Joule or thermoelastic heat) with a four-point degree-2 rule on each target tetrahedron, then rescales each body to the source total, and returns the raw and rescaled densities with each body's totals. A target point outside the source tetrahedra of its body is refused, with its body, distance and limit, unless it lies within that body's limit of the source boundary; then it takes the value at the nearest boundary point. Point values agree with scikit-fem to 1e-12. Not yet part of the public API.

## 한국어

- `galerkin`: **같은 바디로 된 두 사면체 메시 사이 필드 전달의 시제품(CAD 7d단계).** 내부 모듈 `galerkin.coupling.transfer3d`는 사면체 경계 상자의 균일 격자로 대상 절점마다 자기 바디의 원본 사면체 안에서 위치를 찾습니다. 공유된 면이나 모서리 위의 절점은 가장 깊이 담는 사면체를 고르되 1e-12 안의 깊이는 같은 것으로 보고, 같으면 가장 낮은 번호를 고릅니다. 바디 사이 경계면 위의 절점은 앞선 바디를 따릅니다. 절점 P1 온도를 보간하며 선형 필드를 반올림 오차까지 재현합니다. 원본 사면체마다 상수인 밀도(줄 발열, 열탄성 발열)는 대상 사면체마다 4점 2차 적분 규칙으로 옮긴 뒤 바디마다 원본 총량에 맞게 다시 축척하고, 원래 밀도와 축척한 밀도를 바디별 총량과 함께 돌려줍니다. 자기 바디의 원본 사면체 밖에 있는 대상 점은 바디, 거리, 한계와 함께 거부하되, 그 바디의 한계 안에서 원본 경계와 가까우면 가장 가까운 경계 점의 값을 씁니다. 점 값은 scikit-fem과 1e-12까지 일치합니다. 아직 공개 API가 아닙니다.
