# Added

## English

- `galerkin.frame3d`: **`FrameResult.station_displacement` and `station_rotation`**, the element's exact displacement and rotation at the stations along each member, so the deflection inside a member is reported: one simply supported member under a uniform load has zero nodal deflection and 5wL⁴/384EI + wL²/8κGA at its midspan station. **`FrameResult.largest_normal_stress(member)`** gives the exact largest normal stress along a member (ends and the vertex of the quadratic), not the largest at the stations. **`member_axes(nodes, members)`** returns the members' local axes as the solves use them. [3D frames](docs/packages/galerkin/frame3d.md#inputs-and-outputs).

## 한국어

- `galerkin.frame3d`: **`FrameResult.station_displacement`와 `station_rotation`**은 부재를 따라 놓인 지점에서 요소의 정확한 변위와 회전입니다. 그래서 부재 안의 처짐이 보고됩니다. 균일 하중을 받는 단순 지지 부재 하나는 절점 처짐이 0이고, 가운데 지점에서는 5wL⁴/384EI + wL²/8κGA입니다. **`FrameResult.largest_normal_stress(member)`**는 지점에서의 최대가 아니라 부재를 따라 정확한 최대 수직 응력을 줍니다(양 끝과 이차식의 꼭짓점). **`member_axes(nodes, members)`**는 풀이가 쓰는 부재의 국소 축을 돌려줍니다. [3D 골조](packages/galerkin/frame3d.md#입력과-출력).
