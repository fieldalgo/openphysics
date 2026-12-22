# Added

## English

- `galerkin.frame3d`: **loads inside members and elastic springs at nodes.** `point_forces` and `point_moments` at a distance from a member's start, `line_loads` linear on a segment [a, b] (and a (2, 3) `line_force_density`, linear along the whole member), in `member_load_axes` global or local axes; they add up where they coincide or overlap. The nodal values stay exact; section forces, the deflection along members and `largest_normal_stress` follow the loads piece by piece (a station at a point load reports the value after it), and buckling integrates the geometric stiffness between load points. **`springs`** = {node: {component: k}} in global axes enter statics, modes and buckling; `spring_force` and `spring_moment` report −k u. Checked against closed forms, a two-segment buckling determinant and stored PyNite 3.3.0 values. [3D frames](docs/packages/galerkin/frame3d.md#inputs-and-outputs).

## 한국어

- `galerkin.frame3d`: **부재 안의 하중과 절점 탄성 스프링.** 부재 시작에서 떨어진 위치의 `point_forces`와 `point_moments`, 구간 [a, b]에서 선형인 `line_loads`(그리고 부재 전체에서 선형인 (2, 3) `line_force_density`)를 `member_load_axes`의 전역 또는 국소 축으로 줍니다. 겹치거나 같은 위치의 하중은 더해집니다. 절점 값은 정확하게 남고, 단면력, 부재 안 처짐, `largest_normal_stress`는 조각마다 하중을 따릅니다(집중 하중 위의 지점은 하중 뒤의 값). 좌굴은 하중점 사이에서 기하 강성을 적분합니다. 전역 축의 **`springs`** = {절점: {성분: k}}는 정적, 고유진동, 좌굴에 들어가고, `spring_force`와 `spring_moment`는 −k u를 보고합니다. 닫힌 식, 두 구간 좌굴 행렬식, 저장된 PyNite 3.3.0 값과 비교했습니다. [3D 골조](packages/galerkin/frame3d.md#입력과-출력).
