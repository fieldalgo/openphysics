# Added

## English

- simcase frame documents: **point loads, linear and partial line loads, and springs.** A `member_loads` entry takes a point load (`distance` with `force` and `moment`) or a line load on part of a member (`from`, `to`, `line_force_density`, `line_force_density_end`), in global or local axes; the physics entry takes `springs` per node and component (statics, modes and buckling). Split members get the loads in the parts they fall in. The summary lists the spring forces, and the equilibrium residual counts them and the loads inside members. [3D frames](docs/packages/simcase/frame3d.md#the-physics-entry).

## 한국어

- simcase 골조 문서: **집중 하중, 선형·부분 선 하중, 스프링.** `member_loads` 항목은 집중 하중(`distance`와 `force`, `moment`)이나 부재 일부의 선 하중(`from`, `to`, `line_force_density`, `line_force_density_end`)을 전역 또는 국소 축으로 받고, 물리 항목은 절점·성분별 `springs`를 받습니다(정적, 고유진동, 좌굴). 나눈 부재는 하중이 놓인 조각에 하중을 받습니다. 요약에 스프링 힘이 나오고, 평형 잔차는 스프링과 부재 안의 하중을 셉니다. [3D 골조](packages/simcase/frame3d.md#물리-항목).
