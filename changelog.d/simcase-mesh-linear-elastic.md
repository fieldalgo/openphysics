# Added

## English

- simcase: **`solve_linear_elastic3d`**, static small-strain elasticity and one-way thermo-elasticity on a mesh-level `Mesh3D` through galerkin's public `elasticity3d` and `thermoelasticity3d`. Before the solve it names the bodies of a connected part whose supports leave a rigid motion free and lists those motions; after it, it checks the force balance and the work identity `Σ (f_applied + f_reaction) · u = Σ V_e σ_e : ε_e` to 1e-9 of scales that include the thermal strain's own forces and work. A bar in tension, a free and a held heated bar match their closed forms to 1e-12. A rigid motion, whose exact work is zero, has no scale and is refused (an open item of the contract).

## 한국어

- simcase: **`solve_linear_elastic3d`** 추가. 메시 수준 `Mesh3D`에서 정적 미소 변형 탄성과 단방향 열탄성을 galerkin 공개 `elasticity3d`·`thermoelasticity3d`로 풉니다. 풀기 전에 지지가 강체 운동을 남기는 연결 부분의 바디와 그 운동을 알리고, 푼 뒤에는 힘 평형과 일 항등식 `Σ (f_applied + f_reaction) · u = Σ V_e σ_e : ε_e`를 열 변형률의 내력과 일을 포함한 척도의 1e-9로 검사합니다. 인장 막대, 자유·구속 가열 막대가 닫힌 해와 1e-12 안에서 맞습니다. 정확한 일이 0인 강체 운동은 척도가 없어 거부됩니다(계약의 열린 항목).
