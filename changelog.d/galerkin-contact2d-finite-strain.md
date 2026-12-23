# Added

## English

- `galerkin`: **finite-strain contact in 2D.** `solve_finite_strain_contact_2d` and `solve_finite_strain_frictional_contact_2d` solve frictionless and Coulomb frictional contact of plane-strain compressible Neo-Hookean bodies (total Lagrangian P1) with large sliding and large rotations. The current-configuration mortar geometry is linearised exactly, and each load step is one monolithic semismooth Newton iteration with SuperLU, a line search and step halving. Against criteria registered before the code: uniform finite deformations and two exact homogeneous contact states (uniaxial pressing of two blocks, full slip at finite strain) to 1e-13; rotation by 90° and a translation by 100 widths unchanged to 1e-12; the Newton matrix against finite differences to 3e-10; and the small-strain limit at first order. The registered comparison with hyperelasticity3d on Kuhn extrusions is not met by design (1.7e-2: the 3D split is not symmetric through the thickness); its exact identities are checked instead. [2D contact](docs/packages/galerkin/contact2d.md#finite-strain).

## 한국어

- `galerkin`: **2D 유한 변형 접촉.** `solve_finite_strain_contact_2d`와 `solve_finite_strain_frictional_contact_2d`는 평면 변형률 압축성 Neo-Hookean 물체(전체 라그랑주 P1)의 마찰 없는 접촉과 Coulomb 마찰 접촉을 큰 미끄럼과 큰 회전에서 풉니다. 현재 형상의 모르타르 형상을 정확히 선형화하고, 각 하중 단계를 SuperLU, 선 탐색, 단계 반분을 쓰는 일체형 반평활 뉴턴 반복 하나로 풉니다. 코드 전에 등록한 기준: 균일 유한 변형과 정확한 균질 접촉 상태 두 개(블록 두 개의 일축 누름, 유한 변형 완전 미끄럼)가 1e-13까지; 90° 회전과 폭의 100배 병진에서 1e-12까지 그대로; 뉴턴 행렬이 유한 차분과 3e-10까지; 미소 변형 극한이 1차. Kuhn 압출에서 hyperelasticity3d와 비교하는 등록 기준은 설계상 맞지 않으며(1.7e-2: 3D 분할이 두께 방향으로 대칭이 아님), 대신 정확한 항등식을 확인합니다. [2D 접촉](packages/galerkin/contact2d.md#유한-변형).
